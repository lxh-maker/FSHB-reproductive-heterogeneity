from __future__ import annotations

import argparse
import concurrent.futures
import csv
import email.policy
import email.parser
import gzip
import http.client
import io
import struct
import time
import urllib.parse
from dataclasses import dataclass
from pathlib import Path


GWAS_COLUMNS = [
    "chromosome",
    "base_pair_location",
    "effect_allele",
    "other_allele",
    "beta",
    "standard_error",
    "effect_allele_frequency",
    "p_value",
    "rsid",
    "rs_id",
    "n_studies",
    "effects",
    "hm_coordinate_conversion",
    "hm_code",
    "variant_id",
]


@dataclass
class ReferenceIndex:
    bins: dict[int, list[tuple[int, int]]]
    intervals: list[int]


class TabixIndex:
    def __init__(self, path: Path):
        with gzip.open(path, "rb") as handle:
            if handle.read(4) != b"TBI\x01":
                raise ValueError(f"Not a TBI index: {path}")
            (
                n_ref,
                _format,
                _col_seq,
                _col_beg,
                _col_end,
                _meta,
                _skip,
                name_bytes,
            ) = struct.unpack("<8i", handle.read(32))
            names = handle.read(name_bytes).rstrip(b"\x00").decode().split("\x00")
            self.names = names
            self.references: dict[str, ReferenceIndex] = {}
            for ref_i in range(n_ref):
                n_bin = struct.unpack("<i", handle.read(4))[0]
                bins: dict[int, list[tuple[int, int]]] = {}
                for _ in range(n_bin):
                    bin_id, n_chunk = struct.unpack("<Ii", handle.read(8))
                    chunks = [struct.unpack("<QQ", handle.read(16)) for _ in range(n_chunk)]
                    bins[bin_id] = chunks
                n_intv = struct.unpack("<i", handle.read(4))[0]
                intervals = [struct.unpack("<Q", handle.read(8))[0] for _ in range(n_intv)]
                self.references[names[ref_i]] = ReferenceIndex(bins, intervals)

    @staticmethod
    def region_bins(begin: int, end: int) -> list[int]:
        """Return tabix bins for a zero-based, half-open interval."""
        begin = max(0, begin)
        end = min(1 << 29, end) - 1
        bins = [0]
        bins.extend(range(1 + (begin >> 26), 1 + (end >> 26) + 1))
        bins.extend(range(9 + (begin >> 23), 9 + (end >> 23) + 1))
        bins.extend(range(73 + (begin >> 20), 73 + (end >> 20) + 1))
        bins.extend(range(585 + (begin >> 17), 585 + (end >> 17) + 1))
        bins.extend(range(4681 + (begin >> 14), 4681 + (end >> 14) + 1))
        return bins

    def chunks(self, chromosome: str, position: int) -> list[tuple[int, int]]:
        reference = self.references.get(chromosome)
        if reference is None:
            return []
        begin, end = position - 1, position
        linear_slot = begin >> 14
        min_offset = (
            reference.intervals[linear_slot]
            if linear_slot < len(reference.intervals)
            else 0
        )
        chunks: list[tuple[int, int]] = []
        for bin_id in self.region_bins(begin, end):
            for chunk_begin, chunk_end in reference.bins.get(bin_id, []):
                if chunk_end > min_offset:
                    chunks.append((chunk_begin, chunk_end))
        return chunks


def merge_ranges(ranges: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not ranges:
        return []
    ranges.sort()
    merged = [list(ranges[0])]
    for start, end in ranges[1:]:
        if start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]


class RangeClient:
    """HTTP byte-range client that reuses one TLS connection."""

    def __init__(self, url: str):
        parsed = urllib.parse.urlsplit(url)
        if parsed.scheme != "https":
            raise ValueError("Only HTTPS URLs are supported")
        self.host = parsed.hostname
        self.path = urllib.parse.urlunsplit(("", "", parsed.path, parsed.query, ""))
        self.connection: http.client.HTTPSConnection | None = None

    def connect(self) -> None:
        self.close()
        self.connection = http.client.HTTPSConnection(self.host, timeout=90)

    def close(self) -> None:
        if self.connection is not None:
            self.connection.close()
            self.connection = None

    def fetch_many(
        self, ranges: list[tuple[int, int]], retries: int = 4
    ) -> list[bytes]:
        range_header = ",".join(f"{start}-{end}" for start, end in ranges)
        for attempt in range(1, retries + 1):
            try:
                if self.connection is None:
                    self.connect()
                self.connection.request(
                    "GET",
                    self.path,
                    headers={
                        "Range": f"bytes={range_header}",
                        "User-Agent": "female-reproductive-pqtl-research/1.0",
                        "Connection": "keep-alive",
                    },
                )
                response = self.connection.getresponse()
                data = response.read()
                if response.status != 206:
                    raise RuntimeError(
                        f"Server ignored byte ranges; status={response.status}"
                    )
                content_type = response.getheader("Content-Type", "")
                if len(ranges) == 1 and not content_type.startswith("multipart/"):
                    return [data]
                message = email.parser.BytesParser(policy=email.policy.default).parsebytes(
                    (
                        f"Content-Type: {content_type}\r\n"
                        "MIME-Version: 1.0\r\n\r\n"
                    ).encode("ascii")
                    + data
                )
                parts = [part.get_payload(decode=True) for part in message.iter_parts()]
                if len(parts) != len(ranges):
                    raise RuntimeError(
                        f"Requested {len(ranges)} ranges but received {len(parts)} parts"
                    )
                return parts
            except Exception:
                self.close()
                if attempt == retries:
                    raise
                time.sleep(min(2**attempt, 10))
        raise AssertionError("unreachable")


def decompress_complete_bgzf_blocks(data: bytes) -> bytes:
    output = io.BytesIO()
    cursor = 0
    while cursor + 18 <= len(data):
        if data[cursor : cursor + 3] != b"\x1f\x8b\x08":
            raise ValueError(f"Range does not start on a BGZF block at byte {cursor}")
        block_size = struct.unpack("<H", data[cursor + 16 : cursor + 18])[0] + 1
        if cursor + block_size > len(data):
            break
        output.write(gzip.decompress(data[cursor : cursor + block_size]))
        cursor += block_size
    return output.getvalue()


def fetch_batch(url: str, ranges: list[tuple[int, int]]) -> list[bytes]:
    client = RangeClient(url)
    try:
        return client.fetch_many(ranges)
    finally:
        client.close()


def load_targets(path: Path, limit: int = 0) -> tuple[dict[tuple[str, int], set[str]], int]:
    targets: dict[tuple[str, int], set[str]] = {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        for index, row in enumerate(csv.DictReader(handle), start=1):
            if limit and index > limit:
                break
            chromosome = row.get("grch38_chromosome") or row["variant_chromosome"]
            if chromosome not in {str(i) for i in range(1, 23)}:
                continue
            position = row.get("grch38_position") or row["variant_position"]
            key = (chromosome, int(position))
            targets.setdefault(key, set()).add(row["rsid"])
    return targets, sum(len(rsids) for rsids in targets.values())


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Fetch sparse GWAS rows using a local tabix index and HTTP byte ranges."
    )
    parser.add_argument("--url", required=True)
    parser.add_argument("--index", required=True, type=Path)
    parser.add_argument("--targets", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--ranges-per-request", type=int, default=20)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    targets, target_count = load_targets(args.targets, args.limit)
    index = TabixIndex(args.index)
    byte_ranges: list[tuple[int, int]] = []
    for chromosome, position in targets:
        for virtual_begin, virtual_end in index.chunks(chromosome, position):
            block_begin = virtual_begin >> 16
            block_end = virtual_end >> 16
            # One maximum-size BGZF block beyond the indexed end guarantees
            # that the final indexed block is complete.
            byte_ranges.append((block_begin, block_end + 65535))
    byte_ranges = merge_ranges(byte_ranges)

    matched: set[str] = set()
    downloaded = 0
    range_batches = [
        byte_ranges[start : start + args.ranges_per_request]
        for start in range(0, len(byte_ranges), args.ranges_per_request)
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = {
            executor.submit(fetch_batch, args.url, batch): batch_number
            for batch_number, batch in enumerate(range_batches, start=1)
        }
        completed = 0
        for future in concurrent.futures.as_completed(futures):
            batch_number = futures[future]
            payloads = future.result()
            completed += 1
            print(
                f"completed request {completed}/{len(range_batches)} "
                f"(batch {batch_number})",
                flush=True,
            )
            for compressed in payloads:
                downloaded += len(compressed)
                text = decompress_complete_bgzf_blocks(compressed).decode(
                    "utf-8", errors="replace"
                )
                for line in text.splitlines():
                    fields = line.split("\t")
                    if len(fields) < len(GWAS_COLUMNS) or not fields[1].isdigit():
                        continue
                    key = (fields[0], int(fields[1]))
                    wanted_rsids = targets.get(key)
                    if wanted_rsids and (
                        fields[8] in wanted_rsids or fields[9] in wanted_rsids
                    ):
                        matched.add(line)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.output, "wt", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(GWAS_COLUMNS) + "\n")
        for line in sorted(
            matched,
            key=lambda value: (int(value.split("\t", 2)[0]), int(value.split("\t", 2)[1])),
        ):
            handle.write(line + "\n")

    print(
        f"targets={target_count}; byte_ranges={len(byte_ranges)}; "
        f"downloaded_bytes={downloaded}; matched_rows={len(matched)}; output={args.output}"
    )


if __name__ == "__main__":
    main()
