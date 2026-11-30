#!/usr/bin/env python3
"""Stream an unsorted remote GWAS-SSF gzip and retain one genomic region only."""

import argparse
import csv
import gzip
import io
import json
import sys
import time
import urllib.request
from pathlib import Path


class CountingReader:
    def __init__(self, raw):
        self.raw = raw
        self.n = 0

    def read(self, size=-1):
        chunk = self.raw.read(size)
        self.n += len(chunk)
        return chunk

    def readable(self):
        return True


def choose(fieldnames, names):
    lookup = {x.lower().lstrip("#"): x for x in fieldnames}
    for name in names:
        if name.lower() in lookup:
            return lookup[name.lower()]
    raise KeyError(f"None of {names} found in fields: {fieldnames}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--accession", required=True)
    ap.add_argument("--url", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chrom", default="11")
    ap.add_argument("--start", type=int, default=29_731_014)
    ap.add_argument("--end", type=int, default=30_735_261)
    args = ap.parse_args()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(args.url, headers={"User-Agent": "Mozilla/5.0 CodexGWAS/1.0"})
    started = time.time()
    rows_seen = rows_kept = 0
    with urllib.request.urlopen(request, timeout=120) as response:
        counted = CountingReader(response)
        with gzip.GzipFile(fileobj=counted, mode="rb") as gz:
            text = io.TextIOWrapper(gz, encoding="utf-8", errors="replace", newline="")
            reader = csv.DictReader(text, delimiter="\t")
            if not reader.fieldnames:
                raise RuntimeError("Missing GWAS header")
            chr_col = choose(reader.fieldnames, ["chromosome", "chrom", "chr"])
            pos_col = choose(reader.fieldnames, ["base_pair_location", "position", "pos", "bp"])
            with gzip.open(out, "wt", encoding="utf-8", newline="") as target:
                writer = csv.DictWriter(target, fieldnames=reader.fieldnames, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                next_report = 250 * 1024 * 1024
                for row in reader:
                    rows_seen += 1
                    chrom = row.get(chr_col, "").lower().removeprefix("chr")
                    try:
                        pos = int(row.get(pos_col, ""))
                    except ValueError:
                        continue
                    if chrom == args.chrom.lower().removeprefix("chr") and args.start <= pos <= args.end:
                        writer.writerow(row)
                        rows_kept += 1
                    if counted.n >= next_report:
                        elapsed = max(time.time() - started, 0.01)
                        print(
                            f"{args.accession}: {counted.n / 2**20:.0f} MiB compressed, "
                            f"{rows_seen:,} rows, {rows_kept:,} retained, "
                            f"{counted.n / 2**20 / elapsed:.1f} MiB/s",
                            file=sys.stderr,
                            flush=True,
                        )
                        next_report += 250 * 1024 * 1024

    metadata = {
        "accession": args.accession,
        "url": args.url,
        "chrom": args.chrom,
        "start": args.start,
        "end": args.end,
        "compressed_bytes_streamed": counted.n,
        "rows_seen": rows_seen,
        "rows_kept": rows_kept,
        "elapsed_seconds": round(time.time() - started, 3),
        "output": str(out),
    }
    meta_out = out.with_suffix(out.suffix + ".json")
    meta_out.write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(json.dumps(metadata))


if __name__ == "__main__":
    main()
