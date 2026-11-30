from __future__ import annotations

import argparse
import csv
import subprocess
import sys
import time
import urllib.request
from datetime import datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data" / "disease_manifest.csv"
TARGETS = ROOT / "data" / "derived" / "ukb_ppp_cis_sentinels_grch38.csv"
INDEX_DIR = ROOT / "data" / "raw" / "gwas_indexes"
RAW_DIR = ROOT / "data" / "derived" / "outcome_sparse_raw"
JOINED_DIR = ROOT / "data" / "derived" / "sentinel_outcomes"
STATUS = ROOT / "data" / "results" / "sparse_fetch_status.csv"


def download(url: str, destination: Path, retries: int = 4) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_suffix(destination.suffix + ".part")
    for attempt in range(1, retries + 1):
        try:
            request = urllib.request.Request(
                url,
                headers={"User-Agent": "female-reproductive-pqtl-research/1.0"},
            )
            with urllib.request.urlopen(request, timeout=120) as response, temporary.open(
                "wb"
            ) as output:
                while block := response.read(1024 * 1024):
                    output.write(block)
            temporary.replace(destination)
            return
        except Exception:
            if attempt == retries:
                raise
            time.sleep(min(2**attempt, 10))


def append_status(row: dict[str, str]) -> None:
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    exists = STATUS.exists()
    with STATUS.open("a", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["timestamp", "accession", "trait", "status", "detail"],
        )
        if not exists:
            writer.writeheader()
        writer.writerow(row)


def run(command: list[str]) -> None:
    subprocess.run(command, cwd=ROOT, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Resume sparse pQTL-outcome extraction.")
    parser.add_argument("--tier", choices=["primary", "all"], default="primary")
    parser.add_argument("--max-new", type=int, default=0)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--ranges-per-request", type=int, default=20)
    args = parser.parse_args()

    with MANIFEST.open("r", encoding="utf-8-sig", newline="") as handle:
        outcomes = list(csv.DictReader(handle))
    if args.tier == "primary":
        outcomes = [row for row in outcomes if row["in_primary"].lower() == "true"]

    new_count = 0
    for outcome in outcomes:
        accession = outcome["accession"]
        joined = JOINED_DIR / f"{accession}.tsv.gz"
        if joined.exists() and joined.stat().st_size > 20:
            print(f"Skipping completed {accession}: {outcome['trait']}", flush=True)
            continue
        if args.max_new and new_count >= args.max_new:
            break
        new_count += 1
        raw = RAW_DIR / f"{accession}_sparse.tsv.gz"
        index = INDEX_DIR / f"{accession}.h.tsv.gz.tbi"
        base = outcome["summary_stats_base"]
        data_url = f"{base}/harmonised/{accession}.h.tsv.gz"
        index_url = f"{data_url}.tbi"
        print(f"[{new_count}] {accession}: {outcome['trait']}", flush=True)
        try:
            if not index.exists() or index.stat().st_size == 0:
                print(f"Downloading index: {index_url}", flush=True)
                download(index_url, index)
            run(
                [
                    sys.executable,
                    str(ROOT / "scripts" / "00_sparse_tabix_fetch.py"),
                    "--url",
                    data_url,
                    "--index",
                    str(index),
                    "--targets",
                    str(TARGETS),
                    "--output",
                    str(raw),
                    "--workers",
                    str(args.workers),
                    "--ranges-per-request",
                    str(args.ranges_per_request),
                ]
            )
            run(
                [
                    sys.executable,
                    str(ROOT / "scripts" / "00_join_sentinel_outcome.py"),
                    "--accession",
                    accession,
                    "--exposure",
                    str(TARGETS),
                    "--outcome",
                    str(raw),
                    "--manifest",
                    str(MANIFEST),
                    "--output",
                    str(joined),
                ]
            )
            append_status(
                {
                    "timestamp": datetime.now().isoformat(timespec="seconds"),
                    "accession": accession,
                    "trait": outcome["trait"],
                    "status": "complete",
                    "detail": f"joined_bytes={joined.stat().st_size}",
                }
            )
        except Exception as error:
            append_status(
                {
                    "timestamp": datetime.now().isoformat(timespec="seconds"),
                    "accession": accession,
                    "trait": outcome["trait"],
                    "status": "failed",
                    "detail": repr(error),
                }
            )
            print(f"FAILED {accession}: {error!r}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
