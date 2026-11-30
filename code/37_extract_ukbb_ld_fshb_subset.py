#!/usr/bin/env python3
"""Extract a target FSHB LD submatrix from partial UKBB-LD NPZ members."""

import csv
import gzip
import io
import json
import struct
import zlib
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "analysis_cache"
DETAIL_DIR = CACHE / "fshb_coloc_details"


def target_rsids():
    values = set()
    for path in DETAIL_DIR.glob("*_gene_100kb_coloc_snps.tsv.gz"):
        with gzip.open(path, "rt", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rsid = row.get("rsid", "")
                if rsid.startswith("rs"):
                    values.add(rsid)
    if not values:
        raise RuntimeError("No target rsIDs found")
    return values


def parse_local_member(path: Path):
    raw = path.read_bytes()
    if raw[:4] != b"PK\x03\x04":
        raise RuntimeError(f"{path} does not start with a ZIP local header")
    fields = struct.unpack_from("<4s5H3L2H", raw, 0)
    name_len, extra_len = fields[-2:]
    compressed = raw[30 + name_len + extra_len :]
    return compressed


def npy_payload_from_partial_deflate(path: Path, minimum_values: int, stop_row=None):
    compressed = parse_local_member(path)
    inflater = zlib.decompressobj(-15)
    decoded = bytearray()
    header_size = None
    dtype = None
    for start in range(0, len(compressed), 65536):
        decoded.extend(inflater.decompress(compressed[start : start + 65536]))
        if header_size is None and len(decoded) >= 12:
            if decoded[:6] != b"\x93NUMPY":
                raise RuntimeError(f"Invalid NPY stream in {path}")
            major = decoded[6]
            if major == 1:
                header_len = struct.unpack_from("<H", decoded, 8)[0]
                header_size = 10 + header_len
            else:
                header_len = struct.unpack_from("<I", decoded, 8)[0]
                header_size = 12 + header_len
            header_text = bytes(decoded[:header_size]).decode("latin1")
            dtype = np.dtype("<f4" if "'<f4'" in header_text else "<i4")
        if header_size is None or len(decoded) < header_size + 4:
            continue
        n_values = (len(decoded) - header_size) // dtype.itemsize
        array = np.frombuffer(decoded, dtype=dtype, offset=header_size, count=n_values)
        if stop_row is not None:
            positions = np.flatnonzero(array > stop_row)
            if positions.size:
                return array[: int(positions[0])].copy()
        if stop_row is None and n_values >= minimum_values:
            return array[:minimum_values].copy()
        # Release the zero-copy view before extending the backing bytearray.
        del array
    raise RuntimeError(
        f"Compressed prefix {path} yielded too few values; increase the downloaded range"
    )


targets = target_rsids()
meta_path = CACHE / "ukbb_ld_chr11_30000001_33000001.gz"
with gzip.open(meta_path, "rt", newline="") as handle:
    metadata = list(csv.DictReader(handle, delimiter="\t"))

metadata_by_rsid = {}
for index, row in enumerate(metadata):
    metadata_by_rsid.setdefault(row["rsid"], (index, row))

matched = [(metadata_by_rsid[x][0], x, metadata_by_rsid[x][1]) for x in targets if x in metadata_by_rsid]
matched.sort()
if not matched:
    raise RuntimeError("No target rsIDs matched UKBB-LD metadata")
target_indices = np.array([x[0] for x in matched], dtype=np.int32)
target_names = [x[1] for x in matched]
max_index = int(target_indices.max())

rows = npy_payload_from_partial_deflate(
    CACHE / "ukbb_ld_overlap_row_entry.bin", minimum_values=0, stop_row=max_index
)
nnz_needed = rows.size
cols = npy_payload_from_partial_deflate(
    CACHE / "ukbb_ld_overlap_col_prefix.bin", minimum_values=nnz_needed
)
data = npy_payload_from_partial_deflate(
    CACHE / "ukbb_ld_overlap_data_prefix.bin", minimum_values=nnz_needed
)

global_to_local = np.full(len(metadata), -1, dtype=np.int32)
global_to_local[target_indices] = np.arange(len(target_indices), dtype=np.int32)
local_rows = global_to_local[rows]
local_cols = global_to_local[cols]
keep = (local_rows >= 0) & (local_cols >= 0)

n = len(target_indices)
matrix = np.zeros((n, n), dtype=np.float64)
matrix[local_rows[keep], local_cols[keep]] = data[keep]
if not np.allclose(matrix, matrix.T, atol=1e-6):
    # UKBB-LD COO blocks may store only one triangle.
    matrix = matrix + matrix.T - np.diag(np.diag(matrix))
np.fill_diagonal(matrix, 1.0)
matrix = np.clip(matrix, -1.0, 1.0)

symmetry_error = float(np.max(np.abs(matrix - matrix.T)))
eigenvalues = np.linalg.eigvalsh(matrix)

variants_path = CACHE / "ukbb_ld_fshb_100kb_variants.tsv"
with variants_path.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["matrix_index", "rsid", "chromosome", "position", "allele1", "allele2"])
    for local_index, (_, rsid, row) in enumerate(matched):
        writer.writerow([local_index, rsid, row["chromosome"], row["position"], row["allele1"], row["allele2"]])

matrix_path = CACHE / "ukbb_ld_fshb_100kb_matrix.tsv.gz"
with gzip.open(matrix_path, "wt", encoding="utf-8", newline="") as handle:
    handle.write("rsid\t" + "\t".join(target_names) + "\n")
    for rsid, values in zip(target_names, matrix):
        handle.write(rsid + "\t" + "\t".join(f"{x:.8g}" for x in values) + "\n")

qc = {
    "target_rsids": len(targets),
    "matched_rsids": len(matched),
    "missing_rsids": len(targets - set(target_names)),
    "max_global_index": max_index,
    "nnz_prefix_values": int(nnz_needed),
    "retained_sparse_values": int(keep.sum()),
    "symmetry_error": symmetry_error,
    "minimum_eigenvalue": float(eigenvalues[0]),
    "maximum_eigenvalue": float(eigenvalues[-1]),
    "matrix_path": str(matrix_path),
    "variants_path": str(variants_path),
}
(CACHE / "ukbb_ld_fshb_100kb_qc.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")
print(json.dumps(qc, indent=2))
