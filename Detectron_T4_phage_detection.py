#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Analysis 2 (ALL 1–48 samples) for Nanopore inner barcodes.
- Scans /fastq_pass/barcodeXX folders for each sample.
- Counts ONLY reads mapping uniquely to one category (drops ambiguous/unassigned).
- Parallel across files; tqdm progress bar with ETA.
- Outputs: 20251117_T4_mixed_summary_filtered_all48_2.xlsx

Run:
  python 20251117_T4_analysis_filtered_all48_2.py \
    --base "/Users/jhan/Desktop/Projects/1_Toehold_switch/Data/Nextseq_mixed_culture_Detectron/npJH_251117_2/fastq_pass" \
    --threads 8
"""

import argparse
import gzip
import os
from glob import glob
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd
from tqdm import tqdm

# -----------------------------
# Sample table (1..48)  -> (Description, outer barcode #)
# -----------------------------
SAMPLES = {
    1:  ("1-No_infection", 1),
    2:  ("1-T4_moi_5_Cm_No_harvest_60m", 9),
    3:  ("1-T4_moi_5_Cm_10m_harvest_60m", 17),
    4:  ("1-T4_moi_5_Cm_15m_harvest_60m", 25),
    5:  ("1-T4_moi_5_Cm_20m_harvest_60m", 33),
    6:  ("1-T4_moi_5_Cm_25m_harvest_60m", 41),
    7:  ("1-T4_moi_5_Cm_30m_harvest_60m", 49),
    8:  ("1-T4_moi_5_Cm_35m_harvest_60m", 57),
    9:  ("2-No_infection", 2),
    10: ("2-T4_moi_5_Cm_No_harvest_60m", 10),
    11: ("2-T4_moi_5_Cm_10m_harvest_60m", 18),
    12: ("2-T4_moi_5_Cm_15m_harvest_60m", 26),
    13: ("2-T4_moi_5_Cm_20m_harvest_60m", 34),
    14: ("2-T4_moi_5_Cm_25m_harvest_60m", 42),
    15: ("2-T4_moi_5_Cm_30m_harvest_60m", 50),
    16: ("2-T4_moi_5_Cm_35m_harvest_60m", 58),
    17: ("3-No_infection", 3),
    18: ("3-T4_moi_5_Cm_No_harvest_60m", 11),
    19: ("3-T4_moi_5_Cm_10m_harvest_60m", 19),
    20: ("3-T4_moi_5_Cm_15m_harvest_60m", 27),
    21: ("3-T4_moi_5_Cm_20m_harvest_60m", 35),
    22: ("3-T4_moi_5_Cm_25m_harvest_60m", 43),
    23: ("3-T4_moi_5_Cm_30m_harvest_60m", 51),
    24: ("3-T4_moi_5_Cm_35m_harvest_60m", 59),
    25: ("P-1-No_infection", 4),
    26: ("P-1-T4_moi_5_Cm_No_harvest_60m", 12),
    27: ("P-1-T4_moi_5_Cm_10m_harvest_60m", 20),
    28: ("P-1-T4_moi_5_Cm_15m_harvest_60m", 28),
    29: ("P-1-T4_moi_5_Cm_20m_harvest_60m", 36),
    30: ("P-1-T4_moi_5_Cm_25m_harvest_60m", 44),
    31: ("P-1-T4_moi_5_Cm_30m_harvest_60m", 52),
    32: ("P-1-T4_moi_5_Cm_35m_harvest_60m", 60),
    33: ("P-2-No_infection", 5),
    34: ("P-2-T4_moi_5_Cm_No_harvest_60m", 13),
    35: ("P-2-T4_moi_5_Cm_10m_harvest_60m", 21),
    36: ("P-2-T4_moi_5_Cm_15m_harvest_60m", 29),
    37: ("P-2-T4_moi_5_Cm_20m_harvest_60m", 37),
    38: ("P-2-T4_moi_5_Cm_25m_harvest_60m", 45),
    39: ("P-2-T4_moi_5_Cm_30m_harvest_60m", 53),
    40: ("P-2-T4_moi_5_Cm_35m_harvest_60m", 61),
    41: ("P-3-No_infection", 6),
    42: ("P-3-T4_moi_5_Cm_No_harvest_60m", 14),
    43: ("P-3-T4_moi_5_Cm_10m_harvest_60m", 22),
    44: ("P-3-T4_moi_5_Cm_15m_harvest_60m", 30),
    45: ("P-3-T4_moi_5_Cm_20m_harvest_60m", 38),
    46: ("P-3-T4_moi_5_Cm_25m_harvest_60m", 46),
    47: ("P-3-T4_moi_5_Cm_30m_harvest_60m", 54),
    48: ("P-3-T4_moi_5_Cm_35m_harvest_60m", 62),
}

def bc_folder(num: int) -> str:
    return f"barcode{num:02d}"

# -----------------------------
# Analysis 2 barcode sets (both strands given)
# -----------------------------
TOKENS = {
    "wt": [b"TCGCCTGA", b"TCAGGCGA"],
    "T4": [b"CCACTGGA", b"TCCAGTGG"],
    "T5": [b"GTGTAAGG", b"CCTTACAC"],
    "T7": [b"GCCTTCTA", b"TAGAAGGC"],
}

CATS = list(TOKENS.keys())

# -----------------------------
# FASTQ reader (works for .fastq or .fastq.gz)
# -----------------------------
def iter_fastq_seqs(path: str):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="ignore") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline()
            fh.readline()  # +
            q = fh.readline()
            if not q:
                break
            yield seq.strip()

def classify_unique(seq_str: str) -> str | None:
    """Return category name if exactly one category hits; else None (ambiguous or none)."""
    s = seq_str.encode("ascii", "ignore")
    hits = [cat for cat in CATS if any(tok in s for tok in TOKENS[cat])]
    if len(hits) == 1:
        return hits[0]
    return None  # drop ambiguous / unassigned

# -----------------------------
# Worker (top-level: picklable)
# -----------------------------
def process_file(job):
    """job = (sample_id, file_path). Return (sample_id, Counter)."""
    sid, fpath = job
    c = Counter()
    for seq in iter_fastq_seqs(fpath):
        cat = classify_unique(seq)
        if cat is not None:
            c[cat] += 1
    return sid, c

# -----------------------------
# Main
# -----------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True, help="Path to fastq_pass folder")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", default="20251117_T4_mixed_summary_filtered_all48_2.xlsx")
    args = ap.parse_args()

    # Build job list: (sample_id, file_path) for each sample's barcode folder
    jobs = []
    sample_files = defaultdict(list)

    for sid in range(1, 49):  # 1..48 inclusive
        desc, bcnum = SAMPLES[sid]
        folder = os.path.join(args.base, bc_folder(bcnum))
        fastqs = sorted(glob(os.path.join(folder, "*.fastq.gz")) + glob(os.path.join(folder, "*.fastq")))
        sample_files[sid] = fastqs
        for fp in fastqs:
            jobs.append((sid, fp))

    # Parallel process with progress bar
    agg = {sid: Counter() for sid in range(1, 49)}
    with ProcessPoolExecutor(max_workers=args.threads) as ex:
        futures = [ex.submit(process_file, job) for job in jobs]
        for fut in tqdm(as_completed(futures), total=len(futures), desc="Processing files", unit="file"):
            sid, cnt = fut.result()
            agg[sid].update(cnt)

    # Build DataFrame
    rows = []
    for sid in range(1, 49):
        desc, bcnum = SAMPLES[sid]
        counts = agg[sid]
        total_kept = sum(counts.values())  # ONLY unique reads
        row = {
            "sample_id": sid,
            "description": desc,
            "outer_barcode_num": bcnum,
            "outer_folder": bc_folder(bcnum),
            "files": len(sample_files[sid]),
            "total_kept_reads": total_kept,
        }
        for cat in CATS:
            row[cat] = counts.get(cat, 0)
        # fractions over kept reads
        denom = max(1, total_kept)
        for cat in CATS:
            row[f"{cat}_frac"] = row[cat] / denom
        rows.append(row)

    df = pd.DataFrame(rows).sort_values("sample_id").reset_index(drop=True)

    # Save
    with pd.ExcelWriter(args.out, engine="xlsxwriter") as xw:
        df.to_excel(xw, index=False, sheet_name="summary")

    print(f"Done. Wrote {args.out} with {len(df)} rows.")

if __name__ == "__main__":
    main()
