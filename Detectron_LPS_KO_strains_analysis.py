#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Fast Nanopore inner-barcode counter with multiprocessing + progress bar.

Usage example:
  python 20251110_nanopore_analysis_fast.py \
      --base "/Users/jhan/Desktop/Projects/1_Toehold_switch/Data/Nextseq_mixed_culture_Detectron/20251110_JH/fastq_pass" \
      --threads 8

Outputs:
  - 20251110_LPS_KO_mixed_summary.xlsx
"""

import argparse
import gzip
import os
from glob import glob
from collections import Counter, defaultdict
from functools import partial
import multiprocessing as mp

import pandas as pd
from tqdm import tqdm

# --------------------------
# Sample table (Sample # → (Description, outer barcode #))
# --------------------------
SAMPLES = {
    22: ("(8 strains) 1-Keio_mixed_T7_moi_0_Cm_10m_harvest_60m", 74),
    23: ("(8 strains) 1-Keio_mixed_T7_moi_5_Cm_10m_harvest_60m", 82),
    24: ("(8 strains) 2-Keio_mixed_T7_moi_0_Cm_10m_harvest_60m", 90),
    25: ("(8 strains) 2-Keio_mixed_T7_moi_5_Cm_10m_harvest_60m", 3),
    26: ("(8 strains) 3-Keio_mixed_T7_moi_0_Cm_10m_harvest_60m", 11),
    27: ("(8 strains) 3-Keio_mixed_T7_moi_5_Cm_10m_harvest_60m", 19),
    49: ("P-(8 strains) 1-Keio_mixed_T7_moi_0_Cm_10m_harvest_60m", 77),
    50: ("P-(8 strains) 1-Keio_mixed_T7_moi_5_Cm_10m_harvest_60m", 85),
    51: ("P-(8 strains) 2-Keio_mixed_T7_moi_0_Cm_10m_harvest_60m", 93),
    52: ("P-(8 strains) 2-Keio_mixed_T7_moi_5_Cm_10m_harvest_60m", 6),
    53: ("P-(8 strains) 3-Keio_mixed_T7_moi_0_Cm_10m_harvest_60m", 14),
    54: ("P-(8 strains) 3-Keio_mixed_T7_moi_5_Cm_10m_harvest_60m", 22),
}

# --------------------------
# Inner barcode definitions
# --------------------------
BARCODES_ANALYSIS1 = {
    "wt":       ["GCCTTCTA", "TAGAAGGC"],
    "rfaG":     ["CGCGTAAT", "ATTACGCG"],
    "rfaD":     ["CCACTGGA", "TCCAGTGG"],
    "rfaC":     ["GTGTAAGG", "CCTTACAC"],
    "wt_con":   ["GCCTACCG", "CGGTAGGC"],
    "rfaG_con": ["TCCTGCGT", "ACGCAGGA"],
    "rfaD_con": ["CTGGGTAC", "GTACCCAG"],
    "rfaC_con": ["TGAAGGAC", "GTCCTTCA"],
}


# ---------- fast 8-mer index ----------
def build_kmer_index(barcode_def, k=8):
    """
    Build dict: kmer(str) -> set(categories).
    If a kmer belongs to multiple categories, the set will have >1 items.
    """
    idx = defaultdict(set)
    for cat, kmers in barcode_def.items():
        for kmer in kmers:
            if len(kmer) != k:
                raise ValueError(f"Expected {k}-mer, got '{kmer}' (len={len(kmer)}) in category '{cat}'")
            idx[kmer].add(cat)
    return idx

def classify_seq_by_kmer(seq, kmer_index, k=8):
    """
    Slide a window of size k; collect categories hit by any k-mer.
    Returns one of: a single category (str), 'ambiguous', or 'unassigned'.
    """
    hits = set()
    L = len(seq)
    if L < k:
        return "unassigned"
    # Tight loop; avoid method calls inside
    km = kmer_index
    for i in range(0, L - k + 1):
        s = seq[i:i+k]
        if s in km:
            cats = km[s]
            if len(cats) > 1:
                return "ambiguous"  # this kmer itself is ambiguous
            # cats has length 1
            c = next(iter(cats))
            hits.add(c)
            if len(hits) > 1:
                return "ambiguous"
    if len(hits) == 1:
        return next(iter(hits))
    return "unassigned"

def iter_fastq_sequences(file_path):
    """Yield sequences from .fastq or .fastq.gz quickly."""
    if file_path.endswith(".gz"):
        opener = gzip.open
        mode = "rt"
    else:
        opener = open
        mode = "r"
    with opener(file_path, mode, encoding="utf-8", errors="ignore") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip()
            plus = fh.readline()
            qual = fh.readline()
            if not qual:
                break
            yield seq

def process_one_file(args):
    """
    Worker for a single fastq file.
    Returns: (sample_id, Counter)
    """
    file_path, sample_id, kmer_index = args
    c = Counter()
    total = 0
    try:
        for seq in iter_fastq_sequences(file_path):
            total += 1
            cat = classify_seq_by_kmer(seq, kmer_index)
            c[cat] += 1
    except Exception as e:
        c["_error_file"] += 1
        c["_error_msg"] = str(e)
    c["total_reads"] = total
    return sample_id, c

def folder_for_barcode_num(bc_num: int) -> str:
    return f"barcode{bc_num:02d}"

def list_fastqs_in_folder(folder):
    return sorted(glob(os.path.join(folder, "*.fastq.gz")) + glob(os.path.join(folder, "*.fastq")))

def run_analysis(sample_ids, base_dir, barcode_def, threads, out_xlsx, analysis_name="analysis"):
    """
    Parallel per-file processing with progress bar; aggregate to per-sample.
    """
    # Build kmer index
    kmer_index = build_kmer_index(barcode_def, k=8)

    # Map sample → outer folder → files
    jobs = []
    sample_meta = {}
    for sid in sample_ids:
        desc, outer_bc = SAMPLES[sid]
        folder = os.path.join(base_dir, folder_for_barcode_num(outer_bc))
        files = list_fastqs_in_folder(folder)
        sample_meta[sid] = {
            "description": desc,
            "outer_barcode_num": outer_bc,
            "outer_folder": folder_for_barcode_num(outer_bc),
            "folder_path": folder,
            "n_files": len(files)
        }
        if not os.path.isdir(folder):
            # no folder: inject a warning row later
            continue
        if not files:
            # empty folder: still add a marker later
            continue
        for fp in files:
            jobs.append((fp, sid, kmer_index))

    # Parallel processing with tqdm
    agg = defaultdict(Counter)
    if jobs:
        with mp.get_context("fork" if hasattr(os, "fork") else "spawn").Pool(processes=threads) as pool:
            for sid, cnt in tqdm(
                pool.imap_unordered(process_one_file, jobs, chunksize=1),
                total=len(jobs),
                desc=f"{analysis_name}: processing fastq files",
                unit="file",
                dynamic_ncols=True
            ):
                agg[sid].update(cnt)

    # Build dataframe rows
    rows = []
    for sid in sorted(sample_ids):
        meta = sample_meta.get(sid, {})
        desc = meta.get("description", SAMPLES[sid][0])
        outer_bc = meta.get("outer_barcode_num", SAMPLES[sid][1])
        outer_folder = meta.get("outer_folder", folder_for_barcode_num(outer_bc))
        cnts = agg.get(sid, Counter())

        # Folder/file warnings
        folder_path = os.path.join(base_dir, folder_for_barcode_num(outer_bc))
        missing_folder = 0
        no_fastq = 0
        if not os.path.isdir(folder_path):
            missing_folder = 1
        elif sample_meta.get(sid, {}).get("n_files", 0) == 0:
            no_fastq = 1

        row = {
            "sample_id": sid,
            "description": desc,
            "outer_barcode_num": outer_bc,
            "outer_folder": outer_folder,
            "total_reads": cnts.get("total_reads", 0),
            "ambiguous": cnts.get("ambiguous", 0),
            "unassigned": cnts.get("unassigned", 0),
            "_warning_no_fastq": no_fastq,
            "_error_missing_folder": missing_folder,
            "_error_file": cnts.get("_error_file", 0),
        }
        # category counts
        for cat in barcode_def.keys():
            row[cat] = cnts.get(cat, 0)

        # fractions
        denom = max(1, row["total_reads"])
        for cat in barcode_def.keys():
            row[f"{cat}_frac"] = row[cat] / denom
        row["ambiguous_frac"] = row["ambiguous"] / denom
        row["unassigned_frac"] = row["unassigned"] / denom

        rows.append(row)

    df = pd.DataFrame(rows)
    # Order columns nicely
    cat_cols = list(barcode_def.keys())
    frac_cols = [f"{c}_frac" for c in cat_cols] + ["ambiguous_frac", "unassigned_frac"]
    meta_cols = [
        "sample_id", "description", "outer_barcode_num", "outer_folder",
        "total_reads", "ambiguous", "unassigned", "_warning_no_fastq",
        "_error_missing_folder", "_error_file"
    ]
    df = df[meta_cols + cat_cols + frac_cols].sort_values("sample_id").reset_index(drop=True)

    # Write Excel
    with pd.ExcelWriter(out_xlsx, engine="xlsxwriter") as xw:
        df.to_excel(xw, index=False, sheet_name="summary")

    return df

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", required=True, help="Path to 'fastq_pass' containing barcodeXX folders.")
    parser.add_argument("--out1", default="20251110_LPS_KO_mixed_summary.xlsx", help="Output Excel for Analysis 1")
    parser.add_argument("--threads", type=int, default=os.cpu_count(), help="Worker processes (default: all cores)")
    args = parser.parse_args()

    base_dir = args.base
    threads = max(1, int(args.threads))

    # Analysis 1: samples 22–39, 49–54
    analysis1_samples = list(range(22, 28)) + list(range(49, 55))
    df1 = run_analysis(
        sample_ids=analysis1_samples,
        base_dir=base_dir,
        barcode_def=BARCODES_ANALYSIS1,
        threads=threads,
        out_xlsx=args.out1,
        analysis_name="Analysis1"
    )
    print(f"Wrote {args.out1} with {len(df1)} rows.")


if __name__ == "__main__":
    main()
