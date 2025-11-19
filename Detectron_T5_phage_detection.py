import os
import glob
import gzip
from collections import defaultdict
from Bio import SeqIO
import pandas as pd

# --------- Paths ---------
data_dir = "/Users/jhan/Desktop/Projects/1_Toehold_switch/Data/Nextseq_mixed_culture_Detectron/20251014_re"
output_excel = os.path.join(data_dir, "20251014_mixed_culture_summary_S1_S9_re.xlsx")

# --------- Mapping: file prefix → sample name ---------
# Only the short prefix is needed; any filename containing this prefix will be used.
file_mapping = {
    "msRSP_05_001": "1-Mixed_moi_0_Cm_10m_harvest_60m",
    "msRSP_05_002": "1-Mixed_T5_moi_5_Cm_20m_harvest_60m",
    "msRSP_05_004": "2-Mixed_moi_0_60m",
    "msRSP_05_005": "2-Mixed_T5_moi_5_Cm_20m_harvest_60m",
    "msRSP_05_007": "3-Mixed_moi_0_60m",
    "msRSP_05_008": "3-Mixed_T5_moi_5_Cm_20m_harvest_60m",
}

# --------- Barcode sequences (forward and reverse complement) ---------
barcodes = {
    "wt": ["TCGCCTGA", "TCAGGCGA"],
    "T4": ["CCACTGGA", "TCCAGTGG"],
    "T5": ["GTGTAAGG", "CCTTACAC"],
    "T7": ["GCCTTCTA", "TAGAAGGC"]
}

# Initialize results: {barcode: {sample_name: count}}
results = {barcode: {} for barcode in barcodes}

# Keep desired column order once at the end
ordered_samples = list(file_mapping.values())

# --------- Processing ---------
for prefix, sample_name in file_mapping.items():
    print(f"\nProcessing {sample_name} (prefix: {prefix})...")

    # Find all matching R1 and R2 files that contain the prefix anywhere in the name
    r1_files = glob.glob(os.path.join(data_dir, f"*{prefix}*R1*.fastq.gz"))
    r2_files = glob.glob(os.path.join(data_dir, f"*{prefix}*R2*.fastq.gz"))
    matched_files = r1_files + r2_files

    if not matched_files:
        print(f"  ⚠️  No FASTQ files found for prefix '{prefix}'.")
        # Fill zeros for this sample
        for bc in barcodes:
            results[bc][sample_name] = 0
        continue

    # Count per sample
    sample_counts = defaultdict(int)

    # Iterate through all matched files
    for fastq_path in matched_files:
        print(f"  Reading: {os.path.basename(fastq_path)}")
        with gzip.open(fastq_path, "rt") as handle:
            for record in SeqIO.parse(handle, "fastq"):
                # Search within reverse complement (keeps your original logic)
                rev_seq = str(record.seq.reverse_complement())

                # Count a read at most once (first matching barcode wins)
                matched_any = False
                for barcode_name, variants in barcodes.items():
                    # If any variant substring is present, count and stop checking this read
                    if any(variant in rev_seq for variant in variants):
                        sample_counts[barcode_name] += 1
                        matched_any = True
                        break
                # If you want to debug unmatched reads, you could inspect matched_any here

    # Store counts (default to 0 if missing)
    for bc in barcodes:
        results[bc][sample_name] = int(sample_counts.get(bc, 0))

# --------- Make DataFrame ---------
df = pd.DataFrame(results).T  # index: barcode, columns: sample_name (unordered)
# Ensure all expected samples are present as columns
for s in ordered_samples:
    if s not in df.columns:
        df[s] = 0
df = df[ordered_samples]  # reorder columns
df.index.name = "Barcode"

# --------- Save ---------
os.makedirs(data_dir, exist_ok=True)
df.to_excel(output_excel)
print("\n✅ Done.")
print(f"✅ Saved to: {output_excel}")

