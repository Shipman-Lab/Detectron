import os
import gzip
from collections import defaultdict
from Bio import SeqIO
import pandas as pd

# Directory containing FASTQ files
data_dir = "/Users/jhan/Desktop/Projects/1_Toehold_switch/Data/Nextseq_mixed_culture_Detectron/20250829"

# Mapping: all .fastq.gz file prefixes map to a sample name
file_mapping = {
    "msRSP_04_083": "mixed-no-infection-replicate-1",
    "msRSP_04_088": "mixed-T7-replicate-1",
    "msPSW_05_132": "mixed-no-infection-replicate-2",
    "msPSW_05_135": "mixed-T7-replicate-2",
    "msPSW_05_148": "mixed-no-infection-replicate-3",
    "msPSW_05_151": "mixed-T7-replicate-3",
}

# Barcode sequences (forward and reverse complement)
barcodes = {
    "wt": ["TCGCCTGA", "TCAGGCGA"],
    "T4": ["CCACTGGA", "TCCAGTGG"],
    "T5": ["GTGTAAGG", "CCTTACAC"],
    "T7": ["GCCTTCTA", "TAGAAGGC"]
}

# Initialize results dictionary
results = {barcode: {} for barcode in barcodes}

# Process each pair of fastq.gz files
for file_prefix, sample_name in file_mapping.items():
    print(f"Processing {sample_name}...")

    # Collect counts for both _1 and _2 reads
    sample_counts = defaultdict(int)

    for suffix in ["", "_2"]:
        fastq_file = f"{file_prefix}{suffix}.fastq.gz"
        fastq_path = os.path.join(data_dir, fastq_file)

        if not os.path.exists(fastq_path):
            print(f"Warning: Missing file {fastq_file}")
            continue

        with gzip.open(fastq_path, "rt") as handle:
            for record in SeqIO.parse(handle, "fastq"):
                rev_seq = str(record.seq.reverse_complement())
                for barcode_name, variants in barcodes.items():
                    for variant in variants:
                        if variant in rev_seq:
                            sample_counts[barcode_name] += 1
                            break  # Avoid double-counting same read

    for barcode in barcodes:
        results[barcode][sample_name] = sample_counts.get(barcode, 0)

# Convert to DataFrame
df = pd.DataFrame(results).T
df = df[file_mapping.values()]  # Ensure correct column order
df.index.name = "Barcode"

# Save to Excel
output_excel = os.path.join(data_dir, "20250829_mixed_culture_summary.xlsx")
df.to_excel(output_excel)
print(f"✅ Saved to: {output_excel}")
