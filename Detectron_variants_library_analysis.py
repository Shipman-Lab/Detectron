#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import os
import pandas as pd
from Bio.Seq import Seq
from Bio import SeqIO
from collections import Counter
from tqdm import tqdm  # For progress bar
from multiprocessing import Pool, cpu_count

# File paths for multiple FASTQ files and their corresponding outputs
files = [
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_097/msPSW_02_097_S97_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/144_replicate_1_RT_DNA_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_098/msPSW_02_098_S98_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/145_replicate_1_RT_DNA_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_099/msPSW_02_099_S99_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/145_replicate_1_plasmid_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_100/msPSW_02_100_S100_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/145_replicate_1_plasmid_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_101/msPSW_02_101_S101_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/144_replicate_2_RT_DNA_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_102/msPSW_02_102_S102_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/145_replicate_2_RT_DNA_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_103/msPSW_02_103_S103_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/144_replicate_2_plasmid_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_104/msPSW_02_104_S104_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/145_replicate_2_plasmid_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_105/msPSW_02_105_S105_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/144_replicate_3_RT_DNA_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_106/msPSW_02_106_S106_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/145_replicate_3_RT_DNA_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_107/msPSW_02_107_S107_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/144_replicate_3_plasmid_barcode_analysis_output.csv"
    },
    {
        "fastq_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/msPSW_02_2024_12_13/BCLConvert_12_13_2024/msPSW_02_108/msPSW_02_108_S108_L001_R1_001.fastq",
        "output_file": "/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/145_replicate_3_plasmid_barcode_analysis_output.csv"
    }
]

# Load barcodes from Excel file
def load_barcodes_from_excel(file_path, sheet_name='Sheet1'):
    # Read Excel file
    df = pd.read_excel(file_path, sheet_name=sheet_name)
    # Assuming barcodes are in the second column
    barcodes = df.iloc[:, 1].dropna().astype(str).str.upper().tolist()  # Convert to uppercase for consistency
    return barcodes

barcode_file = '/Users/jhan/Desktop/Projects/1_Toehold_switch/Toehold_python_codes/Full_barcodes_list.xlsx'
barcodes = load_barcodes_from_excel(barcode_file)

# Function to process a chunk of records
def process_chunk(records):
    local_counts = Counter()
    for record in records:
        reverse_complement = str(Seq(record.seq).reverse_complement()).upper()
        for idx, barcode in enumerate(barcodes, start=1):
            if barcode in reverse_complement:
                local_counts[idx] += 1
                break
    return local_counts

# Multiprocessing function
def process_fastq_in_chunks(fastq_path, chunk_size):
    total_records = sum(1 for _ in SeqIO.parse(fastq_path, "fastq"))
    barcode_counts = Counter()

    with tqdm(total=total_records, desc=f"Processing {os.path.basename(fastq_path)}") as pbar:
        with Pool(cpu_count()) as pool:
            reader = SeqIO.parse(fastq_path, "fastq")
            results = []

            while True:
                chunk = list(next(reader, None) for _ in range(chunk_size))
                chunk = [r for r in chunk if r is not None]

                if not chunk:
                    break

                results.append(pool.apply_async(process_chunk, args=(chunk,)))
                pbar.update(len(chunk))

            # Collect results with progress bar
            with tqdm(total=len(results), desc=f"Collecting Results for {os.path.basename(fastq_path)}") as collect_pbar:
                for result in results:
                    barcode_counts.update(result.get())
                    collect_pbar.update(1)

            return barcode_counts

if __name__ == '__main__':
    # Process each FASTQ file
    chunk_size = 1000  # Larger chunk size for full processing

    for file_info in files:
        fastq_file = file_info['fastq_file']
        output_file = file_info['output_file']

        print(f"Processing {fastq_file}...")
        barcode_counts = process_fastq_in_chunks(fastq_file, chunk_size)

        # Prepare output DataFrame
        barcode_numbers = list(range(1, len(barcodes) + 1))
        number_of_reads = [barcode_counts.get(i, 0) for i in barcode_numbers]

        output_df = pd.DataFrame({
            'Barcode Number': barcode_numbers,
            'Number of Reads': number_of_reads
        })

        # Save to CSV
        output_df.to_csv(output_file, index=False)

        print(f"Analysis complete. Results saved to {output_file}")

