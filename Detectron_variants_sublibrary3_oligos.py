#!/usr/bin/env python
# coding: utf-8

# In[ ]:


from itertools import product
import pandas as pd
import re
import random

# Constants (invariables)
SapI_cut_site_L = 'gctcttc'
SapI_cut_site_L_wo_RE = 'gctattc'
spacing_nt_L = 'a'
ligation_site_L = 'tcg'
trigger_binding_domain = 'ctgggatcaagtacatgtagtgcgc'
BsaI_BsaI_site = 'gcgagagagaccattacaaataggtctcgttgg'
BsaI_BsaI_site_wo_RE = 'gcgagagagacaattacaaataagtctcgttgg'
msd = 'ccaaccaggaaacccgttttttctgacg'
ligation_site_R = 'gct'
spacing_nt_R = 'a'
SapI_cut_site_R = 'gaagagc'
SapI_cut_site_R_wo_RE = 'gaatagc'

# skpp15 sequences
skpp15_sequences = {
    (164, 185): ('cgatcgtgcccacct', 'agttggagcccgcac', '9F', '9R'),
    (186, 207): ('actggtgcgtcgtct', 'ggcgaacacttcccg', '10F', '10R'),
    (208, 229): ('agcgaaaccgtgcgt', 'gggacgcgggagagt', '11F', '11R'),
    (230, 251): ('accggtttccacgca', 'gttcgcgcttggagg', '12F', '12R')
}

# Specific sequences for each length
stem1_sequences = {
    7: 'cacgagc',
    8: 'cacgagca',
    9: 'cacgagcaa',
    10: 'cacgagcaaa',
    11: 'cacgagcaaaa',
    12: 'cacgagcaaaat',
    13: 'cacgagcaaaatg',
    14: 'cacgagcaaaatga',
    15: 'cacgagcaaaatgat',
    16: 'cacgagcaaaatgatg',
    17: 'cacgagcaaaatgatgg',
    18: 'cacgagcaaaatgatggc',
    19: 'cacgagcaaaatgatggcc',
    20: 'cacgagcaaaatgatggcca'
}

bulge_sequences = {
    0: '',
    1: 'g',
    2: 'gg',
    3: 'gga'
}

bulge_prime_sequences = {
    0: '',
    1: 'a',
    2: 'at',
    3: 'atg'
}

stem2_sequences = {
    0: '',
    1: 'a',
    2: 'ta',
    3: 'tta',
    4: 'ttta',
    5: 'cttta',
    6: 'acttta'
}

loop_sequences = {
    12: 'gaacacaccaga',
    15: 'gaacacaacaccaga',
    18: 'gaacacaaacacaccaga',
    21: 'gaacacaacaaacacaccaga',
    24: 'gaacacaacaacaaacacaccaga'
}

unbound_a1_sequences = {
    1: 't',
    2: 'ta',
    3: 'taa',
    4: 'taat'
}

# Function to generate reverse complement of a sequence
def reverse_complement(sequence):
    complement = {'a': 't', 'c': 'g', 'g': 'c', 't': 'a'}
    return ''.join(complement[base] for base in reversed(sequence.lower()))

# Function to generate random nucleotide sequence with GC content < 70%
def generate_random_padding(length):
    if length == 0:
        return ''
    while True:
        sequence = ''.join(random.choices('acgt', k=length))
        gc_content = (sequence.count('g') + sequence.count('c')) / length
        if gc_content < 0.70:
            if not any(exclusion in sequence for exclusion in ['gctcttc', 'gaagagc', 'ggtctc', 'gagacc']):
                return sequence

# Load barcodes
barcodes_file = 'filtered_barcodes_(13bases_hamming4_GC_30_70)_final.txt'
with open(barcodes_file, 'r') as f:
    # Clean each line to remove line numbers and colons
    barcodes = [re.sub(r'^\d+:\s*', '', line.strip().lower()) for line in f]

# Ensure there are enough barcodes in the specified range
if len(barcodes) < 23520:
    raise ValueError("Not enough barcodes available in the file.")

# Slice the barcodes to get the range from 15681 to 23520
barcodes = barcodes[15680:23520]

# Initialize lists to store generated sequences
stem1_list = []
bulge_list = []
stem2_list = []
loop_list = []
stem2_prime_list = []
bulge_prime_list = []
stem1_prime_list = []
unbound_a1_list = []
a2_list = []
full_sequences = []
barcode_list = []
full_sequence_wo_RE_sites_list = []
full_sequence_wo_padding_sequences_list = []
assigned_number_list = []
skpp15_F_primer_list = []
skpp15_F_primer_seq_list = []
skpp15_R_primer_list = []
skpp15_R_primer_seq_list = []
padding_sequences_list = []

# Function to check if specific sequences appear only once (case insensitive)
def validate_sequence(full_sequence, sequences):
    full_sequence_lower = full_sequence.lower()
    for seq in sequences:
        if full_sequence_lower.count(seq.lower()) != 1:
            return False
    return True

# Generate all full sequences without validation
for idx, (stem1_len, bulge_len, stem2_len, loop_len, unbound_a1_len) in enumerate(product(stem1_sequences.keys(), bulge_sequences.keys(), stem2_sequences.keys(), loop_sequences.keys(), unbound_a1_sequences.keys()), start=1):
    # Generate sequences for stem1, bulge, stem2, loop, unbound_a1
    stem1 = stem1_sequences[stem1_len]
    bulge = bulge_sequences[bulge_len]
    stem2 = stem2_sequences[stem2_len]
    loop = loop_sequences[loop_len]
    stem2_prime = reverse_complement(stem2)
    bulge_prime = bulge_prime_sequences[bulge_len]
    stem1_prime = reverse_complement(stem1)
    unbound_a1 = unbound_a1_sequences[unbound_a1_len]
    a2 = reverse_complement(unbound_a1) + stem1 + reverse_complement(bulge_prime) + stem2 + 'tctggtgt'
    
    # Get the barcode for the current index
    barcode = barcodes[idx - 1]  # Use barcodes starting from 15681

    # Combine all components into a single sequence
    core_sequence = (
        SapI_cut_site_L +
        spacing_nt_L +
        ligation_site_L +
        trigger_binding_domain +
        stem1 +
        bulge +
        stem2 +
        loop +
        stem2_prime +
        bulge_prime +
        stem1_prime +
        unbound_a1 +
        BsaI_BsaI_site +
        barcode +
        msd +
        a2 +
        ligation_site_R +
        spacing_nt_R +
        SapI_cut_site_R
    )

    core_length = len(core_sequence)
    skpp15_F, skpp15_R, skpp15_F_primer, skpp15_R_primer = None, None, None, None

    for length_range, (F_seq, R_seq, F_primer, R_primer) in skpp15_sequences.items():
        if length_range[0] <= core_length <= length_range[1]:
            skpp15_F = F_seq
            skpp15_R = R_seq
            skpp15_F_primer = F_primer
            skpp15_R_primer = R_primer
            break

    if skpp15_F is None or skpp15_R is None:
        print(f"Core sequence length {core_length} for index {idx} does not match any skpp15 range.")
        continue

    full_sequence = skpp15_F + core_sequence + skpp15_R

    # Generate full_sequence_wo_RE_sites
    core_sequence_wo_RE_sites = core_sequence.replace(SapI_cut_site_L, SapI_cut_site_L_wo_RE).replace(SapI_cut_site_R, SapI_cut_site_R_wo_RE).replace(BsaI_BsaI_site, BsaI_BsaI_site_wo_RE)
    full_sequence_wo_RE_sites = skpp15_F + core_sequence_wo_RE_sites + skpp15_R

    # Generate full_sequence_wo_padding_sequences
    full_sequence_wo_padding_sequences = full_sequence

    stem1_list.append(stem1)
    bulge_list.append(bulge)
    stem2_list.append(stem2)
    loop_list.append(loop)
    stem2_prime_list.append(stem2_prime)
    bulge_prime_list.append(bulge_prime)
    stem1_prime_list.append(stem1_prime)
    unbound_a1_list.append(unbound_a1)
    a2_list.append(a2)
    full_sequences.append(full_sequence)
    full_sequence_wo_RE_sites_list.append(full_sequence_wo_RE_sites)
    full_sequence_wo_padding_sequences_list.append(full_sequence_wo_padding_sequences)
    barcode_list.append(barcode)  # Assign the barcode
    assigned_number_list.append(idx)  # Keep the assigned number
    skpp15_F_primer_list.append(skpp15_F_primer)
    skpp15_F_primer_seq_list.append(skpp15_F)
    skpp15_R_primer_list.append(skpp15_R_primer)
    skpp15_R_primer_seq_list.append(skpp15_R)

# Add padding to make the full_sequence length 278 and regenerate if exclusion sequences are found
for i in range(len(full_sequences)):
    padding_length = 278 - len(full_sequences[i])
    padding_sequence = generate_random_padding(padding_length)
    skpp15_R_with_padding = skpp15_R_primer_seq_list[i] + padding_sequence

    while any(exclusion in skpp15_R_with_padding for exclusion in ['gctcttc', 'gaagagc', 'ggtctc', 'gagacc']):
        padding_sequence = generate_random_padding(padding_length)
        skpp15_R_with_padding = skpp15_R_primer_seq_list[i] + padding_sequence

    full_sequences[i] += padding_sequence
    full_sequence_wo_RE_sites_list[i] += padding_sequence
    padding_sequences_list.append(padding_sequence)

# Create DataFrame to store sequences
df = pd.DataFrame({
    'assigned_number': assigned_number_list,
    'skkp15_F_primer': skpp15_F_primer_list,
    'skkp15_F_primer_seq': skpp15_F_primer_seq_list,
    'skkp15_R_primer': skpp15_R_primer_list,
    'skkp15_R_primer_seq': skpp15_R_primer_seq_list,
    'stem1': stem1_list,
    'bulge': bulge_list,
    'stem2': stem2_list,
    'loop': loop_list,
    'stem2_prime': stem2_prime_list,
    'bulge_prime': bulge_prime_list,
    'stem1_prime': stem1_prime_list,
    'unbound_a1': unbound_a1_list,
    'BsaI_BsaI_site': [BsaI_BsaI_site] * len(stem1_list),
    'barcode': barcode_list,  # Add the barcodes to the DataFrame
    'msd': [msd] * len(stem1_list),
    'a2': a2_list,
    'full_sequence': full_sequences,
    'full_sequence_wo_RE_sites': full_sequence_wo_RE_sites_list,
    'full_sequence_wo_padding_sequences': full_sequence_wo_padding_sequences_list,
    'padding_sequences': padding_sequences_list
})

# Write to Excel file
output_file = 'toehold_oligo_library_set3_Final_Final.xlsx'
df.to_excel(output_file, index=False)
print(f"Excel file '{output_file}' has been successfully generated with {len(df)} sequences.")

