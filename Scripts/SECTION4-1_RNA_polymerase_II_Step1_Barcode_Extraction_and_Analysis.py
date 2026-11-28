from collections import defaultdict
from itertools import combinations, product
import pandas as pd
import gzip
import os
from tqdm import tqdm
from datetime import datetime
import warnings
warnings.filterwarnings('ignore')

os.chdir(os.path.dirname(os.path.abspath(__file__)))

SAMPLE_NAME             = "Slow-R"
DATE                    = "2026July"
SEQ_READ                = f"{DATE}/{SAMPLE_NAME}/Raw_reads/Slow-r_R1.fastq.gz"
BC_READ                 = f"{DATE}/{SAMPLE_NAME}/Raw_reads/Slow-r_R2.fastq.gz"
CONSTANT_REGION         = "ACTAGTGACAGATGCGCCGTGGAT"
CONST_MAX_MISMATCHES    = 3
TANDEM_MAX_MISMATCHES   = 2
PM570_MAX_MISMATCHES    = 1
OUTPUT_DIR              = f"{DATE}/{SAMPLE_NAME}/Barcode_Analysis"
THREE_TANDEM_FILE       = "3' tandem.xlsx"
FIVE_TANDEM_FILE        = "5' tandem.xlsx"
os.makedirs(OUTPUT_DIR, exist_ok=True)

def reverse_complement(sequence):
    complement_map = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
    complement_map.update({'R': 'Y', 'Y': 'R', 'S': 'S', 'W': 'W', 'K': 'M', 'M': 'K', 'B': 'V', 'V': 'B', 'D': 'H', 'H': 'D'})
    complement = ''.join(complement_map.get(base, base) for base in sequence)
    return complement[::-1]

def find_pattern_with_mismatch(sequence, pattern, max_mismatches):
    pat_len = len(pattern)
    seq_len = len(sequence)
    best_start = None
    best_mismatches = max_mismatches + 1
    for i in range(seq_len - pat_len + 1):
        mismatches = 0
        for pos in range(pat_len):
            if pattern[pos] != sequence[i + pos]:
                mismatches += 1
                if mismatches >= best_mismatches:
                    break
        if mismatches <= max_mismatches and mismatches < best_mismatches:
            best_start = i
            best_mismatches = mismatches
    if best_start is not None:
        return best_start, best_start + pat_len, best_mismatches
    return None, None, None

def extract_barcode_sequences(sequence, constant_region, max_mismatches, before_length=12, after_length=12):
    sequence = sequence.upper()
    start_pos, end_pos, mismatches = find_pattern_with_mismatch(sequence, constant_region, max_mismatches)
    if start_pos is not None:
        before_start = max(0, start_pos - before_length)
        before_seq = sequence[before_start:start_pos]
        after_end = min(len(sequence), end_pos + after_length)
        after_seq = sequence[end_pos:after_end]
        if len(before_seq) == before_length and len(after_seq) == after_length:
            return before_seq, after_seq
    return None, None

def extract_barcode(sequence):
    if pd.notna(sequence) and len(str(sequence)) >= 31:
        return str(sequence)[18:30]
    return None

def build_fuzzy_lookup(barcode_groups, max_mismatches, bases='ACGTN'):
    if max_mismatches == 0:
        return {k: sorted(v) for k, v in barcode_groups.items()}
    expanded = defaultdict(set)
    for barcode, indices in barcode_groups.items():
        expanded[barcode].update(indices)
        for k in range(1, max_mismatches + 1):
            for positions in combinations(range(len(barcode)), k):
                original = [barcode[p] for p in positions]
                choices = [[b for b in bases if b != orig] for orig in original]
                for subs in product(*choices):
                    variant = list(barcode)
                    for pos, new_base in zip(positions, subs):
                        variant[pos] = new_base
                    expanded[''.join(variant)].update(indices)
    return {k: sorted(v) for k, v in expanded.items()}

def find_matches_with_mismatches(query_barcode, fuzzy_lookup):
    """Look up query_barcode in a fuzzy_lookup table already expanded by build_fuzzy_lookup."""
    if pd.isna(query_barcode) or query_barcode is None:
        return []
    return fuzzy_lookup.get(str(query_barcode), [])

print("=" * 80)
print("pm570 BARCODE ANALYSIS PIPELINE")
print("=" * 80)

print("\nSTEP 1: LOADING 5' TANDEM LIBRARY...")
five_tandem_df = pd.read_excel(FIVE_TANDEM_FILE)
five_tandem_df['extracted_barcode'] = five_tandem_df['sequence'].apply(extract_barcode)
five_tandem_df = five_tandem_df.dropna(subset=['extracted_barcode'])
five_tandem_groups = five_tandem_df.groupby('extracted_barcode')['library index'].apply(list).to_dict()
five_tandem_fuzzy = build_fuzzy_lookup(five_tandem_groups, TANDEM_MAX_MISMATCHES)
five_tandem_fuzzy_570 = build_fuzzy_lookup(five_tandem_groups, PM570_MAX_MISMATCHES)
print(f"  {len(five_tandem_df):,} 5' library entries loaded")

print("\nSTEP 2: LOADING 3' TANDEM LIBRARY...")
three_tandem_df_full = pd.read_excel(THREE_TANDEM_FILE)
three_tandem_df_full = three_tandem_df_full.dropna(subset=['sequence'])
three_tandem_df_full['extracted_barcode'] = three_tandem_df_full['sequence'].apply(extract_barcode)
three_barcode_groups = three_tandem_df_full.dropna(subset=['extracted_barcode']).groupby('extracted_barcode')['library index'].apply(list).to_dict()
three_tandem_fuzzy_570 = build_fuzzy_lookup(three_barcode_groups, PM570_MAX_MISMATCHES)
print(f"  {len(three_tandem_df_full):,} 3' library entries loaded for barcode matching (pm570 path)")

combination_data = defaultdict(lambda: {'count': 0,
                                        'mismatches': [],
                                        'seq_sequences': []})
total_sequences_processed = 0
sequences_with_valid_barcodes = 0
seq_open_func = gzip.open if SEQ_READ.endswith('.gz') else open
seq_mode = 'rt' if SEQ_READ.endswith('.gz') else 'r'
bc_open_func = gzip.open if BC_READ.endswith('.gz') else open
bc_mode = 'rt' if BC_READ.endswith('.gz') else 'r'

print("\nSTEP 3: EXTRACTING BOTH FLANKING BARCODES FROM BC_READ...")
with seq_open_func(SEQ_READ, seq_mode) as seq_in, bc_open_func(BC_READ, bc_mode) as bc_in:
    with tqdm(desc="Extracting barcodes", unit=" reads") as pbar:
        while True:
            seq_header = seq_in.readline().strip()
            bc_header = bc_in.readline().strip()
            if not seq_header or not bc_header:
                break
            seq_sequence = seq_in.readline().strip().upper()
            bc_sequence = bc_in.readline().strip().upper()
            seq_plus = seq_in.readline().strip()
            bc_plus = bc_in.readline().strip()
            seq_quality = seq_in.readline().strip()
            bc_quality = bc_in.readline().strip()
            if not all([seq_header, seq_sequence, seq_plus, seq_quality, bc_header, bc_sequence, bc_plus, bc_quality]):
                break
            total_sequences_processed += 1
            before_barcode, after_barcode = extract_barcode_sequences(
                bc_sequence, CONSTANT_REGION, CONST_MAX_MISMATCHES)
            if before_barcode is not None and after_barcode is not None:
                pair_key = (before_barcode, after_barcode)
                combination_data[pair_key]['count'] += 1
                combination_data[pair_key]['seq_sequences'].append(seq_sequence)
                sequences_with_valid_barcodes += 1
            pbar.update(1)
print(f"  Total sequences processed: {total_sequences_processed:,}")
print(f"  Sequences with both flanking barcodes extracted: {sequences_with_valid_barcodes:,}")

print("\nSTEP 4: MATCHING 5' BARCODES AGAINST TANDEM LIBRARY...")
five_summary = defaultdict(lambda: {'count': 0, 'pairs': []})
for pair_key, data in combination_data.items():
    _, after_barcode = pair_key
    five_summary[after_barcode]['count'] += data['count']
    five_summary[after_barcode]['pairs'].append(pair_key)
five_prime_rows = []
matched_rows, no_match_rows = [], []
for after_barcode, data in tqdm(five_summary.items(), desc="Matching 5' barcodes"):
    matches = find_matches_with_mismatches(after_barcode, five_tandem_fuzzy)
    five_prime_rows.append({'5_Barcode': after_barcode, 'Count': data['count']})
    row = {'5_Barcode': after_barcode, 'Count': data['count'], '5_Tandem_Library_Indices': '; '.join(map(str, matches)) if matches else 'No matches'}
    if matches:
        matched_rows.append(row)
    else:
        no_match_rows.append(row)

extraction_csv = os.path.join(OUTPUT_DIR, f"{SAMPLE_NAME}_5prime_barcode_analysis.csv")
pd.DataFrame(five_prime_rows, columns=['5_Barcode', 'Count']).sort_values('Count', ascending=False).to_csv(extraction_csv, index=False)
matched_csv = os.path.join(OUTPUT_DIR, '5prime_matched.csv')
no_match_csv = os.path.join(OUTPUT_DIR, '5prime_no_matches.csv')
pd.DataFrame(matched_rows).sort_values('Count', ascending=False).to_csv(matched_csv, index=False) if matched_rows else pd.DataFrame(columns=['5_Barcode', 'Count', '5_Tandem_Library_Indices']).to_csv(matched_csv, index=False)
pd.DataFrame(no_match_rows).sort_values('Count', ascending=False).to_csv(no_match_csv, index=False) if no_match_rows else pd.DataFrame(columns=['5_Barcode', 'Count', '5_Tandem_Library_Indices']).to_csv(no_match_csv, index=False)
print(f"  5' matched: {len(matched_rows):,} unique barcodes | 5' no match: {len(no_match_rows):,} unique barcodes")

print("\nSTEP 5: IDENTIFYING pm570 BARCODE PAIRS...")
pm570_rows = []
for (before_barcode, after_barcode), pair_data in tqdm(((pair_key, combination_data[pair_key]) for data in five_summary.values() for pair_key in data['pairs']),
                                                       total=len(combination_data), desc="Identifying pm570 pairs"):
    three_matches = find_matches_with_mismatches(before_barcode, three_tandem_fuzzy_570)
    five_matches = find_matches_with_mismatches(after_barcode, five_tandem_fuzzy_570)
    if not three_matches or not five_matches:
        continue
    pm570_rows.append({'3_Barcode': before_barcode,
                       '5_Barcode': after_barcode,
                       'Count': pair_data['count'],
                       'R1_Sequences': '; '.join(reverse_complement(s) for s in pair_data['seq_sequences']),
                       '3_Tandem_Library_Indices': '; '.join(map(str, three_matches)),
                       '5_Tandem_Library_Indices': '; '.join(map(str, five_matches)),
                       '3_Tandem_Match_Count': len(three_matches),
                       '5_Tandem_Match_Count': len(five_matches),})
pm570_csv = os.path.join(OUTPUT_DIR, 'both_barcodes_matched.csv')
pm570_df = pd.DataFrame(pm570_rows, columns=['3_Barcode', '5_Barcode', 'Count', 'R1_Sequences',
                                             '3_Tandem_Library_Indices', '5_Tandem_Library_Indices',
                                             '3_Tandem_Match_Count', '5_Tandem_Match_Count'])
pm570_df = pm570_df.sort_values('Count', ascending=False) if len(pm570_df) else pm570_df
pm570_df.to_csv(pm570_csv, index=False)
print(f"\npm570-path output saved: {pm570_csv} ({len(pm570_df):,} combinations)")
log_file = os.path.join(OUTPUT_DIR, f"{SAMPLE_NAME}_analysis_log.txt")
with open(log_file, 'w', encoding='utf-8') as f:
    f.write("pm570 BARCODE ANALYSIS LOG\n")
    f.write("=" * 60 + "\n\n")
    f.write("INPUT FILES:\n")
    f.write(f"  SEQ_READ (reverse): {SEQ_READ}\n")
    f.write(f"  BC_READ (forward): {BC_READ}\n\n")
    f.write("OUTPUT FILES:\n")
    f.write(f"  5' barcode summary CSV: {extraction_csv}\n")
    f.write(f"  5' matched barcodes CSV: {matched_csv}\n")
    f.write(f"  5' no-match barcodes CSV: {no_match_csv}\n")
    f.write(f"  pm570-path output (feed into pm570's splice script): {pm570_csv}\n")
    f.write("ANALYSIS PARAMETERS:\n")
    f.write(f"  Constant region: {CONSTANT_REGION}\n")
    f.write(f"  Constant region max mismatches: {CONST_MAX_MISMATCHES}\n")
    f.write(f"  5' barcode summary max mismatches: {TANDEM_MAX_MISMATCHES}\n")
    f.write("PROCESSING RESULTS:\n")
    f.write(f"  Total sequences processed: {total_sequences_processed:,}\n")
    f.write(f"  Sequences with both flanking barcodes: {sequences_with_valid_barcodes:,}\n")
    f.write(f"  5' barcodes matched to library: {len(matched_rows):,}\n")
    f.write(f"  5' barcodes with no match: {len(no_match_rows):,}\n")
    f.write(f"  pm570 assignment max mismatches per barcode: {PM570_MAX_MISMATCHES}\n")
    f.write(f"  Reads assigned to pm570: {pm570_df['Count'].sum():,}\n")
print(f"Analysis log saved: {log_file}")
print("\n" + "=" * 80)
print("PIPELINE COMPLETE")
print("=" * 80)
