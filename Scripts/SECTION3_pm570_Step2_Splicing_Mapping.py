import pandas as pd
import numpy as np
import os
from pathlib import Path
from tqdm import tqdm
import time
import warnings
from datetime import datetime
warnings.filterwarnings('ignore')

os.chdir(os.path.dirname(os.path.abspath(__file__)))

SAMPLE_NAME        = "pm570-5'Full+3'Full-Replicate1"
DATE               = "2025June"
TANDEM_5_FILE      = "5' tandem.xlsx"
TANDEM_3_FILE      = "3' tandem.xlsx"
COMBINATIONS_FILE  = f"{DATE}/{SAMPLE_NAME}/Barcode_Analysis/both_barcodes_matched.csv"
OUTPUT_DIR         = f"{DATE}/{SAMPLE_NAME}/Splicing_Detection"
os.makedirs(OUTPUT_DIR, exist_ok=True)

def hamming_distance(s1, s2):
    if len(s1) != len(s2):
        return float('inf')
    return sum(c1 != c2 for c1, c2 in zip(s1, s2))

JUNCTION_PRIORITY = ('donor1_acc1', 'donor1_acc2', 'donor2_acc1', 'donor2_acc2', 'no_acc_used')

def analyze_junctions(read_sequence, combo_metadata):
    ref5 = str(combo_metadata['ref_sequence_5']).upper()
    ref3 = str(combo_metadata['ref_sequence_3']).upper()
    read = str(read_sequence).strip().upper()
    d1 = int(combo_metadata['donor1_pos'])
    d2 = int(combo_metadata['donor2_pos'])
    a1 = int(combo_metadata['acceptor1_pos'])
    a2 = int(combo_metadata['acceptor2_pos'])
    half = 8
    def motif(reference, start):
        return reference[start:start + half] if 0 <= start and start + half <= len(reference) else ''
    donor1 = motif(ref5, d1)
    donor2 = motif(ref5, d2)
    acceptor1 = motif(ref3, a1)
    acceptor2 = motif(ref3, a2)
    before_acceptor1 = motif(ref3, a1 - half)
    parts = {'donor1_acc1': (donor1, acceptor1),
             'donor1_acc2': (donor1, acceptor2),
             'donor2_acc1': (donor2, acceptor1),
             'donor2_acc2': (donor2, acceptor2),
             'no_acc_used': (before_acceptor1, acceptor1),}
    candidates = [(label, left + right) for label, (left, right) in parts.items() if len(left) == half and len(right) == half]
    if len(read) < 2 * half or not candidates:
        return (), None
    windows = [read[i:i + 2 * half] for i in range(len(read) - 2 * half + 1)]
    best_distance = 2
    best_labels = []
    for label, signature in candidates:
        distance = min(hamming_distance(window, signature) for window in windows)
        if distance < best_distance:
            best_distance = distance
            best_labels = [label]
        elif distance == best_distance:
            best_labels.append(label)
    return (tuple(best_labels), best_distance) if best_labels else ((), None)

print("=" * 80)
print("SPLICE JUNCTION ANALYSIS PIPELINE")
print("=" * 80)


# Step 1
print("\nVALIDATING INPUT FILES")
print("=" * 60)
missing = []
for f in [TANDEM_5_FILE, TANDEM_3_FILE, COMBINATIONS_FILE]:
    if not os.path.exists(f):
        missing.append(f)
if missing:
    print("ERROR: Missing files:")
    for f in missing:
        print(f"   - {f}")
else:
    print("All input files found")


# Step 2
print("\nLOADING COMBINATIONS")
print("=" * 60)
combinations_df = None
try:
    combinations_df = pd.read_csv(COMBINATIONS_FILE)
    print(f"Loaded {len(combinations_df):,} combinations")
    if 'R1_Sequences' not in combinations_df.columns:
        print("ERROR: 'R1_Sequences' column not found in combinations file!")
        print("   This column is required for junction analysis.")
        print("   Expected format: semicolon-separated R1 sequences")
    else:
        print("R1_Sequences column found")
except Exception as e:
    print(f"Error loading combinations file: {e}")
    combinations_df = None


# Step 3
print("\nLOADING METADATA")
print("=" * 60)
combination_metadata = {}
valid_combinations = set()
if combinations_df is not None:
    print(f"Loading metadata for {len(combinations_df)} combinations...")
    df_5, df_3 = None, None
    try:
        df_5 = pd.read_excel(TANDEM_5_FILE)
        df_3 = pd.read_excel(TANDEM_3_FILE)
        print(f"Loaded tandem libraries: {len(df_5)} (5') and {len(df_3)} (3') sequences")
    except Exception as e:
        print(f"Error loading tandem files: {e}")
    if df_5 is not None and df_3 is not None:
        tandem_5_lookup = {row['library index']: row for _, row in df_5.iterrows()}
        tandem_3_lookup = {row['library index']: row for _, row in df_3.iterrows()}
        successful = 0
        failed = 0
        print("Building combination metadata...")
        for _, combo in tqdm(combinations_df.iterrows(), total=len(combinations_df), desc="Processing combinations"):
            lib_index_3 = combo['3_Tandem_Library_Indices']
            lib_index_5 = combo['5_Tandem_Library_Indices']
            combo_key = (lib_index_3, lib_index_5)
            valid_combinations.add(combo_key)
            try:
                tandem_5_info = tandem_5_lookup.get(lib_index_5)
                tandem_3_info = tandem_3_lookup.get(lib_index_3)
                if tandem_5_info is None or tandem_3_info is None:
                    failed += 1
                    continue
                combination_metadata[combo_key] = {'library_index_3': lib_index_3,
                                                    'library_index_5': lib_index_5,
                                                    'expected_count': combo['Count'],
                                                    'ref_sequence_5': tandem_5_info["sequence"],
                                                    'ref_sequence_3': tandem_3_info["sequence"],
                                                    'distance_between_donors': tandem_5_info["distance between donors"],
                                                    'diff_nt': tandem_3_info["diff_nt"],
                                                    'donor1_pos': 72,
                                                    'acceptor1_pos': 120,
                                                    'donor2_pos': 72 + tandem_5_info["distance between donors"],
                                                    'acceptor2_pos': 120 + tandem_3_info["diff_nt"]}
                successful += 1
            except Exception as e:
                failed += 1
                if failed <= 5:
                    print(f"Warning: Failed for combination {combo_key}: {e}")
        print(f"Metadata loaded: {successful} successful, {failed} failed")

if not combination_metadata:
    print("ERROR: No combination metadata loaded!")
else:
    print(f"Ready to process {len(valid_combinations)} valid combinations")


# Step 4
print("\nPROCESSING COMBINATIONS FOR SPLICE JUNCTIONS")
print("=" * 60)
combination_results = {}
sequences_processed = 0
sequences_with_junctions = 0
pipeline_ok = True
if combination_metadata:
    print("Consolidating rows with same library indices...")
    consolidated = combinations_df.groupby(['3_Tandem_Library_Indices', '5_Tandem_Library_Indices']).agg(
        {'Count': 'sum', 'R1_Sequences': lambda x: '; '.join(x)}).reset_index()
    print(f"Consolidated {len(combinations_df)} rows -> {len(consolidated)} unique combinations")
    for combo_key, metadata in combination_metadata.items():
        combination_results[combo_key] = {**metadata,
                                          'donor1_acc1': 0,
                                          'donor1_acc2': 0,
                                          'donor2_acc1': 0,
                                          'donor2_acc2': 0,
                                          'no_acc_used': 0,
                                          'total_junction_reads': 0,
                                          'unique_best_match_reads': 0,
                                          'tie_resolved_by_support_reads': 0,
                                          'tie_resolved_by_priority_reads': 0,
                                          'unclassified_reads': 0,
                                          'ambiguous_junction_reads': 0}

    total_sequences = 0
    for _, row in consolidated.iterrows():
        r1_sequences_str = str(row.get('R1_Sequences', ''))
        if r1_sequences_str and r1_sequences_str != 'nan':
            total_sequences += len(r1_sequences_str.split('; '))
    print(f"Processing {total_sequences:,} sequences from {len(consolidated):,} unique combinations...")
    start_time = time.time()
    for _, row in tqdm(consolidated.iterrows(), total=len(consolidated), desc="Analyzing junctions"):
        lib_index_3 = row['3_Tandem_Library_Indices']
        lib_index_5 = row['5_Tandem_Library_Indices']
        combo_key = (lib_index_3, lib_index_5)
        if combo_key not in combination_metadata:
            continue
        r1_sequences_str = str(row.get('R1_Sequences', ''))
        if not r1_sequences_str or r1_sequences_str.lower() == 'nan':
            continue
        r1_sequences_list = r1_sequences_str.split('; ')
        for r1_sequence in r1_sequences_list:
            sequences_processed += 1
            if not r1_sequence or not r1_sequence.strip() or r1_sequence.strip().lower() == 'nan':
                combination_results[combo_key]['unclassified_reads'] += 1
                continue
            best_labels, best_distance = analyze_junctions(r1_sequence, combination_metadata[combo_key])
            if not best_labels:
                combination_results[combo_key]['unclassified_reads'] += 1
                continue
            if len(best_labels) != 1:
                combination_results[combo_key]['ambiguous_junction_reads'] += 1
                continue
            selected = best_labels[0]
            combination_results[combo_key][selected] += 1
            combination_results[combo_key]['total_junction_reads'] += 1
            combination_results[combo_key]['unique_best_match_reads'] += 1
            sequences_with_junctions += 1
    for combo_key, result in combination_results.items():
        counted = sum(result[label] for label in JUNCTION_PRIORITY)
        audited = result['unique_best_match_reads'] + result['tie_resolved_by_support_reads'] + result['tie_resolved_by_priority_reads']
        if counted != result['total_junction_reads'] or audited != result['total_junction_reads']:
            raise AssertionError(f"Classification mismatch for {combo_key}: categories={counted}, audited={audited}, classified={result['total_junction_reads']}")
        if result['tie_resolved_by_support_reads'] != 0 or result['tie_resolved_by_priority_reads'] != 0:
            raise AssertionError(f"Ambiguous reads were assigned for {combo_key}")
    print("Classification audit:")
    print(f"  Unique best matches: {sum(r['unique_best_match_reads'] for r in combination_results.values()):,}")
    print(f"  Ambiguous junction reads (excluded): {sum(r['ambiguous_junction_reads'] for r in combination_results.values()):,}")
    print(f"  Unclassified reads: {sum(r['unclassified_reads'] for r in combination_results.values()):,}")
    print("  Forced tie assignments: 0")
    elapsed_total = time.time() - start_time
    print("\nPROCESSING COMPLETE!")
    print(f"Processing time: {elapsed_total/60:.1f} minutes")
    print("RESULTS SUMMARY:")
    print(f"   Total sequences processed: {sequences_processed:,}")
    if sequences_processed > 0:
        print(f"   Unambiguously classified sequences: {sequences_with_junctions:,} ({sequences_with_junctions/sequences_processed*100:.2f}%)")
if sequences_processed == 0:
    print("WARNING: No sequences were processed — cannot calculate a success rate.")
    print("Stopping the pipeline here; no output files will be written.")
    pipeline_ok = False
if pipeline_ok:

    # Step 5
    print("\nBUILDING OUTPUT DATAFRAME")
    print("=" * 60)
    output_rows = []
    for combo_key, result in tqdm(combination_results.items(), desc="Building output"):
        if result['total_junction_reads'] == 0 and result['ambiguous_junction_reads'] == 0:
            continue
        try:
            ref_sequence_5 = result['ref_sequence_5']
            ref_sequence_3 = result['ref_sequence_3']
            donor1_pos = result['donor1_pos']
            donor2_pos = result['donor2_pos']
            acceptor1_pos = result['acceptor1_pos']
            acceptor2_pos = result['acceptor2_pos']
            seq_donor1 = ref_sequence_5[donor1_pos:donor1_pos + 8]
            seq_donor2 = ref_sequence_5[donor2_pos:donor2_pos + 8]
            seq_acceptor1 = ref_sequence_3[acceptor1_pos:acceptor1_pos + 8]
            seq_acceptor2 = ref_sequence_3[acceptor2_pos:acceptor2_pos + 8]
            seq_before_acceptor1 = ref_sequence_3[acceptor1_pos - 8:acceptor1_pos]
            output_rows.append({'library_index_3': result['library_index_3'],
                                'library_index_5': result['library_index_5'],
                                'expected_count': result['expected_count'],
                                'total_junction_reads': result['total_junction_reads'],
                                'donor1_pos': donor1_pos + 1,
                                'donor2_pos': donor2_pos + 1,
                                'acceptor1_pos': acceptor1_pos + 1,
                                'acceptor2_pos': acceptor2_pos + 1,
                                'distance_between_donors': result['distance_between_donors'],
                                'distance_between_acceptors': result['diff_nt'],
                                'donor1_acc1_count': result['donor1_acc1'],
                                'donor1_acc2_count': result['donor1_acc2'],
                                'donor2_acc1_count': result['donor2_acc1'],
                                'donor2_acc2_count': result['donor2_acc2'],
                                'no_acc_used_count': result['no_acc_used'],
                                'unique_best_match_reads': result['unique_best_match_reads'],
                                'tie_resolved_by_support_reads': result['tie_resolved_by_support_reads'],
                                'tie_resolved_by_priority_reads': result['tie_resolved_by_priority_reads'],
                                'unclassified_reads': result['unclassified_reads'],
                                'ambiguous_junction_reads': result['ambiguous_junction_reads'],
                                'donor1_acc1_sequence': seq_donor1 + seq_acceptor1 if len(seq_donor1) == 8 and len(seq_acceptor1) == 8 else '',
                                'donor1_acc2_sequence': seq_donor1 + seq_acceptor2 if len(seq_donor1) == 8 and len(seq_acceptor2) == 8 else '',
                                'donor2_acc1_sequence': seq_donor2 + seq_acceptor1 if len(seq_donor2) == 8 and len(seq_acceptor1) == 8 else '',
                                'donor2_acc2_sequence': seq_donor2 + seq_acceptor2 if len(seq_donor2) == 8 and len(seq_acceptor2) == 8 else '',
                                'no_acc_used_sequence': seq_before_acceptor1 + seq_acceptor1 if len(seq_before_acceptor1) == 8 and len(seq_acceptor1) == 8 else ''})
        except Exception as e:
            print(f"Warning: Error building output for {combo_key}: {e}")
    df_main = pd.DataFrame(output_rows)
    print(f"Built output with {len(output_rows)} sequences")


    # Step 6
    print("\nCALCULATING SEQUENCE-LEVEL PARTS AND RATIOS")
    print("=" * 60)
    sequence_rows = []
    for combo_key, result in tqdm(combination_results.items(), desc="Calculating ratios"):
        if result['total_junction_reads'] == 0 and result['ambiguous_junction_reads'] == 0:
            continue
        d1_a1 = result['donor1_acc1']
        d1_a2 = result['donor1_acc2']
        d2_a1 = result['donor2_acc1']
        d2_a2 = result['donor2_acc2']
        no_acc = result['no_acc_used']
        total = result['total_junction_reads']
        d1_a1_pct = (d1_a1 / total * 100) if total > 0 else 0
        d1_a2_pct = (d1_a2 / total * 100) if total > 0 else 0
        d2_a1_pct = (d2_a1 / total * 100) if total > 0 else 0
        d2_a2_pct = (d2_a2 / total * 100) if total > 0 else 0
        no_acc_pct = (no_acc / total * 100) if total > 0 else 0
        spliced_total = d1_a1 + d1_a2 + d2_a1 + d2_a2
        if spliced_total > 0:
            d1_a1_pct_renorm = (d1_a1 / spliced_total * 100)
            d1_a2_pct_renorm = (d1_a2 / spliced_total * 100)
            d2_a1_pct_renorm = (d2_a1 / spliced_total * 100)
            d2_a2_pct_renorm = (d2_a2 / spliced_total * 100)
            ratio_acc1 = (d1_a1 + 1) / (d2_a1 + 1)
            ratio_acc2 = (d1_a2 + 1) / (d2_a2 + 1)
            donor_ratio_raw = ratio_acc1 / ratio_acc2
            donor_ratio = np.log10(donor_ratio_raw)
        else:
            donor_ratio = np.nan
        sequence_rows.append({'library_index_5': result['library_index_5'],
                              'library_index_3': result['library_index_3'],
                              'total_junction_reads': total,
                              'donor1_acc1_count': d1_a1,
                              'donor1_acc2_count': d1_a2,
                              'donor2_acc1_count': d2_a1,
                              'donor2_acc2_count': d2_a2,
                              'no_acc_used_count': no_acc,
                              'unique_best_match_reads': result['unique_best_match_reads'],
                              'tie_resolved_by_support_reads': result['tie_resolved_by_support_reads'],
                              'tie_resolved_by_priority_reads': result['tie_resolved_by_priority_reads'],
                              'unclassified_reads': result['unclassified_reads'],
                              'ambiguous_junction_reads': result['ambiguous_junction_reads'],
                              'donor1_acc1_pct': round(d1_a1_pct, 2),
                              'donor1_acc2_pct': round(d1_a2_pct, 2),
                              'donor2_acc1_pct': round(d2_a1_pct, 2),
                              'donor2_acc2_pct': round(d2_a2_pct, 2),
                              'no_acc_used_pct': round(no_acc_pct, 2),
                              'log10_donor_ratio_[(D1-A1/D2-A1)/(D1-A2/D2-A2)]': round(donor_ratio, 4) if np.isfinite(donor_ratio) else np.nan,
                              'distance_between_donors': result['distance_between_donors'],
                              'distance_between_acceptors': result['diff_nt'],
                              'expected_count': result['expected_count']})
    df_sequence = pd.DataFrame(sequence_rows)
    print(f"Calculated parts and ratios for {len(sequence_rows)} sequences")


    # Step 7
    if len(df_main) > 0:
        print("\nSAVING RESULTS TO EXCEL")
        print("=" * 60)
        output_dir = Path(OUTPUT_DIR)
        output_dir.mkdir(exist_ok=True, parents=True)
        main_output_path = output_dir / f"Splice_junctions_analysis_{SAMPLE_NAME}.xlsx"
        with pd.ExcelWriter(main_output_path, engine='openpyxl') as writer:
            df_main.to_excel(writer, sheet_name='Splicing_Results', index=False)
        print(f"Main results saved: {main_output_path}")
        sequence_output_path = output_dir / f"Sequence_Parts_and_Ratios_{SAMPLE_NAME}.xlsx"
        with pd.ExcelWriter(sequence_output_path, engine='openpyxl') as writer:
            df_sequence.to_excel(writer, sheet_name='Sequence_Analysis', index=False)
        print(f"Sequence analysis saved: {sequence_output_path}")
        total_junctions = df_main['total_junction_reads'].sum() if len(df_main) > 0 else 0
        summary_text = f"""
    ================================================================================
                      SPLICE JUNCTION ANALYSIS SUMMARY REPORT
    ================================================================================

    Analysis Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}
    Sample: {SAMPLE_NAME}

    ================================================================================
                                  OVERVIEW
    ================================================================================

    Total sequences processed: {sequences_processed:,}
    Sequences with junctions detected: {sequences_with_junctions:,}
    Success rate: {sequences_with_junctions/sequences_processed*100:.2f}%
    
    Total junction reads found: {total_junctions:,}
    Unique combinations with junctions: {len(df_main):,}

    ================================================================================
                               OUTPUT FILES
    ================================================================================

    Primary Outputs:
    - Splice_junctions_analysis_{SAMPLE_NAME}.xlsx
      Contains junction counts, positions, and sequences for each combination

    - Sequence_Parts_and_Ratios_{SAMPLE_NAME}.xlsx  
      Contains percentages and log10 donor ratios for each sequence

    - splice_analysis_summary.txt
      This report

    ================================================================================
                               METHODOLOGY
    ================================================================================

    Junction Detection:
    - Searches for 16bp junction sequences (8bp donor + 8bp acceptor)
    - Allows exact matches or 1-mismatch tolerance
    - Detects 5 junction types: D1-A1, D1-A2, D2-A1, D2-A2, no splicing
    - Equal-best matches are counted as ambiguous, not forced into a junction
    - total_junction_reads excludes ambiguous and unclassified reads

    Ratio Calculation:
    - Renormalizes percentages excluding unspliced reads
    - Applies a +1 READ pseudocount to each spliced-junction count to avoid division by zero
    - Calculates log10[(D1-A1/D2-A1)/(D1-A2/D2-A2)]

    ================================================================================
    """

        summary_path = Path(OUTPUT_DIR) / 'splice_analysis_summary.txt'
        with open(summary_path, 'w', encoding='utf-8') as f:
            f.write(summary_text)
        print(f"Summary saved: {summary_path}")

        print("\n" + "=" * 80)
        print("PIPELINE EXECUTION COMPLETE")
        print("=" * 80)
        print("\nAnalysis complete!")
        print(f"Results: {len(df_main):,} sequences with junctions")
        print(f"Output directory: {OUTPUT_DIR}")
    else:
        print("\nNo sequences found with junction reads")

print("\n" + "=" * 80)
print("END OF PIPELINE")
print("=" * 80)
