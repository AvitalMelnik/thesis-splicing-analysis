import pandas as pd
import numpy as np
from pathlib import Path
import os
from datetime import datetime
import warnings

warnings.filterwarnings('ignore')
os.chdir(os.path.dirname(os.path.abspath(__file__)))


SAMPLE_NAME = "pm570-5'GORASP1+3'Full"
REPLICATE_IDS = ['Replicate1', 'Replicate2', 'Replicate3']
DATE = "2026July"
TANDEM_5_FILE = "5' tandem.xlsx"
TANDEM_3_FILE = "3' tandem.xlsx"

REPLICATE_NAMES = [f"{SAMPLE_NAME}-{rep_id}" for rep_id in REPLICATE_IDS]
COMBINED_NAME = f"{SAMPLE_NAME}_Analysis"
OUTPUT_DIR = Path(f"{DATE}/{COMBINED_NAME}/All_Replicates_Summaries")
OUTPUT_DIR.mkdir(exist_ok=True, parents=True)

COMBO_KEYS = ['library_index_5', 'library_index_3']
COUNT_COLS = ['donor1_acc1_count', 'donor1_acc2_count', 'donor2_acc1_count', 'donor2_acc2_count', 'no_acc_used_count']
SPLICED_COLS = COUNT_COLS[:4]
PCT_COLS = [col.replace('_count', '_pct') for col in COUNT_COLS]
AUDIT_COLS = ['unique_best_match_reads', 'tie_resolved_by_support_reads', 'tie_resolved_by_priority_reads', 'unclassified_reads', 'ambiguous_junction_reads']
CLASSIFIED_AUDIT_COLS = AUDIT_COLS[:3]
RATIO_COL = 'log10_donor_ratio_[(D1-A1/D2-A1)/(D1-A2/D2-A2)]'

def load_both_barcodes_data(sample_name, date):
    file_path = Path(f"{date}/{sample_name}/Barcode_Analysis/both_barcodes_matched.csv")
    if not file_path.exists():
        raise FileNotFoundError(f"Missing barcode file: {file_path}")
    df = pd.read_csv(file_path)
    df['replicate'] = sample_name
    print(f"Loaded {len(df):,} barcode combinations from {sample_name}")
    return df

def load_tandem_libraries(tandem_5_file, tandem_3_file):
    df_5 = pd.read_excel(tandem_5_file)
    df_3 = pd.read_excel(tandem_3_file)
    print(f"Loaded 5' tandem library: {len(df_5):,} sequences")
    print(f"Loaded 3' tandem library: {len(df_3):,} sequences")
    return df_5, df_3

def load_splice_data(sample_name, date):
    file_path = Path(f"{date}/{sample_name}/Splicing_Detection/Sequence_Parts_and_Ratios_{sample_name}_corrected.xlsx")
    if not file_path.exists():
        raise FileNotFoundError(f"Missing Step 2 file: {file_path}")
    df = pd.read_excel(file_path)
    df['replicate'] = sample_name
    required_cols = COMBO_KEYS + ['total_junction_reads'] + COUNT_COLS + AUDIT_COLS
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        raise ValueError(f"{sample_name}: missing corrected Step 2 columns: {missing_cols}")
    print(f"Loaded corrected Step 2 data from {sample_name}: {len(df):,} combinations")
    return df

def combine_replicates(replicate_names, data_loader_func, date):
    combined_data = []
    for replicate_name in replicate_names:
        df = data_loader_func(replicate_name, date)
        combined_data.append(df)
    combined_df = pd.concat(combined_data, ignore_index=True)
    loaded_replicates = set(combined_df['replicate'].unique())
    missing_replicates = set(replicate_names) - loaded_replicates
    if missing_replicates:
        raise ValueError(f"Missing replicates: {sorted(missing_replicates)}")
    print(f"Combined {len(replicate_names)} replicates: {len(combined_df):,} rows")
    return combined_df

def validate_splice_counts(splice_df):
    required_cols = ['replicate'] + COMBO_KEYS + ['total_junction_reads'] + COUNT_COLS + AUDIT_COLS
    missing_cols = [col for col in required_cols if col not in splice_df.columns]
    if missing_cols:
        raise ValueError(f"Missing classification columns: {missing_cols}")
    numeric_cols = ['total_junction_reads'] + COUNT_COLS + AUDIT_COLS
    counts = splice_df[numeric_cols].apply(pd.to_numeric, errors='raise')
    if counts.isna().any().any():
        raise ValueError("Missing junction or classification-audit counts detected")
    if (counts < 0).any().any():
        raise ValueError("Negative junction or classification-audit counts detected")
    if (counts != counts.round()).any().any():
        raise ValueError("Non-integer junction or classification-audit counts detected")
    category_total = counts[COUNT_COLS].sum(axis=1)
    audit_total = counts[CLASSIFIED_AUDIT_COLS].sum(axis=1)
    reported_total = counts['total_junction_reads']
    category_mismatch = category_total.ne(reported_total)
    audit_mismatch = audit_total.ne(reported_total)
    diagnostic = splice_df[['replicate']].copy()
    diagnostic['category_mismatch'] = category_mismatch
    diagnostic['audit_mismatch'] = audit_mismatch
    print("\n=== CORRECTED STEP 2 CLASSIFICATION VALIDATION ===")
    for replicate_name, group in diagnostic.groupby('replicate'):
        print(f"{replicate_name}: category mismatches = {group['category_mismatch'].sum():,}; audit mismatches = {group['audit_mismatch'].sum():,}")
    if category_mismatch.any() or audit_mismatch.any():
        raise ValueError(f"Classification validation failed: {int(category_mismatch.sum()):,} category mismatches; {int(audit_mismatch.sum()):,} audit mismatches")
    if counts['tie_resolved_by_support_reads'].gt(0).any() or counts['tie_resolved_by_priority_reads'].gt(0).any():
        raise ValueError('Step 2 outputs contain forced tie assignments; rerun updated Step 2 for all replicates.')
    duplicate_rows = splice_df.duplicated(subset=['replicate'] + COMBO_KEYS).sum()
    if duplicate_rows:
        raise ValueError(f"Found {duplicate_rows:,} duplicate replicate-combination rows")
    print("PASS: All five junction categories and classification audits reconcile.")
    return True

def calculate_donor_ratio_renormalized(d1_a1_count, d1_a2_count, d2_a1_count, d2_a2_count):
    spliced_total = d1_a1_count + d1_a2_count + d2_a1_count + d2_a2_count
    if spliced_total == 0:
        return np.nan
    ratio_acc1 = (d1_a1_count + 1) / (d2_a1_count + 1)
    ratio_acc2 = (d1_a2_count + 1) / (d2_a2_count + 1)
    donor_ratio = np.log10(ratio_acc1 / ratio_acc2)
    return donor_ratio

def add_tandem_metadata(df, tandem_5_df, tandem_3_df):
    result = df.copy()
    metadata_fields = ['library index', 'gene name', 'subset', 'first_ss', 'second_ss', 'firstss', 'secondss', 'sequence', 'changes']
    fields_5 = metadata_fields + ['distance between donors']
    fields_3 = metadata_fields + ['diff_nt']
    five_metadata = tandem_5_df[fields_5].copy()
    three_metadata = tandem_3_df[fields_3].copy()
    five_metadata = five_metadata.rename(columns={col: f"5_{col}" for col in metadata_fields})
    five_metadata = five_metadata.rename(columns={'5_library index': '5_library_index', '5_gene name': '5_gene_name', '5_distance between donors': '5_distance_between_donors'})
    three_metadata = three_metadata.rename(columns={col: f"3_{col}" for col in metadata_fields})
    three_metadata = three_metadata.rename(columns={'3_library index': '3_library_index', '3_gene name': '3_gene_name', 'diff_nt': '3_distance_between_acceptors'})
    result = result.merge(five_metadata, on='5_library_index', how='left', validate='many_to_one')
    result = result.merge(three_metadata, on='3_library_index', how='left', validate='many_to_one')
    return result

def create_replicate_level_analysis(splice_df, tandem_5_df, tandem_3_df):
    print("\n=== CREATING REPLICATE-LEVEL ANALYSIS ===")
    result = splice_df.copy()
    for count_col, pct_col in zip(COUNT_COLS, PCT_COLS):
        result[pct_col] = (result[count_col] / result['total_junction_reads'] * 100).fillna(0)
    result[RATIO_COL] = result.apply(lambda row: calculate_donor_ratio_renormalized(row['donor1_acc1_count'], row['donor1_acc2_count'], row['donor2_acc1_count'], row['donor2_acc2_count']), axis=1)
    result['replicate_total_junction_reads'] = result.groupby('replicate')['total_junction_reads'].transform('sum')
    result['total_junction_reads_cpm'] = result['total_junction_reads'] / result['replicate_total_junction_reads'].replace(0, np.nan) * 1e6
    result['splice_events'] = result[SPLICED_COLS].gt(0).sum(axis=1)
    result = result.rename(columns={'library_index_5': '5_library_index', 'library_index_3': '3_library_index'})
    result = add_tandem_metadata(result, tandem_5_df, tandem_3_df)
    cols_order = ['replicate', '5_library_index', '3_library_index', '5_gene_name', '3_gene_name', '5_subset', '3_subset', '5_distance_between_donors', '3_distance_between_acceptors', 'total_junction_reads', 'replicate_total_junction_reads', 'total_junction_reads_cpm', 'splice_events']
    cols_order += COUNT_COLS + PCT_COLS + [RATIO_COL] + AUDIT_COLS
    cols_order += ['5_changes', '3_changes', '5_first_ss', '5_second_ss', '3_first_ss', '3_second_ss', '5_firstss', '5_secondss', '3_firstss', '3_secondss']
    result = result[[col for col in cols_order if col in result.columns]]
    print(f"Replicate-level rows: {len(result):,}")
    print(f"Replicates represented: {result['replicate'].nunique()}")
    return result

def create_combination_level_analysis(barcode_df, tandem_5_df, tandem_3_df, splice_df):
    print("\n=== CREATING COMBINATION-LEVEL ANALYSIS ===")
    barcode_df = barcode_df.copy()
    splice_rep = splice_df.copy()
    barcode_df['Count_cpm'] = barcode_df['Count'] / barcode_df.groupby('replicate')['Count'].transform('sum') * 1e6
    n_barcode_reps = barcode_df['replicate'].nunique()
    barcode_agg = barcode_df.groupby(['5_Tandem_Library_Indices', '3_Tandem_Library_Indices']).agg(Count=('Count', 'sum'), Count_cpm=('Count_cpm', 'sum'), replicate=('replicate', lambda x: ','.join(sorted(x.unique())))).reset_index()
    barcode_agg['Count_cpm'] = (barcode_agg['Count_cpm'] / n_barcode_reps).round(2)
    barcode_agg['num_replicates'] = barcode_agg['replicate'].apply(lambda x: len(x.split(',')))
    for count_col, pct_col in zip(COUNT_COLS, PCT_COLS):
        splice_rep[pct_col] = (splice_rep[count_col] / splice_rep['total_junction_reads'] * 100).fillna(0)
    splice_rep[RATIO_COL] = splice_rep.apply(lambda row: calculate_donor_ratio_renormalized(row['donor1_acc1_count'], row['donor1_acc2_count'], row['donor2_acc1_count'], row['donor2_acc2_count']), axis=1)
    replicate_depth = splice_rep.groupby('replicate')['total_junction_reads'].transform('sum')
    splice_rep['total_junction_reads_cpm'] = splice_rep['total_junction_reads'] / replicate_depth.replace(0, np.nan) * 1e6
    n_splice_reps = splice_rep['replicate'].nunique()
    aggregation = {col: (col, 'mean') for col in COUNT_COLS + PCT_COLS}
    aggregation.update({col: (col, 'sum') for col in AUDIT_COLS})
    aggregation.update({RATIO_COL: (RATIO_COL, 'mean'), 'donor_ratio_sd_between_replicates': (RATIO_COL, 'std'), 'n_replicates_with_score': (RATIO_COL, 'count'), 'total_junction_reads': ('total_junction_reads', 'mean'), 'total_junction_reads_cpm': ('total_junction_reads_cpm', 'sum'), 'replicate': ('replicate', lambda x: ','.join(sorted(x.unique())))})
    splice_agg = splice_rep.groupby(COMBO_KEYS).agg(**aggregation).reset_index()
    splice_agg['total_junction_reads_cpm'] = (splice_agg['total_junction_reads_cpm'] / n_splice_reps).round(2)
    result = barcode_agg.rename(columns={'5_Tandem_Library_Indices': '5_library_index', '3_Tandem_Library_Indices': '3_library_index'})
    result = add_tandem_metadata(result, tandem_5_df, tandem_3_df)
    splice_agg = splice_agg.rename(columns={'library_index_5': '5_library_index', 'library_index_3': '3_library_index'})
    splice_columns = ['5_library_index', '3_library_index'] + COUNT_COLS + PCT_COLS + AUDIT_COLS + [RATIO_COL, 'donor_ratio_sd_between_replicates', 'n_replicates_with_score', 'total_junction_reads', 'total_junction_reads_cpm']
    result = result.merge(splice_agg[splice_columns], on=['5_library_index', '3_library_index'], how='inner', validate='one_to_one')
    result[PCT_COLS] = result[PCT_COLS].round(2)
    result[RATIO_COL] = result[RATIO_COL].round(4)
    result['donor_ratio_sd_between_replicates'] = result['donor_ratio_sd_between_replicates'].round(4)
    result['splice_events'] = result[SPLICED_COLS].gt(0).sum(axis=1)
    result = result.drop(columns=COUNT_COLS)
    cols_order = ['5_library_index', '3_library_index', 'Count', 'Count_cpm', 'num_replicates', 'replicate', '5_gene_name', '3_gene_name', '5_subset', '3_subset', '5_distance_between_donors', '3_distance_between_acceptors']
    cols_order += ['total_junction_reads', 'total_junction_reads_cpm', 'splice_events'] + PCT_COLS + [RATIO_COL, 'donor_ratio_sd_between_replicates', 'n_replicates_with_score']
    cols_order += AUDIT_COLS
    cols_order += ['5_changes', '3_changes', '5_first_ss', '5_second_ss', '3_first_ss', '3_second_ss', '5_firstss', '5_secondss', '3_firstss', '3_secondss', '5_sequence', '3_sequence']
    result = result[[col for col in cols_order if col in result.columns]]
    result = result.sort_values('Count_cpm', ascending=False).reset_index(drop=True)
    print(f"Combination-level rows: {len(result):,}")
    print(f"Classification-audit columns preserved: {all(col in result.columns for col in AUDIT_COLS)}")
    return result

def generate_summary_statistics(df, replicate_names):
    stats = {}
    stats['num_replicates'] = len(replicate_names)
    stats['replicate_names'] = replicate_names
    stats['total_combinations'] = len(df)
    stats['total_junction_reads'] = df['total_junction_reads'].sum()
    stats['unique_5_indices'] = df['5_library_index'].nunique()
    stats['unique_3_indices'] = df['3_library_index'].nunique()
    stats['combinations_in_all_replicates'] = int((df['num_replicates'] == len(replicate_names)).sum())
    stats['combinations_in_one_replicate'] = int((df['num_replicates'] == 1).sum())
    stats['total_barcode_reads'] = df['Count'].sum() if 'Count' in df.columns else np.nan
    print("\n=== SUMMARY STATISTICS ===")
    print(f"Replicates analyzed: {stats['num_replicates']}")
    print(f"Unique combinations: {stats['total_combinations']:,}")
    print(f"Unique 5' indices: {stats['unique_5_indices']:,}")
    print(f"Unique 3' indices: {stats['unique_3_indices']:,}")
    print(f"Combinations in all replicates: {stats['combinations_in_all_replicates']:,}")
    return stats

def save_results_to_excel(df, replicate_df, output_dir, file_name):
    output_file = output_dir / f"Sequence_Level_Analysis_{file_name}.xlsx"
    df_to_save = df.drop(columns=['Count'], errors='ignore').copy()
    with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
        df_to_save.to_excel(writer, sheet_name='All_Combinations', index=False)
        replicate_df.to_excel(writer, sheet_name='Replicate_Level', index=False)
    print(f"\nSaved Excel workbook: {output_file}")
    print(f"All_Combinations: {len(df_to_save):,} rows")
    print(f"Replicate_Level: {len(replicate_df):,} rows")
    return output_file

def generate_summary_report(df, stats, output_dir, file_name):
    output_file = output_dir / f"Sequence_Analysis_Summary_{file_name}.txt"
    lines = ["=" * 80,
             "COMBINED REPLICATE COMBINATION-LEVEL ANALYSIS SUMMARY",
             "=" * 80,
             f"Analysis Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
             f"Combined Sample Name: {file_name}",
             f"Replicates: {', '.join(stats['replicate_names'])}",
             f"Total combinations analyzed: {stats['total_combinations']:,}",
             f"Total junction reads (sum of replicate means): {stats['total_junction_reads']:,.2f}",
             f"Unique 5' library indices: {stats['unique_5_indices']:,}",
             f"Unique 3' library indices: {stats['unique_3_indices']:,}",
             f"Combinations in all barcode replicates: {stats['combinations_in_all_replicates']:,}",
             f"Combinations in only one barcode replicate: {stats['combinations_in_one_replicate']:,}",
             "",
             "CORRECTED CLASSIFICATION AUDIT",
             f"Unique best matches: {df['unique_best_match_reads'].sum():,}",
             f"Ties resolved by support: {df['tie_resolved_by_support_reads'].sum():,}",
             f"Ties resolved by priority: {df['tie_resolved_by_priority_reads'].sum():,}",
             f"Unclassified reads: {df['unclassified_reads'].sum():,}",
             f"Ambiguous junction reads (excluded): {df['ambiguous_junction_reads'].sum():,}",
             "",
             "NOTE: Audit totals in this report cover combinations retained in All_Combinations.",
             "=" * 80,]
    with open(output_file, 'w', encoding='utf-8') as handle:
        handle.write('\n'.join(lines) + '\n')
    print(f"Saved summary report: {output_file}")

print("=" * 80)
print("GORASP1 MULTI-REPLICATE SPLICING ANALYSIS — CORRECTED STEP 3")
print("=" * 80)
print(f"Sample: {SAMPLE_NAME}")
print(f"Replicates: {', '.join(REPLICATE_IDS)}")
print(f"Input date folder: {DATE}")

print("\n=== STEP 1: LOADING INPUT DATA ===")
barcode_df = combine_replicates(REPLICATE_NAMES, load_both_barcodes_data, DATE)
tandem_5_df, tandem_3_df = load_tandem_libraries(TANDEM_5_FILE, TANDEM_3_FILE)
splice_df = combine_replicates(REPLICATE_NAMES, load_splice_data, DATE)

print("\n=== STEP 2: CLASSIFICATION VALIDATION ===")
validate_splice_counts(splice_df)

print("\n=== STEP 3: REPLICATE-LEVEL ANALYSIS ===")
replicate_result_df = create_replicate_level_analysis(splice_df, tandem_5_df, tandem_3_df)

print("\n=== STEP 4: COMBINATION-LEVEL ANALYSIS ===")
result_df = create_combination_level_analysis(barcode_df, tandem_5_df, tandem_3_df, splice_df)

print("\n=== STEP 5: SUMMARY STATISTICS ===")
stats = generate_summary_statistics(result_df, REPLICATE_NAMES)

print("\n=== STEP 6: SAVE RESULTS ===")
save_results_to_excel(result_df, replicate_result_df, OUTPUT_DIR, SAMPLE_NAME)
generate_summary_report(result_df, stats, OUTPUT_DIR, SAMPLE_NAME)

print("\n" + "=" * 80)
print("GORASP1 STEP 3 ANALYSIS COMPLETED SUCCESSFULLY")
print("=" * 80)