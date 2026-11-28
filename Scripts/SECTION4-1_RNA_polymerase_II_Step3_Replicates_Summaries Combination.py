import os
from pathlib import Path
from datetime import datetime
import pandas as pd
import numpy as np

os.chdir(os.path.dirname(os.path.abspath(__file__)))

SAMPLE_NAME = "Fast-R"
DATE = "2026July"
REPLICATE_IDS = [""]
REPLICATE_NAMES = [SAMPLE_NAME]
TANDEM_5_FILE = "5' tandem.xlsx"
TANDEM_3_FILE = "3' tandem.xlsx"
OUTPUT_DIR_PM570 = Path(f"{DATE}/{SAMPLE_NAME}/All_Replicates_Summaries/pm570_routed")
OUTPUT_DIR_PM570.mkdir(parents=True, exist_ok=True)
COUNT_COLS = [ "donor1_acc1_count", "donor1_acc2_count", "donor2_acc1_count", "donor2_acc2_count", "no_acc_used_count",]
PCT_COLS = [col.replace("_count", "_pct") for col in COUNT_COLS]
AUDIT_COLS = [ "unique_best_match_reads", "unique_exact_match_reads", "unique_one_mismatch_reads", "tie_resolved_by_support_reads",
              "tie_resolved_by_priority_reads", "unclassified_reads",]
CLASSIFIED_AUDIT_COLS = ["unique_best_match_reads", "tie_resolved_by_support_reads", "tie_resolved_by_priority_reads",]
RATIO_COL = "log10_donor_ratio_[(D1-A1/D2-A1)/(D1-A2/D2-A2)]"

def load_tandem_libraries():
    five = pd.read_excel(TANDEM_5_FILE)
    three = pd.read_excel(TANDEM_3_FILE)
    print(f"Loaded {len(five):,} 5' and {len(three):,} 3' reference sequences.")
    return five, three

def load_both_barcodes_data(sample_name, date):
    path = Path(f"{date}/{sample_name}/Barcode_Analysis/both_barcodes_matched.csv")
    if not path.exists():
        print(f"Missing barcode file: {path}")
        return None
    df = pd.read_csv(path)
    df["replicate"] = sample_name
    return df

def load_splice_data_pm570_routed(sample_name, date):
    path = Path(f"{date}/{sample_name}/Splicing_Detection/pm570_routed/Sequence_Parts_and_Ratios_{sample_name}_corrected.xlsx")
    if not path.exists():
        print(f"Missing pm570 splice file: {path}")
        return None
    df = pd.read_excel(path, sheet_name="Sequence_Analysis")
    df["replicate"] = sample_name
    return df

def combine_replicates(replicate_names, loader, date):
    frames = []
    for sample in replicate_names:
        frame = loader(sample, date)
        if frame is not None:
            frames.append(frame)
    if not frames:
        return None
    return pd.concat(frames, ignore_index=True)

def validate_splice_counts(df, label):
    missing = [col for col in COUNT_COLS + ["total_junction_reads"] if col not in df.columns]
    if missing:
        raise ValueError(f"{label}: missing count columns: {missing}")
    for col in COUNT_COLS + ["total_junction_reads"]:
        df[col] = pd.to_numeric(df[col], errors="raise")
    if df[COUNT_COLS + ["total_junction_reads"]].isna().any().any():
        raise ValueError(f"{label}: missing junction counts.")
    if (df[COUNT_COLS + ["total_junction_reads"]] < 0).any().any():
        raise ValueError(f"{label}: negative junction counts.")
    mismatch = df[COUNT_COLS].sum(axis=1).ne(df["total_junction_reads"])
    if mismatch.any():
        raise ValueError(f"{label}: {mismatch.sum():,} combinations have inconsistent junction counts.")
    available = [col for col in AUDIT_COLS if col in df.columns]
    for col in available:
        df[col] = pd.to_numeric(df[col], errors="raise")
    if all(col in df.columns for col in CLASSIFIED_AUDIT_COLS):
        audit_sum = df[CLASSIFIED_AUDIT_COLS].sum(axis=1, min_count=3)
        invalid = audit_sum.isna() | audit_sum.ne(df["total_junction_reads"])
        if invalid.any():
            raise ValueError(f"{label}: {invalid.sum():,} combinations have inconsistent classification audits.")
    print(f"{label}: {len(df):,} combinations passed count validation.")
    print(f"{label}: available audit columns: {available}")
    return df

def calculate_donor_ratio_renormalized(d11, d12, d21, d22):
    total = d11 + d12 + d21 + d22
    if total == 0:
        return np.nan
    ratio_a1 = (d11 + 1) / (d21 + 1)
    ratio_a2 = (d12 + 1) / (d22 + 1)
    return round(np.log10(ratio_a1 / ratio_a2), 4)

def add_splicing_metrics(df):
    result = df.copy()
    for count_col in COUNT_COLS:
        pct_col = count_col.replace("_count", "_pct")
        result[pct_col] = (100 * result[count_col] / result["total_junction_reads"]).fillna(0)
    result[RATIO_COL] = result.apply(lambda row: calculate_donor_ratio_renormalized(row["donor1_acc1_count"],
                                                                                    row["donor1_acc2_count"],
                                                                                    row["donor2_acc1_count"],
                                                                                    row["donor2_acc2_count"],), axis=1)
    result["splice_events"] = (result[COUNT_COLS[:4]] > 0).sum(axis=1)
    return result

def add_reference_metadata(df, tandem_5_df, tandem_3_df):
    result = df.copy()
    five_columns = ["library index", "gene name", "subset", "first_ss", "second_ss", "firstss", "secondss", "sequence", "distance between donors", "changes"]
    three_columns = ["library index", "gene name", "subset", "first_ss", "second_ss", "firstss", "secondss", "sequence", "diff_nt", "changes"]
    five_columns = [col for col in five_columns if col in tandem_5_df.columns]
    three_columns = [col for col in three_columns if col in tandem_3_df.columns]
    five = tandem_5_df[five_columns].copy()
    three = tandem_3_df[three_columns].copy()
    five = five.rename(columns={"library index": "5_library_index",
                                "gene name": "5_gene_name",
                                "subset": "5_subset",
                                "first_ss": "5_first_ss",
                                "second_ss": "5_second_ss",
                                "firstss": "5_firstss",
                                "secondss": "5_secondss",
                                "sequence": "5_sequence",
                                "distance between donors": "5_distance_between_donors",
                                "changes": "5_changes",})
    three = three.rename(columns={"library index": "3_library_index",
                                  "gene name": "3_gene_name",
                                  "subset": "3_subset",
                                  "first_ss": "3_first_ss",
                                  "second_ss": "3_second_ss",
                                  "firstss": "3_firstss",
                                  "secondss": "3_secondss",
                                  "sequence": "3_sequence",
                                  "diff_nt": "3_distance_between_acceptors",
                                  "changes": "3_changes",})
    result = result.merge(five, on="5_library_index", how="left", validate="many_to_one")
    result = result.merge(three, on="3_library_index", how="left", validate="many_to_one")
    return result

def create_replicate_level_analysis(splice_df, tandem_5_df, tandem_3_df):
    result = add_splicing_metrics(splice_df)
    result["replicate_total_junction_reads"] = result.groupby("replicate")["total_junction_reads"].transform("sum")
    result["total_junction_reads_cpm"] = (1e6 * result["total_junction_reads"] / result["replicate_total_junction_reads"]).fillna(0)
    result = result.rename(columns={"library_index_5": "5_library_index", "library_index_3": "3_library_index"})
    result = add_reference_metadata(result, tandem_5_df, tandem_3_df)
    cols_order = ["replicate", "5_library_index", "3_library_index", "5_gene_name", "3_gene_name", "5_subset", "3_subset",
                  "5_distance_between_donors", "3_distance_between_acceptors", "total_junction_reads", "replicate_total_junction_reads", 
                  "total_junction_reads_cpm", "splice_events",] + COUNT_COLS + PCT_COLS + [RATIO_COL, "5_changes", "3_changes",
                                                                                           "5_first_ss", "5_second_ss", "3_first_ss", "3_second_ss",
                                                                                           "5_firstss", "5_secondss", "3_firstss", "3_secondss",]
    cols_order.extend(col for col in AUDIT_COLS if col in result.columns)
    result = result[[col for col in cols_order if col in result.columns]]
    print(f"Created Replicate_Level: {len(result):,} rows.")
    return result

def create_combination_level_analysis(barcode_df, tandem_5_df, tandem_3_df, splice_df):
    barcode = barcode_df.copy()
    barcode["Count_cpm"] = 1e6 * barcode["Count"] / barcode.groupby("replicate")["Count"].transform("sum")
    barcode_agg = barcode.groupby(["5_Tandem_Library_Indices", "3_Tandem_Library_Indices"]).agg(
        Count=("Count", "sum"), Count_cpm=("Count_cpm", "sum"), replicate=("replicate", lambda x: ",".join(sorted(x.unique()))),).reset_index()
    barcode_agg["Count_cpm"] = (barcode_agg["Count_cpm"] / barcode["replicate"].nunique()).round(2)
    barcode_agg["num_replicates"] = barcode_agg["replicate"].str.split(",").str.len()
    barcode_agg = barcode_agg.rename(columns={"5_Tandem_Library_Indices": "5_library_index", "3_Tandem_Library_Indices": "3_library_index",})
    splice = add_splicing_metrics(splice_df)
    depth = splice.groupby("replicate")["total_junction_reads"].transform("sum")
    splice["total_junction_reads_cpm"] = (1e6 * splice["total_junction_reads"] / depth).fillna(0)
    available_audit = [col for col in AUDIT_COLS if col in splice.columns]
    aggregation = {col: (col, "mean") for col in COUNT_COLS + PCT_COLS}
    aggregation.update({col: (col, "mean") for col in available_audit})
    aggregation.update({RATIO_COL: (RATIO_COL, "mean"),
                        "donor_ratio_sd_between_replicates": (RATIO_COL, "std"),
                        "n_replicates_with_score": (RATIO_COL, "count"),
                        "total_junction_reads": ("total_junction_reads", "mean"),
                        "total_junction_reads_cpm": ("total_junction_reads_cpm", "sum"),
                        "replicate": ("replicate", lambda x: ",".join(sorted(x.unique()))),})
    splice_agg = splice.groupby(["library_index_5", "library_index_3"]).agg(**aggregation).reset_index()
    splice_agg["total_junction_reads_cpm"] = (splice_agg["total_junction_reads_cpm"] / splice["replicate"].nunique()).round(2)
    splice_agg = splice_agg.rename(columns={"library_index_5": "5_library_index", "library_index_3": "3_library_index",})
    result = barcode_agg.merge(splice_agg, on=["5_library_index", "3_library_index"], how="inner", suffixes=("", "_splice"), validate="one_to_one")
    result = result.drop(columns=["replicate_splice"], errors="ignore")
    result = add_reference_metadata(result, tandem_5_df, tandem_3_df)
    result["splice_events"] = (result[COUNT_COLS[:4]] > 0).sum(axis=1)
    result = result.drop(columns=COUNT_COLS)
    result[PCT_COLS] = result[PCT_COLS].round(2)
    result[RATIO_COL] = result[RATIO_COL].round(4)
    result["donor_ratio_sd_between_replicates"] = result["donor_ratio_sd_between_replicates"].round(4)
    cols_order = ["5_library_index", "3_library_index", "Count", "Count_cpm", "num_replicates", "replicate",
                  "5_gene_name", "3_gene_name", "5_subset", "3_subset", "5_distance_between_donors", "3_distance_between_acceptors",
                  "total_junction_reads", "total_junction_reads_cpm", "splice_events",
                  ] + PCT_COLS + [RATIO_COL, "donor_ratio_sd_between_replicates", "n_replicates_with_score", "5_changes", "3_changes",
                                  "5_first_ss", "5_second_ss", "3_first_ss", "3_second_ss", "5_firstss", "5_secondss", "3_firstss", "3_secondss",
                                  "5_sequence", "3_sequence",]
    cols_order.extend(available_audit)
    result = result[[col for col in cols_order if col in result.columns]]
    result = result.sort_values("Count_cpm", ascending=False).reset_index(drop=True)
    print(f"Created pm570 All_Combinations: {len(result):,} rows.")
    return result

def generate_summary_statistics(df, replicate_names, label):
    stats = {"num_replicates": len(replicate_names),
             "replicate_names": replicate_names,
             "total_combinations": len(df),
             "total_junction_reads": df["total_junction_reads"].sum(),
             "unique_5_indices": df["5_library_index"].nunique(),
             "unique_3_indices": df["3_library_index"].nunique(),
             "combinations_in_all_replicates": int((df["num_replicates"] == len(replicate_names)).sum()),
             "combinations_in_one_replicate": int((df["num_replicates"] == 1).sum()),}
    if "Count" in df.columns:
        stats["total_barcode_reads"] = df["Count"].sum()
        stats["avg_reads_per_combination"] = df["Count"].mean()
        stats["median_reads_per_combination"] = df["Count"].median()
    print(f"\n{label}: {stats['total_combinations']:,} combinations.")
    print(f"Total junction reads: {stats['total_junction_reads']:,.0f}")
    return stats

def save_results_to_excel_pm570(df, replicate_df, output_dir, file_name):
    path = output_dir / f"Sequence_Level_Analysis_{file_name}.xlsx"
    combined = df.drop(columns=["Count"], errors="ignore")
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        combined.to_excel(writer, sheet_name="All_Combinations", index=False)
        replicate_df.to_excel(writer, sheet_name="Replicate_Level", index=False)
    print(f"Saved: {path}")
    return path

def generate_summary_report(df, stats, output_dir, file_name, label):
    path = output_dir / f"Sequence_Analysis_Summary_{file_name}.txt"
    lines = ["=" * 80,
             f"COMBINED REPLICATE COMBINATION-LEVEL ANALYSIS SUMMARY ({label})",
             "=" * 80,
             f"Analysis Date: {datetime.now():%Y-%m-%d %H:%M:%S}",
             f"Combined Sample Name: {file_name}",
             f"Number of replicates: {stats['num_replicates']}",
             f"Replicate names: {', '.join(stats['replicate_names'])}",
             f"Total combinations analyzed: {stats['total_combinations']:,}",
             f"Total junction reads: {stats['total_junction_reads']:,.0f}",
             f"Unique 5' library indices: {stats['unique_5_indices']}",
             f"Unique 3' library indices: {stats['unique_3_indices']}",
             f"Combinations in all replicates: {stats['combinations_in_all_replicates']:,}",
             f"Combinations in only one replicate: {stats['combinations_in_one_replicate']:,}",]
    if "total_barcode_reads" in stats:
        lines.append(f"Total barcode reads: {stats['total_barcode_reads']:,.0f}")
        lines.append(f"Average reads per combination: {stats['avg_reads_per_combination']:.2f}")
        lines.append(f"Median reads per combination: {stats['median_reads_per_combination']:.0f}")
    sort_col = "Count" if "Count" in df.columns else "total_junction_reads"
    top = df.sort_values(sort_col, ascending=False).head(10)
    lines.append("\nTOP 10 COMBINATIONS BY READ COUNT")
    for rank, (_, row) in enumerate(top.iterrows(), start=1):
        lines.append(f"{rank}. 5':{row['5_library_index']} + 3':{row['3_library_index']}")
        lines.append(f"   Junction reads: {row['total_junction_reads']:,.0f}")
        lines.append(f"   Found in {row['num_replicates']} replicate(s): {row['replicate']}")
        lines.append(f"   5' gene: {row.get('5_gene_name', 'NA')}, 3' gene: {row.get('3_gene_name', 'NA')}")
        lines.append(f"   Donor ratio: {row[RATIO_COL]}")
    for index_col, gene_col, heading in [("5_library_index", "5_gene_name", "TOP 5' INDICES"), ("3_library_index", "3_gene_name", "TOP 3' INDICES")]:
        lines.append(f"\n{heading}")
        top_indices = df.groupby(index_col)[sort_col].sum().sort_values(ascending=False).head(5)
        for rank, (index, count) in enumerate(top_indices.items(), start=1):
            gene_values = df.loc[df[index_col] == index, gene_col].dropna() if gene_col in df.columns else pd.Series(dtype=str)
            gene = gene_values.iloc[0] if not gene_values.empty else "NA"
            lines.append(f"{rank}. Index {index} ({gene}): {count:,.0f} reads")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved: {path}")
    return path

print("=" * 80)
print(f"STEP 3 — CORRECTED CLASSIFICATION AUDIT — {SAMPLE_NAME}")
print("=" * 80)
tandem_5_df, tandem_3_df = load_tandem_libraries()
barcode_df = combine_replicates(REPLICATE_NAMES, load_both_barcodes_data, DATE)
splice_df_570 = combine_replicates(REPLICATE_NAMES, load_splice_data_pm570_routed, DATE)
if barcode_df is not None and splice_df_570 is not None:
    ambiguous = barcode_df["3_Tandem_Library_Indices"].astype(str).str.contains(";", na=False) | barcode_df["5_Tandem_Library_Indices"].astype(str).str.contains(";", na=False)
    barcode_df = barcode_df.loc[~ambiguous].copy()
    barcode_df["3_Tandem_Library_Indices"] = barcode_df["3_Tandem_Library_Indices"].astype(int)
    barcode_df["5_Tandem_Library_Indices"] = barcode_df["5_Tandem_Library_Indices"].astype(int)
    splice_df_570 = validate_splice_counts(splice_df_570, "pm570")
    replicate_df_570 = create_replicate_level_analysis(splice_df_570, tandem_5_df, tandem_3_df)
    result_df_570 = create_combination_level_analysis(barcode_df, tandem_5_df, tandem_3_df, splice_df_570)
    stats_570 = generate_summary_statistics(result_df_570, REPLICATE_NAMES, "pm570-routed")
    save_results_to_excel_pm570(result_df_570, replicate_df_570, OUTPUT_DIR_PM570, SAMPLE_NAME)
    generate_summary_report(result_df_570, stats_570, OUTPUT_DIR_PM570, SAMPLE_NAME, "pm570-routed")
else:
    print("Skipping pm570: required input data missing.")

print("=" * 80)
print("STEP 3 COMPLETE — CLASSIFICATION AUDIT COLUMNS PRESERVED")
print("=" * 80)
