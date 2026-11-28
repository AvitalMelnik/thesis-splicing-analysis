import os
from pathlib import Path
from collections import Counter
import pandas as pd
import numpy as np
from tqdm import tqdm

os.chdir(os.path.dirname(os.path.abspath(__file__)))

SAMPLE_NAME = "WT-S"
DATE = "2026July"
TANDEM_5_FILE = "5' tandem.xlsx"
TANDEM_3_FILE = "3' tandem.xlsx"
BARCODE_DIR = f"{DATE}/{SAMPLE_NAME}/Barcode_Analysis"
PM570_COMBINATIONS_FILE = f"{BARCODE_DIR}/both_barcodes_matched.csv"
OUTPUT_DIR_PM570 = Path(f"{DATE}/{SAMPLE_NAME}/Splicing_Detection/pm570_routed")
DONOR1_POS = 72
ACCEPTOR1_POS = 120
JUNCTION_HALF_LEN = 8
MAX_JUNCTION_MISMATCHES = 1
JUNCTION_PRIORITY = ("donor1_acc1", "donor1_acc2", "donor2_acc1", "donor2_acc2", "no_acc_used",)
COUNT_COLUMNS = [f"{name}_count" for name in JUNCTION_PRIORITY]
SCORE_COLUMN = "log10_donor_ratio_[(D1-A1/D2-A1)/(D1-A2/D2-A2)]"
OUTPUT_DIR_PM570.mkdir(parents=True, exist_ok=True)

def hamming_distance(first, second):
    if len(first) != len(second):
        return float("inf")
    return sum(a != b for a, b in zip(first, second))

def extract_motif(sequence, start, length=JUNCTION_HALF_LEN):
    sequence = str(sequence).upper()
    start = int(start)
    if start < 0 or start + length > len(sequence):
        return ""
    return sequence[start:start + length]

def build_junction_signatures(metadata):
    ref5 = metadata["ref_sequence_5"]
    ref3 = metadata["ref_sequence_3"]
    d1 = extract_motif(ref5, metadata["donor1_pos"])
    d2 = extract_motif(ref5, metadata["donor2_pos"])
    a1 = extract_motif(ref3, metadata["acceptor1_pos"])
    a2 = extract_motif(ref3, metadata["acceptor2_pos"])
    before_a1 = extract_motif(ref3, metadata["acceptor1_pos"] - JUNCTION_HALF_LEN)
    parts = {"donor1_acc1": (d1, a1),
             "donor1_acc2": (d1, a2),
             "donor2_acc1": (d2, a1),
             "donor2_acc2": (d2, a2),
             "no_acc_used": (before_a1, a1),}
    return {label: left + right for label, (left, right) in parts.items() if len(left) == JUNCTION_HALF_LEN and len(right) == JUNCTION_HALF_LEN}

def analyze_junctions(read_sequence, metadata):
    read = str(read_sequence).strip().upper()
    signatures = build_junction_signatures(metadata)
    window_length = 2 * JUNCTION_HALF_LEN
    if len(read) < window_length or not signatures:
        return (), None
    windows = [read[i:i + window_length] for i in range(len(read) - window_length + 1)]
    minimum_distance = MAX_JUNCTION_MISMATCHES + 1
    best_labels = []
    for label, signature in signatures.items():
        distance = min(hamming_distance(window, signature) for window in windows)
        if distance < minimum_distance:
            minimum_distance = distance
            best_labels = [label]
        elif distance == minimum_distance:
            best_labels.append(label)
    if minimum_distance > MAX_JUNCTION_MISMATCHES:
        return (), None
    return tuple(best_labels), minimum_distance

def classify_combination_reads(reads, metadata):
    counts = Counter({label: 0 for label in JUNCTION_PRIORITY})
    audit = Counter()
    pending = []
    for read in reads:
        labels, distance = analyze_junctions(read, metadata)
        if not labels:
            audit["unclassified_reads"] += 1
            continue
        if len(labels) == 1:
            counts[labels[0]] += 1
            audit["unique_best_match_reads"] += 1
            if distance == 0:
                audit["unique_exact_match_reads"] += 1
            else:
                audit["unique_one_mismatch_reads"] += 1
        else:
            pending.append(labels)
    unique_support = counts.copy()
    for labels in pending:
        strongest_count = max(unique_support[label] for label in labels)
        strongest_labels = [label for label in labels if unique_support[label] == strongest_count]
        if len(strongest_labels) == 1:
            chosen = strongest_labels[0]
            audit["tie_resolved_by_support_reads"] += 1
        else:
            chosen = next(label for label in JUNCTION_PRIORITY if label in strongest_labels)
            audit["tie_resolved_by_priority_reads"] += 1
        counts[chosen] += 1
    total = sum(counts.values())
    assert total + audit["unclassified_reads"] == len(reads)
    return counts, total, audit

def calculate_donor_ratio(counts):
    values = [counts[label] for label in JUNCTION_PRIORITY[:4]]
    spliced_total = sum(values)
    if spliced_total == 0:
        return np.nan
    p11, p12, p21, p22 = [100 * value / spliced_total for value in values]
    score = np.log10(((p11 + 1) / (p21 + 1)) / ((p12 + 1) / (p22 + 1)))
    return round(score, 4)

def make_output_rows(lib5, lib3, metadata, counts, total, audit, expected_count=0):
    signatures = build_junction_signatures(metadata)
    main_row = {"library_index_3": lib3,
                "library_index_5": lib5,
                "expected_count": expected_count,
                "total_junction_reads": total,
                "donor1_pos": metadata["donor1_pos"] + 1,
                "donor2_pos": metadata["donor2_pos"] + 1,
                "acceptor1_pos": metadata["acceptor1_pos"] + 1,
                "acceptor2_pos": metadata["acceptor2_pos"] + 1,
                "distance_between_donors": metadata["distance_between_donors"],
                "distance_between_acceptors": metadata["distance_between_acceptors"],}
    for label in JUNCTION_PRIORITY:
        main_row[f"{label}_count"] = counts[label]
        main_row[f"{label}_sequence"] = signatures.get(label, "")
    sequence_row = {"library_index_5": lib5,
                    "library_index_3": lib3,
                    "total_junction_reads": total,}
    for label in JUNCTION_PRIORITY:
        sequence_row[f"{label}_count"] = counts[label]
        sequence_row[f"{label}_pct"] = round(100 * counts[label] / total, 2) if total else 0
    sequence_row[SCORE_COLUMN] = calculate_donor_ratio(counts)
    sequence_row["distance_between_donors"] = metadata["distance_between_donors"]
    sequence_row["distance_between_acceptors"] = metadata["distance_between_acceptors"]
    sequence_row["expected_count"] = expected_count
    for key in ("unique_best_match_reads", "unique_exact_match_reads", "unique_one_mismatch_reads", "tie_resolved_by_support_reads",
                "tie_resolved_by_priority_reads", "unclassified_reads",):
        main_row[key] = audit[key]
        sequence_row[key] = audit[key]
    assert sum(counts.values()) == total
    return main_row, sequence_row

def save_splicing_outputs(main_rows, sequence_rows, output_dir):
    if not main_rows:
        print(f"No classified junction reads for {output_dir}")
        return
    main_path = output_dir / f"Splice_junctions_analysis_{SAMPLE_NAME}.xlsx"
    sequence_path = output_dir / f"Sequence_Parts_and_Ratios_{SAMPLE_NAME}.xlsx"
    with pd.ExcelWriter(main_path, engine="openpyxl") as writer:
        pd.DataFrame(main_rows).to_excel(writer, sheet_name="Splicing_Results", index=False)
    with pd.ExcelWriter(sequence_path, engine="openpyxl") as writer:
        pd.DataFrame(sequence_rows).to_excel(writer, sheet_name="Sequence_Analysis", index=False)
    print(f"Saved: {main_path}")
    print(f"Saved: {sequence_path}")

def metadata_from_references(lib5, lib3, five_lookup, three_lookup):
    five = five_lookup.get(lib5)
    three = three_lookup.get(lib3)
    if five is None or three is None:
        return None
    donor_distance = int(five["distance between donors"])
    acceptor_distance = int(three["diff_nt"])

    return {"ref_sequence_5": str(five["sequence"]).upper(),
            "ref_sequence_3": str(three["sequence"]).upper(),
            "donor1_pos": DONOR1_POS,
            "donor2_pos": DONOR1_POS + donor_distance,
             "acceptor1_pos": ACCEPTOR1_POS,
             "acceptor2_pos": ACCEPTOR1_POS + acceptor_distance,
             "distance_between_donors": donor_distance,
             "distance_between_acceptors": acceptor_distance,}

print("=" * 80)
print(f"STEP 2 — CORRECTED SPLICE JUNCTION ANALYSIS: {SAMPLE_NAME}")
print("=" * 80)
five_df = pd.read_excel(TANDEM_5_FILE)
three_df = pd.read_excel(TANDEM_3_FILE)
five_lookup = {int(row["library index"]): row for _, row in five_df.iterrows()}
three_lookup = {int(row["library index"]): row for _, row in three_df.iterrows()}

print("\npm570-ROUTED SPLICE ANALYSIS")
if Path(PM570_COMBINATIONS_FILE).exists():
    combinations_df = pd.read_csv(PM570_COMBINATIONS_FILE, dtype={"3_Tandem_Library_Indices": str, "5_Tandem_Library_Indices": str},)
    ambiguous_mask = (combinations_df["3_Tandem_Library_Indices"].str.contains(";", na=False) | combinations_df["5_Tandem_Library_Indices"].str.contains(";", na=False))
    print(f"Excluded ambiguous barcode rows: {ambiguous_mask.sum():,}")
    combinations_df = combinations_df.loc[~ambiguous_mask].copy()
    combinations_df["3_Tandem_Library_Indices"] = combinations_df["3_Tandem_Library_Indices"].astype(int)
    combinations_df["5_Tandem_Library_Indices"] = combinations_df["5_Tandem_Library_Indices"].astype(int)
    grouped = combinations_df.groupby(["3_Tandem_Library_Indices", "5_Tandem_Library_Indices"], sort=False,)
    main_rows_a = []
    sequence_rows_a = []
    overall_audit = Counter()
    for (lib3, lib5), group in tqdm(grouped, desc="Classifying pm570 reporters"):
        metadata = metadata_from_references(lib5, lib3, five_lookup, three_lookup)
        if metadata is None:
            continue
        reads = []
        for value in group["R1_Sequences"].dropna():
            reads.extend(seq.strip() for seq in str(value).split("; ") if seq.strip())
        counts, total, audit = classify_combination_reads(reads, metadata)
        overall_audit.update(audit)
        if total == 0:
            continue
        expected_count = group["Count"].sum()
        main_row, sequence_row = make_output_rows(lib5, lib3, metadata, counts, total, audit, expected_count)
        main_rows_a.append(main_row)
        sequence_rows_a.append(sequence_row)
    save_splicing_outputs(main_rows_a, sequence_rows_a, OUTPUT_DIR_PM570)
    print(f"pm570 combinations with classified reads: {len(main_rows_a):,}")
    print(f"pm570 classification audit: {dict(overall_audit)}")
else:
    print(f"Skipping pm570: missing {PM570_COMBINATIONS_FILE}")

print("\n" + "=" * 80)
print("CORRECTED STEP 2 COMPLETE")
print("=" * 80)
