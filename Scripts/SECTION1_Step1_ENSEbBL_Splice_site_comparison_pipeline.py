import gzip
import os 
import pandas as pd 
import numpy as np 
from collections import defaultdict
from itertools import combinations 
from scipy.stats import chi2_contingency
import openpyxl
from openpyxl.styles import PatternFill, Font, Alignment
from openpyxl.utils import get_column_letter

os.chdir(os.path.dirname(os.path.abspath(__file__)))

# ─── CONFIG ───────────────────────────────────────────────────────────────────
gff_file  = "Homo_sapiens.GRCh38.115.gff3"
out_dir   = "Splice_site_competition_analysis" 
threshold = 50 
MAX_CASSETTE_EXON_SIZE = 5000
os.makedirs(out_dir, exist_ok=True)
# ──────────────────────────────────────────────────────────────────────────────

opener = gzip.open if gff_file.endswith(".gz") else open 

# === STEP 1: Pass 1 — map transcript IDs to gene IDs via mRNA lines ============
transcript_to_gene = {}                 
print("Pass 1: mapping transcripts to genes...")                                                    
with opener(gff_file, "rt") as f:  
    for line in f:   
        if line.startswith("#"):  
            continue
        cols = line.strip().split("\t")
        if len(cols) < 9:  
            continue
        if cols[2] != "mRNA": 
            continue
        attr_dict = {}  
        for attr in cols[8].split(";"):
            attr = attr.strip()
            if "=" in attr:  
                key, value = attr.split("=", 1)  
                attr_dict[key.strip()] = value.strip()  
        tx_id   = attr_dict.get("ID", "").replace("transcript:", "") 
        gene_id = attr_dict.get("Parent", "").replace("gene:", "") 
        if tx_id and gene_id:                               
            transcript_to_gene[tx_id] = gene_id 
print(f"  Mapped {len(transcript_to_gene)} transcripts to genes.")

# === STEP 2: Pass 2 — collect exons + chromosome per transcript ================
gene_data            = defaultdict(lambda: defaultdict(list)) 
transcript_to_chrom  = {}    
transcript_to_strand = {}              
print("Pass 2: collecting exons and chromosomes...")   
with opener(gff_file, "rt") as f:   
    for line in f:                 
        if line.startswith("#"):
            continue
        cols = line.strip().split("\t") 
        if len(cols) < 9:               
            continue
        if cols[2] != "exon":  
            continue
        chrom  = cols[0]    
        strand = cols[6]         
        start  = int(cols[3])             
        end    = int(cols[4])  
        attr_dict = {}         
        for attr in cols[8].split(";"): 
            attr = attr.strip()        
            if "=" in attr:    
                key, value = attr.split("=", 1)    
                attr_dict[key.strip()] = value.strip()  
        parent  = attr_dict.get("Parent", "").replace("transcript:", "") 
        gene_id = transcript_to_gene.get(parent, "")
        if not gene_id: 
            continue
        gene_data[gene_id][parent].append((start, end))          
        transcript_to_chrom[parent]  = chrom                            
        transcript_to_strand[parent] = strand                                      
print(f"  Found {len(gene_data)} genes.")    


# === STEP 3: Derive introns and build the unique intron table (gene-aware) =====
def get_introns(exons):
    exons_sorted = sorted(exons, key=lambda x: x[0]) 
    introns = []                                      
    for i in range(len(exons_sorted) - 1):       
        intron_start = exons_sorted[i][1] + 1       
        intron_end   = exons_sorted[i + 1][0] - 1  
        if intron_start < intron_end:              
            introns.append((intron_start, intron_end))
    return introns 

print("Building unique intron table...")                                                            
intron_map = {}  
for gene_id, transcripts in gene_data.items(): 
    for tx_id, exons in transcripts.items():     
        chrom   = transcript_to_chrom.get(tx_id, "?")  
        strand  = transcript_to_strand.get(tx_id, "?")  
        introns = get_introns(exons)  
        for intron in introns:
            key = (chrom, intron[0], intron[1], gene_id, strand)    
            if key not in intron_map: 
                intron_map[key] = {"transcripts": set()} 
            intron_map[key]["transcripts"].add(tx_id) 
intron_rows = []                                           
for (chrom, start, end, gene_id, strand), info in intron_map.items(): 
    intron_name = f"{chrom}_{start}_{end}"                     
    donor    = start if strand == "+" else end    
    acceptor = end   if strand == "+" else start  
    intron_rows.append({"intron_name":      intron_name, 
                         "chromosome":      chrom,      
                         "strand":          strand,     
                         "donor":           donor,      
                         "acceptor":        acceptor,     
                         "start":           start,  
                         "end":             end,     
                         "gene_id":         gene_id,
                         "transcript_count": len(info["transcripts"]),
                         "transcripts":     ";".join(sorted(info["transcripts"])),}) 
df_introns = pd.DataFrame(intron_rows)      
chrom_order = {**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24, "MT": 25}     
df_introns["chrom_sort"] = df_introns["chromosome"].map(lambda c: chrom_order.get(c, 99))    
df_introns = df_introns.sort_values(["chrom_sort", "gene_id", "start", "end"]).reset_index(drop=True) 
df_introns = df_introns.drop(columns=["chrom_sort"])  
print(f"  Unique introns: {len(df_introns)}")   

# === STEP 4: Group overlapping introns — gene-aware, using Union-Find ==========
print("Grouping overlapping introns...")                                                            

def introns_share_site(a, b, thr):
    donor_a,    donor_b    = df_introns.at[a, "donor"],    df_introns.at[b, "donor"]  
    acceptor_a, acceptor_b = df_introns.at[a, "acceptor"], df_introns.at[b, "acceptor"]  
    return abs(donor_a - donor_b) <= thr or abs(acceptor_a - acceptor_b) <= thr    

gene_intron_idx = defaultdict(list)      
for idx, row in df_introns.iterrows():     
    gene_intron_idx[row["gene_id"]].append(idx)   
parent = list(range(len(df_introns)))      

def find(x):
    while parent[x] != x:                               
        parent[x] = parent[parent[x]]                                    
        x = parent[x]                                                  
    return x                                          

def union(x, y):
    rx, ry = find(x), find(y)                     
    if rx != ry:                                         
        parent[rx] = ry                                   

for gene_id, indices in gene_intron_idx.items():                  
    for a, b in combinations(indices, 2):                          
        if introns_share_site(a, b, threshold):                                  
            union(a, b)  
group_dict = defaultdict(list)    
for idx in range(len(df_introns)):
    group_dict[find(idx)].append(idx) 


# === STEP 5: Cassette exon detection and group splitting =======================

print("Detecting and splitting cassette exon groups...")                                            

gene_internal_exon_list = defaultdict(list)     
for gene_id, transcripts in gene_data.items():   
    for tx_id, exons in transcripts.items():  
        exons_sorted = sorted(exons, key=lambda x: x[0])  
        if len(exons_sorted) < 3:  
            continue
        gene_internal_exon_list[gene_id].extend(exons_sorted[1:-1])

def find_cassette_exons(intron_start, intron_end, gene_id):
    cassette_exons = []  
    seen = set()             
    for exon_start, exon_end in gene_internal_exon_list[gene_id]:      
        if exon_start > intron_start and exon_end < intron_end:  
            key = (exon_start, exon_end)                      
            if key not in seen:        
                seen.add(key)        
                cassette_exons.append(key)    
    return cassette_exons                        

final_group_dict  = defaultdict(list)   
edge_case_indices = []              
next_group_key    = max(group_dict.keys()) + 1  
orphaned_indices  = []                 

def resolve_cassette_group(indices, gene_id):
    candidates = []                 
    for idx in indices:              
        cassette_exons = find_cassette_exons(df_introns.at[idx, "start"], df_introns.at[idx, "end"], gene_id)  
        if cassette_exons:                               
            candidates.append((idx, cassette_exons))                     
    candidates.sort(key=lambda c: -(df_introns.at[c[0], "end"] - df_introns.at[c[0], "start"])) 
    for li_idx, cassette_exons in candidates:    
        if len(cassette_exons) > 1: 
            evidenced_exons = []              
            for ex_start, ex_end in cassette_exons:       
                if ex_end - ex_start > MAX_CASSETTE_EXON_SIZE:   
                    continue
                trial_skip = [i for i in indices if df_introns.at[i, "start"] < ex_start and df_introns.at[i, "end"] > ex_end]  
                trial_pre  = [i for i in indices if i not in trial_skip and df_introns.at[i, "end"]   < ex_start]   
                trial_post = [i for i in indices if i not in trial_skip and df_introns.at[i, "start"] > ex_end] 
                if not trial_pre and not trial_post:  
                    continue                                 
                evidenced_exons.append((ex_start, ex_end)) 
            if not evidenced_exons:               
                continue                                                        
            n_ex = len(evidenced_exons)  
            ex_parent = list(range(n_ex)) 
            def ex_find(x):      
                while ex_parent[x] != x:
                    ex_parent[x] = ex_parent[ex_parent[x]]
                    x = ex_parent[x]
                return x
            def ex_union(x, y):        
                rx, ry = ex_find(x), ex_find(y)
                if rx != ry:
                    ex_parent[rx] = ry
            for a in range(n_ex):                
                for b in range(a + 1, n_ex):
                    sa, ea = evidenced_exons[a] 
                    sb, eb = evidenced_exons[b]   
                    if abs(sa - sb) <= threshold or abs(ea - eb) <= threshold: 
                        ex_union(a, b)     
            ex_clusters = defaultdict(list)    
            for i in range(n_ex): 
                ex_clusters[ex_find(i)].append(evidenced_exons[i]) 
            representative_exons = [(min(s for s, e in cluster), max(e for s, e in cluster)) for cluster in ex_clusters.values()]
            decompositions = []                                     
            for cassette_start, cassette_end in representative_exons: 
                skip_group = [i for i in indices if df_introns.at[i, "start"] < cassette_start and df_introns.at[i, "end"] > cassette_end]
                pre  = [i for i in indices if i not in skip_group and df_introns.at[i, "end"]   < cassette_start]
                post = [i for i in indices if i not in skip_group and df_introns.at[i, "start"] > cassette_end]   
                if not pre and not post:                         
                    continue  
                donors    = set(df_introns.at[i, "donor"]    for i in skip_group)    
                acceptors = set(df_introns.at[i, "acceptor"] for i in skip_group) 
                is_tandem = len(donors) >= 2 and len(acceptors) >= 2      
                decompositions.append((is_tandem, skip_group, pre, post))
            tandem_decompositions = [(sg, pre, post) for is_t, sg, pre, post in decompositions if is_t]  
            if tandem_decompositions:  
                results = [] 
                used = set()  
                for sg, pre, post in tandem_decompositions: 
                    sg_dedup = [i for i in sg if i not in used]
                    used.update(sg_dedup) 
                    if sg_dedup:        
                        results.append(sg_dedup)
                    pre_dedup = [i for i in pre if i not in used] 
                    used.update(pre_dedup)
                    if pre_dedup:        
                        results.extend(resolve_cassette_group(pre_dedup, gene_id))
                    post_dedup = [i for i in post if i not in used] 
                    used.update(post_dedup)
                    if post_dedup:
                        results.extend(resolve_cassette_group(post_dedup, gene_id))
                return results  
            edge_case_indices.append(li_idx)    
            remaining = [i for i in indices if i != li_idx]  
            sub_parent = {i: i for i in remaining}     
            def sub_find(x):                      
                while sub_parent[x] != x:   
                    sub_parent[x] = sub_parent[sub_parent[x]]
                    x = sub_parent[x]
                return x          
            def sub_union(x, y):        
                rx, ry = sub_find(x), sub_find(y) 
                if rx != ry:  
                    sub_parent[rx] = ry  
            for a, b in combinations(remaining, 2):
                if introns_share_site(a, b, threshold): 
                    sub_union(a, b)  
            sub_groups = defaultdict(list)
            for i in remaining:            
                sub_groups[sub_find(i)].append(i)  
            results = []                     
            for sub_indices in sub_groups.values():   
                results.extend(resolve_cassette_group(sub_indices, gene_id))     
            return results  
        cassette_start, cassette_end = cassette_exons[0] 
        if cassette_end - cassette_start > MAX_CASSETTE_EXON_SIZE:  
            continue                          
        skip_group = [i for i in indices if df_introns.at[i, "start"] < cassette_start and df_introns.at[i, "end"]   > cassette_end] 
        pre  = [i for i in indices if i not in skip_group and df_introns.at[i, "end"]   < cassette_start]  
        post = [i for i in indices if i not in skip_group and df_introns.at[i, "start"] > cassette_end]  
        if not pre and not post: 
            continue   
        results = [skip_group] 
        if pre:      
            results.extend(resolve_cassette_group(pre, gene_id)) 
        if post:                                  
            results.extend(resolve_cassette_group(post, gene_id)) 
        return results  
    return [indices] 

total_raw_groups = len(group_dict)         
for progress_idx, (root, indices) in enumerate(group_dict.items()): 
    if progress_idx % 5000 == 0: 
        print(f"  Resolving cassette events: {progress_idx}/{total_raw_groups} raw groups processed...")
    if len(indices) < 2: 
        final_group_dict[root].extend(indices) 
        continue
    gene_id = df_introns.at[indices[0], "gene_id"]
    resolved = resolve_cassette_group(indices, gene_id)
    for res_indices in resolved:     
        if len(res_indices) == 1: 
            orphaned_indices.extend(res_indices)  
        final_group_dict[next_group_key] = res_indices 
        next_group_key += 1 

df_edge_cases = df_introns.iloc[edge_case_indices].copy() if edge_case_indices else pd.DataFrame(columns=df_introns.columns) 
df_orphaned = df_introns.iloc[orphaned_indices].copy() if orphaned_indices else pd.DataFrame(columns=df_introns.columns) 
group_dict = final_group_dict
print(f"  Resolving cassette events: {total_raw_groups}/{total_raw_groups} raw groups processed. Done.")
print(f"  Edge case introns (multi-cassette): {len(df_edge_cases)}") 
print(f"  Introns orphaned by cassette splitting (isolated as singleton groups, never reported downstream): {len(df_orphaned)}") 

# === STEP 5.5: (removed) locus-gap splitting ===================================

df_bridging = pd.DataFrame(columns=["gene_id", "intron_name", "chromosome", "strand", "donor", "acceptor", "donor_locus", "acceptor_locus", "transcripts"])

# === STEP 6: Build group dataframe ============================================

group_rows = []       
for group_id, (root, indices) in enumerate(((r, idxs) for r, idxs in group_dict.items() if len(idxs) >= 2), start=1):
    members   = df_introns.iloc[indices]                                             
    strand    = members["strand"].iloc[0]                                                 
    donors    = sorted(members["donor"].unique().tolist(),    reverse=(strand == "-"))      
    acceptors = sorted(members["acceptor"].unique().tolist(), reverse=(strand == "-"))  
    group_rows.append({"group_id":      f"{members['chromosome'].iloc[0]}_{min(members['start'])}_{max(members['end'])}_{root}",
                        "chromosome":   members["chromosome"].iloc[0],            
                        "strand":       strand,                      
                        "gene_id":      members["gene_id"].iloc[0],       
                        "num_introns":  len(indices),        
                        "num_donors":   len(donors),       
                        "num_acceptors": len(acceptors),   
                        "intron_names": ";".join(members["intron_name"].tolist()), 
                        "all_donors":   ";".join(map(str, donors)),     
                        "all_acceptors": ";".join(map(str, acceptors)),            
                        "_indices":     indices,}) 
df_groups = pd.DataFrame(group_rows)
print(f"  Intron groups (≥2 introns): {len(df_groups)}")

# === STEP 7: Filter to both-end alt splicing groups ============================
print("Filtering to both-end alt splicing groups...")                                               
both_end_groups = []    
for _, grow in df_groups.iterrows():    
    donors    = list(map(int, grow["all_donors"].split(";"))) 
    acceptors = list(map(int, grow["all_acceptors"].split(";"))) 
    if len(donors) >= 2 and len(acceptors) >= 2: 
        both_end_groups.append(grow)              
df_both = pd.DataFrame(both_end_groups).reset_index(drop=True) 
print(f"  Both-end alt splicing groups: {len(df_both)}") 

# === STEP 8: Build statistics for each qualifying group ========================
print("Computing statistics...")                                                                    
support_rows      = []       
cooccurrence_rows = []       
summary_rows      = [] 
detailed_rows     = []     
for _, grow in df_groups.iterrows():   
    gid     = grow["group_id"] 
    indices = grow["_indices"]  
    members = df_introns.iloc[indices].copy()
    for _, irow in members.iterrows():             
        support_rows.append({"group_id":          gid, 
                              "intron_name":      irow["intron_name"], 
                              "gene_id":          irow["gene_id"], 
                              "donor":            irow["donor"],   
                              "acceptor":         irow["acceptor"],
                              "transcript_count": irow["transcript_count"], 
                              "transcripts":      irow["transcripts"],}) 
    donors_in_group    = sorted(members["donor"].unique(),    reverse=(grow["strand"] == "-"))
    acceptors_in_group = sorted(members["acceptor"].unique(), reverse=(grow["strand"] == "-")) 
    obs_matrix = pd.DataFrame(0, index=donors_in_group, columns=acceptors_in_group, dtype=float)  
    for _, irow in members.iterrows():                                
        obs_matrix.at[irow["donor"], irow["acceptor"]] += irow["transcript_count"]   
    grand_total = obs_matrix.values.sum()     
    row_totals  = obs_matrix.sum(axis=1)      
    col_totals  = obs_matrix.sum(axis=0)      
    for donor in donors_in_group:       
        for acceptor in acceptors_in_group:            
            observed     = obs_matrix.at[donor, acceptor]   
            expected     = (row_totals[donor] * col_totals[acceptor] / grand_total) if grand_total > 0 else 0  
            chi2_contrib = ((observed - expected) ** 2 / expected) if expected > 0 else 0 
            cooccurrence_rows.append({"group_id":     gid, 
                                       "donor":       donor,   
                                       "acceptor":    acceptor,  
                                       "observed":    observed,   
                                       "expected":    round(expected, 4),
                                       "chi2_contrib": round(chi2_contrib, 4),})  
    obs_arr     = obs_matrix.values 
    obs_nonzero = obs_arr[obs_arr.sum(axis=1) > 0][:, obs_arr.sum(axis=0) > 0]
    try:
        chi2_stat, p_val, dof, _ = chi2_contingency(obs_nonzero)
    except ValueError:                                          
        chi2_stat, p_val, dof = np.nan, np.nan, np.nan          
    donor_totals      = obs_matrix.sum(axis=1)                   
    acceptor_totals   = obs_matrix.sum(axis=0)    
    dominant_donor    = donor_totals.idxmax()       
    dominant_acceptor = acceptor_totals.idxmax()                  
    dominant_intron_row = members.loc[members["transcript_count"].idxmax()] 
    summary_rows.append({"group_id":           gid,                         
                          "chromosome":        grow["chromosome"], 
                          "strand":            grow["strand"],     
                          "gene_id":           grow["gene_id"], 
                          "num_introns":       grow["num_introns"],  
                          "num_donors":        grow["num_donors"], 
                          "num_acceptors":     grow["num_acceptors"], 
                          "total_transcripts": int(grand_total), 
                          "max_intron_support": int(members["transcript_count"].max()), 
                          "chi2_statistic":    round(chi2_stat, 4) if not np.isnan(chi2_stat) else "", 
                          "p_value":           round(p_val, 6)     if not np.isnan(p_val)     else "", 
                          "degrees_of_freedom": dof if not np.isnan(dof) else "",  
                          "dominant_donor":    dominant_donor, 
                          "dominant_acceptor": dominant_acceptor, 
                          "dominant_intron":   dominant_intron_row["intron_name"],})  
    for _, irow in members.iterrows():         
        donor_rank    = sorted(donors_in_group).index(irow["donor"]) + 1   
        acceptor_rank = sorted(acceptors_in_group).index(irow["acceptor"]) + 1 
        exp_val = (row_totals[irow["donor"]] * col_totals[irow["acceptor"]] / grand_total) if grand_total > 0 else 0 
        obs_val = obs_matrix.at[irow["donor"], irow["acceptor"]]              
        chi2_c  = ((obs_val - exp_val) ** 2 / exp_val) if exp_val > 0 else 0         
        is_dominant_donor    = irow["donor"]    == dominant_donor                       
        is_dominant_acceptor = irow["acceptor"] == dominant_acceptor  
        if is_dominant_donor and is_dominant_acceptor:                    
            splice_category = "dominant"                           
        elif is_dominant_donor and not is_dominant_acceptor:  
            splice_category = "alt_acceptor"                       
        elif not is_dominant_donor and is_dominant_acceptor:                         
            splice_category = "alt_donor"                                           
        else:                                                             
            splice_category = "alt_both"                                     
        detailed_rows.append({"group_id":               gid,                         
                               "chromosome":            grow["chromosome"],      
                               "strand":                grow["strand"],      
                               "gene_id":               grow["gene_id"],          
                               "intron_name":           irow["intron_name"],   
                               "donor":                 irow["donor"],      
                               "acceptor":              irow["acceptor"],     
                               "donor_rank":            donor_rank,        
                               "acceptor_rank":         acceptor_rank,         
                               "transcript_count":      irow["transcript_count"],        
                               "total_group_transcripts": int(grand_total),                         
                               "pct_of_group":          round(irow["transcript_count"] / grand_total * 100, 2) if grand_total > 0 else 0,
                               "expected_count":        round(exp_val, 4),                   
                               "chi2_contribution":     round(chi2_c, 4),                           
                               "is_dominant_donor":     is_dominant_donor,                 
                               "is_dominant_acceptor":  is_dominant_acceptor,                      
                               "splice_category":       splice_category,                          
                               "group_chi2_stat":       round(chi2_stat, 4) if not np.isnan(chi2_stat) else "",  
                               "group_p_value":         round(p_val, 6)     if not np.isnan(p_val)     else "",  
                               "transcripts":           irow["transcripts"],})                    
print(f"  Support table rows: {len(support_rows)}")                                                 
print(f"  Co-occurrence rows: {len(cooccurrence_rows)}")                                          
print(f"  Summary rows:       {len(summary_rows)}")                                                
print(f"  Detailed rows:      {len(detailed_rows)}") 


# === STEP 9: Build stats dataframes ============================================
df_support      = pd.DataFrame(support_rows)  
df_cooccurrence = pd.DataFrame(cooccurrence_rows)                                                   
df_summary      = pd.DataFrame(summary_rows)                                                
df_detailed     = pd.DataFrame(detailed_rows)                                           

# === STEP 10: Excel color palette and helpers ==================================
GENE_COLORS = ["FFF2CC", "DDEEFF", "E2EFDA", "FCE4D6", "EDE7F6", "F3E5F5", "E8F5E9", "FFF8E1", "E3F2FD", "FCE4EC"]

def apply_header(ws, fieldnames):
    header_fill = PatternFill("solid", fgColor="4472C4")        
    header_font = Font(bold=True, color="FFFFFF", name="Arial")  
    for col_idx, col_name in enumerate(fieldnames, start=1):    
        cell           = ws.cell(row=1, column=col_idx, value=col_name)    
        cell.fill      = header_fill           
        cell.font      = header_font            
        cell.alignment = Alignment(horizontal="center", vertical="center") 

def auto_width(ws, fieldnames, rows):
    for col_idx, col_name in enumerate(fieldnames, start=1):                              
        max_len = max(len(str(col_name)), *[len(str(r.get(col_name, ""))) for r in rows]) if rows else len(col_name)  
        ws.column_dimensions[get_column_letter(col_idx)].width = min(max_len + 4, 45)     

def write_df_to_sheet(ws, df, color_col=None):
    fieldnames = list(df.columns)                   
    rows       = df.to_dict("records")                       
    apply_header(ws, fieldnames)          
    color_map = {}                                                      
    color_idx = 0                                             
    for row_idx, r in enumerate(rows, start=2):                                
        key  = r.get(color_col, row_idx) if color_col else row_idx            
        if key not in color_map:                             
            color_map[key] = PatternFill("solid", fgColor=GENE_COLORS[color_idx % len(GENE_COLORS)])
            color_idx += 1          
        fill = color_map[key]                                  
        for col_idx, col_name in enumerate(fieldnames, start=1):            
            cell      = ws.cell(row=row_idx, column=col_idx, value=r.get(col_name, "")) 
            cell.fill = fill                                         
            cell.font = Font(name="Arial", size=10)  
    auto_width(ws, fieldnames, rows)                     
    ws.freeze_panes = "A2" 

# === STEP 11: DxAy classification over ALL groups ==============================
print("\nClassifying introns into DxAy patterns for all groups...")                                 
intron_lookup = {(row["intron_name"], row["gene_id"]): row.to_dict() for _, row in df_introns.iterrows()}
classified_rows = []                                                                            
for _, grow in df_groups.iterrows(): 
    gid     = grow["group_id"]    
    gene_id = grow["gene_id"]      
    strand  = grow["strand"]       
    donors    = sorted(map(int, grow["all_donors"].split(";")),    reverse=(strand == "-"))  
    acceptors = sorted(map(int, grow["all_acceptors"].split(";")), reverse=(strand == "-"))    
    donor_rank_map    = {pos: i + 1 for i, pos in enumerate(donors)} 
    acceptor_rank_map = {pos: i + 1 for i, pos in enumerate(acceptors)}  
    for iname in grow["intron_names"].split(";"): 
        iname      = iname.strip() 
        lookup_key = (iname, gene_id)  
        if lookup_key not in intron_lookup: 
            print(f"  WARNING: intron '{iname}' / gene '{gene_id}' not found — skipping")   
            continue
        idata  = intron_lookup[lookup_key]            
        donor  = idata["start"]                                   
        accept = idata["end"]                                     
        if strand == "-":                                                  
            d_rank = donor_rank_map.get(accept, None)                            
            a_rank = acceptor_rank_map.get(donor, None)                             
        else:                                            
            d_rank = donor_rank_map.get(donor, None)      
            a_rank = acceptor_rank_map.get(accept, None)  
        if d_rank is None or a_rank is None:         
            print(f"  WARNING: intron '{iname}' ranks not found in group '{gid}' — skipping")   
            continue
        classified_rows.append({"intron_name":   iname,     
                                  "gene_id":      gene_id,  
                                  "group_id":     gid,        
                                  "donor_rank":   d_rank,     
                                  "acceptor_rank": a_rank,  
                                  "pattern":      f"D{d_rank}A{a_rank}",}) 

df_classified = pd.DataFrame(classified_rows)                                                 
print(f"  Classified {len(df_classified)} introns across {df_classified['group_id'].nunique()} groups")

# === STEP 12: Merge pattern (DxAy) into df_detailed, then build per-category group summary ===

print("Merging pattern column into detailed table...")                                             
df_detailed = df_detailed.merge(df_classified[["intron_name", "gene_id", "pattern"]], on=["intron_name", "gene_id"], how="left")
print("Building per-group, per-splice-category pattern summary...")                               
CATEGORIES = ["dominant", "alt_donor", "alt_acceptor", "alt_both"] 

def flatten_transcripts(transcript_strings):
    all_tx = set()                                                                          
    for s in transcript_strings:                                                                 
        if pd.notna(s) and s:                                                   
            all_tx.update(s.split(";"))
    return ";".join(sorted(all_tx))

gps_rows = [] 
for gid, grp_sub in df_detailed.groupby("group_id"):
    row = {"group_id": gid}
    for cat in CATEGORIES: 
        cat_sub = grp_sub[grp_sub["splice_category"] == cat] 
        row[f"{cat}_patterns"]     = ";".join(sorted(cat_sub["pattern"].dropna().unique().tolist()))
        row[f"{cat}_transcripts"]  = flatten_transcripts(cat_sub["transcripts"].tolist()) 
    gps_rows.append(row)       
df_gps = pd.DataFrame(gps_rows)           
print(f"  Group pattern summary rows: {len(df_gps)}")       

# === STEP 13: Merge pattern and category columns into remaining dataframes =====
print("Merging pattern columns into all tables...")                                                
df_introns = df_introns.merge(df_classified[["intron_name", "gene_id", "group_id", "donor_rank", "acceptor_rank", "pattern"]], 
                              on=["intron_name", "gene_id"], how="left")
df_introns = df_introns.merge(df_detailed[["intron_name", "gene_id", "splice_category"]].drop_duplicates(),
                              on=["intron_name", "gene_id"], how="left")
df_support = df_support.merge(df_classified[["intron_name", "gene_id", "donor_rank", "acceptor_rank", "pattern"]],
                              on=["intron_name", "gene_id"], how="left")
df_support = df_support.merge(df_detailed[["intron_name", "gene_id", "splice_category"]].drop_duplicates(),
                              on=["intron_name", "gene_id"], how="left") 
df_summary = df_summary.merge(df_gps, on="group_id", how="left")  
df_groups_full = df_groups.drop(columns=["_indices"]).merge(df_gps, on="group_id", how="left")
df_both_save = df_both.drop(columns=["_indices"]).merge(df_gps, on="group_id", how="left")
print("  Merge complete.") 

# === STEP 14: Classify groups into splice pattern categories ===================
print("Classifying groups into splice pattern categories...")                                      
grp_both     = []                             
grp_donor    = []                             
grp_acceptor = []  
for _, grow in df_groups_full.iterrows():                                   
    donors    = list(map(int, grow["all_donors"].split(";"))) 
    acceptors = list(map(int, grow["all_acceptors"].split(";")))    
    multi_donors    = len(donors)    >= 2 
    multi_acceptors = len(acceptors) >= 2    
    row = grow.to_dict() 
    if multi_donors and multi_acceptors:    
        grp_both.append(row) 
    elif multi_donors:      
        grp_donor.append(row) 
    elif multi_acceptors:   
        grp_acceptor.append(row)

df_grp_both     = pd.DataFrame(grp_both)                                                        
df_grp_donor    = pd.DataFrame(grp_donor)                                                       
df_grp_acceptor = pd.DataFrame(grp_acceptor)                                         

df_introns_grouped = df_introns[df_introns["group_id"].notna()].copy()                            

def intron_subset(group_ids):
    return df_introns_grouped[df_introns_grouped["group_id"].isin(group_ids)].copy()  

df_itr_both     = intron_subset([r["group_id"] for r in grp_both])        
df_itr_donor    = intron_subset([r["group_id"] for r in grp_donor])   
df_itr_acceptor = intron_subset([r["group_id"] for r in grp_acceptor]) 

# === STEP 15: Single save — all outputs after all merges complete ==============

print("\nSaving all outputs...")                                                                    
all_sheets = [("main|unique_introns",      df_introns,       "gene_id",  "unique_introns.csv"), 
              ("main|intron_groups",       df_groups_full,   "gene_id",  "intron_groups.csv"), 
              ("main|both_end_groups",     df_both_save,     "gene_id",  "both_end_groups.csv"), 
              ("main|edge_cases",          df_edge_cases,    "gene_id",  "edge_cases.csv"),
              ("main|orphaned_by_split",   df_orphaned,      "gene_id",  "orphaned_by_split.csv"),
              ("main|bridging_introns",    df_bridging,      "gene_id",  "bridging_introns.csv"),
              ("main|support_table",       df_support,       "group_id", "support_table.csv"),
              ("main|cooccurrence_long",   df_cooccurrence,  "group_id", "cooccurrence_long.csv"), 
              ("main|summary_stats",       df_summary,       "gene_id",  "summary_stats.csv"),
              ("main|detailed_all_groups", df_detailed,      "group_id", "detailed_all_groups.csv"),
              ("grp|both_end",             df_grp_both,      "gene_id",  "grp_both_end.csv"),
              ("grp|donor_only",           df_grp_donor,     "gene_id",  "grp_donor_only.csv"), 
              ("grp|acceptor_only",        df_grp_acceptor,  "gene_id",  "grp_acceptor_only.csv"),
              ("itr|both_end",             df_itr_both,      "gene_id",  "itr_both_end.csv"),
              ("itr|donor_only",           df_itr_donor,     "gene_id",  "itr_donor_only.csv"),
              ("itr|acceptor_only",        df_itr_acceptor,  "gene_id",  "itr_acceptor_only.csv"),]

wb_main = openpyxl.Workbook()  
wb_grp  = openpyxl.Workbook() 
wb_itr  = openpyxl.Workbook()  
wb_main.remove(wb_main.active)
wb_grp.remove(wb_grp.active) 
wb_itr.remove(wb_itr.active)
wb_map = {"main": wb_main, "grp": wb_grp, "itr": wb_itr}
for sheet_entry, df, color_col, csv_name in all_sheets:
    prefix, sheet_name = sheet_entry.split("|", 1)      
    wb_target = wb_map[prefix]         
    ws = wb_target.create_sheet(title=sheet_name)   
    if df.empty:                  
        apply_header(ws, list(df.columns))   
    else:
        write_df_to_sheet(ws, df, color_col=color_col) 
    if csv_name:                            
        df.to_csv(os.path.join(out_dir, csv_name), index=False)
    print(f"  [{prefix}] {sheet_name}" + (f" → {csv_name}" if csv_name else ""))  

wb_main.save(os.path.join(out_dir, "intron_analysis_results.xlsx")) 
wb_grp.save(os.path.join(out_dir, "splice_pattern_groups.xlsx"))    
wb_itr.save(os.path.join(out_dir, "splice_pattern_introns.xlsx")) 
print(f"\nAll done. Outputs saved to: {out_dir}")              