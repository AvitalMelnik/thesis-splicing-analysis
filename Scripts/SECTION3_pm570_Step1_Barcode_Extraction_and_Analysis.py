from collections import Counter, defaultdict                                                   
from itertools import combinations, product                                                   
import pandas as pd                                                                             
import gzip                                                                                 
import os                                                                                       
from pathlib import Path                                                                
from tqdm import tqdm                                                                        
import traceback                                                                            
import warnings                                                                          
from datetime import datetime                                                               
warnings.filterwarnings('ignore')                                 

os.chdir(os.path.dirname(os.path.abspath(__file__)))                                      

# ─── CONFIG ───────────────────────────────────────────────────────────────────
SAMPLE_NAME             = "pm570-5'GORASP1+3'Full-Replicate3"                                   
DATE                    = "2025June"                                                       
SEQ_READ               = f"{DATE}/{SAMPLE_NAME}/Raw_reads/22007FL-09-01-12_S12_L004_R1_001.fastq.gz"     
BC_READ                = f"{DATE}/{SAMPLE_NAME}/Raw_reads/22007FL-09-01-12_S12_L004_R2_001.fastq.gz"   
CONSTANT_REGION         = "ACTAGTGACAGATGCGCCGTGGAT"                                        
MAX_MISMATCHES          = 3                                                                 
OUTPUT_DIR              = f"{DATE}/{SAMPLE_NAME}/Barcode_Analysis"                          
REVERSE_COMPLEMENT_SEQ_READ  = True                                                           
THREE_TANDEM_FILE       = "3' tandem.xlsx"                                                      
FIVE_TANDEM_FILE        = "5' tandem.xlsx"                                               
TANDEM_MAX_MISMATCHES   = 1                                                                    
os.makedirs(OUTPUT_DIR, exist_ok=True)                
# ──────────────────────────────────────────────────────────────────────────────


# === HELPER: open_file — transparent gzip/plain-text file opener ===============

def open_file(filename, mode='r'):
    """Open filename in text mode, transparently handling gzip compression based on the .gz extension."""
    if filename.endswith('.gz'):                                                                # Compressed file
        return gzip.open(filename, mode + 't', encoding='utf-8')                                # Open via gzip in text mode
    else:                                                                                       # Plain text file
        return open(filename, mode, encoding='utf-8')                                           # Open normally


# === HELPER: reverse_complement — DNA reverse-complement generator =============

def reverse_complement(sequence):
    """
    Return the reverse complement of a DNA sequence, including ambiguity codes (R/Y/S/W/K/M/B/V/D/H).
    """
    complement_map = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G',                                   # Standard base complements (upper)
                       'a': 't', 't': 'a', 'g': 'c', 'c': 'g',                                  # Standard base complements (lower)
                       'N': 'N', 'n': 'n'}                                                      # Unknown base maps to itself
    complement_map.update({'R': 'Y', 'Y': 'R', 'S': 'S', 'W': 'W',                              # IUPAC ambiguity complements (upper)
                            'K': 'M', 'M': 'K', 'B': 'V', 'V': 'B',
                            'D': 'H', 'H': 'D', 'r': 'y', 'y': 'r',                             # IUPAC ambiguity complements (lower)
                            's': 's', 'w': 'w', 'k': 'm', 'm': 'k',
                            'b': 'v', 'v': 'b', 'd': 'h', 'h': 'd'})
    complement = ''.join(complement_map.get(base, base) for base in sequence)                   # Complement each base, keep unknowns as-is
    return complement[::-1]                                                                     # Reverse the complemented string


# === HELPER: process_fastq_reverse_complement — whole-FASTQ RC transform =======

def process_fastq_reverse_complement(input_file, output_file):
    """
    Read input_file, reverse-complement the sequence and reverse the quality string, and write the transformed records to output_file. 
    Returns True on success, False on failure.
    """
    print(f"Processing {input_file} -> {output_file}")                                          # Announce transform
    input_path = Path(input_file)                                                               # Wrap input path
    if not input_path.exists():                                                                 # Guard: input must exist
        print(f"  Error: input file '{input_file}' not found.")                                 # Report missing file
        return False                                                                            # Signal failure
    output_path = Path(output_file)                                                             # Wrap output path
    output_path.parent.mkdir(parents=True, exist_ok=True)                                       # Ensure output directory exists
    try:                                                                                        # Guard the whole transform
        with open_file(input_file, 'r') as infile, open_file(output_file, 'w') as outfile:      # Open input and output together, single pass
            read_count = 0                                                                      # Successfully processed reads
            error_count = 0                                                                     # Consecutive/累计 malformed-record errors
            with tqdm(desc="Processing reads", unit=" reads") as pbar:                          # Progress bar
                while True:                                                                     # Loop until EOF
                    try:                                                                        # Guard a single record read
                        header = infile.readline()                                              # Read header line
                        if not header:                                                          # EOF reached
                            break                                                               # Stop the loop
                        header = header.strip()                                                 # Clean header
                        sequence = infile.readline().strip()                                    # Read + clean sequence line
                        plus_line = infile.readline().strip()                                   # Read + clean '+' separator line
                        quality = infile.readline().strip()                                     # Read + clean quality line
                        if not all([header, sequence, plus_line, quality]):                     # Guard against a truncated record
                            break                                                               # Stop the loop
                        rev_comp_sequence = reverse_complement(sequence)                        # Reverse-complement the sequence
                        rev_comp_quality = quality[::-1]                                        # Reverse the quality string to match
                        outfile.write(f"{header}\n")                                            # Write header
                        outfile.write(f"{rev_comp_sequence}\n")                                 # Write RC sequence
                        outfile.write(f"{plus_line}\n")                                         # Write '+' line
                        outfile.write(f"{rev_comp_quality}\n")                                  # Write reversed quality
                        read_count += 1                                                         # Tally successful record
                        pbar.update(1)                                                          # Advance progress bar
                    except Exception:                                                           # Malformed record encountered
                        error_count += 1                                                        # Tally the error
                        if error_count > 100:                                                   # Too many errors — abort
                            print("  Too many errors, stopping")                                # Report abort reason
                            return False                                                        # Signal failure
                        continue                                                                # Skip and continue with next record
        print(f"  Completed! Processed {read_count:,} reads total.")                            # Report completion
        return True                                                                             # Signal success
    except Exception as e:                                                                      # Catch any unexpected failure
        print(f"  Critical error processing FASTQ file: {e}")                                   # Report the error
        return False                                                                            # Signal failure


# === HELPER: find_constant_with_mismatch — mismatch-tolerant substring search ==

def find_constant_with_mismatch(sequence, constant_region, max_mismatches):
    """L
    ocate constant_region within sequence, tolerating up to max_mismatches. Tries an exact match first, then searches near the sequence center, 
    then falls back to the full sequence. 
    Returns  (start, end, mismatches, mismatch_details) or (None, None, None, []) if no acceptable match exists.
    """
    const_len = len(constant_region)                                                            # Length of the target constant region
    seq_len = len(sequence)                                                                     # Length of the read being searched
    exact_pos = sequence.find(constant_region)                                                  # Try a fast exact match first
    if exact_pos != -1:                                                                         # Exact match found
        return exact_pos, exact_pos + const_len, 0, []                                          # Return immediately, 0 mismatches
    center_pos = seq_len // 2                                                                   # Constant region is usually near the read center
    search_start = max(0, center_pos - const_len)                                               # Lower bound of the centered search window
    search_end = min(seq_len - const_len + 1, center_pos + const_len)                           # Upper bound of the centered search window
    best_match = None                                                                           # Best (start, end, mismatches) found so far
    best_mismatches = max_mismatches + 1                                                        # Sentinel worse than any acceptable match
    best_mismatch_details = []                                                                  # Per-position mismatch details of the best match

    def score_window(i):
        """
        Compare the const_len window starting at i against constant_region, stopping early once the mismatch count can no longer beat best_mismatches. 
        Returns (mismatches, mismatch_details) where mismatches may exceed max_mismatches if the early exit fired (caller checks the threshold).
        """
        substring = sequence[i:i + const_len]                                                   # Candidate window of read length const_len
        mismatches = 0                                                                          # Mismatch count for this candidate
        mismatch_details = []                                                                   # Per-position mismatch details for this candidate
        for pos, (a, b) in enumerate(zip(substring, constant_region)):                          # Compare base by base
            if a != b:                                                                          # Mismatch at this position
                mismatches += 1                                                                 # Tally mismatch
                mismatch_details.append((pos, b, a))                                            # Record (position, expected, observed)
                if mismatches >= best_mismatches:                                               # Can no longer beat the current best — stop early
                    break                                                                       # Skip remaining positions in this window
        return mismatches, mismatch_details                                                     # Return partial or full mismatch count

    for i in range(search_start, search_end):                                                   # Scan the centered window first
        mismatches, mismatch_details = score_window(i)                                          # Score this candidate window
        if mismatches <= max_mismatches and mismatches < best_mismatches:                       # Better candidate within tolerance
            best_match = (i, i + const_len, mismatches)                                         # Update best match position
            best_mismatches = mismatches                                                        # Update best mismatch count
            best_mismatch_details = mismatch_details                                            # Update best mismatch details
    for i in range(seq_len - const_len + 1):                                                    # Fall back to scanning the whole read
        if search_start <= i < search_end:                                                      # Already covered by the centered window
            continue                                                                            # Skip re-checking it
        mismatches, mismatch_details = score_window(i)                                          # Score this candidate window
        if mismatches <= max_mismatches and mismatches < best_mismatches:                       # Better candidate within tolerance
            best_match = (i, i + const_len, mismatches)                                         # Update best match position
            best_mismatches = mismatches                                                        # Update best mismatch count
            best_mismatch_details = mismatch_details                                            # Update best mismatch details
    if best_match:                                                                              # A usable match was found
        return best_match[0], best_match[1], best_match[2], best_mismatch_details               # Return start, end, mismatches, details
    else:                                                                                       # No usable match anywhere in the read
        return None, None, None, []                                                             # Signal "not found"


# === HELPER: extract_barcode_sequences — pull 3'/5' barcodes around the constant

def extract_barcode_sequences(sequence, constant_region, max_mismatches, before_length=12, after_length=12):
    """
    Locate constant_region in sequence (mismatch-tolerant) and extract the before_length bp immediately before it (3' barcode) and 
    after_length bp immediately after it (5' barcode). Also returns the match's (start, end) so the caller can read the observed 
    constant-region text without searching again. 
    Returns ((before_seq, after_seq), mismatches, mismatch_details, start_pos, end_pos), or (None, None, [], None, None) if extraction fails.
    """
    sequence = sequence.upper()                                                                  # Normalize read to uppercase
    constant_region = constant_region.upper()                                                    # Normalize constant region to uppercase
    start_pos, end_pos, actual_mismatches, mismatch_details = find_constant_with_mismatch(       # Locate the constant region (single search)
        sequence, constant_region, max_mismatches)
    if start_pos is not None:                                                                    # Constant region was located
        before_start = max(0, start_pos - before_length)                                         # Don't run off the start of the read
        before_seq = sequence[before_start:start_pos]                                            # 3' barcode: bases just before the constant region
        after_end = min(len(sequence), end_pos + after_length)                                   # Don't run off the end of the read
        after_seq = sequence[end_pos:after_end]                                                  # 5' barcode: bases just after the constant region
        if len(before_seq) == before_length and len(after_seq) == after_length:                  # Both barcodes must be full length
            return (before_seq, after_seq), actual_mismatches, mismatch_details, start_pos, end_pos  # Return barcodes + reusable match position
    return None, None, [], None, None                                                                # Extraction failed — incomplete or not found


# === HELPER: extract_barcode — 12bp barcode extraction from a tandem sequence ==

def extract_barcode(sequence):
    """
    Extract the 12bp barcode at position 19-30 (0-indexed 18:30) of a tandem reference sequence, provided the sequence is non-null 
    and at least 31bp long.
    """
    if pd.notna(sequence) and len(str(sequence)) >= 31:                                          # Guard against missing/too-short sequences
        return str(sequence)[18:30]                                                              # Fixed-position 12bp barcode slice
    return None                                                                                  # Not extractable


# === HELPER: build_fuzzy_lookup — precomputed Hamming-ball expansion ===========

def build_fuzzy_lookup(barcode_groups, max_mismatches, bases='ACGTN'):
    """
    Expand barcode_groups (barcode -> library indices) into a lookup table that also contains every sequence within max_mismatches 
    substitutions of each library barcode, mapped to that barcode's indices.
    """
    if max_mismatches == 0:                                                                      # No fuzziness requested
        return {k: sorted(v) for k, v in barcode_groups.items()}                                 # Exact-match table is enough
    expanded = defaultdict(set)                                                                  # variant sequence -> set of library indices
    for barcode, indices in barcode_groups.items():                                              # Expand every reference barcode
        expanded[barcode].update(indices)                                                        # 0-mismatch case: the barcode itself
        for k in range(1, max_mismatches + 1):                                                   # Generate every k-substitution variant, k = 1..max_mismatches
            for positions in combinations(range(len(barcode)), k):                               # Choose which k positions to mutate
                original = [barcode[p] for p in positions]                                       # Original bases at those positions
                choices = [[b for b in bases if b != orig] for orig in original]                 # Alternate bases at each chosen position
                for subs in product(*choices):                                                   # Every combination of substitutions
                    variant = list(barcode)                                                      # Start from the original barcode
                    for pos, new_base in zip(positions, subs):                                   # Apply each substitution
                        variant[pos] = new_base                                                  # Mutate that position
                    expanded[''.join(variant)].update(indices)                                   # This variant also maps to the barcode's indices
    return {k: sorted(v) for k, v in expanded.items()}                                           # Convert index sets to sorted lists


# === HELPER: find_matches_with_mismatches — barcode-to-library lookup ==========

def find_matches_with_mismatches(query_barcode, fuzzy_lookup):
    """
    Look up query_barcode in a fuzzy_lookup table already expanded by build_fuzzy_lookup. 
    Returns the list of matching library indices, or [] if the query is missing or has no match.
    """
    if pd.isna(query_barcode):                                                                   # Guard against a missing query barcode
        return []                                                                                # No matches possible
    return fuzzy_lookup.get(str(query_barcode), [])                                              # Single O(1) dict lookup


# === HELPER: create_matching_summary — human-readable matching report =========

def create_matching_summary(results, output_dir, max_mismatches):
    """
    Build and save a formatted text summary of the four matching categories (both/3'-only/5'-only/none), including counts, percentages, 
    and notes on the output files. Prints a save confirmation.
    """
    both_count = len(results['both_matches'])                                                    # Count: both barcodes matched
    before_only_count = len(results['before_only'])                                              # Count: only 3' barcode matched
    after_only_count = len(results['after_only'])                                                # Count: only 5' barcode matched
    no_matches_count = len(results['no_matches'])                                                # Count: neither barcode matched
    total_count = both_count + before_only_count + after_only_count + no_matches_count           # Grand total across categories
    summary_text = f"""
================================================================================
                    BARCODE MATCHING SUMMARY REPORT
================================================================================

Analysis Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}
Max Mismatches Allowed: {max_mismatches}

================================================================================
                              OVERVIEW
================================================================================

Total barcode combinations analyzed: {total_count:,}

Match Categories:
- Both barcodes matched:      {both_count:,} ({both_count/total_count*100:.1f}%)
- Only 3' barcode matched:    {before_only_count:,} ({before_only_count/total_count*100:.1f}%)
- Only 5' barcode matched:    {after_only_count:,} ({after_only_count/total_count*100:.1f}%)
- No matches found:           {no_matches_count:,} ({no_matches_count/total_count*100:.1f}%)

Success Rate (both matched): {both_count/total_count*100:.1f}%

================================================================================
                           OUTPUT FILES
================================================================================

Primary Output:
- both_barcodes_matched.csv   - FILTERED: Only sequences with both matches

Additional Files (for analysis summary):
- 3_barcode_only.csv          - Sequences with only 3' match
- 5_barcode_only.csv          - Sequences with only 5' match
- no_matches_found.csv        - Sequences with no matches
- matching_summary.txt        - This report

IMPORTANT NOTES:
- Duplicate barcode combinations have been consolidated
- Counts are summed for identical barcode pairs
- Library indices are merged and deduplicated

ALL FILES CONTAIN R1_Sequences COLUMN:
Each row contains ALL R1 sequences for that barcode combination,
separated by semicolons (';'). The Count column indicates how many
sequences are present.

================================================================================
"""                                                                                              # Full text report body

    summary_path = os.path.join(output_dir, 'matching_summary.txt')                              # Destination path for the report
    with open(summary_path, 'w', encoding='utf-8') as f:                                         # Open report file for writing
        f.write(summary_text)                                                                    # Write the report body
    print(f"  Summary saved: {summary_path}")                                                    # Confirm save


print("=" * 80)                                                                                  # Visual divider
print("COMBINED BARCODE ANALYSIS PIPELINE")                                                      # Pipeline banner
print("=" * 80)                                                                                  # Visual divider


# === STEP 1: Reverse-complement SEQ_READ (if required) =============================

# Biological: SEQ_READ and BC_READ can come off the sequencer on opposite strands relative to each other, depending on library prep; 
# if so, SEQ_READ must be reverse-complemented before it can be meaningfully paired with the barcodes extracted from BC_READ.
# Computational: only runs when REVERSE_COMPLEMENT_SEQ_READ is set, and swaps SEQ_READ to point at the newly generated *_RC.fastq file 
# for every step downstream.

print("\n" + "=" * 80)                                                                           # Section divider
print("STEP 1: BARCODE EXTRACTION FROM SEQ_READ/BC_READ")                                        # Section banner
print("=" * 80 + "\n")                                                                           # Section divider
if REVERSE_COMPLEMENT_SEQ_READ:                                                                  # SEQ_READ needs strand-flipping first
    print("STEP 1a: Reverse complementing SEQ_READ...")                                          # Announce sub-step
    rc_output = SEQ_READ.replace('.fastq', '_RC.fastq')                                          # Derive RC output filename
    if process_fastq_reverse_complement(SEQ_READ, rc_output):                                    # Perform the reverse-complement transform
        SEQ_READ = rc_output                                                                     # Point downstream steps at the RC file
        print(f"  SEQ_READ reverse complement complete: {rc_output}")                            # Confirm success
    else:                                                                                        # Transform failed
        print("  Failed to reverse complement SEQ_READ")                                         # Report failure
        print("  Continuing with the original (non-RC) SEQ_READ file")                           # Proceed rather than abort


# === STEP 2: Prepare Step 1 output paths =========================================

extraction_csv = os.path.join(OUTPUT_DIR, f"{SAMPLE_NAME}_barcode_analysis.csv")                 # Path for Step 1's output CSV
log_file = os.path.join(OUTPUT_DIR, f"{SAMPLE_NAME}_analysis_log.txt")                           # Path for Step 1's log file


# === STEP 3: Extract barcodes from BC_READ, pairing every match with its SEQ_READ ====

# Biological: the 3' and 5' barcodes flank a known constant region within BC_READ; every SEQ_READ sequence that shares the same barcode pair as 
# its mate BC_READ record belongs to the same molecule, so all such SEQ_READ sequences must be retained under each unique barcode combination.
# Computational: single streaming pass over paired SEQ_READ/BC_READ files, extracting the barcode pair from each BC_READ record and 
# appending the corresponding SEQ_READ sequence into a dict keyed by that barcode pair.

combination_data = defaultdict(lambda: {'count': 0,                                              # Running count of reads for this barcode pair
                                          'mismatches': [],                                      # Mismatch count per read for this barcode pair
                                          'constants': [],                                       # Observed constant-region sequence per read
                                          'seq_sequences': [],                                   # All paired SEQ_READ sequences for this barcode pair
                                          'bc_sequences': []})                                   # First 50bp of BC_READ for reference
sequences_with_valid_barcode = 0                                                                 # Count of reads with a usable barcode pair
total_sequences_processed = 0                                                                    # Count of all reads seen
constant_positions = []                                                                          # (start, end) of the constant region per valid read

print("\nPROCESSING SEQUENCES...")                                                               # Announce main extraction loop
print("Strategy: analyze BC_READ for barcodes, extract ALL matching SEQ_READ sequences")         # Explain approach
seq_open_func = gzip.open if SEQ_READ.endswith('.gz') else open                                  # Opener for SEQ_READ based on extension
seq_mode = 'rt' if SEQ_READ.endswith('.gz') else 'r'                                             # Text mode for SEQ_READ opener
bc_open_func = gzip.open if BC_READ.endswith('.gz') else open                                    # Opener for BC_READ based on extension
bc_mode = 'rt' if BC_READ.endswith('.gz') else 'r'                                               # Text mode for BC_READ opener
with seq_open_func(SEQ_READ, seq_mode) as seq_in, bc_open_func(BC_READ, bc_mode) as bc_in:       # Open SEQ_READ/BC_READ together
    with tqdm(desc="Analyzing reads", unit="seqs") as pbar:                                      # Progress bar
        while True:                                                                              # Loop until either file is exhausted
            try:                                                                                 # Guard a single paired-record read
                seq_header = seq_in.readline().strip()                                           # SEQ_READ header
                bc_header = bc_in.readline().strip()                                             # BC_READ header
                if not seq_header or not bc_header:                                              # EOF on either file
                    break                                                                        # Stop the loop
                seq_sequence = seq_in.readline().strip()                                         # SEQ_READ sequence line
                bc_sequence = bc_in.readline().strip()                                           # BC_READ sequence line
                seq_plus = seq_in.readline().strip()                                             # SEQ_READ '+' separator line
                bc_plus = bc_in.readline().strip()                                               # BC_READ '+' separator line
                seq_quality = seq_in.readline().strip()                                          # SEQ_READ quality line
                bc_quality = bc_in.readline().strip()                                            # BC_READ quality line
                if not all([seq_header, seq_sequence, seq_plus, seq_quality,                     # Guard against a truncated SEQ_READ record
                            bc_header, bc_sequence, bc_plus, bc_quality]):                       # or a truncated BC_READ record
                    break                                                                        # Stop the loop
            except Exception as e:                                                               # Unexpected I/O error mid-read
                print(f"  Error reading sequences at position {total_sequences_processed}: {e}") # Report the error
                break                                                                            # Stop the loop
            total_sequences_processed += 1                                                       # Tally this paired record
            barcode_result = extract_barcode_sequences(bc_sequence, CONSTANT_REGION, MAX_MISMATCHES)  # Try to extract barcodes (single search)
            if barcode_result[0]:                                                                     # Extraction succeeded
                (before_barcode, after_barcode), mismatches, mismatch_details, start_pos, end_pos = barcode_result  # Unpack barcodes + reused position
                combination_data[(before_barcode, after_barcode)]['count'] += 1                                     # Tally this barcode pair
                combination_data[(before_barcode, after_barcode)]['mismatches'].append(mismatches)                  # Record mismatch count
                combination_data[(before_barcode, after_barcode)]['seq_sequences'].append(seq_sequence)             # Store paired SEQ_READ sequence
                combination_data[(before_barcode, after_barcode)]['bc_sequences'].append(bc_sequence[:50])          # Store BC_READ preview
                constant_positions.append((start_pos, end_pos))                                  # Record match position (no re-search needed)
                actual_constant = bc_sequence.upper()[start_pos:end_pos]                         # Observed constant-region sequence, sliced directly
                combination_data[(before_barcode, after_barcode)]['constants'].append(actual_constant)  # Store it
                sequences_with_valid_barcode += 1                                                # Tally this successful extraction
            pbar.update(1)                                                                       # Advance progress bar
            if total_sequences_processed % 25000 == 0:                                           # Periodically refresh success-rate display
                success_rate = (sequences_with_valid_barcode / total_sequences_processed) * 100  # Running success percentage
                pbar.set_description(f"Analyzing (Success: {success_rate:.1f}%)")                # Update progress bar label

print("\nPROCESSING COMPLETE!")                                                                  # Announce loop completion
print(f"  Total sequences processed: {total_sequences_processed:,}")                             # Report total processed
print(f"  Sequences with valid barcodes: {sequences_with_valid_barcode:,}")                      # Report valid-barcode count
print(f"  Success rate: {(sequences_with_valid_barcode/total_sequences_processed)*100:.2f}%")    # Report success rate
if constant_positions:                                                                           # At least one valid read was found
    start_positions = [pos[0] for pos in constant_positions]                                     # Collect all constant-region start positions
    start_counter = Counter(start_positions)                                                     # Tally frequency of each start position
    most_common_start = start_counter.most_common(1)[0]                                          # Most frequent start position + its count
    print("\nCONSTANT REGION ANALYSIS (BC_READ):")                                               # Section banner
    print(f"  Most common start position: {most_common_start[0]} ({most_common_start[1]:,} sequences)")  # Report it


# === STEP 4: Build the barcode-combination summary table =======================

extraction_results = None                                                                        # Default in case no combinations are found
if combination_data:                                                                             # At least one barcode combination was seen
    print("\nBuilding barcode combination analysis...")                                          # Announce table build
    df_data = []                                                                                 # Rows for the results dataframe
    for combination, data in tqdm(combination_data.items(), desc="Analyzing combinations"):      # Iterate every barcode pair
        before_barcode, after_barcode = combination                                              # Unpack the barcode pair
        avg_mismatches = sum(data['mismatches']) / len(data['mismatches']) if data['mismatches'] else 0  # Mean mismatches
        percentage = (data['count'] / sequences_with_valid_barcode) * 100                        # Share of all valid reads
        most_common_constant = Counter(data['constants']).most_common(1)[0][0] if data['constants'] else CONSTANT_REGION  # Modal constant seq
        all_seq_sequences = '; '.join(data['seq_sequences'])                                     # Join all paired SEQ_READ sequences
        df_data.append({'3_Barcode': before_barcode,                                             # 3' barcode column
                         '5_Barcode': after_barcode,                                             # 5' barcode column
                         'Count': data['count'],                                                 # Read count for this pair
                         'Percentage': round(percentage, 3),                                     # Share of all valid reads
                         'Avg_Mismatches': round(avg_mismatches, 2),                             # Mean constant-region mismatches
                         'Most_Common_Constant': most_common_constant,                           # Modal observed constant sequence
                         'R1_Sequences': all_seq_sequences})                                     # All paired SEQ_READ sequences
    extraction_results = pd.DataFrame(df_data).sort_values('Count', ascending=False).reset_index(drop=True)  # Build + sort dataframe

    print("\nBARCODE ANALYSIS RESULTS:")                                                         # Section banner
    print(f"  Unique barcode combinations: {len(extraction_results):,}")                         # Report unique combination count
    print("\nTOP 10 BARCODE COMBINATIONS:")                                                      # Section banner
    display_df = extraction_results.head(10)[['3_Barcode', '5_Barcode', 'Count', 'Percentage', 'Avg_Mismatches']]  # Slice top 10
    print(display_df.to_string(index=False))                                                     # Print top-10 table


# === STEP 5: Save extraction results (CSV + log) ================================

    extraction_results.to_csv(extraction_csv, index=False)                                       # Save the full results table
    print(f"\nResults saved: {extraction_csv}")                                                  # Confirm save
    print("  Note: R1_Sequences column contains ALL sequences (semicolon-separated)")            # Remind about output format
    with open(log_file, 'w') as f:                                                               # Open the log file for writing
        f.write("BARCODE ANALYSIS LOG\n")                                                        # Log title
        f.write("=" * 60 + "\n\n")                                                               # Divider
        f.write("INPUT FILES:\n")                                                                # Section header
        f.write(f"  SEQ_READ (inserts): {SEQ_READ}\n")                                           # Record SEQ_READ path used
        f.write(f"  BC_READ (barcodes): {BC_READ}\n\n")                                          # Record BC_READ path used
        f.write("OUTPUT FILES:\n")                                                               # Section header
        f.write(f"  Analysis CSV: {extraction_csv}\n\n")                                         # Record output CSV path
        f.write("ANALYSIS PARAMETERS:\n")                                                        # Section header
        f.write(f"  Constant region: {CONSTANT_REGION}\n")                                       # Record constant region used
        f.write(f"  Max mismatches: {MAX_MISMATCHES}\n")                                         # Record mismatch tolerance used
        f.write(f"  Reverse complement SEQ_READ: {REVERSE_COMPLEMENT_SEQ_READ}\n\n")             # Record RC flag used
        f.write("PROCESSING RESULTS:\n")                                                         # Section header
        f.write(f"  Total sequences processed: {total_sequences_processed:,}\n")                 # Record total processed
        f.write(f"  Valid sequences: {sequences_with_valid_barcode:,}\n")                        # Record valid count
        f.write(f"  Success rate: {(sequences_with_valid_barcode/total_sequences_processed)*100:.2f}%\n\n")  # Record success rate
        f.write("OUTPUT FORMAT NOTE:\n")                                                         # Section header
        f.write("  R1_Sequences column contains ALL R1 sequences for each barcode\n")            # Format note line 1
        f.write("  combination, separated by semicolons (';')\n")                                # Format note line 2
    print(f"Detailed log saved: {log_file}")                                                     # Confirm log save
else:                                                                                            # No barcode combinations were found at all
    print("\nNO VALID BARCODES FOUND!")                                                          # Report failure


# === STEP 6: Load Step 1 output + tandem reference libraries ====================

# Biological: the true identity of each barcode is only known by matching it against the designed tandem reference libraries; 
# a barcode with no library match is either sequencing error beyond tolerance or an unexpected/contaminant sequence.
# Computational: reload Step 1's CSV plus the 3'/5' tandem Excel libraries, and extract each library barcode from its fixed position within 
# the tandem sequence.

print("\n" + "=" * 80)                                                                           # Section divider
print("BARCODE MATCHING WITH TANDEM FILES")                                                      # Section banner
print("=" * 80 + "\n")                                                                           # Section divider

extraction_csv = os.path.join(OUTPUT_DIR, f"{SAMPLE_NAME}_barcode_analysis.csv")                 # Path written by Step 5
if extraction_csv and os.path.exists(extraction_csv):                                            # Step 1 output must exist to proceed
    print("Reading files...")                                                                    # Announce file loading
    fastq_df = pd.read_csv(extraction_csv)                                                       # Load Step 1's barcode combinations
    three_tandem_df = pd.read_excel(THREE_TANDEM_FILE)                                           # Load 3' tandem reference library
    five_tandem_df = pd.read_excel(FIVE_TANDEM_FILE)                                             # Load 5' tandem reference library
    print(f"Loaded {len(fastq_df)} barcode combinations to analyze")                             # Report loaded row count


# === STEP 7: Extract 12bp barcodes from the tandem reference sequences ==========

    print("Pre-processing tandem sequences...")                                                  # Announce barcode extraction
    tqdm.pandas(desc="Extracting 3' tandem barcodes")                                            # Register progress bar for 3' apply
    three_tandem_df['extracted_barcode'] = three_tandem_df['sequence'].progress_apply(extract_barcode)  # Extract 3' library barcodes
    tqdm.pandas(desc="Extracting 5' tandem barcodes")                                            # Register progress bar for 5' apply
    five_tandem_df['extracted_barcode'] = five_tandem_df['sequence'].progress_apply(extract_barcode)    # Extract 5' library barcodes

    three_tandem_df = three_tandem_df.dropna(subset=['extracted_barcode'])                       # Drop rows where extraction failed
    five_tandem_df = five_tandem_df.dropna(subset=['extracted_barcode'])                         # Drop rows where extraction failed


# === STEP 8: Build barcode -> library-index lookup dictionaries =================

    print("Creating lookup dictionaries...")                                                     # Announce lookup build
    three_tandem_groups = three_tandem_df.groupby('extracted_barcode')['library index'].apply(list).to_dict()  # 3' barcode -> indices
    five_tandem_groups = five_tandem_df.groupby('extracted_barcode')['library index'].apply(list).to_dict()    # 5' barcode -> indices

    print(f"Expanding lookup tables for {TANDEM_MAX_MISMATCHES}-mismatch tolerance...")          # Announce fuzzy expansion (one-time cost)
    three_tandem_fuzzy = build_fuzzy_lookup(three_tandem_groups, TANDEM_MAX_MISMATCHES)          # Precompute all matchable 3' variants
    five_tandem_fuzzy = build_fuzzy_lookup(five_tandem_groups, TANDEM_MAX_MISMATCHES)            # Precompute all matchable 5' variants


# === STEP 9: Match extracted barcodes against the tandem libraries ==============

# Computational: matching now reuses the Step 8 expanded lookup table instead of scanning every library barcode per query — t
# he fuzziness was already baked into the table, so this step is a plain dict lookup.

    print(f"Performing barcode matching (max mismatches: {TANDEM_MAX_MISMATCHES})...")           # Announce matching step
    tqdm.pandas(desc="Matching 3' barcodes")                                                     # Register progress bar for 3' matching
    fastq_df['Three_Tandem_Matches'] = fastq_df['3_Barcode'].progress_apply(                     # Match every 3' barcode (O(1) lookup each)
        lambda x: find_matches_with_mismatches(x, three_tandem_fuzzy))
    tqdm.pandas(desc="Matching 5' barcodes")                                                     # Register progress bar for 5' matching
    fastq_df['Five_Tandem_Matches'] = fastq_df['5_Barcode'].progress_apply(                      # Match every 5' barcode (O(1) lookup each)
        lambda x: find_matches_with_mismatches(x, five_tandem_fuzzy))

    print("Formatting results...")                                                               # Announce column formatting
    fastq_df['3_Tandem_Library_Indices'] = fastq_df['Three_Tandem_Matches'].apply(               # Join match indices into a display string
        lambda x: '; '.join(map(str, x)) if x else 'No matches')
    fastq_df['5_Tandem_Library_Indices'] = fastq_df['Five_Tandem_Matches'].apply(                # Join match indices into a display string
        lambda x: '; '.join(map(str, x)) if x else 'No matches')
    fastq_df['3_Tandem_Match_Count'] = fastq_df['Three_Tandem_Matches'].apply(len)               # Count of 3' matches per row
    fastq_df['5_Tandem_Match_Count'] = fastq_df['Five_Tandem_Matches'].apply(len)                # Count of 5' matches per row


# === STEP 10: Categorize rows by which end(s) matched ============================

    print("Categorizing results...")                                                             # Announce categorization
    has_three_matches = fastq_df['3_Tandem_Match_Count'] > 0                                     # Boolean mask: 3' barcode matched
    has_five_matches = fastq_df['5_Tandem_Match_Count'] > 0                                      # Boolean mask: 5' barcode matched

    output_columns = ['3_Barcode', '5_Barcode', 'Count', 'R1_Sequences',                         # Columns to keep in every category
                       '3_Tandem_Library_Indices', '5_Tandem_Library_Indices',
                       '3_Tandem_Match_Count', '5_Tandem_Match_Count']


# === STEP 11: Consolidate duplicate barcode pairs within each category ==========

# Biological: the same barcode pair can appear as more than one row after categorization (e.g. from different upstream processing chunks); 
# these represent the same physical barcode combination and their read counts and evidence must be merged, not reported twice.
# Computational: group by (3_Barcode, 5_Barcode), sum counts, concatenate R1 sequences, and merge + de-duplicate the library-index strings 
# from all rows sharing that barcode pair.

    def consolidate_duplicates(df):
        """Group df by (3_Barcode, 5_Barcode), summing counts and merging sequences/indices."""
        if len(df) == 0:                                                                         # Nothing to consolidate
            return df                                                                            # Return as-is
        grouped = df.groupby(['3_Barcode', '5_Barcode']).agg({                                   # Group by the barcode pair
            'Count': 'sum',                                                                      # Sum read counts across duplicates
            'R1_Sequences': lambda x: '; '.join(x),                                              # Concatenate all SEQ_READ sequences
            '3_Tandem_Library_Indices': lambda x: '; '.join(sorted(set('; '.join(x).split('; ')))),  # Merge + dedupe 3' indices
            '5_Tandem_Library_Indices': lambda x: '; '.join(sorted(set('; '.join(x).split('; ')))),  # Merge + dedupe 5' indices
            '3_Tandem_Match_Count': 'first',                                                     # Match count is identical across duplicates
            '5_Tandem_Match_Count': 'first'}).reset_index()                                      # Restore barcode columns from the index
        return grouped.sort_values('Count', ascending=False).reset_index(drop=True)              # Sort by descending read count

    print("Consolidating duplicate barcode combinations...")                                     # Announce consolidation
    results = {'both_matches': consolidate_duplicates(fastq_df[has_three_matches & has_five_matches][output_columns].copy()),   # Both ends matched
               'before_only':  consolidate_duplicates(fastq_df[has_three_matches & ~has_five_matches][output_columns].copy()),  # Only 3' matched
               'after_only':   consolidate_duplicates(fastq_df[~has_three_matches & has_five_matches][output_columns].copy()),  # Only 5' matched
               'no_matches':   consolidate_duplicates(fastq_df[~has_three_matches & ~has_five_matches][output_columns].copy())} # Neither matched


# === STEP 12: Save the four categorized CSV files ================================

    both_matches_file = os.path.join(OUTPUT_DIR, 'both_barcodes_matched.csv')                    # Path for the primary output
    results['both_matches'].to_csv(both_matches_file, index=False)                               # Save primary output
    print(f"\nFiltered file (both matches): {both_matches_file}")                                # Confirm save
    print(f"  Rows: {len(results['both_matches']):,}")                                           # Report row count
    print("  Note: duplicate barcode combinations have been consolidated")                       # Remind about consolidation
    print("  Note: R1_Sequences column contains ALL sequences (semicolon-separated)")            # Remind about output format

    file_mappings = {'both_barcodes_matched.csv': results['both_matches'],                       # Filename -> dataframe for every category
                      '3_barcode_only.csv':        results['before_only'],
                      '5_barcode_only.csv':         results['after_only'],
                      'no_matches_found.csv':       results['no_matches']}

    for filename, df in file_mappings.items():                                                   # Save each category to its own CSV
        output_path = os.path.join(OUTPUT_DIR, filename)                                         # Build full output path
        df.to_csv(output_path, index=False)                                                      # Write the CSV


# === STEP 13: Generate the matching summary report ================================

    create_matching_summary(results, OUTPUT_DIR, TANDEM_MAX_MISMATCHES)                          # Build + save the text summary report
    print("Analysis complete!")                                                                  # Confirm matching step done

    print("\nBarcode Matching completed successfully!")                                          # Announce overall success
    print(f"Results saved to: {OUTPUT_DIR}")                                                      # Report output location
    print("\nPRIMARY OUTPUT: both_barcodes_matched.csv")                                         # Point to primary file
    print(f"  Contains {len(results['both_matches']):,} unique barcode combinations with both barcodes matched")  # Report row count
    print("  Duplicate combinations have been consolidated with summed counts")                  # Remind about consolidation
    print("  Each row contains ALL R1 sequences for that combination (semicolon-separated)")     # Remind about output format
else:                                                                                            # Step 1 output missing
    print(f"\nCannot run Step 2: Step 1 output not found at {extraction_csv}")                   # Report missing prerequisite
    print("  Please run barcode EXTRACTION first or check the file path")                        # Suggest remedy
    results = None                                                                               # Nothing to summarize below


# === STEP 14: Final pipeline summary =============================================

print("\n" + "=" * 80)                                                                           # Section divider
print("PIPELINE EXECUTION COMPLETE")                                                             # Section banner
print("=" * 80)                                                                                  # Section divider

completion_messages = []                                                                         # Lines for the final summary
if extraction_results is not None:                                                               # Extraction actually produced results
    completion_messages.append(f"Barcode extraction complete ({len(extraction_results):,} unique combinations)")  # Success line
else:                                                                                            # Extraction failed or produced nothing
    completion_messages.append("Barcode extraction: failed")                                     # Failure line
if results is not None:                                                                          # Matching actually produced results
    both_count = len(results['both_matches'])                                                    # Rows with both barcodes matched
    completion_messages.append(f"Barcode matching complete ({both_count:,} unique combinations with both matches)")  # Success line
else:                                                                                            # Matching failed (Step 1 output missing)
    completion_messages.append("Barcode matching: failed")                                       # Failure line

print("\nEXECUTION SUMMARY:")                                                                    # Section banner
for msg in completion_messages:                                                                  # Print every summary line
    print(f"  {msg}")                                                                            # One line per step
print("\n" + "=" * 80)                                                                           # Section divider
print("END OF PIPELINE")                                                                         # Final banner
print("=" * 80)                                                                                  # Section divider