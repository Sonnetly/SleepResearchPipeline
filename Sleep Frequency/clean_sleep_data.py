import pandas as pd
import numpy as np
import os
import re
import glob

# Configuration
SOURCE_DIR = r"C:\Users\User\OneDrive\0. Research\2026\260119 dPBM 8mW"
OUTPUT_DIR = os.path.join(SOURCE_DIR, "cleaned_output")
FREQ_MIN = 0.5
FREQ_MAX = 50.0
FREQ_STEP = 0.1

def snap_and_dedup(df, freq_col='Frequency (Hz)', step=FREQ_STEP, fmin=FREQ_MIN, fmax=FREQ_MAX):
    """
    Returns
    -------
    out : DataFrame
        index = snapped frequency bin (each bin has 1 row)
    qc : dict
        QC summary information
    """
    qc = {}
    df0 = df.copy()
    f = df0[freq_col].astype(float)

    qc['n_original'] = len(df0)

    # snap to grid (avoid banker's rounding)
    bin_center = np.floor(f / step + 0.5) * step
    bin_center = np.round(bin_center, 10)
    dist = (f - bin_center).abs()

    df0['_bin'] = bin_center
    df0['_dist'] = dist

    # range filter based on snapped bin
    mask = (df0['_bin'] >= fmin) & (df0['_bin'] <= fmax)
    df0 = df0.loc[mask].copy()

    qc['n_after_range_filter'] = len(df0)
    qc['n_removed_out_of_range'] = qc['n_original'] - qc['n_after_range_filter']

    # tolerance filter: remove only impossible snaps (> step/2)
    mask_tol = df0['_dist'] <= (step / 2 - 1e-12)
    df0 = df0.loc[mask_tol].copy()
    qc['n_after_tolerance_filter'] = len(df0)
    qc['n_removed_by_tolerance'] = qc['n_after_range_filter'] - qc['n_after_tolerance_filter']

    # duplication info
    counts_per_bin = df0['_bin'].value_counts().sort_index()
    dup_bins = counts_per_bin[counts_per_bin > 1]
    qc['n_bins_with_duplicates'] = len(dup_bins)
    qc['n_rows_in_duplicate_bins'] = int(dup_bins.sum()) if len(dup_bins) else 0
    qc['duplicate_bins'] = dup_bins.to_dict()

    # dedup: keep closest per bin
    keep_idx = df0.groupby('_bin')['_dist'].idxmin()
    out = df0.loc[keep_idx].copy()

    qc['n_after_dedup'] = len(out)
    qc['n_removed_by_dedup'] = qc['n_after_tolerance_filter'] - qc['n_after_dedup']

    # finalize
    out = out.sort_values('_bin').set_index('_bin')
    out.index.name = 'Frequency (Hz)'
    out = out.drop(columns=['_bin', '_dist'], errors='ignore')

    return out, qc

def process_cleaning():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    
    # Target grid (for verification, ensures output aligns strictly with expected grid)
    full_grid = np.arange(0.0, FREQ_MAX + FREQ_STEP / 10, FREQ_STEP)
    target_freqs = full_grid[(full_grid >= FREQ_MIN) & (full_grid <= FREQ_MAX)]
    target_freqs = np.round(target_freqs, 1)

    files = glob.glob(os.path.join(SOURCE_DIR, "*_score_frequencies.tsv"))
    print(f"Found {len(files)} files to process in {SOURCE_DIR}")
    print(f"Output directory: {OUTPUT_DIR}")

    for file_path in files:
        filename = os.path.basename(file_path)
        print(f"Processing {filename}...")

        encodings = ['utf-8', 'utf-16', 'cp1252']
        df = None

        for encoding in encodings:
            try:
                # Read header lines to find the start of data
                with open(file_path, 'r', encoding=encoding) as f:
                    lines = [f.readline() for _ in range(20)]

                header_row = -1
                for i, line in enumerate(lines):
                    if line.strip().startswith('Frequency'):
                        header_row = i
                        break

                if header_row != -1:
                    df = pd.read_csv(file_path, sep='\t', header=header_row, encoding=encoding, skip_blank_lines=False)
                    df.columns = df.columns.astype(str).str.strip()
                    break
            except UnicodeError:
                continue
            except Exception:
                continue

        if df is None:
            print(f"Error: Could not read {filename} with any encoding or header not found.")
            continue

        if 'Frequency (Hz)' not in df.columns:
            freq_col = [c for c in df.columns if str(c).startswith('Frequency')]
            if freq_col:
                df.rename(columns={freq_col[0]: 'Frequency (Hz)'}, inplace=True)
            else:
                print(f"Error: Frequency column not found in {filename}.")
                continue

        # Clean and Deduplicate
        df_cleaned, qc = snap_and_dedup(df, freq_col='Frequency (Hz)', step=FREQ_STEP, fmin=FREQ_MIN, fmax=FREQ_MAX)
        
        # Reindex to ensure strict grid adherence (fills missing with NaN if any freq is inexplicably missing, handled by caller mostly)
        # But here we just want the cleaned data. If reindex introduces NaNs, it means data was missing.
        # Let's keep only valid data for now, or fill missing?
        # Request was to "cut 0.5-50 and handle duplicates". The snap_and_dedup does exactly that.
        # We will reindex to the target grid to ensure uniformity across files if needed, 
        # but let's stick to just saving what we extracted.
        # HOWEVER, consistently having the same frequency index is usually desired.
        
        df_cleaned = df_cleaned.reindex(target_freqs) # This ensures all files have identical rows, filling missing with NaN

        # Construct output filename
        name_part = os.path.splitext(filename)[0]
        out_name = f"{name_part}_cleaned.csv" # Using CSV for easier inspection, or TSV? sticking to CSV as requested "new file" implies general utility
        out_path = os.path.join(OUTPUT_DIR, out_name)
        
        df_cleaned.to_csv(out_path)
        print(f"Saved cleaned file to {out_path}")
        print(f"  QC: Orig={qc['n_original']}, Cleaned={qc['n_after_dedup']}")

    print("Done.")

if __name__ == "__main__":
    process_cleaning()
