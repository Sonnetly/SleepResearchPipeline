import pandas as pd
import numpy as np
import os
import re
import glob
from scipy import stats

# Configuration
SOURCE_DIR = r"G:\My Drive\0. Research\2026\260600 ZT21 halogen\motor_ZT21stim\score frequency"
OUTPUT_DIR = os.path.join(SOURCE_DIR, "output")
FREQ_MIN = 0.5
FREQ_MAX = 50.0
FREQ_STEP = 0.1

# Condition part priority (낮을수록 앞에 정렬)
PART_ORDER = {
    "sham":     0, "tpbm":     1,
    "base":     0, "stim":     1,
#    "frontal":  0, "parietal": 1,
}

CONTROL_KEYWORDS   = ['base']
TREATMENT_KEYWORDS = ['stim']
TIMEPOINT_KEYWORDS = ['stim', 'post']

# Paired t-test 비교쌍: (control_condition, treatment_condition)
# condition 문자열은 파일명과 정확히 일치해야 함 (base / stim / base_post / stim_post)
COMPARISONS = [
    ("base", "stim"),       # 자극 전 vs 자극 중
    ("stim", "stim_post"),  # 자극 중 vs 자극 후
]
# REGION_KEYWORDS    = ['frontal', 'parietal']

# Band definitions (Hz): (low, high)
BANDS = {
    "delta": (0.5, 4.0),
    "theta": (4.0, 8.0),
    "alpha": (8.0, 15.0),
    "sigma": (12.0, 15.0),   # overlaps alpha by design
    "beta":  (15.0, 30.0),
    "gamma": (30.0, 50.0),
}

def _classify_condition(parts: list):
    """
    parts 중 CONTROL/TREATMENT 키워드를 찾아 label 결정.
    나머지는 메타데이터(region, timepoint 등)로 반환.
    Returns (label, meta_parts) or (None, []) if no keyword found.
    """
    label = None
    meta  = []
    for p in parts:
        if p.lower() in [k.lower() for k in CONTROL_KEYWORDS]:
            label = "sham"
        elif p.lower() in [k.lower() for k in TREATMENT_KEYWORDS]:
            label = "tPBM"
        else:
            meta.append(p)
    return label, meta


def _extract_meta(col_name: str) -> dict:
    """
    col_name에서 Treatment / Timepoint / Region 추출.
    col_name 형식: {mouse_id}_{treatment}_{timepoint}_M1_{region}
    """
    parts = col_name.split('_')[1:]  # mouse_id 제외
    meta  = {}
    all_treat  = [k.lower() for k in CONTROL_KEYWORDS + TREATMENT_KEYWORDS]
    all_time   = [k.lower() for k in TIMEPOINT_KEYWORDS]
#    all_region = [k.lower() for k in REGION_KEYWORDS]
    for p in parts:
        pl = p.lower()
        if pl in all_treat:
            meta['Treatment'] = p
        elif pl in all_time:
            meta['Timepoint'] = p
 #       elif pl in all_region:
#          meta['Region'] = p
    return meta

def compute_paired_ttest(band_T, ctrl_cond, treat_cond):
    """
    band_T : DataFrame (rows = '{mouse}_{cond}', cols = band metrics)
    ctrl_cond / treat_cond : condition 문자열 (파일명과 정확히 일치, 예: 'base', 'stim', 'stim_post')
        정확 일치로 매칭하므로 'stim'이 'stim_post'에 섞이지 않음.
    같은 mouse 안에서 두 조건을 짝지어 paired t-test 수행.
    Returns a 3-row DataFrame (t_stat / p_value / sig) or None.
    """
    ctrl_map  = {}
    treat_map = {}

    for label in band_T.index:
        if '_' not in str(label):
            continue
        mouse, cond = str(label).split('_', 1)
        if cond == ctrl_cond:
            ctrl_map[mouse] = label
        elif cond == treat_cond:
            treat_map[mouse] = label

    tag = f"{ctrl_cond}_vs_{treat_cond}"
    paired = sorted(set(ctrl_map) & set(treat_map))
    if len(paired) < 2:
        print(f"  [t-test] {tag}: not enough pairs (found {len(paired)}), skipping.")
        return None

    print(f"  [t-test] {tag} paired mice ({len(paired)}): {paired}")

    ctrl_df  = band_T.loc[[ctrl_map[m]  for m in paired]]
    treat_df = band_T.loc[[treat_map[m] for m in paired]]

    t_row, p_row = {}, {}
    for col in band_T.columns:
        c = ctrl_df[col].values.astype(float)
        t = treat_df[col].values.astype(float)
        mask = ~(np.isnan(c) | np.isnan(t))
        if mask.sum() >= 2:
            t_stat, p_val = stats.ttest_rel(c[mask], t[mask])
        else:
            t_stat, p_val = np.nan, np.nan
        t_row[col] = t_stat
        p_row[col] = p_val

    sig_row = {
        col: '***' if p_row[col] < 0.001 else
             '**'  if p_row[col] < 0.01  else
             '*'   if p_row[col] < 0.05  else ''
        for col in band_T.columns
    }

    result = pd.DataFrame(
        [t_row, p_row, sig_row],
        index=[f"{tag}__t_stat", f"{tag}__p_value", f"{tag}__sig"]
    )
    result.index.name = "Sample"
    return result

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

def sort_columns_by_condition_then_subject(df):
    """
    PART_ORDER 기반으로 각 조건 파트를 우선순위 tuple로 변환 후 정렬.
    Unknown 파트는 999 (뒤로 밀림).
    """
    def parse_col(col):
        parts    = col.split('_')
        subj     = parts[0]
        cond_parts = parts[1:]

        cond_key = tuple(PART_ORDER.get(p.lower(), 999) for p in cond_parts)

        try:
            subj_key = tuple(int(p) for p in re.split(r'\D+', subj) if p)
        except Exception:
            subj_key = (subj,)

        return (cond_key, subj_key, col)

    sorted_cols = sorted(df.columns, key=parse_col)
    return df.reindex(columns=sorted_cols)

def compute_band_powers(df_freq, bands, fmin=FREQ_MIN, fmax=FREQ_MAX):
    """
    df_freq: index=Frequency (Hz), columns=samples (e.g., 260101_base ...)
    Returns:
        abs_df: index=band, columns=samples
        rel_df: index=band, columns=samples
    """
    full_mask = (df_freq.index >= fmin) & (df_freq.index <= fmax)
    total = df_freq.loc[full_mask].sum(axis=0, numeric_only=True)

    abs_rows = {}
    for band, (lo, hi) in bands.items():
        # [lo, hi) 기본, 단 hi==fmax면 hi 포함
        if np.isclose(hi, fmax):
            mask = (df_freq.index >= lo) & (df_freq.index <= hi)
        else:
            mask = (df_freq.index >= lo) & (df_freq.index < hi)

        abs_rows[band] = df_freq.loc[mask].sum(axis=0, numeric_only=True)

    abs_rows['total'] = total  # total EEG power (0.5–50.0 Hz)

    abs_df = pd.DataFrame.from_dict(abs_rows, orient='index')
    abs_df.index.name = "Band"

    rel_df = abs_df.div(total.replace(0, np.nan), axis=1)
    rel_df.index.name = "Band"

    return abs_df, rel_df

def process_files():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # Target grid
    full_grid = np.arange(0.0, FREQ_MAX + FREQ_STEP / 10, FREQ_STEP)
    target_freqs = full_grid[(full_grid >= FREQ_MIN) & (full_grid <= FREQ_MAX)]
    target_freqs = np.round(target_freqs, 1)

    aggregated_data = {
        'Wake': pd.DataFrame(index=target_freqs),
        'NREM': pd.DataFrame(index=target_freqs),
        'REM':  pd.DataFrame(index=target_freqs)
    }

    files = glob.glob(os.path.join(SOURCE_DIR, "*_score_frequencies.tsv"))
    print(f"Found {len(files)} files to process.")

    for file_path in files:
        filename = os.path.basename(file_path)

        match = re.match(r'^(\d+(?:-\d+)?)_(.+)_score_frequencies\.tsv', filename)
        if not match:
            print(f"Skipping {filename}: Does not match pattern.")
            continue

        subject_id    = match.group(1)
        raw_condition = match.group(2)
        label, _      = _classify_condition(raw_condition.split('_'))
        if label is None:
            print(f"Skipping {filename}: no condition keyword found.")
            continue
        col_name = f"{subject_id}_{raw_condition}"

        print(f"Processing {col_name}...")

        encodings = ['utf-8', 'utf-16', 'cp1252']
        df = None

        for encoding in encodings:
            try:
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
                    print(f"Successfully read {filename} with encoding {encoding}")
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

        # Step 1: bin + dedup
        df_binned, qc = snap_and_dedup(df, freq_col='Frequency (Hz)', step=FREQ_STEP, fmin=FREQ_MIN, fmax=FREQ_MAX)
        df_binned = df_binned.reindex(target_freqs)

        print(
            f"[QC] {col_name}: "
            f"orig={qc['n_original']}, "
            f"out_of_range={qc['n_removed_out_of_range']}, "
            f"tol_removed={qc['n_removed_by_tolerance']}, "
            f"dedup_removed={qc['n_removed_by_dedup']}, "
            f"final_bins={qc['n_after_dedup']}"
        )

        if qc['n_bins_with_duplicates'] > 0:
            print(
                f"      duplicate bins ({qc['n_bins_with_duplicates']}): "
                f"{list(qc['duplicate_bins'].keys())[:5]}"
                + (" ..." if qc['n_bins_with_duplicates'] > 5 else "")
            )

        # Step 2: averaging states
        wake_cols = [c for c in df_binned.columns if 'Wake' in c]
        nrem_cols = [c for c in df_binned.columns if 'Non REM' in c]
        rem_cols  = [c for c in df_binned.columns if ('REM' in c and 'Non' not in c)]

        if wake_cols:
            aggregated_data['Wake'][col_name] = df_binned[wake_cols].mean(axis=1)
        if nrem_cols:
            aggregated_data['NREM'][col_name] = df_binned[nrem_cols].mean(axis=1)
        if rem_cols:
            aggregated_data['REM'][col_name] = df_binned[rem_cols].mean(axis=1)

    # Step 3: ONE Excel file with all summaries (frequency + band) in separate sheets
# Step 3: ONE Excel file with all summaries (frequency + band + freq-relative)
    out_xlsx = os.path.join(OUTPUT_DIR, "Summary_AllInOne.xlsx")

    with pd.ExcelWriter(out_xlsx) as writer:
        for state, df_res in aggregated_data.items():
            # column order 통일
            df_res = sort_columns_by_condition_then_subject(df_res)

            # ---------- (A) Frequency absolute ----------
            df_freq = df_res.copy()
            df_freq.index.name = "Frequency (Hz)"
            df_freq.to_excel(writer, sheet_name=f"{state}_Freq")

            # ---------- (B) Frequency relative (bin-wise) ----------
            total_power = df_freq.loc[FREQ_MIN:FREQ_MAX].sum(axis=0)
            df_freq_rel = df_freq.div(total_power.replace(0, np.nan), axis=1)
            df_freq_rel.index.name = "Frequency (Hz)"
            df_freq_rel.to_excel(writer, sheet_name=f"{state}_FreqRel")

            # ---------- (C) Band summary (absolute + relative) ----------
            abs_df, rel_df = compute_band_powers(
                df_res,
                BANDS,
                fmin=FREQ_MIN,
                fmax=FREQ_MAX
            )

            abs_df = abs_df.reindex(columns=df_res.columns)
            rel_df = rel_df.reindex(columns=df_res.columns)

            abs_df.index = [f"{b}_abs" for b in abs_df.index]
            rel_df.index = [f"{b}_rel" for b in rel_df.index]

            band_summary = pd.concat([abs_df, rel_df], axis=0)

            # Transpose: rows = samples, cols = band metrics
            band_T = band_summary.T
            band_T.index.name = "Sample"

            # 메타데이터 컬럼 추출 (sample 행에만 적용)
            meta_df = pd.DataFrame(
                [_extract_meta(idx) for idx in band_T.index],
                index=band_T.index
            )

            # sample 행 블록 + 각 비교쌍별 t-test 행 블록을 순서대로 쌓음
            band_blocks = [pd.concat([meta_df, band_T], axis=1)]
            for ctrl_cond, treat_cond in COMPARISONS:
                ttest_rows = compute_paired_ttest(band_T, ctrl_cond, treat_cond)
                if ttest_rows is not None:
                    # t-test 행에는 메타 컬럼을 빈 값으로 채움
                    ttest_meta = pd.DataFrame(
                        index=ttest_rows.index,
                        columns=meta_df.columns
                    )
                    band_blocks.append(pd.concat([ttest_meta, ttest_rows], axis=1))
            band_out = pd.concat(band_blocks)

            band_out.to_excel(writer, sheet_name=f"{state}_Band")

            print(f"Added sheets: {state}_Freq, {state}_FreqRel, {state}_Band")

    print(f"Saved {out_xlsx}")

if __name__ == "__main__":
    process_files()
