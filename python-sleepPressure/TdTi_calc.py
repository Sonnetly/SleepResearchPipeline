import numpy as np
import pandas as pd
import mne
import os
from scipy.signal import welch
from scipy.stats import gaussian_kde
import matplotlib.pyplot as plt

# ==========================================
# 1. Configuration & Constants
# ==========================================
# Path to the directory containing EDF and Score files
file_path = "C:/Users/User/OneDrive/2025/251111 1mm tPBM/SWE analysis"

# CHANNEL_NAME = "EEG2" # Automated: Will use 2nd channel (index 1)
FS = 400
EPOCH_SEC = 10
DT = 10  # Time step for simulation (seconds)
FREQ_BAND = (0.5, 4.0)

# Sleep Stages in CSV: Wake=1, NREM=2, REM=3
STAGE_WAKE = 1
STAGE_NREM = 2
STAGE_REM = 3

def load_data(edf_path, csv_path):
    """
    Load EDF and CSV data.
    """
    print(f"Loading EDF: {edf_path}")
    # Load EDF
    raw = mne.io.read_raw_edf(edf_path, preload=True, verbose=False)
    
    # Automate Channel Selection: Use 2nd channel (Index 1)
    if len(raw.ch_names) >= 2:
        pick_idx = 1
        pick_name = raw.ch_names[pick_idx]
        print(f"Automatically selected 2nd channel: '{pick_name}'")
    else:
        # Fallback if less than 2 channels
        pick_idx = 0
        pick_name = raw.ch_names[0]
        print(f"Warning: Less than 2 channels. Using 1st channel: '{pick_name}'")
        
    eeg_data = raw.get_data(picks=[pick_name])[0]
    
    # Load Excel (User specific format: Header at row 11, Data at row 12, Column E)
    print(f"Loading Score File: {csv_path}")
    try:
        # Header is at row 11 (0-indexed 10). Column E is 'User_0_Numeric'
        # We read the file assuming the header is at the 11th row (index 10)
        df = pd.read_excel(csv_path, header=10)
        
        target_col = 'User_0_Numeric'
        if target_col in df.columns:
            stages = df[target_col].values
        elif len(df.columns) >= 5:
            # Fallback to 5th column (Column E) if name doesn't match
            print(f"Column '{target_col}' not found. Using 5th column (Column E).")
            stages = df.iloc[:, 4].values
        else:
            raise ValueError(f"Could not find score column '{target_col}' or Column E.")

        # Filter out any trailing NaNs or non-numeric data if necessary
        # The user said "to the end", but pandas might read empty rows.
        stages = stages[~pd.isna(stages)]
        
    except Exception as e:
        print(f"Error loading Score File: {e}")
        raise

    # Align lengths
    # Calculate expected samples based on stages
    n_epochs = len(stages)
    expected_samples = n_epochs * int(FS * EPOCH_SEC)
    
    if len(eeg_data) > expected_samples:
        eeg_data = eeg_data[:expected_samples]
    elif len(eeg_data) < expected_samples:
        # Truncate stages if EEG is shorter
        max_epochs = len(eeg_data) // int(FS * EPOCH_SEC)
        stages = stages[:max_epochs]
        eeg_data = eeg_data[:max_epochs * int(FS * EPOCH_SEC)]
        
    return eeg_data, stages

def preprocess_delta_power(eeg_data, stages, fs, epoch_sec):
    """
    Calculate Delta Power (0.5-4Hz) for each epoch.
    Includes Artifact Rejection (99.5th percentile).
    """
    n_samples_per_epoch = int(fs * epoch_sec)
    n_epochs = len(eeg_data) // n_samples_per_epoch
    
    raw_delta_powers = []
    
    print("Calculating Power Spectral Density...")
    for i in range(n_epochs):
        start = i * n_samples_per_epoch
        end = start + n_samples_per_epoch
        epoch_data = eeg_data[start:end]
        
        # Welch's method
        freqs, psd = welch(epoch_data, fs, nperseg=fs*2) # 2s window
        
        # Extract Delta Band
        idx_delta = np.logical_and(freqs >= FREQ_BAND[0], freqs <= FREQ_BAND[1])
        delta_power = np.sum(psd[idx_delta]) # Integrate power in band
        
        raw_delta_powers.append(delta_power)
        
    raw_delta_powers = np.array(raw_delta_powers)
    
    # Artifact Rejection
    # Threshold = 99.5th percentile of all delta powers
    threshold = np.percentile(raw_delta_powers, 99.5)
    print(f"Artifact Rejection Threshold (99.5th percentile): {threshold:.2f}")
    
    valid_mask = raw_delta_powers <= threshold
    
    # Replace invalid with NaN for now, or just keep mask
    clean_delta_powers = raw_delta_powers.copy()
    clean_delta_powers[~valid_mask] = np.nan
    
    print(f"Removed {np.sum(~valid_mask)} epochs ({np.sum(~valid_mask)/n_epochs*100:.2f}%) as artifacts.")
    
    return clean_delta_powers, valid_mask

def calculate_parameters(delta_powers, stages, valid_mask):
    """
    Calculate UA, LA, S0.
    """
    # Filter valid data
    nrem_delta = delta_powers[(stages == STAGE_NREM) & valid_mask]
    rem_delta = delta_powers[(stages == STAGE_REM) & valid_mask]
    
    if len(nrem_delta) == 0:
        raise ValueError("No valid NREM epochs found.")
        
    # UA: 99th percentile of NREM Delta
    UA = np.percentile(nrem_delta, 99)
    
    # LA: Intersection of REM and NREM Delta distributions (KDE)
    if len(rem_delta) > 10: # Need enough points for KDE
        kde_nrem = gaussian_kde(nrem_delta)
        kde_rem = gaussian_kde(rem_delta)
        
        # Search range for intersection: between min and UA
        x_grid = np.linspace(0, UA, 1000)
        y_nrem = kde_nrem(x_grid)
        y_rem = kde_rem(x_grid)
        
        # Find intersection
        # We look for the point where REM density drops below NREM density (or vice versa)
        # Typically LA is low, where REM and NREM overlap
        idx = np.argwhere(np.diff(np.sign(y_nrem - y_rem))).flatten()
        if len(idx) > 0:
            LA = x_grid[idx[0]] # Take the first intersection
        else:
            LA = np.percentile(rem_delta, 50) # Fallback
            print("Warning: Could not find KDE intersection for LA. Using Median REM Delta.")
    else:
        LA = 0
        print("Warning: Not enough REM epochs for KDE. Setting LA=0.")
    
    # S0: Median Delta of first 20 min NREM
    # 20 min = 1200 seconds. Epoch = 10s. -> 120 epochs.
    # Find indices of first 120 NREM epochs
    nrem_indices = np.where((stages == STAGE_NREM) & valid_mask)[0]
    if len(nrem_indices) >= 120:
        first_120_nrem = delta_powers[nrem_indices[:120]]
        S0 = np.median(first_120_nrem)
    elif len(nrem_indices) > 0:
        S0 = np.median(delta_powers[nrem_indices])
        print(f"Warning: Less than 20min of NREM. Using all {len(nrem_indices)} epochs for S0.")
    else:
        S0 = UA / 2 # Fallback
        
    print(f"Parameters: UA={UA:.2f}, LA={LA:.2f}, S0={S0:.2f}")
    return UA, LA, S0

def simulate_process_s(stages, UA, LA, S0, Ti, Td, dt):
    """
    Simulate Process S time course.
    """
    S = np.zeros(len(stages))
    S[0] = S0
    
    # Pre-calculate constants
    exp_inc = np.exp(-dt / (Ti * 3600))
    exp_dec = np.exp(-dt / (Td * 3600))
    
    for t in range(len(stages) - 1):
        current_stage = stages[t]
        
        if current_stage == STAGE_NREM:
            # Decay: S(t+1) = LA + (St - LA) * exp(-dt/Td)
            S[t+1] = LA + (S[t] - LA) * exp_dec
        else:
            # Increase: S(t+1) = UA - (UA - St) * exp(-dt/Ti)
            # Applies to Wake (1) and REM (3)
            S[t+1] = UA - (UA - S[t]) * exp_inc
            
    return S

def get_binned_median(data, stages, valid_mask, bin_size_epochs=120):
    """
    Calculate median delta power in 20-min bins (120 epochs of 10s).
    Only considers NREM epochs.
    Returns:
        binned_medians: List of median values for each bin.
        bin_indices: List of start indices for each bin (for plotting/alignment).
    """
    n_bins = len(data) // bin_size_epochs
    binned_medians = []
    bin_centers = []
    
    for i in range(n_bins):
        start = i * bin_size_epochs
        end = start + bin_size_epochs
        
        # Extract data for this bin
        bin_data = data[start:end]
        bin_stages = stages[start:end]
        bin_mask = valid_mask[start:end]
        
        # Select NREM epochs in this bin
        nrem_vals = bin_data[(bin_stages == STAGE_NREM) & bin_mask]
        
        if len(nrem_vals) > 0:
            median_val = np.median(nrem_vals)
            binned_medians.append(median_val)
            bin_centers.append(start + bin_size_epochs//2)
        else:
            # If no NREM in this bin, we can't compare. 
            # We might skip this bin in cost calculation.
            binned_medians.append(np.nan)
            bin_centers.append(start + bin_size_epochs//2)
            
    return np.array(binned_medians), np.array(bin_centers)

def optimize_parameters(delta_powers, stages, valid_mask, UA, LA, S0, dt):
    """
    2-Stage Grid Search for Ti and Td.
    Cost function: MSE between S and Median Empirical Delta (20-min bins).
    """
    print("Starting Optimization...")
    
    # 1. Prepare Target Data (Binned Medians)
    # 20 min = 120 epochs
    target_medians, bin_centers = get_binned_median(delta_powers, stages, valid_mask, bin_size_epochs=120)
    
    # Filter out NaNs (bins with no NREM)
    valid_bins = ~np.isnan(target_medians)
    target_medians_clean = target_medians[valid_bins]
    bin_centers_clean = bin_centers[valid_bins]
    
    if len(target_medians_clean) == 0:
        raise ValueError("No valid NREM bins for optimization.")

    def calculate_mse(ti, td):
        S = simulate_process_s(stages, UA, LA, S0, ti, td, dt)
        # Downsample S to compare with binned medians
        # We take the value of S at the center of the bin, or average S over the bin?
        # Paper says: "minimize the mean square of the difference between empirical data and simulation"
        # Empirical is "median delta power from NREM epochs in every 20 min"
        # Simulation S is continuous. We should probably take the mean/median of S in those same NREM epochs?
        # Or just sample S at the bin center.
        # Let's take the mean of S for the NREM epochs in that bin to be most accurate.
        
        s_binned = []
        for i in range(len(target_medians)): # Iterate original bins including NaNs
            if not valid_bins[i]:
                continue
            
            start = i * 120
            end = start + 120
            bin_s = S[start:end]
            bin_stages = stages[start:end]
            
            # Mean S of NREM epochs in this bin
            nrem_s = bin_s[bin_stages == STAGE_NREM]
            if len(nrem_s) > 0:
                s_binned.append(np.mean(nrem_s))
            else:
                s_binned.append(np.nan) # Should not happen if valid_bins is correct
        
        s_binned = np.array(s_binned)
        return np.mean((s_binned - target_medians_clean)**2)

    # 1. Coarse Grid Search
    print("Step 1: Coarse Grid Search...")
    ti_range = np.arange(1, 26, 1.0)
    td_range = np.arange(1, 8, 0.25)
    
    best_ti, best_td = 0, 0
    min_error = float('inf')
    
    for ti in ti_range:
        for td in td_range:
            mse = calculate_mse(ti, td)
            if mse < min_error:
                min_error = mse
                best_ti, best_td = ti, td
                
    print(f"Coarse Best: Ti={best_ti}, Td={best_td}, MSE={min_error:.4f}")
    
    # 2. Fine Grid Search
    print("Step 2: Fine Grid Search...")
    # Range +/- 2h from best_ti, best_td
    ti_fine = np.arange(max(1, best_ti - 2), best_ti + 2.1, 0.1)
    td_fine = np.arange(max(1, best_td - 2), best_td + 2.1, 0.1)
    
    for ti in ti_fine:
        for td in td_fine:
            mse = calculate_mse(ti, td)
            if mse < min_error:
                min_error = mse
                best_ti, best_td = ti, td
                
    print(f"Fine Best: Ti={best_ti:.2f}, Td={best_td:.2f}, MSE={min_error:.4f}")
    
    return best_ti, best_td

def run_analysis(base_name, suffix, delta_powers, stages, valid_mask, output_dir, norm_factor=None):
    """
    Helper function to run analysis on a specific data segment.
    Returns a result dictionary.
    """
    print(f"  Running analysis for: {suffix}")
    
    # 3. Calculate UA, LA, S0
    try:
        UA, LA, S0 = calculate_parameters(delta_powers, stages, valid_mask)
    except Exception as e:
        print(f"    Parameter calculation failed for {suffix}: {e}")
        return None
    
    # 4. Optimize Ti, Td
    try:
        best_ti, best_td = optimize_parameters(delta_powers, stages, valid_mask, UA, LA, S0, DT)
    except Exception as e:
        print(f"    Optimization failed for {suffix}: {e}")
        return None
    
    # 5. Final Simulation
    S_final = simulate_process_s(stages, UA, LA, S0, best_ti, best_td, DT)
    
    # Normalize
    if norm_factor is not None and not np.isnan(norm_factor):
        S_normalized = S_final / norm_factor
    else:
        S_normalized = S_final

    # Plotting
    time_hours = np.arange(len(stages)) * EPOCH_SEC / 3600
    
    plt.figure(figsize=(12, 6))
    
    # Plot Empirical Data (Binned Medians)
    target_medians, bin_centers = get_binned_median(delta_powers, stages, valid_mask, bin_size_epochs=120)
    
    if norm_factor is not None and not np.isnan(norm_factor):
        target_medians = target_medians / norm_factor
        
    bin_times = bin_centers * EPOCH_SEC / 3600
    # Black dots: Median Delta Power of NREM epochs in 20-min bins
    plt.plot(bin_times, target_medians, 'ko', label='Empirical Delta (20min Median)', alpha=0.5)
    
    # Plot Simulation
    plt.plot(time_hours, S_normalized, 'r-', label=f'Process S (Ti={best_ti:.2f}, Td={best_td:.2f})')
    
    plt.xlabel('Time (hours)')
    plt.ylabel('Normalized Delta Power')
    plt.title(f'Process S Simulation - {base_name} ({suffix})')
    plt.legend()
    plt.grid(True, which='major', linestyle='--', alpha=0.5) # Normal grid for 1h ticks
    
    # Customize X-axis ticks: Major tick every 1 hour
    from matplotlib.ticker import MultipleLocator
    plt.gca().xaxis.set_major_locator(MultipleLocator(1))
    
    # Emphasize 3h grid lines
    x_max = time_hours[-1] if len(time_hours) > 0 else 0
    for x in range(0, int(x_max) + 1, 3):
        plt.axvline(x=x, color='gray', linewidth=1.5, alpha=0.7)
    
    # Set fixed Y-axis limit
    plt.ylim(0.5, 1.5) # Normalized scale (0 to 300% of baseline)
    
    plot_filename = os.path.join(output_dir, f'{base_name}_{suffix}_process_s.png')
    plt.savefig(plot_filename)
    plt.close()
    print(f"    Plot saved to {plot_filename}")
    
    return {
        'File': base_name,
        'Segment': suffix,
        'Ti': best_ti,
        'Td': best_td,
        'UA': UA,
        'LA': LA,
        'S0': S0,
        'Normalization_Factor': norm_factor
    }

def process_file(edf_path, csv_path, output_dir):
    """
    Run the full analysis for a single file pair.
    """
    base_name = os.path.splitext(os.path.basename(edf_path))[0]
    print(f"\n{'='*40}")
    print(f"Processing: {base_name}")
    print(f"{'='*40}")

    # 1. Load Data
    try:
        eeg_data, stages = load_data(edf_path, csv_path)
    except Exception as e:
        print(f"Data loading failed for {base_name}: {e}")
        return []

    # 2. Preprocess & Artifact Rejection (Full Data)
    delta_powers, valid_mask = preprocess_delta_power(eeg_data, stages, FS, EPOCH_SEC)
    
    # Calculate Normalization Factor (Global - First 3h NREM Mean)
    n_pre_epochs = 1080 # 3 hours
    norm_factor = np.nan
    if len(delta_powers) >= n_pre_epochs:
        pre_delta = delta_powers[:n_pre_epochs]
        pre_stages = stages[:n_pre_epochs]
        pre_mask = valid_mask[:n_pre_epochs]
        pre_nrem = pre_delta[(pre_stages == STAGE_NREM) & pre_mask]
        if len(pre_nrem) > 0:
            norm_factor = np.mean(pre_nrem)
            print(f"Normalization Factor (Mean Pre NREM): {norm_factor:.2f}")
        else:
            print("Warning: No NREM in first 3h.")
    else:
        print("Warning: Recording shorter than 3h.")

    results_list = []

    # --- Analysis 1: Full Recording ---
    res_full = run_analysis(base_name, "Full", delta_powers, stages, valid_mask, output_dir, norm_factor)
    if res_full:
        results_list.append(res_full)

    # --- Analysis 2: 3-Hour Segments ---
    # 3 hours = 1080 epochs (10s each)
    segment_len = 1080
    n_segments = len(delta_powers) // segment_len
    
    # If there's a remainder, we might ignore it or include it if it's long enough. 
    # For now, let's stick to full 3h chunks.
    
    for i in range(n_segments + 1): # +1 to catch the last partial segment if we want, but let's do strict 3h
        # Actually, let's just do strict 0-3, 3-6, 6-9...
        start_idx = i * segment_len
        end_idx = start_idx + segment_len
        
        if start_idx >= len(delta_powers):
            break
            
        # If last segment is too short (e.g. < 1 hour), skip it?
        # Let's process if at least 1 hour (360 epochs)
        if end_idx > len(delta_powers):
            end_idx = len(delta_powers)
            if (end_idx - start_idx) < 360:
                continue
        
        segment_name = f"{i*3}-{(i+1)*3}h"
        if end_idx == len(delta_powers) and (end_idx - start_idx) != segment_len:
             segment_name = f"{i*3}h-End"

        seg_delta = delta_powers[start_idx:end_idx]
        seg_stages = stages[start_idx:end_idx]
        seg_mask = valid_mask[start_idx:end_idx]
        
        # Check if segment has enough valid NREM/REM data to be worth analyzing
        n_nrem = np.sum((seg_stages == STAGE_NREM) & seg_mask)
        if n_nrem < 60: # Less than 10 mins of NREM
            print(f"Skipping segment {segment_name}: Not enough NREM data ({n_nrem} epochs)")
            continue

        res_seg = run_analysis(base_name, segment_name, seg_delta, seg_stages, seg_mask, output_dir, norm_factor)
        if res_seg:
            results_list.append(res_seg)

    return results_list

def main():
    import glob
    import os
    
    # Define directory
    # file_path is defined at the top
    if not os.path.exists(file_path):
        print(f"Directory not found: {file_path}")
        return

    # Create output directory
    output_dir = os.path.join(file_path, 'process S')
    os.makedirs(output_dir, exist_ok=True)
    print(f"Output directory: {output_dir}")

    # Find all EDF files
    edf_files = glob.glob(os.path.join(file_path, "*.edf"))
    print(f"Found {len(edf_files)} EDF files.")

    all_results = []

    for edf_file in edf_files:
        base_name = os.path.splitext(os.path.basename(edf_file))[0]
        
        # Construct corresponding score filename
        # Pattern: score-[base_name].xlsx
        score_file = os.path.join(file_path, f"score-{base_name}.xlsx")
        
        if os.path.exists(score_file):
            results = process_file(edf_file, score_file, output_dir)
            if results:
                all_results.extend(results)
        else:
            print(f"Skipping {base_name}: Score file not found ({score_file})")

    # Save Consolidated Results
    if all_results:
        df_final = pd.DataFrame(all_results)
        summary_filename = os.path.join(output_dir, 'summary_results.xlsx')
        df_final.to_excel(summary_filename, index=False)
        print(f"\n{'='*40}")
        print(f"Consolidated results saved to: {summary_filename}")
        print(f"{'='*40}")
    else:
        print("No results to save.")

if __name__ == "__main__":
    main()
