clc;

script_dir = fileparts(mfilename('fullpath'));
addpath(script_dir);
addpath(fullfile(script_dir, 'functions'));

cfg.base_path = 'G:\My Drive\0. Research\2026\261201 GRAB-Ado';
cfg.rawfile = fullfile(cfg.base_path, '260929-2_sham.edf');
cfg.file_real = fullfile(cfg.base_path, '260929-2_sham_sig.csv');
cfg.file_iso = fullfile(cfg.base_path, '260929-2_sham_iso.csv');
cfg.score_file = fullfile(cfg.base_path, '260929-2_sham_scores.xlsx');
cfg.photometry_start_clock = duration(12, 30, 01);
cfg.epoch_len_sec = 5;

% Applies to State Means, Transitions and Segments in BOTH percent and z-score.
cfg.use_bout_filter = true; % true: require qualifying bouts; false: original analysis
cfg.min_bout_sec = 30;      % Minimum consecutive state duration, in seconds (inclusive)
% Required epochs = ceil(min_bout_sec / epoch_len_sec); no manual conversion.
% ON: State Means = mean +/- SEM of bout means; transitions require BOTH bouts.
% OFF: State Means retain the original sample-wise mean +/- SEM.
% Short bouts keep their original scores/timestamps; they are never merged.

cfg.artifact = struct();
cfg.artifact.remove_before_clock = duration(13, 0, 0); % Absolute photometry clock cutoff
cfg.artifact.remove_initial_sec = [];   % Relative fallback in sec from photometry start
cfg.artifact.remove_windows_sec = [];   % Example: [2400 2550; 5000 5100] in sec from photometry start
cfg.artifact.keep_windows_sec = [];     % Optional explicit keep windows; leave empty to use all non-removed data
cfg.artifact.min_chunk_samples = 20;

cfg.pbm.times_sec = [];
cfg.pbm.clock_times = [duration(14, 0, 0) duration(15, 0, 0)];
cfg.pbm.labels = {'PBM on', 'PBM off'};

cfg.score_range = 'E11';
% Align exported score Date/Time to EDF. E11 includes the header; E12 starts
% at the first epoch. Neither drops the first score.
cfg.score_start_clock = []; % Override if needed, e.g. duration(12,59,55).
cfg.target_fs = 400;
cfg.eeg_channel = 'EEGEEG2A_B'; % Numeric index also supported, e.g. 1
cfg.emg_channel = 'EMGEMG';     % Index 2 would land on EEG2, not the EMG channel
cfg.transition_window_sec = 180;


% Dropout spike repair on the RAW traces, before resampling (role_separated only).
cfg.spike = struct();
cfg.spike.enabled = true;
cfg.spike.mad_thresh = 6;          % |sample - local median| > this x robust SD
cfg.spike.median_window_sec = 1;   % Window for the local median
cfg.spike.pad_sec = 0.25;          % Widen each flagged region by this much

% Signal QC, run on the RAW traces with no bleach model and no isosbestic
% regression: detrend 465 with a wide moving median and compare Wake to NREM.
% Adenosine is higher in wake, so that contrast is a positive control on the
% recording. The same number on 405 is the specificity control - 405 is
% isosbestic, so whatever contrast it shows is artifact. Settle this BEFORE
% reading any PBM effect; a recording that fails here cannot support one.
cfg.qc = struct();
cfg.qc.enabled = true;
cfg.qc.detrend_sec = 1800;        % QC baseline width. Must be far above the
                                  % bout length (30-300 s) or bouts flatten.
                                  % This detrend is for QC only - it is never
                                  % applied to the analysed signal.
cfg.qc.min_contrast_pct = 1.5;    % 465 Wake-NREM contrast required to pass
cfg.qc.min_contrast_ratio = 3;    % 465 contrast must clear the 405 one 3x
cfg.qc.max_channel_corr = 0.9;    % Detrended corr(465, 405) at or above this
                                  % means 465 is reporting the same optical
                                  % fluctuations as the isosbestic channel,
                                  % i.e. background rather than sensor signal.

% z-score reference period (GuPPy "baseline z-score"). Leave empty to use the
% whole trace. Set it to the pre-manipulation window so PBM cannot inflate SD.
cfg.zscore_baseline_clock = [duration(13, 00, 0) duration(14, 00, 0)];

if exist('analysis_mode_override', 'var') && ~isempty(analysis_mode_override)
    cfg.analysis_mode = analysis_mode_override;
else
    cfg.analysis_mode = 'role_separated'; % 'role_separated', 'isosbestic' or 'wo_iso'
end

switch lower(cfg.analysis_mode)
    case 'role_separated'
        % F0 from a bleach model fit to 465 itself; 405 used only as a
        % high-pass motion regressor, so the two bleach rates never mix.
        cfg.photometry_target_fs = 1;
        cfg.smoothing_method = 'moving_average'; % Same filter on both channels
        cfg.smoothing_window = 31;
        cfg.role_sep = struct();
        cfg.role_sep.bleach_model = 'exp';        % 'biexp', 'exp' or 'poly'
        cfg.role_sep.bleach_poly_order = 2;         % Used by 'poly' and as fallback
        % Photobleaching only decays. Without this the solve may answer with two
        % large cancelling amplitudes whose sum RISES, and such an F0 tracks slow
        % signal structure instead of the bleach. It cannot be applied to 'poly',
        % which is a parabola and turns over inside the recording either way.
        cfg.role_sep.bleach_monotonic = true;
        cfg.role_sep.bleach_min_tau_ratio = 3;      % Require tau2 >= 3 x tau1
        cfg.role_sep.bleach_max_tau_frac = 1;       % Require tau <= 1 x fit span
        % 'kept': fit F0 only on the artifact-clean chunks. 'full': fit on the
        % whole recording, which anchors F0 to an early steep bleach the
        % analysis discards - but only helps when that region really is bleach.
        % Check first: if the removed region sits BELOW the kept region, or
        % trends upward, 'full' drags F0 away from the analysed data.
        cfg.role_sep.bleach_fit_window = 'kept';    % 'kept' or 'full'
        cfg.role_sep.bleach_skip_initial_sec = 60;  % Skip the LED turn-on artifact
        % Motion band = everything faster than this. Must be WIDER than
        % cfg.smoothing_window (else the correction is smoothed away again) and
        % narrower than the scale where the two bleach rates diverge and
        % corr(465, 405) flips negative (~80 min in these recordings).
        cfg.role_sep.hp_window_sec = 2400;
        cfg.role_sep.motion_fit = 'ols';            % 'ols' (GuPPy) or 'robust'
        cfg.role_sep.motion_regression = true;
        cfg.role_sep.min_motion_slope = 0;          % Skip regression if slope <= this

    case 'isosbestic'
        cfg.photometry_target_fs = 1;
        cfg.smoothing_method = 'moving_average'; % 'gaussian', 'moving_average', or 'percentile'
        cfg.smoothing_window = 30;
        cfg.fit_opts = struct();
        cfg.fit_opts.iso_window = 121;
        cfg.fit_opts.real_window = 31;
        cfg.fit_opts.exclude_fast_points = true;
        cfg.fit_opts.fast_mad_thresh = 2.5;

    case 'wo_iso'
        cfg.photometry_target_fs = 10;
        cfg.smoothing_method = 'percentile'; % 'gaussian', 'moving_average', or 'percentile'
        cfg.smoothing_window = 75;
        cfg.poly_order = 2;

    otherwise
        error(['Unsupported cfg.analysis_mode "%s". ' ...
               'Use "role_separated", "isosbestic" or "wo_iso".'], cfg.analysis_mode);
end

results = fp_run_pipeline(cfg);

result_var_name = 'fiber_photometry_results';
if strcmpi(cfg.analysis_mode, 'wo_iso')
    result_var_name = 'fiber_photometry_wo_iso_results';
elseif strcmpi(cfg.analysis_mode, 'role_separated')
    result_var_name = 'fiber_photometry_role_sep_results';
end

assignin('base', result_var_name, results);
fprintf('Pipeline complete. Results saved to workspace variable: %s\n', result_var_name);

