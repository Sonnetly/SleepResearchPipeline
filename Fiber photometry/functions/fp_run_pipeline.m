function results = fp_run_pipeline(cfg)
%FP_RUN_PIPELINE Run the configured fiber photometry analysis pipeline.

    arguments
        cfg struct
    end

    if ~isfield(cfg, 'analysis_mode') || isempty(cfg.analysis_mode)
        cfg.analysis_mode = 'isosbestic';
    end
    if ~isfield(cfg, 'eeg_channel') || isempty(cfg.eeg_channel)
        if isfield(cfg, 'eeg_col') && ~isempty(cfg.eeg_col)
            cfg.eeg_channel = cfg.eeg_col;
        else
            cfg.eeg_channel = 'EEG2';
        end
    end
    if ~isfield(cfg, 'emg_channel') || isempty(cfg.emg_channel)
        if isfield(cfg, 'emg_col') && ~isempty(cfg.emg_col)
            cfg.emg_channel = cfg.emg_col;
        else
            cfg.emg_channel = 2;
        end
    end

    if ~isfield(cfg, 'use_bout_filter') || isempty(cfg.use_bout_filter)
        cfg.use_bout_filter = false; % Preserve older callers that do not supply this setting.
    end
    if ~isfield(cfg, 'min_bout_sec') || isempty(cfg.min_bout_sec)
        cfg.min_bout_sec = 30;
    end
    bout_opts = struct('enabled', cfg.use_bout_filter, 'min_bout_sec', cfg.min_bout_sec);

    if isempty(cfg.photometry_start_clock)
        error('Set cfg.photometry_start_clock explicitly before running the pipeline.');
    end

    needs_iso = any(strcmpi(cfg.analysis_mode, {'isosbestic', 'role_separated'}));
    if needs_iso && (~isfield(cfg, 'file_iso') || isempty(cfg.file_iso))
        error('cfg.file_iso must be provided when cfg.analysis_mode is "%s".', cfg.analysis_mode);
    end
    if ~isfield(cfg, 'artifact') || isempty(cfg.artifact)
        cfg.artifact = struct();
    end
    cfg.artifact = local_normalize_artifact_cfg(cfg.artifact, cfg.photometry_start_clock);

    if ~isfield(cfg, 'spike') || isempty(cfg.spike)
        cfg.spike = struct();
    end
    if ~isfield(cfg, 'role_sep') || isempty(cfg.role_sep)
        cfg.role_sep = struct();
    end
    cfg.role_sep = local_normalize_role_sep_cfg(cfg.role_sep);
    if ~isfield(cfg, 'qc') || isempty(cfg.qc)
        cfg.qc = struct();
    end
    cfg.qc = local_normalize_qc_cfg(cfg.qc);
    cfg.zscore_baseline_sec = local_resolve_z_baseline(cfg, cfg.photometry_start_clock);

    [scores, score_timing] = fp_load_sleep_scores(cfg.score_file, cfg.score_range);
    % Validate bout settings before loading/processing the larger recordings.
    fp_classify_bouts(scores, cfg.epoch_len_sec, cfg.use_bout_filter, cfg.min_bout_sec);
    edf_data = fp_load_edf_eeg_emg(cfg.rawfile, cfg.eeg_channel, cfg.emg_channel, cfg.target_fs);

    if ~isfield(cfg, 'score_start_clock'), cfg.score_start_clock = []; end
    score_timing = fp_align_sleep_scores(score_timing, edf_data.info, ...
        cfg.epoch_len_sec, numel(scores), cfg.score_start_clock);
    edf_end_sec = min(numel(edf_data.eeg_res), numel(edf_data.emg_res)) / edf_data.fs;
    if score_timing.end_sec <= 0 || score_timing.time_sec(1) >= edf_end_sec
        error('fp:NoScoreOverlap', 'Score dates/times do not overlap this EDF recording.');
    end
    % Preserve EDF zero and full bouts. Assign labels by time, not array
    % length; unscored time is excluded from state summaries.

    eeg_features = fp_compute_eeg_emg_features(edf_data.eeg_res, edf_data.emg_res, edf_data.fs);

    switch lower(cfg.analysis_mode)
        case 'isosbestic'
            photometry = fp_load_photometry_csv(cfg.file_real, cfg.file_iso);
            real_rs = fp_resample_photometry(photometry.real_signal, photometry.time_raw, cfg.photometry_target_fs);
            iso_rs = fp_resample_photometry(photometry.iso_signal, photometry.time_raw, cfg.photometry_target_fs);
            artifact_info = fp_build_artifact_chunks(real_rs.time_resampled, cfg.artifact);

            dff_result = fp_compute_dff_isosbestic_chunked( ...
                iso_rs.signal_resampled, ...
                real_rs.signal_resampled, ...
                real_rs.time_resampled, ...
                cfg.smoothing_method, ...
                cfg.smoothing_window, ...
                cfg.fit_opts, ...
                artifact_info.chunks);

            analysis_signal_label = '465';
            spike_info = struct('enabled', false, 'n_removed', 0);

        case 'role_separated'
            photometry = fp_load_photometry_csv(cfg.file_real, cfg.file_iso);
            [photometry, spike_info] = fp_remove_dropout_spikes(photometry, cfg.spike);

            real_rs = fp_resample_photometry(photometry.real_signal, photometry.time_raw, cfg.photometry_target_fs);
            iso_rs = fp_resample_photometry(photometry.iso_signal, photometry.time_raw, cfg.photometry_target_fs);
            artifact_info = fp_build_artifact_chunks(real_rs.time_resampled, cfg.artifact);

            % Which samples the bleach curve is fit on. 'full' uses the whole
            % recording, so an early steep bleach that the analysis window
            % discards still anchors F0 and a slow biological change cannot be
            % absorbed into it. That only holds when the discarded region IS
            % early bleach: where it is a startup ramp, or anything else that
            % rises, feeding it to a decay model drags F0 off the data that is
            % actually analysed. 'kept' fits on the artifact-clean chunks alone.
            bleach_rel_time = real_rs.time_resampled - real_rs.time_resampled(1);
            bleach_mask = bleach_rel_time >= cfg.role_sep.bleach_skip_initial_sec;
            switch lower(cfg.role_sep.bleach_fit_window)
                case 'kept'
                    bleach_mask = bleach_mask & artifact_info.keep_mask(:);
                case 'full'
                    % leave the mask as is
                otherwise
                    error(['Unsupported cfg.role_sep.bleach_fit_window "%s". ' ...
                           'Use "kept" or "full".'], cfg.role_sep.bleach_fit_window);
            end
            bleach_trace = fp_smooth_signal(real_rs.signal_resampled, cfg.smoothing_method, cfg.smoothing_window);
            bleach_model = fp_fit_bleach_model(real_rs.time_resampled, bleach_trace, ...
                struct('model_type', cfg.role_sep.bleach_model, ...
                       'poly_order', cfg.role_sep.bleach_poly_order, ...
                       'monotonic', cfg.role_sep.bleach_monotonic, ...
                       'min_tau_ratio', cfg.role_sep.bleach_min_tau_ratio, ...
                       'max_tau_frac', cfg.role_sep.bleach_max_tau_frac, ...
                       'fit_mask', bleach_mask));
            bleach_model.fit_window = lower(cfg.role_sep.bleach_fit_window);

            hp_window_samples = max(3, round(cfg.role_sep.hp_window_sec * real_rs.fs_resampled));
            dff_result = fp_compute_dff_role_separated_chunked( ...
                iso_rs.signal_resampled, ...
                real_rs.signal_resampled, ...
                real_rs.time_resampled, ...
                bleach_model, ...
                cfg.smoothing_method, ...
                cfg.smoothing_window, ...
                struct('hp_window', hp_window_samples, ...
                       'motion_fit', cfg.role_sep.motion_fit, ...
                       'motion_regression', cfg.role_sep.motion_regression, ...
                       'min_motion_slope', cfg.role_sep.min_motion_slope), ...
                artifact_info.chunks, ...
                local_absolute_z_window(cfg.zscore_baseline_sec, real_rs.time_resampled));

            analysis_signal_label = '465 (bleach-corrected)';

        case 'wo_iso'
            photometry = fp_load_photometry_csv(cfg.file_real);
            real_rs = fp_resample_photometry(photometry.real_signal, photometry.time_raw, cfg.photometry_target_fs);
            iso_rs = struct();
            artifact_info = fp_build_artifact_chunks(real_rs.time_resampled, cfg.artifact);

            dff_result = fp_compute_dff_wo_iso_chunked( ...
                real_rs.signal_resampled, ...
                real_rs.time_resampled, ...
                cfg.smoothing_method, ...
                cfg.smoothing_window, ...
                cfg.poly_order, ...
                artifact_info.chunks);

            analysis_signal_label = '465-only';
            spike_info = struct('enabled', false, 'n_removed', 0);

        otherwise
            error(['Unsupported cfg.analysis_mode "%s". ' ...
                   'Use "isosbestic", "role_separated" or "wo_iso".'], cfg.analysis_mode);
    end

    alignment = fp_compute_photometry_alignment_offset(edf_data.info, cfg.photometry_start_clock);
    dff_result = fp_trim_photometry_to_edf_window( ...
        dff_result, ...
        alignment.offset_sec, ...
        max(eeg_features.t_signal));

    pbm_events = fp_resolve_event_times(alignment.edf_start_clock, cfg.pbm);
    timing_report = fp_debug_timing_report(cfg, alignment, pbm_events, score_timing);
    transition_results = fp_analyze_transitions( ...
        scores, ...
        cfg.epoch_len_sec, ...
        dff_result.time_aligned, ...
        dff_result.dff_percent, ...
        cfg.transition_window_sec, ...
        '\DeltaF/F (%)', ...
        struct('enabled', false), bout_opts, score_timing.time_sec);
    transition_results_z = fp_analyze_transitions( ...
        scores, ...
        cfg.epoch_len_sec, ...
        dff_result.time_aligned, ...
        dff_result.dff_z, ...
        cfg.transition_window_sec, ...
        'z(dF/F)', ...
        struct('enabled', false), bout_opts, score_timing.time_sec);

    % Signal QC, computed from the raw traces with no bleach model and no
    % isosbestic regression. It answers "is there a signal here at all",
    % which has to be settled before any manipulation effect is read.
    if cfg.qc.enabled
        qc = fp_compute_qc_metrics(dff_result, transition_results, real_rs, iso_rs, cfg.qc);
    else
        qc = struct('available', false, 'note', 'cfg.qc.enabled is false.');
    end

    [~, edf_name, edf_ext] = fileparts(cfg.rawfile);
    results = struct();
    cfg.min_bout_epochs = transition_results.bout_filter.min_epochs;
    cfg.effective_min_bout_sec = transition_results.bout_filter.effective_min_bout_sec;
    results.config = cfg;
    results.edf_name = [edf_name edf_ext];
    results.analysis_mode = cfg.analysis_mode;
    results.analysis_signal_label = analysis_signal_label;
    results.scores = scores;
    results.score_timing = score_timing;
    results.edf_data = edf_data;
    results.eeg_features = eeg_features;
    results.photometry = photometry;
    results.real_rs = real_rs;
    results.iso_rs = iso_rs;
    results.artifact_info = artifact_info;
    results.spike_info = spike_info;
    results.dff_result = dff_result;
    results.alignment = alignment;
    results.pbm_events = pbm_events;
    results.timing_report = timing_report;
    results.transition_results = transition_results;
    results.transition_results_z = transition_results_z;
    results.qc = qc;
    results.dashboard_figure = fp_plot_analysis_dashboard(results);

    fprintf('EDF file: %s\n', results.edf_name);
    fprintf('EEG channel: %s\n', edf_data.eeg_label);
    fprintf('EMG channel: %s\n', edf_data.emg_label);
    fprintf('Photometry mode: %s\n', cfg.analysis_mode);
    fprintf('%s\n', transition_results.bout_filter.label);
    fprintf('%s\n', transition_results.state_summary_label);
    fprintf('Photometry resampled to %.2f Hz\n', real_rs.fs_resampled);
    fprintf('Artifact-clean chunks kept: %d\n', numel(artifact_info.chunks));
    fprintf('EDF minus photometry start offset: %.1f sec\n', alignment.offset_sec);

    if strcmpi(cfg.analysis_mode, 'role_separated')
        if spike_info.n_removed > 0
            fprintf('Dropout samples repaired: %d flagged -> %d after padding (%.3f%% of raw)\n', ...
                spike_info.n_seed, spike_info.n_removed, 100 * spike_info.fraction_removed);
        else
            fprintf('Dropout samples repaired: none\n');
        end

        if strcmp(dff_result.bleach_model.type, 'poly')
            fprintf('Bleach model: poly order %d (F0 %.4f - %.4f V)\n', ...
                dff_result.bleach_model.poly_order, ...
                dff_result.bleach_model.predicted_range(1), dff_result.bleach_model.predicted_range(2));
        elseif dff_result.bleach_model.n_active_terms == 0
            % The taus are still in the struct but weight nothing, so printing
            % them would invite reading a decay that the fit did not keep.
            fprintf('Bleach model: %s, no decaying term kept - F0 is flat at %.4f V\n', ...
                dff_result.bleach_model.type, dff_result.bleach_model.predicted_range(1));
        else
            fprintf('Bleach model: %s, tau = %s sec (F0 %.4f - %.4f V)\n', ...
                dff_result.bleach_model.type, ...
                strjoin(compose('%.0f', sort(dff_result.bleach_model.taus)), ' / '), ...
                dff_result.bleach_model.predicted_range(1), dff_result.bleach_model.predicted_range(2));
        end

        if dff_result.bleach_model.monotonic
            monotonic_label = 'ON';
        else
            monotonic_label = 'OFF';
        end
        fprintf('Bleach baseline: fit on %s samples (%d of %d), monotonic %s, F0 rises %.2f%% of F0 before falling\n', ...
            dff_result.bleach_model.fit_window, dff_result.bleach_model.n_fit, ...
            numel(artifact_info.keep_mask), monotonic_label, ...
            dff_result.bleach_model.monotonic_violation);

        for c = 1:numel(dff_result.motion_slope)
            if dff_result.motion_applied(c)
                fprintf('Chunk %d motion regression: slope %+.3f, R2 %.3f (applied)\n', ...
                    c, dff_result.motion_slope(c), dff_result.motion_r2(c));
            else
                fprintf('Chunk %d motion regression: slope %+.3f (SKIPPED)\n', ...
                    c, dff_result.motion_slope(c));
            end
        end

        fprintf('z-score reference: %s\n', dff_result.z_reference);
    end

    local_print_qc(qc);
end

function local_print_qc(qc)
    if ~isfield(qc, 'available') || ~qc.available
        if isfield(qc, 'note')
            fprintf('\nSignal QC: %s\n', qc.note);
        end
        return;
    end

    fprintf('\n--- SIGNAL QC (model-free: no bleach model, no isosbestic regression) ---\n');
    fprintf('Raw 465 level %.4f V, 1 s noise %.3f%% of level\n', qc.level_V, qc.noise_pct);
    fprintf('Bleach over the full recording: 465 %.1f%%, 405 %.1f%% | over the analysis window: %.1f%%\n', ...
        qc.bleach_465_pct, qc.bleach_405_pct, qc.bleach_analysis_pct);
    fprintf('POSITIVE CONTROL  Wake-NREM on %d min detrended 465: %+.2f%% (p = %.1e, %d/%d s W/N)\n', ...
        round(qc.detrend_sec / 60), qc.contrast_465, qc.p_contrast, qc.n_wake_sec, qc.n_nrem_sec);
    if qc.has_iso
        fprintf('SPECIFICITY       same on 405: %+.2f%% -> ratio %.1f (need >= %.1f)\n', ...
            qc.contrast_405, qc.contrast_ratio, qc.criteria.min_contrast_ratio);
        fprintf('CHANNEL OVERLAP   corr(detrended 465, 405) = %.2f (need < %.2f)\n', ...
            qc.channel_corr, qc.criteria.max_channel_corr);
    end
    if ~isempty(qc.segment_contrast_465)
        fprintf('Contrast per segment:');
        for s = 1:numel(qc.segment_contrast_465)
            fprintf('  %s %+.2f%%', qc.segment_names{s}, qc.segment_contrast_465(s));
        end
        fprintf('\n');
    end

    if qc.pass
        fprintf('QC VERDICT: PASS - the 465 channel carries a state signal above the isosbestic artifact.\n');
    else
        fprintf('QC VERDICT: FAIL - do not read a manipulation effect from this recording.\n');
        for i = 1:numel(qc.flags)
            fprintf('  - %s\n', qc.flags{i});
        end
    end
end

function role_sep = local_normalize_role_sep_cfg(role_sep)
    defaults = struct( ...
        'bleach_model', 'biexp', ...
        'bleach_poly_order', 2, ...
        'bleach_monotonic', true, ...
        'bleach_min_tau_ratio', 3, ...
        'bleach_max_tau_frac', 1, ...
        'bleach_fit_window', 'kept', ...
        'bleach_skip_initial_sec', 60, ...
        'hp_window_sec', 2400, ...
        'motion_fit', 'ols', ...
        'motion_regression', true, ...
        'min_motion_slope', 0);

    names = fieldnames(defaults);
    for i = 1:numel(names)
        if ~isfield(role_sep, names{i}) || isempty(role_sep.(names{i}))
            role_sep.(names{i}) = defaults.(names{i});
        end
    end
end

function qc_cfg = local_normalize_qc_cfg(qc_cfg)
    defaults = struct( ...
        'enabled', true, ...
        'detrend_sec', 1800, ...
        'min_contrast_pct', 1.5, ...
        'min_contrast_ratio', 3, ...
        'max_channel_corr', 0.9);

    names = fieldnames(defaults);
    for i = 1:numel(names)
        if ~isfield(qc_cfg, names{i}) || isempty(qc_cfg.(names{i}))
            qc_cfg.(names{i}) = defaults.(names{i});
        end
    end
end

function z_baseline_sec = local_resolve_z_baseline(cfg, photometry_start_clock)
    z_baseline_sec = [];

    if isfield(cfg, 'zscore_baseline_sec') && ~isempty(cfg.zscore_baseline_sec)
        z_baseline_sec = cfg.zscore_baseline_sec(:)';
        return;
    end

    if ~isfield(cfg, 'zscore_baseline_clock') || isempty(cfg.zscore_baseline_clock)
        return;
    end

    bounds = cfg.zscore_baseline_clock;
    if numel(bounds) ~= 2
        error('cfg.zscore_baseline_clock must hold exactly two clock times.');
    end

    z_baseline_sec = [seconds(local_to_duration(bounds(1)) - photometry_start_clock), ...
                      seconds(local_to_duration(bounds(2)) - photometry_start_clock)];
end

function window_abs = local_absolute_z_window(z_baseline_sec, time_resampled)
    if isempty(z_baseline_sec)
        window_abs = [];
        return;
    end

    window_abs = time_resampled(1) + z_baseline_sec;
end

function artifact_cfg = local_normalize_artifact_cfg(artifact_cfg, photometry_start_clock)
    if ~isfield(artifact_cfg, 'remove_before_clock')
        artifact_cfg.remove_before_clock = [];
    end
    if ~isfield(artifact_cfg, 'remove_before_sec')
        artifact_cfg.remove_before_sec = [];
    end

    if ~isempty(artifact_cfg.remove_before_clock)
        cutoff_clock = local_to_duration(artifact_cfg.remove_before_clock);
        artifact_cfg.remove_before_sec = max(0, seconds(cutoff_clock - photometry_start_clock));
    end
end

function out = local_to_duration(value)
    if isduration(value)
        out = value;
        return;
    end

    if isdatetime(value)
        out = timeofday(value);
        return;
    end

    if isstring(value) || ischar(value)
        out = duration(char(string(value)), 'InputFormat', 'hh:mm:ss');
        return;
    end

    error('Unsupported artifact clock type: %s', class(value));
end

