function result = fp_compute_dff_role_separated(iso_signal, real_signal, time_signal, bleach_model, smoothing_method, window_size, opts)
%FP_COMPUTE_DFF_ROLE_SEPARATED dF/F with bleach and motion handled separately.
%
%   F0 comes from a bleach model fit to the 465 trace itself. The isosbestic
%   channel is used ONLY as a fast motion regressor: it is high-pass filtered
%   and regressed onto the high-pass band of dF/F, so its own (differently
%   paced) photobleaching never enters the baseline.
%
%   Order matters. The motion regression runs on the FULL-BANDWIDTH resampled
%   traces, before the analysis smoothing. Smoothing first would remove the
%   very band the isosbestic is being used to explain, leaving the regression
%   to fit a narrow sliver of filter residue.

    if nargin < 5 || isempty(smoothing_method)
        smoothing_method = 'moving_average';
    end
    if nargin < 6 || isempty(window_size)
        window_size = 31;
    end
    if nargin < 7 || isempty(opts)
        opts = struct();
    end

    opts = local_defaults(opts);

    min_len = min([numel(iso_signal), numel(real_signal), numel(time_signal)]);
    iso_signal = iso_signal(1:min_len);
    real_signal = real_signal(1:min_len);
    time_signal = time_signal(1:min_len);

    iso_signal = iso_signal(:);
    real_signal = real_signal(:);
    time_signal = time_signal(:);

    % ---- F0 from the 465 bleach model ----
    fitted_baseline = fp_eval_bleach_model(bleach_model, time_signal);
    if any(fitted_baseline <= 0)
        error('Bleach baseline is not strictly positive over this chunk; cannot divide by it.');
    end

    dff_raw = (real_signal - fitted_baseline) ./ fitted_baseline;

    % ---- 405 as a motion regressor over the shared band only ----
    % The high-pass cutoff must sit ABOVE the analysis smoothing window,
    % otherwise everything the regression removes is smoothed away again and
    % the correction is a no-op. It must also sit BELOW the scale where the two
    % channels' photobleaching diverges and their correlation turns negative.
    hp_window = max(3, round(opts.hp_window));

    % movmean, not fp_smooth_signal: for a window this wide filtfilt would pad
    % by more than half the trace and the edges would dominate.
    iso_slow = movmean(iso_signal, hp_window, 'omitnan');
    dff_slow = movmean(dff_raw, hp_window, 'omitnan');

    % Relative units so the coefficient is dimensionless across sessions.
    iso_fast = (iso_signal - iso_slow(:)) ./ iso_slow(:);
    dff_fast = dff_raw - dff_slow(:);

    motion_applied = false;
    motion_slope = NaN;
    motion_r2 = NaN;
    motion_component = zeros(size(dff_raw));

    enough_points = numel(dff_fast) >= opts.min_points;
    usable_iso = std(iso_fast, 'omitnan') > 0 && all(isfinite(iso_fast));

    if opts.motion_regression && enough_points && usable_iso
        switch lower(opts.motion_fit)
            case 'ols'
                % GuPPy fits the control to the signal with a plain degree-1
                % least-squares fit.
                p = polyfit(iso_fast, dff_fast, 1);
                coeffs = [p(2); p(1)];
            case 'robust'
                coeffs = robustfit(iso_fast, dff_fast);
            otherwise
                error('Unsupported motion_fit "%s". Use "ols" or "robust".', opts.motion_fit);
        end

        motion_slope = coeffs(2);
        predicted_fast = coeffs(1) + coeffs(2) * iso_fast;
        ss_res = sum((dff_fast - predicted_fast).^2, 'omitnan');
        ss_tot = sum((dff_fast - mean(dff_fast, 'omitnan')).^2, 'omitnan');
        if ss_tot > 0
            motion_r2 = 1 - ss_res / ss_tot;
        end

        if motion_slope > opts.min_motion_slope
            % Slope only, no intercept: both bands are centred, so the
            % intercept would only shift dF/F.
            motion_component = motion_slope * iso_fast;
            motion_applied = true;
        else
            warning(['Fast-band 405 slope is %.3f (<= %.3f) — the isosbestic is not ' ...
                     'tracking motion here. Skipping motion regression for this chunk.'], ...
                     motion_slope, opts.min_motion_slope);
        end
    end

    dff_corrected = dff_raw - motion_component;

    % ---- analysis smoothing, applied last ----
    dff = fp_smooth_signal(dff_corrected, smoothing_method, window_size);
    smoothed_real = fp_smooth_signal(real_signal, smoothing_method, window_size);
    smoothed_iso = fp_smooth_signal(iso_signal, smoothing_method, window_size);

    result = struct();
    result.time_1hz = time_signal;
    result.raw_iso = iso_signal;
    result.raw_real = real_signal;
    result.smoothed_iso = smoothed_iso(:);
    result.smoothed_real = smoothed_real(:);
    result.fitted_baseline = fitted_baseline(:);
    result.iso_fast = iso_fast(:);
    result.dff_bleach_only = fp_smooth_signal(dff_raw, smoothing_method, window_size);
    result.motion_component = motion_component(:);
    result.resid = smoothed_real(:) - fitted_baseline(:);
    result.dff = dff(:);
    result.dff_percent = dff(:) * 100;
    result.motion_applied = motion_applied;
    result.motion_slope = motion_slope;
    result.motion_r2 = motion_r2;
    result.bleach_model = bleach_model;
    result.opts = opts;
end

function opts = local_defaults(opts)
    defaults = struct( ...
        'hp_window', 2400, ...
        'motion_fit', 'ols', ...
        'motion_regression', true, ...
        'min_motion_slope', 0, ...
        'min_points', 60);

    names = fieldnames(defaults);
    for i = 1:numel(names)
        if ~isfield(opts, names{i}) || isempty(opts.(names{i}))
            opts.(names{i}) = defaults.(names{i});
        end
    end
end
