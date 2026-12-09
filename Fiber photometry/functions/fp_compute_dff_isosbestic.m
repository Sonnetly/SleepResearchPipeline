function result = fp_compute_dff_isosbestic(iso_signal, real_signal, time_signal, smoothing_method, window_size, fit_opts)
%FP_COMPUTE_DFF_ISOSBESTIC Compute dF/F from 405/465 channels.

    if nargin < 4 || isempty(smoothing_method)
        smoothing_method = 'gaussian';
    end
    if nargin < 5 || isempty(window_size)
        window_size = 15;
    end
    if nargin < 6 || isempty(fit_opts)
        fit_opts = struct();
    end

    if ~isfield(fit_opts, 'iso_window') || isempty(fit_opts.iso_window)
        fit_opts.iso_window = max(window_size, 61);
    end
    if ~isfield(fit_opts, 'real_window') || isempty(fit_opts.real_window)
        fit_opts.real_window = 11;
    end
    if ~isfield(fit_opts, 'exclude_fast_points') || isempty(fit_opts.exclude_fast_points)
        fit_opts.exclude_fast_points = true;
    end
    if ~isfield(fit_opts, 'fast_mad_thresh') || isempty(fit_opts.fast_mad_thresh)
        fit_opts.fast_mad_thresh = 3;
    end

    min_len = min([numel(iso_signal), numel(real_signal), numel(time_signal)]);
    iso_signal = iso_signal(1:min_len);
    real_signal = real_signal(1:min_len);
    time_signal = time_signal(1:min_len);

    % Apply only mild smoothing to the 465 trace after resampling.
    smoothed_iso = fp_smooth_signal(iso_signal, smoothing_method, window_size);
    smoothed_real = fp_smooth_signal(real_signal, smoothing_method, fit_opts.real_window);

    % Use a much slower iso trace only for motion-fit estimation.
    fit_iso = fp_smooth_signal(iso_signal, smoothing_method, fit_opts.iso_window);
    fit_mask = true(size(fit_iso(:)));

    if fit_opts.exclude_fast_points
        iso_diff = [0; abs(diff(fit_iso(:)))];
        iso_thresh = median(iso_diff, 'omitnan') + fit_opts.fast_mad_thresh * mad(iso_diff, 1);
        fit_mask = iso_diff <= iso_thresh;
    end

    if nnz(fit_mask) < 20
        warning('Too few points remained after fit masking. Falling back to all points for regression.');
        fit_mask = true(size(fit_mask));
    end

    x_fit = fit_iso(:);
    y_fit = smoothed_real(:);

    lastwarn('');
    mdl = fitlm(x_fit(fit_mask), y_fit(fit_mask), 'RobustOpts', 'on');
    [warn_msg, ~] = lastwarn;
    fit_method = 'robust';

    if ~isempty(warn_msg) && (contains(warn_msg, '諛섎났 ?쒕룄???꾨떖') || contains(lower(warn_msg), 'iteration limit'))
        warning('Robust fit did not converge cleanly. Falling back to ordinary linear fit.');
        mdl = fitlm(x_fit(fit_mask), y_fit(fit_mask));
        fit_method = 'ordinary';
    end

    fitted_baseline = predict(mdl, x_fit);
    resid = smoothed_real(:) - fitted_baseline;
    dff = resid ./ fitted_baseline;
    dff_percent = dff * 100;
    dff_z = (dff - mean(dff, 'omitnan')) ./ std(dff, 'omitnan');

    result.time_1hz = time_signal(:);
    result.raw_iso = iso_signal(:);
    result.raw_real = real_signal(:);
    result.smoothed_iso = smoothed_iso(:);
    result.smoothed_real = smoothed_real(:);
    result.fit_iso = fit_iso(:);
    result.fit_real = y_fit(:);
    result.fit_mask = fit_mask(:);
    result.fit_opts = fit_opts;
    result.model = mdl;
    result.fit_method = fit_method;
    result.fitted_baseline = fitted_baseline(:);
    result.resid = resid(:);
    result.dff = dff(:);
    result.dff_percent = dff_percent(:);
    result.dff_z = dff_z(:);
end
