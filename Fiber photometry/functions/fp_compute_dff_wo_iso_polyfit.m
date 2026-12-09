function result = fp_compute_dff_wo_iso_polyfit(real_1hz, time_1hz, smoothing_method, window_size, poly_order)
%FP_COMPUTE_DFF_WO_ISO_POLYFIT Compute 465-only dF/F using slow polynomial detrending.

    if nargin < 3 || isempty(smoothing_method)
        smoothing_method = 'percentile';
    end
    if nargin < 4 || isempty(window_size)
        window_size = 75;
    end
    if nargin < 5 || isempty(poly_order)
        poly_order = 2;
    end

    min_len = min(numel(real_1hz), numel(time_1hz));
    real_1hz = real_1hz(1:min_len);
    time_1hz = time_1hz(1:min_len);

    smoothed_real = fp_smooth_signal(real_1hz, smoothing_method, window_size);

    coeffs = polyfit(time_1hz, smoothed_real, poly_order);
    fitted_baseline = polyval(coeffs, time_1hz);
    resid = smoothed_real - fitted_baseline;
    dff = resid ./ fitted_baseline;
    dff_percent = dff * 100;
    dff_z = (dff - mean(dff, 'omitnan')) ./ std(dff, 'omitnan');

    result.time_1hz = time_1hz;
    result.smoothed_real = smoothed_real;
    result.poly_order = poly_order;
    result.poly_coeffs = coeffs;
    result.fitted_baseline = fitted_baseline;
    result.resid = resid;
    result.dff = dff;
    result.dff_percent = dff_percent;
    result.dff_z = dff_z;
end
