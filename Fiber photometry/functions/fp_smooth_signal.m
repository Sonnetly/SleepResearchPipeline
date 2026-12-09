function smoothed_signal = fp_smooth_signal(signal, smoothing_method, window_size)
%FP_SMOOTH_SIGNAL Apply supported smoothing methods to a photometry trace.

    if nargin < 2 || isempty(smoothing_method)
        smoothing_method = 'gaussian';
    end
    if nargin < 3 || isempty(window_size)
        window_size = 15;
    end

    signal = signal(:);
    window_size = max(3, round(window_size));

    switch lower(smoothing_method)
        case 'percentile'
            smoothed_signal = percentile_smooth(signal, window_size, 75);
        case {'moving', 'moving_average', 'movmean'}
            b = ones(window_size, 1) / window_size;
            if numel(signal) > 3 * window_size
                smoothed_signal = filtfilt(b, 1, signal);
            else
                smoothed_signal = smoothdata(signal, 'movmean', window_size);
            end
        otherwise
            smoothed_signal = smoothdata(signal, 'gaussian', window_size);
    end
end
