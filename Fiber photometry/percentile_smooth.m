function smoothed_signal = percentile_smooth(signal, window, percentile_value)
% percentile_smooth - Percentile smoothing with reflect padding
%
% Inputs:
%   signal            - Input signal (vector)
%   window            - Smoothing window size (odd number recommended)
%   percentile_value  - Percentile (e.g., 75)
%
% Output:
%   smoothed_signal   - Smoothed signal using percentile method

    halfwin = floor(window / 2);
    n = length(signal);
    smoothed_signal = zeros(size(signal));

    for i = 1:n
        left = i - halfwin;
        right = i + halfwin;

        idx = left:right;
        % Reflect boundary
        idx(idx < 1) = 2 - idx(idx < 1);
        idx(idx > n) = 2*n - idx(idx > n) + 1;

        segment = signal(idx);
        smoothed_signal(i) = prctile(segment, percentile_value);
    end
end
