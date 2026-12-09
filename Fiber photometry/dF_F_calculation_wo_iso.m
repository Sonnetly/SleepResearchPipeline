%% original code was made by CY
%% 1. Load files
path = 'C:\Users\User\OneDrive\2025\251209 tPBM_Ado';

file_real = fullfile(path, 'Dec-250924-2-tPBM_sig_0000.csv'); % calcium-sensitive (465nm)

real_data = readmatrix(file_real, 'NumHeaderLines', 1);

real_signal = real_data(:,1); % AIN02: 465nm
time = real_data(:,2);        % 공통 시간축

%% 2. Denosing (Downsampling)

% Calculate the sampling rate
fs = 1 / mean(diff(time));  
step = round(fs);

% set the minimum length
min_len = min([length(real_signal), length(time)]);
real_signal = real_signal(1:min_len);
time = time(1:min_len);

% anti-aliasing & downsampling to 1Hz
real_aa = lowpass(real_signal, 0.4, fs); 
real_1Hz = real_aa(1:step:end); time_1Hz = time(1:step:end);

% 대안: 정확한 1초 bin 평균
% edges = t_1Hz(1):1:t_1Hz(end);
% F_1Hz = splitapply(@mean, F_raw, discretize(time, edges));
% t_1Hz = edges(1:end-1)+0.5;

% adjust background autofluorescence
% F_bg = 0; % background autofluorescence
% F_corr = F_1Hz - F_bg;

% percentile smoothing
window = 75;
percentile_value = 75;

smoothed_real = percentile_smooth(real_1Hz, window, percentile_value);

%% 3. Plot original and smoothed signals
figure;
subplot(2,1,2);
plot(time, real_signal, 'k'); hold on;
plot(time_1Hz, smoothed_real, 'r', 'LineWidth', 1.5);
legend('465nm raw', '465nm smoothed');
xlabel('Time (s)');
ylabel('Fluorescence');
title('Calcium-sensitive (465nm)');

sgtitle('Percentile Smoothing (75-point, 75th percentile)');

%% 4. Compute dF/F using linear fit (from smoothed signals)

% 465nm 신호 자체의 느린 변화(Trend)를 2차 또는 3차 다항식으로 피팅
% 보통 2차(quadratic)나 지수함수(exponential)를 많이 씁니다.
poly_order = 2; 
p = polyfit(time_1Hz, smoothed_real, poly_order);
fitted_baseline = polyval(p, time_1Hz);
resid = smoothed_real - fitted_baseline;
dF_F =  resid ./ fitted_baseline;

%fitCoeffs = polyfit(smoothed_iso, smoothed_real, 1);
%F0_corrected = fitCoeffs(1) * smoothed_iso + fitCoeffs(2);
%resid = smoothed_real - F0_corrected; 
%dF_F = resid ./ F0_corrected;


%% 4-1. Regression QC
%p = polyfit((1:numel(resid))', resid, 1);
%slope = p(1);
%[r, pval] = corr(smoothed_iso(:), resid(:), 'Type','Pearson');

%t = (1:numel(dF_F))'/60; % 분
%figure;
%subplot(3,1,1); plot(t, smoothed_real); hold on; plot(t, fitted_baseline); ylabel('465'); legend real fit
%subplot(3,1,2); plot(t, resid); ylabel('resid'); title(sprintf('slope=%.3g, r=%.2f (p=%.1g)', slope, r, pval))
%subplot(3,1,3); plot(t, dF_F); xlabel('Time (min)'); ylabel('dF/F')

%sgtitle('regression QC');

%% 5. Visualization
figure;
subplot(3,1,1);
plot(time_1Hz, smoothed_real, 'm');
legend('405nm (smoothed)', '465nm (smoothed)');
xlabel('Time (s)'); ylabel('Fluorescence');
title('Smoothed Signals');

subplot(3,1,2);
plot(time_1Hz, smoothed_real, 'm'); hold on;
plot(time_1Hz, fitted_baseline, 'k--');
legend('465nm (smoothed)', 'Fitted baseline');
xlabel('Time (s)'); ylabel('Fluorescence');
title('Linear Baseline Fit');

subplot(3,1,3);
plot(time_1Hz, dF_F, 'r');
xlabel('Time (s)'); ylabel('\DeltaF/F');
title('\DeltaF/F (baseline-corrected)');
yline(0, '--k');

%% 6. z-score
dFF_z = (dF_F - mean(dF_F)) / std(dF_F);
figure;
plot(time_1Hz, dFF_z); xlabel('Time (hour)'); ylabel('z(\DeltaF/F_0)');

%% define smoothed_signal function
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
