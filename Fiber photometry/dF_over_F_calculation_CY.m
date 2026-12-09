%% 1. Load files
path = 'C:\Users\User\OneDrive\2025\2510 GRAB-Ado positive control test';

file_iso = fullfile(path, 'nov_250924-2-isosbestic_0001.csv');  % isosbestic (405nm)
file_real = fullfile(path, 'nov_250924-2-signal_0000.csv'); % calcium-sensitive (465nm)

iso_data = readmatrix(file_iso, 'NumHeaderLines', 1);
real_data = readmatrix(file_real, 'NumHeaderLines', 1);

iso_signal = iso_data(:,1);   % AIN01: 405nm
real_signal = real_data(:,1); % AIN02: 465nm
time = real_data(:,2);        % 공통 시간축
%% 2. Apply percentile smoothing (with safety truncation)
min_len = min([length(iso_signal), length(real_signal), length(time)]);

iso_signal = iso_signal(1:min_len);
real_signal = real_signal(1:min_len);
time = time(1:min_len);

% Percentile smoothing
window = 75;
percentile_value = 75;

smoothed_iso = percentile_smooth(iso_signal, window, percentile_value);
smoothed_real = percentile_smooth(real_signal, window, percentile_value);
%% 3. Plot original and smoothed signals
figure;
subplot(2,1,1);
plot(time, iso_signal, 'k'); hold on;
plot(time, smoothed_iso, 'r', 'LineWidth', 1.5);
legend('405nm raw', '405nm smoothed');
xlabel('Time (s)');
ylabel('Fluorescence');
title('Isosbestic (405nm)');

subplot(2,1,2);
plot(time, real_signal, 'k'); hold on;
plot(time, smoothed_real, 'r', 'LineWidth', 1.5);
legend('465nm raw', '465nm smoothed');
xlabel('Time (s)');
ylabel('Fluorescence');
title('Calcium-sensitive (465nm)');

sgtitle('Percentile Smoothing (75-point, 75th percentile)');
%% 4. Compute dF/F using linear fit (from smoothed signals)
p = polyfit(smoothed_iso, smoothed_real, 1);  % 1차 다항식 (직선)
fitted_baseline = polyval(p, smoothed_iso);   % 405nm 기반으로 예측된 465nm baseline
dF_F = (smoothed_real - fitted_baseline) ./ fitted_baseline;
%% 5. Visualization
figure;
subplot(3,1,1);
plot(time, smoothed_iso, 'c'); hold on;
plot(time, smoothed_real, 'm');
legend('405nm (smoothed)', '465nm (smoothed)');
xlabel('Time (s)'); ylabel('Fluorescence');
title('Smoothed Signals');

subplot(3,1,2);
plot(time, smoothed_real, 'm'); hold on;
plot(time, fitted_baseline, 'k--');
legend('465nm (smoothed)', 'Fitted baseline from 405nm');
xlabel('Time (s)'); ylabel('Fluorescence');
title('Linear Baseline Fit');

subplot(3,1,3);
plot(time, dF_F, 'r');
xlabel('Time (s)'); ylabel('\DeltaF/F');
title('\DeltaF/F (baseline-corrected)');
yline(0, '--k');
