%% original code was made by CY
%% 1. Load files
path = 'C:\Users\User\OneDrive\2025\2510 GRAB-Ado positive control test';
file_real = fullfile(path, 'nov_250924-2-signal_0000.csv'); % calcium-sensitive (465nm)
real_data = readmatrix(file_real, 'NumHeaderLines', 1);
pad_len = 600; % 양옆에 200포인트 정도 붙임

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
%smoothed_real = percentile_smooth(real_signal, window, percentile_value);
smoothed_real = percentile_smooth(real_1Hz, window, percentile_value);

%% 3. Plot original and smoothed signals
figure;
subplot(2,1,1);
%plot(time, real_signal, 'k'); hold on;
%plot(time, smoothed_real, 'r', 'LineWidth', 1.5);
plot(time_1Hz, real_1Hz, 'k'); hold on;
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
%p = polyfit(time, smoothed_real, poly_order);
p = polyfit(time_1Hz, smoothed_real, poly_order);
%fitted_baseline = polyval(p, time);
fitted_baseline = polyval(p, time_1Hz);
resid = smoothed_real - fitted_baseline;
dF_F =  resid ./ fitted_baseline;

%fitCoeffs = polyfit(smoothed_iso, smoothed_real, 1);
%F0_corrected = fitCoeffs(1) * smoothed_iso + fitCoeffs(2);
%resid = smoothed_real - F0_corrected; 
%dF_F = resid ./ F0_corrected;

%% 5. Visualization
figure;
subplot(3,1,1);
%plot(time, smoothed_real, 'm');
plot(time_1Hz, smoothed_real, 'm');
legend('405nm (smoothed)', '465nm (smoothed)');
xlabel('Time (s)'); ylabel('Fluorescence');
title('Smoothed Signals');

subplot(3,1,2);
%plot(time, smoothed_real, 'm'); hold on;
%plot(time, fitted_baseline, 'k--');
plot(time_1Hz, smoothed_real, 'm'); hold on;
plot(time_1Hz, fitted_baseline, 'k--');
legend('465nm (smoothed)', 'Fitted baseline');
xlabel('Time (s)'); ylabel('Fluorescence');
title('Linear Baseline Fit');

subplot(3,1,3);
%plot(time, dF_F, 'r');
plot(time_1Hz, dF_F, 'r');
xlabel('Time (s)'); ylabel('\DeltaF/F');
title('\DeltaF/F (baseline-corrected)');
yline(0, '--k');

% 1. 데이터 준비 (BEADS는 열 벡터를 선호하므로 transpose 확인)
y = dF_F(:); 
y_pad = [flipud(y(1:pad_len)); y; flipud(y(end-pad_len+1:end))];

% 2. 파라미터 설정 (이 값을 튜닝하는 것이 핵심입니다)
% fc (Cut-off frequency): 베이스라인의 주파수 상한선. 
% 0.005 ~ 0.01 정도가 적당합니다. (fs=1Hz 기준)
% 값이 너무 크면 베이스라인이 피크까지 따라가버리고, 너무 작으면 베이스라인이 평평해집니다.
fc = 0.00035;  

% d (Filter order): 보통 1 또는 2를 사용합니다. (1 추천)
d = 1;      

% r (Asymmetry ratio): 
% 양수 피크(Calcium transient)가 주된 신호이므로, 베이스라인이 신호보다 아래에 위치하도록 유도합니다.
% 보통 6 이상의 값을 씁니다. (Baseline이 신호 아래로 깔리게 함)
r = 6;     

% Lambda (Regularization parameters): 
% 값이 클수록 스무딩이 강하게 들어갑니다. 신호의 스케일에 따라 다르므로 
% 아래처럼 표준편차나 최댓값에 비례하게 설정하는 것이 좋습니다.
amp_scale = std(y, 'omitnan') * 0.1; % 신호의 크기 스케일
lam0 = 1 * amp_scale;  
lam1 = 0.5 * amp_scale;   
lam2 = 1 * amp_scale;   

% 3. BEADS 실행
% x: 보정된 신호 (Denoised & Baseline corrected Signal) -> 우리가 원하는 dF
% f: 추정된 베이스라인 (Estimated Baseline)
% cost: 비용 함수 (수렴 확인용, 보통 무시)
%% 4. Run BEADS on Padded Data
[x_pad, f_pad, ~] = beads(y_pad, d, fc, r, lam0, lam1, lam2);

%% 5. Remove Padding & Crop Edges
% 패딩했던 부분 제거
x_restored = x_pad(pad_len+1 : end-pad_len);
f_restored = f_pad(pad_len+1 : end-pad_len);

% 논문처럼 앞부분 10분(600초) 혹은 U자가 심한 부분 제거
% 여기서는 예시로 앞뒤 100초만 자르겠습니다. (데이터 길이에 따라 조절)
valid_idx = 600 : (length(y)-600); 

y_final = y(valid_idx);
f_final = f_restored(valid_idx);
%f_final_smooth = movmean(f_final, 300);
x_final = x_restored(valid_idx);
%time_final = time(valid_idx);
time_final = time_1Hz(valid_idx);

%% 6. Calculate dF/F
% 베이스라인이 0에 너무 가까우면 dF/F가 폭발하므로 안전장치 추가 가능하나,
% BEADS가 잘 되면 f_final이 신호를 잘 따라가므로 바로 계산
%dF_F = x_final ./ f_final_smooth;
dF_F = x_final;


%% 6. z-score
dFF_z = (dF_F - mean(dF_F)) / std(dF_F);
figure;
plot(time_final, dFF_z); xlabel('Time (sec)'); ylabel('z(\DeltaF/F_0)');
ylim([-5 5]);


%% 7. Visualization
figure;
subplot(2,1,1);
plot(time_final, y_final, 'k', 'LineWidth', 0.5); hold on;
plot(time_final, f_final, 'r', 'LineWidth', 2); hold on;
plot(time_final, x_final, 'b', 'LineWidth', 2);
title('Corrected BEADS Baseline (Padding + Paper Parameters)');
legend('Raw', 'Baseline');

subplot(2,1,2);
plot(time_final, dF_F, 'b');
yline(0, '--k');
title('Final dF/F (No U-shape)');
xlabel('Time (s)');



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
%plot(time, smoothed_real, 'm');
plot(time_1Hz, smoothed_real, 'm');
legend('405nm (smoothed)', '465nm (smoothed)');
xlabel('Time (s)'); ylabel('Fluorescence');
title('Smoothed Signals');

subplot(3,1,2);
%plot(time, smoothed_real, 'm'); hold on;
%plot(time, fitted_baseline, 'k--');
plot(time_1Hz, smoothed_real, 'm'); hold on;
plot(time_1Hz, fitted_baseline, 'k--');
legend('465nm (smoothed)', 'Fitted baseline');
xlabel('Time (s)'); ylabel('Fluorescence');
title('Linear Baseline Fit');

subplot(3,1,3);
plot(time_final, dF_F, 'r');
xlabel('Time (s)'); ylabel('\DeltaF/F');
title('\DeltaF/F (baseline-corrected)');
yline(0, '--k');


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
