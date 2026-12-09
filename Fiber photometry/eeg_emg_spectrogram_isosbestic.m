clear; clc; 

%% 1. Load files
path = 'C:\Users\User\OneDrive\2025\251209 tPBM_Ado';
rawfile = fullfile(path, 'Dec-250924-2.edf'); %EDF
file_real = fullfile(path, 'Dec-250924-2-tPBM_sig_0000.csv'); % GRAB-Ado
file_iso = fullfile(path, 'Dec-250924-2-tPBM_iso_0001.csv');
info = edfinfo(rawfile);
[timetableData, annotations] = edfread(rawfile);

% 데이터 추출
eeg_temp = timetableData{:, 1}; 
if iscell(eeg_temp), eeg2_raw = cell2mat(eeg_temp); eeg2_raw = eeg2_raw(:); else, eeg2_raw = double(eeg_temp); end
emg_temp = timetableData{:, 2};
if iscell(emg_temp), emg_raw = cell2mat(emg_temp); emg_raw = emg_raw(:); else, emg_raw = double(emg_temp); end

%% 2. 공통 전처리 (Resampling) - EEG/EMG 둘 다 적용
% Sampling Rate 재정의 (Duration 정보가 있으면 활용)

rec_dur = seconds(info.DataRecordDuration);
original_Fs = info.NumSamples(1) / rec_dur;

target_Fs = 400; % 목표 Hz

% [EEG Resampling]
if original_Fs > target_Fs
    [P, Q] = rat(target_Fs / original_Fs); 
    eeg_res = resample(eeg2_raw, P, Q);
    emg_res = resample(emg_raw, P, Q); % EMG도 같이 줄여야 시간축이 맞음
    Fs = target_Fs; 
else
    eeg_res = eeg2_raw;
    emg_res = emg_raw;
    Fs = original_Fs;
end

%% 3. EEG Processing & Spectrogram
% (1) Notch Filter (60Hz)
notch_design = designfilt('bandstopiir','FilterOrder',2, ...
               'HalfPowerFrequency1',59,'HalfPowerFrequency2',61, ...
               'DesignMethod','butter','SampleRate',Fs);
eeg_notched = filtfilt(notch_design, eeg_res); % [수정] resampled 데이터 사용

% (2) Bandpass Filter (0.5 ~ 50Hz)
[b, a] = butter(4, [0.5 50] / (Fs/2), 'bandpass');
eeg_filtered = filtfilt(b, a, eeg_notched); % [수정] notched 데이터 사용

% (3) Unit Conversion (Volts -> uV)
%eeg_uV = eeg_filtered * 1e6; 

% (4) Spectrogram Calculation
window = 8 * Fs;        % 4초 
noverlap = (window/2);      % 3초 Overlap (부드럽게)
nfft = 2048;            

% [중요 수정] eeg2_raw 대신 처리된 eeg_uV를 넣어야 함!
[s, f, t, p] = spectrogram(eeg_filtered, window, noverlap, nfft, Fs);

% --- Plotting ---
figure('Position', [100 100 1000 800]);
tlo = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel 1: EEG
ax1 = nexttile;
imagesc(t, f, 10*log10(p)); 
axis xy; 
ylim([0 30]); % 0~30Hz 확대
colormap(ax1, 'jet');
clim([0 40]); % 색상 범위 조절
c = colorbar;
%c.Label.String = 'Power (dB)';
ylabel('Frequency (Hz)');
%yline(4, 'b--', 'LineWidth', 2);
%yline(8, 'b--', 'LineWidth', 1);
title('EEG Spectrogram');
xticklabels({}); % 위쪽 그래프 x축 숫자 숨김

%% 4. EMG Processing & Plot
% (1) Notch Filter (60Hz) - 위에서 만든 d 재사용
emg_notched = filtfilt(notch_design, emg_res); 

% (2) EMG Filter (Bandpass 10 ~ 100Hz)
% [수정] EMG는 고주파를 봐야 하므로 50Hz cut은 너무 낮습니다. 100Hz까지 엽니다.
[b_emg, a_emg] = butter(4, [65 100] / (Fs/2), 'bandpass');
emg_filtered = filtfilt(b_emg, a_emg, emg_notched);

% (3) Time Vector 생성
time_vec = (0:length(emg_filtered)-1) / Fs;

% Panel 2: EMG
ax2 = nexttile;
plot(time_vec, emg_filtered, 'k', 'LineWidth', 0.1); 
ylabel('EMG Amplitude');
xlabel('Time (s)'); % 필요시 /3600 해서 시간 단위로
ylim([-500 500]); % 신호 크기에 따라 조절 필요


%% 5. Theta/Delta Ratio
% 주파수 인덱스 찾기
delta_idx = find(f >= 0.5 & f <= 4);
theta_idx = find(f >= 4 & f <= 8);

% 각 밴드의 Mean Power 계산 (시간축 t에 대해)
delta_power = mean(p(delta_idx, :), 1);
theta_power = mean(p(theta_idx, :), 1);

% Ratio 계산
td_ratio = theta_power ./ delta_power;

% Smoothing (선택사항, 노이즈를 줄이기 위해 moving average 적용)
td_ratio_smooth = smooth(td_ratio, 10); 

ax3 = nexttile;
plot(t, td_ratio_smooth, 'Color', [0.6 0.4 0.2], 'LineWidth', 1.5); % 갈색 계열
xlim([min(t) max(t)]);
yline(1, 'r--', 'LineWidth', 1.5);
ylabel('\theta / \delta Ratio');
xline(3600, '--k');
xline(7200, '--k');

%% 6. GRAB-Ado DF/F
% BEADS Algorithm for Baseline Correction & Denoising
% 1. Load files
iso_data = readmatrix(file_iso, 'NumHeaderLines', 1);
real_data = readmatrix(file_real, 'NumHeaderLines', 1);
iso_signal = iso_data(:,1);   % AIN01: 405nm
real_signal = real_data(:,1); % AIN02: 465nm
time_raw = real_data(:,2);        % 공통 시간축

% Calculate the sampling rate
fs_grab = 1 / mean(diff(time_raw));  
step = round(fs_grab); 
% anti-aliasing & downsampling to 1Hz
real_aa = lowpass(real_signal, 0.4, fs_grab); iso_aa = lowpass(iso_signal, 0.4, fs_grab); 
real_1Hz = real_aa(1:step:end); iso_1Hz = iso_aa(1:step:end); time_1Hz = time_raw(1:step:end);



% 1. 데이터 준비 (BEADS는 열 벡터를 선호하므로 transpose 확인)

window = 75;
percentile_value = 75;
smoothed_iso = percentile_smooth(iso_1Hz, window, percentile_value);
smoothed_real = percentile_smooth(real_1Hz, window, percentile_value);

mdl = fitlm(smoothed_iso, smoothed_real, 'RobustOpts','on'); % Huber
fitted_baseline = predict(mdl, smoothed_iso);
resid = smoothed_real - fitted_baseline; 
dF_F = resid ./ fitted_baseline;


%% 7. z-score
dFF_z = (dF_F - mean(dF_F)) / std(dF_F);


%% 8. Visualization
ax4 = nexttile;
plot(time_1Hz, dFF_z, 'b');
yline(0, '--k');
xlabel('Time (s)');
ylabel('z-score (dF/F)');
xline(3600, '--k');
xline(7200, '--k');

% [중요] 축 연동
linkaxes([ax1, ax2, ax3, ax4], 'x');
xlim([min(t) max(t)]);

figure;
plot(time_1Hz, dFF_z); xlabel('Time (sec)'); ylabel('z(\DeltaF/F_0)');
ylim([-5 5]);

figure;
subplot(2,1,1);
plot(time_1Hz, smoothed_real, 'k', 'LineWidth', 0.5); hold on;
plot(time_1Hz, fitted_baseline, 'r', 'LineWidth', 2);
title('Corrected BEADS Baseline (Padding + Paper Parameters)');
legend('Raw', 'Baseline');

subplot(2,1,2);
plot(time_1Hz, dF_F, 'b');
yline(0, '--k');
title('Final dF/F (No U-shape)');
xlabel('Time (s)');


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
