%% 1. Load files
path = 'C:\Users\User\OneDrive\2025\2510 GRAB-Ado positive control test';
rawfile = fullfile(path, 'nov-250924-2_export.edf'); %EDF
file_real = fullfile(path, 'nov_250924-2-signal_0000.csv'); % GRAB-Ado
info = edfinfo(rawfile);
[timetableData, annotations] = edfread(rawfile);

% 데이터 추출
eeg_temp = timetableData{:, 2}; 
if iscell(eeg_temp), eeg2_raw = cell2mat(eeg_temp); eeg2_raw = eeg2_raw(:); else, eeg2_raw = double(eeg_temp); end
emg_temp = timetableData{:, 3};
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
               'HalfPowerFrequency1',55,'HalfPowerFrequency2',65, ...
               'DesignMethod','butter','SampleRate',Fs);
eeg_notched = filtfilt(notch_design, eeg_res); % [수정] resampled 데이터 사용

% (2) Bandpass Filter (0.5 ~ 50Hz)
[b, a] = butter(4, [0.5 50] / (Fs/2), 'bandpass');
eeg_filtered = filtfilt(b, a, eeg_notched); % [수정] notched 데이터 사용

% (3) Unit Conversion (Volts -> uV)
%eeg_uV = eeg_filtered * 1e6; 

% (4) Spectrogram Calculation
window = 5 * Fs;        % 4초 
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
c.Label.String = 'Power (dB)';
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

%% 6. GRAB-Ado DF/F
% BEADS Algorithm for Baseline Correction & Denoising
% 1. Load files

real_data = readmatrix(file_real, 'NumHeaderLines', 1);
real_signal = real_data(:,1); % AIN02: 465nm
time_raw = real_data(:,2);        % 공통 시간축

% Calculate the sampling rate
fs_grab = 1 / mean(diff(time_raw));  
step = round(fs_grab); 
% anti-aliasing & downsampling to 1Hz
real_aa = lowpass(real_signal, 0.4, fs_grab); 
real_1Hz = real_aa(1:step:end); 
time_1Hz = time_raw(1:step:end); % [중요] 1Hz로 줄어든 실제 시간축

% 1. 데이터 준비 (BEADS는 열 벡터를 선호하므로 transpose 확인)
y = real_1Hz(:); 
pad_len = 1000; % 넉넉하게 1000포인트 패딩
y_pad = [flipud(y(1:pad_len)); y; flipud(y(end-pad_len+1:end))];

% 2. 파라미터 설정 (이 값을 튜닝하는 것이 핵심입니다)
% fc (Cut-off frequency): 베이스라인의 주파수 상한선. 
% 0.005 ~ 0.01 정도가 적당합니다. (fs=1Hz 기준)
% 값이 너무 크면 베이스라인이 피크까지 따라가버리고, 너무 작으면 베이스라인이 평평해집니다.
fc = 0.001;  

% d (Filter order): 보통 1 또는 2를 사용합니다. (1 추천)
d = 1;      

% r (Asymmetry ratio): 
% 양수 피크(Calcium transient)가 주된 신호이므로, 베이스라인이 신호보다 아래에 위치하도록 유도합니다.
% 보통 6 이상의 값을 씁니다. (Baseline이 신호 아래로 깔리게 함)
r = 8;     

% Lambda (Regularization parameters): 
% 값이 클수록 스무딩이 강하게 들어갑니다. 신호의 스케일에 따라 다르므로 
% 아래처럼 표준편차나 최댓값에 비례하게 설정하는 것이 좋습니다.
amp_scale = std(y, 'omitnan') * 0.1; % 신호의 크기 스케일
lam0 = 0.5 * amp_scale;  
lam1 = 0.5 * amp_scale;   
lam2 = 1 * amp_scale;   

% 3. BEADS 실행
% x: 보정된 신호 (Denoised & Baseline corrected Signal) -> 우리가 원하는 dF
% f: 추정된 베이스라인 (Estimated Baseline)
% cost: 비용 함수 (수렴 확인용, 보통 무시)
[x_pad, f_pad, ~] = beads(y_pad, d, fc, r, lam0, lam1, lam2);

x_restored = x_pad(pad_len+1 : end-pad_len);
f_restored = f_pad(pad_len+1 : end-pad_len);

cut_start_idx = 600; 
cut_end_idx = length(x_restored) - 100;

% 유효한 인덱스 범위 설정
valid_idx = cut_start_idx : cut_end_idx; 
y_final =y(valid_idx);
f_final = f_restored(valid_idx);
x_final = x_restored(valid_idx);
time_final = time_1Hz(valid_idx); 

%% 6. Calculate dF/F
% 베이스라인이 0에 너무 가까우면 dF/F가 폭발하므로 안전장치 추가 가능하나,
% BEADS가 잘 되면 f_final이 신호를 잘 따라x가므로 바로 계산
%dF_F = x_final ./ f_final_smooth;
dF_F_full = x_restored ./ f_restored; % 전체 길이 dF/F 먼저 계산
dF_F_final = dF_F_full(valid_idx);    % 그 다음 자르기

%% 7. z-score
dFF_z = (dF_F_final - mean(dF_F_final)) / std(dF_F_final);


%% 8. Visualization
ax4 = nexttile;
plot(time_final, dF_F_final, 'b');
yline(0, '--k');
title('Final dF/F (No U-shape)');
xlabel('Time (s)');

% [중요] 축 연동
linkaxes([ax1, ax2, ax3, ax4], 'x');
xlim([min(t) max(t)]);

figure;
plot(time_final, dF_F_final); xlabel('Time (sec)'); ylabel('z(\DeltaF/F_0)');
ylim([-5 5]);

figure;
subplot(2,1,1);
plot(time_final, y_final, 'k', 'LineWidth', 0.5); hold on;
plot(time_final, f_final, 'r', 'LineWidth', 2);
title('Corrected BEADS Baseline (Padding + Paper Parameters)');
legend('Raw', 'Baseline');

subplot(2,1,2);
plot(time_final, dF_F_final, 'b');
yline(0, '--k');
title('Final dF/F (No U-shape)');
xlabel('Time (s)');