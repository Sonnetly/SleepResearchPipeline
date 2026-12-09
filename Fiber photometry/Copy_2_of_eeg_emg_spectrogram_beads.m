 clear; clc; 

%% 1. Load files
% 경로 및 파일명 설정
base_path = 'C:\Users\User\OneDrive\2025\251209 tPBM_Ado';
rawfile = fullfile(base_path, 'Dec-250924-2.edf');       % EDF
file_real = fullfile(base_path, 'Dec-250924-2-tPBM_sig_0000.csv'); % GRAB Sig
file_iso = fullfile(base_path, 'Dec-250924-2-tPBM_iso_0001.csv');  % GRAB Iso (참고용, BEADS에는 사용 안함)
% Scoring 파일
score_file = fullfile(base_path, 'dec-250924-2_Export_scores.xlsx'); 

% 1-1. Load Signal (EDF)
info = edfinfo(rawfile);
[timetableData, annotations] = edfread(rawfile);

eeg_temp = timetableData{:, 1}; 
if iscell(eeg_temp), eeg2_raw = cell2mat(eeg_temp); eeg2_raw = eeg2_raw(:); else, eeg2_raw = double(eeg_temp); end
emg_temp = timetableData{:, 2};
if iscell(emg_temp), emg_raw = cell2mat(emg_temp); emg_raw = emg_raw(:); else, emg_raw = double(emg_temp); end

% 1-2. Load Scoring (XLSX)
fprintf('Loading Scoring file...\n');
try
    T_scores = readtable(score_file, 'Range', 'E12'); 
    scores = table2array(T_scores(:, 1));
catch
    warning('Range read failed. Checking alternative format.');
    if exist(score_file, 'file')
        T_all = readtable(score_file);
        if width(T_all) >= 5
            scores = table2array(T_all(:, 5)); 
            scores = scores(12:end); 
        else
            scores = table2array(T_all(:, 1)); 
        end
    else
        warning('Scoring file not found. Creating dummy scores.');
        scores = ones(floor(seconds(info.DataRecordDuration)/10), 1); 
    end
end

% Data Cleaning
if ~isa(scores, 'double')
    if iscell(scores)
        if ischar(scores{1}) || isstring(scores{1})
            scores = str2double(scores);
        else
            scores = cell2mat(scores);
        end
    elseif isstring(scores)
        scores = str2double(scores);
    end
end
scores = round(scores); 
scores(isnan(scores)) = 0;

%% 2. 공통 전처리 (Resampling)
rec_dur = seconds(info.DataRecordDuration);
original_Fs = info.NumSamples(1) / rec_dur;
target_Fs = 400; 

% [EEG Resampling]
if original_Fs > target_Fs
    [P, Q] = rat(target_Fs / original_Fs); 
    eeg_res = resample(eeg2_raw, P, Q);
    emg_res = resample(emg_raw, P, Q);
    Fs = target_Fs; 
else
    eeg_res = eeg2_raw;
    emg_res = emg_raw;
    Fs = original_Fs;
end

%% 3. Synchronization (Signal vs Scores)
epoch_len_sec = 10;
num_epochs_signal = floor(length(eeg_res) / (Fs * epoch_len_sec));
num_epochs_scores = length(scores);
num_epochs = min(num_epochs_signal, num_epochs_scores);

% Truncate
eeg_res = eeg_res(1 : num_epochs * Fs * epoch_len_sec);
emg_res = emg_res(1 : num_epochs * Fs * epoch_len_sec);
scores = scores(1 : num_epochs);

% Time Vectors
t_hypno = (0:num_epochs-1) * epoch_len_sec; 
t_signal = (0:length(eeg_res)-1) / Fs;      

%% 4. EEG Processing & Spectrogram
% Notch
notch_design = designfilt('bandstopiir','FilterOrder',2, ...
               'HalfPowerFrequency1',59,'HalfPowerFrequency2',61, ...
               'DesignMethod','butter','SampleRate',Fs);
eeg_notched = filtfilt(notch_design, eeg_res);

% Bandpass
[b, a] = butter(4, [0.5 50] / (Fs/2), 'bandpass');
eeg_filtered = filtfilt(b, a, eeg_notched);

% Spectrogram
window = 8 * Fs;        
noverlap = (window/2);      
nfft = 2048;            
[s, f, t_spec, p] = spectrogram(eeg_filtered, window, noverlap, nfft, Fs);

%% 5. EMG Processing
emg_notched = filtfilt(notch_design, emg_res); 
[b_emg, a_emg] = butter(4, [65 100] / (Fs/2), 'bandpass');
emg_filtered = filtfilt(b_emg, a_emg, emg_notched);

%% 6. Theta/Delta Ratio
delta_idx = find(f >= 0.5 & f <= 4);
theta_idx = find(f >= 4 & f <= 8);

delta_power = mean(p(delta_idx, :), 1);
theta_power = mean(p(theta_idx, :), 1);

td_ratio = theta_power ./ delta_power;
td_ratio_smooth = smooth(td_ratio, 10); 

%% 7. GRAB-Ado DF/F Processing (BEADS - No Padding, Truncation Only)
% Load files
real_data = readmatrix(file_real, 'NumHeaderLines', 1);
real_signal = real_data(:,1); 
time_raw = real_data(:,2);

% Preprocessing
fs_grab = 1 / mean(diff(time_raw));  
step = round(fs_grab); % to 1Hz
real_aa = lowpass(real_signal, 0.4, fs_grab); 
real_1Hz = real_aa(1:step:end); 
time_1Hz = time_raw(1:step:end);

% --- BEADS Algorithm (Without Padding) ---
y = real_1Hz(:);

% Parameters
fc = 0.001;  % Cut-off frequency
d = 1;       % Filter order
r = 8;       % Asymmetry ratio
amp_scale = std(y, 'omitnan') * 0.1;
lam0 = 0.5 * amp_scale;
lam1 = 0.5 * amp_scale;
lam2 = 1 * amp_scale;

% Run BEADS directly on y
% (beads 함수가 경로에 있어야 합니다)
[x, f_base, ~] = beads(y, d, fc, r, lam0, lam1, lam2);

% --- Truncation (불안정 구간 제거) ---
cut_start_idx = 600; 
cut_end_idx = length(x) - 100;
valid_idx = cut_start_idx : cut_end_idx; 

% Finalize vectors
time_final = time_1Hz(valid_idx);
x_final = x(valid_idx);
f_final = f_base(valid_idx);

% dF/F Calculation
dF_F = x_final ./ f_final;

% z-score
dFF_z = (dF_F - mean(dF_F)) / std(dF_F);

%% 8. Visualization (Integrated)
figure('Position', [50 50 1000 1000], 'Color', 'w');
tlo = tiledlayout(5, 1, 'TileSpacing', 'compact', 'Padding', 'compact'); 

% --- Color Codes ---
color_wake = [1, 0.85, 0.85]; 
color_nrem = [0.85, 0.85, 1]; 
color_rem  = [0.85, 1, 0.85]; 

changes = find(diff(scores) ~= 0);
starts = [1; changes + 1];
ends = [changes; length(scores)];
states = scores(starts);

% --- Panel 1: Hypnogram ---
ax1 = nexttile;
hold on;
y_min_hyp = 0.5; y_max_hyp = 3.5;
for i = 1:length(starts)
    current_state = states(i);
    t_start = t_hypno(starts(i));
    t_end = t_hypno(ends(i)) + epoch_len_sec;
    switch current_state
        case 1, bg_color = color_wake;
        case 2, bg_color = color_nrem;
        case 3, bg_color = color_rem;
        otherwise, bg_color = [1 1 1];
    end
    if current_state >= 1 && current_state <= 3
        patch([t_start t_end t_end t_start], [y_min_hyp y_min_hyp y_max_hyp y_max_hyp], ...
              bg_color, 'EdgeColor', 'none', 'FaceAlpha', 1);
    end
end
stairs(t_hypno, scores, 'k', 'LineWidth', 1.5);
ylabel('Stage');
title('Hypnogram');
set(gca, 'YDir', 'reverse', 'YTick', [1 2 3], 'YTickLabel', {'Wake', 'NREM', 'REM'});
ylim([0.5 3.5]);
xticklabels({});
xlim([0 max(t_signal)]);

% --- Panel 2: EEG Spectrogram ---
ax2 = nexttile;
imagesc(t_spec, f, 10*log10(p)); 
axis xy; 
ylim([0 30]); 
colormap(ax2, 'jet');
clim([0 40]); 
ylabel('Freq (Hz)');
title('EEG Spectrogram');
xticklabels({});

% --- Panel 3: EMG Amplitude ---
ax3 = nexttile;
hold on;
y_min_emg = -500; y_max_emg = 500; 
for i = 1:length(starts)
    current_state = states(i);
    t_start = t_hypno(starts(i));
    t_end = t_hypno(ends(i)) + epoch_len_sec;
    switch current_state
        case 1, bg_color = color_wake;
        case 2, bg_color = color_nrem;
        case 3, bg_color = color_rem;
        otherwise, bg_color = [1 1 1];
    end
    if current_state >= 1 && current_state <= 3
        patch([t_start t_end t_end t_start], [y_min_emg y_min_emg y_max_emg y_max_emg], ...
              bg_color, 'EdgeColor', 'none', 'FaceAlpha', 0.5); 
    end
end
plot(t_signal, emg_filtered, 'k', 'LineWidth', 0.1); 
ylabel('EMG (uV)');
ylim([y_min_emg y_max_emg]);
xticklabels({});

% --- Panel 4: Theta/Delta Ratio ---
ax4 = nexttile;
hold on;
y_min_ratio = 0; y_max_ratio = max(td_ratio_smooth) * 1.1; 
for i = 1:length(starts)
    current_state = states(i);
    t_start = t_hypno(starts(i));
    t_end = t_hypno(ends(i)) + epoch_len_sec;
    switch current_state
        case 1, bg_color = color_wake;
        case 2, bg_color = color_nrem;
        case 3, bg_color = color_rem;
        otherwise, bg_color = [1 1 1];
    end
    if current_state >= 1 && current_state <= 3
        patch([t_start t_end t_end t_start], [y_min_ratio y_min_ratio y_max_ratio y_max_ratio], ...
              bg_color, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    end
end
plot(t_spec, td_ratio_smooth, 'Color', [0.6 0.4 0.2], 'LineWidth', 1.5);
yline(1, 'r--', 'LineWidth', 1.5);
ylabel('\theta / \delta Ratio');
ylim([y_min_ratio y_max_ratio]);
xticklabels({});

% --- Panel 5: GRAB dF/F (BEADS, Truncated) ---
ax5 = nexttile;
hold on;
y_min_grab = min(dFF_z) * 1.1; y_max_grab = max(dFF_z) * 1.1;
% Background patches
for i = 1:length(starts)
    current_state = states(i);
    t_start = t_hypno(starts(i));
    t_end = t_hypno(ends(i)) + epoch_len_sec;
    switch current_state
        case 1, bg_color = color_wake;
        case 2, bg_color = color_nrem;
        case 3, bg_color = color_rem;
        otherwise, bg_color = [1 1 1];
    end
    if current_state >= 1 && current_state <= 3
        patch([t_start t_end t_end t_start], [y_min_grab y_min_grab y_max_grab y_max_grab], ...
              bg_color, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    end
end
% Plot Truncated Signal
plot(time_final, dFF_z, 'b');
yline(0, '--k');
ylabel('GRAB z(dF/F)');
xlabel('Time (s)');
ylim([y_min_grab y_max_grab]);

% --- Finalize ---
linkaxes([ax1, ax2, ax3, ax4, ax5], 'x');
xlim([0 max(t_signal)]);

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

