clear; clc; 

%% 1. Load files
% 경로 및 파일명 설정 (사용자 경로 유지)
base_path = 'C:\Users\User\OneDrive\2025\251209 tPBM_Ado';
rawfile = fullfile(base_path, 'Dec-250924-2.edf');       % EDF
file_real = fullfile(base_path, 'Dec-250924-2-tPBM_sig_0000.csv'); % GRAB Sig
file_iso = fullfile(base_path, 'Dec-250924-2-tPBM_iso_0001.csv');  % GRAB Iso
score_file = fullfile(base_path, 'dec-250924-2_Export_scores.xlsx'); 

% 1-1. Load Signal (EDF)
info = edfinfo(rawfile);
[timetableData, annotations] = edfread(rawfile);
eeg_temp = timetableData{:, 1}; 
if iscell(eeg_temp), eeg2_raw = cell2mat(eeg_temp); eeg2_raw = eeg2_raw(:); else, eeg2_raw = double(eeg_temp); end
emg_temp = timetableData{:, 2};
if iscell(emg_temp), emg_raw = cell2mat(emg_temp); emg_raw = emg_raw(:); else, emg_raw = double(emg_temp); end

% [안전장치] 혹시 모를 허수 성분 제거
eeg2_raw = real(eeg2_raw);
emg_raw = real(emg_raw);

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
        if ischar(scores{1}) || isstring(scores{1}), scores = str2double(scores); else, scores = cell2mat(scores); end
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

%% 3. Synchronization
epoch_len_sec = 10;
num_epochs_signal = floor(length(eeg_res) / (Fs * epoch_len_sec));
num_epochs_scores = length(scores);
num_epochs = min(num_epochs_signal, num_epochs_scores);

eeg_res = eeg_res(1 : num_epochs * Fs * epoch_len_sec);
emg_res = emg_res(1 : num_epochs * Fs * epoch_len_sec);
scores = scores(1 : num_epochs);

t_hypno = (0:num_epochs-1) * epoch_len_sec; 
t_signal = (0:length(eeg_res)-1) / Fs;      

%% 4. EEG Processing & Spectrogram
% (1) Notch Filter
notch_design = designfilt('bandstopiir','FilterOrder',2, ...
               'HalfPowerFrequency1',59,'HalfPowerFrequency2',61, ...
               'DesignMethod','butter','SampleRate',Fs);
eeg_notched = filtfilt(notch_design, eeg_res);

% (2) Bandpass Filter
[b, a] = butter(4, [0.5 50] / (Fs/2), 'bandpass');
eeg_filtered = filtfilt(b, a, eeg_notched);

% (3) Spectrogram Calculation
window = 8 * Fs;        
noverlap = (window/2);      
nfft = 2048;            
[s, f, t_spec, p] = spectrogram(eeg_filtered, window, noverlap, nfft, Fs);

% [수정] p에 섞일 수 있는 미세한 허수/음수 성분 제거 (에러 해결 핵심)
p = abs(p); 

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

%% 7. GRAB-Ado DF/F Processing (Corrected for Adenosine)
% Load files
iso_data = readmatrix(file_iso, 'NumHeaderLines', 1);
real_data = readmatrix(file_real, 'NumHeaderLines', 1);
iso_signal = iso_data(:,1);  
real_signal = real_data(:,1); 
time_raw = real_data(:,2);

% Downsampling (to 1Hz)
fs_grab = 1 / mean(diff(time_raw));  
step = round(fs_grab); 
real_aa = lowpass(real_signal, 0.4, fs_grab); 
iso_aa = lowpass(iso_signal, 0.4, fs_grab); 
real_1Hz = real_aa(1:step:end); 
iso_1Hz = iso_aa(1:step:end); 
time_1Hz = time_raw(1:step:end);

% --- [Step 1] Motion Correction (Linear Fit) ---
% 아데노신 연구에서는 Step 1만 하는 것이 정석입니다.
window_smooth = 15; 
smoothed_iso = smoothdata(iso_1Hz, 'gaussian', window_smooth);
smoothed_real = smoothdata(real_1Hz, 'gaussian', window_smooth);

% Robust Linear Regression (405nm 움직임 제거)
mdl = fitlm(smoothed_iso, smoothed_real, 'RobustOpts', 'on');
fitted_baseline = predict(mdl, smoothed_iso);

% dF/F calculation
% "Flat"하게 만드는 Step 2(Polyfit)는 삭제했습니다. (Adenosine Trend 보존)
dF_F_final = (smoothed_real - fitted_baseline) ./ fitted_baseline;
resid = smoothed_real - fitted_baseline; % 시각화용 잔차

% z-score
dFF_z = (dF_F_final - mean(dF_F_final)) / std(dF_F_final);

%% [Check] Baseline Fitting Verification
figure('Name', 'Baseline Check', 'Color', 'w', 'Position', [100 100 1000 600]);

subplot(2,1,1);
plot(time_1Hz, smoothed_real, 'k', 'LineWidth', 1); hold on;
plot(time_1Hz, fitted_baseline, 'r', 'LineWidth', 1);
title('Step 1: Motion Correction (Red tracks Artifacts only)');
legend('Signal (470)', 'Fitted Iso (405)');
grid on;

subplot(2,1,2);
plot(time_1Hz, dFF_z, 'b');
yline(0, 'k--');
title('Final Adenosine z-score (Trend Preserved)');
xlabel('Time (s)');
ylabel('z-score');
grid on;
linkaxes(findobj(gcf, 'Type', 'axes'), 'x');

%% 8. Visualization (Integrated)
figure('Position', [50 50 1000 1000], 'Color', 'w');
tlo = tiledlayout(5, 1, 'TileSpacing', 'compact', 'Padding', 'compact'); 

% Color Codes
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
% [수정] 10*log10(p)에서 p가 실수여야 에러가 안남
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

% --- Panel 5: GRAB dF/F ---
ax5 = nexttile;
hold on;
y_min_grab = min(dFF_z) * 1.1; y_max_grab = max(dFF_z) * 1.1;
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
plot(time_1Hz, dFF_z, 'b');
yline(0, '--k');
ylabel('GRAB z(dF/F)');
xlabel('Time (s)');
ylim([y_min_grab y_max_grab]);

% --- Finalize ---
linkaxes([ax1, ax2, ax3, ax4, ax5], 'x');
xlim([0 max(t_signal)]);

%% 9. Peri-Transition Analysis (전이 분석)
% -----------------------------------------------------------------
% [전처리] Scoring 데이터를 1Hz 신호 시간축에 맞춰 업샘플링 (Synchronization)
% t_hypno(10초 단위) -> time_1Hz(1초 단위)로 매핑
% 'previous' 옵션을 사용하여 10초 동안 동일한 스테이지가 유지되도록 함
stages_1Hz = interp1(t_hypno, scores, time_1Hz, 'previous', 'extrap');

% [설정] 파라미터 정의
fs_signal = 1 / mean(diff(time_1Hz));   % 약 1Hz
win_sec = 60;                           % 분석 윈도우 (전후 60초, 필요시 100초로 변경)
win_samples = round(win_sec * fs_signal);
timeAxis = linspace(-win_sec, win_sec, win_samples*2 + 1);

% [설정] 전이 타입 정의
% 1: Wake, 2: NREM, 3: REM
transitionIndices = find(diff(stages_1Hz) ~= 0) + 1;
preTransitionState  = stages_1Hz(transitionIndices - 1);
postTransitionState = stages_1Hz(transitionIndices);

transitionPairs = [1 2; 2 1; 2 3; 3 1]; 
transitionNames = {'Wake \rightarrow NREM', 'NREM \rightarrow Wake', ...
                   'NREM \rightarrow REM',  'REM \rightarrow Wake'};

% [시각화] Figure 생성
figure('Name', 'Peri-Transition Analysis', 'Color', 'w', 'Position', [100 100 1200 800]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for t = 1:size(transitionPairs, 1)
    currentPair = transitionPairs(t, :);
    
    % 1. 해당 전이 인덱스 찾기
    target_indices = transitionIndices(preTransitionState == currentPair(1) & ...
                                       postTransitionState == currentPair(2));
    
    % 데이터를 담을 매트릭스 초기화 (Rows: Trials, Cols: Time)
    periTransitionMatrix = nan(length(target_indices), length(timeAxis));
    valid_count = 0;
    
    for k = 1:length(target_indices)
        center_idx = target_indices(k);
        
        idx_start = center_idx - win_samples;
        idx_end   = center_idx + win_samples;
        
        % 2. 유효 범위 체크 (데이터 양 끝 벗어나지 않도록)
        if idx_start >= 1 && idx_end <= length(dFF_z)
            periTransitionMatrix(k, :) = dFF_z(idx_start:idx_end);
            valid_count = valid_count + 1;
        end
    end
    
    % 3. 평균 및 SEM 계산 (NaN 제외)
    mean_trace = mean(periTransitionMatrix, 1, 'omitnan');
    std_trace  = std(periTransitionMatrix, 0, 1, 'omitnan');
    sem_trace  = std_trace ./ sqrt(valid_count);
    
    % 4. Plotting (Mean ± SEM)
    nexttile;
    hold on;
    
    % 데이터가 하나라도 있을 경우에만 플롯
    if valid_count > 0
        % SEM 영역 그리기 (Shaded Area)
        curve1 = mean_trace + sem_trace;
        curve2 = mean_trace - sem_trace;
        x2 = [timeAxis, fliplr(timeAxis)];
        inBetween = [curve1, fliplr(curve2)];
        
        % 색상 지정 (State에 따라 다르게)
        % 뒷부분 State(도착지)의 색상을 따름
        if currentPair(2) == 1, baseColor = [0.8, 0.2, 0.2]; % Wake (Redish)
        elseif currentPair(2) == 2, baseColor = [0.2, 0.2, 0.8]; % NREM (Blueish)
        else, baseColor = [0.2, 0.8, 0.2]; % REM (Greenish)
        end
        
        fill(x2, inBetween, baseColor, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        plot(timeAxis, mean_trace, 'Color', baseColor, 'LineWidth', 2);
    end
    
    % 기준선 (Transition Point)
    xline(0, '--k', 'LineWidth', 1.5);
    yline(0, ':k');
    
    title(sprintf('%s (n=%d)', transitionNames{t}, valid_count), 'FontSize', 12, 'FontWeight', 'bold');
    xlabel('Time from Transition (s)');
    ylabel('z-score (dF/F)');
    grid on;
    axis tight;
    xlim([-win_sec win_sec]);
end

fprintf('Peri-Transition Analysis Completed.\n');