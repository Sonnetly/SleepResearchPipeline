%% BEADS Algorithm for Baseline Correction & Denoising
%% 1. Load files
path = 'C:\Users\User\OneDrive\2025\251209 tPBM_Ado';

file_real = fullfile(path, 'Dec-250924-2-tPBM_sig_0000.csv'); % calcium-sensitive (465nm)

real_data = readmatrix(file_real, 'NumHeaderLines', 1);

real_signal = real_data(:,1); % AIN02: 465nm
time = real_data(:,2);        % 공통 시간축

% Calculate the sampling rate
fs = 1 / mean(diff(time));  
step = round(fs);

% anti-aliasing & downsampling to 1Hz
real_aa = lowpass(real_signal, 0.4, fs); 
real_1Hz = real_aa(1:step:end); time_1Hz = time(1:step:end);

% 1. 데이터 준비 (BEADS는 열 벡터를 선호하므로 transpose 확인)
y = real_1Hz(:); 
pad_len = 600; % 양옆에 200포인트 정도 붙임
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
time_final = time_1Hz(valid_idx);

%% 6. Calculate dF/F
% 베이스라인이 0에 너무 가까우면 dF/F가 폭발하므로 안전장치 추가 가능하나,
% BEADS가 잘 되면 f_final이 신호를 잘 따라가므로 바로 계산
%dF_F = x_final ./ f_final_smooth;
dF_F = x_final ./ f_final;



%% 6. z-score
dFF_z = (dF_F - mean(dF_F)) / std(dF_F);
figure;
plot(time_final, dFF_z); xlabel('Time (sec)'); ylabel('z(\DeltaF/F_0)');
ylim([-5 5]);


%% 7. Visualization
figure;
subplot(2,1,1);
plot(time_final, y_final, 'k', 'LineWidth', 0.5); hold on;
plot(time_final, f_final, 'r', 'LineWidth', 2);
title('Corrected BEADS Baseline (Padding + Paper Parameters)');
legend('Raw', 'Baseline');

subplot(2,1,2);
plot(time_final, dF_F, 'b');
yline(0, '--k');
title('Final dF/F (No U-shape)');
xlabel('Time (s)');