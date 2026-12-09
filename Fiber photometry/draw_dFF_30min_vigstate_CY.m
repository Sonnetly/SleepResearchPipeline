%% 1. Load sleep stage and signal
sleep_stage = readmatrix('C:\Users\User\OneDrive\2025\2510 GRAB-Ado positive control test\nov-250924-2_scores_10sec.xlsx', 'Range', 'E12:E2171'); 
time = double(time); signal = double(dF_F);
%sleep_stage = readmatrix('TH-Cre G2F2 6hrs Dz O.xlsx', 'Sheet', 'TH-Cre G2F2 6hrs Dz O', 'Range', 'E12:E2171'); time = double(time_Dz); signal = double(dF_F_Dz);

epoch_len = 10;
max_time = length(sleep_stage) * epoch_len;
valid_idx = time <= max_time;
time = time(valid_idx);
signal_norm = (signal - mean(signal, 'omitnan')) ./ std(signal, 'omitnan');
signal = signal_norm(valid_idx);

%% 2. Launch LC ΔF/F viewer with ←/→ navigation
lc_dff_viewer_with_keys(epoch_len, time, signal, sleep_stage);


%% 3. 상태별 평균 ± SEM (State-specific Analysis)
% -----------------------------------------------------------------
stateCodes = [1 2 3]; 
stateLabels = {'Wake', 'NREM', 'REM'};

meanPerState = nan(1, numel(stateCodes));
semPerState  = nan(1, numel(stateCodes));

for i = 1:numel(stateCodes)
    currentStateCode = stateCodes(i);
    
    % 해당 상태의 z-score 신호 데이터 추출
    currentStateSignal = signal(sleep_stage == currentStateCode); % dFF_z 사용
    
    meanPerState(i) = mean(currentStateSignal, 'omitnan');
    
    % SEM 계산: std / sqrt(n)
    validDataCount = sum(~isnan(currentStateSignal));
    semPerState(i)  = std(currentStateSignal, 'omitnan') / sqrt(validDataCount);
end

% 결과 플로팅
figure; 
bar(meanPerState);
hold on; 
errorbar(1:numel(stateCodes), meanPerState, semPerState, '.k');
set(gca, 'XTick', 1:numel(stateCodes), 'XTickLabel', stateLabels); 
ylabel('ΔF/F₀ (normalized z)'); % 원본 레이블 유지
box off;
title('Mean Signal per Sleep State');

%% 4. 전이(Peri-Transition) 평균 분석 (Robust to Sampling Rate)
% -----------------------------------------------------------------
% [중요] 실제 신호의 샘플링 레이트 계산 (1Hz가 아니어도 작동하도록)
fs_signal = 1 / mean(diff(time)); 
fprintf('Detected Sampling Rate: %.4f Hz\n', fs_signal);

% 4.1. 전이 시점 탐색 (Epoch 단위)
transitionIndices = find(sleep_stage(1:end-1) ~= sleep_stage(2:end)) + 1;
preTransitionState  = sleep_stage(transitionIndices - 1);
postTransitionState = sleep_stage(transitionIndices);

% 4.2. 분석 설정
transitionPairs = [1 2; 2 1; 2 3; 3 1]; 
transitionNames = {'Wake→NREM', 'NREM→Wake', 'NREM→REM', 'REM→Wake'};

% 분석할 시간 창 (초 단위) -> 인덱스 단위로 변환
win_sec = 100; % 전후 100초
win_samples = round(win_sec * fs_signal); 
analysisWindowIdx = -win_samples : win_samples; % 인덱스 기준 윈도우
windowLength = numel(analysisWindowIdx);
timeAxis = analysisWindowIdx / fs_signal; % 그래프 X축용 시간 배열

% 경계 검사용 데이터 길이
totalSignalLen = length(signal);

figure;
for t = 1:size(transitionPairs, 1)
    currentPair = transitionPairs(t, :);
    
    % 해당 전이가 발생한 에폭 인덱스 찾기
    epoch_onsets = transitionIndices(preTransitionState == currentPair(1) & ...
                                     postTransitionState == currentPair(2));
    
    % [핵심 수정] 에폭 시간(초) -> 데이터 인덱스로 변환
    % 1. 에폭 시작 시간(초) 계산
    onset_times_sec = (epoch_onsets - 1) * epoch_len;
    
    % 2. 시간(초)을 샘플 인덱스로 변환 (반올림)
    % (Index 1은 0초가 아니라 첫 샘플이므로 +1 보정 필요할 수 있으나, 
    %  보통 timeVector와 매칭하므로 time(idx) 방식을 쓰거나 아래처럼 계산)
    onset_indices = round(onset_times_sec * fs_signal) + 1;
    
    numOnsets = numel(onset_indices);
    periTransitionMatrix = nan(numOnsets, windowLength);
    
    for k = 1:numOnsets
        % 전이 시점(인덱스)을 기준으로 윈도우 설정
        indicesForEpoch = onset_indices(k) + analysisWindowIdx;
        
        % 유효한 인덱스만 선택 (데이터 범위 밖 방지)
        validMask = (indicesForEpoch >= 1 & indicesForEpoch <= totalSignalLen);
        
        % 데이터 채우기
        if any(validMask)
             % periTransitionMatrix의 해당 열에 signal 데이터 할당
             periTransitionMatrix(k, validMask) = signal(indicesForEpoch(validMask));
        end
    end
    
    % 4.4. 평균 및 SEM 계산
    meanTransition = mean(periTransitionMatrix, 1, 'omitnan');
    validEpochCounts = sum(~isnan(periTransitionMatrix), 1);
    validEpochCounts(validEpochCounts == 0) = 1; % 0 나누기 방지
    semTransition  = std(periTransitionMatrix, 0, 1, 'omitnan') ./ sqrt(validEpochCounts);
    
    % 4.5. 결과 플로팅
    subplot(1, 4, t); 
    hold on;
    
    % 데이터가 하나라도 있어야 그림
    if ~all(isnan(meanTransition))
        % SEM 영역 (X축은 timeAxis 사용)
        fill([timeAxis fliplr(timeAxis)], ...
             [meanTransition + semTransition fliplr(meanTransition - semTransition)], ...
             [0.6 0.8 1.0], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
        
        % 평균선
        plot(timeAxis, meanTransition, 'b', 'LineWidth', 1.5);
    end
    
    xline(0, '--k'); 
    xlim([-win_sec win_sec]); % X축 범위 (초 단위)
    ylabel('z(\DeltaF/F_0)'); 
    xlabel('Time from transition (s)'); 
    title(transitionNames{t});
    box off;
end

%% Function definition
function lc_dff_viewer_with_keys(epoch_len, time, signal, sleep_stage)
    epoch_len = epoch_len;
    max_time = length(sleep_stage) * epoch_len;
    win_size = 1800;
    n_win = ceil(max_time / win_size);
    current_win = 1;

    hFig = figure('Name', 'LC ΔF/F Viewer', ...
                  'NumberTitle', 'off', ...
                  'KeyPressFcn', @keyPressCallback);
    updatePlot();

    function keyPressCallback(~, event)
        switch event.Key
            case 'rightarrow'
                if current_win < n_win
                    current_win = current_win + 1;
                    updatePlot();
                end
            case 'leftarrow'
                if current_win > 1
                    current_win = current_win - 1;
                    updatePlot();
                end
        end
    end

    function updatePlot()
        clf(hFig); hold on;

        t0 = (current_win - 1) * win_size;
        t1 = min(current_win * win_size, max_time);
        idx = time >= t0 & time < t1;

        % sleep stage background
        for i = 1:length(sleep_stage)
            et0 = (i-1)*epoch_len;
            et1 = i*epoch_len;
            if et1 < t0 || et0 > t1
                continue
            end
            color = [0.7 0.7 0.7];  % Wake
            if sleep_stage(i) == 2, color = [0.7 0.85 1.0]; end  % NREM
            if sleep_stage(i) == 3, color = [0.5 1.0 1.0]; end  % REM
            fill([et0 et1 et1 et0], [-1 -1 1 1], color, 'EdgeColor', 'none');
        end

        % signal plot
        plot(time(idx), signal(idx), 'r');
        xlabel('Time (s)');
        ylabel('\DeltaF/F');
        title(sprintf('LC ΔF/F: %d–%d s (←/→ to navigate)', t0, t1));
        xlim([t0 t1]);
        ylim([-2 2]);
    end
end
