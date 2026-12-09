%% 1. Load sleep stage and signal
sleepStages_Epochs = readmatrix('C:\Users\User\OneDrive\2025\2510 GRAB-Ado positive control test\nov-250924-2_scores_10sec.xlsx', 'Range', 'E12:E2171'); 
timeVector = double(time); 
dffSignal = double(dF_F);
%sleep_stage = readmatrix('TH-Cre G2F2 6hrs Dz O.xlsx', 'Sheet', 'TH-Cre G2F2 6hrs Dz O', 'Range', 'E12:E2171'); time = double(time_Dz); signal = double(dF_F_Dz);

epochLengthSeconds = 10;

stages_1Hz = repelem(sleepStages_Epochs(:), epochLengthSeconds);

commonLength = min([numel(timeVector), numel(dffSignal), numel(stages_1Hz), numel(dFF_z)]);
timeVector = timeVector(1:commonLength);
dffSignal  = dffSignal(1:commonLength);
stages_1Hz = stages_1Hz(1:commonLength);
dFF_z      = dFF_z(1:commonLength); % dFF_z도 길이를 맞춥니다.

%% 2. Launch LC ΔF/F viewer with ←/→ navigation
lc_dff_viewer_with_keys(timeVector, dffSignal, sleepStages_Epochs);

%% 3. 상태별 평균 ± SEM (State-specific Analysis)
% -----------------------------------------------------------------
stateCodes = [1 2 3]; 
stateLabels = {'Wake', 'NREM', 'REM'};

meanPerState = nan(1, numel(stateCodes));
semPerState  = nan(1, numel(stateCodes));

for i = 1:numel(stateCodes)
    currentStateCode = stateCodes(i);
    
    % 해당 상태의 z-score 신호 데이터 추출
    currentStateSignal = dFF_z(stages_1Hz == currentStateCode); % dFF_z 사용
    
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

%% 4. 전이(Peri-Transition) 평균 분석
% -----------------------------------------------------------------
% 4.1. 전이 시점 탐색
transitionIndices = find(stages_1Hz(1:end-1) ~= stages_1Hz(2:end)) + 1;
preTransitionState  = stages_1Hz(transitionIndices - 1);
postTransitionState = stages_1Hz(transitionIndices);

% 4.2. 분석할 전이 쌍 정의
transitionPairs = [1 2; 2 1; 2 3; 3 1]; 
transitionNames = {'Wake→NREM', 'NREM→Wake', 'NREM→REM', 'REM→Wake'};

% 4.3. 분석 윈도우 설정
analysisWindow = -300:300;
windowLength = numel(analysisWindow);

figure;
for t = 1:size(transitionPairs, 1)
    currentPair = transitionPairs(t, :);
    
    % 해당 전이가 발생한 모든 시점(인덱스) 찾기
    onsets = transitionIndices(preTransitionState == currentPair(1) & ...
                              postTransitionState == currentPair(2));
    
    numOnsets = numel(onsets);
    periTransitionMatrix = nan(numOnsets, windowLength);
    
    for k = 1:numOnsets
        indicesForEpoch = onsets(k) + analysisWindow;
        validIndices = (indicesForEpoch >= 1 & indicesForEpoch <= commonLength);
        
        currentEpochSignal = nan(1, windowLength); 
        % 유효한 인덱스에 해당하는 dFF_z 신호를 가져옴
        currentEpochSignal(validIndices) = dFF_z(indicesForEpoch(validIndices)); % dFF_z 사용
        
        periTransitionMatrix(k, :) = currentEpochSignal;
    end
    
    % 4.4. 평균 및 SEM 계산
    meanTransition = mean(periTransitionMatrix, 1, 'omitnan');
    validEpochCounts = sum(~isnan(periTransitionMatrix), 1);
    semTransition  = std(periTransitionMatrix, 0, 1, 'omitnan') ./ sqrt(validEpochCounts);
    
    % 4.5. 결과 플로팅 (가독성을 위해 색상 약간 수정)
    subplot(1, size(transitionPairs, 1), t);
    hold on;
    
    fill([analysisWindow fliplr(analysisWindow)], ...
         [meanTransition + semTransition fliplr(meanTransition - semTransition)], ...
         [0.6 0.8 1.0], 'EdgeColor', 'none', 'FaceAlpha', 0.5); % 원본 녹색 대신 파란 계열
    
    plot(analysisWindow, meanTransition, 'b', 'LineWidth', 1.5); % 원본 녹색 대신 파란색
    
    xline(0, '--k'); 
    xlim([analysisWindow(1) analysisWindow(end)]);
    ylabel('ΔF/F₀ (norm. z)'); % 원본 레이블 유지
    xlabel('Time from transition (s)'); 
    title(transitionNames{t});
    box off;
end


%% 3. Function definition
function lc_dff_viewer_with_keys(time, signal, sleep_stage)
    epoch_len = 10;
    max_time = length(sleep_stage) * epoch_len;
    win_size = 6000;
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
        ylim([-0.05 0.05]);
    end
end

