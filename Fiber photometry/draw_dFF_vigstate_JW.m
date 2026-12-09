% for 1hz resampling data (dF_F_calculation_isosbestic_JW)
%% 1. 데이터 로드 및 전처리 (Load Data and Preprocess)
% -----------------------------------------------------------------
% Setup
sleepStages_Epochs = readmatrix('C:\Users\User\OneDrive\2025\2510 GRAB-Ado positive control test\250925_scores_new.xlsx', 'Range', 'E12:E2171'); 
epochLengthSeconds = 10;   % 1 에폭의 길이 (초)
offsetSeconds = 0;      % Sirenia 시작 지연에 따른 오프셋 (초)

% BEADS PADDING
trim_start_idx = 0; % 앞부분 자른 갯수
stages_1Hz_raw = repelem(sleepStages_Epochs(:), epochLengthSeconds);

% df_F_calculation 필수 (time_1Hz & dF_F 데이터 필요함)
%timeVector = double(time_final); % BEADS

% 1.2. 오프셋 적용
if offsetSeconds > 0
    stages_1Hz_raw = [nan(offsetSeconds, 1); stages_1Hz_raw(1:end-offsetSeconds)];
elseif offsetSeconds < 0
    shiftAmount = -offsetSeconds;
    stages_1Hz_raw = [stages_1Hz_raw(1+shiftAmount:end); nan(shiftAmount, 1)];
end

if trim_start_idx > 0 && length(stages_1Hz_raw) >= trim_start_idx
    % (중요) 신호 데이터 처리 코드에서 valid_idx = 600 : ... 였습니다.
    % 이는 MATLAB 인덱스 600번부터 끝까지를 의미합니다.
    stages_1Hz_raw = stages_1Hz_raw(trim_start_idx : end);
end

if exist('dFF_z', 'var') && exist('time_final', 'var')
    dffSignal = double(dF_F);       % 이미 앞뒤가 잘린 신호 (t=600 ~ end-600)
    timeVector = double(time_final); % 이미 앞뒤가 잘린 시간축
else
    dffSignal = double(dF_F);
    timeVector = double(time_1Hz);
end


% 1.5. 공통 길이(Common Length)로 자르기 (배열 크기 에러 방지)
% dF_F의 뒷부분이 잘렸거나, 수면 데이터가 더 짧을 수 있으므로 둘 중 짧은 쪽에 맞춥니다.
commonLen = min(length(dffSignal), length(stages_1Hz_raw));
dffSignal  = dffSignal(1:commonLen);
timeVector = timeVector(1:commonLen);
stages_1Hz = stages_1Hz_raw(1:commonLen);

% 1.6. Z-score 계산 (최종 정렬된 데이터 기준)
dFF_z = (dffSignal - mean(dffSignal, 'omitnan')) ./ std(dffSignal, 'omitnan');

if ~isempty(timeVector)
    start_offset = timeVector(1); 
else
    start_offset = 0;
end

% 디버깅용 출력
fprintf('--------------------------------------------------\n');
fprintf('[데이터 정렬 완료]\n');
fprintf(' - 공통 데이터 길이: %d points (약 %.1f분)\n', commonLen, commonLen/60);
fprintf(' - 시간축 시작점: %.1f초 (BEADS Trimming 반영됨)\n', timeVector(1));
fprintf(' - 배열 크기 확인:\n');
fprintf('   timeVector: %d x %d\n', size(timeVector));
fprintf('   dffSignal : %d x %d\n', size(dffSignal));
fprintf('   stages_1Hz: %d x %d\n', size(stages_1Hz));

fprintf(' - Epoch Length Setting: %d 초\n', epochLengthSeconds);
fprintf(' - 공통 데이터 길이: %d points (약 %.1f분)\n', commonLen, commonLen/60);
fprintf(' - 시간축 시작점: %.1f초 (이 시점의 수면단계와 매칭됨)\n', start_offset);
fprintf('--------------------------------------------------\n');


if ~isempty(timeVector)
    start_offset = timeVector(1); 
else
    start_offset = 0;
end

%% 2. LC ΔF/F 뷰어 실행
% -----------------------------------------------------------------
lc_dff_viewer_with_keys(timeVector, dFF_z, stages_1Hz, 1, start_offset);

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
% [설정] 샘플링 레이트 및 윈도우 설정
fs_signal = 1 / mean(diff(timeVector)); % 자동 계산
win_sec = 300; % 분석할 윈도우 (전후 100초)
win_samples = round(win_sec * fs_signal); % 윈도우 길이 (샘플 수)
timeAxis = linspace(-win_sec, win_sec, win_samples*2 + 1); % X축 시간

% [설정] 전이 탐색
transitionIndices = find(stages_1Hz(1:end-1) ~= stages_1Hz(2:end)) + 1;
preTransitionState  = stages_1Hz(transitionIndices - 1);
postTransitionState = stages_1Hz(transitionIndices);

transitionPairs = [1 2; 2 1; 2 3; 3 1]; 
transitionNames = {'Wake→NREM', 'NREM→Wake', 'NREM→REM', 'REM→Wake'};

figure('Name', 'Peri-Transition Analysis'); 

for t = 1:size(transitionPairs, 1)
    currentPair = transitionPairs(t, :);
    
    % 1. 해당 전이가 발생한 인덱스(stages_1Hz 기준) 찾기
    % stages_1Hz는 이미 timeVector와 길이가 같게 맞춰져 있으므로,
    % 이 인덱스가 곧 timeVector의 인덱스와 같습니다.
    target_indices = transitionIndices(preTransitionState == currentPair(1) & ...
                                       postTransitionState == currentPair(2));
    
    % 유효한 전이 개수 확인 (디버깅용)
    fprintf('[%s] 발견된 전이 개수: %d개', transitionNames{t}, length(target_indices));
    
    % 데이터를 담을 매트릭스 초기화
    periTransitionMatrix = nan(length(target_indices), length(timeAxis));
    valid_count = 0;
    
    for k = 1:length(target_indices)
        center_idx = target_indices(k);
        
        % 윈도우 범위 설정 (인덱스 기준)
        idx_start = center_idx - win_samples;
        idx_end   = center_idx + win_samples;
        
        % 2. 데이터 범위 체크 (신호 양 끝을 벗어나지 않는지)
        if idx_start >= 1 && idx_end <= length(dffSignal)
            % 데이터 추출
            periTransitionMatrix(k, :) = dffSignal(idx_start:idx_end);
            valid_count = valid_count + 1;
        end
    end
    fprintf(' -> 유효 범위 내 전이: %d개\n', valid_count);
    
    % 3. 평균 및 SEM 계산
    if valid_count > 0
        meanTrace = mean(periTransitionMatrix, 1, 'omitnan');
        semTrace  = std(periTransitionMatrix, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(periTransitionMatrix), 1));
        
        % 4. 플로팅
        subplot(1, 4, t); hold on;
        
        % SEM 영역 (Shading)
        curve1 = meanTrace + semTrace;
        curve2 = meanTrace - semTrace;
        x_fill = [timeAxis, fliplr(timeAxis)];
        y_fill = [curve1, fliplr(curve2)];
        
        % NaN 제거 후 채우기 (fill 함수 에러 방지)
        valid_fill = ~isnan(y_fill);
        fill(x_fill(valid_fill), y_fill(valid_fill), ...
             [0.6 0.8 1.0], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
        
        % 평균선
        plot(timeAxis, meanTrace, 'b', 'LineWidth', 1.5);
        
        % 꾸미기
        xline(0, '--k'); 
        yline(0, ':k');
        xlim([-win_sec win_sec]);
        xlabel('Time form transition (s)');
        if t==1, ylabel('z(\DeltaF/F_0)'); end
        title(sprintf('%s (n=%d)', transitionNames{t}, valid_count));
    else
        % 데이터가 없을 경우 빈 그래프
        subplot(1, 4, t);
        title(sprintf('%s (No Data)', transitionNames{t}));
    end
    box off;
end

%% 5. 뷰어 헬퍼 함수 (Helper Function)
function lc_dff_viewer_with_keys(timeVector, dffSignal, epochStages, epochLengthSeconds, offsetSeconds)
    if nargin < 4 || isempty(epochLengthSeconds), epochLengthSeconds = 10; end
    if nargin < 5 || isempty(offsetSeconds), offsetSeconds = 0;  end

    maxTime = offsetSeconds + length(epochStages) * epochLengthSeconds;
    windowSizeSeconds = 10000; 
    numWindows = ceil(maxTime / windowSizeSeconds);
    currentWindowIndex = 1;

    figureHandle = figure('Name', 'LC ΔF/F Viewer', ...
                          'NumberTitle', 'off', ...
                          'KeyPressFcn', @keyPressCallback);
    updatePlot(); 

    function keyPressCallback(~, event)
        switch event.Key
            case 'rightarrow'
                if currentWindowIndex < numWindows
                    currentWindowIndex = currentWindowIndex + 1;
                    updatePlot();
                end
            case 'leftarrow'
                if currentWindowIndex > 1
                    currentWindowIndex = currentWindowIndex - 1;
                    updatePlot();
                end
        end
    end

    function updatePlot()
        clf(figureHandle); 
        hold on;

        windowStartTime = (currentWindowIndex - 1) * windowSizeSeconds;
        windowEndTime = min(currentWindowIndex * windowSizeSeconds, maxTime);
        timeIndicesInWindow = (timeVector >= windowStartTime & timeVector < windowEndTime);

        % 1. 수면 상태 배경 플로팅
        for i = 1:length(epochStages)
            epochStartTime = offsetSeconds + (i - 1) * epochLengthSeconds;
            epochEndTime   = offsetSeconds + i * epochLengthSeconds;

            if epochEndTime < windowStartTime || epochStartTime > windowEndTime
                continue; 
            end

            stageColor = [0.7 0.7 0.7];        % Wake
            if epochStages(i) == 2, stageColor = [0.7 0.85 1.0]; end % NREM
            if epochStages(i) == 3, stageColor = [0.5 1.0 1.0];  end % REM

            fill([epochStartTime epochEndTime epochEndTime epochStartTime], ...
                 [-10 -10 10 10], stageColor, 'EdgeColor', 'none');
        end

        % 2. dF/F 신호 플로팅 (원본 신호 dffSignal 사용)
        plot(timeVector(timeIndicesInWindow), dffSignal(timeIndicesInWindow), 'r');

        % 3. 플롯 속성 설정
        xlabel('Time (s)'); 
        ylabel('\DeltaF/F'); % 뷰어는 Z-score가 아닌 원본 dF/F 표시
        title(sprintf('LC \\DeltaF/F: %d–%d s (\\leftarrow/\\rightarrow to navigate)', ...
                      round(windowStartTime), round(windowEndTime)));
        xlim([windowStartTime, windowStartTime + windowSizeSeconds]); 
        ylim([-5 5]); % 원본 코드의 Y축 제한 유지
        box on;
        hold off;
    end
end