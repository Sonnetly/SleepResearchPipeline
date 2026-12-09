%% 1. Load sleep stage and signal
sleep_stage = readmatrix('C:\Users\User\OneDrive\2025\2510 GRAB-Ado positive control test\250925_4_score.xlsx', 'Range', 'E12:E2171'); 
time = double(time_1Hz); 
signal = double(dF_F);

epoch_len  = 10;
offset_sec = 10;   % ← Sirenia가 10초 늦게 시작된 만큼 배경을 밀기

stage1 = repelem(sleep_stage(:), 10);
if offset_sec > 0
    stage1 = [nan(offset_sec,1); stage1(1:end-offset_sec)];
elseif offset_sec < 0
    k = -offset_sec;
    stage1 = [stage1(1+k:end); nan(k,1)];
end

N = min([numel(time), numel(signal), numel(stage1)]);
time   = time(1:N);
signal = signal(1:N);
stage1 = stage1(1:N);

%% 2. Launch LC ΔF/F viewer
lc_dff_viewer_with_keys(time, signal, sleep_stage, epoch_len, offset_sec);
% 1 Hz dF/F = signal, stage 코드: 1=Wake 2=NREM 3=REM (필요시 수정)


%% ----- 상태별 평균 ± SEM (결과용) ----------------------------------------
states = [1 2 3]; labels = {'Wake','NREM','REM'};
m = nan(1,3); s = nan(1,3);
for k = 1:3
    x = dFF_z(stage1==states(k));
    m(k) = mean(x,'omitnan');
    s(k) = std(x,'omitnan') / sqrt(sum(~isnan(x)));
end
figure; bar(m); hold on; errorbar(1:3,m,s,'.k');
set(gca,'XTick',1:3,'XTickLabel',labels); ylabel('ΔF/F₀ (normalized z)'); box off;

%% ----- 전이(peri-transition) 평균 (Peng Fig. F 스타일) --------------------
idx = find(stage1(1:end-1) ~= stage1(2:end)) + 1;   % 전이 시점
from = stage1(idx-1);  to = stage1(idx);

pairs = [1 2; 2 1; 2 3; 3 1]; 
names = {'Wake→NREM','NREM→Wake','NREM→REM','REM→Wake'};
win = -120:120;  L = numel(win);

figure;
for t = 1:size(pairs,1)
    onsets = idx(from==pairs(t,1) & to==pairs(t,2));
    K = numel(onsets);
    peri = nan(K, L);
    for k = 1:K
        ii = onsets(k) + win;
        ok = (ii>=1 & ii<=N);
        row = nan(1,L); row(ok) = dFF_z(ii(ok));
        peri(k,:) = row;
    end
    mu_tr = mean(peri,1,'omitnan');
    se_tr = std(peri,0,1,'omitnan') ./ sqrt(sum(~isnan(peri),1));

    subplot(1,4,t);
    fill([win fliplr(win)], [mu_tr+se_tr fliplr(mu_tr-se_tr)], [0.6 1 0.6], 'EdgeColor','none'); hold on;
    plot(win, mu_tr, 'g', 'LineWidth', 1.5);
    xline(0,'--k'); xlim([win(1) win(end)]);
    ylabel('ΔF/F₀ (norm. z)'); xlabel('Time (s)'); title(names{t});
end

%% ----- 뷰어 함수 ----------------------------------------------------------
function lc_dff_viewer_with_keys(time, signal, sleep_stage, epoch_len, offset_sec)
    if nargin < 4 || isempty(epoch_len),  epoch_len = 10; end
    if nargin < 5 || isempty(offset_sec), offset_sec = 0;  end

    max_time = offset_sec + length(sleep_stage) * epoch_len;
    win_size = 3000;   % 50 min
    n_win = ceil(max_time / win_size);
    current_win = 1;

    hFig = figure('Name','LC ΔF/F Viewer','NumberTitle','off','KeyPressFcn',@keyPressCallback);
    updatePlot();

    function keyPressCallback(~, e)
        switch e.Key
            case 'rightarrow', if current_win < n_win, current_win = current_win + 1; updatePlot(); end
            case 'leftarrow',  if current_win > 1,     current_win = current_win - 1; updatePlot(); end
        end
    end

    function updatePlot()
        clf(hFig); hold on;
        t0 = (current_win - 1) * win_size;
        t1 = min(current_win * win_size, max_time);
        idx = (time >= t0 & time < t1);

        % 수면 상태 배경(오프셋 적용)
        for i = 1:length(sleep_stage)
            et0 = offset_sec + (i-1)*epoch_len;
            et1 = offset_sec + i*epoch_len;
            if et1 < t0 || et0 > t1, continue; end
            col = [0.7 0.7 0.7];        % Wake
            if sleep_stage(i)==2, col = [0.7 0.85 1.0]; end % NREM
            if sleep_stage(i)==3, col = [0.5 1.0 1.0];  end % REM
            fill([et0 et1 et1 et0], [-1 -1 1 1], col, 'EdgeColor','none');
        end

        plot(time(idx), signal(idx), 'r');
        xlabel('Time (s)'); ylabel('\DeltaF/F');
        title(sprintf('LC \\DeltaF/F: %d–%d s (\\leftarrow/\\rightarrow)', t0, t1));
        xlim([t0 t1]); ylim([-0.03 0.03]); box on;
    end
end

