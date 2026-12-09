function results = fp_analyze_transitions(scores, epoch_len_sec, time_1hz, signal_values, win_sec, signal_label, plot_opts, bout_opts, score_times_sec)
%FP_ANALYZE_TRANSITIONS Align scored stages and summarize states/transitions.
%   bout_opts.enabled (default false) applies an inclusive minimum duration
%   to all states. Enabled state summaries average qualifying BOUT means;
%   transitions require the original adjacent bouts to BOTH qualify.
%   Original scores and times are retained. Peri-transition traces are
%   interpolated onto windows centered on the exact score boundary.
%   bout_opts.min_bout_sec defaults to 30 seconds.
%   score_times_sec supplies epoch starts in EDF-relative seconds. Omitted:
%   legacy zero-based epochs. No labels are extrapolated outside coverage.

    if nargin < 5 || isempty(win_sec)
        win_sec = 60;
    end
    if nargin < 6 || isempty(signal_label)
        signal_label = 'z(dF/F)';
    end
    if nargin < 7 || isempty(plot_opts)
        plot_opts = struct();
    end
    if ~isfield(plot_opts, 'enabled') || isempty(plot_opts.enabled)
        plot_opts.enabled = true;
    end

    if nargin < 8 || isempty(bout_opts)
        bout_opts = struct();
    end
    if ~isfield(bout_opts, 'enabled') || isempty(bout_opts.enabled)
        bout_opts.enabled = false;
    end
    if ~isfield(bout_opts, 'min_bout_sec') || isempty(bout_opts.min_bout_sec)
        bout_opts.min_bout_sec = 30;
    end
    scores = scores(:);
    bouts = fp_classify_bouts(scores, epoch_len_sec, bout_opts.enabled, bout_opts.min_bout_sec);

    signal_values = signal_values(:);
    time_1hz = time_1hz(:);

    common_len = min(numel(time_1hz), numel(signal_values));
    time_1hz = time_1hz(1:common_len);
    signal_values = signal_values(1:common_len);

    if nargin < 9 || isempty(score_times_sec)
        score_times_sec = (0:numel(scores)-1)' * epoch_len_sec;
    end
    t_hypno = score_times_sec(:);
    if numel(t_hypno) ~= numel(scores) || any(~isfinite(t_hypno)) ...
            || any(abs(diff(t_hypno) - epoch_len_sec) > 1e-4)
        error('fp:ScoreEpochMismatch', 'Score times must be regular epoch starts matching the score vector.');
    end
    if numel(time_1hz) < 2 || any(~isfinite(time_1hz)) || any(diff(time_1hz) <= 0)
        error('fp:SignalTimes', 'At least two strictly increasing signal times are required.');
    end
    score_end = t_hypno(end) + epoch_len_sec;
    epoch_id = discretize(time_1hz, [t_hypno; score_end]);
    covered = ~isnan(epoch_id) & time_1hz < score_end;
    stages_1hz = zeros(size(time_1hz));
    sample_bout_id = zeros(size(time_1hz));
    stages_1hz(covered) = scores(epoch_id(covered));
    sample_bout_id(covered) = bouts.epoch_bout_id(epoch_id(covered));
    sample_included = false(size(time_1hz));
    sample_included(covered) = bouts.included(sample_bout_id(covered));

    transition_pairs = [1 2; 2 1; 2 3; 3 1];
    transition_names = {'Wake -> NREM', 'NREM -> Wake', 'NREM -> REM', 'REM -> Wake'};

    % Use original score boundaries, not the first photometry sample after
    % each boundary (which can add up to one sample interval of time error).
    transition_epochs = find(diff(scores) ~= 0) + 1;
    pre_state = scores(transition_epochs - 1);
    post_state = scores(transition_epochs);
    transition_times_sec = t_hypno(transition_epochs);
    transition_included = transition_times_sec >= time_1hz(1) ...
        & transition_times_sec <= time_1hz(end);
    if bouts.enabled
        pre_bout_id = bouts.epoch_bout_id(transition_epochs - 1);
        post_bout_id = bouts.epoch_bout_id(transition_epochs);
        transition_included = transition_included & bouts.included(pre_bout_id) ...
            & bouts.included(post_bout_id);
    end

    fs_signal = 1 / median(diff(time_1hz));
    win_samples = round(win_sec * fs_signal);
    time_axis_sec = linspace(-win_sec, win_sec, win_samples * 2 + 1);

    state_codes = [1 2 3];
    state_labels = {'Wake', 'NREM', 'REM'};
    [mean_per_state, sem_per_state, n_per_state] = local_compute_state_summary( ...
        signal_values, stages_1hz, time_1hz, state_codes, [-Inf Inf], ...
        sample_included, sample_bout_id, bouts.enabled);

    results.time_1hz = time_1hz;
    results.score_times_sec = t_hypno;
    results.stages_1hz = stages_1hz;
    results.state_codes = state_codes;
    results.state_labels = state_labels;
    results.mean_per_state = mean_per_state;
    results.sem_per_state = sem_per_state;
    results.n_per_state = n_per_state;
    results.bout_filter = bouts;
    results.sample_bout_id = sample_bout_id;
    results.sample_included = sample_included;
    results.transition_included = transition_included;
    if bouts.enabled
        results.state_summary_unit = 'bouts';
        results.state_summary_label = 'State mean +/- SEM across bout means (equal weight per bout)';
    else
        results.state_summary_unit = 'samples';
        results.state_summary_label = 'State mean +/- SEM across time samples';
    end
    results.transition_pairs = transition_pairs;
    results.transition_names = transition_names;
    results.time_axis_sec = time_axis_sec;
    results.per_pair = repmat(struct('name', '', 'n', 0, 'mean_trace', [], 'sem_trace', [], 'matrix', []), size(transition_pairs, 1), 1);
    results.transition_times_sec = transition_times_sec;
    results.signal_label = signal_label;

    for t = 1:size(transition_pairs, 1)
        current_pair = transition_pairs(t, :);
        target_times = transition_times_sec(pre_state == current_pair(1) & post_state == current_pair(2) & transition_included);
        [peri_matrix, valid_count, mean_trace, sem_trace] = local_collect_peri_windows(signal_values, time_1hz, target_times, time_axis_sec);

        results.per_pair(t).name = transition_names{t};
        results.per_pair(t).n = valid_count;
        results.per_pair(t).mean_trace = mean_trace;
        results.per_pair(t).sem_trace = sem_trace;
        results.per_pair(t).matrix = peri_matrix;
    end

    segment_defs = local_build_segment_defs(time_1hz);
    results.segment_defs = segment_defs;
    results.segmented = repmat(struct('name', '', 'window_sec', [], 'mean_per_state', [], 'sem_per_state', [], 'n_per_state', [], 'per_pair', []), numel(segment_defs), 1);

    for s = 1:numel(segment_defs)
        seg = segment_defs(s);
        results.segmented(s).name = seg.name;
        results.segmented(s).window_sec = seg.window_sec;
        [seg_mean, seg_sem, seg_n] = local_compute_state_summary( ...
            signal_values, stages_1hz, time_1hz, state_codes, seg.window_sec, ...
            sample_included, sample_bout_id, bouts.enabled);
        results.segmented(s).mean_per_state = seg_mean;
        results.segmented(s).sem_per_state = seg_sem;
        results.segmented(s).n_per_state = seg_n;
        results.segmented(s).per_pair = repmat(struct('name', '', 'n', 0, 'mean_trace', [], 'sem_trace', [], 'matrix', []), size(transition_pairs, 1), 1);

        segment_mask = transition_times_sec >= seg.window_sec(1) & transition_times_sec < seg.window_sec(2);
        for t = 1:size(transition_pairs, 1)
            current_pair = transition_pairs(t, :);
            pair_mask = pre_state == current_pair(1) & post_state == current_pair(2);
            target_times = transition_times_sec(pair_mask & segment_mask & transition_included);
            [peri_matrix, valid_count, mean_trace, sem_trace] = local_collect_peri_windows(signal_values, time_1hz, target_times, time_axis_sec);

            results.segmented(s).per_pair(t).name = transition_names{t};
            results.segmented(s).per_pair(t).n = valid_count;
            results.segmented(s).per_pair(t).mean_trace = mean_trace;
            results.segmented(s).per_pair(t).sem_trace = sem_trace;
            results.segmented(s).per_pair(t).matrix = peri_matrix;
        end
    end

    if plot_opts.enabled
        fp_plot_transition_summary(results, signal_label);
        fp_plot_transition_summary(results, signal_label, struct('mode', 'segmented'));
    end
end

function [mean_per_state, sem_per_state, n_per_state] = local_compute_state_summary( ...
        signal_values, stages, times, state_codes, window_sec, sample_included, sample_bout_id, use_bout_filter)
    segment_mask = times >= window_sec(1) & times < window_sec(2);
    mean_per_state = nan(1, numel(state_codes));
    sem_per_state = nan(1, numel(state_codes));
    n_per_state = zeros(1, numel(state_codes));

    for i = 1:numel(state_codes)
        state_mask = segment_mask & sample_included & stages == state_codes(i);
        if use_bout_filter
            % Qualify on the full bout, but summarize only its samples within
            % this segment. A crossing bout can contribute to both segments.
            bout_ids = unique(sample_bout_id(state_mask));
            values = nan(numel(bout_ids), 1);
            for b = 1:numel(bout_ids)
                current = signal_values(state_mask & sample_bout_id == bout_ids(b));
                values(b) = mean(current, 'omitnan');
            end
        else
            values = signal_values(state_mask);
        end
        n = sum(~isnan(values));
        n_per_state(i) = n;
        mean_per_state(i) = mean(values, 'omitnan');
        if ~use_bout_filter || n >= 2
            sem_per_state(i) = std(values, 'omitnan') / sqrt(n);
        end
        % With 0 or 1 qualifying bout, between-bout SEM is undefined (NaN).
    end
end

function [peri_matrix, valid_count, mean_trace, sem_trace] = local_collect_peri_windows(signal_values, times, target_times, time_axis_sec)
    peri_matrix = nan(length(target_times), length(time_axis_sec));
    valid_count = 0;
    dt = median(diff(times));
    gap = find(diff(times) > 1.5 * dt);
    for k = 1:length(target_times)
        query = target_times(k) + time_axis_sec;
        crosses_gap = any(times(gap) < query(end) & times(gap + 1) > query(1));
        if query(1) >= times(1) && query(end) <= times(end) && ~crosses_gap
            peri_matrix(k, :) = interp1(times, signal_values, query, 'linear');
            valid_count = valid_count + 1;
        end
    end

    mean_trace = mean(peri_matrix, 1, 'omitnan');
    std_trace = std(peri_matrix, 0, 1, 'omitnan');
    sem_trace = std_trace ./ sqrt(max(valid_count, 1));
end

function segment_defs = local_build_segment_defs(time_1hz)
    total_end_sec = max(time_1hz);
    middle_center_sec = total_end_sec / 2;

    segment_defs = struct( ...
        'name', {'Early 1h', 'Middle 1h', 'Late 1h'}, ...
        'window_sec', { ...
            [0, min(3600, total_end_sec)], ...
            [max(0, middle_center_sec - 1800), min(total_end_sec, middle_center_sec + 1800)], ...
            [max(0, total_end_sec - 3600), total_end_sec + eps(total_end_sec)] ...
        });
end

