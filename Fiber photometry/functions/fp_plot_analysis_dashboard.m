function fig = fp_plot_analysis_dashboard(results)
%FP_PLOT_ANALYSIS_DASHBOARD Display all analysis panels inside one figure window.

    edf_name = results.edf_name;
    signal_label_percent = '\DeltaF/F (%)';
    signal_label_z = 'z(dF/F)';

    window_name = sprintf('%s | Fiber Photometry', edf_name);
    if isfield(results.transition_results, 'bout_filter')
        window_name = sprintf('%s | %s', window_name, results.transition_results.bout_filter.label);
    end
    fig = figure('Name', window_name, ...
        'Color', 'w', 'Position', [60 60 1500 950], 'NumberTitle', 'off');
    tg = uitabgroup(fig);

    tab_overview = uitab(tg, 'Title', 'Overview');
    tab_integrated = uitab(tg, 'Title', 'Integrated');
    tab_state_segments = uitab(tg, 'Title', 'State Means %');
    tab_state_segments_z = uitab(tg, 'Title', 'State Means z');
    tab_transitions = uitab(tg, 'Title', 'Transitions %');
    tab_transitions_z = uitab(tg, 'Title', 'Transitions z');
    tab_segments = uitab(tg, 'Title', 'Segments %');
    tab_segments_z = uitab(tg, 'Title', 'Segments z');

    local_plot_overview(tab_overview, results, edf_name, signal_label_percent, signal_label_z);
    integrated_opts = struct('parent', tab_integrated, 'title_prefix', edf_name);
    if isfield(results, 'score_timing')
        integrated_opts.score_times_sec = results.score_timing.time_sec;
    end
    fp_plot_integrated_summary(results.scores, results.config.epoch_len_sec, results.eeg_features, ...
        results.dff_result, results.pbm_events, integrated_opts);
    fp_plot_segmented_state_summary(results.transition_results, signal_label_percent, ...
        struct('parent', tab_state_segments, 'title_prefix', edf_name));
    fp_plot_segmented_state_summary(results.transition_results_z, signal_label_z, ...
        struct('parent', tab_state_segments_z, 'title_prefix', edf_name));
    fp_plot_transition_summary(results.transition_results, signal_label_percent, ...
        struct('parent', tab_transitions, 'title_prefix', edf_name, 'mode', 'all'));
    fp_plot_transition_summary(results.transition_results_z, signal_label_z, ...
        struct('parent', tab_transitions_z, 'title_prefix', edf_name, 'mode', 'all'));
    fp_plot_transition_summary(results.transition_results, signal_label_percent, ...
        struct('parent', tab_segments, 'title_prefix', edf_name, 'mode', 'segmented'));
    fp_plot_transition_summary(results.transition_results_z, signal_label_z, ...
        struct('parent', tab_segments_z, 'title_prefix', edf_name, 'mode', 'segmented'));
end

function local_plot_overview(parent, results, edf_name, signal_label_percent, signal_label_z)
    tl = tiledlayout(parent, 5, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    caption = {sprintf('%s | %s | Overview', edf_name, results.analysis_mode)};
    if isfield(results.transition_results, 'bout_filter')
        caption{end + 1} = results.transition_results.bout_filter.label;
        caption{end + 1} = results.transition_results.state_summary_label;
    end
    sgtitle(tl, caption, 'Interpreter', 'none', 'FontSize', 13);

    photometry_time_hours = results.dff_result.time_aligned / 3600;
    event_times_hours = results.pbm_events.times_sec / 3600;

    ax1 = nexttile(tl);
    hold(ax1, 'on');
    plot(ax1, photometry_time_hours, results.dff_result.smoothed_real, 'k', 'LineWidth', 1);
    plot(ax1, photometry_time_hours, results.dff_result.fitted_baseline, 'r', 'LineWidth', 1);
    title(ax1, sprintf('%s Baseline Check', upper(results.analysis_mode)), 'Interpreter', 'none');
    ylabel(ax1, 'Signal');
    legend(ax1, {sprintf('%s signal', results.analysis_signal_label), 'Fitted baseline'}, ...
        'Interpreter', 'none', 'Location', 'best');
    grid(ax1, 'on');
    fp_add_event_markers(ax1, event_times_hours, results.pbm_events.labels);

    ax2 = nexttile(tl);
    hold(ax2, 'on');
    plot(ax2, photometry_time_hours, results.dff_result.dff_percent, 'b');
    yline(ax2, 0, 'k--');
    title(ax2, sprintf('%s dF/F (percent)', edf_name), 'Interpreter', 'none');
    ylabel(ax2, signal_label_percent);
    grid(ax2, 'on');
    fp_add_event_markers(ax2, event_times_hours, results.pbm_events.labels);

    ax3 = nexttile(tl);
    hold(ax3, 'on');
    plot(ax3, photometry_time_hours, results.dff_result.dff_z, 'Color', [0.2 0.5 0.2]);
    yline(ax3, 0, 'k--');
    title(ax3, sprintf('%s dF/F (z-score)', edf_name), 'Interpreter', 'none');
    ylabel(ax3, signal_label_z);
    grid(ax3, 'on');
    fp_add_event_markers(ax3, event_times_hours, results.pbm_events.labels);

    ax4 = nexttile(tl);
    bar(ax4, results.transition_results.mean_per_state);
    hold(ax4, 'on');
    errorbar(ax4, 1:numel(results.transition_results.state_codes), results.transition_results.mean_per_state, ...
        results.transition_results.sem_per_state, '.k');
    set(ax4, 'XTick', 1:numel(results.transition_results.state_codes), ...
        'XTickLabel', local_state_tick_labels(results.transition_results), 'TickLabelInterpreter', 'none');
    ylabel(ax4, signal_label_percent);
    xlabel(ax4, 'Sleep State');
    title(ax4, sprintf('%s Mean Signal by State (percent)', edf_name), 'Interpreter', 'none');
    box(ax4, 'off');

    ax5 = nexttile(tl);
    bar(ax5, results.transition_results_z.mean_per_state);
    hold(ax5, 'on');
    errorbar(ax5, 1:numel(results.transition_results_z.state_codes), results.transition_results_z.mean_per_state, ...
        results.transition_results_z.sem_per_state, '.k');
    set(ax5, 'XTick', 1:numel(results.transition_results_z.state_codes), ...
        'XTickLabel', local_state_tick_labels(results.transition_results_z), 'TickLabelInterpreter', 'none');
    ylabel(ax5, signal_label_z);
    xlabel(ax5, 'Sleep State');
    title(ax5, sprintf('%s Mean Signal by State (z-score)', edf_name), 'Interpreter', 'none');
    box(ax5, 'off');

    linkaxes([ax1 ax2 ax3], 'x');
    xlabel(ax3, 'Time (hour)');
end

function labels = local_state_tick_labels(summary)
    labels = summary.state_labels;
    if isfield(summary, 'state_summary_unit') && strcmp(summary.state_summary_unit, 'bouts')
        for i = 1:numel(labels)
            labels{i} = sprintf('%s (n=%d)', labels{i}, summary.n_per_state(i));
        end
    end
end

