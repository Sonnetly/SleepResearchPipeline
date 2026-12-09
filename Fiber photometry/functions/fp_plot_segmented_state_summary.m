function fig = fp_plot_segmented_state_summary(transition_results, signal_label, plot_opts)
%FP_PLOT_SEGMENTED_STATE_SUMMARY Plot mean signal by state for early/middle/late windows.

    if nargin < 2 || isempty(signal_label)
        signal_label = transition_results.signal_label;
    end
    if nargin < 3 || isempty(plot_opts)
        plot_opts = struct();
    end
    if ~isfield(plot_opts, 'title_prefix')
        plot_opts.title_prefix = '';
    end

    if isfield(plot_opts, 'parent') && ~isempty(plot_opts.parent)
        parent = plot_opts.parent;
        fig = ancestor(parent, 'figure');
    else
        fig = figure('Color', 'w', 'Position', [120 120 1200 500]);
        parent = fig;
    end

    tl = tiledlayout(parent, 1, numel(transition_results.segmented), 'TileSpacing', 'compact', 'Padding', 'compact');
    heading = 'Mean Signal by State (Segmented)';
    if ~isempty(plot_opts.title_prefix)
        heading = sprintf('%s | %s', plot_opts.title_prefix, heading);
    end
    caption = {heading};
    if isfield(transition_results, 'bout_filter')
        caption{end + 1} = transition_results.bout_filter.label;
        caption{end + 1} = transition_results.state_summary_label;
    end
    sgtitle(tl, caption, 'Interpreter', 'none', 'FontSize', 13);

    for s = 1:numel(transition_results.segmented)
        seg = transition_results.segmented(s);
        ax = nexttile(tl);
        bar(ax, seg.mean_per_state);
        hold(ax, 'on');
        errorbar(ax, 1:numel(transition_results.state_codes), seg.mean_per_state, seg.sem_per_state, '.k');
        tick_labels = transition_results.state_labels;
        if isfield(transition_results, 'state_summary_unit') && strcmp(transition_results.state_summary_unit, 'bouts')
            for i = 1:numel(tick_labels)
                tick_labels{i} = sprintf('%s (%d)', tick_labels{i}, seg.n_per_state(i));
            end
        end
        set(ax, 'XTick', 1:numel(transition_results.state_codes), ...
            'XTickLabel', tick_labels, 'TickLabelInterpreter', 'none');
        ylabel(ax, signal_label);
        if isfield(transition_results, 'state_summary_unit') && strcmp(transition_results.state_summary_unit, 'bouts')
            xlabel(ax, 'Sleep State (bout count)');
        else
            xlabel(ax, 'Sleep State');
        end
        title(ax, sprintf('%s\n%.0f-%.0f min', seg.name, seg.window_sec(1) / 60, seg.window_sec(2) / 60), ...
            'Interpreter', 'none');
        box(ax, 'off');
    end
end

