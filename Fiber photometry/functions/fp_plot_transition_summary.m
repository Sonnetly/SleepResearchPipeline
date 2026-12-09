function fig = fp_plot_transition_summary(results, signal_label, plot_opts)
%FP_PLOT_TRANSITION_SUMMARY Plot transition summaries from fp_analyze_transitions output.

    if nargin < 2 || isempty(signal_label)
        signal_label = results.signal_label;
    end
    if nargin < 3 || isempty(plot_opts)
        plot_opts = struct();
    end
    if ~isfield(plot_opts, 'mode') || isempty(plot_opts.mode)
        plot_opts.mode = 'all';
    end
    if ~isfield(plot_opts, 'title_prefix')
        plot_opts.title_prefix = '';
    end

    if isfield(plot_opts, 'parent') && ~isempty(plot_opts.parent)
        parent = plot_opts.parent;
        fig = ancestor(parent, 'figure');
    else
        fig = figure('Color', 'w', 'Position', [100 100 1200 800]);
        parent = fig;
    end

    switch lower(plot_opts.mode)
        case 'segmented'
            tl = tiledlayout(parent, numel(results.segmented), numel(results.per_pair), 'TileSpacing', 'compact', 'Padding', 'compact');
            local_set_title(tl, 'Segmented Transition Analysis', plot_opts.title_prefix, results);

            for s = 1:numel(results.segmented)
                for t = 1:numel(results.segmented(s).per_pair)
                    ax = nexttile(tl);
                    pair_result = results.segmented(s).per_pair(t);
                    base_color = local_transition_color(results.transition_pairs(t, 2));
                    local_plot_transition_axis(ax, results.time_axis_sec, pair_result.mean_trace, pair_result.sem_trace, ...
                        pair_result.n, signal_label, pair_result.name, base_color);
                    subtitle(ax, sprintf('%s: %.0f-%.0f min', results.segmented(s).name, ...
                        results.segmented(s).window_sec(1) / 60, results.segmented(s).window_sec(2) / 60), ...
                        'Interpreter', 'none');
                end
            end

        otherwise
            tl = tiledlayout(parent, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
            local_set_title(tl, 'Peri-Transition Analysis', plot_opts.title_prefix, results);

            for t = 1:numel(results.per_pair)
                ax = nexttile(tl);
                pair_result = results.per_pair(t);
                base_color = local_transition_color(results.transition_pairs(t, 2));
                local_plot_transition_axis(ax, results.time_axis_sec, pair_result.mean_trace, pair_result.sem_trace, ...
                    pair_result.n, signal_label, pair_result.name, base_color);
            end
    end
end

function local_set_title(tl, heading, prefix, results)
    if ~isempty(prefix)
        heading = sprintf('%s | %s', prefix, heading);
    end
    caption = {heading};
    if isfield(results, 'bout_filter')
        caption{end + 1} = results.bout_filter.label;
    end
    caption{end + 1} = 'Mean +/- SEM across transition events; n = number of events';
    sgtitle(tl, caption, 'Interpreter', 'none', 'FontSize', 13);
end

function local_plot_transition_axis(ax, time_axis_sec, mean_trace, sem_trace, n_events, signal_label, title_text, base_color)
    hold(ax, 'on');

    if n_events > 0 && ~isempty(mean_trace)
        x_fill = [time_axis_sec, fliplr(time_axis_sec)];
        y_fill = [mean_trace + sem_trace, fliplr(mean_trace - sem_trace)];
        fill(ax, x_fill, y_fill, base_color, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        plot(ax, time_axis_sec, mean_trace, 'Color', base_color, 'LineWidth', 2);
    end

    xline(ax, 0, '--k', 'LineWidth', 1.5);
    yline(ax, 0, ':k');
    xlabel(ax, 'Time from Transition (s)');
    ylabel(ax, signal_label);
    title(ax, sprintf('%s (n=%d)', title_text, n_events), 'FontWeight', 'bold', 'Interpreter', 'none');
    grid(ax, 'on');
    xlim(ax, [time_axis_sec(1) time_axis_sec(end)]);
end

function base_color = local_transition_color(post_state)
    switch post_state
        case 1
            base_color = [0.8 0.2 0.2];
        case 2
            base_color = [0.2 0.2 0.8];
        otherwise
            base_color = [0.2 0.8 0.2];
    end
end

