function fig = fp_plot_integrated_summary(scores, epoch_len_sec, eeg_features, dff_result, pbm_events, plot_opts)
%FP_PLOT_INTEGRATED_SUMMARY Plot hypnogram, EEG/EMG features, and dF/F.

    if nargin < 5 || isempty(pbm_events)
        pbm_events = struct('times_sec', [], 'labels', {{}});
    end
    if nargin < 6 || isempty(plot_opts)
        plot_opts = struct();
    end
    if ~isfield(plot_opts, 'title_prefix')
        plot_opts.title_prefix = '';
    end

    changes = find(diff(scores) ~= 0);
    starts = [1; changes + 1];
    ends = [changes; length(scores)];
    states = scores(starts);
    t_hypno = (0:length(scores) - 1) * epoch_len_sec;
    if isfield(plot_opts, 'score_times_sec') && ~isempty(plot_opts.score_times_sec)
        t_hypno = plot_opts.score_times_sec(:)';
    end
    t_hypno_hours = t_hypno / 3600;

    color_wake = [1.00, 0.85, 0.85];
    color_nrem = [0.85, 0.85, 1.00];
    color_rem = [0.85, 1.00, 0.85];

    if isfield(dff_result, 'time_aligned')
        photometry_time = dff_result.time_aligned;
    else
        photometry_time = dff_result.time_1hz;
    end
    photometry_time_hours = photometry_time / 3600;
    t_signal_hours = eeg_features.t_signal / 3600;
    t_spec_hours = eeg_features.t_spec / 3600;
    event_times_hours = pbm_events.times_sec / 3600;

    if isfield(plot_opts, 'parent') && ~isempty(plot_opts.parent)
        parent = plot_opts.parent;
        tl = tiledlayout(parent, 5, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
        fig = ancestor(parent, 'figure');
    else
        fig = figure('Position', [50 50 1000 1000], 'Color', 'w', ...
            'Name', 'Fiber Photometry Integrated Summary');
        tl = tiledlayout(fig, 5, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    end

    if ~isempty(plot_opts.title_prefix)
        sgtitle(tl, sprintf('%s | Integrated Summary', plot_opts.title_prefix), 'Interpreter', 'none');
    end

    ax1 = nexttile(tl);
    hold(ax1, 'on');
    draw_background_patches(ax1, starts, ends, states, t_hypno_hours, epoch_len_sec / 3600, 0.5, 3.5, ...
        color_wake, color_nrem, color_rem, 1.0);
    stairs(ax1, [t_hypno_hours, t_hypno_hours(end) + epoch_len_sec / 3600], ...
        [scores(:); scores(end)], 'k', 'LineWidth', 1.5);
    ylabel(ax1, 'Stage');
    title(ax1, 'Hypnogram', 'Interpreter', 'none');
    set(ax1, 'YDir', 'reverse', 'YTick', [1 2 3], 'YTickLabel', {'Wake', 'NREM', 'REM'});
    ylim(ax1, [0.5 3.5]);
    xticklabels(ax1, {});
    xlim(ax1, [0 max(t_signal_hours)]);
    fp_add_event_markers(ax1, event_times_hours, pbm_events.labels);

    ax2 = nexttile(tl);
    imagesc(ax2, t_spec_hours, eeg_features.f, 10 * log10(eeg_features.p));
    axis(ax2, 'xy');
    ylim(ax2, [0 30]);
    colormap(ax2, 'jet');
    clim(ax2, [0 40]);
    ylabel(ax2, 'Freq (Hz)');
    title(ax2, 'EEG Spectrogram', 'Interpreter', 'none');
    xticklabels(ax2, {});
    fp_add_event_markers(ax2, event_times_hours, pbm_events.labels);

    ax3 = nexttile(tl);
    hold(ax3, 'on');
    draw_background_patches(ax3, starts, ends, states, t_hypno_hours, epoch_len_sec / 3600, -500, 500, ...
        color_wake, color_nrem, color_rem, 0.5);
    plot(ax3, t_signal_hours, eeg_features.emg_filtered, 'k', 'LineWidth', 0.1);
    ylabel(ax3, 'EMG');
    ylim(ax3, [-500 500]);
    xticklabels(ax3, {});
    fp_add_event_markers(ax3, event_times_hours, pbm_events.labels);

    ax4 = nexttile(tl);
    hold(ax4, 'on');
    ratio_max = max(eeg_features.td_ratio_smooth) * 1.1;
    draw_background_patches(ax4, starts, ends, states, t_hypno_hours, epoch_len_sec / 3600, 0, ratio_max, ...
        color_wake, color_nrem, color_rem, 0.5);
    plot(ax4, t_spec_hours, eeg_features.td_ratio_smooth, 'Color', [0.6 0.4 0.2], 'LineWidth', 1.5);
    yline(ax4, 1, 'r--', 'LineWidth', 1.5);
    ylabel(ax4, '\theta / \delta');
    ylim(ax4, [0 ratio_max]);
    xticklabels(ax4, {});
    fp_add_event_markers(ax4, event_times_hours, pbm_events.labels);

    ax5 = nexttile(tl);
    hold(ax5, 'on');
    if isempty(dff_result.dff_percent) || isempty(photometry_time)
        error('Photometry trace is empty after alignment/trimming, so the integrated summary cannot be plotted.');
    end
    grab_min = min(dff_result.dff_percent) * 1.1;
    grab_max = max(dff_result.dff_percent) * 1.1;
    draw_background_patches(ax5, starts, ends, states, t_hypno_hours, epoch_len_sec / 3600, grab_min, grab_max, ...
        color_wake, color_nrem, color_rem, 0.5);
    plot(ax5, photometry_time_hours, dff_result.dff_percent, 'b');
    yline(ax5, 0, '--k');
    ylabel(ax5, 'GRAB \DeltaF/F (%)');
    xlabel(ax5, 'Time (hour)');
    ylim(ax5, [grab_min grab_max]);
    fp_add_event_markers(ax5, event_times_hours, pbm_events.labels);

    linkaxes([ax1, ax2, ax3, ax4, ax5], 'x');
    xlim(ax5, [0 max(t_signal_hours)]);
end

function draw_background_patches(ax, starts, ends, states, t_hypno, epoch_len_hours, y_min, y_max, color_wake, color_nrem, color_rem, alpha_value)
    for i = 1:length(starts)
        current_state = states(i);
        t_start = t_hypno(starts(i));
        t_end = t_hypno(ends(i)) + epoch_len_hours;

        switch current_state
            case 1
                bg_color = color_wake;
            case 2
                bg_color = color_nrem;
            case 3
                bg_color = color_rem;
            otherwise
                bg_color = [1 1 1];
        end

        if current_state >= 1 && current_state <= 3
            patch(ax, [t_start t_end t_end t_start], [y_min y_min y_max y_max], ...
                bg_color, 'EdgeColor', 'none', 'FaceAlpha', alpha_value);
        end
    end
end
