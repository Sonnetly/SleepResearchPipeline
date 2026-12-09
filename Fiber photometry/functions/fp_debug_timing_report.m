function timing_report = fp_debug_timing_report(cfg, alignment, pbm_events, score_timing)
%FP_DEBUG_TIMING_REPORT Summarize EDF, photometry, and configured event clocks.

    timing_report = struct();
    timing_report.edf_start_clock = alignment.edf_start_clock;
    timing_report.photometry_start_clock = alignment.photometry_start_clock;
    timing_report.offset_sec = alignment.offset_sec;
    timing_report.events = struct('label', {}, 'clock_time', {}, 'relative_sec', {}, 'relative_hour', {});

    fprintf('\n=== Timing Debug Report ===\n');
    fprintf('EDF start clock: %s\n', char(string(alignment.edf_start_clock)));
    fprintf('Photometry start clock: %s\n', char(string(alignment.photometry_start_clock)));
    fprintf('EDF minus photometry offset: %.1f sec\n', alignment.offset_sec);
    if nargin >= 4
        timing_report.scores = score_timing;
        score_start = score_timing.start_datetime;
        score_start.Format = 'yyyy-MM-dd HH:mm:ss.SSS';
        fprintf('Score first epoch: %s (%s)\n', char(string(score_start)), score_timing.source);
        fprintf('Score minus EDF offset: %+.3f sec | coverage [%.3f, %.3f) sec\n', ...
            score_timing.offset_sec, score_timing.time_sec(1), score_timing.end_sec);
    end

    n_events = numel(pbm_events.times_sec);
    if n_events == 0
        fprintf('No PBM events configured.\n');
        fprintf('===========================\n\n');
        return;
    end

    for i = 1:n_events
        event_label = local_get_label(pbm_events.labels, i);
        event_rel_sec = pbm_events.times_sec(i);
        event_rel_hour = event_rel_sec / 3600;

        event_clock = NaT;
        if isfield(cfg, 'pbm') && isfield(cfg.pbm, 'clock_times') && numel(cfg.pbm.clock_times) >= i
            event_clock = local_to_duration(cfg.pbm.clock_times(i));
        end

        timing_report.events(i).label = event_label;
        timing_report.events(i).clock_time = event_clock;
        timing_report.events(i).relative_sec = event_rel_sec;
        timing_report.events(i).relative_hour = event_rel_hour;

        if isduration(event_clock)
            fprintf('Event %d [%s]: clock=%s | EDF-relative=%.1f sec (%.3f h)\n', ...
                i, event_label, char(string(event_clock)), event_rel_sec, event_rel_hour);
        else
            fprintf('Event %d [%s]: EDF-relative=%.1f sec (%.3f h)\n', ...
                i, event_label, event_rel_sec, event_rel_hour);
        end
    end

    fprintf('===========================\n\n');
end

function label = local_get_label(labels, idx)
    if isempty(labels) || numel(labels) < idx || isempty(labels{idx})
        label = sprintf('Event %d', idx);
    else
        label = labels{idx};
    end
end

function out = local_to_duration(value)
    if isduration(value)
        out = value;
        return;
    end

    if isdatetime(value)
        out = timeofday(value);
        return;
    end

    if isstring(value) || ischar(value)
        out = duration(char(string(value)), 'InputFormat', 'hh:mm:ss');
        return;
    end

    error('Unsupported clock type: %s', class(value));
end
