function events = fp_resolve_event_times(edf_start_clock, event_cfg)
%FP_RESOLVE_EVENT_TIMES Convert configured event times into EDF-relative seconds.

    events = struct('times_sec', [], 'labels', {{}});

    if nargin < 2 || isempty(event_cfg)
        return;
    end

    times_sec = [];
    labels = {};

    if isfield(event_cfg, 'times_sec') && ~isempty(event_cfg.times_sec)
        times_sec = event_cfg.times_sec(:)';
    elseif isfield(event_cfg, 'clock_times') && ~isempty(event_cfg.clock_times)
        clock_times = event_cfg.clock_times;
        if ~iscell(clock_times)
            clock_times = num2cell(clock_times);
        end

        times_sec = nan(1, numel(clock_times));
        for i = 1:numel(clock_times)
            current_clock = local_to_duration(clock_times{i});
            times_sec(i) = seconds(current_clock - edf_start_clock);
        end
    end

    if isfield(event_cfg, 'labels') && ~isempty(event_cfg.labels)
        labels = event_cfg.labels;
    end

    if isempty(labels) && ~isempty(times_sec)
        labels = arrayfun(@(i) sprintf('Event %d', i), 1:numel(times_sec), 'UniformOutput', false);
    end

    events.times_sec = times_sec;
    events.labels = labels;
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
        value = char(string(value));
        value = strtrim(value);
        if contains(value, '.')
            value = strrep(value, '.', ':');
        end
        out = duration(value, 'InputFormat', 'hh:mm:ss');
        return;
    end

    error('Unsupported event clock type: %s', class(value));
end
