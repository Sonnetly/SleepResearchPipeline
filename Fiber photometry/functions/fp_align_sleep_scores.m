function timing = fp_align_sleep_scores(timing, edf_info, epoch_len_sec, n_scores, start_override)
%FP_ALIGN_SLEEP_SCORES Put each score epoch on the EDF-relative time axis.
%   Positive offset means scoring starts AFTER EDF. Keep negative starts:
%   an epoch that straddles EDF zero still labels its overlapping samples.
%   start_override is only needed for files without exported Date/Time.
    if nargin < 5, start_override = []; end
    if isprop(edf_info, 'StartDateTime') || isfield(edf_info, 'StartDateTime')
        edf_start = edf_info.StartDateTime;
    else
        edf_start = datetime(string(edf_info.StartDate), 'InputFormat', 'dd.MM.yy') ...
            + duration(strrep(string(edf_info.StartTime), '.', ':'), 'InputFormat', 'hh:mm:ss');
    end
    source = 'exported Date/Time + Time from Start';
    if isfield(timing, 'timestamp_precision')
        source = [source ' / ' timing.timestamp_precision];
    end
    if ~isempty(start_override)
        if isdatetime(start_override)
            score_start = start_override;
        else
            if ~isduration(start_override)
                start_override = duration(string(start_override), 'InputFormat', 'hh:mm:ss');
            end
            % Clock-only overrides refer to the nearest day to EDF start.
            offset = mod(seconds(start_override - timeofday(edf_start)) + 43200, 86400) - 43200;
            score_start = edf_start + seconds(offset);
        end
        source = 'cfg.score_start_clock override';
    elseif ~isnat(timing.start_datetime)
        score_start = timing.start_datetime;
    else
        error('fp:MissingScoreClock', ['Score timestamps are missing. Set cfg.score_start_clock ' ...
            'to the actual start time of the first selected score epoch.']);
    end
    elapsed = timing.elapsed_sec;
    if isempty(elapsed), elapsed = (0:n_scores-1)' * epoch_len_sec; end
    if numel(elapsed) ~= n_scores || any(abs(diff(elapsed) - epoch_len_sec) > 1e-4)
        error('fp:ScoreEpochMismatch', ['Exported score spacing does not match cfg.epoch_len_sec. ' ...
            'Check epoch length and missing/duplicate rows.']);
    end
    timing.start_datetime = score_start;
    timing.edf_start_datetime = edf_start;
    timing.offset_sec = seconds(score_start - edf_start);
    timing.time_sec = timing.offset_sec + elapsed(:);
    timing.end_sec = timing.time_sec(end) + epoch_len_sec;
    timing.source = source;
end
