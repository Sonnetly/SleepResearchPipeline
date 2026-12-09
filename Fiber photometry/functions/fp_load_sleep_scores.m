function [scores, timing] = fp_load_sleep_scores(score_file, range_spec)
%FP_LOAD_SLEEP_SCORES Read scores and exported epoch-start timestamps.
%   Explicit cells avoid treating a text-valued first score as a heading.
%   E11 (heading) and E12 (first epoch) both retain the first epoch.
%   Date/Time anchor the local clock. Time Stamp preserves subsecond precision
%   only after reconciling its whole-minute zone offset with that clock.
    if nargin < 2 || isempty(range_spec), range_spec = 'E12'; end
    token = regexp(upper(char(range_spec)), '^([A-Z]+)(\d+)(?::([A-Z]+)(\d+))?$', 'tokens', 'once');
    if isempty(token)
        error('fp:ScoreRange', 'Use a cell or single-column range, e.g. E11 or E12:E2173.');
    end
    col = 0;
    for ch = token{1}
        col = 26 * col + double(ch) - double('A') + 1;
    end
    first_row = str2double(token{2});
    last_row = Inf;
    if numel(token) >= 4 && ~isempty(token{3})
        if ~strcmp(token{1}, token{3})
            error('fp:ScoreRange', 'Select exactly one score column.');
        end
        last_row = str2double(token{4});
    end
    fprintf('Loading scoring file: %s\n', score_file);
    [~, ~, ext] = fileparts(score_file);
    if any(strcmpi(ext, {'.tsv', '.txt'}))
        % Metadata may contain thousands of trailing tabs. Keep needed columns.
        lines = readlines(score_file);
        cells = cell(numel(lines), max(5, col));
        for r = 1:numel(lines)
            fields = split(lines(r), sprintf('\t'));
            n = min(numel(fields), size(cells, 2));
            cells(r, 1:n) = cellstr(strtrim(fields(1:n)))';
        end
    else
        cells = readcell(score_file);
    end
    if size(cells, 2) < col
        error('fp:ScoreRange', 'Selected score column does not exist in %s.', score_file);
    end
    header = [];
    if size(cells, 2) >= 4
        for r = 1:min(100, size(cells, 1))
            if strcmpi(strtrim(string(cells{r, 4})), 'Time from Start')
                header = r;
                break;
            end
        end
    end
    if ~isempty(header), first_row = max(first_row, header + 1); end
    rows = (first_row:min(last_row, size(cells, 1)))';
    timing = struct('start_datetime', NaT, 'elapsed_sec', [], 'source_rows', rows);
    if ~isempty(header)
        elapsed = cellfun(@local_number, cells(rows, 4));
        % Remove trailing blank lines only, never an epoch inside the data.
        last = find(isfinite(elapsed), 1, 'last');
        rows = rows(1:last);
        elapsed = elapsed(1:last);
        if isempty(rows) || any(~isfinite(elapsed)) || any(diff(elapsed) <= 0)
            error('fp:ScoreTimes', 'Score epoch times are empty, missing or not strictly increasing.');
        end
        timing.start_datetime = local_datetime(cells{rows(1), 1}, cells{rows(1), 2});
        timing.timestamp_precision = 'displayed clock';
        if strcmpi(strtrim(string(cells{header, 3})), 'Time Stamp')
            stamps = cellfun(@local_number, cells(rows, 3));
            if all(isfinite(stamps)) && all(abs((stamps-stamps(1))*86400 - (elapsed-elapsed(1))) < 0.002)
                stamp_start = datetime(stamps(1), 'ConvertFrom', 'excel');
                zone_minutes = round(seconds(timing.start_datetime - stamp_start) / 60);
                precise_start = stamp_start + minutes(zone_minutes);
                % Export Date/Time may truncate or round to whole seconds.
                if abs(seconds(precise_start - timing.start_datetime)) < 1.001
                    timing.start_datetime = precise_start;
                    timing.timestamp_precision = 'Time Stamp (local clock reconciled)';
                    timing.timestamp_clock_offset_min = zone_minutes;
                end
            end
        end
        timing.elapsed_sec = elapsed - elapsed(1);
    end
    scores = cellfun(@local_number, cells(rows, col));
    scores = round(scores(:));
    scores(~isfinite(scores)) = 0; % Unknown epoch stays in place.
    if isempty(scores)
        error('fp:EmptyScores', 'No score epochs were read from %s.', score_file);
    end
    timing.source_rows = rows;
end

function value = local_number(cell_value)
    if isnumeric(cell_value) && isscalar(cell_value)
        value = double(cell_value);
    else
        value = str2double(string(cell_value));
        if isempty(value), value = NaN; end
    end
end

function value = local_datetime(date_value, time_value)
    if isdatetime(date_value)
        day = dateshift(date_value, 'start', 'day');
    elseif isnumeric(date_value)
        day = dateshift(datetime(date_value, 'ConvertFrom', 'excel'), 'start', 'day');
    else
        day = datetime(strtrim(string(date_value)), 'InputFormat', 'MM/dd/yyyy');
    end
    if isduration(time_value)
        clock = time_value;
    elseif isdatetime(time_value)
        clock = timeofday(time_value);
    elseif isnumeric(time_value)
        clock = seconds(mod(time_value, 1) * 86400);
    else
        clock = duration(strtrim(string(time_value)), 'InputFormat', 'hh:mm:ss');
    end
    value = day + clock;
    if isnat(value)
        error('fp:ScoreTimes', 'Cannot read Date/Time of the first score epoch.');
    end
end
