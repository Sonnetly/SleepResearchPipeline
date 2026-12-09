function data = fp_load_edf_eeg_emg(rawfile, eeg_selector, emg_selector, target_fs)
%FP_LOAD_EDF_EEG_EMG Read EEG/EMG channels from EDF and resample if needed.

    if nargin < 2 || isempty(eeg_selector)
        eeg_selector = 1;
    end
    if nargin < 3 || isempty(emg_selector)
        emg_selector = 2;
    end
    if nargin < 4 || isempty(target_fs)
        target_fs = 400;
    end

    data.info = edfinfo(rawfile);
    [timetable_data, annotations] = edfread(rawfile);
    data.annotations = annotations;

    % edfread should return a timetable; if it returns a struct (third-party
    % edfread on the path instead of the Signal Processing Toolbox built-in),
    % surface a clear diagnostic error.
    if isstruct(timetable_data)
        error(['edfread returned a struct instead of a timetable. ' ...
               'A third-party edfread may be shadowing the built-in. ' ...
               'Run "which edfread" in MATLAB to check. ' ...
               'Remove the third-party version from the path or install the Signal Processing Toolbox.']);
    end

    data.variable_names = timetable_data.Properties.VariableNames;

    [eeg_col, eeg_label] = local_resolve_channel_selector(timetable_data, eeg_selector);
    [emg_col, emg_label] = local_resolve_channel_selector(timetable_data, emg_selector);

    eeg_temp = timetable_data{:, eeg_col};
    emg_temp = timetable_data{:, emg_col};

    eeg_raw = local_to_column_vector(eeg_temp);
    emg_raw = local_to_column_vector(emg_temp);

    rec_dur = seconds(data.info.DataRecordDuration);
    eeg_fs_raw = data.info.NumSamples(eeg_col) / rec_dur;
    emg_fs_raw = data.info.NumSamples(emg_col) / rec_dur;

    if abs(eeg_fs_raw - emg_fs_raw) > 1e-6
        eeg_res = local_resample_channel(eeg_raw, eeg_fs_raw, target_fs);
        emg_res = local_resample_channel(emg_raw, emg_fs_raw, target_fs);
        fs = target_fs;
    elseif eeg_fs_raw > target_fs
        eeg_res = local_resample_channel(eeg_raw, eeg_fs_raw, target_fs);
        emg_res = local_resample_channel(emg_raw, emg_fs_raw, target_fs);
        fs = target_fs;
    else
        eeg_res = eeg_raw;
        emg_res = emg_raw;
        fs = eeg_fs_raw;
    end

    data.eeg_raw = eeg_raw;
    data.emg_raw = emg_raw;
    data.eeg_res = eeg_res;
    data.emg_res = emg_res;
    data.original_fs_eeg = eeg_fs_raw;
    data.original_fs_emg = emg_fs_raw;
    data.fs = fs;
    data.eeg_col = eeg_col;
    data.emg_col = emg_col;
    data.eeg_label = eeg_label;
    data.emg_label = emg_label;
end

function vector = local_to_column_vector(channel_data)
    if iscell(channel_data)
        vector = cell2mat(channel_data);
    else
        vector = double(channel_data);
    end

    vector = real(vector(:));
end

function out = local_resample_channel(signal, fs_in, fs_out)
    if abs(fs_in - fs_out) <= 1e-6
        out = signal(:);
        return;
    end

    [p, q] = rat(fs_out / fs_in);
    out = resample(signal(:), p, q);
end

function [col_idx, channel_label] = local_resolve_channel_selector(timetable_data, selector)
    var_names = timetable_data.Properties.VariableNames;

    if isnumeric(selector)
        col_idx = selector;
        if col_idx < 1 || col_idx > width(timetable_data)
            error('Requested EDF channel index %d is out of range.', col_idx);
        end
        channel_label = var_names{col_idx};
        return;
    end

    selector = char(string(selector));
    selector_norm = matlab.lang.makeValidName(selector);
    selector_compact = regexprep(lower(selector), '[^a-z0-9]', '');

    match_idx = find(strcmpi(var_names, selector) | strcmpi(var_names, selector_norm), 1);
    if isempty(match_idx)
        compact_names = cellfun(@(name) regexprep(lower(name), '[^a-z0-9]', ''), var_names, 'UniformOutput', false);
        match_idx = find(strcmp(compact_names, selector_compact), 1);
    end

    if isempty(match_idx)
        error('Could not find EDF channel "%s". Available channels: %s', selector, strjoin(var_names, ', '));
    end

    col_idx = match_idx;
    channel_label = var_names{col_idx};
end
