function data = fp_load_photometry_csv(file_real, file_iso)
%FP_LOAD_PHOTOMETRY_CSV Load photometry CSV exports and align 405/465 on time.

    if nargin < 2
        file_iso = [];
    end

    real_data = readmatrix(file_real, 'NumHeaderLines', 1);
    [real_signal, real_time] = local_extract_trace(real_data, file_real);

    data.real_signal = real_signal;
    data.time_raw = real_time;
    data.real_time_raw = real_time;
    data.iso_time_raw = [];

    if nargin >= 2 && ~isempty(file_iso)
        iso_data = readmatrix(file_iso, 'NumHeaderLines', 1);
        [iso_signal, iso_time] = local_extract_trace(iso_data, file_iso);
        [aligned_time, aligned_real, aligned_iso] = local_align_traces(real_time, real_signal, iso_time, iso_signal, file_real, file_iso);

        data.real_signal = aligned_real;
        data.iso_signal = aligned_iso;
        data.time_raw = aligned_time;
        data.real_time_raw = real_time;
        data.iso_time_raw = iso_time;
    else
        data.iso_signal = [];
    end

    data.file_real = file_real;
    data.file_iso = file_iso;
end

function [signal, time_raw] = local_extract_trace(raw_matrix, file_path)
    if size(raw_matrix, 2) < 2
        error('Photometry file %s must contain at least two columns: signal and time.', file_path);
    end

    signal = raw_matrix(:, 1);
    time_raw = raw_matrix(:, 2);

    valid_mask = isfinite(signal) & isfinite(time_raw);
    signal = signal(valid_mask);
    time_raw = time_raw(valid_mask);

    [time_raw, unique_idx] = unique(time_raw(:), 'stable');
    signal = signal(unique_idx);

    if numel(time_raw) < 2
        error('Photometry file %s does not contain enough valid samples.', file_path);
    end

    if any(diff(time_raw) <= 0)
        error('Photometry time column in %s must be strictly increasing.', file_path);
    end

    signal = signal(:);
    time_raw = time_raw(:);
end

function [time_common, real_signal, iso_signal] = local_align_traces(real_time, real_signal, iso_time, iso_signal, file_real, file_iso)
    sample_tol = max([1e-6, median(diff(real_time), 'omitnan') * 0.25, median(diff(iso_time), 'omitnan') * 0.25]);

    if numel(real_time) == numel(iso_time) && all(abs(real_time - iso_time) <= sample_tol)
        time_common = real_time;
        return;
    end

    overlap_start = max(real_time(1), iso_time(1));
    overlap_end = min(real_time(end), iso_time(end));
    if overlap_end <= overlap_start
        error(['Photometry files do not overlap in time. ' ...
               'Real: %s, Iso: %s'], file_real, file_iso);
    end

    overlap_mask = real_time >= overlap_start & real_time <= overlap_end;
    time_common = real_time(overlap_mask);
    real_signal = real_signal(overlap_mask);

    iso_signal = interp1(iso_time, iso_signal, time_common, 'linear');
    valid_mask = isfinite(iso_signal) & isfinite(real_signal);
    time_common = time_common(valid_mask);
    real_signal = real_signal(valid_mask);
    iso_signal = iso_signal(valid_mask);

    if numel(time_common) < 2
        error(['Aligned photometry overlap between %s and %s is too short ' ...
               'after time matching.'], file_real, file_iso);
    end
end
