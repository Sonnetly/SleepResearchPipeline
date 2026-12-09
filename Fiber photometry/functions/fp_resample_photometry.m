function out = fp_resample_photometry(signal, time_raw, target_fs)
%FP_RESAMPLE_PHOTOMETRY Resample photometry signal to a target sampling rate.

    if nargin < 3 || isempty(target_fs)
        target_fs = 10;
    end

    signal = signal(:);
    time_raw = time_raw(:);
    fs_raw = 1 / mean(diff(time_raw));

    if fs_raw <= target_fs * 1.05
        out.signal_resampled = signal;
        out.time_resampled = time_raw;
        out.fs_raw = fs_raw;
        out.fs_resampled = fs_raw;
        return;
    end

    [p, q] = rat(target_fs / fs_raw);
    signal_resampled = resample(signal, p, q);
    n_out = numel(signal_resampled);
    time_resampled = time_raw(1) + (0:n_out-1)' / target_fs;

    out.signal_resampled = signal_resampled(:);
    out.time_resampled = time_resampled(:);
    out.fs_raw = fs_raw;
    out.fs_resampled = target_fs;
end
