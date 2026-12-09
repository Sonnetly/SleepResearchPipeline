function [photometry, info] = fp_remove_dropout_spikes(photometry, spike_cfg)
%FP_REMOVE_DROPOUT_SPIKES Detect and repair dropout spikes on the raw traces.
%
%   Dropouts are narrow excursions (often a handful of samples at the raw
%   acquisition rate) caused by momentary loss of fiber coupling. They must be
%   removed BEFORE resampling, otherwise decimation smears each spike across
%   neighbouring output samples. A sample flagged on either channel is repaired
%   on both, because the two traces share the same timebase.

    if nargin < 2 || isempty(spike_cfg)
        spike_cfg = struct();
    end

    spike_cfg = local_defaults(spike_cfg);

    info = struct();
    info.config = spike_cfg;
    info.enabled = spike_cfg.enabled;
    info.n_seed = 0;
    info.n_removed = 0;
    info.fraction_removed = 0;
    info.per_channel = struct('real', 0, 'iso', 0);

    if ~spike_cfg.enabled
        return;
    end

    time_raw = photometry.time_raw(:);
    if numel(time_raw) < 10
        return;
    end

    fs = 1 / median(diff(time_raw), 'omitnan');
    med_win = max(3, round(spike_cfg.median_window_sec * fs));
    if mod(med_win, 2) == 0
        med_win = med_win + 1;
    end
    pad_samples = max(0, round(spike_cfg.pad_sec * fs));

    bad_mask = false(size(time_raw));

    [mask_real, n_real] = local_flag(photometry.real_signal, med_win, spike_cfg.mad_thresh);
    bad_mask = bad_mask | mask_real;
    info.per_channel.real = n_real;

    has_iso = isfield(photometry, 'iso_signal') && ~isempty(photometry.iso_signal);
    if has_iso
        [mask_iso, n_iso] = local_flag(photometry.iso_signal, med_win, spike_cfg.mad_thresh);
        bad_mask = bad_mask | mask_iso;
        info.per_channel.iso = n_iso;
    end

    info.n_seed = nnz(bad_mask);

    if pad_samples > 0 && any(bad_mask)
        bad_mask = movmax(double(bad_mask), 2 * pad_samples + 1) > 0;
    end

    if ~any(bad_mask)
        return;
    end

    if all(bad_mask)
        warning('Dropout detection flagged every sample. Skipping spike repair.');
        return;
    end

    photometry.real_signal = local_repair(photometry.real_signal, bad_mask);
    if has_iso
        photometry.iso_signal = local_repair(photometry.iso_signal, bad_mask);
    end

    info.n_removed = nnz(bad_mask);
    info.fraction_removed = info.n_removed / numel(bad_mask);
    info.mask = bad_mask;
    photometry.spike_mask = bad_mask;
end

function spike_cfg = local_defaults(spike_cfg)
    defaults = struct( ...
        'enabled', true, ...
        'mad_thresh', 6, ...
        'median_window_sec', 1, ...
        'pad_sec', 0.25);

    names = fieldnames(defaults);
    for i = 1:numel(names)
        if ~isfield(spike_cfg, names{i}) || isempty(spike_cfg.(names{i}))
            spike_cfg.(names{i}) = defaults.(names{i});
        end
    end
end

function [mask, n_flagged] = local_flag(signal, med_win, mad_thresh)
    signal = signal(:);
    local_level = movmedian(signal, med_win, 'omitnan');
    resid = signal - local_level;
    robust_sd = 1.4826 * median(abs(resid - median(resid, 'omitnan')), 'omitnan');

    if ~isfinite(robust_sd) || robust_sd <= 0
        mask = false(size(signal));
        n_flagged = 0;
        return;
    end

    mask = abs(resid) > mad_thresh * robust_sd;
    n_flagged = nnz(mask);
end

function signal = local_repair(signal, bad_mask)
    signal = signal(:);
    idx = (1:numel(signal))';
    signal(bad_mask) = interp1(idx(~bad_mask), signal(~bad_mask), idx(bad_mask), 'linear', 'extrap');
end
