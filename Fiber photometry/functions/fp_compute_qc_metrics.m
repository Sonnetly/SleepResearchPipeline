function qc = fp_compute_qc_metrics(dff_result, transition_results, real_rs, iso_rs, opts)
%FP_COMPUTE_QC_METRICS Model-free signal checks on a processed recording.
%
%   The decisive number here is computed WITHOUT the bleach model and WITHOUT
%   the isosbestic regression: the raw 465 is detrended with a wide moving
%   median and Wake is compared to NREM. Adenosine is higher in wake, so that
%   contrast is a positive control on the recording itself. If it is absent
%   here the recording has no state signal; if it is present here but absent
%   downstream, the processing is eating it.
%
%   The same number on the 405 channel is the specificity control. 405 is
%   isosbestic, so any contrast it shows is artifact, and the 465 contrast
%   only counts as signal when it clears that level by a wide margin.
%
%   A third check catches the failure the contrast can miss: when detrended
%   465 and detrended 405 move together, the functional channel is reporting
%   the same optical fluctuations as the isosbestic one and carries no
%   sensor-specific signal - however clean and bright it looks.
%
%   THE DETREND IS FOR QC ONLY. A sliding baseline this narrow suppresses
%   genuinely slow structure, which is exactly what the real analysis has to
%   keep, so none of these numbers feed the analysis. They decide whether a
%   recording is worth analysing at all, which is a question to settle before
%   looking at any manipulation effect.
%
%   opts fields (all optional):
%     detrend_sec        - moving-median width, sec (default 1800). Must be
%                          well above the bout length or bouts get flattened.
%     min_contrast_pct   - 465 Wake-NREM contrast required to pass (1.5)
%     min_contrast_ratio - required 465/405 contrast ratio (3)
%     max_channel_corr   - detrended corr(465, 405) above which the 465
%                          channel is judged to carry no unique signal (0.9)

    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    defaults = struct( ...
        'detrend_sec', 1800, ...
        'min_contrast_pct', 1.5, ...
        'min_contrast_ratio', 3, ...
        'max_channel_corr', 0.9);
    names = fieldnames(defaults);
    for i = 1:numel(names)
        if ~isfield(opts, names{i}) || isempty(opts.(names{i}))
            opts.(names{i}) = defaults.(names{i});
        end
    end

    qc = struct();
    qc.criteria = opts;
    qc.detrend_sec = opts.detrend_sec;

    if ~isfield(dff_result, 'raw_real') || isempty(dff_result.raw_real)
        qc.available = false;
        qc.note = 'No raw 465 trace on the dff result; QC skipped.';
        return;
    end
    qc.available = true;

    % ---- the analysis window, as the state analysis saw it ----------------
    n = min(numel(transition_results.time_1hz), numel(dff_result.raw_real));
    t  = transition_results.time_1hz(1:n);
    st = transition_results.stages_1hz(1:n);
    rr = dff_result.raw_real(1:n);
    rr = rr(:);

    % Detrend inside each artifact-clean chunk, so a median window never
    % straddles a removed gap and splices unrelated levels together.
    if isfield(dff_result, 'chunk_id') && numel(dff_result.chunk_id) >= n
        cid = dff_result.chunk_id(1:n);
    else
        cid = ones(n, 1);
    end

    fs = 1;
    if isstruct(real_rs) && isfield(real_rs, 'fs_resampled') && ~isempty(real_rs.fs_resampled)
        fs = real_rs.fs_resampled;
    end
    w = max(3, round(opts.detrend_sec * fs));
    qc.detrend_samples = w;

    rr_d = local_detrend_pct(rr, cid, w);

    wake_code = transition_results.state_codes(1);
    nrem_code = transition_results.state_codes(2);
    is_w = st(:) == wake_code & isfinite(rr_d);
    is_n = st(:) == nrem_code & isfinite(rr_d);

    qc.n_wake_sec = nnz(is_w);
    qc.n_nrem_sec = nnz(is_n);
    qc.contrast_465 = mean(rr_d(is_w)) - mean(rr_d(is_n));

    qc.p_contrast = NaN;
    try
        [~, qc.p_contrast] = ttest2(rr_d(is_w), rr_d(is_n), 'Vartype', 'unequal');
    catch
        % Statistics toolbox missing: the contrast itself still stands.
    end

    % ---- the 405 specificity control --------------------------------------
    has_iso = isfield(dff_result, 'raw_iso') && numel(dff_result.raw_iso) >= n;
    qc.has_iso = has_iso;
    qc.contrast_405 = NaN;
    qc.contrast_ratio = NaN;
    qc.channel_corr = NaN;

    if has_iso
        ri = dff_result.raw_iso(1:n);
        ri_d = local_detrend_pct(ri(:), cid, w);
        qc.contrast_405 = mean(ri_d(is_w), 'omitnan') - mean(ri_d(is_n), 'omitnan');

        % Floor the denominator: a 405 contrast of essentially zero must not
        % turn a negligible 465 contrast into an impressive ratio.
        qc.contrast_ratio = qc.contrast_465 / max(abs(qc.contrast_405), 0.05);

        both = isfinite(rr_d) & isfinite(ri_d);
        if nnz(both) > 10
            C = corrcoef(rr_d(both), ri_d(both));
            qc.channel_corr = C(1, 2);
        end
    end

    % ---- level, noise and bleach, for the record --------------------------
    qc.level_V = median(rr, 'omitnan');
    qc.noise_pct = 100 * median(abs(diff(rr)), 'omitnan') / qc.level_V;
    qc.bleach_analysis_pct = local_edge_drop(rr, cid, w);
    qc.bleach_465_pct = local_full_bleach(real_rs, fs);
    qc.bleach_405_pct = local_full_bleach(iso_rs, fs);

    qc.motion_r2_max = NaN;
    if isfield(dff_result, 'motion_r2') && ~isempty(dff_result.motion_r2)
        qc.motion_r2_max = max(dff_result.motion_r2);
    end

    % ---- the same contrast per segment ------------------------------------
    % A real state signal does not switch itself off for an hour, so a segment
    % where the contrast collapses is a scoring or recording problem, not a
    % manipulation effect. It is also the one place to read a segment effect
    % without the bleach model in the way.
    if isfield(transition_results, 'segmented') && ~isempty(transition_results.segmented)
        seg = transition_results.segmented;
        qc.segment_names = {seg.name};
        qc.segment_contrast_465 = nan(1, numel(seg));
        for s = 1:numel(seg)
            win = seg(s).window_sec;
            in_seg = t(:) >= win(1) & t(:) < win(2);
            qc.segment_contrast_465(s) = mean(rr_d(in_seg & is_w), 'omitnan') ...
                                       - mean(rr_d(in_seg & is_n), 'omitnan');
        end
    else
        qc.segment_names = {};
        qc.segment_contrast_465 = [];
    end

    % ---- verdict -----------------------------------------------------------
    flags = {};
    if ~(qc.contrast_465 >= opts.min_contrast_pct)
        flags{end + 1} = sprintf('465 Wake-NREM contrast %+.2f%% is below the %.2f%% floor', ...
            qc.contrast_465, opts.min_contrast_pct);
    end
    if has_iso && ~(qc.contrast_ratio >= opts.min_contrast_ratio)
        flags{end + 1} = sprintf('465/405 contrast ratio %.1f is below %.1f - not separable from the isosbestic artifact', ...
            qc.contrast_ratio, opts.min_contrast_ratio);
    end
    if has_iso && isfinite(qc.channel_corr) && qc.channel_corr >= opts.max_channel_corr
        flags{end + 1} = sprintf('detrended 465 and 405 correlate at %.2f - the functional channel carries no unique signal', ...
            qc.channel_corr);
    end
    if ~has_iso
        flags{end + 1} = 'no isosbestic channel, so the specificity controls could not be run';
    end

    qc.flags = flags;
    qc.pass = isempty(flags);
end

function d = local_detrend_pct(y, chunk_id, w)
    d = nan(size(y));
    ids = unique(chunk_id(:))';
    for c = ids
        m = chunk_id(:) == c;
        seg = y(m);
        base = movmedian(seg, w, 'omitnan');
        d(m) = 100 * (seg - base) ./ base;
    end
end

function drop = local_edge_drop(y, chunk_id, w)
%LOCAL_EDGE_DROP Percent fall of the slow baseline across the analysis window.
    base = nan(size(y));
    ids = unique(chunk_id(:))';
    for c = ids
        m = chunk_id(:) == c;
        base(m) = movmedian(y(m), w, 'omitnan');
    end
    first = base(find(isfinite(base), 1, 'first'));
    last = base(find(isfinite(base), 1, 'last'));
    if isempty(first) || isempty(last) || first == 0
        drop = NaN;
    else
        drop = 100 * (1 - last / first);
    end
end

function drop = local_full_bleach(rs, fs)
%LOCAL_FULL_BLEACH Percent fall between the first and last 5 min of a trace.
    drop = NaN;
    if ~isstruct(rs) || ~isfield(rs, 'signal_resampled') || isempty(rs.signal_resampled)
        return;
    end
    y = rs.signal_resampled(:);
    k = min(round(300 * fs), floor(numel(y) / 10));
    if k < 2
        return;
    end
    head = median(y(1:k), 'omitnan');
    tail = median(y(end - k + 1:end), 'omitnan');
    if ~isfinite(head) || head == 0
        return;
    end
    drop = 100 * (1 - tail / head);
end
