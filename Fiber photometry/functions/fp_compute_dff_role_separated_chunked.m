function result = fp_compute_dff_role_separated_chunked(iso_signal, real_signal, time_signal, bleach_model, smoothing_method, window_size, opts, chunk_defs, z_baseline_sec)
%FP_COMPUTE_DFF_ROLE_SEPARATED_CHUNKED Role-separated dF/F, one fit per chunk.
%
%   The bleach model is shared across chunks (it is fit once on the whole
%   recording). Only the motion regression is re-estimated per chunk. z-scoring
%   happens once after the chunks are concatenated, as GuPPy does, optionally
%   against a user-designated baseline period.

    if nargin < 9
        z_baseline_sec = [];
    end

    vector_fields = {'time_1hz', 'raw_iso', 'raw_real', 'smoothed_iso', 'smoothed_real', ...
        'fitted_baseline', 'iso_fast', 'dff_bleach_only', 'motion_component', ...
        'resid', 'dff', 'dff_percent'};

    if nargin < 8 || isempty(chunk_defs)
        chunk_defs = struct('start_idx', 1, 'end_idx', numel(time_signal));
    end

    for f = 1:numel(vector_fields)
        result.(vector_fields{f}) = [];
    end
    result.chunk_id = [];
    result.chunk_results = cell(numel(chunk_defs), 1);
    result.fit_method = 'role_separated';
    result.bleach_model = bleach_model;

    motion_slopes = nan(numel(chunk_defs), 1);
    motion_r2 = nan(numel(chunk_defs), 1);
    motion_applied = false(numel(chunk_defs), 1);

    for c = 1:numel(chunk_defs)
        idx = chunk_defs(c).start_idx:chunk_defs(c).end_idx;
        chunk_result = fp_compute_dff_role_separated( ...
            iso_signal(idx), real_signal(idx), time_signal(idx), ...
            bleach_model, smoothing_method, window_size, opts);

        for f = 1:numel(vector_fields)
            field_name = vector_fields{f};
            result.(field_name) = [result.(field_name); chunk_result.(field_name)(:)];
        end

        result.chunk_id = [result.chunk_id; repmat(c, numel(chunk_result.time_1hz), 1)];
        result.chunk_results{c} = chunk_result;
        motion_slopes(c) = chunk_result.motion_slope;
        motion_r2(c) = chunk_result.motion_r2;
        motion_applied(c) = chunk_result.motion_applied;
    end

    result.motion_slope = motion_slopes;
    result.motion_r2 = motion_r2;
    result.motion_applied = motion_applied;

    % ---- z-score once, over the concatenated trace ----
    z_mask = true(size(result.dff));
    result.z_reference = 'whole trace';

    if ~isempty(z_baseline_sec)
        candidate = result.time_1hz >= z_baseline_sec(1) & result.time_1hz <= z_baseline_sec(2);
        if nnz(candidate) >= 30
            z_mask = candidate;
            result.z_reference = sprintf('baseline %.0f-%.0f s', z_baseline_sec(1), z_baseline_sec(2));
        else
            warning(['z-score baseline window holds only %d samples. ' ...
                     'Falling back to the whole trace.'], nnz(candidate));
        end
    end

    z_mu = mean(result.dff(z_mask), 'omitnan');
    z_sd = std(result.dff(z_mask), 'omitnan');
    result.dff_z = (result.dff - z_mu) ./ z_sd;
    result.z_mu = z_mu;
    result.z_sd = z_sd;
    result.z_mask = z_mask;
end
