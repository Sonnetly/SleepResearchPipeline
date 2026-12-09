function result = fp_compute_dff_isosbestic_chunked(iso_signal, real_signal, time_signal, smoothing_method, window_size, fit_opts, chunk_defs)
%FP_COMPUTE_DFF_ISOSBESTIC_CHUNKED Fit isosbestic dF/F separately for each clean chunk.

    if nargin < 7 || isempty(chunk_defs)
        result = fp_compute_dff_isosbestic(iso_signal, real_signal, time_signal, smoothing_method, window_size, fit_opts);
        result.chunk_id = ones(size(result.time_1hz));
        return;
    end

    vector_fields = {'time_1hz', 'raw_iso', 'raw_real', 'smoothed_iso', 'smoothed_real', ...
        'fit_iso', 'fit_real', 'fit_mask', 'fitted_baseline', 'resid', 'dff', 'dff_percent', 'dff_z'};

    for f = 1:numel(vector_fields)
        result.(vector_fields{f}) = [];
    end
    result.chunk_id = [];
    result.chunk_results = cell(numel(chunk_defs), 1);
    result.fit_opts = fit_opts;
    result.fit_method = 'chunked';

    for c = 1:numel(chunk_defs)
        idx = chunk_defs(c).start_idx:chunk_defs(c).end_idx;
        chunk_result = fp_compute_dff_isosbestic( ...
            iso_signal(idx), real_signal(idx), time_signal(idx), smoothing_method, window_size, fit_opts);

        for f = 1:numel(vector_fields)
            field_name = vector_fields{f};
            result.(field_name) = [result.(field_name); chunk_result.(field_name)(:)];
        end

        result.chunk_id = [result.chunk_id; repmat(c, numel(chunk_result.time_1hz), 1)];
        result.chunk_results{c} = chunk_result;
    end

    if ~isempty(result.chunk_results)
        result.model = cellfun(@(x) x.model, result.chunk_results, 'UniformOutput', false);
    else
        result.model = {};
    end
end
