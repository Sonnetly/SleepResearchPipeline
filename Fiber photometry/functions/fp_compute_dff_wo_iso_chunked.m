function result = fp_compute_dff_wo_iso_chunked(real_signal, time_signal, smoothing_method, window_size, poly_order, chunk_defs)
%FP_COMPUTE_DFF_WO_ISO_CHUNKED Fit 465-only dF/F separately for each clean chunk.

    if nargin < 6 || isempty(chunk_defs)
        result = fp_compute_dff_wo_iso_polyfit(real_signal, time_signal, smoothing_method, window_size, poly_order);
        result.chunk_id = ones(size(result.time_1hz));
        return;
    end

    vector_fields = {'time_1hz', 'smoothed_real', 'fitted_baseline', 'resid', 'dff', 'dff_percent', 'dff_z'};

    for f = 1:numel(vector_fields)
        result.(vector_fields{f}) = [];
    end
    result.chunk_id = [];
    result.chunk_results = cell(numel(chunk_defs), 1);
    result.poly_order = poly_order;
    result.poly_coeffs = cell(numel(chunk_defs), 1);

    for c = 1:numel(chunk_defs)
        idx = chunk_defs(c).start_idx:chunk_defs(c).end_idx;
        chunk_result = fp_compute_dff_wo_iso_polyfit( ...
            real_signal(idx), time_signal(idx), smoothing_method, window_size, poly_order);

        for f = 1:numel(vector_fields)
            field_name = vector_fields{f};
            result.(field_name) = [result.(field_name); chunk_result.(field_name)(:)];
        end

        result.chunk_id = [result.chunk_id; repmat(c, numel(chunk_result.time_1hz), 1)];
        result.poly_coeffs{c} = chunk_result.poly_coeffs;
        result.chunk_results{c} = chunk_result;
    end
end
