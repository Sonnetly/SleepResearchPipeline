function result = fp_trim_photometry_to_edf_window(dff_result, offset_sec, edf_duration_sec)
%FP_TRIM_PHOTOMETRY_TO_EDF_WINDOW Shift photometry to EDF time and trim to overlap.

    result = dff_result;
    result.time_aligned = dff_result.time_1hz - offset_sec;

    valid_mask = result.time_aligned >= 0;
    if nargin >= 3 && ~isempty(edf_duration_sec)
        valid_mask = valid_mask & (result.time_aligned <= edf_duration_sec);
    end

    fields_to_trim = {'time_1hz', 'time_aligned', 'raw_iso', 'raw_real', ...
        'smoothed_iso', 'smoothed_real', 'fit_iso', 'fit_real', 'fit_mask', ...
        'fitted_baseline', 'resid', 'dff', 'dff_percent', 'dff_z', 'chunk_id', ...
        'iso_fast', 'dff_bleach_only', 'motion_component', 'z_mask'};

    for i = 1:numel(fields_to_trim)
        field_name = fields_to_trim{i};
        if isfield(result, field_name)
            field_value = result.(field_name);
            if numel(field_value) == numel(valid_mask)
                result.(field_name) = field_value(valid_mask);
            end
        end
    end

    if ~any(valid_mask)
        error(['No overlapping photometry samples remain after EDF alignment. ' ...
               'Check cfg.photometry_start_clock and EDF start-time parsing.']);
    end

    result.trim_mask = valid_mask;
    result.trimmed_offset_sec = offset_sec;
end
