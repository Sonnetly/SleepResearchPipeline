function alignment = fp_compute_photometry_alignment_offset(edf_info, photometry_start_clock)
%FP_COMPUTE_PHOTOMETRY_ALIGNMENT_OFFSET Compute offset to place photometry on EDF time.

    if nargin < 2 || isempty(photometry_start_clock)
        error('photometry_start_clock must be provided explicitly for this analysis.');
    end

    edf_clock = local_extract_edf_clock(edf_info);
    offset_duration = edf_clock - photometry_start_clock;

    alignment.photometry_start_clock = photometry_start_clock;
    alignment.edf_start_clock = edf_clock;
    alignment.offset_duration = offset_duration;
    alignment.offset_sec = seconds(offset_duration);
end

function edf_clock = local_extract_edf_clock(edf_info)
    if isprop(edf_info, 'StartDateTime')
        start_dt = edf_info.StartDateTime;
        if isdatetime(start_dt)
            edf_clock = timeofday(start_dt);
            return;
        end
        try
            edf_clock = local_to_duration(start_dt);
            return;
        catch
        end
    end

    if isprop(edf_info, 'StartTime')
        edf_clock = local_to_duration(edf_info.StartTime);
        return;
    end

    error('EDF start time field was not found in edfinfo output.');
end

function out = local_to_duration(value)
    if isduration(value)
        out = value;
        return;
    end

    if isdatetime(value)
        out = timeofday(value);
        return;
    end

    if isstring(value) || ischar(value)
        value = char(string(value));
        value = strtrim(value);

        if contains(value, '.')
            value = strrep(value, '.', ':');
        end

        try
            out = duration(value, 'InputFormat', 'hh:mm:ss');
        catch
            try
                out = duration(value, 'InputFormat', 'HH:mm:ss');
            catch
                error('Could not parse EDF start time "%s". Expected a clock-like value such as 13:00:16.', value);
            end
        end
        return;
    end

    error('Unsupported EDF start time type: %s', class(value));
end
