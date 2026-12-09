function artifact_info = fp_build_artifact_chunks(time_signal, artifact_cfg)
%FP_BUILD_ARTIFACT_CHUNKS Build keep-mask and chunk definitions for fitting.

    if nargin < 2 || isempty(artifact_cfg)
        artifact_cfg = struct();
    end

    if ~isfield(artifact_cfg, 'remove_initial_sec') || isempty(artifact_cfg.remove_initial_sec)
        artifact_cfg.remove_initial_sec = 0;
    end
    if ~isfield(artifact_cfg, 'remove_before_sec') || isempty(artifact_cfg.remove_before_sec)
        artifact_cfg.remove_before_sec = [];
    end
    if ~isfield(artifact_cfg, 'remove_windows_sec') || isempty(artifact_cfg.remove_windows_sec)
        artifact_cfg.remove_windows_sec = [];
    end
    if ~isfield(artifact_cfg, 'keep_windows_sec') || isempty(artifact_cfg.keep_windows_sec)
        artifact_cfg.keep_windows_sec = [];
    end
    if ~isfield(artifact_cfg, 'min_chunk_samples') || isempty(artifact_cfg.min_chunk_samples)
        artifact_cfg.min_chunk_samples = 20;
    end

    time_signal = time_signal(:);
    rel_time = time_signal - time_signal(1);
    keep_mask = true(size(rel_time));

    if artifact_cfg.remove_initial_sec > 0
        keep_mask = keep_mask & (rel_time >= artifact_cfg.remove_initial_sec);
    end
    if ~isempty(artifact_cfg.remove_before_sec)
        keep_mask = keep_mask & (rel_time >= artifact_cfg.remove_before_sec);
    end

    if ~isempty(artifact_cfg.keep_windows_sec)
        keep_mask = false(size(rel_time));
        for i = 1:size(artifact_cfg.keep_windows_sec, 1)
            this_window = artifact_cfg.keep_windows_sec(i, :);
            keep_mask = keep_mask | (rel_time >= this_window(1) & rel_time <= this_window(2));
        end
    end

    if ~isempty(artifact_cfg.remove_windows_sec)
        for i = 1:size(artifact_cfg.remove_windows_sec, 1)
            this_window = artifact_cfg.remove_windows_sec(i, :);
            keep_mask(rel_time >= this_window(1) & rel_time <= this_window(2)) = false;
        end
    end

    idx_kept = find(keep_mask);
    if isempty(idx_kept)
        error('Artifact settings removed all photometry samples.');
    end

    breaks = [1; find(diff(idx_kept) > 1) + 1; numel(idx_kept) + 1];
    chunks = struct('start_idx', {}, 'end_idx', {}, 'start_sec', {}, 'end_sec', {});

    for i = 1:numel(breaks) - 1
        idx_range = idx_kept(breaks(i):breaks(i + 1) - 1);
        if numel(idx_range) < artifact_cfg.min_chunk_samples
            keep_mask(idx_range) = false;
            continue;
        end

        chunks(end + 1).start_idx = idx_range(1); %#ok<AGROW>
        chunks(end).end_idx = idx_range(end);
        chunks(end).start_sec = rel_time(idx_range(1));
        chunks(end).end_sec = rel_time(idx_range(end));
    end

    if isempty(chunks)
        error('No artifact-clean chunk remained with at least %d samples.', artifact_cfg.min_chunk_samples);
    end

    artifact_info = struct();
    artifact_info.config = artifact_cfg;
    artifact_info.relative_time = rel_time;
    artifact_info.keep_mask = keep_mask;
    artifact_info.chunks = chunks;
end
