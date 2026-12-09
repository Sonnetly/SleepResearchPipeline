function bouts = fp_classify_bouts(scores, epoch_len_sec, use_bout_filter, min_bout_sec)
%FP_CLASSIFY_BOUTS Mark consecutive scored states without deleting or merging epochs.
%   The duration threshold is inclusive. A partial epoch is rounded up, e.g.
%   31 seconds at 5 seconds/epoch requires 7 epochs (35 seconds).
%   Bout lengths are measured on the complete score vector, before any
%   photometry or display-segment cropping.

    if nargin < 3 || isempty(use_bout_filter)
        use_bout_filter = false;
    end
    if nargin < 4 || isempty(min_bout_sec)
        min_bout_sec = 30;
    end
    validateattributes(scores, {'numeric'}, {'vector', 'nonempty', 'real', 'finite'}, mfilename, 'scores');
    validateattributes(epoch_len_sec, {'numeric'}, {'scalar', 'real', 'finite', 'positive'}, mfilename, 'epoch_len_sec');
    validateattributes(use_bout_filter, {'logical', 'numeric'}, {'scalar', 'real', 'finite'}, mfilename, 'use_bout_filter');
    if use_bout_filter ~= 0 && use_bout_filter ~= 1
        error('fp:InvalidBoutFilter', 'use_bout_filter must be true or false.');
    end
    validateattributes(min_bout_sec, {'numeric'}, {'scalar', 'real', 'finite', 'positive'}, mfilename, 'min_bout_sec');

    scores = scores(:);
    start_epoch = [1; find(diff(scores) ~= 0) + 1];
    end_epoch = [start_epoch(2:end) - 1; numel(scores)];
    epoch_count = end_epoch - start_epoch + 1;
    state = scores(start_epoch);
    min_epochs = ceil(min_bout_sec / epoch_len_sec);
    valid_state = ismember(state, [1 2 3]);
    included = valid_state;
    if use_bout_filter
        included = included & epoch_count >= min_epochs;
    end
    epoch_bout_id = repelem((1:numel(start_epoch))', epoch_count);

    bouts.enabled = logical(use_bout_filter);
    bouts.min_bout_sec = min_bout_sec;
    bouts.min_epochs = min_epochs;
    bouts.effective_min_bout_sec = min_epochs * epoch_len_sec;
    bouts.start_epoch = start_epoch;
    bouts.end_epoch = end_epoch;
    bouts.state = state;
    bouts.epoch_count = epoch_count;
    bouts.duration_sec = epoch_count * epoch_len_sec;
    bouts.included = included;
    bouts.epoch_bout_id = epoch_bout_id;
    bouts.epoch_included = included(epoch_bout_id);
    if bouts.enabled
        bouts.label = sprintf('Bout filter ON: >= %g s (%d epochs; effective %g s)', ...
            min_bout_sec, min_epochs, bouts.effective_min_bout_sec);
    else
        bouts.label = 'Bout filter OFF: all scored bouts';
    end
end

