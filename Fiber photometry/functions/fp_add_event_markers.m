function fp_add_event_markers(ax, event_times_hours, event_labels)
%FP_ADD_EVENT_MARKERS Draw vertical event markers on an axis.

    if nargin < 2 || isempty(event_times_hours)
        return;
    end
    if nargin < 3
        event_labels = {};
    end

    axes(ax);
    hold(ax, 'on');

    for i = 1:numel(event_times_hours)
        x = event_times_hours(i);
        if isempty(event_labels) || numel(event_labels) < i || isempty(event_labels{i})
            xline(ax, x, '--m', 'LineWidth', 1.2);
        else
            xline(ax, x, '--m', event_labels{i}, 'LineWidth', 1.2, ...
                'LabelVerticalAlignment', 'middle', 'LabelOrientation', 'aligned');
        end
    end
end
