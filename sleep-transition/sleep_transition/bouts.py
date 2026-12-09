"""Full-recording bout and event tables; gaps and short states are never bridged."""
from __future__ import annotations

import pandas as pd

from .models import Recording


BOUT_COLUMNS = ["recording_id", "mouse_id", "condition", "session_id", "state_space", "bout_id", "state",
                "start_s", "end_s", "duration_s", "onset_known", "exit_known", "exit_state",
                "qualification", "last_evaluable_age_s"]
TRANSITION_COLUMNS = ["recording_id", "mouse_id", "condition", "session_id", "state_space", "time_s",
                      "source", "target", "transition", "source_bout_id", "target_bout_id",
                      "source_qualification", "target_qualification"]


def _qualify(duration: float, onset_known: bool, exit_known: bool, config: dict) -> str:
    threshold = config["analysis"]["genuine_seconds"]
    operator = config["analysis"]["genuine_operator"]
    eligible = duration >= threshold - 1e-9 if operator == ">=" else duration > threshold + 1e-9
    if eligible:
        return "yes"
    return "no" if onset_known and exit_known else "unknown"


def extract_bouts(recording: Recording, config: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Construct stage and binary bouts BEFORE applying windows or qualification."""
    base = dict(recording_id=recording.recording_id, mouse_id=recording.mouse_id,
                condition=recording.condition, session_id=recording.session_id)
    epochs = recording.epochs.sort_values(["start_s", "end_s"], kind="stable")
    epochs = epochs.loc[epochs.end_s > epochs.start_s + 1e-9]
    bouts, transitions = [], []
    for space in ("stage", "binary"):
        segments = []
        for epoch in epochs.itertuples(index=False):
            state = epoch.state
            if space == "binary" and state in {"NR", "R"}:
                state = "S"
            if segments and state == segments[-1]["state"] and abs(epoch.start_s - segments[-1]["end_s"]) < 1e-7:
                segments[-1]["end_s"] = float(epoch.end_s)
                segments[-1]["last_epoch_start_s"] = float(epoch.start_s)
            else:
                segments.append(dict(state=state, start_s=float(epoch.start_s), end_s=float(epoch.end_s),
                                     last_epoch_start_s=float(epoch.start_s)))
        by_index = {}
        for i, segment in enumerate(segments):
            if segment["state"] == "UNKNOWN" or pd.isna(segment["state"]):
                continue
            prev = segments[i - 1] if i else None
            nxt = segments[i + 1] if i + 1 < len(segments) else None
            onset = bool(prev and prev["state"] != "UNKNOWN" and not pd.isna(prev["state"])
                         and abs(prev["end_s"] - segment["start_s"]) < 1e-7)
            exit_known = bool(nxt and nxt["state"] != "UNKNOWN" and not pd.isna(nxt["state"])
                              and abs(segment["end_s"] - nxt["start_s"]) < 1e-7)
            duration = segment["end_s"] - segment["start_s"]
            row = dict(**base, state_space=space, bout_id=f"{recording.recording_id}:{space}:{i}",
                       state=segment["state"], start_s=segment["start_s"], end_s=segment["end_s"],
                       duration_s=duration, onset_known=onset, exit_known=exit_known,
                       exit_state=nxt["state"] if exit_known else None,
                       qualification=_qualify(duration, onset, exit_known, config),
                       last_evaluable_age_s=duration if exit_known else max(0.0, segment["last_epoch_start_s"] - segment["start_s"]))
            bouts.append(row)
            by_index[i] = row
        for i, source in by_index.items():
            if not source["exit_known"]:
                continue
            target = by_index[i + 1]
            transitions.append(dict(**base, state_space=space, time_s=source["end_s"],
                                    source=source["state"], target=target["state"],
                                    transition=f"{source['state']}_to_{target['state']}",
                                    source_bout_id=source["bout_id"], target_bout_id=target["bout_id"],
                                    source_qualification=source["qualification"], target_qualification=target["qualification"]))
    return pd.DataFrame(bouts, columns=BOUT_COLUMNS), pd.DataFrame(transitions, columns=TRANSITION_COLUMNS)
