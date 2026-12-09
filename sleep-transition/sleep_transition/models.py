"""Shared records and analysis tables."""
from dataclasses import dataclass, field
from pathlib import Path
import pandas as pd


@dataclass
class Recording:
    path: Path
    recording_id: str
    mouse_id: str
    raw_mouse_id: str
    condition: str
    session_id: str
    start: pd.Timestamp
    epoch_seconds: float
    end_seconds: float
    epochs: pd.DataFrame
    qc: dict = field(default_factory=dict)


@dataclass
class AnalysisBundle:
    recordings: list[Recording]
    epochs: pd.DataFrame = field(default_factory=pd.DataFrame)
    bouts: pd.DataFrame = field(default_factory=pd.DataFrame)
    transitions: pd.DataFrame = field(default_factory=pd.DataFrame)
    windows: pd.DataFrame = field(default_factory=pd.DataFrame)
    metrics: pd.DataFrame = field(default_factory=pd.DataFrame)
    state_summary: pd.DataFrame = field(default_factory=pd.DataFrame)
    qc: pd.DataFrame = field(default_factory=pd.DataFrame)
