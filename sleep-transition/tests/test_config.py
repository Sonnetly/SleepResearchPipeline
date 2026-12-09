"""Portable paths and schema failures should be visible before analysis."""
from pathlib import Path

import pytest
import yaml

from sleep_transition.config import default_config, load_config, write_default_config


def test_default_is_generic_and_inclusive():
    config = default_config()
    assert config["analysis"]["genuine_seconds"] == 30
    assert config["analysis"]["genuine_operator"] == ">="
    assert config["input"]["mouse_id_aliases"] == {}
    assert config["analysis"]["window"] == {"basis": "zt", "start": 0, "end": 3}


def test_unknown_config_key_rejected(tmp_path):
    config_path = tmp_path / "experiment.yaml"
    config_path.write_text("analysis:\n  genuine_second: 40\n")
    with pytest.raises(ValueError, match="genuine_second"):
        load_config(config_path)


def test_inherited_relative_paths_keep_declaring_file_base(tmp_path):
    parent = tmp_path / "shared"
    child = tmp_path / "experiment"
    parent.mkdir(); child.mkdir()
    (parent / "base.yaml").write_text("input:\n  directory: ./scores\noutput:\n  directory: ./outputs\n")
    (child / "experiment.yaml").write_text("inherits: ../shared/base.yaml\nanalysis:\n  bin_seconds: 1800\n")
    config = load_config(child / "experiment.yaml")
    assert Path(config["input"]["directory"]) == parent / "scores"
    assert Path(config["output"]["directory"]) == parent / "outputs"
    assert config["analysis"]["bin_seconds"] == 1800


def test_config_inheritance_cycle_rejected(tmp_path):
    (tmp_path / "a.yaml").write_text("inherits: b.yaml\n")
    (tmp_path / "b.yaml").write_text("inherits: a.yaml\n")
    with pytest.raises(ValueError, match="cycle"):
        load_config(tmp_path / "a.yaml")


def test_default_config_refuses_to_overwrite(tmp_path):
    path = write_default_config(tmp_path / "experiment.yaml")
    assert yaml.safe_load(path.read_text())["analysis"]["genuine_operator"] == ">="
    with pytest.raises(ValueError, match="overwrite"):
        write_default_config(path)
