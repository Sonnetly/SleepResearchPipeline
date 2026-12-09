"""A valid percentile interval can lie entirely on one side of its estimate."""
import pandas as pd

from sleep_transition.plotting import _hr_plot


def test_hr_plot_accepts_bootstrap_interval_not_containing_estimate(tmp_path, config):
    config["output"].update(formats=["png"], dpi=72)
    table = pd.DataFrame([dict(state="NR", destination="R", mode="raw", cohort="whole",
                               condition="laser", reference_condition="baseline",
                               hazard_ratio=1.5, ci_lower=.8, ci_upper=1.2)])
    figures = []
    _hr_plot({"cox": table}, config, tmp_path, figures)
    assert len(figures) == 1
    assert (tmp_path / figures[0]["path"]).is_file()
