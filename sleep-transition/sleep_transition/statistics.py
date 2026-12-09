"""Mouse-level comparisons and explicitly gated exploratory models.

Sessions are first averaged within mouse for scalar comparisons. Cox intervals
resample complete mouse clusters. GEE uses mouse clusters and source-hour
offsets; none of these procedures use epoch/bout counts as animal sample size.
"""
from __future__ import annotations

import warnings
from typing import Any

import numpy as np
import pandas as pd

from .models import AnalysisBundle


SCALAR_KEYS = ["state_space", "mode", "window_kind", "bin_label", "transition"]
COX_KEYS = ["state_space", "state", "mode", "cohort"]
COUNT_KEYS = ["state_space", "mode", "window_kind", "transition"]
PAIRED_COLUMNS = SCALAR_KEYS + [
    "metric", "reference_condition", "condition", "n_mice", "n_reference",
    "n_condition", "reference_mean", "condition_mean", "effect_difference",
    "ci_lower", "ci_upper", "test", "statistic", "p_value", "p_adjusted",
    "status", "reason", "aggregation", "ci_method", "epoch_seconds",
]
COX_COLUMNS = COX_KEYS + [
    "destination", "reference_condition", "condition", "n_mice", "n_bouts",
    "n_events", "hazard_ratio", "ci_lower", "ci_upper", "p_value",
    "p_adjusted", "status", "reason", "ci_method", "bootstrap_samples",
    "bootstrap_successes", "ph_status", "ph_p_value", "ph_reason",
    "p_method", "warning", "interpretation",
]
COUNT_COLUMNS = COUNT_KEYS + [
    "model", "reference_condition", "condition", "n_mice", "n_rows",
    "n_events", "rate_ratio", "ci_lower", "ci_upper", "p_value",
    "p_adjusted", "alpha", "pearson_dispersion", "status", "reason",
    "covariance", "formula", "offset", "warning", "interpretation",
]
STATUS_COLUMNS = ["component", "analysis", "status", "reason", "n_mice", "n_events"]


def _empty_tables() -> dict[str, pd.DataFrame]:
    return {
        "paired": pd.DataFrame(columns=PAIRED_COLUMNS),
        "cox": pd.DataFrame(columns=COX_COLUMNS),
        "count_models": pd.DataFrame(columns=COUNT_COLUMNS),
        "status": pd.DataFrame(columns=STATUS_COLUMNS),
    }


def _adjust_pvalues(frame: pd.DataFrame, method: str) -> pd.DataFrame:
    frame = frame.copy()
    frame["p_adjusted"] = np.nan
    if "p_value" not in frame:
        return frame
    numeric = pd.to_numeric(frame.p_value, errors="coerce")
    indices = numeric[numeric.notna()].index
    if not len(indices):
        return frame
    values = numeric.loc[indices].to_numpy(float)
    if method in {"none", "None", None}:
        adjusted = values
    elif method == "holm":
        order = np.argsort(values)
        ranked = values[order] * np.arange(len(values), 0, -1)
        ranked = np.maximum.accumulate(ranked)
        adjusted = np.empty_like(values)
        adjusted[order] = np.clip(ranked, 0, 1)
    elif method == "benjamini_hochberg":
        order = np.argsort(values)
        ranked = values[order] * len(values) / np.arange(1, len(values) + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        adjusted = np.empty_like(values)
        adjusted[order] = np.clip(ranked, 0, 1)
    else:
        raise ValueError("Unsupported multiple-testing correction: " + str(method))
    frame.loc[indices, "p_adjusted"] = adjusted
    return frame


def _eligible_metrics(bundle: AnalysisBundle, config: dict) -> pd.DataFrame:
    frame = bundle.metrics.copy()
    if frame.empty:
        return frame
    if bundle.recordings:
        epochs = {r.recording_id: r.epoch_seconds for r in bundle.recordings}
        frame["epoch_seconds"] = frame.recording_id.map(epochs)
    if "group_eligible" in frame:
        return frame[frame.group_eligible.fillna(False).astype(bool)]
    if "qc_status" in frame:
        frame = frame[frame.qc_status.isin(["complete", "accepted_with_edge_loss"])]
    coverage_column = "nominal_bin_coverage" if "nominal_bin_coverage" in frame else "coverage"
    if "window_kind" in frame and coverage_column in frame:
        minimum = float(config.get("analysis", {}).get("min_bin_coverage", .99))
        frame = frame[(frame.window_kind != "bin") | (frame[coverage_column] >= minimum)]
    return frame


def _paired_scalars(metrics: pd.DataFrame, cfg: dict, rng: np.random.Generator,
                    bootstrap_samples: int) -> list[dict]:
    rows: list[dict[str, Any]] = []
    if metrics.empty:
        return rows
    reference = str(cfg.get("reference_condition", "sham"))
    minimum = int(cfg.get("min_mice", 5))
    paired = bool(cfg.get("paired", True))
    try:
        from scipy import stats
    except ImportError:
        stats = None
    requested = ["transition_count", "source_time_rate_per_hour", "recording_frequency_per_hour", "exit_destination_fraction", "epoch_transition_probability"]
    scalar_columns = [column for column in requested if column in metrics]
    analyses = []
    for metric in scalar_columns:
        keys_for_metric = SCALAR_KEYS.copy()
        if metric == "epoch_transition_probability" and "epoch_seconds" in metrics:
            keys_for_metric.append("epoch_seconds")
        analyses.extend((keys_for_metric, values, group, metric) for values, group in metrics.groupby(keys_for_metric, sort=True, dropna=False))
    for group_keys, values, group, metric in analyses:
        keys = dict(zip(group_keys, values))
        # Each mouse contributes one scalar per condition. Repeated sessions do
        # not increase n; the aggregation is recorded in the output explicitly.
        animal = group.groupby(["mouse_id", "condition"], observed=True)[scalar_columns].mean()
        conditions = sorted(set(group.condition.astype(str)) - {reference})
        for condition in conditions:
            for metric in [metric]:
                table = animal[metric].unstack("condition")
                ref = table[reference].dropna() if reference in table else pd.Series(dtype=float)
                test = table[condition].dropna() if condition in table else pd.Series(dtype=float)
                common = ref.index.intersection(test.index)
                row = {
                    **keys, "metric": metric, "reference_condition": reference,
                    "condition": condition, "n_reference": len(ref), "n_condition": len(test),
                    "n_mice": len(common) if paired else len(ref.index.union(test.index)),
                    "status": "skipped", "reason": "", "aggregation": "mean_recording_scalar_within_mouse_condition",
                    "ci_method": "mouse_pair_percentile_bootstrap" if paired else "independent_mouse_percentile_bootstrap",
                }
                if paired:
                    left = ref.loc[common].to_numpy(float)
                    right = test.loc[common].to_numpy(float)
                else:
                    left, right = ref.to_numpy(float), test.to_numpy(float)
                row["reference_mean"] = float(np.mean(left)) if len(left) else np.nan
                row["condition_mean"] = float(np.mean(right)) if len(right) else np.nan
                row["effect_difference"] = row["condition_mean"] - row["reference_mean"]
                if min(len(left), len(right)) < minimum:
                    row["reason"] = "insufficient_complete_mouse_pairs" if paired else "insufficient_independent_mice_per_condition"
                elif not paired and len(common):
                    row["reason"] = "overlapping_mice_require_paired_analysis"
                elif stats is None:
                    row["reason"] = "optional_dependency_scipy_unavailable"
                else:
                    try:
                        with warnings.catch_warnings(record=True):
                            warnings.simplefilter("always")
                            if paired:
                                differences = right - left
                                if np.allclose(differences, 0):
                                    statistic, p_value = 0.0, 1.0
                                else:
                                    result = stats.wilcoxon(right, left, alternative="two-sided", method="auto")
                                    statistic, p_value = float(result.statistic), float(result.pvalue)
                                row["test"] = "paired_mouse_wilcoxon_signed_rank"
                            else:
                                result = stats.mannwhitneyu(right, left, alternative="two-sided", method="auto")
                                statistic, p_value = float(result.statistic), float(result.pvalue)
                                row["test"] = "independent_mouse_mann_whitney"
                        row.update(statistic=statistic, p_value=p_value, status="estimated_exploratory")
                        if bootstrap_samples >= 2:
                            if paired:
                                samples = rng.choice(right - left, size=(bootstrap_samples, len(left)), replace=True).mean(axis=1)
                            else:
                                samples = rng.choice(right, size=(bootstrap_samples, len(right)), replace=True).mean(axis=1) - rng.choice(left, size=(bootstrap_samples, len(left)), replace=True).mean(axis=1)
                            row["ci_lower"], row["ci_upper"] = np.quantile(samples, [.025, .975])
                        else:
                            row["ci_method"] = "unavailable_bootstrap_samples_less_than_two"
                    except (ValueError, FloatingPointError) as exc:
                        row["reason"] = "test_failed: " + str(exc)
                rows.append(row)
    return rows


def _paired_mouse_subset(frame: pd.DataFrame, reference: str, condition: str, paired: bool) -> pd.DataFrame:
    frame = frame[frame.condition.isin([reference, condition])].copy()
    if paired:
        present = frame.groupby("mouse_id").condition.nunique()
        frame = frame[frame.mouse_id.isin(present[present == 2].index)]
    return frame


def _fit_cox(frame: pd.DataFrame, cox_class: Any, clustered: bool = True):
    columns = ["duration_s", "model_event", "condition_effect", "mouse_id"]
    has_entry = bool((frame.entry_s > 0).any())
    if has_entry:
        columns.append("entry_s")
    training = frame[columns].copy()
    fitter = cox_class()
    kwargs = dict(duration_col="duration_s", event_col="model_event", show_progress=False)
    if has_entry:
        kwargs["entry_col"] = "entry_s"
    if clustered:
        kwargs.update(cluster_col="mouse_id", robust=True)
    else:
        training = training.drop(columns="mouse_id")
    fitter.fit(training, **kwargs)
    beta = float(fitter.params_["condition_effect"])
    if not np.isfinite(beta) or abs(beta) > 20:
        raise ValueError("nonfinite_or_extreme_coefficient_possible_separation")
    return fitter, training, beta


def _cox_models(inputs: pd.DataFrame, cfg: dict, config: dict,
                rng: np.random.Generator) -> list[dict]:
    rows: list[dict] = []
    if inputs.empty:
        return rows
    reference = str(cfg.get("reference_condition", "sham"))
    minimum = int(cfg.get("min_mice", 5))
    min_events = int(cfg.get("cox_min_events", 10))
    samples = int(config.get("survival", {}).get("bootstrap_samples", 200))
    paired = bool(cfg.get("paired", True))
    requested = set(config.get("analysis", {}).get("report_transitions", []))
    try:
        from lifelines import CoxPHFitter
        from lifelines.statistics import proportional_hazard_test
    except ImportError:
        CoxPHFitter, proportional_hazard_test = None, None
    if "eligible_for_inference" in inputs:
        inputs = inputs[inputs.eligible_for_inference.astype(bool)]
    for values, group in inputs.groupby(COX_KEYS, sort=True, dropna=False):
        keys = dict(zip(COX_KEYS, values))
        possible = ["W", "S"] if keys["state_space"] == "binary" else ["W", "NR", "R"]
        destinations = ["any_exit"] + [x for x in possible if x != keys["state"] and (not requested or str(keys["state"]) + "_to_" + x in requested)]
        for condition in sorted(set(group.condition.astype(str)) - {reference}):
            frame = _paired_mouse_subset(group, reference, condition, paired)
            frame["condition_effect"] = (frame.condition == condition).astype(float)
            n_mice = int(frame.mouse_id.nunique())
            n_ref = int(frame.loc[frame.condition == reference, "mouse_id"].nunique())
            n_test = int(frame.loc[frame.condition == condition, "mouse_id"].nunique())
            for destination in destinations:
                model_frame = frame.copy()
                model_frame["model_event"] = (model_frame.event.astype(bool) & ((model_frame.destination == destination) if destination != "any_exit" else True)).astype(int)
                n_events = int(model_frame.model_event.sum())
                row = {
                    **keys, "destination": destination, "reference_condition": reference,
                    "condition": condition, "n_mice": n_mice, "n_bouts": len(frame),
                    "n_events": n_events, "status": "skipped", "reason": "",
                    "ci_method": "mouse_cluster_percentile_bootstrap",
                    "bootstrap_samples": samples, "bootstrap_successes": 0,
                    "ph_status": "not_run", "p_method": "centered_mouse_cluster_bootstrap",
                    "interpretation": "cause_specific_hazard_among_bouts_still_in_source; condition_vs_reference; exploratory",
                }
                if n_mice < minimum or min(n_ref, n_test) < minimum:
                    row["reason"] = "insufficient_complete_mouse_pairs" if paired else "insufficient_mice_per_condition"
                elif n_events < min_events:
                    row["reason"] = "insufficient_events"
                elif model_frame.groupby("condition").model_event.sum().min() < 1:
                    row["reason"] = "no_events_in_one_condition_possible_separation"
                elif CoxPHFitter is None:
                    row["reason"] = "optional_dependency_lifelines_unavailable"
                else:
                    try:
                        with warnings.catch_warnings(record=True) as caught:
                            warnings.simplefilter("always")
                            fitted, training, beta = _fit_cox(model_frame, CoxPHFitter)
                        row["hazard_ratio"] = float(np.exp(beta))
                        row["warning"] = "; ".join(sorted({str(w.message) for w in caught}))
                        if (model_frame.entry_s > 0).any():
                            row["ph_status"] = "not_available"
                            row["ph_reason"] = "lifelines_does_not_implement_schoenfeld_residuals_for_delayed_entry"
                        else:
                            try:
                                with warnings.catch_warnings(record=True):
                                    ph = proportional_hazard_test(fitted, training, time_transform="rank")
                                row["ph_p_value"] = float(ph.summary.loc["condition_effect", "p"])
                                row["ph_status"] = "rank_time_schoenfeld_diagnostic"
                            except (ValueError, NotImplementedError, AttributeError, KeyError) as exc:
                                row["ph_status"] = "not_available"
                                row["ph_reason"] = str(exc)
                        mice = np.sort(model_frame.mouse_id.astype(str).unique())
                        blocks = {m: model_frame[model_frame.mouse_id.astype(str) == m] for m in mice}
                        boot = []
                        for _ in range(samples):
                            selection = rng.choice(mice, len(mice), replace=True)
                            draw = pd.concat([blocks[m] for m in selection], ignore_index=True)
                            # Each repeated selection is a complete animal copy.
                            try:
                                with warnings.catch_warnings():
                                    warnings.simplefilter("ignore")
                                    _, _, sampled_beta = _fit_cox(draw, CoxPHFitter, clustered=False)
                                boot.append(sampled_beta)
                            except Exception:
                                continue
                        row["bootstrap_successes"] = len(boot)
                        # Frequent fit failures select an unrepresentative
                        # bootstrap distribution; a handful of successful
                        # replicates cannot substitute for the requested run.
                        minimum_success = max(2, int(np.ceil(.8 * samples)))
                        if len(boot) >= minimum_success:
                            intervals = np.quantile(boot, [.025, .975])
                            row["ci_lower"], row["ci_upper"] = np.exp(intervals)
                            centered = np.asarray(boot) - beta
                            row["p_value"] = float((1 + (np.abs(centered) >= abs(beta)).sum()) / (1 + len(boot)))
                            row["status"] = "estimated_exploratory"
                        else:
                            row["status"] = "point_estimate_only"
                            row["reason"] = "insufficient_successful_mouse_bootstrap_fits"
                    except Exception as exc:
                        row["reason"] = "cox_fit_failed: " + str(exc)
                rows.append(row)
    return rows


def _count_models(metrics: pd.DataFrame, cfg: dict) -> list[dict]:
    rows: list[dict] = []
    if metrics.empty:
        return rows
    reference = str(cfg.get("reference_condition", "sham"))
    minimum = int(cfg.get("min_mice", 5))
    paired = bool(cfg.get("paired", True))
    try:
        import statsmodels.api as sm
        from statsmodels.genmod.cov_struct import Exchangeable
        from statsmodels.genmod.generalized_estimating_equations import GEE
    except ImportError:
        sm, Exchangeable, GEE = None, None, None
    metrics = metrics.copy()
    count = pd.to_numeric(metrics.transition_count, errors="coerce")
    exposure = pd.to_numeric(metrics.source_seconds, errors="coerce")
    metrics = metrics[count.notna() & exposure.notna() & (exposure > 0)]
    for values, group in metrics.groupby(COUNT_KEYS, sort=True, dropna=False):
        keys = dict(zip(COUNT_KEYS, values))
        for condition in sorted(set(group.condition.astype(str)) - {reference}):
            frame = _paired_mouse_subset(group, reference, condition, paired).copy()
            n_mice = int(frame.mouse_id.nunique())
            n_ref = int(frame.loc[frame.condition == reference, "mouse_id"].nunique())
            n_test = int(frame.loc[frame.condition == condition, "mouse_id"].nunique())
            total = float(frame.transition_count.sum())
            for family_name in ("poisson_gee", "negative_binomial_gee"):
                row = {
                    **keys, "model": family_name, "reference_condition": reference,
                    "condition": condition, "n_mice": n_mice, "n_rows": len(frame),
                    "n_events": total, "status": "skipped", "reason": "",
                    "covariance": "mouse_cluster_robust_sandwich",
                    "offset": "log(source_seconds/3600)",
                    "formula": "count ~ condition + C(bin_label)" if keys["window_kind"] == "bin" else "count ~ condition",
                    "interpretation": "source_time_transition_rate_ratio; additive_bin_adjustment; exploratory",
                }
                if n_mice < minimum or min(n_ref, n_test) < minimum:
                    row["reason"] = "insufficient_complete_mouse_pairs" if paired else "insufficient_mice_per_condition"
                    rows.append(row)
                    continue
                if total <= 0:
                    row["reason"] = "no_events"
                    rows.append(row)
                    continue
                if GEE is None:
                    row["reason"] = "optional_dependency_statsmodels_unavailable"
                    rows.append(row)
                    continue
                if not np.allclose(frame.transition_count, np.round(frame.transition_count)):
                    row["reason"] = "noninteger_counts_not_supported"
                    rows.append(row)
                    continue
                try:
                    x = pd.DataFrame({"intercept": np.ones(len(frame)), "condition_effect": (frame.condition.to_numpy() == condition).astype(float)})
                    if keys["window_kind"] == "bin" and frame.bin_label.nunique() > 1:
                        encoded = pd.get_dummies(frame.bin_label.reset_index(drop=True).astype(str), prefix="bin", drop_first=True, dtype=float)
                        x = pd.concat([x, encoded], axis=1)
                    if len(frame) <= x.shape[1] + 1 or np.linalg.matrix_rank(x) < x.shape[1]:
                        raise ValueError("insufficient_rows_or_rank_deficient_design")
                    y = frame.transition_count.to_numpy(float)
                    offset = np.log(frame.source_seconds.to_numpy(float) / 3600)
                    groups = frame.mouse_id.to_numpy(str)
                    with warnings.catch_warnings(record=True) as caught:
                        warnings.simplefilter("always")
                        poisson = GEE(y, x, groups=groups, offset=offset, family=sm.families.Poisson(), cov_struct=Exchangeable()).fit()
                        mu = np.maximum(np.asarray(poisson.fittedvalues), 1e-12)
                        alpha = max(0.0, float(np.sum((y - mu) ** 2 - mu) / np.sum(mu ** 2)))
                        dispersion = float(np.sum((y - mu) ** 2 / mu) / max(1, len(y) - x.shape[1]))
                        if family_name == "negative_binomial_gee":
                            if alpha <= 1e-8:
                                row.update(reason="no_positive_moment_overdispersion_use_poisson", alpha=alpha, pearson_dispersion=dispersion)
                                rows.append(row)
                                continue
                            fitted = GEE(y, x, groups=groups, offset=offset, family=sm.families.NegativeBinomial(alpha=alpha), cov_struct=Exchangeable()).fit()
                        else:
                            fitted = poisson
                    beta = float(fitted.params["condition_effect"])
                    standard_error = float(fitted.bse["condition_effect"])
                    if not np.isfinite(beta) or not np.isfinite(standard_error) or abs(beta) > 20 or standard_error > 1e4 or not bool(getattr(fitted, "converged", True)):
                        raise ValueError("nonconverged_or_nonfinite_model_possible_separation")
                    ci = fitted.conf_int().loc["condition_effect"].to_numpy(float)
                    row.update(rate_ratio=float(np.exp(beta)), ci_lower=float(np.exp(ci[0])), ci_upper=float(np.exp(ci[1])),
                               p_value=float(fitted.pvalues["condition_effect"]), alpha=alpha,
                               pearson_dispersion=dispersion, status="estimated_exploratory")
                    notices = sorted({str(w.message) for w in caught})
                    if n_mice < 20:
                        notices.append("few_mouse_clusters_sandwich_uncertainty_may_be_unstable")
                    if family_name == "negative_binomial_gee":
                        notices.append("alpha_is_moment_estimated_and_treated_as_fixed")
                    row["warning"] = "; ".join(notices)
                except Exception as exc:
                    row["reason"] = "gee_fit_failed: " + str(exc)
                rows.append(row)
    return rows


def analyze_comparisons(bundle: AnalysisBundle, survival_tables: dict,
                        config: dict) -> dict[str, pd.DataFrame]:
    """Compare arbitrary conditions with the configured reference condition."""
    tables = _empty_tables()
    cfg = config.get("comparison", {})
    if not cfg.get("enabled", True):
        tables["status"] = pd.DataFrame([{"component": "statistics", "analysis": "all", "status": "skipped", "reason": "disabled_in_config"}])
        return tables
    metrics = _eligible_metrics(bundle, config)
    rng = np.random.default_rng(int(config.get("survival", {}).get("seed", 20261209)))
    samples = int(config.get("survival", {}).get("bootstrap_samples", 200))
    paired = pd.DataFrame(_paired_scalars(metrics, cfg, rng, samples)).reindex(columns=PAIRED_COLUMNS)
    inputs = survival_tables.get("inputs", pd.DataFrame())
    cox = pd.DataFrame(_cox_models(inputs, cfg, config, rng)).reindex(columns=COX_COLUMNS)
    counts = pd.DataFrame(_count_models(metrics, cfg)).reindex(columns=COUNT_COLUMNS)
    correction = cfg.get("multiple_testing", "benjamini_hochberg")
    for key, table in [("paired", paired), ("cox", cox), ("count_models", counts)]:
        tables[key] = _adjust_pvalues(table, correction)
        tables[key]["p_adjustment_method"] = correction
        tables[key]["p_adjustment_family"] = "all_finite_p_values_in_" + key + "_table"
    statuses = []
    for component in ["paired", "cox", "count_models"]:
        frame = tables[component]
        if frame.empty:
            statuses.append({"component": "statistics", "analysis": component, "status": "skipped", "reason": "no_eligible_data_or_nonreference_condition"})
            continue
        for row in frame.to_dict("records"):
            identifier = "/".join(str(row[k]) for k in ["state_space", "mode", "transition", "state", "cohort", "window_kind", "metric", "destination", "model", "condition"] if k in row)
            statuses.append({"component": component, "analysis": identifier, "status": row.get("status"), "reason": row.get("reason"), "n_mice": row.get("n_mice"), "n_events": row.get("n_events")})
    tables["status"] = pd.DataFrame(statuses).reindex(columns=STATUS_COLUMNS)
    return tables
