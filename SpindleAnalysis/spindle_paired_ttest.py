import os
import scipy.io
import scipy.stats
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ── 설정 ──────────────────────────────────────────────────────────────────────
DATA_DIR = r"C:\Users\User\OneDrive\0. Research\2026\260311 Motor cortex Halogen\SWE-spindle analysis"
OUT_DIR  = r"C:\Users\User\OneDrive\matlab\SpindleAnalysis"

MICE  = ["260101","260102","260104","260128","260130","260304-1","260304-2","260304-3"]
CONDS = ["sham", "stim"]

# 파일명 패턴: SpindleResults_NREMnrem_{mouse}_{cond}E2_0-3h.mat
FILE_PATTERN = "SpindleResults_NREMnrem_{mouse}_{cond}E2_0-3h.mat"

# ── 1. mat 파일 읽기 ───────────────────────────────────────────────────────────
records = []
for mouse in MICE:
    for cond in CONDS:
        fname = FILE_PATTERN.format(mouse=mouse, cond=cond)
        fpath = os.path.join(DATA_DIR, fname)
        mat   = scipy.io.loadmat(fpath, simplify_cells=True)
        R     = mat["Results"]

        row = {"Mouse": mouse, "Condition": cond}
        for k, v in R.items():
            if k.startswith("__"):
                continue
            if isinstance(v, (int, float, np.integer, np.floating)):
                row[k] = float(v)
            elif isinstance(v, np.ndarray) and v.ndim == 0:
                row[k] = float(v)

        nrem = R["TotalNREMTimeSec"]
        row["SpindleDensity_per_NREMhr"] = (
            float(R["NREM_Spindle"]) / (nrem / 3600) if nrem > 0 else np.nan
        )
        records.append(row)

df = pd.DataFrame(records)

# ── 2. CSV / XLSX 저장 ────────────────────────────────────────────────────────
df.to_excel(os.path.join(OUT_DIR, "SpindleResults_summary.xlsx"), index=False)
df.to_csv (os.path.join(OUT_DIR, "SpindleResults_summary.csv"),  index=False)
print(f"[1/3] Summary saved  ({df.shape[0]} rows × {df.shape[1]} cols)")

# ── 3. Paired t-test ──────────────────────────────────────────────────────────
# 통계 방법: 대응표본 t-검정 (two-tailed paired t-test)
#   - 동일 마우스에서 sham / stim 두 조건을 측정했으므로
#     개체 간 변동을 제거하기 위해 paired design 적용
#   - scipy.stats.ttest_rel 사용, n = 8 mice

num_cols = [
    c for c in df.columns
    if c not in ("Mouse", "Condition")
    and pd.api.types.is_float_dtype(df[c])
]

stat_rows = []
for col in num_cols:
    sv = df[df.Condition == "sham"].set_index("Mouse")[col].loc[MICE].values.astype(float)
    tv = df[df.Condition == "stim"].set_index("Mouse")[col].loc[MICE].values.astype(float)

    if np.any(np.isnan(sv)) or np.any(np.isnan(tv)):
        continue
    if np.std(sv) == 0 and np.std(tv) == 0:
        continue

    t, p = scipy.stats.ttest_rel(sv, tv)
    diff  = tv - sv
    n     = len(sv)

    # Cohen's d for paired samples: mean(diff) / std(diff)
    cohens_d = diff.mean() / diff.std(ddof=1)

    # one-tailed p: 방향은 t의 부호로 결정
    p_one = p / 2

    stat_rows.append({
        "Metric"               : col,
        "Sham_mean"            : round(sv.mean(), 4),
        "Sham_SEM"             : round(sv.std(ddof=1) / np.sqrt(n), 4),
        "Stim_mean"            : round(tv.mean(), 4),
        "Stim_SEM"             : round(tv.std(ddof=1) / np.sqrt(n), 4),
        "Mean_diff (Stim-Sham)": round(diff.mean(), 4),
        "t_statistic"          : round(t, 4),
        "p_two_tailed"         : round(p, 4),
        "sig_two"              : "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "",
        "p_one_tailed"         : round(p_one, 4),
        "sig_one"              : "***" if p_one < 0.001 else "**" if p_one < 0.01 else "*" if p_one < 0.05 else "",
        "Cohens_d"             : round(cohens_d, 4),
        "Effect_size"          : "large" if abs(cohens_d) >= 0.8 else "medium" if abs(cohens_d) >= 0.5 else "small",
    })

stat_df = pd.DataFrame(stat_rows)
stat_df.to_excel(os.path.join(OUT_DIR, "PairedTtest_results.xlsx"), index=False)
stat_df.to_csv (os.path.join(OUT_DIR, "PairedTtest_results.csv"),  index=False)
print(f"[2/3] Paired t-test saved  ({len(stat_rows)} metrics tested)")
print()

# 콘솔 출력
print("=== Paired t-test: Sham vs Stim (n=8 mice) ===")
print(f"{'Metric':<35} {'Sham':>10} {'Stim':>10} {'Diff':>9} {'t':>6} {'p(2)':>8} {'sig':>4} {'p(1)':>8} {'sig':>4} {'d':>7} {'ES'}")
print("-" * 115)
for _, r in stat_df.iterrows():
    print(f"{r.Metric:<35} {r.Sham_mean:>10.3f} {r.Stim_mean:>10.3f} "
          f"{r['Mean_diff (Stim-Sham)']:>9.3f} {r.t_statistic:>6.3f} "
          f"{r.p_two_tailed:>8.4f} {r.sig_two:>4} "
          f"{r.p_one_tailed:>8.4f} {r.sig_one:>4} "
          f"{r.Cohens_d:>7.3f} {r.Effect_size}")

# ── 4. Figure ─────────────────────────────────────────────────────────────────
PLOT_METRICS = {
    "NREM_Spindle"                 : "Spindle Count (NREM)",
    "SpindleDensity_per_NREMhr"    : "Spindle Density (/hr NREM)",
    "TotalNREMTimeSec"             : "Total NREM Time (s)",
    "Avg_SpindleDuration_NREM"     : "Avg Duration (s)",
    "Avg_SpindleAmplitude_NREM"    : "Avg Amplitude",
    "Med_SpindleAmplitude_NREM"    : "Median Amplitude",
    "Avg_NormSpindleAmplitude_NREM": "Avg Norm Amplitude",
    "Avg_SpindleHz_NREM"           : "Avg Spindle Hz",
    "Lower_threshold"              : "Lower Threshold",
    "Upper_threshold"              : "Upper Threshold",
}

COL_CLR = {"sham": "#4C72B0", "stim": "#DD8452"}
ncols = 5
nrows = (len(PLOT_METRICS) + ncols - 1) // ncols

fig, axes = plt.subplots(nrows, ncols, figsize=(18, 4.5 * nrows))
axes = axes.flatten()

for ax, (col, label) in zip(axes, PLOT_METRICS.items()):
    sv = df[df.Condition == "sham"].set_index("Mouse")[col].loc[MICE].values.astype(float)
    tv = df[df.Condition == "stim"].set_index("Mouse")[col].loc[MICE].values.astype(float)

    for s, t_ in zip(sv, tv):
        ax.plot([0, 1], [s, t_], color="gray", alpha=0.45, lw=1)

    for xi, (vals, cond) in enumerate([(sv, "sham"), (tv, "stim")]):
        ax.errorbar(xi, vals.mean(), yerr=vals.std(ddof=1) / np.sqrt(len(vals)),
                    fmt='o', color=COL_CLR[cond], ms=9, capsize=5, lw=2, zorder=5)

    row_ = stat_df[stat_df.Metric == col]
    if not row_.empty:
        p2 = row_.p_two_tailed.values[0]
        p1 = row_.p_one_tailed.values[0]
        d  = row_.Cohens_d.values[0]
        sig = (("***" if p2<0.001 else "**" if p2<0.01 else "*" if p2<0.05 else "")
               + f"  p2={p2:.3f} | p1={p1:.3f} | d={d:.2f}")
    else:
        sig = ""

    ax.set_title(f"{label}\n{sig}", fontsize=9)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Sham", "Stim"])
    ax.set_xlim(-0.5, 1.5)
    ax.spines[["top", "right"]].set_visible(False)

for ax in axes[len(PLOT_METRICS):]:
    ax.set_visible(False)

fig.suptitle(
    "Spindle EDA: Sham vs Stim  (NREM, 0–3h, n=8 mice)\n"
    "Statistics: paired t-test  |  p2=two-tailed  p1=one-tailed  d=Cohen's d",
    fontsize=11, fontweight="bold"
)
plt.tight_layout()
fig.savefig(os.path.join(OUT_DIR, "EDA_stim_vs_sham.png"), dpi=150, bbox_inches="tight")
print()
print("[3/3] Figure saved → EDA_stim_vs_sham.png")
