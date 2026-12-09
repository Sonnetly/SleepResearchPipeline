"""Portable, offline HTML reports for sleep-state transition analyses.

Only local output artifacts are linked. Figures are embedded as data URLs so the
HTML file remains readable after it is copied away from its run directory.
"""
from __future__ import annotations

import base64
from collections import defaultdict
from html import escape
import json
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd

from . import __version__
from .models import AnalysisBundle


MODE_LABELS = {
    "raw": "Raw · 모든 유효 전이",
    "genuine_source": "Genuine source · 출발 bout 기준",
    "genuine_both": "Genuine both · 출발·도착 bout 기준",
}


def _table(frame: pd.DataFrame | None, columns: list[str] | None = None,
           limit: int = 300, empty: str = "해당 표에 표시할 결과가 없습니다.") -> str:
    if frame is None or not isinstance(frame, pd.DataFrame) or frame.empty:
        return f'<p class="muted">{escape(empty)}</p>'
    selected = [c for c in (columns or list(frame.columns)) if c in frame.columns]
    if not selected:
        return f'<p class="muted">{escape(empty)}</p>'
    view = frame.loc[:, selected].head(limit).copy()
    # Flatten values such as list-valued QC messages; no content is trusted HTML.
    for col in view:
        if view[col].dtype == object:
            view[col] = view[col].map(
                lambda value: json.dumps(value, ensure_ascii=False, default=str)
                if isinstance(value, (dict, list, tuple)) else value
            )
    html = view.to_html(index=False, escape=True, na_rep="NA", border=0,
                        classes="data-table", float_format=lambda x: f"{x:.6g}")
    note = ""
    if len(frame) > limit:
        note = (f'<p class="muted">전체 {len(frame):,}행 중 {limit:,}행을 표시합니다. '
                '전체 결과는 연결된 Excel/TSV를 확인하세요.</p>')
    return '<div class="table-scroll">' + html + '</div>' + note


def _as_frame(tables: dict | None, key: str) -> pd.DataFrame:
    value = (tables or {}).get(key)
    return value if isinstance(value, pd.DataFrame) else pd.DataFrame()


def _safe_relative(path: str | Path, output_dir: Path) -> tuple[Path, str] | None:
    """Accept existing local artifacts contained in the current run directory."""
    try:
        candidate = Path(path)
        full = candidate.resolve() if candidate.is_absolute() else (output_dir / candidate).resolve()
        relative = full.relative_to(output_dir.resolve())
        if not full.exists():
            return None
        return full, relative.as_posix()
    except (OSError, ValueError, TypeError):
        return None


def _artifact_links(artifacts: dict | None, output_dir: Path) -> str:
    rows = []
    seen: set[str] = set()
    for label, value in (artifacts or {}).items():
        if not isinstance(value, (str, Path)):
            continue
        resolved = _safe_relative(value, output_dir)
        if resolved is None or resolved[1] in seen:
            continue
        seen.add(resolved[1])
        href = quote(resolved[1], safe="/")
        rows.append(f'<li><a href="{escape(href, quote=True)}">'
                    f'{escape(str(label))}</a> '
                    f'<span class="muted">{escape(resolved[1])}</span></li>')
    # Reproducibility files are created by the orchestrator and may not be in
    # the exporter's artifact dictionary.
    for folder in ("run_info", "prism"):
        directory = output_dir / folder
        if directory.is_dir():
            for path in sorted(directory.iterdir()):
                if not path.is_file():
                    continue
                relative = path.relative_to(output_dir).as_posix()
                if relative in seen:
                    continue
                seen.add(relative)
                rows.append(f'<li><a href="{quote(relative, safe="/")}">'
                            f'{escape(relative)}</a></li>')
    return '<ul class="artifact-list">' + ''.join(rows) + '</ul>' if rows else (
        '<p class="muted">연결 가능한 산출물이 없습니다.</p>')


def _figure_sections(figures: list[dict] | None, output_dir: Path) -> str:
    grouped: dict[str, list[dict]] = defaultdict(list)
    for item in figures or []:
        if isinstance(item, dict):
            grouped[str(item.get("category", "Figures"))].append(item)
    rendered = []
    for category, items in grouped.items():
        cards = []
        for item in items:
            resolved = _safe_relative(item.get("path", ""), output_dir)
            if resolved is None:
                continue
            path, relative = resolved
            image_path = path if path.suffix.lower() == ".png" else path.with_suffix(".png")
            title = str(item.get("title", path.stem))
            href = quote(relative, safe="/")
            if image_path.exists() and image_path.suffix.lower() == ".png":
                encoded = base64.b64encode(image_path.read_bytes()).decode("ascii")
                image = (f'<img loading="lazy" alt="{escape(title, quote=True)}" '
                         f'src="data:image/png;base64,{encoded}">')
            elif path.suffix.lower() == ".svg":
                encoded = base64.b64encode(path.read_bytes()).decode("ascii")
                image = (f'<img loading="lazy" alt="{escape(title, quote=True)}" '
                         f'src="data:image/svg+xml;base64,{encoded}">')
            else:
                image = '<p class="muted">이 형식은 아래 파일 링크로 열 수 있습니다.</p>'
            cards.append('<figure><figcaption>' + escape(title) + '</figcaption>'
                         + image + f'<a class="file-link" href="{escape(href, quote=True)}">'
                         + escape(relative) + '</a></figure>')
        if cards:
            rendered.append('<details class="figure-group" open><summary>'
                            + escape(category) + f' · {len(cards)} figures</summary>'
                            + '<div class="figure-grid">' + ''.join(cards)
                            + '</div></details>')
    return ''.join(rendered) or '<p class="muted">이 실행에서는 그림을 생성하지 않았습니다.</p>'


def _configuration_summary(config: dict, bundle: AnalysisBundle) -> pd.DataFrame:
    time = config.get("time", {})
    analysis = config.get("analysis", {})
    survival = config.get("survival", {})
    output = config.get("output", {})
    window = analysis.get("window", {})
    rows = [
        ("Software", f"sleep-transition {__version__}"),
        ("Timezone", time.get("timezone", "")),
        ("Lights on / off", f'{time.get("lights_on", "")} / {time.get("lights_off", "")}'),
        ("Target window", json.dumps(window, ensure_ascii=False, default=str)),
        ("Bin", f'{analysis.get("bin_seconds", "")} seconds; {analysis.get("bin_basis", "")} alignment'),
        ("Genuine", f'{analysis.get("genuine_operator", ">=")} {analysis.get("genuine_seconds", 30)} seconds'),
        ("Epoch expected", f'{time.get("expected_epoch_seconds", "")} seconds'),
        ("Epochs detected", ', '.join(str(x) for x in sorted({r.epoch_seconds for r in bundle.recordings}))),
        ("Epoch label / terminal interval", f'{time.get("epoch_label", "start")} / {time.get("final_epoch_policy", "")}'),
        ("Survival CI", f'mouse-cluster bootstrap; {survival.get("bootstrap_samples", "")} resamples; seed {survival.get("seed", "")}'),
        ("Requested font", output.get("font_family", "Arial")),
    ]
    return pd.DataFrame(rows, columns=["Setting", "Applied value"])


def write_report(bundle: AnalysisBundle, survival: dict, statistics: dict,
                 config: dict, output_dir: Path, figures: list,
                 artifacts: dict) -> Path:
    """Write an escaped, offline report and return its absolute local path."""
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    n_mice = len({str(r.mouse_id) for r in bundle.recordings})
    conditions = sorted({str(r.condition) for r in bundle.recordings})
    whole_windows = bundle.windows
    if "window_kind" in whole_windows:
        whole_windows = whole_windows[whole_windows.window_kind == "whole"]
    valid_seconds = (pd.to_numeric(whole_windows.get("valid_seconds", pd.Series(dtype=float)),
                                   errors="coerce").sum())
    qc = bundle.qc
    qc_status_column = next((c for c in ("qc_status", "status") if c in qc), None)
    qc_counts = qc[qc_status_column].astype(str).value_counts().to_dict() if qc_status_column else {}
    qc_text = ', '.join(f'{k}: {v}' for k, v in qc_counts.items()) or "QC 표 참조"
    metrics = bundle.metrics.copy()
    if "window_kind" in metrics:
        metrics = metrics[metrics.window_kind == "whole"]
    requested = config.get("analysis", {}).get("report_transitions", [])
    if requested and "transition" in metrics:
        metrics = metrics[metrics.transition.isin(requested)]
    if "source_seconds" in metrics:
        metrics["source_hours"] = pd.to_numeric(metrics.source_seconds, errors="coerce") / 3600
    metric_columns = ["mouse_id", "condition", "session_id", "mode", "transition",
                      "transition_count", "accepted_transition_count", "unknown_transition_count",
                      "source_hours", "source_time_rate_per_hour", "coverage", "qc_status"]
    qc_columns = ["recording_id", "mouse_id", "raw_mouse_id", "condition", "session_id",
                  "path", "file", "filename", "source_file", "start_local", "end_local", "header_start", "header_end", "epoch_seconds",
                  "n_rows", "rows", "header_count", "target_start_local", "target_end_local",
                  "expected_seconds", "valid_seconds", "coverage", "edge_loss_start_s",
                  "edge_loss_end_s", "missing_start_seconds", "missing_end_seconds", "internal_gap_seconds", "status", "qc_status", "warnings"]
    # Preserve nonstandard QC fields when no standard fields are present.
    if not any(c in qc for c in qc_columns):
        qc_columns = None
    survival_summaries = _as_frame(survival, "summaries")
    survival_status = _as_frame(survival, "status")
    model_sections = []
    for key, label in (("paired", "개체 단위 조건 비교"),
                       ("count_models", "노출시간을 반영한 count 모델"),
                       ("cox", "Cause-specific hazard ratio")):
        model_sections.append('<h3>' + label + '</h3>' + _table(_as_frame(statistics, key), limit=120))
    font_note = ''
    for font_path in (output_dir / "run_info" / "font_info.json", output_dir / "run_info" / "font.json"):
        if font_path.exists():
            try:
                font_note = ('<p class="note">실제 그림 font: <code>'
                             + escape(json.dumps(json.loads(font_path.read_text()),
                                                 ensure_ascii=False, default=str)) + '</code></p>')
            except (OSError, ValueError):
                pass
            break
    threshold = config.get("analysis", {}).get("genuine_seconds", 30)
    operator = escape(str(config.get("analysis", {}).get("genuine_operator", ">=")))
    content = f'''<!doctype html>
<html lang="ko"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Sleep transition analysis · {escape(output_dir.name)}</title>
<style>
:root{{--ink:#172c40;--muted:#526475;--accent:#126e82;--line:#dce4eb;--paper:#fff;--wash:#f2f6f9}}
*{{box-sizing:border-box}}body{{margin:0;background:var(--wash);color:var(--ink);font:15px/1.65 Arial,"Noto Sans CJK KR",sans-serif}}
main{{max-width:1450px;margin:auto;padding:32px 28px 70px}}header{{background:#143b50;color:white;border-radius:14px;padding:30px 34px}}
header p{{color:#d4e5ef;margin-bottom:0}}h1{{font-size:30px;line-height:1.2;margin:0}}h2{{font-size:22px;margin:0 0 14px}}h3{{font-size:17px;margin:24px 0 8px}}
section{{background:var(--paper);padding:26px;margin-top:22px;border:1px solid var(--line);border-radius:12px}}p{{margin:8px 0 14px}}a{{color:var(--accent)}}
nav{{display:flex;gap:18px;flex-wrap:wrap;margin:20px 0}}nav a{{font-weight:bold}}.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:14px;margin:22px 0}}
.card{{background:white;border:1px solid var(--line);padding:18px;border-radius:10px}}.number{{font-size:26px;font-weight:bold;display:block}}.muted{{color:var(--muted);font-size:13px}}
.table-scroll{{overflow-x:auto;max-height:680px;border:1px solid var(--line);border-radius:7px}}table{{border-collapse:collapse;width:100%;font-size:13px;white-space:nowrap}}th{{background:#edf4f7;position:sticky;top:0;text-align:left}}th,td{{padding:8px 11px;border-bottom:1px solid var(--line)}}tbody tr:nth-child(even){{background:#fafcfd}}
.note{{padding:12px 16px;background:#edf6f7;border-left:4px solid var(--accent);border-radius:4px}}.artifact-list{{columns:2;column-gap:36px;padding-left:22px}}.artifact-list li{{break-inside:avoid;margin-bottom:8px}}.artifact-list span{{display:block}}
code{{font:12px/1.5 monospace;overflow-wrap:anywhere}}.figure-group{{margin:14px 0}}summary{{cursor:pointer;font-weight:bold;padding:12px;background:#edf4f7;border-radius:6px}}
.figure-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,470px),1fr));gap:20px}}figure{{margin:18px 0;background:#fff;border:1px solid var(--line);padding:14px;border-radius:8px;min-width:0}}figure img{{width:100%;height:auto}}figcaption{{font-weight:bold;margin-bottom:8px}}.file-link{{font-size:12px;overflow-wrap:anywhere}}footer{{margin-top:28px;font-size:12px;color:var(--muted)}}
@media(max-width:650px){{main{{padding:16px 10px}}header,section{{padding:20px 16px}}h1{{font-size:24px}}.artifact-list{{columns:1}}}}
@media print{{body{{background:#fff}}main{{padding:0}}section,header{{break-inside:avoid}}.table-scroll{{max-height:none;overflow:visible}}nav{{display:none}}}}
</style></head><body><main>
<header><h1>Sleep transition analysis</h1><p>{escape(output_dir.name)} · Python package v{escape(__version__)}</p></header>
<nav><a href="#qc">입력 QC</a><a href="#metrics">Count / rate</a><a href="#survival">Survival</a><a href="#statistics">조건 비교</a><a href="#figures">그림</a><a href="#downloads">파일</a><a href="#definitions">정의</a></nav>
<div class="cards"><div class="card"><span class="number">{len(bundle.recordings)}</span>recordings</div><div class="card"><span class="number">{n_mice}</span>mice</div><div class="card"><span class="number">{valid_seconds / 3600:.3f} h</span>전체 파일의 target 내 유효 관찰시간 합</div><div class="card"><span class="number">{len(conditions)}</span>conditions: {escape(', '.join(conditions))}</div></div>
<section><h2>실행 설정</h2>{_table(_configuration_summary(config, bundle), limit=50)}{font_note}
<p class="note">분석 목표 구간과 실제 관찰 범위를 분리하고, 두 구간이 겹치는 시간만 계산했습니다. 서로 다른 epoch 격자나 부족한 경계 시간을 자동으로 이동·채움 처리하지 않습니다.</p></section>
<section id="qc"><h2>입력과 coverage</h2><p>{escape(qc_text)}</p>{_table(qc, qc_columns)}
<h3>목표 구간 / 시간 bin / phase별 관찰 범위</h3><p class="muted">coverage는 목표 구간 안의 관찰 비율이고, nominal_bin_coverage는 원래 전체 bin 길이에 대한 관찰 비율입니다. 그룹 time-course는 후자를 기준으로 짧은 경계 조각을 제외하며, X축은 원래 bin 중심을 사용합니다.</p>{_table(bundle.windows, ["recording_id", "window_kind", "bin_label", "bin_start_s", "bin_end_s", "zt_start", "zt_end", "nominal_zt_start", "nominal_zt_end", "expected_seconds", "valid_seconds", "coverage", "nominal_bin_coverage", "group_eligible", "status"])}
<p class="muted">Coverage가 낮거나 내부 gap이 있는 기록은 descriptive 표에 남을 수 있습니다. 그룹 비교 포함 여부와 개체별 분모는 QC/metrics 원자료를 확인하세요. Header End에서 마지막 interval을 제한하는 정책은 실제 정보 손실과 구분되는 입력 해석 규칙입니다.</p></section>
<section id="metrics"><h2>전체 target 구간의 count와 source-time rate</h2>{_table(metrics, metric_columns)}
<p class="muted">단위: source_time_rate_per_hour = transitions / source-state hour. 위 표는 recording/session별 값이며, 그룹 그림은 먼저 mouse 내 반복 session을 집계합니다. NA는 계산 불가·분모 없음·자격 미확정을 나타내며 관찰된 0과 다릅니다. 여러 전이의 W/S와 stage 결과는 서로 겹치므로 합쳐 총 전이 수로 사용하지 않습니다.</p></section>
<section id="survival"><h2>Survival과 목적지별 누적 전이확률</h2>
<p>KM은 해당 상태에서 어떤 다른 상태로든 이탈하는 시간을 분석합니다. 목적지별 누적확률은 competing risks를 보존한 CIF입니다. 여러 bout를 합친 곡선은 pooled-bout descriptive estimate이며 마우스별 동일가중 평균과 다릅니다. 신뢰구간은 충분한 마우스가 있을 때 mouse-cluster bootstrap으로 계산합니다.</p>
{_table(survival_summaries, limit=150)}<h3>Survival 처리 상태</h3>{_table(survival_status, limit=150)}
<p class="muted">Genuine survival은 출발 bout 기준의 조건부 분석입니다. ≥ threshold이면 정확히 threshold에서 끝나는 event도 포함합니다. 출발·도착 모두 기준을 충족하는 genuine_both를 이유로 실제 이탈을 censor 처리하지 않습니다. 시작을 모르는 bout와 follow-up이 부족한 bout의 제외 이유는 survival input/status 표에 남습니다.</p></section>
<section id="statistics"><h2>조건 비교</h2><p>독립 반복 단위는 mouse입니다. 자료가 부족하거나 모델이 추정되지 않으면 효과·p값을 만들어 내지 않고 아래 상태 표에 이유를 기록합니다. Rate ratio와 hazard ratio는 다른 지표입니다.</p>
{''.join(model_sections)}<h3>모델·검정 상태</h3>{_table(_as_frame(statistics, "status"), limit=200)}</section>
<section id="figures"><h2>그림</h2>{_figure_sections(figures, output_dir)}</section>
<section id="downloads"><h2>Excel · Prism · 근거 데이터</h2>{_artifact_links(artifacts, output_dir)}
<p class="muted">그림은 이 HTML 안에 포함되어 있습니다. 파일 링크는 원래 run 폴더 구조를 함께 보관해야 열립니다. Prism의 일반 KM 재계산만으로 delayed entry, mouse-cluster CI 또는 CIF가 재현되지는 않습니다. 이 결과들은 추정 곡선과 CI의 XY 표를 사용하세요. Duration/event 원자료의 event=1은 실제 이탈, event=0은 censor입니다.</p></section>
<section id="definitions"><h2>분석 정의</h2>
<table><thead><tr><th>항목</th><th>정의</th></tr></thead><tbody>
<tr><td>Raw</td><td>유효한 원본 인접 score에서 실제 관찰된 전이</td></tr>
<tr><td>Genuine source</td><td>출발 bout 길이 {operator} {escape(str(threshold))}초. 도착 길이 무관</td></tr>
<tr><td>Genuine both</td><td>출발·도착 bout 길이가 모두 {operator} {escape(str(threshold))}초. 자격 미확정은 0으로 처리하지 않음</td></tr>
<tr><td>짧은 bout / UNKNOWN</td><td>삭제하거나 양옆을 연결하지 않음. NR→짧은 W→R에서 NR→R를 만들지 않음</td></tr>
<tr><td>W/S</td><td>NR과 R을 S로 합친 후 bout를 다시 구성. Stage별 bout와 자격이 달라질 수 있음</td></tr>
<tr><td>Transition count</td><td>해당 방향의 실제 전이 수. Count는 정수이며 coverage 비율로 보정하지 않음</td></tr>
<tr><td>Source-time rate</td><td>전이 수 / 자격을 충족한 출발 상태의 관찰시간(h). Genuine에서도 처음 threshold 초를 자동 제외하지 않음</td></tr>
<tr><td>Recording frequency</td><td>전이 수 / 전체 유효 기록시간(h). 분모는 raw/genuine에서 동일</td></tr>
<tr><td>Epoch probability</td><td>해당 pair 수 / 유효한 출발→next pair 수. Self-transition이 분모에 포함되며 epoch/lag에 의존</td></tr>
<tr><td>Exit destination fraction</td><td>해당 목적지 전이 수 / 자격을 충족한 source의 전체 실제 이탈 수. Self-transition 제외</td></tr>
<tr><td>Bin</td><td>전체 기록에서 bout/event를 만든 후 timestamp로 집계. Exposure는 실제 overlap 초수</td></tr>
<tr><td>Censoring</td><td>목표 끝·기록 끝·gap을 가짜 전이로 만들지 않음. Exposure 끝과 마지막 평가 가능한 exit 경계를 구분</td></tr>
<tr><td>Genuine both 미확정 범위</td><td>하한/상한은 목적지 자격 불확실성에 따른 identification bounds이며 통계적 CI가 아님</td></tr>
</tbody></table></section>
<footer>sleep-transition {escape(__version__)} · 이 보고서는 로컬 계산 산출물입니다. 원본 파일, 실제 설정, software version과 해시는 run_info에 보존합니다.</footer>
</main></body></html>'''
    destination = output_dir / "report.html"
    destination.write_text(content, encoding="utf-8")
    return destination
