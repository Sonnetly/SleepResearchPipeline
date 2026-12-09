# SleepResearchPipeline

Tools for mouse sleep-scoring analysis.

## Sleep transition pipeline (Python + Codex)

The [`sleep-transition/`](sleep-transition/) package analyzes timestamped Sirenia
`<mouse>_<condition>_scores.tsv` files. It provides configurable ZT/analysis
windows and bins, raw and genuine **>=30 s** bouts, transition counts/rates and
probabilities, survival/competing-risk curves, mouse-level comparisons,
Prism-friendly Excel files, figures, and an offline HTML report.

- **설치·사용 설명서:** [README_KO.md](sleep-transition/README_KO.md)
- **분석 정의:** [definitions.md](sleep-transition/references/definitions.md)
- **설정 예제:** [configs/](sleep-transition/configs/)
- **검증 내역:** [VALIDATION.md](sleep-transition/VALIDATION.md)
- **Codex project skill:** [`.agents/skills/sleep-transition/SKILL.md`](.agents/skills/sleep-transition/SKILL.md)
- **Standalone skill:** [`sleep-transition/SKILL.md`](sleep-transition/SKILL.md)

From the repository root, using your Python environment:

```sh
python -m pip install -e ./sleep-transition
python -m sleep_transition init-config --output experiment.yaml
python -m sleep_transition inspect --input "/path/to/scores" --config experiment.yaml
python -m sleep_transition run --input "/path/to/scores" --config experiment.yaml --output "/path/to/results"
```

Edit `experiment.yaml` for each experiment. IDs, conditions and paths are not
hardcoded. The package contains synthetic tests; private research recordings,
generated analysis results, build artifacts and virtual environments are not
included. Arial is used when available, with any fallback recorded.

## Claude skills

Skills live in `.claude/skills/<skill-name>/SKILL.md`.

| Skill | What it does |
|---|---|
| [`sleep-analysis-automatic-tool`](.claude/skills/sleep-analysis-automatic-tool/SKILL.md) | Summarizes Sirenia-style `<mouse>_<sham/stim>_bout.tsv` exports into one Prism-ready xlsx (ALL-ALL and hourly Epochs, Minutes, %, Count, Length) |

### How to use

- **Claude Code**: clone this repo and run Claude Code inside it. Skills under `.claude/skills/` are picked up automatically as project skills.
- **Claude app (claude.ai / desktop)**: zip the skill folder (`sleep-analysis-automatic-tool/` with `SKILL.md` inside) and upload it as a custom skill in the Claude app settings.
- **Without Claude**: the full Python script (`build.py`) is embedded in `SKILL.md`. Copy it out and run
  `python3 build.py <folder with *_bout.tsv> ZT0-6_bout_summary.xlsx` (requires `openpyxl`).
