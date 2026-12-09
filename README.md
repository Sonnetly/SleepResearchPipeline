# SleepResearchPipeline

Tools for mouse sleep-scoring analysis.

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
