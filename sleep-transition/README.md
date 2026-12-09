# Sleep transition pipeline

A configurable Python package and bundled Codex skill for timestamped Sirenia
sleep-score TSV files. It produces transition counts/rates/probabilities,
raw and genuine-bout analyses, survival and competing-risk curves, optional
event-aligned probabilities, Prism-friendly Excel files, figures and an offline
HTML report.

See [README_KO.md](README_KO.md) for installation, settings and usage, and
[SKILL.md](SKILL.md) for the Codex workflow. Scientific definitions are in
[references/definitions.md](references/definitions.md).

```sh
python -m pip install .
sleep-transition init-config --output experiment.yaml
sleep-transition inspect --input /path/to/scores --config experiment.yaml
sleep-transition run --input /path/to/scores --config experiment.yaml --output /path/to/results
```

Experiment IDs, conditions and paths are read from inputs/settings. The default
genuine threshold is **>=30 seconds**; short bouts and missing observations
are never bridged. Arial is used when available and any fallback is recorded.

The source/skill distribution contains synthetic tests only, without private
research recordings.
