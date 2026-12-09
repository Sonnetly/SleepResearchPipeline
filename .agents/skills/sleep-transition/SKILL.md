---
name: sleep-transition
description: Analyze Sirenia sleep-score TSV folders with the repository's Python pipeline: configurable ZT windows and bins, raw and genuine bouts, transition counts/rates, survival and competing risks, Prism exports, and figures.
---

# Sleep transition

Use the shared skill and Python package in this repository. First read
[the complete skill instructions](../../../sleep-transition/SKILL.md), then
follow that workflow. Resolve its README, references, scripts, and package paths
relative to `sleep-transition/`, which contains the complete standalone skill.

The Python package root is `sleep-transition/` at the repository root. Use an
existing compatible Python environment, or install it in a virtual environment:

```sh
python -m pip install -e ./sleep-transition
python -m sleep_transition init-config --output experiment.yaml
python -m sleep_transition inspect --input "/path/to/scores" --config experiment.yaml
python -m sleep_transition run --input "/path/to/scores" --config experiment.yaml --output "/path/to/results"
```

Read [the Korean user guide](../../../sleep-transition/README_KO.md) for Windows
commands, configuration, input manifests and output interpretation. Mouse IDs,
conditions and any explicitly confirmed aliases belong to each experiment's
inputs/settings. Do not reuse an alias from a different experiment. Keep raw
research recordings, generated results and local environments out of commits.
