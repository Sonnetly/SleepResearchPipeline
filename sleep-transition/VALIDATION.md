# Release validation — 1.0.0

Validated on Python 3.12 in the selected Linux workspace. Tested dependency
versions are listed in `requirements-tested.txt`. Windows instructions are
provided in `README_KO.md`; a native Windows execution was not performed here.

## Checks completed

- **45 automated tests passed.** Synthetic fixtures exercise code mapping,
  configurable input paths and manifests, epoch validation, end-row clipping,
  exact exposure, global ZT bin alignment, partial-bin eligibility, no bridging
  of short bouts or gaps, source/both qualification, exactly-30-second events,
  known-answer KM/CIF, censoring, mouse-level aggregation, BH/Holm adjustment,
  explicit-event probabilities and CLI-to-readable-workbook integration.
- Five actual Sirenia score files were processed through the complete pipeline.
  Their 10-second epoch and small export-boundary offsets matched the prior
  input audit. Whole-window raw counts equalled the sum of time-bin counts.
- The example run generated `summary.xlsx`, five Prism-oriented workbooks,
  complete TSV tables, optional Parquet tables, 22 figure panels in PNG/PDF/SVG,
  and an offline HTML report. Every workbook was reopened successfully; 22
  embedded report images and 59 local links were checked.
- The code SHA256 values recorded by the example run matched the release
  source. Input hashes, effective settings, software versions and seed are
  included in each run's provenance.
- The built wheel was imported outside the source checkout and executed
  end-to-end, including the packaged scientific-definition resource.
- Separate synthetic data with adequate mice/events exercised Cox bootstrap,
  raw PH diagnostics and Poisson/negative-binomial GEE fit paths. Insufficient
  information produces explicit skipped/point-only status rather than a made-up
  estimate. The provided actual example has too few complete mouse pairs for
  the default inferential gate, so its HR models are correctly skipped.

## Interpretation and environment limits

- Arial was unavailable in this workspace; example figures use **Liberation
  Sans**, recorded in `run_info/font_info.json`. Arial is used if installed or
  supplied through `output.font_path`. No font file is redistributed.
- Genuine Cox uses delayed entry. The installed lifelines backend does not
  implement Schoenfeld residuals for delayed entry; that PH diagnostic is marked
  unavailable with a reason. HR outputs are labelled exploratory.
- Group survival curves are descriptive pooled-bout estimates; available
  confidence intervals resample mice. They are not equal-weight mouse-average
  curves or bout-independent inference.
- Standard Prism KM does not reproduce delayed entry, competing-risk CIF or
  mouse-cluster uncertainty. XY estimates are ready for graphing; Prism-specific
  censor-paste syntax was not tested against a running Prism installation.
- The conservative default caps observation at header End. It does not claim
  to resolve every Sirenia export's terminal-row semantics. A verified profile
  can explicitly use `full_last_epoch`.
- EEG spectra and spindle detection need signal inputs and are outside this
  score-only package. Explicit event onsets support the optional fixed-lag
  stimulation-aligned analysis.

Private research recordings are excluded from the source/skill distribution.
