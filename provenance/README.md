# How the measurements were made

[Overview](../README.md) · [Plan excerpt](PLAN_EXCERPT.md) · [Local record](order.json) · [Recording replay](../replay/README.md) · [Statistical replay](../METHODS.md)

The project fixed a small exploratory sleep subset after working with EEG, awake MRI and models. The first two sleep windows come from the same person. The third comes from a second person. They were outside the 12-person development group and had contributed EEG to prior explorations. Selection was not blind to EEG. The remaining sleep phase was kept closed.

## Local order of events

1. **18 December 2026, 20:25:51 UTC.** The target list, local decision rule, code, inputs and awake results were recorded. The original manifest listed 100 artifacts. All 100 matched their recorded hashes when preparing this release.
2. **18 December 2026, 20:26:09 UTC.** The acquisition log records starting the three selected sleep series. Only the three specified windows entered the analysis.
3. **After measurement.** Exploratory reanalyses examined the [timing combinations](../SCOPE.md), [alignment removed by spatial controls](../MEASURED_NOTE.md), [unique contribution of each field direction](../DIRECTION_NOTE.md) and [transfer of individual coefficients](../TRANSFER_NOTE.md).

The ordering above comes from local files. There was no public registration or independent timestamp. [order.json](order.json) is a summary and omits the sensitive file list. It cannot independently establish when the original records were created. The full local record and raw scans are outside this release.

## What readers can inspect

The [plan excerpt](PLAN_EXCERPT.md) omits the original acquisition keys and run table. These five files are byte-for-byte copies of calculation code recorded in the original local plan. [The recording replay](../replay/run.py) checks their hashes before loading them. [Local bindings](../replay/base.py) provide paths, the selected windows and the required modules. The remaining dependencies were adapted for this release after the measurements. The recording replay and [offline statistical check](../verify.py) both work without the parent project.

| Original source | Role |
| --- | --- |
| [predict.py](frozen/predict.py) | Construct field maps, slice-level predictions and the matched-cycle assignment. |
| [engine.py](frozen/engine.py) | Form phase increments, fit the spatial and temporal adjustments, and evaluate held-out time blocks. |
| [decision.py](frozen/decision.py) | Apply the prespecified descriptive screen. |
| [distributed.py](frozen/distributed.py) | Compare time shifts in the distributed field and alternative currents. |
| [filters.py](frozen/filters.py) | Compute the folded-template comparison on the sparse grid. |

The [historical extraction script](extract.py) exports compact summary inputs from the original project. The new [measurement code](../replay/measure.py) constructs them from a fresh run. [source_check.py](source_check.py) computes the source-model supplement using newly built EEG and geometry products. Its optional historical command also checks 96 comparisons against the local parent archive.

## What is shared

The [input tables](../inputs/) and compressed arrays store window summaries, cross-products, shift scores, fold statistics and small model matrices. Sleep labels are S1a, S1b and S2. Awake labels R01–R12 refer to separate control recordings. The 26 template designs in the [model supplement](../Source_model.md) cover 14 people and do not count as additional measured sleep MRI outcomes. We omit raw recordings and literal acquisition identifiers. The [selection manifest](../replay/selection.json) is intentionally linkable to the public dataset through hashed filenames and content digests.

See [data credits and the license metadata note](../METHODS.md#credits-and-data-use). The public dataset's attribution does not imply that its authors endorse this work.
