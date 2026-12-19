# Methods and verification

[Overview](README.md) · [Response](Response.md) · [Technical review](review/README.md) · [Supplement on source models](Source_model.md)

## Rebuild from the public recordings

The [recording replay](replay/README.md) starts with OpenNeuro's complex NIfTI scans and corrected EEG, timing markers, physiology, scoring and motion derivatives. It reselects the 26 EEG windows, builds the head models and fields, fits the three sleep windows and 12 awake controls, and reconstructs the tables and figure. It uses the five [locally frozen modules](provenance/README.md) with the dependencies in this checkout. The parent project and any earlier working cache are unnecessary. Use this route to check preprocessing and the fits to the images. The dataset authors’ coil reconstruction and EEG artifact correction are upstream.

## Reproduce the checks without raw data

From the folder containing this file, use Python 3.12 with NumPy. The verified environment used Python 3.12.14 and NumPy 2.3.5. No network or recording access is needed.

```text
python -B verify.py
```

This verifies the file hashes, rebuilds the decision and main statistics, checks 36 train/test comparisons, recomputes the timing fractions by two methods, refits direction comparisons to equivalent small matrices and reconstructs 416 model bounds. It also checks the [retrospective calculations](review_check.py) from their matrix products. Allow roughly 1 GB of free memory. Run without Python's optimization flags so checks remain enabled. This numerical replay of saved summaries skips preprocessing and image fitting. Hashes detect file changes relative to this copy. They do not authenticate an analysis date.

For new copies of the result tables, choose **fresh** destination directories.

```text
python -B direct_check.py ../new_tables
python -B direction_check.py ../new_directions
```

Omitting the directory compares against `measured/`. To regenerate the PDF, use Windows with Segoe UI, Georgia, Consolas and ReportLab 4.4.9, then run `python -B render.py ../review_copy.pdf`. The PDF is laid out separately from the shorter Markdown text.

### Optional historical comparison

Only the following two historical commands require the original local archive. They are unnecessary for either replay above. The first exported the summaries after checking 100 frozen artifacts and local event order. The second compared the model supplement against 96 earlier cases in the original processed cache. The current [recording replay](replay/run.py) instead computes the model from newly generated EEG and geometry files, then compares the final results against the supplied supplement.

```text
python -B provenance/extract.py ../Phase233 ../new_inputs
python -B provenance/source_check.py ../Phase233 ../c ../new_model
```

## What was fixed and when

See [the public plan excerpt and original analysis code](provenance/README.md). The original local project contains `direct/PLAN.md`, `direct/freeze.json` and `direct/results/acquisition.json`. The plan, code, three windows and awake results were hashed locally before acquiring the three sleep series. There was no independent timestamp or public registration. We analyzed only the selected windows. Both sleepers had contributed EEG to earlier exploratory work. No other person's sleep phase was opened in this project.

The frontal screen, both spatial adjustments, direction slopes, matched swap, time offsets, half waves, fixed coefficients and paired additions were in the local plan. The extra comparisons are exploratory. [Scope](SCOPE.md), [spatial decomposition](MEASURED_NOTE.md), [direction comparison](DIRECTION_NOTE.md) and [coefficient transfer](TRANSFER_NOTE.md) document how those questions arose. The [retrospective review](review/README.md) adds a 17-delay distributed comparison, stepwise spatial adjustments, header rotation, matched and mismatched inserted fields, a second implementation and a raw EEG trigger check. Those analyses used the same three sleep windows.

## Measurement

* S1a and S1b come from one sleeper, S2 from another. Each window has 200 volumes at three seconds per volume. The first 24 determine a mask and inverse variance weights. The remaining 176 give 175 successive changes, excluding the transition from calibration. The 525 test changes span 26.25 minutes. Each window includes all 50 slices with no invalid increments at retained voxels. All two-person summaries average within person before averaging people, giving weights ¼, ¼ and ½.
* The outcome is the sine of the phase difference between successive complex images. The principal angle and log-magnitude difference give separate checks. The EEG field uses average-referenced 0.5–2 Hz activity integrated over the nominal 36 ms echo interval at each slice, with 60 ms between slices. Hardware markers and the acquisition order constrain synchronization. Exact excitation delay, head alignment and scanner phase polarity remain uncertain.
* F uses a radial frontal patch driven by F3, Fz and F4. X, Y and Z are the rightward, anterior and superior field components from a distributed four-layer spherical model with 56 EEG electrodes. The nominal sensitive axis is Z. D is a smoother deep prediction. A and B add and subtract the same EEG-invisible current from the reference. They have equal source norm to each other and match the same modeled scalp voltages. This does not establish that either occurred in the brain.
* Standard adjustment removes a weighted plane per slice, time intercepts, changes in 26 pose and physiological terms and the pooled deep field. Strict adjustment also removes quadratic spatial terms and three calibration-derived patterns per slice. For a candidate x and outcome y after projection and weighting, the slope is `u/q` with `u = xᵀy` and `q = xᵀx`. The spatial controls reduce both outcome and predictor. The signed estimates use one fixed reconstruction convention. A slope of one means the small-angle response under the assumed forward model. The absolute slope values are not calibrated to the original team's estimator.

## Reading the results

| Question | Result and location |
| --- | --- |
| Did the primary analysis pass? | Five of eight checks passed. The absolute slope missed the shift threshold and the matched swap. The mean held-out error rose. See `measured/criteria.csv` and `inputs/source_record.json`. |
| Was timing distinctive? | The frontal slope at zero delay was seventh by absolute size among 15 delays. The largest was at +1,000 ms. This does not identify a physiological delay. See `measured/lags.csv`. |
| Did it predict held-out blocks? | `measured/held_predictions.csv` gives each window, person and mean. The baseline contains D. Both the temporal adjustment and coefficients were trained outside each of four contiguous test blocks, excluding five adjacent changes on both sides where available. A positive value is a reduction in held-out squared error normalized to the held baseline, multiplied by a million. Transferring a coefficient from the other sleeper leaves nuisance estimation in the training blocks of the target scan. |
| What did the extra spatial adjustment remove? | In `measured/spatial.csv` the standard slope decomposes exactly into `(u − u_strict)/q` and `u_strict/q` because the spaces are nested, including refitting D. Averaged over people, +18.55 and −2.76 give +15.79. The strict fit divides by its own smaller `q_strict` and gives −3.14. The principal angle gives the same sign reversal. The decomposition cannot distinguish artifact removal from removal of real signal. |
| Did the sensitive axis stand out? | `measured/direction.csv` and `direction_comparison.csv` compare the full D,X,Y,Z model with models dropping one axis. All drops share the same D-only denominator within outcome and window. The nominal Z contributed less than X for each person under standard adjustment. In the joint fit Z was positive in both people and X had opposite signs. X varies strongly across windows. These in-sample improvements include noise. |
| Could a fixed direction slope transfer? | `measured/direction_transfer.csv` holds a single slope fixed and refits D and the other two axes in the target. For fixed slope b, the reduction is `(2bu − b²q) × 10⁶ / SSE_D` with x adjusted against D and the other axes. This is conditional transfer, distinct from the time-block analysis. A fixed +0.60 on Z helped all windows under standard adjustment and hurt all three under strict adjustment. The +0.60 scenario was chosen as a benchmark, with −0.60 reported too. |
| Did the program recover a known field? | In the joint fits, adding +0.60 of Z to the measured angle changed the Z coefficient by 0.595–0.599. Absolute changes on X and Y were under 0.0005. Subtracting two fits cancels their shared background. This checks software response and cannot establish power to detect a natural effect. |
| Did alternative currents matter? | A and B gave opposite signed slopes in each of the three windows. Their group summaries had the same sign. See `measured/measurements.csv`. The two fitted half-wave slopes for F also disagreed in sign in the group. |
| Are the awake comparisons equivalent? | No. The 12 awake backgrounds were paired with separate EEG. Four showed Z sign changes after strict adjustment, including two positive-to-negative changes. These recordings differ in duration and condition. `measured/context.csv` gives descriptive context. |

The [single-axis prediction check](review/orientation.csv) tests a different baseline from the conditional direction transfer above. It compares D with D plus Z in held-out time blocks. Under stricter adjustment, the fitted Z coefficient increased error in each window. Fixing Z to +0.60 instead saved an average of 0.24 ppm. In contrast, the conditional transfer calculation fits the remaining directions on the target data. The sign of the prediction gain need not agree across these estimators.

## Timing comparisons

The matched swap pairs differences at least 18 seconds apart, minimizing discrepancies in heartbeat, pulse oximeter and breathing phases at both ends across slices. Artifacts varying between cycles can persist in the true-time fit. The separate circular shifts use offsets 6 through 169 inclusive out of 175, leaving the nuisance model and D unshifted. The original 50,000 draws with seed 233147 set the frontal absolute 95th percentile at 17.70. The complete grid gives 17.64 and leaves the decision unchanged.

[Timing table](measured/timing.csv) enumerates 164³ = 4,410,944 combinations. All candidates use the same offset in a given window. For each model, count shifted absolute equal-person slopes at least as large as the observed absolute slope. For the six-way check divide each model's absolute slope by its own shift standard deviation, with no centering, and take the largest across F,Z,X,Y,A,B at each combination. Compare that maximum to the observed scaled score of the specified model. For Z the fractions are 2.72% and 13.07%. Substituting `u/√q` for `u/q` gives 2.34% and 11.72%.

The [separate axis score](measured/axes.csv) compares standardized absolute Z with the larger standardized absolute X or Y, each fitted with D alone. Shifts reached its observed advantage 18.12% of the time. The score uses a different normalization and set of covariates from the joint-direction comparison. The 4.4 million combinations reuse three short recordings. They do not create independent observations, valid population p values or an adjustment for every exploratory analysis.

## Credits and data use

The starting point was a feasibility pilot on EEG timing and awake controls. The [original conjecture](https://conjectures.claude.com/genome-gazing/233) and [related reports](Response.md#data-and-context) provide context. The analysis uses the same public data with a different model. We make no claim of priority or independent replication. OpenAI Codex implemented and ran the analysis, checked results and drafted the text under the project owner’s direction.

Selected data and derived statistics from Dante Picchioni, Jeff H. Duyn and Jacco A. de Zwart, [OpenNeuro ds005127 v2.0.3](https://doi.org/10.18112/openneuro.ds005127.v2.0.3), [acquisition paper](https://doi.org/10.1016/j.jneumeth.2018.09.019). The pinned [LICENSE](https://github.com/OpenNeuroDatasets/ds005127/blob/d2514e77f6aec06b912ec366536d9bc08a62dc92/LICENSE) specifies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) while [dataset metadata](https://github.com/OpenNeuroDatasets/ds005127/blob/d2514e77f6aec06b912ec366536d9bc08a62dc92/dataset_description.json) lists CC0. This package follows the attribution file. We selected excerpts, processed signals, derived models, combined measurements and replaced recording identifiers with local labels. No endorsement is implied. No individual images, waveforms or template files are included.

The [manifest and file checksums](replay/selection.json) allow matching to public recordings. Keep local caches and working outputs private. The [FieldTrip template sources](replay/README.md#data-and-templates) retain their own terms. The [MIT license](LICENSE) covers the project code. Please [cite this software](CITATION.cff) and credit the data and template providers separately.
