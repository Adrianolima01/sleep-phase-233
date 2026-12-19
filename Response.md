# Does sleep EEG predict MRI phase at the same moment?

*Adriano Lima · Working response to [Claude Conjecture #233](https://conjectures.claude.com/genome-gazing/233) · 19 December 2026*

**Can the magnetic field of a sleep slow wave change MRI phase as the wave occurs?** We tested two predictions of that mechanism. The change should coincide with the EEG wave, and the predicted field along the scanner axis should be more informative than the transverse components. Our frontal prediction failed three of eight prespecified checks. A secondary prediction peaked near zero delay, but the association changed sign under stricter spatial adjustment.

The [original report](https://conjectures.claude.com/genome-gazing/233) gives a slope of 0.59 in 15 sleepers and 0.01 after swapping EEG across similar heartbeat and breathing cycles. We used a different field model and estimator on three 10-minute non-REM windows from two people in the same public dataset. The slope scales differ. We [fixed the windows, primary analysis and decision rule locally](provenance/README.md) before opening their sleep MRI phase. We matched EEG to individual slices, tested 525 successive changes spanning 26.25 minutes after calibration and gave the two people equal weight.

## What did the recordings show?

**Frontal prediction.** The slope was −10.86 at nominal zero delay and −15.98 after the matched EEG swap. Zero ranked seventh of 15 by absolute slope and fell below the reference threshold from shifted EEG. Adding the frontal prediction increased average held-out squared error by 3.29 parts per million. These results weaken the case for our particular frontal prediction.

**The strongest lead.** With a separate 56-channel model, all three slopes were positive and prediction improved in two windows from the same person. In a retrospective comparison of 17 delays, the absolute mean slope was largest at zero. At +4 ms it was nearly identical. No single window peaked exactly at zero. Of the circular timing shifts, 2.72% reached the observed absolute slope. Allowing the strongest standardized result among six patterns raised this fraction to 13.07%. The shifts reuse the same two sleepers.

**Spatial adjustment.** Removing additional spatial curvature reduced the mean slope from +15.79 to +3.67. After removing three more patterns learned during calibration, the mean was −3.14. Every window reversed sign even though the stricter fit retained 83–89% of the adjusted predictor’s squared size. Zero delay now ranked tenth of 17 and the fitted prediction worsened held-out error in each window. Keeping the coefficient fixed at +0.60 still gave a small improvement in the single-axis prediction test. [Window results and controls](review/README.md)

**Field direction.** We fitted all three directions together and removed each in turn. Under standard adjustment, omitting the expected direction increased squared error by 5.68 ppm of the baseline error. Omitting one transverse control increased it by 12.09 ppm. The control's slope changed sign across people. The expected direction kept its sign, but transferring its slope helped only one person. These in-sample comparisons refit the other terms on the target data.

## Why the cause remains uncertain

Slow waves can coincide with movement, breathing and fluid flow. A matched-cycle swap cannot exclude artifacts that vary from one cycle to the next. Stronger spatial adjustment could remove both a real neuronal field and these competing effects. Changing the assumed field axis to allow for slice tilt preserved the reversal. The raw EEG timing check supports an incomplete final volume, while the precise excitation delay and scanner polarity remain uncertain.

Adding an exact model field of +0.60 to the same images changed the fitted coefficient by about +0.60. Subtracting the original fit cancels the shared background. There is no equivalent clean subtraction for a natural signal. The standard deviations of slopes across timing shifts were 7.15 and 5.06, much larger than that benchmark. Other current distributions that produced identical scalp voltages in our model gave very different recoveries. [Insertion tests](review/field_controls.csv) · [Source ambiguity](Source_model.md)

These observations cannot establish a neuronal source or exclude a weak effect. We have kept all other participants’ sleep MRI phase closed. Before expanding the sample, we would calibrate sensitivity and polarity against a known field and fix the model, minimum detectable effect and control comparisons.

**Question for the original investigators.** Could you share the signed field predictions or code, scan list, timing and polarity calibration, and nuisance model for the 15-person result? We would like to test whether its association also concentrates in the spatial patterns removed by stricter adjustment.

## Data and context

We analyzed selected windows and derived statistics from D. Picchioni, J. H. Duyn and J. A. de Zwart, [OpenNeuro ds005127 v2.0.3](https://doi.org/10.18112/openneuro.ds005127.v2.0.3), credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [acquisition methods](https://doi.org/10.1016/j.jneumeth.2018.09.019). Related public reports address [source ambiguity](https://sciscape.io/p/ce9cbd68fe148011c068a8eaca94ae8f94faab6f31a63745299647011ff2949e), [sensitivity](https://sciscape.io/p/ff0b662b2bac010117d93574629d883ea189fef96135bf5bb2d0be7cf4bd5401) and [an alternative frontal analysis](https://sciscape.io/p/e125ad8bc8cfafd0b02735ff341752452c04827e5fdb8ca6bdc5205414563c58). No claim of priority is made.

[Rebuild the measurements from public files](replay/README.md) · [Five-page report](Response.pdf) · [Methods and software checks](METHODS.md)

Under Adriano Lima’s direction, OpenAI Codex implemented and ran the analysis, performed numerical checks and drafted this report. The work is exploratory and has had no independent expert review.
