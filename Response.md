# Does sleep EEG predict MRI phase at the same moment?

*Working response to [Claude Conjecture #233](https://conjectures.claude.com/genome-gazing/233), 19 December 2026. Exploratory analysis in two sleepers.*

**Can the magnetic field of a sleep slow wave change MRI phase as the wave occurs?** We tested two predictions of this mechanism, timing and field direction. Our frontal model failed its prespecified test. A separate 56-channel prediction showed an association, but its sign reversed under a stricter spatial adjustment.

The [original study](https://conjectures.claude.com/genome-gazing/233) reports a slope of 0.59 in 15 sleepers and 0.01 after swapping EEG between similar heartbeat and breathing cycles. We fixed our code, windows and decision rule locally before accessing sleep MRI phase. We tested three 10-minute non-REM windows from two people in the same public dataset. We matched EEG to individual MRI slices, tested 525 changes between successive volumes and weighted the people equally. Our field model, noise adjustments and estimator differ, so the slope sizes cannot be compared directly.

**The direct test.** At nominal zero delay the frontal slope was -10.86. Replacing the EEG with samples from other times at similar cardiac and respiratory phases gave -15.98. The real timing ranked seventh of the 15 delays by absolute slope. Adding the frontal prediction increased held-out squared error by 3.29 parts per million on average.

**The strongest lead.** A secondary model using 56 EEG channels improved held-out prediction in both windows from one person and worsened it in the other. A coefficient fixed at +0.60 gave a small improvement in all three. In a retrospective check, 2.72% of the timing shifts matched or exceeded the distributed model's absolute slope. Allowing the strongest standardized result among six candidate patterns raised that fraction to 13.07%. These fractions describe the same two sleepers.

**The challenge.** Removing additional smooth spatial variation and three patterns learned during calibration changed the distributed slopes from +42.70, +9.26 and +5.61 to -2.98, -0.28 and -4.66. The stricter model kept 83% to 89% of the prediction's squared size. The positive alignment was concentrated in the component the extra adjustment removed. Its origin could be neuronal activity, movement, flow or a mixture.

**Field direction.** MRI phase should mainly sense the component along the scanner field. In a retrospective comparison we fitted all three directions together and removed them one at a time. Under standard adjustment, omitting the expected direction increased squared error by 5.68 parts per million of the baseline error. Omitting a transverse control increased it by 12.09. The control's slope changed sign between people. The expected direction kept its sign, but transferring its slope between people helped only one of them. These comparisons use the target recordings to fit the remaining terms.

The small sample, uncertain timing and scanner polarity, and sensitivity to model choices prevent a conclusion about neuronal origin or the absence of a weak effect. The remaining participants' sleep phase stays blind in this project.

**Question for the original investigators.** Could you share the signed field predictions, scan list, timing and polarity calibration, and nuisance model for the reported 15-person result? We would like to test whether its association also concentrates in the spatial patterns removed by stricter adjustment.

## Data and context

We analyzed selected windows and derived statistics from D. Picchioni, J. H. Duyn and J. A. de Zwart, [OpenNeuro ds005127 v2.0.3](https://doi.org/10.18112/openneuro.ds005127.v2.0.3), credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [acquisition methods](https://doi.org/10.1016/j.jneumeth.2018.09.019). Related public reports address [source ambiguity](https://sciscape.io/p/ce9cbd68fe148011c068a8eaca94ae8f94faab6f31a63745299647011ff2949e), [sensitivity](https://sciscape.io/p/ff0b662b2bac010117d93574629d883ea189fef96135bf5bb2d0be7cf4bd5401) and [an alternative frontal analysis](https://sciscape.io/p/e125ad8bc8cfafd0b02735ff341752452c04827e5fdb8ca6bdc5205414563c58). No claim of priority is made.

The researcher directed the project. OpenAI Codex implemented and ran the analysis, performed numerical checks and drafted this report. The evidence package distinguishes the initial local plan from subsequent exploratory comparisons.
