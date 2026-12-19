# Why the neuronal mechanism remains unresolved

[Overview](../README.md) · [Recording replay](../replay/README.md) · [Numerical checks](../review_check.py) · [Original analysis plan](../provenance/PLAN_EXCERPT.md)

**The data support a test of timing and field direction. They have not identified the cause of the phase changes.** The frontal test failed three of its original checks. A second prediction using 56 EEG channels peaked near zero delay under one adjustment. Removing more spatial variation changed its sign, its timing rank and its ability to predict unseen time blocks. An immediate phase change could reflect a neuronal field or an artifact synchronized to the slow wave.

This technical review uses the same three 10-minute windows from two people. It is a retrospective computational check within the project. It has had no independent clinical or physics review. The first two windows belong to one sleeper. We average those first, then give the two sleepers equal weight.

## Which adjustment changed the result?

The standard fit removes a weighted plane in each slice. We added three quadratic terms to allow curvature across the image, then added three patterns of phase variation learned from the 24 calibration volumes. Each step refits a deeper competing field. The mask, temporal nuisance terms and test intervals stay fixed.

| Spatial terms removed, cumulatively | Sleeper 1a | Sleeper 1b | Sleeper 2 | Equal-person slope | Prediction energy retained |
| --- | ---: | ---: | ---: | ---: | ---: |
| Plane | +42.70 | +9.26 | +5.61 | +15.79 | 100.0% |
| Add curvature | +10.31 | +2.46 | +0.96 | +3.67 | 89.6% |
| Add pattern 1 | +4.25 | +2.03 | +0.001 | +1.57 | 88.5% |
| Add pattern 2 | −0.53 | +1.40 | −5.47 | −2.52 | 87.6% |
| Add pattern 3 | −2.98 | −0.28 | −4.66 | −3.14 | 87.1% |

Curvature alone reduced the positive slope in all three windows. The remaining fitted association reversed with the calibration patterns. Energy means the sum of squared residual predictor values relative to the standard fit, averaged with the same weights. The removed portion of an EEG-based prediction can contain genuine signal. [Unrounded results](spatial_steps.csv)

## Did the EEG match the MRI at the right time?

We re-integrated the 56-channel, 0.5–2 Hz EEG at 17 timing offsets, adding ±4 ms to the original 15-delay grid. Positive offsets take EEG later than the nominal start of the slice. Each averaging interval lasts 36 ms. Only the candidate changes. All offsets and the separate matched-cycle comparison are in [timing_sensitivity.csv](timing_sensitivity.csv).

| Retrospective 56-channel check | Standard | Stricter |
| --- | ---: | ---: |
| Absolute slope rank at zero delay, out of 17 | 1 | 10 |
| Signed slope at zero delay | +15.794 | −3.144 |
| Signed slope at +4 ms | +15.790 | −3.436 |
| Largest absolute slope occurred at | 0 ms | +250 ms |
| Slope after matching other cardiac and respiratory cycles | +6.53 | +3.58 |
| Fraction of circular comparisons at least as large in absolute value | 2.72% | 52.21% |
| Change in held-out prediction, ppm of baseline error saved | +6.86 | −3.94 |

No individual window had its largest absolute slope exactly at zero. In the standard fit the peaks were at +4, +120 and +3000 ms. A 4 ms change barely moved the pooled estimate. These rankings do not resolve millisecond timing or establish a biological delay. The original frontal test was separate and ranked seventh of 15 by absolute slope.

The held-out comparison refits the candidate on training blocks only. With stricter adjustment it increased error in **each** window, by 9.17, 0.24 and 3.17 ppm. A coefficient held at +0.60 in the same single-axis fit still reduced error slightly in all three, by 0.24 ppm on average. The [earlier direction transfer](../TRANSFER_NOTE.md) instead conditions on the two transverse axes and refits nuisance terms on the target. Those are different baselines and estimators. [Fold calculations](orientation.csv)

## Could the scanner geometry explain the reversal?

The magnitude and complex headers agree. They specify the PLS array axes, 50 slices in alternating order starting with the second slice, a 3 s repetition time and 60 ms between slices. The slice normals tilt by 5.86°, 8.52° and 5.01° relative to the superior axis in header coordinates. [Header measurements](geometry.csv)

We took the closest proper rotation from the normalized [NIfTI affine](https://nipy.org/nibabel/coordinate_systems.html) after converting model axes to voxel axes. We tested the header superior direction as a candidate scanner axis, keeping the original deep comparator and head model. The standard slope moved from +15.79 to +14.46 and the stricter slope from −3.14 to −3.89. Reorientation preserved the reversal in every window. In a joint three-direction fit with the rotated axes, a transverse control added 12.73 ppm of unique fit versus 4.01 ppm for the candidate scanner direction under standard adjustment. These are in-sample comparisons. The header cannot calibrate scanner field polarity or align each person's anatomy to the model. [Axis comparisons](orientation.csv)

Phase change uses the later complex sample times the conjugate of its predecessor. Conjugating the whole recording flips the signed outcome in both fits. It cannot explain why the two fits have opposite signs. The sign in the reconstructed file remains distinct from the physical sign of a known applied field.

## Did the scanner clock slip a volume?

[Raw and corrected trigger markers](clock.csv) agree to within 3.8 ms in these three runs. Held-out physiology pulses align within 0.64 ms after fitting the clock to early pulses. A marker was present for one more volume than the image count in every selected run. The [dataset FAQ](https://s3.amazonaws.com/openneuro.org/ds005127/FAQ) describes a possible final trigger when a scan stops mid-volume.

We checked 46.8 MB of uncorrected 5 kHz EEG at eight locations in each run. We took RMS first differences across ten channels and centered each 60 ms cycle. A match requires a correlation above 0.90 with the mean cycle of the penultimate nominal volume, without sliding the waveforms. All 50 cycles matched in the first and last selected volumes and the last nominal volume of every run. After the extra trigger, **35, 45 and 32 consecutive cycles** matched, with no later matches above 0.90. At 0.70 the counts were 35, 46 and 33. This supports an incomplete final volume. The cycle pattern was also present before the first recorded trigger. It does not uniquely mark the first stored image, the excitation instant or the sign of the field. We retained the original alignment. [Boundary results](trigger_check.csv)

## Could an effect be real and still escape detection?

Yes. We applied complex rotations to the 176 test images in each selected window, recomputed the changes between volumes and subtracted the fit on the unchanged recording. The same background appears on both sides of this paired comparison. In an unmodified human recording, there is no matching copy with only the neuronal contribution removed.

| Field added at 0.60 times the specified pattern | Standard slope change | Stricter slope change |
| --- | ---: | ---: |
| Exact 56-channel prediction | +0.598 | +0.597 |
| EEG-equivalent current distribution A | −0.239 | −0.136 |
| EEG-equivalent current distribution B | +1.435 | +1.331 |
| Radial source model | +0.246 | +0.293 |
| Artificial curved spatial pattern coupled to frontal EEG | +0.102 | +0.00013 |

A and B add or subtract a current component that is electrically invisible on the scalp **under the model**. That component was designed using the 12 development EEG windows. It is a mathematical stress test, with no evidence that either extreme occurred during sleep. The radial source model restricts currents to point outward or inward. Only the artificial curved field was scaled per slice to match the reference RMS change. It tests what the spatial terms can remove, without identifying the origin of the observed curvature. [Insertion results](field_controls.csv) · [Source assumptions](../Source_model.md)

The standard deviations over circular timing shifts were **7.15** and **5.06** for the two fits, much larger than the recovered +0.60 change. Adding the average paired change to every shifted score moved the fraction exceeding the absolute 95th percentile from 5% to about 5.04% and 5.21%. This thought experiment assumes an additive shift on the same backgrounds. It is neither a population power estimate nor a calibrated sensitivity to the original study's reported effect. The 4,410,944 combinations reuse the same two sleepers. [Shift calculations](noise_scale.csv)

## What would resolve the question?

1. Compare both spatial adjustments on the original team's signed predictions with the same run list and nuisance model. Our analysis and the [15-person analysis](https://conjectures.claude.com/genome-gazing/233) use different field models, timing conventions and estimators.
2. Establish the measurement scale with an independently characterized time-varying field, zero-current trials and reversed polarity. Measure how movement and flow respond to the same acquisition. A successful software insertion checks only the analysis after reconstruction.
3. Before examining another sleeper, choose a model, minimum interpretable signal, calibration criteria, transfer rule and matched controls. Demonstrate useful sensitivity over independent backgrounds, then test untouched participants once. Different acquisition settings or an independent site would help separate mechanisms that covary on this scanner.

## What the second implementation checks

The [alternative estimator](../replay/diagnostics.py) uses normalized complex products, QR projections, a calibration-time eigensystem and separate least-squares fits. It recomputes the distributed shifts directly. It shares the input files, field maps, window selection and some EEG preprocessing with the first estimator. The [offline verifier](../review_check.py) checks the derived products with small regressions. Neither check substitutes for an independent specialist or a new dataset. No additional participant's sleep MRI phase was examined.
