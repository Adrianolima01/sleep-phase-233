# Which current patterns can reverse a prediction?

**Supporting model check.** A scalp voltage pattern does not uniquely determine the distribution of currents that created it. Here we ask if changes that leave the recorded electrode voltages identical in a model can reverse a magnetic prediction. This calculation uses EEG and a head template. It supplies no new measured sleep phase.

## Results

The 26 EEG examples comprise 12 initial windows, 11 repeat windows and 3 additional windows from 14 people in total. Each example uses 200 full frames. The direct sleep analysis uses only the last 176 frames of each of its three windows for testing. The quantities below are modeled gains. They are separate from the signed slopes estimated on the scanner data.

| Filter | Limit on current gradient relative to reference | Sign stays positive | Reversal demonstrated | Unresolved |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 1 | 0 | 26 | 0 |
| Ordinary | 2 | 0 | 26 | 0 |
| Bounded | 1 | 26 | 0 | 0 |
| Bounded | 2 | 0 | 24 | 2 |

For the bounded filter at limit 1, the smallest lower bound was 0.065. The bounded filter would amplify spatially and temporally white noise by factors of 1.60 to 2.26 in standard deviation relative to the ordinary one. Neither these white-noise ratios nor the current limits are measured properties of sleep. The result depends on how smooth the unknown current change can be. A reversal shows that an alternative exists within a model. It does not identify a biological current.

## What was held fixed

We used 4,800 sample positions in a folded head template. The reference inverse and two filters were fixed under a 768-mode model. The ordinary filter matches the predicted field after removing the deeper prediction. The bounded filter was designed to limit sensitivity to invisible changes under two earlier electrode models. The new test allows normal current changes at all 19,980 retained vertices and enforces the 56 nominal electrodes of the first voltage solver. The electrode model has 55 independent differences. All surface coordinates include the square root of vertex area. No alternative must match the reference current energy exactly.

The change can differ between windows and filters, but must be a single linear map across time within one example. No filter was chosen using sleep phase. The earlier reference project documents the model in `FOLDED.md`, `THEORY.md`, `RESOLUTION.md` and `PARTICIPANTS.md`. The geometry comes from [FieldTrip templates](https://github.com/fieldtrip/fieldtrip/tree/1dc3bf1d56f7641564e4dc2e9427fd2fd3140c80/template). The numerical check here reuses those models. It is conditional on the head, conductivities, positions, electrode fit and the temporal and spatial projections.

## Computation

Let the reference inverse be $UB$, where $U$ has 55 orthonormal columns in the expanded current model. Let $L$ be the integrated squared-gradient matrix for scalar density on the retained surface, $J=U^\top L U$, and $C^\top$ the voltage-difference map. For a given filter let $X$ denote its normalized current sensitivity, with $\langle X,U\rangle=1$ in the Frobenius inner product. Substituting $(U-F)B$ for $UB$ gives signed gain $1-\langle X,F\rangle$. For limit $r$ of one or two we require

$$
C^\top F=0,\qquad F^\top F\preceq I,\qquad F^\top L F\preceq r^2 J.
$$

The inequalities hold on every input. The second bounds the size of the change, and the third bounds its surface-gradient norm. Neither constrains the exact norm of the sum of reference and change. To bound the minimum possible gain, for each length $d$ in 0, 5, 10 and 20 mm set $t=(d/1000)^2$ using meters, and solve

$$
(I+tL)Y+C\Lambda=X,\qquad C^\top Y=0.
$$

Define $A=Y^\top Y$, $H=Y^\top L Y$, $R=(I+t r^2 J)^{1/2}$, and $T=R(A+tH)R$. Any feasible change satisfies $F^\top(I+t L)F\preceq R^2$. Consequently the largest inner product under the combined constraint is the nuclear norm of $(I+tL)^{1/2}YR$, or $\operatorname{tr}\sqrt{T}$. This gives a lower bound $1-\operatorname{tr}\sqrt{T}$ on the worst signed gain. The combined optimum can violate one of the original constraints.

For an upper bound on the worst gain, construct $F_0=Y R T^{-1/2} R$. The matrices in these examples have positive definite $T$. Divide $F_0$ by

$$
(1+2\cdot 10^{-9})\max\{1,\|F_0\|_2,\|L^{1/2}F_0 J^{-1/2}\|_2/r\}.
$$

This is an explicit feasible change. Use the largest lower bound and the smallest feasible gain over the four lengths. A lower bound above $10^{-6}$ gives a positive certificate. A feasible gain below $-10^{-6}$ demonstrates a reversal. Retain all other cases as unresolved. These are numerical bounds within an idealized model. The four lengths tighten the interval without requiring a claim about a preferred physical length.

## Files and checks

* [All 416 calculations](source/source_metrics.csv) and [104 per-window intervals](source/source_limits.csv) identify the window, participant code, filter, limit and white-noise cost.
* `source/source_matrices.npz` contains J and the lower triangles of A and H. For each length, order the two filters ordinary then bounded inside each window W01 through W26. `source/source_quality.json` records residuals from the original large linear systems.
* The [recording replay](replay/README.md) builds the EEG and template geometry from the pinned public files, then runs [the full model calculation](provenance/source_check.py). Its separate historical command compared 96 cases with the earlier local project. [The quick verifier](verify.py) uses symmetric matrix roots to reconstruct each of the 416 bounds from the small products, whereas the main method uses Cholesky factorization and singular values. This checks the algebra given those products. Use the recording replay to check the larger forward model.
