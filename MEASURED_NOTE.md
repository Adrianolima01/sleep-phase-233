# Follow-up prompted by the signed measurements

This note was added after seeing both sets of coefficients and the retained energy. The direct plan had already defined both spatial adjustments and the paired additions. Examining how the two fits differ is retrospective.

We will break the fitted inner product into two orthogonal terms. The standard residual space uses slice planes and the temporal regressors. The strict residual space uses the same mask, weights and temporal regressors, plus quadratic spatial variation and three calibration components per slice. Both are restricted to the complement of the same underlying deep predictor. Thus the strict space is nested in the standard space. Subtracting their cross-products isolates the net alignment lost to the extra restrictions. It includes the effect of reprojecting the deep competitor. The calculation does not identify which physical process accounts for that alignment. Inspect the same change in the 12 nonsimultaneous awake backgrounds for context. Do not treat them as exchangeable sleep controls.

No additional participant, image or time interval is part of this decomposition. It will appear as a secondary robustness diagnostic regardless of direction. Leave all frozen decisions intact.
