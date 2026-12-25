
### PRIMARY: within-fold Spearman (pair-weighted over folds), stacked model [95% CI] (pooled-across-folds in brackets)

Within-fold is primary because each fold's model has its own offset; pooling folds mixes those offsets into the ranking. Interval: cluster bootstrap over compounds and proteins; for the family-based splits (cold_family, cold_both, cold_both_strict) the interval resamples WHOLE identity families, which is wider.

| Dataset | random | cold_compound | cold_compound_sim | cold_protein | cold_family | cold_both | cold_both_strict |
|---|---|---|---|---|---|---|---|
| davis | **0.675** [0.64, 0.71] (pooled 0.675) | **0.407** [0.33, 0.46] (pooled 0.385) | **0.357** [0.28, 0.42] (pooled 0.307) | **0.582** [0.53, 0.63] (pooled 0.581) | **0.441** [0.34, 0.54] (pooled 0.411) | **0.312** [0.21, 0.38] (pooled 0.279) | **0.106** [-0.01, 0.21] (pooled 0.081) |
| kiba | **0.782** [0.76, 0.80] (pooled 0.782) | **0.684** [0.65, 0.72] (pooled 0.684) | **0.652** [0.62, 0.69] (pooled 0.650) | **0.485** [0.44, 0.52] (pooled 0.487) | **0.388** [0.35, 0.44] (pooled 0.386) | **0.368** [0.29, 0.43] (pooled 0.369) | **0.154** [0.09, 0.24] (pooled 0.157) |
| chembl | **0.784** [0.76, 0.80] (pooled 0.784) | **0.683** [0.65, 0.70] (pooled 0.683) | **0.582** [0.53, 0.62] (pooled 0.580) | **0.525** [0.47, 0.59] (pooled 0.510) | **0.140** [0.05, 0.25] (pooled 0.002) | **0.395** [0.32, 0.49] (pooled 0.375) | **0.199** [0.08, 0.30] (pooled 0.074) |
| bindingdb | **0.868** [0.85, 0.89] (pooled 0.869) | **0.769** [0.73, 0.79] (pooled 0.766) | **0.621** [0.55, 0.67] (pooled 0.615) | **0.356** [0.24, 0.48] (pooled 0.309) | **0.199** [0.04, 0.30] (pooled 0.179) | **0.319** [0.19, 0.48] (pooled 0.307) | **0.116** [-0.07, 0.33] (pooled 0.091) |

### Cold-family interval, three ways (stacked model, within-fold Spearman)

| Dataset | within-fold | protein-level bootstrap | family-level bootstrap | pooled | pooled, protein-level | pooled, family-level |
|---|---|---|---|---|---|---|
| davis | 0.441 | [0.37, 0.51] | [0.34, 0.54] | 0.411 | [0.33, 0.49] | [0.30, 0.52] |
| kiba | 0.388 | [0.34, 0.43] | [0.35, 0.44] | 0.386 | [0.34, 0.43] | [0.34, 0.44] |
| chembl | 0.140 | [0.08, 0.21] | [0.05, 0.25] | 0.002 | [-0.08, 0.14] | [-0.11, 0.24] |
| bindingdb | 0.199 | [0.09, 0.29] | [0.04, 0.30] | 0.179 | [0.07, 0.28] | [0.00, 0.28] |

### Secondary: pooled out-of-fold Spearman, stacked model [95% protein/compound cluster-bootstrap CI]


### Pooled out-of-fold Spearman, stacked model [95% cluster-bootstrap CI]

| Dataset | random | cold_compound | cold_compound_sim | cold_protein | cold_family | cold_both | cold_both_strict |
|---|---|---|---|---|---|---|---|
| davis | 0.675 [0.64, 0.71] | 0.385 [0.30, 0.45] | 0.307 [0.23, 0.39] | 0.581 [0.53, 0.63] | 0.411 [0.33, 0.49] | 0.279 [0.18, 0.37] | 0.081 [-0.03, 0.19] |
| kiba | 0.782 [0.76, 0.80] | 0.684 [0.65, 0.72] | 0.650 [0.62, 0.69] | 0.487 [0.44, 0.53] | 0.386 [0.34, 0.43] | 0.369 [0.30, 0.42] | 0.157 [0.08, 0.23] |
| chembl | 0.784 [0.76, 0.80] | 0.683 [0.65, 0.70] | 0.580 [0.53, 0.62] | 0.510 [0.44, 0.59] | 0.002 [-0.08, 0.14] | 0.375 [0.29, 0.46] | 0.074 [-0.05, 0.19] |
| bindingdb | 0.869 [0.85, 0.89] | 0.766 [0.73, 0.79] | 0.615 [0.55, 0.67] | 0.309 [0.16, 0.44] | 0.179 [0.07, 0.28] | 0.307 [0.18, 0.42] | 0.091 [-0.10, 0.29] |

### Mean per-compound Spearman computed INSIDE each fold (rank the proteins for one compound), stacked model [CI resampling compounds]

| Dataset | random | cold_compound | cold_compound_sim | cold_protein | cold_family | cold_both | cold_both_strict |
|---|---|---|---|---|---|---|---|
| davis | 0.517 [0.47, 0.55] | 0.387 [0.33, 0.44] | 0.360 [0.31, 0.41] | 0.355 [0.32, 0.39] | 0.031 [-0.00, 0.06] | 0.217 [0.17, 0.27] | 0.074 [0.03, 0.12] |
| kiba | 0.670 [0.66, 0.68] | 0.633 [0.62, 0.65] | 0.608 [0.59, 0.62] | 0.298 [0.29, 0.31] | 0.179 [0.17, 0.19] | 0.305 [0.29, 0.32] | 0.066 [0.05, 0.08] |
| chembl | 0.326 [0.16, 0.48] | 0.426 [0.40, 0.46] | 0.391 [0.37, 0.42] | n/a (only 4 groups with >= 10 test pairs) | -0.150 [-0.18, -0.12] | n/a (only 1 groups with >= 10 test pairs) | 0.081 [0.03, 0.14] |
| bindingdb | n/a | 0.360 [0.24, 0.46] | 0.467 [0.39, 0.55] | n/a | 0.022 [-0.05, 0.09] | n/a | 0.429 [0.13, 0.68] |

### Mean per-protein Spearman computed INSIDE each fold (rank the compounds for one protein), stacked model [CI resampling proteins]

| Dataset | random | cold_compound | cold_compound_sim | cold_protein | cold_family | cold_both | cold_both_strict |
|---|---|---|---|---|---|---|---|
| davis | 0.616 [0.60, 0.63] | 0.268 [0.25, 0.28] | 0.197 [0.18, 0.21] | 0.573 [0.56, 0.59] | 0.468 [0.45, 0.49] | 0.260 [0.24, 0.29] | 0.082 [0.05, 0.11] |
| kiba | 0.538 [0.52, 0.56] | 0.340 [0.32, 0.36] | 0.280 [0.26, 0.30] | 0.471 [0.44, 0.50] | 0.401 [0.37, 0.43] | 0.295 [0.27, 0.32] | 0.189 [0.16, 0.22] |
| chembl | 0.648 [0.62, 0.68] | 0.472 [0.43, 0.51] | 0.337 [0.30, 0.37] | 0.433 [0.39, 0.47] | 0.209 [0.18, 0.24] | 0.309 [0.25, 0.38] | 0.204 [0.15, 0.26] |
| bindingdb | 0.719 [0.68, 0.75] | 0.514 [0.48, 0.56] | 0.404 [0.35, 0.46] | 0.332 [0.25, 0.41] | 0.145 [0.08, 0.21] | 0.283 [0.19, 0.37] | 0.232 [0.14, 0.32] |

### Mean per-compound Spearman, OLD pooling across folds (kept for comparison: mixes fold models, biased downward)

| Dataset | random | cold_compound | cold_compound_sim | cold_protein | cold_family | cold_both | cold_both_strict |
|---|---|---|---|---|---|---|---|
| davis | 0.512 [0.46, 0.55] | 0.387 [0.33, 0.44] | 0.360 [0.31, 0.41] | 0.343 [0.30, 0.38] | -0.077 [-0.12, -0.04] | 0.217 [0.17, 0.27] | 0.074 [0.03, 0.12] |
| kiba | 0.673 [0.66, 0.69] | 0.633 [0.62, 0.65] | 0.608 [0.59, 0.62] | 0.290 [0.28, 0.30] | 0.110 [0.10, 0.12] | 0.305 [0.29, 0.32] | 0.066 [0.05, 0.08] |
| chembl | 0.425 [0.40, 0.45] | 0.426 [0.40, 0.46] | 0.391 [0.37, 0.42] | -0.208 [-0.24, -0.18] | -0.175 [-0.20, -0.15] | n/a (only 1 groups with >= 10 test pairs) | 0.081 [0.03, 0.14] |
| bindingdb | 0.550 [0.42, 0.66] | 0.360 [0.24, 0.46] | 0.467 [0.39, 0.55] | -0.054 [-0.13, 0.02] | 0.022 [-0.05, 0.09] | n/a | 0.429 [0.13, 0.68] |

### Pooled OOF Spearman, additive-means baseline (no chemistry, no sequence)

| Dataset | random | cold_compound | cold_compound_sim | cold_protein | cold_family | cold_both | cold_both_strict |
|---|---|---|---|---|---|---|---|
| davis | 0.543 [0.48, 0.59] | 0.292 [0.24, 0.34] | 0.263 [0.20, 0.31] | 0.456 [0.38, 0.52] | 0.409 [0.32, 0.49] | n/a | n/a |
| kiba | 0.684 [0.65, 0.71] | 0.586 [0.53, 0.64] | 0.573 [0.52, 0.63] | 0.389 [0.36, 0.42] | 0.355 [0.32, 0.39] | n/a | n/a |
| chembl | 0.629 [0.58, 0.67] | 0.329 [0.27, 0.37] | 0.293 [0.23, 0.34] | 0.564 [0.51, 0.62] | 0.124 [0.06, 0.20] | n/a | n/a |
| bindingdb | 0.561 [0.47, 0.64] | 0.422 [0.33, 0.49] | 0.348 [0.23, 0.43] | 0.310 [0.16, 0.43] | -0.074 [-0.18, 0.04] | n/a | n/a |

### Fold-level means (older summary.csv): unweighted vs pair-weighted, stacked model

| Dataset | scheme | unweighted mean | pair-weighted mean | n folds | smallest / largest test fold |
|---|---|---|---|---|---|
| davis | random | 0.675 | 0.675 | 10 | 6011 / 6012 |
| davis | cold_compound | 0.405 | 0.406 | 10 | 5746 / 6188 |
| davis | cold_compound_sim | 0.364 | 0.362 | 10 | 5746 / 6188 |
| davis | cold_protein | 0.585 | 0.585 | 10 | 5984 / 6052 |
| davis | cold_family | 0.438 | 0.438 | 10 | 5984 / 6052 |
| davis | cold_both | 0.307 | 0.308 | 10 | 1144 / 1246 |
| davis | cold_both_strict | 0.106 | 0.106 | 10 | 1144 / 1246 |
| kiba | random | 0.782 | 0.782 | 5 | 17940 / 17941 |
| kiba | cold_compound | 0.684 | 0.684 | 5 | 17901 / 17967 |
| kiba | cold_compound_sim | 0.652 | 0.652 | 5 | 17914 / 17980 |
| kiba | cold_protein | 0.485 | 0.485 | 5 | 17940 / 17941 |
| kiba | cold_family | 0.388 | 0.388 | 5 | 17924 / 17996 |
| kiba | cold_both | 0.369 | 0.368 | 5 | 3547 / 3616 |
| kiba | cold_both_strict | 0.154 | 0.154 | 5 | 3502 / 3679 |
| chembl | random | 0.784 | 0.784 | 5 | 7345 / 7346 |
| chembl | cold_compound | 0.683 | 0.683 | 5 | 7344 / 7348 |
| chembl | cold_compound_sim | 0.582 | 0.582 | 5 | 7344 / 7347 |
| chembl | cold_protein | 0.525 | 0.525 | 5 | 7345 / 7346 |
| chembl | cold_family | 0.161 | 0.140 | 5 | 4240 / 12047 |
| chembl | cold_both | 0.395 | 0.395 | 5 | 1382 / 1525 |
| chembl | cold_both_strict | 0.230 | 0.220 | 5 | 550 / 2975 |
| bindingdb | random | 0.869 | 0.869 | 10 | 2036 / 2037 |
| bindingdb | cold_compound | 0.775 | 0.775 | 10 | 2036 / 2037 |
| bindingdb | cold_compound_sim | 0.623 | 0.623 | 10 | 2036 / 2037 |
| bindingdb | cold_protein | 0.375 | 0.375 | 10 | 2020 / 2060 |
| bindingdb | cold_family | 0.197 | 0.200 | 10 | 1941 / 2407 |
| bindingdb | cold_both | 0.295 | 0.300 | 10 | 312 / 463 |
| bindingdb | cold_both_strict | 0.143 | 0.135 | 10 | 163 / 657 |

### How cold is each split? (mean over folds and repeats)

| Dataset | scheme | median nearest-training Tanimoto | share of test compounds with a >= 0.7 neighbour | median nearest-training protein identity | share of test proteins with a >= 40% identical relative | highest identity |
|---|---|---|---|---|---|---|
| davis | random | 1.00 | 1.00 | 1.00 | 1.00 | 1.000 |
| davis | cold_compound | 0.30 | 0.03 | 1.00 | 1.00 | 1.000 |
| davis | cold_compound_sim | 0.25 | 0.00 | 1.00 | 1.00 | 1.000 |
| davis | cold_protein | 1.00 | 1.00 | 0.52 | 0.73 | 1.000 |
| davis | cold_family | 1.00 | 1.00 | 0.28 | 0.00 | 0.376 |
| davis | cold_both | 0.30 | 0.03 | 0.53 | 0.73 | 1.000 |
| davis | cold_both_strict | 0.25 | 0.00 | 0.28 | 0.00 | 0.376 |
| kiba | random | 1.00 | 1.00 | 1.00 | 1.00 | 1.000 |
| kiba | cold_compound | 0.48 | 0.12 | 1.00 | 1.00 | 1.000 |
| kiba | cold_compound_sim | 0.35 | 0.05 | 1.00 | 1.00 | 1.000 |
| kiba | cold_protein | 1.00 | 1.00 | 0.54 | 0.71 | 0.929 |
| kiba | cold_family | 1.00 | 1.00 | 0.27 | 0.00 | 0.350 |
| kiba | cold_both | 0.48 | 0.12 | 0.53 | 0.72 | 0.909 |
| kiba | cold_both_strict | 0.35 | 0.05 | 0.27 | 0.00 | 0.350 |
| chembl | random | 1.00 | 1.00 | 1.00 | 0.98 | 1.000 |
| chembl | cold_compound | 0.62 | 0.33 | 1.00 | 0.98 | 1.000 |
| chembl | cold_compound_sim | 0.46 | 0.15 | 1.00 | 0.97 | 1.000 |
| chembl | cold_protein | 1.00 | 1.00 | 0.41 | 0.52 | 0.867 |
| chembl | cold_family | 0.80 | 0.50 | 0.23 | 0.00 | 0.368 |
| chembl | cold_both | 0.63 | 0.34 | 0.42 | 0.55 | 0.867 |
| chembl | cold_both_strict | 0.33 | 0.03 | 0.23 | 0.00 | 0.368 |
| bindingdb | random | 1.00 | 0.90 | 1.00 | 1.00 | 1.000 |
| bindingdb | cold_compound | 0.69 | 0.47 | 1.00 | 1.00 | 1.000 |
| bindingdb | cold_compound_sim | 0.40 | 0.10 | 1.00 | 0.99 | 1.000 |
| bindingdb | cold_protein | 0.91 | 0.61 | 0.37 | 0.43 | 0.723 |
| bindingdb | cold_family | 0.30 | 0.08 | 0.17 | 0.03 | 0.405 |
| bindingdb | cold_both | 0.47 | 0.25 | 0.37 | 0.44 | 0.723 |
| bindingdb | cold_both_strict | 0.30 | 0.01 | 0.17 | 0.04 | 0.405 |

### Paired contrasts on pooled OOF Spearman (cluster bootstrap)

| Dataset | scheme | a minus b | difference [95% CI] |
|---|---|---|---|
| bindingdb | cold_both | stack_nnls - ecfp|esm35m | +0.101 [+0.030, +0.175] |
| bindingdb | cold_both_strict | stack_nnls - ecfp|esm35m | +0.143 [+0.016, +0.274] |
| bindingdb | cold_compound | stack_nnls - ecfp|esm35m | +0.007 [-0.002, +0.015] |
| bindingdb | cold_compound | stack_nnls - additive_means | +0.344 [+0.272, +0.427] |
| bindingdb | cold_compound | ecfp|esm35m - additive_means | +0.338 [+0.264, +0.421] |
| bindingdb | cold_compound_sim | stack_nnls - ecfp|esm35m | +0.021 [+0.001, +0.044] |
| bindingdb | cold_compound_sim | stack_nnls - additive_means | +0.267 [+0.184, +0.371] |
| bindingdb | cold_compound_sim | ecfp|esm35m - additive_means | +0.246 [+0.157, +0.361] |
| bindingdb | cold_family | stack_nnls - ecfp|esm35m | +0.070 [-0.023, +0.159] |
| bindingdb | cold_family | stack_nnls - additive_means | +0.253 [+0.090, +0.398] |
| bindingdb | cold_family | ecfp|esm35m - additive_means | +0.184 [+0.036, +0.324] |
| bindingdb | cold_protein | stack_nnls - ecfp|esm35m | +0.013 [-0.050, +0.088] |
| bindingdb | cold_protein | stack_nnls - additive_means | -0.002 [-0.072, +0.062] |
| bindingdb | cold_protein | ecfp|esm35m - additive_means | -0.014 [-0.103, +0.060] |
| bindingdb | random | stack_nnls - ecfp|esm35m | +0.009 [+0.005, +0.014] |
| bindingdb | random | stack_nnls - additive_means | +0.308 [+0.237, +0.392] |
| bindingdb | random | ecfp|esm35m - additive_means | +0.299 [+0.227, +0.386] |
| chembl | cold_both | stack_nnls - ecfp|esm35m | -0.007 [-0.059, +0.055] |
| chembl | cold_both_strict | stack_nnls - ecfp|esm35m | +0.130 [+0.020, +0.225] |
| chembl | cold_compound | stack_nnls - ecfp|esm35m | +0.020 [+0.014, +0.028] |
| chembl | cold_compound | stack_nnls - additive_means | +0.354 [+0.319, +0.395] |
| chembl | cold_compound | ecfp|esm35m - additive_means | +0.334 [+0.299, +0.373] |
| chembl | cold_compound_sim | stack_nnls - ecfp|esm35m | +0.031 [+0.019, +0.045] |
| chembl | cold_compound_sim | stack_nnls - additive_means | +0.287 [+0.249, +0.329] |
| chembl | cold_compound_sim | ecfp|esm35m - additive_means | +0.256 [+0.218, +0.299] |
| chembl | cold_family | stack_nnls - ecfp|esm35m | -0.059 [-0.106, -0.001] |
| chembl | cold_family | stack_nnls - additive_means | -0.123 [-0.172, -0.051] |
| chembl | cold_family | ecfp|esm35m - additive_means | -0.064 [-0.110, -0.011] |
| chembl | cold_protein | stack_nnls - ecfp|esm35m | +0.002 [-0.027, +0.036] |
| chembl | cold_protein | stack_nnls - additive_means | -0.054 [-0.089, -0.011] |
| chembl | cold_protein | ecfp|esm35m - additive_means | -0.056 [-0.089, -0.026] |
| chembl | random | stack_nnls - ecfp|esm35m | +0.016 [+0.013, +0.020] |
| chembl | random | stack_nnls - additive_means | +0.155 [+0.126, +0.192] |
| chembl | random | ecfp|esm35m - additive_means | +0.139 [+0.110, +0.175] |
| davis | cold_both | stack_nnls - ecfp|esm35m | +0.045 [-0.010, +0.109] |
| davis | cold_both_strict | stack_nnls - ecfp|esm35m | +0.005 [-0.082, +0.083] |
| davis | cold_compound | stack_nnls - ecfp|esm35m | +0.029 [-0.013, +0.067] |
| davis | cold_compound | stack_nnls - additive_means | +0.093 [+0.020, +0.171] |
| davis | cold_compound | ecfp|esm35m - additive_means | +0.064 [-0.011, +0.143] |
| davis | cold_compound_sim | stack_nnls - ecfp|esm35m | +0.057 [+0.018, +0.098] |
| davis | cold_compound_sim | stack_nnls - additive_means | +0.045 [-0.012, +0.095] |
| davis | cold_compound_sim | ecfp|esm35m - additive_means | -0.012 [-0.084, +0.055] |
| davis | cold_family | stack_nnls - ecfp|esm35m | -0.013 [-0.032, +0.001] |
| davis | cold_family | stack_nnls - additive_means | +0.002 [-0.021, +0.024] |
| davis | cold_family | ecfp|esm35m - additive_means | +0.016 [-0.009, +0.042] |
| davis | cold_protein | stack_nnls - ecfp|esm35m | +0.020 [+0.011, +0.030] |
| davis | cold_protein | stack_nnls - additive_means | +0.124 [+0.090, +0.165] |
| davis | cold_protein | ecfp|esm35m - additive_means | +0.105 [+0.073, +0.141] |
| davis | random | stack_nnls - ecfp|esm35m | +0.015 [+0.011, +0.022] |
| davis | random | stack_nnls - additive_means | +0.132 [+0.107, +0.165] |
| davis | random | ecfp|esm35m - additive_means | +0.116 [+0.092, +0.147] |
| kiba | cold_both | stack_nnls - ecfp|esm35m | +0.041 [+0.004, +0.079] |
| kiba | cold_both_strict | stack_nnls - ecfp|esm35m | -0.028 [-0.086, +0.035] |
| kiba | cold_compound | stack_nnls - ecfp|esm35m | +0.016 [+0.011, +0.020] |
| kiba | cold_compound | stack_nnls - additive_means | +0.098 [+0.072, +0.130] |
| kiba | cold_compound | ecfp|esm35m - additive_means | +0.083 [+0.057, +0.112] |
| kiba | cold_compound_sim | stack_nnls - ecfp|esm35m | +0.015 [+0.010, +0.019] |
| kiba | cold_compound_sim | stack_nnls - additive_means | +0.076 [+0.052, +0.105] |
| kiba | cold_compound_sim | ecfp|esm35m - additive_means | +0.062 [+0.039, +0.090] |
| kiba | cold_family | stack_nnls - ecfp|esm35m | -0.009 [-0.052, +0.033] |
| kiba | cold_family | stack_nnls - additive_means | +0.032 [-0.013, +0.077] |
| kiba | cold_family | ecfp|esm35m - additive_means | +0.041 [-0.007, +0.091] |
| kiba | cold_protein | stack_nnls - ecfp|esm35m | +0.051 [+0.012, +0.095] |
| kiba | cold_protein | stack_nnls - additive_means | +0.098 [+0.055, +0.143] |
| kiba | cold_protein | ecfp|esm35m - additive_means | +0.048 [+0.002, +0.100] |
| kiba | random | stack_nnls - ecfp|esm35m | +0.009 [+0.007, +0.011] |
| kiba | random | stack_nnls - additive_means | +0.098 [+0.084, +0.115] |
| kiba | random | ecfp|esm35m - additive_means | +0.089 [+0.075, +0.105] |

### Davis random split with and without identical twins

```
         model     n  twin_frac  spearman_all  spearman_no_twin  n_no_twin
additive_means 30056      0.172         0.543             0.532      24886
   ecfp|esm35m 30056      0.172         0.659             0.618      24886
    stack_nnls 30056      0.172         0.675             0.635      24886
```
