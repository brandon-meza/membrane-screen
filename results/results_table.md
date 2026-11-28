### Main set: 158 polymers

S1 values are the mean over 10 repeats (± sd across repeats); the 95% CI is a bootstrap of polymers on the repeat-averaged predictions (docs/PROTOCOL.md).

| Model | S1 MAE (log10 Barrer) ± sd [95% CI] | S1 Spearman ± sd [95% CI] | S2 MAE, named families | S2 Spearman, named families |
|---|---|---|---|---|
| Median baseline | 0.86 ± 0.00 [0.75, 0.99] | — ± — | 0.88 [0.77, 1.01] | — |
| Ridge, metadata | 0.81 ± 0.02 [0.69, 0.92] | 0.34 ± 0.04 [0.19, 0.47] | 1.04 [0.89, 1.19] | -0.18 [-0.40, 0.04] |
| Ridge, metadata + structure | 0.70 ± 0.01 [0.57, 0.78] | 0.66 ± 0.02 [0.61, 0.77] | 1.23 [1.06, 1.41] | 0.36 [0.14, 0.57] |
| Random forest, metadata | 0.83 ± 0.01 [0.70, 0.94] | 0.30 ± 0.03 [0.16, 0.45] | 0.98 [0.84, 1.13] | -0.02 [-0.26, 0.20] |
| Random forest, structure | 0.64 ± 0.02 [0.53, 0.73] | 0.70 ± 0.02 [0.63, 0.78] | 0.66 [0.56, 0.77] | 0.53 [0.32, 0.68] |
| Random forest, metadata + structure (main) | 0.62 ± 0.02 [0.52, 0.71] | 0.72 ± 0.02 [0.65, 0.79] | 0.69 [0.59, 0.79] | 0.49 [0.27, 0.66] |
| Random forest, + Tm (ablation) | 0.62 ± 0.02 [0.52, 0.71] | 0.72 ± 0.02 [0.65, 0.80] | — | — |
| Main model, shuffled labels (control) | 0.89 ± 0.02 [0.74, 0.98] | 0.03 ± 0.09 [-0.08, 0.27] | — | — |

Held-out family (S2), MAE / Spearman / n:

| Family held out | Median baseline | Ridge, metadata | Ridge, metadata + structure | Random forest, metadata | Random forest, structure | Random forest, metadata + structure (main) |
|---|---|---|---|---|---|---|
| Acrylic | 0.99 / — / 48 | 1.24 / 0.15 / 48 | 1.51 / 0.62 / 48 | 1.12 / 0.00 / 48 | 0.67 / 0.71 / 48 | 0.73 / 0.72 / 48 |
| Other (mixed pool) | 0.96 / — / 57 | 1.00 / 0.12 / 57 | 0.79 / 0.62 / 57 | 0.99 / 0.06 / 57 | 0.74 / 0.73 / 57 | 0.74 / 0.72 / 57 |
| Polyolefin | 0.84 / — / 15 | 0.76 / 0.25 / 15 | 0.86 / 0.34 / 15 | 0.85 / -0.18 / 15 | 0.83 / 0.42 / 15 | 0.77 / 0.46 / 15 |
| Polystyrene | 0.49 / — / 12 | 0.61 / -0.42 / 12 | 0.54 / 0.09 / 12 | 0.60 / -0.35 / 12 | 0.41 / 0.34 / 12 | 0.42 / -0.29 / 12 |

### Sensitivity set (structure flags ignored): 196 polymers

S1 values are the mean over 10 repeats (± sd across repeats); the 95% CI is a bootstrap of polymers on the repeat-averaged predictions (docs/PROTOCOL.md).

| Model | S1 MAE (log10 Barrer) ± sd [95% CI] | S1 Spearman ± sd [95% CI] | S2 MAE, named families | S2 Spearman, named families |
|---|---|---|---|---|
| Median baseline | 0.84 ± 0.01 [0.73, 0.95] | — ± — | 0.81 [0.70, 0.92] | — |
| Random forest, metadata + structure (main) | 0.66 ± 0.02 [0.56, 0.74] | 0.62 ± 0.02 [0.55, 0.72] | 0.75 [0.64, 0.86] | 0.44 [0.25, 0.59] |

Held-out family (S2), MAE / Spearman / n:

| Family held out | Median baseline | Random forest, metadata + structure (main) |
|---|---|---|
| Acrylic | 0.91 / — / 54 | 0.78 / 0.66 / 54 |
| Other (mixed pool) | 0.97 / — / 69 | 0.78 / 0.64 / 69 |
| Polyolefin | 0.79 / — / 22 | 0.85 / 0.11 / 22 |
| Polystyrene | 0.52 / — / 17 | 0.50 / 0.48 / 17 |

### Paired differences (MAE of main model minus comparison; negative = main model better)

| Set / scheme / comparison | MAE difference [95% CI] | n |
|---|---|---|
| main/S1/rf_F3_vs_baseline | -0.252 [-0.349, -0.158] | 158 |
| main/S1/rf_F3_vs_rf_F1 | -0.206 [-0.290, -0.121] | 158 |
| main/S2/rf_F3_vs_baseline | -0.196 [-0.280, -0.107] | 75 |
| main/S2/rf_F3_vs_rf_F1 | -0.296 [-0.403, -0.190] | 75 |
| sensitivity/S1/rf_F3_vs_baseline | -0.189 [-0.262, -0.114] | 196 |
| sensitivity/S2/rf_F3_vs_baseline | -0.060 [-0.137, 0.024] | 93 |

### Five-to-measure selection test

S2 rows cover the named families; the mixed "Other" pool is in the per-family table below.

| Set / scheme / model | Pools | Median percentile vs random 5-subsets | Pools above random median | Mean picks in top fifth (chance) |
|---|---|---|---|---|
| main/S1/rf_F1 | 50 | 95.1 | 94% | 2.16 (1.11) |
| main/S1/rf_F3 | 50 | 99.9 | 100% | 3.54 (1.11) |
| main/S1/ridge_F3 | 50 | 98.9 | 100% | 2.74 (1.11) |
| main/S2/rf_F1 | 3 | 30.4 | 33% | 0.33 (1.10) |
| main/S2/rf_F3 | 3 | 56.5 | 67% | 0.67 (1.10) |
| main/S2/ridge_F3 | 3 | 70.7 | 100% | 1.67 (1.10) |
| sensitivity/S1/rf_F3 | 50 | 99.8 | 100% | 3.40 (1.05) |
| sensitivity/S2/rf_F3 | 3 | 87.6 | 100% | 1.00 (1.11) |

Per held-out family (main set, main model):

| Family | Pool size | Percentile | Picks in top fifth (chance) |
|---|---|---|---|
| Acrylic | 48 | 98.1 | 1 (1.04) |
| Other | 57 | 99.9 | 3 (1.05) |
| Polyolefin | 15 | 56.5 | 1 (1.00) |
| Polystyrene | 12 | 11.3 | 0 (1.25) |

### Prediction intervals (split conformal, 90% nominal)

| Set / scheme | Coverage | Median width (log10) | n |
|---|---|---|---|
| main/S1/rf_F3 | 90% | 2.58 | 1580 |
| main/S2/rf_F3 | 89% | 2.72 | 75 |
| sensitivity/S1/rf_F3 | 90% | 2.78 | 1960 |
| sensitivity/S2/rf_F3 | 92% | 3.00 | 93 |

### Shrinkage toward the middle (S1, main model)

A line fitted to (observed, predicted) has slope 0.43; a perfect model would give 1.0. Of the 11 polymers below -1 log10 Barrer, 11 are predicted too high; of the 18 above 2 log10 Barrer, 18 are predicted too low.


Shuffled-label control (S1, main model): mean Spearman 0.03.
Largest error (S1, main model): Item 193 (Other), observed -5.70, predicted -0.76 log10 Barrer. It is Poly(vinyl alcohol), PVOH, PVA, the lowest CO2 value in the table, 3.0 orders of magnitude below the next lowest.
