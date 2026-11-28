# Evaluation protocol

Written and committed before any model code. Changes after the first run are allowed only to fix bugs, and each
change is listed in the change log at the end with its reason.

## Question
Using only information available before a membrane is made and measured, can a model rank polymers by CO2
permeability well enough to choose which five to measure first? "Before measurement" means the repeat-unit
structure (SMILES), the glass transition temperature Tg, the morphology category and the chemical family.

## Data and analysis sets
- Source: Bath dataset 1709 (`docs/DATA_MANIFEST.md`). Target: log10 of CO2 permeability in Barrer.
- **Main set:** polymers with `structure_ok` in `results/audit_flags.csv` (SMILES present, parseable, a repeat unit
  with two `*`, no chlorine lost, canonical SMILES not shared with a differently named polymer). The rules are in
  `src/memscreen/data.py`. No SMILES is corrected by hand.
- **Sensitivity set:** every polymer whose SMILES parses, with the flags ignored. It shows how much the
  structure errors change the result. The main set is the one used for conclusions.
- Never used as inputs: `Item`, names, `Atoms` (it disagrees with the SMILES for many rows), any gas permeability.
- Grouping unit for every split: canonical SMILES (polymers with an identical structure always share a fold).

## Features
- **F1 metadata:** Tg, category (semi-crystalline = 1), chemical family one-hot (categories learned on the
  training fold; a family unseen in training is all zeros).
- **F2 structure:** a fixed list of RDKit 2D descriptors of the repeat unit (the `*` atoms are kept as dummy atoms):
  heavy-atom count, molecular weight, counts of F, Cl, Br, N, O, S, Si, hydrogen-bond donors and acceptors,
  rotatable bonds, rings, aromatic rings, fraction sp3 carbon, TPSA, Crippen logP, Crippen molar refractivity.
- **F3 = F1 + F2** (main feature set).
- Tm is missing for most polymers; it is used only in one ablation (F3 + Tm with a missing indicator).
- Missing values are imputed with the training-fold median; scaling is fitted on the training fold.

## Models
- **Baseline:** training-fold median of the target.
- **Ridge** on F1 and on F3.
- **Random forest** (500 trees) on F1, F2 and F3.
- **Main model, declared now: random forest on F3.** Other rows are comparisons; no model is chosen after
  seeing test results.
- Hyperparameters are chosen inside each training fold by grouped 3-fold inner CV (mean absolute error):
  ridge alpha in {0.1, 1, 10, 100}; random forest min_samples_leaf in {1, 3, 5} and max_features in {0.33, 1.0}.

## Evaluation schemes
- **S1 unseen polymers:** grouped 5-fold by canonical SMILES, repeated with seeds 0-9.
- **S2 unseen family:** leave one family out, for each named family with at least 12 polymers in the analysis
  set. "Other" is a mixed pool, not a family; it is held out the same way but reported on its own line.

## Metrics
- One vote per polymer. Mean absolute error (MAE) in log10 Barrer, Spearman rank correlation, and R2 for reference.
- S1: metrics are computed per repeat and reported as the mean over repeats; 95% confidence intervals come from
  2,000 bootstrap resamples of polymers (seed 0) on the repeat-averaged out-of-fold predictions.
- S2: metrics on all held-out predictions together and per held-out family, with the same bootstrap.
- Paired comparisons (bootstrap of the MAE difference on the same polymers): main model vs baseline, and main
  model vs random forest on F1 (does structure add anything over metadata?).

## Five-to-measure selection test (retrospective)
- A pool is a held-out set with at least 12 polymers: each S1 test fold of each repeat, and each S2 held-out family.
- In each pool the model picks its top 5 by predicted permeability. Score: mean observed log10 permeability of the
  picks. It is compared with 10,000 random 5-subsets of the same pool (seeded): the percentile of the model's score
  among the random scores, and the number of picks that fall in the pool's top fifth by observed value (with the
  number expected by chance).
- This uses measured values that already exist. It says nothing about future experiments.

## Uncertainty (prediction intervals)
- Split-conformal intervals at 90% nominal coverage: inside each training fold, out-of-fold absolute residuals from
  an inner grouped 5-fold give the quantile; the interval is prediction +/- that quantile. Reported: empirical
  coverage and median width under S1 and S2. Coverage is expected to drop under family shift; that is reported as
  measured.

## Controls and checks
- Shuffled-label control: the training-fold labels are permuted (seeded) under S1 with the main model. The
  Spearman correlation must be near zero; if it is not, the pipeline leaks.
- Leakage tests in `tests/` (pytest): no canonical SMILES in both train and test of any fold; excluded columns never
  reach the model; imputer and scaler fitted on training rows only; S2 training folds contain no polymer of the
  held-out family; the random-subset baseline is reproducible from its seed.
- Failure case: the polymer with the largest repeat-averaged absolute error under S1 (main model) is inspected by
  hand: structure, family, Tg, and a likely reason.

## Not done, and why
- CO2/N2 selectivity: the source of each value is not given, so it is not known whether the CO2 and N2 values of a
  polymer come from the same measurement. A selectivity table could mix sources, so it is not reported.
- FTIR spectra: not in the deposit. The FTIR loader and pipeline are coded for the documented file layout and
  tested on their error path and on the spectrum-to-polymer mapping only. No substitute spectra are generated.

## Change log
- 2026-11-26, after the smoke test (2 repeats, not reported), before the full run: the Spearman correlation of the
  median baseline is reported as undefined. It predicts one constant per fold, so a rank correlation of it carries no
  information. Reporting fix only; no model, split or metric definition changed.
- 2026-11-28, after publication, in a code review. Four deviations between this document and the code, all
  found at once and all fixed in favour of what is written here. No rule was changed to match the code.
  1. **S1 reported the wrong estimator.** This document says S1 metrics are computed per repeat and reported
     as the mean over repeats. The table printed metrics of the repeat-averaged predictions, which is an
     ensemble of ten models and so scores better than any single run. The table now prints the mean over
     repeats with its spread; the bootstrap interval still comes from the repeat-averaged predictions as
     written above. The main model's S1 MAE moves from 0.61 to 0.62, and the shuffled-label control from
     0.86 and Spearman 0.09 to 0.90 and 0.03, closer to the zero a leak-free pipeline must give.
  2. **The S2 family hold-out ignored the grouping unit.** The grouping unit for every split is the canonical
     SMILES, but S2 split on the family name alone, so a structure filed under two families could sit in
     training and test at once. The main set was unaffected (no shared structure crosses a family); in the
     sensitivity set 8 structures did. Training folds now also drop every structure present in the held-out
     family, and a test covers it.
  3. **The S2 summaries pooled "Other".** This document says the mixed `Other` pool is reported on its own
     line. The five-to-measure summary and the conformal coverage summary averaged it in with the named
     families. Both now cover the named families only. The main model's S2 picks in the top fifth fall from
     1.25 to 0.67 against a chance of 1.10, so the conclusion changes: over the named families the choice is
     worse than chance, not near it.
  4. **The conformal quantile was one order statistic too high.** The threshold is the k-th smallest residual
     with k = ceil((1 - alpha)(n + 1)); the code took the (k+1)-th. Intervals were slightly too wide. The
     corrected rule is covered by a test, including the case k > n, where no finite threshold exists.
