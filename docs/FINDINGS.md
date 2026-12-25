# Findings

All numbers are computed by `scripts/analyze.py`, `scripts/analyze_oof.py` and `scripts/split_diagnostics.py` from `results/tables/*.csv`
(per-fold results are in `bench_<dataset>.csv`; `results/headline_tables.md` is the auto-generated copy of the tables below). "Spearman" is
rank correlation between prediction and measurement (1 = perfect order); "stack" is the non-negative blend of six LightGBM base learners.
Method details: [METHODS.md](METHODS.md).

**Corrected 2026-12-25 after an independent critique.** What changed, so nothing is silently different:
* The old `cold_family` split was broken: on Davis one cluster held 409 of 442 kinases, so its "family" numbers (0.462 / 0.352 / 0.266 / 0.192 for
  Davis / KIBA / ChEMBL / BindingDB) were an unweighted mean of one giant fold and four tiny outlier folds. It is replaced by a split on real
  sequence identity (no protein in a held-out family exceeds 0.35-0.41 identity to any training protein). New values are in section 1.
* **Second correction (round 2):** the headline is now the **within-fold** Spearman (pooling across folds mixed fold offsets: ChEMBL no-close-relative 0.002 pooled vs 0.140 within-fold); the 'ranking is below chance per compound' wording (Davis -0.08) was a pooling artefact and is replaced by 'indistinguishable from chance' (+0.03, within-fold); family splits now carry whole-family bootstrap intervals; 'new family' is reworded 'no close relative (<40% identity)'.
* Headline intervals are cluster-bootstrap intervals (resampling compounds and proteins; whole families on the family splits) (resampling compounds and proteins), which are
  much wider than the earlier fold-level bootstrap. The fold-level intervals remain only where no per-pair predictions are stored, and are
  labelled exploratory.
* Added: a similarity-based compound split, a family x chemotype split, per-fold nearest-neighbour similarity, per-protein and per-compound
  Spearman, and a check of how much of the Davis random split is identical twins.
* The alanine scan now holds out the scanned kinase **and its relatives** (see section 5); BindingDB loses 10 pairs that came only from
  ChEMBL-imported rows (licence), so its numbers were recomputed.

## 1. The split you pick decides the answer (headline)
**Primary statistic: within-fold Spearman** of the stacked model (Spearman inside each cross-validation fold, averaged by pair count; repeat 0).
Each fold's model has its own offset, so pooling all folds into one ranking adds between-fold calibration noise to the score; the pooled value is
shown beside it as the secondary number. Intervals are 95% cluster bootstraps (compounds and proteins resampled); for the three splits built from
whole protein families (no-close-relative, cold both, cold both strict) the interval resamples **whole identity families**, which is wider because
proteins inside a family are not independent. Intervals ignore training-set and seed variance (one repeat; ranks are not recomputed inside
bootstrap replicates, a standard approximation). Davis 30,056 pairs; Davis includes 75 mutant entries that carry the wild-type sequence and are
resampled as extra proteins.

| Dataset | random | cold compound (scaffold) | cold compound (similarity) | cold protein (gene) | **no close relative, <40% identity** | cold both (scaffold x gene) | **cold both strict (chemotype x no close relative)** |
|---|---|---|---|---|---|---|---|
| Davis | 0.675 [0.64, 0.71] (pooled 0.675) | 0.407 [0.33, 0.46] (0.385) | 0.357 [0.28, 0.42] (0.307) | 0.582 [0.53, 0.63] (0.581) | 0.441 [0.34, 0.54] (0.411) | 0.312 [0.21, 0.38] (0.279) | **0.106 [-0.01, 0.21]** (0.081) |
| KIBA (800 compounds) | 0.782 [0.76, 0.80] (0.782) | 0.684 [0.65, 0.72] (0.684) | 0.652 [0.62, 0.69] (0.650) | 0.485 [0.44, 0.52] (0.487) | 0.388 [0.35, 0.44] (0.386) | 0.368 [0.29, 0.43] (0.369) | **0.154 [0.09, 0.24]** (0.157) |
| ChEMBL 37 (211 proteins) | 0.784 [0.76, 0.80] (0.784) | 0.683 [0.65, 0.70] (0.683) | 0.582 [0.53, 0.62] (0.580) | 0.525 [0.47, 0.59] (0.510) | **0.140 [0.05, 0.25]** (0.002) | 0.395 [0.32, 0.49] (0.375) | **0.199 [0.08, 0.30]** (0.074) |
| BindingDB curated (84 proteins) | 0.868 [0.85, 0.89] (0.869) | 0.769 [0.73, 0.79] (0.766) | 0.621 [0.55, 0.67] (0.615) | 0.356 [0.24, 0.48] (0.309) | **0.199 [0.04, 0.30]** (0.179) | 0.319 [0.19, 0.48] (0.307) | **0.116 [-0.07, 0.33]** (0.091) |

**Interval on the no-close-relative column, three ways** (`results/headline_tables.md`): protein-level bootstrap treats each protein as an
independent draw and is too narrow here. Within-fold: Davis [0.37, 0.51] -> family-level [0.34, 0.54]; ChEMBL [0.08, 0.21] -> [0.05, 0.25];
BindingDB [0.09, 0.29] -> [0.04, 0.30]. Pooled: BindingDB [0.07, 0.28] -> **[0.00, 0.28]**, ChEMBL [-0.08, 0.14] -> [-0.11, 0.24]. At
family level the BindingDB pooled score cannot be told from zero.

**Where pooling mattered:** ChEMBL no-close-relative is 0.002 pooled but 0.140 within-fold (folds: 0.01, 0.23, 0.22, 0.26, 0.10); pooled
understated skill by mixing fold offsets. ChEMBL cold-both-strict likewise (0.074 pooled, 0.199 within-fold). Elsewhere the two agree to
about 0.03. The number "0.00" for ChEMBL that earlier drafts printed in bold should not be read as "no skill".

* "No close relative" is a sequence-identity cut (the largest cluster is capped at 20% of proteins; identity threshold 0.20-0.25 for the
  tree cut), not a biological family. It guarantees nothing above about 0.38-0.41 local-alignment identity (identity is divided by the
  shorter sequence, which understates similarity for partial matches). Kinases below 40% identity still share the ATP-site fold, and ESM-2
  was trained on all of them; a pocket-level (ATP-site) identity check was **not** run.
* **Random is the optimistic number, and the honest hard case is far lower than the old "cold both" column.** Requiring both a new chemical
  neighbourhood and a protein family with no close relative in training takes the stack (within-fold) from 0.68 to 0.11 on Davis (interval includes 0), 0.78
  to 0.15 on KIBA, 0.78 to 0.20 on ChEMBL and 0.87 to 0.12 on BindingDB (interval includes 0). The old "cold both" (scaffold x gene) keeps analogues and paralogs in
  training and read 0.28-0.38; that was leakage, measured below.
* **How cold is "cold"?** (`split_diagnostics.csv`, mean over folds): in Davis cold-protein, 73% of test proteins still have a training
  protein at >= 40% identity (median nearest identity 0.52; KIBA 71%, ChEMBL 52%, BindingDB 43%). The family splits leave none above 0.376
  (Davis), 0.350 (KIBA), 0.368 (ChEMBL), 0.405 (BindingDB: a few pairs above the 0.40 line because average-linkage clusters can still hold a
  close cross-cluster pair). For compounds: the scaffold split leaves 33% (ChEMBL) and 47% (BindingDB) of test compounds with a training
  analogue at Tanimoto >= 0.7; the similarity split lowers that to 15% and 10%, not to zero (a cluster centre at 0.4 can still have a 0.7
  neighbour in another cluster). Davis scaffold = leave-one-drug-out (68 compounds, 68 scaffolds), so its cold-compound column is not
  comparable with the other three datasets'.
* Fold sizes: family folds are balanced on Davis (5,984-6,052 test pairs per fold), KIBA (17,924-17,996) and BindingDB (1,941-2,407), but ChEMBL
  family folds range 4,240-12,047 pairs and strict folds 550-2,975, so unweighted fold means differ from pooled numbers there (ChEMBL
  cold-family stack: fold mean 0.161, pair-weighted within-fold 0.140, pooled 0.002).
* The ordering of regimes differs by dataset; do not carry one dataset's gap to another. ChEMBL and BindingDB protein sets are the 211 and
  84 most-measured human proteins that have >= 40 measurements, not the long tail.

## 2. Pooled scores hide the question a chemist asks
A pooled Spearman credits a model for knowing that some proteins bind everything tightly and some compounds are sticky. Stacked model,
mean Spearman **within each compound** (rank the proteins for one compound) and **within each protein** (rank the compounds for one protein),
both computed **inside each fold** (a compound's pairs from different folds come from differently-trained models and are never ranked together);
[bootstrap CI resampling compounds / proteins, not families]; groups with fewer than 10 test pairs in a fold are skipped:

| Dataset / split | within-fold Spearman | per compound | per protein |
|---|---|---|---|
| Davis random | 0.675 | 0.517 [0.47, 0.55] | 0.616 [0.60, 0.63] |
| Davis cold protein | 0.582 | 0.355 [0.32, 0.39] | 0.573 [0.56, 0.59] |
| Davis no close relative | 0.441 | **+0.031 [-0.00, 0.06]** | 0.468 [0.45, 0.49] |
| Davis cold both strict | 0.106 | 0.074 [0.03, 0.12] | 0.082 [0.05, 0.11] |
| KIBA no close relative | 0.388 | 0.179 [0.17, 0.19] | 0.401 [0.37, 0.43] |
| ChEMBL no close relative | 0.140 | **-0.150 [-0.18, -0.12]** | 0.209 [0.18, 0.24] |
| BindingDB no close relative | 0.199 | 0.022 [-0.05, 0.09] | 0.145 [0.08, 0.21] |

* With no close relative in training, **ranking the kinases for one compound is indistinguishable from chance on Davis (+0.03, interval
  touches zero) and BindingDB (+0.02), weakly positive on KIBA (+0.18), and negative within fold on ChEMBL (-0.15)**. An earlier draft
  reported Davis as "below chance, -0.08 [-0.12, -0.04]": that came from pooling one compound's pairs across the five folds (different
  models, different offsets) and is an artefact; the pooled-across-folds values are kept in `results/headline_tables.md` for comparison. The
  ChEMBL negative is real within fold; a hypothesis (not tested) is that compounds there come from series measured against few proteins. The Davis within-fold 0.44 at no-close-relative is
  only slightly above the additive-means baseline built from compound averages alone (pooled 0.409; at an unseen protein its protein offset is
  zero, so only compound averages remain). What the model keeps is the ranking of compounds *for a given protein* (Davis 0.47, KIBA 0.40),
  which is chemistry.
* Davis `spearman_uncensored` (pairs at the assay ceiling dropped) is **conditional on being measurable**, because it selects on the label.
  Stack, unweighted fold means: random 0.675 -> 0.613 uncensored; cold-family 0.438 -> 0.236.

## 3. How much is "just averages", and what do protein embeddings add? (the floor and the ablations)
The additive-means baseline (global + protein offset + compound offset, no chemistry or sequence) is strong when test compounds and proteins
were seen: pooled Davis random 0.543, KIBA random 0.684. At cold-both it predicts a constant per fold (pooled Spearman not defined), so any
model "beats" it there by construction; the informative comparison is chemistry-only vs sequence-only vs both. **Fold-level paired contrasts
(exploratory: folds share training data, no multiplicity correction; intervals too narrow):**
* ECFP x ESM-35M **minus chemistry-only (ECFP)**: at cold-family Davis -0.003 [-0.028, +0.016], KIBA +0.023 [-0.027, +0.072], ChEMBL
  **-0.062 [-0.107, -0.023]**, BindingDB **-0.062 [-0.101, -0.024]**. At cold-both-strict: Davis +0.046 [-0.019, +0.107], KIBA +0.001, ChEMBL
  -0.070, BindingDB -0.094. **Once no relative of the test protein is in training, adding the protein embedding did not help in any of the
  four datasets, and on ChEMBL and BindingDB it was slightly worse.** The protein-only model, by contrast, is far below the combined one
  (Davis cold-family +0.43 [+0.39, +0.48]), i.e. chemistry carries the ranking.
* With related proteins in training (cold-protein by gene) the protein embedding does help on Davis (+0.103 [+0.091, +0.115] over chemistry-only)
  and KIBA (+0.050) and is slightly negative on ChEMBL (-0.038) and BindingDB (-0.042). That Davis gain is the paralog effect: the model
  recognises SRC-like kinases from their SRC-like relatives, which the family split removes.
* Stack minus additive means, pooled OOF with cluster-bootstrap CI: Davis +0.124 [+0.090, +0.165] cold-protein; at cold-family +0.002
  [-0.021, +0.024] (Davis), +0.032 [-0.013, +0.077] (KIBA), **-0.123 [-0.172, -0.051]** (ChEMBL), +0.253 [+0.090, +0.398] (BindingDB).

## 4. Which representations matter (Davis, 4 x 4 grid, pair-weighted fold means over the other axis)
| compound view | random | cold compound | cold comp. sim. | cold protein | cold family | cold both | cold both strict |
|---|---|---|---|---|---|---|---|
| ECFP | 0.658 | 0.363 | 0.315 | 0.556 | 0.423 | 0.226 | 0.087 |
| RDKit descriptors | 0.662 | **0.405** | **0.352** | 0.562 | 0.425 | **0.284** | **0.124** |
| SMILES tokens | 0.656 | 0.356 | 0.274 | 0.558 | 0.424 | 0.262 | 0.058 |
| random-weight GIN | 0.662 | 0.390 | 0.312 | 0.562 | 0.426 | 0.264 | 0.094 |

* Descriptors lead whenever the compound is new; the four views are within ~0.01 when it is not. (Description of the grid, not a model
  selection procedure; picking the best cell on test folds would be optimistic.)
* Protein views (mean over compound views): composition 0.656/0.375/0.308/0.551/0.420/0.256/0.098, ESM-8M 0.658/0.380/0.317/0.556/0.433/0.249/0.097,
  ESM-35M 0.661/0.377/0.313/0.566/0.424/0.268/0.093, ESM-150M 0.662/0.382/0.313/0.565/0.421/0.262/0.075 (same column order). **The ESM embeddings
  are not clearly better than amino-acid/dipeptide composition**: paired ESM-35M minus composition on Davis is +0.005 [+0.003, +0.008] at
  random (the only interval clear of zero), +0.019 [-0.000, +0.042] at cold-protein, +0.012 [-0.002, +0.024] at cold-family, -0.003 [-0.056,
  +0.048] at cold-both-strict; on KIBA, ChEMBL and BindingDB every cold-family and strict interval spans zero. A bigger ESM is not reliably
  better: ESM-150M minus 8M at cold-family is Davis -0.020 [-0.038, -0.005], KIBA +0.032 [-0.024, +0.091], ChEMBL -0.027, BindingDB -0.025.

## 4b. Stacking
Pooled OOF with cluster-bootstrap CI, stack minus the single ECFP x ESM-35M learner: Davis random +0.015 [+0.011, +0.022]; cold-protein +0.020
[+0.011, +0.030]; cold-both +0.045 [-0.010, +0.109] (the earlier fold-level interval, +0.075 [+0.046, +0.109], was too narrow); cold-both-strict
+0.005 [-0.082, +0.083]; KIBA cold-both +0.041 [+0.004, +0.079]; BindingDB cold-both-strict +0.143 [+0.016, +0.274]; ChEMBL cold-both-strict
+0.130 [+0.020, +0.225]; ChEMBL cold-family **-0.059** [-0.106, -0.001]. The plain average of the same six learners is about as good (fold-level
stack minus mean is between -0.033 and +0.048, mostly spanning zero). **Most of the stacking gain is diversity (six views), not the fitted
weights**, and in the hardest regimes the gain is not reliably different from zero. Stack weights vary by regime (`results/tables/stackw_*.csv`);
on Davis, descriptor and SMILES-token learners carry more weight at cold-both, ESM-150M and graph at cold-protein, composition at cold-family.

## 5. In-silico alanine scan (ESM-2 35M, 18 Davis kinases with <= 1,022 residues; labels = UniProt ATP-site/active-site residues)
The scanned kinase's **relatives were removed** from training of the affinity network and from the residue-type prior and type adjustment:
every Davis protein in the same gene group, the same sequence-identity family, or at >= 40% identity (for example SRC, LCK, SYK and BTK share one family, as do CDK2, GSK3B and CSNK2A1, AURKA and PIM1, and KIT, FLT3 and FGFR1; 0 to 52 other
proteins removed per kinase; the highest identity left between
a scanned kinase and any training protein is 0.34, `max_identity_to_training` in `alascan_residues_esm35m.csv.gz`). Alanine positions carry NaN, not 0.
| score | mean AUROC [95% CI over kinases] | permutation p (higher than chance) |
|---|---|---|
| embedding shift `d_emb` | 0.42 [0.35, 0.50] | 1.0 (it is *below* chance) |
| predicted-affinity shift `d_aff` (kinase **and relatives** held out) | 0.39 [0.31, 0.47] | 1.0 |
| zero-shot LLR (log p(wt) - log p(Ala)) | **0.77 [0.72, 0.80]** | 0.002 |
| residue-type prior (other, unrelated kinases) | 0.71 [0.68, 0.74] | 0.002 |
| type-adjusted `d_emb` / `d_aff` / LLR | 0.43 / 0.40 / **0.77** | 1.0 / 1.0 / 0.002 |
The 18 kinases are the earlier 14 plus BRAF, KIT, FLT3 and FGFR1 (they fit ESM's 1,022-residue window). **Same 14 kinases, before vs after removing
relatives:** `d_aff` 0.353 -> 0.391; `d_emb` 0.410 -> 0.410; LLR 0.736 -> 0.736 (the LLR does not use the trained affinity network). So paralog leakage
was real but small, and it biased the affinity-shift score *down*, not up.

* The hoped-for result (deleting a pocket residue moves the embedding or the predicted affinity most) is **not** found: `d_emb` is above 0.5 in only 5
  of 18 kinases, `d_aff` in 4 of 18. Adjusting for residue type does not rescue it. We offer hypotheses, not tested: mean pooling dilutes one
  residue; conserved residues are confidently predicted from context.
* **LLR vs the residue-type prior, paired per kinase** (same residues, same labels): LLR minus prior = **+0.058 [+0.017, +0.097]**, better in 15 of
  18 kinases (Wilcoxon signed-rank p = 0.006); type-adjusted LLR minus prior +0.064 [+0.027, +0.103], 15 of 18, p = 0.003; adjusted minus plain LLR
  +0.007 [-0.000, +0.016], 12 of 18, p = 0.14 (no reliable gain from the adjustment). So the language model's score adds a modest, consistent amount over a
  lookup of residue-type frequency; the earlier wording "adds a little, intervals overlap" understated the paired result and the n = 14 comparison
  was never run paired. Not corrected for multiplicity (four paired contrasts).
* **The LLR is not held out.** ESM-2 was trained on UniRef, which contains these kinases and their annotated neighbours, so the LLR measures what a model that has
  seen kinases prefers, not a prediction for an unseen protein. Only `d_aff` and the prior respect the held-out-relatives rule.
* **Davis point-mutant check** (20 mutants of 7 genes whose original residue matched at the stated position; 619 compound x mutant pairs with
  neither side at the ceiling; model trained without the gene **and its relatives**): Spearman between predicted and measured pKd shift **-0.009**
  (earlier version, paralogs in training: -0.20); the predicted shift is tiny (mean |shift| 0.005 pKd vs measured 0.55); sign agreement where the measured shift
  exceeds 0.5 pKd is 0.48 (222 pairs; a coin flip is 0.5). **No usable per-pair signal.** One unplanned, exploratory exception: ordering the 19 mutants that have >= 5 usable
  compounds by mean |predicted shift| agrees with their mean |measured shift| (Spearman 0.55, uncorrected p = 0.016; permuting the measured values only within a gene,
  p = 0.002, which is the fairer test because genes differ in both). The same statistic was 0.28 in the earlier version, which shows how unstable a 19-mutant
  estimate is (it rests on 3 genes with 5 mutants each, BRAF and LRRK2 have 1, MET 2). Treat it as a hypothesis for a pre-registered check, not a result.
* What this does *not* show: that embedding-space scanning cannot work. A mean-pooled embedding of a 35-million-parameter model is a weak instrument
  and the network was never trained on mutant effects; the result says little about better instruments (pocket-pooled embeddings, larger models,
  fine-tuning on mutant data), which were not tested.
* Limits of the validation: UniProt labels are curated annotations (mostly ATP site), not ligand-specific Ala-scan energies, which we did not find.
  A kinase drug may rely on residues outside the ATP annotation. Six of 24 candidate kinases are still unscanned (ABL1, EGFR, MET, ALK, ERBB2, ROCK1 exceed
  1,022 residues). The confidence interval is a bootstrap over 18 per-kinase AUROCs.

## 6. Data issues found along the way
* The widely used DeepDTA mirror of Davis stores the **wild-type** sequence under all 75 mutant entries (0 differ). Anyone running a sequence
  model on it treats a mutant and its wild type as the same protein. **Consequence for the random split:** 17.2% of Davis random-split test pairs have an
  identical twin (same compound, identical sequence) in training. The stack scores 0.675 on all test pairs and 0.635 on the 82.8% without a twin
  (ECFP x ESM-35M 0.659 -> 0.618; additive means 0.543 -> 0.532; `oof_davis_random_dedup.csv`). The random Davis column is therefore inflated by about 0.04
  and the "ESM vs composition" contrast at random is partly meaningless there. Gene-grouped splits (cold protein and stricter) are not affected.
  Only the mutant check rebuilds mutant sequences from names.
* Davis: 69.6% of values are the assay ceiling. On uncensored pairs the stack's random-split Spearman is 0.61 vs 0.675 overall (a selection on the label: conditional).
* BindingDB: 10 pairs that came only from rows BindingDB imported from ChEMBL (CC BY-SA 3.0) were dropped for licence consistency; the benchmark was re-run on the remaining 10,341 pairs.

## What would change my mind
A reliable mutant-effect signal from a pocket-pooled or fine-tuned model on the same Davis mutants; protein embeddings beating chemistry-only
by a cluster-bootstrap interval that excludes zero on a family-cold split of ChEMBL or BindingDB; or per-compound Spearman above chance on a
protein-family-cold split. Two things were not done: a cluster bootstrap for every fold-level contrast (only the three stored models have per-pair
predictions), and a multiplicity correction across the dozens of contrasts above, so any single interval that just misses zero should be
read as a hint.
