# Methods, with the reasons

Every term is spelled out the first time it appears in this file; a layman should be able to follow the logic, an expert should find
the exact settings. Numbers live in [FINDINGS.md](FINDINGS.md); settings live in `src/pcm/config.py`.

## 0. The problem in one paragraph
A **drug-target interaction (DTI)** is a small molecule (a "compound") sticking to a protein (a "target"). How tightly it sticks is its
**affinity**, written here as **pKd** = -log10(Kd in molar); Kd is the concentration at which half the protein is occupied, so a
*smaller* Kd (stronger binding) gives a *bigger* pKd. 1 nM -> pKd 9; 10 uM -> pKd 5. The experimental table "which compound against which
protein" is **sparse**: of all possible (compound, protein) pairs only a tiny fraction was ever measured (Davis is dense, 68x442, but KIBA
is 24% filled and ChEMBL/BindingDB far less). **Proteochemometrics (PCM)** = one model that takes *both* a compound description and a protein
description, so it can fill empty cells, including for compounds or proteins it never saw. Computing is cheaper than measuring, if the
filled-in numbers can be trusted; the whole point of this repo is to measure *how far they can be trusted*.

## 1. Data units and targets
* A row is one (compound, protein, value). Compounds are SMILES text; proteins are amino-acid sequences.
* **Davis**: pKd = -log10(Kd/1e9). Kd was reported as "10,000 nM" (the assay ceiling, meaning "weaker than this") for 69.6% of pairs. We keep
  them at pKd 5 and flag them. Consequence: most targets sit at one value, so *rank* correlations are computed on the full set and also on the
  uncensored subset (`spearman_uncensored`). Better would be a censoring-aware loss (Tobit); not done (listed in PIPELINE.md).
* **KIBA**: a combined score from Ki, Kd and IC50 (Tang 2014); we use DeepDTA's transformed version where bigger = tighter.
* **ChEMBL / BindingDB**: pChEMBL or pKd/pKi from exact "=" values only. Replicates: median. Mixing Kd and Ki is an assumption (see
  the assumption ledger on the dashboard).

## 2. Compound representations (the "compound views")
| View | What it is, mechanically | Why include it |
|---|---|---|
| `ecfp` | For every atom, repeatedly (radius 2) hash its element, bonds and neighbours into an integer; count how often each hash occurs; fold the counts into 1024 bins; log(1+count) | remembers *substructures* ("has this amide next to that ring"); the classical default |
| `rdkit` | ~184 whole-molecule numbers (molecular weight, polar surface, ring counts, logP...) clipped at the 1st/99th percentile and standardised | remembers *properties*, which fingerprints throw away |
| `smiles` | cut the SMILES string into chemical tokens with a regular expression ("Cl", "[C@H]", "(", "=", ...), count 1-3-token phrases, weight rare phrases up (TF-IDF), compress to 64 numbers (truncated SVD) | a *text* view: sees string patterns, including ones fingerprints ignore |
| `graph` | treat the molecule as a graph: atoms are nodes (features: element, degree, charge, aromatic, ring...), bonds are edges. Three rounds of message passing: each atom's new state = ReLU( W x (own state + sum of neighbours' states) ). The weights W are **random but fixed by a seed - not trained**. Sum- and mean-pool the atom states at every round | a graph-shaped view without needing a graph-network library; random networks of this kind are a known strong-ish baseline, but this is **not** a trained GNN and is labelled so |
| `selfies` | -- | **not run**: the `selfies` package is not installed in the reference environment |

## 3. Protein representations (the "protein views")
* `aac`: 20 amino-acid fractions + 400 dipeptide fractions (the classical baseline; knows nothing about evolution).
* `esm8m`, `esm35m`, `esm150m`: **ESM-2** (Lin et al. 2023), a protein language model. It was trained by hiding ~15% of the amino acids of
  millions of natural sequences and asking the network to guess them from the rest. To guess well it must learn what natural proteins "look
  like": which residues pair up in space, which positions tolerate change, which family a sequence is from. We run the frozen network on the
  sequence and **mean-pool** the final layer: average the per-residue vectors into one vector per protein (320 / 480 / 640 numbers).
  Sequences longer than 1,022 residues are cut into windows and averaged residue-weighted. ProtT5 was **not run** (needs the
  `sentencepiece` package, absent here, and a ~1.2-billion-parameter encoder, too heavy for this CPU budget).
* Each protein matrix is reduced to **48 principal components** (PCA fitted on the dataset's proteins, label-free), because a tree model
  with ~48 protein columns next to ~1,000 compound columns can use both; with 640 protein columns it drowns in redundancy.
* Embed each *unique* sequence once, cache to scratch, key = (model, SHA-1 of sequence).

## 4. The honest splits (the heart of the repo)
A random split puts pairs of the same compound and the same protein in both train and test, so a model can win by **memorising the
compound's average and the protein's average** and never learning interaction at all (Park & Marcotte 2012 named this flaw). We therefore
report separate regimes; each arrow shows what is held out. "Cold" = never seen in training. Seven regimes, because a gene name or a ring
skeleton is a weak proxy for "unrelated", and the repo now measures how related the test set still is:
| Scheme | Held out together | Question it answers |
|---|---|---|
| `random` | single pairs | "fill a random hole in a partly-measured table" (optimistic; on Davis 17% of random test pairs have an identical twin in training, see below) |
| `cold_compound` | whole **Bemis-Murcko scaffold** groups (the ring-and-linker skeleton of a molecule) | "a new ring skeleton arrives" - NOT "a new chemical series": analogues with a changed ring core sit in different groups, and every ring-free compound shares one group |
| `cold_compound_sim` | whole **Butina clusters** of ECFP4 Tanimoto similarity (a compound joins a cluster only if its similarity to the cluster centre is >= 0.4) | "a new chemical neighbourhood arrives" (analogues stay together; closest training neighbour still reported) |
| `cold_protein` | whole **gene groups** (a mutant counts with its wild type) | "a target nobody measured" - paralogs (SRC/LCK) are different genes and stay in training |
| `cold_family` | whole **sequence-identity families**: all-against-all local alignment (BLOSUM62, gap open -11 / extend -1; identity = identical residues in the best local alignment / length of the shorter sequence), average-linkage clustering cut at the lowest identity threshold (from 0.50 down to 0.15) at which no cluster holds more than 20% of the proteins | "a protein with no close relative in training": no Davis protein in a held-out family exceeds 0.376 identity to any training protein (KIBA 0.350, ChEMBL 0.368, BindingDB 0.405; `results/tables/split_diagnostics.csv`) |
| `cold_both` | scaffold group *and* gene group together; pairs with only one side held out are **dropped** | "new ring skeleton on a new gene": still leaks paralogs and analogues (Davis: 73% of test proteins have a training protein at >= 40% identity) |
| `cold_both_strict` | Butina cluster *and* sequence-identity family together; mixed pairs dropped | the genuinely hard case: new chemical neighbourhood on a protein family with no close relative in training |
Each scheme: 5 folds x 2 repeats (Davis, BindingDB) or 1 repeat (KIBA, ChEMBL), a **leak check** (`check_no_leak`) that raises if any held-out
group *label* appears in training, run before every fit. That check cannot see similarity, so `scripts/split_diagnostics.py` also
reports, per fold, each test compound's maximum Tanimoto similarity to any training compound and each test protein's maximum sequence
identity to any training protein. **Why the old `cold_family` was replaced**: it cut a 3-mer-profile tree into 12 clusters and on Davis
one cluster held 409 of 442 kinases (SRC, LCK, ABL1, EGFR, CDK2... together), so one fold held out 409 kinases and four folds held out
eight outliers each; the unweighted mean of those folds was not a family-held-out score. The new rule is tested to keep every cluster at
or below 20% of the proteins (`tests/test_pcm.py::test_no_family_swallows_a_fold`).
Why an identity cut and not a family label from a database: it works for any protein set, needs only installed tools (Biopython), and its
residual leakage is *measured*. Alternatives (kinase-group labels, MMseqs2/CD-HIT clustering) would be fine and are listed in PIPELINE.

## 5. Base learners, baselines, ablations
* **Base learner**: LightGBM gradient-boosted trees (300 trees, depth ~5, learning rate 0.08, 40% of columns per tree) on the concatenation
  [compound view | protein view]. Trees can learn *interactions* ("this substructure matters only for kinases of that shape"), which a linear
  model on a concatenation cannot. Why not a neural net: on 30,000 rows, boosted trees are a strong, cheap, CPU-friendly default; a
  trained two-tower network is listed as future work.
* **Trivial baselines** (the honest floor): `global_mean`; `additive_means` = global mean + protein offset + compound offset, learned from
  training only. If a fancy model cannot beat the additive baseline on a split, it learned nothing about *interaction*.
* **Ablations**: `ecfp|none` (chemistry only) and `none|esm35m` (protein only).

## 6. Stacking (base learners -> meta-learner)
1. Choose six base learners (`STACK_BASES`: four compound views x ESM-35M, plus ECFP x ESM-150M and ECFP x composition).
2. On the **training** fold only, make **out-of-fold** predictions with an inner 3-fold split *of the same cold kind* (so inner predictions
   are as honestly "cold" as the outer test will be). Out-of-fold means each training row is predicted by a model that never saw it.
3. Fit a **non-negative least-squares** meta-learner on those predictions (weights >= 0, plus an intercept). Non-negative weights keep it
   a blend, not an extrapolator.
4. Refit the bases on the whole training fold, predict the test fold, apply the blend.
Why out-of-fold: if the meta-learner saw in-sample base predictions, it would trust whichever base overfits most. Why non-negative: with
correlated bases, unconstrained weights swing to +3 and -2 and amplify noise (Wolpert 1992 introduced the idea; the constraint is a standard
safeguard). `stack_mean` (plain average of the same six) is reported next to it, because an average has nothing to overfit.

## 7. Metrics and uncertainty
* **RMSE**: root mean squared error, in pKd units (lower is better). **Pearson r**: straight-line agreement. **Spearman rho**: rank agreement
  (does the model order compounds correctly), the number a chemist ranking a shortlist cares about. **AUROC**: probability that a random
  *binder* (pKd >= 7 for Davis/ChEMBL/BindingDB; KIBA >= 12.1) is scored above a random non-binder; 0.5 = coin flip.
* **Headline score and its interval** (`scripts/analyze_oof.py`): the **within-fold Spearman** (primary): Spearman inside each fold, averaged
  by pair count, because every fold's model has its own offset and pooling folds mixes those offsets into the ranking. The **pooled out-of-fold
  Spearman** (every test pair of every fold ranked together) is reported beside it as the secondary number. Interval: a **cluster bootstrap**: 400 replicates, each drawing compounds and
  proteins independently with replacement and weighting a pair by (times its compound was drawn) x (times its protein was drawn). That
  asks "how much would this number move with a different draw of compounds and proteins?", the uncertainty that matters. (Ranks are not
  recomputed inside a replicate; stated approximation.) Computed from repeat 0 and the three models whose predictions are stored
  (stack, ECFP x ESM-35M, additive-means). For the three splits made of whole protein families (cold_family, cold_both, cold_both_strict) a
  second, **family-level bootstrap** resamples whole identity families (`family_clusters_<dataset>.csv`) instead of single proteins, because
  proteins of one family are not independent draws; it is wider and is the interval quoted for those splits. Not included in any interval:
  training-set variance, seeds (one repeat), the 75 duplicated wild-type Davis entries (resampled as extra proteins).
* **Per-protein and per-compound Spearman** (computed inside each fold, never across folds: a compound's pairs from different folds come from
  differently-trained models; the earlier pooled-across-folds version gave a spurious Davis value of -0.08): a pooled Spearman mixes "which protein binds more" and "which compound binds more" with "which
  pair binds more". The question "rank kinases for this compound" is the mean over compounds of the Spearman within a compound; "rank
  compounds for this kinase" is the mean over proteins (groups with >= 10 test pairs); intervals resample the groups.
* **Fold-level interval (exploratory only)**: the older percentile bootstrap of the mean over the 5-10 (folds x repeats) numbers is kept in
  `summary.csv` and in the paired tables for the many contrasts that do not have stored predictions. Folds share training data and (in
  cold-protein regimes) differ greatly in size, so these intervals are too narrow and must be read as indications, not tests. No multiplicity
  correction is applied: dozens of contrasts are reported, so any single interval that just misses zero is expected to happen by chance.
* `spearman_uncensored` (Davis) drops pairs at the assay ceiling *using the label*, so it is conditional on being measurable, not a
  clean estimate of ranking quality.

## 8. The in-silico alanine scan
**Experimental alanine scanning** (Cunningham & Wells 1989): mutate one residue at a time to alanine, whose side chain is just a methyl group,
and measure how much binding is lost. Alanine deletes everything a side chain contributes beyond the backbone carbon (charge, ring, hydrogen
bonds) while changing the fold least. Residues whose removal costs a lot are **hot spots**.
**Ours**: for a protein of length L, create L-1 mutants (each non-Ala residue -> Ala), run each through the same frozen ESM-2, and read:
* `d_emb` = 1 - cosine similarity between the wild-type and mutant mean-pooled vectors (how far the *protein* moved);
* `d_aff` = mean over the 68 reference compounds of |predicted pKd(mutant) - predicted pKd(wild type)|, using an affinity network
  **trained without that kinase and without every Davis protein related to it** (same gene group, same sequence-identity family, or >= 40%
  identity: SRC and LCK, ABL1 and ABL2, CDK2 and CDK5, EGFR and ERBB2 are all removed; `scripts/run_alascan.py` records how many
  relatives were removed and the highest remaining identity per kinase);
* controls: `llr` = ESM's own log p(wild-type aa) - log p(Ala) at the position (a zero-shot mutation-effect score, Meier et al. 2021), and an
  **amino-acid-type prior** (the fraction of annotated residues, over the *other* kinases, that have this residue type).
**Why the controls matter**: glycine, lysine and aspartate are over-represented in ATP-binding sites, so any score that is just "big
residues change the embedding more" will score well by accident. We therefore also report AUROC after removing each residue type's average
score (leave-one-kinase-out).
**Validation targets** (what "right" means): (a) UniProt "Binding site" and "Active site" annotations for the scanned kinases (curated
from structures and the literature, mostly the ATP pocket; this is *not* experimental ligand-specific alanine scan data - none was found);
(b) real experimental **point mutants inside Davis**: for each gene with a wild-type and mutant entries of different sequence, the
experimental effect is pKd(mutant, c) - pKd(wild type, c) for each of the 68 compounds. We ask whether the predicted shift tracks the
measured one. Phosphorylated-form entries (same sequence) are excluded: an embedding of the same sequence cannot differ.
**Why embedding space at all**: a physical scan needs a structure and a docking or free-energy run per mutant, hours each; a language-model
forward pass costs a fraction of a second, so the *whole* proteome can be scanned. The cost is that mean-pooling dilutes one residue among
hundreds and the network was never trained to say "this change hurts *this ligand*"; the numbers say how much survives.

## 9. Limits stated up front
* Only kinases (Davis, KIBA) dominate the protein space of the two big sets; ChEMBL/BindingDB add other families but are subsampled to the
  most-measured proteins/compounds (optimistic bias, stated in DATA.md).
* Davis' 70% ceiling; Kd/Ki mixing; random-weight (untrained) graph view; ProtT5 and SELFIES not run; 8M-150M ESM only (a 650M or 3B
  model might do better but does not fit the CPU budget).
* Features such as the SMILES-token SVD, the protein PCA and descriptor clipping are fitted on *all* compounds/proteins of a dataset without
  using labels (transductive, label-free). That cannot leak labels, but it does let the unsupervised step see test chemistry and test
  proteins, so the cold-protein tests are not fully cold in the unsupervised sense; the effect is expected to be small and was not measured.
* **Subsampling**: ChEMBL and BindingDB keep the most-measured proteins (211 and 84 qualify) and compounds, so their "new protein" numbers
  describe well-studied human targets, not the long tail.
* **Davis mutants share their wild type's sequence** (the mirror stores one sequence per name): in a random split a (compound, mutant) pair
  often has an identical twin in training. The measured share and the score without twins are in FINDINGS section 6.
* **The alanine scan's language-model score is not held out**: ESM-2 was trained on UniRef, which contains these kinases and their
  annotated neighbours, so the zero-shot LLR is "what a model that has seen kinases says", not a prediction for unseen proteins.
* The alanine scan validation uses curated annotations, not ligand-specific experimental Ala-scan energies.
