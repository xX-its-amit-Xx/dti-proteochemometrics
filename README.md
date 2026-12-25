# dti-proteochemometrics

**Fill in the lab results nobody has measured yet, and find out how far to trust the fill-in.**

> Built from public data only. A public reimplementation of a *kind* of analysis (drug-target interaction / proteochemometric modelling).
> Not affiliated with or endorsed by any employer; no proprietary data or code is included.

## Why this exists (the purpose, in plain words)
Testing a molecule against a protein in the lab is slow and expensive, and across the world's data only a sliver of all molecule-protein pairs
has ever been measured. The data are also **sparse and scattered** across sources (biophysics here, cell assays there). The idea of this
whole portfolio is a **generalisable hit-to-lead analytics pipeline over sparse, multi-source data**: train models that see across
protein space *and* chemical space to fill the gaps, because computing is cheaper than generating more data. This repo is the study of the
central question: **how well does that work when the molecule, the protein, or both, are new?**

## The 60-second version
A **drug-target interaction** is a small molecule sticking to a protein; **affinity** says how tightly (we use pKd, where +1 means ten times
tighter). We took four public tables (Davis and KIBA kinase panels, ChEMBL 37, BindingDB), turned molecules into numbers four ways and
proteins into numbers four ways (three sizes of the public protein language model ESM-2, plus a plain amino-acid count), trained boosted-tree
models on every pairing, and **blended six of them (stacking)**. Then the part most papers skip: we scored them under **seven honest splits**
("cold" = never seen in training): random holes; a new ring skeleton (scaffold); a new chemical neighbourhood (similarity cluster); a new gene;
a protein with **no close relative** in training (no training protein above roughly 40% local-alignment sequence identity; this is a sequence-identity cut, not a biological family definition: kinases below 40% identity still share one superfamily fold, and the protein language model has seen them all); and two combinations of new compound and new protein.

| Rank accuracy (Spearman, 1 = perfect order), blended model, **within-fold** (primary) [95% interval] | random | new scaffold | new gene | no close relative (<40% identity) | new chemotype **and** no close relative (hardest) |
|---|---|---|---|---|---|
| Davis (kinases) | 0.68 | 0.41 | 0.58 | 0.44 [0.34, 0.54] (pooled 0.41) | **0.11** [-0.01, 0.21] (pooled 0.08) |
| KIBA | 0.78 | 0.68 | 0.49 | 0.39 [0.35, 0.44] (pooled 0.39) | **0.15** [0.09, 0.24] (pooled 0.16) |
| ChEMBL 37 subsample (211 proteins) | 0.78 | 0.68 | 0.53 | **0.14** [0.05, 0.25] (pooled 0.00) | **0.20** [0.08, 0.30] (pooled 0.07) |
| BindingDB (curated, 84 proteins) | 0.87 | 0.77 | 0.36 | **0.20** [0.04, 0.30] (pooled 0.18 [0.00, 0.28]) | **0.12** [-0.07, 0.33] (pooled 0.09) |

**Which number is primary, and why.** The five cross-validation folds each train their own model, and each model has its own overall offset
(one fold's predictions run a little high, another's a little low). Pooling every test pair into one ranking mixes those offsets into the
score, so pooled Spearman is partly noise from calibration, not skill. The **primary** number is therefore the Spearman computed *inside*
each fold and averaged by pair count; the pooled value is shown beside it. The difference is large only on ChEMBL (no-close-relative 0.14
within-fold vs 0.00 pooled; one fold alone scores 0.01 and four score 0.10-0.26).

Intervals resample whole compounds and proteins (a cluster bootstrap); for the three splits built from protein families the intervals resample
**whole families** (proteins in one family are not independent draws), which is wider, e.g. BindingDB 0.04-0.30 within-fold (pooled
[0.00, 0.28]: indistinguishable from zero at family level). They still ignore training-set and seed variance. The full table, the other
similarity-based columns and the per-compound / per-protein rankings are in [docs/FINDINGS.md](docs/FINDINGS.md). "New gene" still leaves
close relatives (paralogs, genes copied from a common ancestor) in training: in Davis, 73% of the test proteins have a training protein at
40% identity or more. The no-close-relative split removes them (highest remaining identity: Davis 0.38, KIBA 0.35, ChEMBL 0.37, BindingDB 0.41),
but remote relatives (30-40%) remain, so read it as "no close sequence relative", not "a protein from a new family of life".

What we found, plainly (one finding per dataset claim; the dataset is named in each):
1. **The random split is the optimistic number, and the properly cold numbers are much lower.** On all four tables the score falls to 0.1-0.4
   (within-fold; 0.0-0.4 pooled) when the protein has no close relative in training, and to 0.11-0.20 (intervals include zero on Davis and BindingDB) when the compound is also from a new neighbourhood.
2. **With no close relative in training, ranking kinases for one compound is indistinguishable from chance on Davis** (per-compound Spearman computed
   within each fold: +0.03 [-0.00, 0.06]; BindingDB +0.02 [-0.05, 0.09]; KIBA +0.18 [0.17, 0.19]; ChEMBL -0.15 [-0.18, -0.12] is the one cell that is
   below zero within fold). An earlier draft said "below chance (-0.08)" for Davis: that was an artefact of pooling one compound's pairs across folds whose models have different offsets. What
   survives is ranking compounds for one protein (Davis 0.47). The Davis pooled 0.41 is matched by a model that knows only compound averages (0.41; the protein is unseen, so its offset is zero).
3. **Chemistry carries the signal once the protein has no close relative** (all four tables at the no-close-relative split): adding the ESM-2 protein
   embedding to the compound fingerprint changed the score by -0.06 to +0.02 (fold-level, exploratory, unadjusted for multiple contrasts; it is a statement about this pipeline: 48 PCA components of mean-pooled embeddings, untuned LightGBM) (Davis -0.003 [-0.028, 0.016]); on ChEMBL and BindingDB it was slightly worse. With paralogs
   left in training (new gene) the embedding helps on Davis (+0.10) because it recognises relatives.
4. **ESM-2 embeddings were not clearly better than a plain amino-acid count, and a bigger ESM (150M vs 8M) was not reliably better.**
5. **Stacking helps least where it matters most.** Davis new-scaffold-and-gene: +0.045 [-0.010, +0.109] over the best single learner (interval
   includes zero); a plain average of the same six learners does about as well: the gain is mostly diversity.
6. **The in-silico alanine scan did not work in the way hoped** (and we say so). Deleting a pocket residue moved the whole-protein embedding *less*, not more (AUROC 0.42 over 18 kinases, 0.5 = chance, even after
   removing each scanned kinase's relatives from training: predicted-affinity shift 0.39), and predicted shifts did not track real Davis point-mutant measurements
   (Spearman -0.01; one exploratory per-mutant ordering of 0.55 on 19 mutants is flagged as a hypothesis, not a result). The language model's own zero-shot score did find the
   ATP pocket (0.77), and beats a plain "how common is this amino acid in pockets" lookup (0.71) by +0.06 [+0.02, +0.10] per kinase (15 of 18 kinases); but that model was trained on
   sequence databases that contain these kinases, so it is not held out. A 35M-parameter, mean-pooled embedding is a weak instrument, so this says little about better ones.

**Plain-words glossary** (every term used above and in the docs): *Spearman* = how well the predicted order of binding strengths matches the measured
order (1 perfect, 0 no better than chance). *AUROC* = the chance that a randomly chosen true positive is scored above a randomly chosen negative (0.5 = coin flip).
*Stacking* = training a small second model to blend the predictions of several first-level models. *LightGBM / boosted trees* = many small decision trees added one
after another, each fixing the previous ones' mistakes. *Scaffold* = a molecule's ring-and-linker skeleton; *chemotype* = a cluster of look-alike molecules.
*Censored* = a value known only as "at least this large" (Davis reports weak binders at a ceiling). *Mean pooling* = averaging a protein's per-residue vectors into one
vector. *Zero-shot LLR* = how much more a language model prefers the real amino acid over alanine at a position, with no training on this task. *UniProt* = the
public protein knowledge base; *ESM-2* = Meta's protein language model (a neural network trained to fill in masked amino acids in about 65 million sequences); *ATP site* = the pocket where the kinase binds its fuel molecule ATP, where most kinase drugs bind. *pKd* = minus log10 of the dissociation constant: bigger is tighter.

## What is in the box
| Path | What |
|---|---|
| `src/pcm/features.py` | four compound views (ECFP counts, RDKit descriptors, SMILES-token n-grams, random-weight graph network); protein composition |
| `src/pcm/embed.py` | ESM-2 8M/35M/150M embeddings on CPU, cached by sequence hash |
| `src/pcm/splits.py`, `similarity.py` | seven split regimes + a leak checker; sequence-identity families, similarity clusters and nearest-neighbour diagnostics |
| `src/pcm/models.py`, `metrics.py` | base learners, trivial baselines, non-negative stacking, bootstrap intervals |
| `src/pcm/alascan.py` | in-silico alanine scan, affinity network, zero-shot log-likelihood ratio |
| `scripts/` | fetch data (checksum-pinned), embed, benchmark, scan, mutant check, analyse |
| `cookbook/` | five runnable recipes (below) |
| `dashboard/` | `build.py` -> `index.html`: audience tabs, guess-first puzzle, interactive charts, 45 clickable glossary cards, crawler check |
| `docs/` | METHODS (teaching-depth reasoning), PIPELINE (every stage, today's best method), LITERATURE (honest read tags), FINDINGS |
| `DATA.md`, `HELD-BACK.md`, `BRAIN.md` | sources and licences; what was deliberately left out; why-and-how memory |

## Cookbook (all run on a laptop CPU)
1. `cookbook/01_splits_and_leakage.py` - build the splits on Davis, prove nothing leaks, see what an averages-only model scores in each.
2. `cookbook/02_rank_kinases_for_a_compound.py` - "which kinases will my compound hit?" with the compound's scaffold held out, or `--smiles` for your own.
3. `cookbook/03_alanine_scan_a_kinase.py` - scan one kinase, list the top residues and whether UniProt annotates them.
4. `cookbook/04_stack_vs_single.py` - stacking vs best single with a paired interval.
5. `cookbook/05_bring_your_own_table.py` - your own CSV (smiles, sequence, value) -> the honest four-regime report.

## Reproduce
```
pip install -r requirements.txt
make all        # fetch -> test -> embed -> bench -> scan -> analyze -> dashboard (hours on CPU)
make quick      # tests + recipe 1 only
make show       # print the headline tables from the result files already in the repo (seconds)
```
Raw data, embeddings and the per-pair prediction files go to `PCM_SCRATCH` (default `~/pcm_scratch`; **set it to any folder with about 30 GB free**, on Windows e.g. `set PCM_SCRATCH=D:\pcm_scratch`), never into the repo. See
[DATA.md](DATA.md) for every source, its licence and what was *not* redistributed (the Davis/KIBA mirror declares no licence; ChEMBL is
share-alike).

## What was not run (said plainly)
ProtT5 (needs `sentencepiece` and a ~1.2 B-parameter encoder), SELFIES (package not installed), a trained graph neural network (the "graph"
view is a random-weight network), ESM-2 larger than 150M, IC50 data, structure-based features, published DTI networks such as DeepDTA/GraphDTA
(no comparison; see docs/LITERATURE.md), and a scan of the kinases longer than 1,022 residues. KIBA and ChEMBL ran one repeat. Cluster-bootstrap intervals use repeat 0 and
the three models whose per-pair predictions are stored (stack, ECFP x ESM-35M, additive means); all other contrasts are fold-level and exploratory (too narrow, no multiplicity correction).
Data limits: ChEMBL/BindingDB keep only well-measured human proteins (211 and 84), the Davis mirror stores one sequence for every mutant of a kinase (17% of
Davis random-split test pairs have an identical twin in training; the stack scores 0.675 with and 0.635 without twins), and the protein PCA and compound
descriptor scalers are fitted on all entries of a dataset (label-free, but test proteins are seen by that step).

## Learn more
Read [docs/METHODS.md](docs/METHODS.md) for the mechanism of each piece, [docs/PIPELINE.md](docs/PIPELINE.md) for the stage-by-stage view
and what the best current method is, and open `dashboard/index.html` for the clickable version. Licence: MIT (code). Data keep their own licences.
