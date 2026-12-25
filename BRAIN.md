# BRAIN: dti-proteochemometrics (durable why and how; written so a stranger or another model could take over)

## What this is, in three lines
A public, reproducible study of how well drug-target affinity models (compound view x protein view, boosted trees, stacked) fill gaps in
sparse public binding data, scored under seven honest splits (random, cold scaffold, cold chemotype, cold gene, cold protein-family by sequence identity, cold both, cold both strict) on Davis, KIBA,
ChEMBL 37 and BindingDB. Headline (within-fold Spearman, primary; pooled in docs; cluster-bootstrap CI, whole-family resampling on family splits): Davis stack Spearman 0.68 at random, 0.44 [0.34, 0.54] with no close relative (<40% identity) in training, 0.11 [-0.01, 0.21] when the chemotype is also new; with no close relative, ranking kinases for one compound is indistinguishable from chance (Davis per-compound within fold +0.03; the earlier -0.08 was a pooling artefact); the protein
embedding adds nothing beyond chemistry once no relative of the test protein is in training (4 datasets; slightly worse on ChEMBL/BindingDB). Second result (negative): an embedding-space alanine scan does not find
ATP-pocket residues (AUROC 0.42 over 18 kinases with relatives held out, chance 0.5) and does not track real Davis point mutants (rho -0.01; an exploratory per-mutant ordering of 0.55 on 19 mutants is a hypothesis only). Zero-shot LLR 0.77 beats the residue-type prior 0.71 per kinase (+0.06 [+0.02, +0.10], 15/18) but is not held out.
Purpose in his words: a generalisable hit-to-lead analytics pipeline over sparse multi-source data; computing is cheaper than more experiments.

## Map
```mermaid
flowchart LR
  A[(Davis/KIBA via DeepDTA mirror)] --> L[data.py loaders + seeded subsample]
  B[(ChEMBL 37 SQLite)] --> X[extract_chembl.py] --> L
  C[(BindingDB Articles TSV)] --> L
  L --> F[features.py: ecfp rdkit smiles graph]
  L --> E[embed.py: ESM-2 8M/35M/150M, cache by seq hash]
  F & E --> M[models.py: LightGBM bases -> NNLS stack]
  S[splits.py + leak check] --> M --> R[results/tables bench_*.csv] --> Z[analyze.py] --> W[dashboard/build.py]
  U[(UniProt sites)] --> K[alascan.py + run_alascan.py] --> Z
  L --> V[run_mutant_validation.py] --> Z
```

## Decisions (dated, with what was rejected)
- 2026-12-24: Davis/KIBA from the DeepDTA GitHub mirror, text matrices only (rejected: its `Y` pickles, never loaded from the internet; rejected:
  Harvard Dataverse/TDC, which redirected to a status page and returned 403 for our client: treated as a wall, not worked around). Mirror has no licence, so data are not redistributed.
- 2026-12-24: ChEMBL from the bulk SQLite (rejected: REST, about 100 s per 250 rows).
- 2026-12-24: cold-compound groups = Bemis-Murcko scaffolds (Davis: 68 scaffolds for 68 compounds, so it is 'new drug' there). cold_family =
  12 clusters on 3-mer profiles (REPLACED 2026-12-25, see below).
- 2026-12-24: protein embeddings PCA-48 label-free; 6 stack bases; NNLS meta; plain average reported next to it.
- 2026-12-24: graph view = untrained random-weight GIN, labelled as such (rejected: pretending it is a trained GNN; torch_geometric absent).
- 2026-12-25: found that the DeepDTA protein file gives mutants the wild-type sequence; rebuilt mutants from names for the mutant check only; 20 of 40 passed the residue check.
- 2026-12-25: BindingDB loader first crashed on CXSMILES suffix ("| w:..."): fixed by keeping the first token and dropping unparseable rows; first bench run had silently produced nothing and was re-run.
- 2026-12-25 (after an independent critique): cold_family REPLACED. The 3-mer rule put 409 of 442 Davis kinases in one cluster; its numbers (0.462/0.352/0.266/0.192) were retired.
  New rule: all-against-all local-alignment identity (Biopython, BLOSUM62, identical residues / shorter length), average-linkage, lowest identity cut (0.50 -> 0.15) with no cluster > 20% of proteins
  (Davis cut 0.20, 65 families; KIBA 0.20; ChEMBL, BindingDB 0.25). Rejected: a database family label (not general), MMseqs2/CD-HIT (not installed).
  Added cold_compound_sim (Butina, ECFP4, similarity >= 0.4) and cold_both_strict (chemotype x family); added nearest-neighbour diagnostics (`split_diagnostics.csv`).
- 2026-12-25: headline = pooled out-of-fold Spearman with a two-way cluster bootstrap (compounds x proteins, 400 replicates, ranks fixed; repeat 0; 3 stored models) plus per-protein / per-compound Spearman; fold-level bootstrap kept as exploratory only.
- 2026-12-25: alanine scan now excludes the scanned kinase's relatives (gene group, identity family or >= 40% identity) from affinity-model training and from the residue-type prior; Ala positions are NaN, not 0; 4 more kinases scanned (those <= 1,022 residues).
- 2026-12-25: BindingDB loader drops rows whose `Curation/DataSource` is ChEMBL (CC BY-SA 3.0; 10 pairs); BindingDB benchmarks recomputed. Per-pair prediction files moved outside the repo tree (`$PCM_SCRATCH/cache/derived`).
- Compute discipline: guard was WARN/HALT from other sessions' load; ran at most 2 threads, one heavy job at a time, skip-if-done units.

## Believed, and on what evidence
- Random split flatters (all four datasets, paired and CI tables in docs/FINDINGS.md).
- ESM-2 not clearly better than composition (paired differences span zero on ChEMBL/KIBA; Davis small +).
- Stack gain mostly diversity (stack minus plain mean about zero).
- Scan fails with mean pooling (18 kinases; relatives of the scanned kinase held out; permutation test; type-adjusted still < 0.5). Why is hypothesis only.
- Not established: pocket-pooled or fine-tuned scans; larger ESM; cluster bootstrap for the contrasts without stored per-pair predictions; multiplicity correction; KIBA/ChEMBL at more repeats; the 0.55 per-mutant ordering (needs a pre-registered replication).
- Retired 2026-12-25: the original cold_family numbers (broken 12-cluster k-mer rule) and the claim that cold-both was "paralogs removed".

## Open questions
Does pocket-restricted pooling rescue the scan? Does adding the zero-shot LLR as a stack feature help cold-protein? Tobit loss for Davis ceiling?
Experimental ligand-specific kinase Ala-scan data (not found by one PubMed query; no systematic sweep).

## Vocabulary and pointers
Terms are in `dashboard/terms.py` (45 cards). Method reasoning: `docs/METHODS.md`. Stages: `docs/PIPELINE.md`. Numbers: `docs/FINDINGS.md`. Data and licences: `DATA.md`.
Citations read-method tags: `docs/LITERATURE.md` (existence only; none read in full).

- 2026-12-25 (round-2 critique): headline statistic = within-fold Spearman (pooling folds mixes per-fold model offsets); per-compound/per-protein Spearman computed inside folds; family-level bootstrap added for family splits (BindingDB pooled no-close-relative [0.00, 0.28]); 'new family' reworded 'no close relative (<40% identity)'. Rejected: keeping pooled as headline (ChEMBL 0.002 vs 0.140 shows it is partly an artefact).
