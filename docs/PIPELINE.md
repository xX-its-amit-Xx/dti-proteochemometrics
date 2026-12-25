# Pipeline, stage by stage

For each stage: **input -> output**, how it is usually done, the best current method, and where it could go. "Best current" is
stated with its paper and a caveat when I have not reproduced it here.

| # | Stage | Input -> output | Usually | Best current (and status here) | Next |
|---|---|---|---|---|---|
| 1 | **Gather sparse affinities** | public databases -> long table (compound, protein, value) | one benchmark file (Davis or KIBA), hand-cleaned | many sources side by side; keep the *measurement type* (Kd, Ki, KIBA score) explicit. Here: Davis, KIBA, ChEMBL Kd/Ki, BindingDB-curated | add IC50 as a separate, noisier target; assay-level metadata |
| 2 | **Harmonise & guard against leaks** | rows -> one unit per (compound, protein), censored values flagged | drop duplicates, hope | median of replicate measurements; flag ceiling values (Davis ">10 uM"); largest-fragment SMILES | model censoring explicitly (Tobit loss) |
| 3 | **Compound representation** | SMILES -> vector | ECFP bits | several *views* stacked: ECFP counts, RDKit descriptors, SMILES-token n-grams, graph network (here: untrained random-weight GIN), SELFIES (**not run**, package absent) | trained GNN or chemical language model embedding (not run) |
| 4 | **Protein representation** | sequence -> vector | amino-acid / dipeptide composition, alignment kernels | protein language-model embedding (ESM-2: 8M, 35M, 150M run on CPU; larger and ProtT5 **not run**) | structure-aware embeddings; per-residue (pocket) pooling instead of whole-protein mean |
| 5 | **Splitting** | pairs -> train/test | random pairs (optimistic) | four honest regimes: random, cold compound (scaffold groups), cold protein (gene groups, and cluster "family" groups), cold both (drops the mixed pairs) | time splits; assay-source splits |
| 6 | **Base learners** | pair features -> pKd | one model | one gradient-boosted learner per (compound view x protein view): 16 on Davis | deep two-tower models trained end to end |
| 7 | **Stack** | base predictions -> final | average | out-of-fold predictions (inner split of the *same* cold kind) -> non-negative meta-learner | meta-learner conditioned on "how cold is this pair" |
| 8 | **Evaluate** | predictions -> numbers + CI | one RMSE | RMSE, Pearson, Spearman, binder AUROC; 95% bootstrap CI over repeats x folds; paired differences; trivial baselines (global and additive means) and one-side-only ablations | cluster bootstrap over held-out compounds/proteins; prospective test |
| 9 | **In-silico alanine scan** | wild type + Ala mutants -> per-residue effect | none (experimental scan costs weeks per protein) | embed each mutant, read the shift in embedding and in predicted affinity; validate against annotated binding / active-site residues *and* real point-mutant affinities (Davis mutants). Zero-shot LM log-likelihood ratio as the comparison | pocket-restricted pooling; combine with structure |
| 10 | **Use** | trained models -> gap filling | -- | rank untested (compound, protein) pairs; read the cold-both number to know how far to trust them | active learning: pick the next experiment where models disagree |
