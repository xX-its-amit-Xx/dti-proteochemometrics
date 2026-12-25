# Held back, on purpose

This repo uses only public data and public methods; every number comes from the sources in `DATA.md`.

Public-data items I was not sure I could redistribute, and therefore **do not commit**:

* the Davis and KIBA matrices (the GitHub mirror declares no licence), downloaded on the user's machine only;
* ChEMBL rows (CC BY-SA 3.0, share-alike) and BindingDB rows (CC BY 4.0 for staff-curated data, read from BindingDB's info page on 2026-12-25; rows BindingDB imported from ChEMBL are CC BY-SA 3.0 and are excluded by the loader): fetched, never committed;
* per-pair prediction files (`preds_*.csv.gz`, which pair a measured value with an index and a prediction) and the per-pair mutant file are written to `$PCM_SCRATCH/cache/derived/`, **outside the repository tree** (moved there 2026-12-25 so a forced `git add` or a zipped working tree cannot ship them), and are regenerable: they would partly re-publish measured values from sources with no or share-alike licences. Committed result tables hold only summary statistics, per-fold scores, per-residue scan scores and the mutant summary (the per-pair mutant file, which holds measured pKd differences, is also git-ignored).

When in doubt a detail was left out rather than generalised.
