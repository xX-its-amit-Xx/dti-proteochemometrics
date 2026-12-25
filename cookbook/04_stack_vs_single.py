"""Recipe 4 - Is stacking worth it? On Davis, cold-compound split, compare the best single (compound view x ESM-35M) learner with the
non-negative stack of six learners and a plain average, with a paired bootstrap interval. ~2 minutes.
    python cookbook/04_stack_vs_single.py"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from pcm import data, models, splits, metrics
from pcm.config import STACK_BASES, COMPOUND_REPS

ds = data.load_davis(); P = ds.pairs; y = P.y.values
cX = {r: models.compound_matrix(ds.compounds.smiles, r) for r in COMPOUND_REPS}
pX = {r: models.protein_matrix(ds.proteins.seq, r) for r in ("aac", "esm35m", "esm150m")}
X = {cp: models.pair_X(cX[cp[0]], pX[cp[1]], P) for cp in STACK_BASES}
cg = ds.compounds.scaffold.values[P.cmp.values]; pg = ds.proteins.group.values[P.prot.values]
folds = splits.make_folds("cold_compound", cg, pg, k=5, seed=0); splits.check_no_leak("cold_compound", folds, cg, pg)
rows = {"ecfp|esm35m": [], "stack_nnls": [], "stack_mean": []}; W = []
for tr, te in folds:
    inner = splits.make_folds("cold_compound", cg[tr], pg[tr], k=3, seed=1)
    oof = np.full((len(tr), len(STACK_BASES)), np.nan)
    for itr, ite in inner:
        for j, cp in enumerate(STACK_BASES):
            oof[ite, j] = models.lgbm(X[cp][tr][itr], y[tr][itr], X[cp][tr][ite], seed=1)
    w, b = models.fit_stack(oof, y[tr]); W.append(w)
    B = np.stack([models.lgbm(X[cp][tr], y[tr], X[cp][te]) for cp in STACK_BASES], 1)
    for name, p in (("ecfp|esm35m", B[:, 0]), ("stack_nnls", models.apply_stack(B, w, b)), ("stack_mean", B.mean(1))):
        rows[name].append(metrics.evaluate(y[te], p, ds.thr)["spearman"])
for k, v in rows.items():
    m, lo, hi = metrics.boot_ci(v); print(f"{k:12s} Spearman {m:.3f} [{lo:.3f}, {hi:.3f}]  over {len(v)} folds")
m, lo, hi = metrics.paired_boot(rows["stack_nnls"], rows["ecfp|esm35m"]); print(f"paired difference stack - single: {m:+.3f} [{lo:+.3f}, {hi:+.3f}]")
print("mean stack weights:", {"|".join(cp): round(float(w), 2) for cp, w in zip(STACK_BASES, np.mean(W, 0))})
