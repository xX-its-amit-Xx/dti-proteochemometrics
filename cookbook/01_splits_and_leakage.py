"""Recipe 1 - Why a random split lies. Build the four split regimes on Davis, prove no group leaks, and see what a model with NO chemistry
and NO sequence (just per-compound and per-protein averages) scores under each. Fast: no language model needed.
    python cookbook/01_splits_and_leakage.py"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from pcm import data, splits, models, metrics

ds = data.load_davis(); P = ds.pairs; y = P.y.values
cg = ds.compounds.scaffold.values[P.cmp.values]; pg = ds.proteins.group.values[P.prot.values]
print(f"Davis: {len(P)} pairs, {len(ds.compounds)} compounds ({ds.compounds.scaffold.nunique()} scaffolds), {len(ds.proteins)} proteins ({len(set(ds.proteins.group))} gene groups)\n")
print(f"{'scheme':15s} {'train':>7s} {'test':>6s} {'shared cmp':>10s} {'shared prot':>11s} {'additive-means rho':>19s}")
for sch in ("random", "cold_compound", "cold_protein", "cold_both"):
    folds = splits.make_folds(sch, cg, pg, k=5, seed=0)
    try:
        splits.check_no_leak(sch, folds, cg, pg); verdict = "ok"
    except AssertionError as e:
        verdict = f"LEAK: {e}"
    tr, te = folds[0]
    sc = len(set(P.cmp.values[tr]) & set(P.cmp.values[te])); sp = len(set(P.prot.values[tr]) & set(P.prot.values[te]))
    rho = np.nanmean([metrics.evaluate(y[t], models.baseline_additive(P.iloc[a], P.iloc[t]), 7)["spearman"] for a, t in folds if len(t) > 20] or [np.nan])
    print(f"{sch:15s} {len(tr):7d} {len(te):6d} {sc:10d} {sp:11d} {"n/a (constant)" if np.isnan(rho) else format(rho, ".3f"):>19s}   {verdict}")
print("\nReading: 'shared' = distinct compounds / proteins that appear in BOTH train and test of fold 0. The averages-only baseline looks good "
      "only while the test compounds and proteins were seen in training; cold regimes remove that crutch.")
