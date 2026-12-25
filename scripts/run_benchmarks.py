"""The honest benchmark. For each dataset x split scheme x repeat x fold: fit baselines, the representation grid, ablations
and the stacked model on TRAIN only, score on the held-out TEST. Skip-if-done; one csv per dataset.
    python -P scripts/run_benchmarks.py --datasets davis kiba --repeats 3
"""
import argparse, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src")); sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from pcm import data, models, splits, metrics, similarity
from pcm.config import SUBSAMPLE, COMPOUND_REPS, PROTEIN_REPS, STACK_BASES, K
from pcm.paths import TABLES, DERIVED, CACHE

SCHEMES = list(splits.SPECS)   # random, cold_compound (scaffold), cold_compound_sim (chemotype), cold_protein (gene), cold_family (sequence identity), cold_both, cold_both_strict


def group_labels(ds):
    """per-pair labels for every grouping rule (identity matrix cached by scripts/build_similarity.py)."""
    P = ds.pairs
    from build_similarity import get_ident
    fam, cut = similarity.protein_families(get_ident(ds.name, ds))
    chem = similarity.compound_clusters(list(ds.compounds.smiles))
    return dict(scaffold=ds.compounds.scaffold.values[P.cmp.values], chemotype=chem[P.cmp.values],
                gene=ds.proteins.group.values[P.prot.values], family=fam[P.prot.values])


def run(name, repeats, grid="full"):
    ds = data.subsample(data.LOADERS[name](), **SUBSAMPLE[name])
    P = ds.pairs; y = P.y.values
    print(name, "pairs", len(P), "compounds", len(ds.compounds), "proteins", len(ds.proteins), flush=True)
    cX = {r: models.compound_matrix(ds.compounds.smiles, r) for r in COMPOUND_REPS}
    preps = PROTEIN_REPS
    pX = {r: models.protein_matrix(ds.proteins.seq, r) for r in preps if not (r != "aac" and False)}
    G = group_labels(ds)
    if grid == "full":
        combos = [(c, p) for c in COMPOUND_REPS for p in preps]
    else:  # reduced grid for the larger datasets
        combos = sorted(set(STACK_BASES) | {("ecfp", "esm8m")})
    X = {cp: models.pair_X(cX[cp[0]], pX[cp[1]], P) for cp in set(combos) | set(STACK_BASES)}
    out = TABLES / f"bench_{name}.csv"
    done = pd.read_csv(out) if out.exists() else pd.DataFrame(columns=["scheme", "rep", "fold"])
    donekeys = set(map(tuple, done[["scheme", "rep", "fold"]].drop_duplicates().values.tolist()))
    rows = []
    wrows = []
    preds = []
    for scheme in SCHEMES:
        base = splits.SPECS[scheme][0]
        for rep in range(repeats):
            folds, cgroup, pg = splits.scheme_folds(scheme, G, k=K, seed=1000 * rep + 7)
            for fi, (tr, te) in enumerate(folds):
                if (scheme, rep, fi) in donekeys or len(te) < 20:
                    continue
                t0 = time.time()
                Ptr, Pte = P.iloc[tr], P.iloc[te]
                res = {}
                res["global_mean"] = models.baseline_global(Ptr, Pte)
                res["additive_means"] = models.baseline_additive(Ptr, Pte)
                for cp in combos:
                    res["|".join(cp)] = models.lgbm(X[cp][tr], y[tr], X[cp][te])
                # ablations: chemistry only / sequence only (ESM-35M)
                res["ecfp|none"] = models.lgbm(cX["ecfp"][Ptr.cmp.values], y[tr], cX["ecfp"][Pte.cmp.values])
                res["none|esm35m"] = models.lgbm(pX["esm35m"][Ptr.prot.values], y[tr], pX["esm35m"][Pte.prot.values])
                # stack: inner out-of-fold predictions with the SAME kind of split, then non-negative meta learner
                inner = splits.make_folds(base, cgroup[tr], pg[tr], k=3, seed=rep + 99)
                oof = np.full((len(tr), len(STACK_BASES)), np.nan)
                for itr, ite in inner:
                    for j, cp in enumerate(STACK_BASES):
                        oof[ite, j] = models.lgbm(X[cp][tr][itr], y[tr][itr], X[cp][tr][ite], seed=1)
                ok = ~np.isnan(oof).any(1)  # cold_both inner folds leave some rows un-predicted
                w, b = models.fit_stack(oof[ok], y[tr][ok])
                Bte = np.stack([res["|".join(cp)] if cp in combos else models.lgbm(X[cp][tr], y[tr], X[cp][te]) for cp in STACK_BASES], 1)
                res["stack_nnls"] = models.apply_stack(Bte, w, b)
                res["stack_mean"] = Bte.mean(1)
                for m, p in res.items():
                    e = metrics.evaluate(y[te], p, ds.thr)
                    if ds.pairs.censored.any():
                        u = ~Pte.censored.values
                        e["spearman_uncensored"] = metrics.evaluate(y[te][u], p[u], ds.thr)["spearman"] if u.sum() > 10 else np.nan
                    rows.append(dict(dataset=name, scheme=scheme, rep=rep, fold=fi, model=m, **e))
                for cp, wt in zip(STACK_BASES, w):
                    wrows.append(dict(dataset=name, scheme=scheme, rep=rep, fold=fi, base="|".join(cp), weight=float(wt)))
                if rep == 0:
                    for m in ("stack_nnls", "ecfp|esm35m", "additive_means"):
                        if m in res:
                            preds.append(pd.DataFrame({"dataset": name, "scheme": scheme, "fold": fi, "model": m,
                                                       "cmp": Pte.cmp.values, "prot": Pte.prot.values, "y": y[te], "pred": res[m]}))
                print(f"{name} {scheme} rep{rep} fold{fi} test={len(te)} {time.time()-t0:.0f}s stack_rho="
                      f"{[r['spearman'] for r in rows if r['model']=='stack_nnls'][-1]:.3f}", flush=True)
                for path, new in ((out, rows), (TABLES / f"stackw_{name}.csv", wrows), (DERIVED / f"preds_{name}.csv.gz", preds)):
                    if new:
                        nd = pd.concat(new) if isinstance(new[0], pd.DataFrame) else pd.DataFrame(new)
                        nd.to_csv(path, mode="a", header=not path.exists(), index=False)
                        new.clear()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", nargs="+", default=["davis"]); ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--grid", default="full")
    a = ap.parse_args()
    for d in a.datasets:
        run(d, a.repeats, a.grid if d == "davis" else "reduced" if a.grid == "full" else a.grid)
