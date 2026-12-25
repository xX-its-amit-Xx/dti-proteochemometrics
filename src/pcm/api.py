"""Small helpers used by the cookbook: bring your own (smiles, sequence, value) table and get an honest benchmark."""
import numpy as np, pandas as pd
from . import data, models, splits, metrics, features as F


def dataset_from_table(df, smiles_col="smiles", seq_col="sequence", value_col="value", protein_col=None, thr=None, name="mine"):
    """df: one row per measurement, y = bigger-is-tighter (convert Kd with -log10(Kd_in_molar) first)."""
    smiles = sorted(df[smiles_col].unique()); seqs = sorted(df[seq_col].unique())
    cm = {s: i for i, s in enumerate(smiles)}; pm = {s: i for i, s in enumerate(seqs)}
    pairs = pd.DataFrame({"cmp": df[smiles_col].map(cm).values, "prot": df[seq_col].map(pm).values, "y": df[value_col].astype(float).values, "censored": False})
    comp = pd.DataFrame({"smiles": smiles}); comp["scaffold"] = [F.scaffold(s) for s in smiles]
    pnames = [str(i) for i in range(len(seqs))] if protein_col is None else list(df.drop_duplicates(seq_col).set_index(seq_col).loc[seqs, protein_col])
    prot = pd.DataFrame({"name": pnames, "seq": seqs, "group": pnames})
    return data.Dataset(name, pairs, comp, prot, thr if thr is not None else float(np.median(pairs.y)), "user table")


def honest_report(ds, c_rep="ecfp", p_rep="esm8m", schemes=("random", "cold_compound", "cold_protein", "cold_both"), k=5, repeats=1):
    """Fit LightGBM on [compound view | protein view] under each split regime. Returns a tidy table with fold-bootstrap CIs."""
    cX = models.compound_matrix(ds.compounds.smiles, c_rep); pX = models.protein_matrix(ds.proteins.seq, p_rep, dim=min(48, len(ds.proteins) - 1))
    P = ds.pairs; X = models.pair_X(cX, pX, P); y = P.y.values
    cg = ds.compounds.scaffold.values[P.cmp.values]; pg = ds.proteins.group.values[P.prot.values]
    rows = []
    for sch in schemes:
        for rep in range(repeats):
            folds = splits.make_folds(sch, cg, pg, k=k, seed=rep)
            splits.check_no_leak(sch, folds, cg, pg)
            for tr, te in folds:
                if len(te) < 20:
                    continue
                for m, p in (("additive_means", models.baseline_additive(P.iloc[tr], P.iloc[te])), (f"{c_rep}|{p_rep}", models.lgbm(X[tr], y[tr], X[te]))):
                    rows.append(dict(scheme=sch, model=m, **metrics.evaluate(y[te], p, ds.thr)))
    r = pd.DataFrame(rows); out = []
    for (sch, m), g in r.groupby(["scheme", "model"]):
        mm, lo, hi = metrics.boot_ci(g.spearman.values); out.append(dict(scheme=sch, model=m, spearman=mm, lo=lo, hi=hi, rmse=g.rmse.mean(), units=len(g)))
    return pd.DataFrame(out)
