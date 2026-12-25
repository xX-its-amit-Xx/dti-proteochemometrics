"""Pooled out-of-fold (OOF) scores with CLUSTER-bootstrap intervals, plus per-protein and per-compound Spearman.
Why: (1) the fold-level bootstrap in analyze.py resamples 5-10 numbers that share training data, so its intervals are too narrow;
(2) a pooled Spearman over all test pairs mixes 'which protein / compound binds more' with 'which pair binds more'; the practical
question is usually 'rank kinases for THIS compound' or 'rank compounds for THIS kinase', so those are reported beside it.
Input: $PCM_SCRATCH/cache/derived/preds_<dataset>.csv.gz (repeat 0, every fold; models stack_nnls, ecfp|esm35m, additive_means).
Method: two-way (compound x protein) bootstrap. Each replicate draws compounds and proteins independently with replacement; a pair
is weighted by (times its compound was drawn) x (times its protein was drawn). Pooled Spearman = weighted Pearson of the ranks of
the full OOF set (ranks are not recomputed inside a replicate: a standard approximation, stated here). Per-protein / per-compound
means resample the proteins / compounds only. 400 replicates, seed 0.
    python -P scripts/analyze_oof.py"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from scipy.stats import rankdata, spearmanr
from pcm.paths import DERIVED, TABLES

B = 400
FAMILY_SCHEMES = ("cold_family", "cold_both", "cold_both_strict")   # splits whose test proteins are whole identity families
MODELS = ["stack_nnls", "ecfp|esm35m", "additive_means"]


def wpearson(x, y, w):
    sw = w.sum()
    if sw <= 0:
        return np.nan
    mx, my = (w * x).sum() / sw, (w * y).sum() / sw
    c = (w * (x - mx) * (y - my)).sum(); v = (w * (x - mx) ** 2).sum() * (w * (y - my) ** 2).sum()
    return c / np.sqrt(v) if v > 0 else np.nan


def per_group_mean(g, y, p, min_n=10):
    """Mean over groups of Spearman(y, p) inside the group; groups with < min_n pairs or constant values are skipped."""
    vals = {}
    for k in np.unique(g):
        m = g == k
        if m.sum() >= min_n and np.ptp(y[m]) > 0 and np.ptp(p[m]) > 0:
            vals[k] = spearmanr(y[m], p[m])[0]
    return vals


def ci(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return (np.quantile(v, .025), np.quantile(v, .975)) if len(v) > 5 else (np.nan, np.nan)


def wf_stat(rfold, ry_f, R_f, w, models):
    """Within-fold Spearman: weighted Pearson of the within-fold ranks, folds combined by (weighted) pair count."""
    out = {m: 0.0 for m in models}; tot = 0.0
    for idx, ryf, Rf in zip(rfold, ry_f, R_f):
        sw = w[idx].sum()
        if sw <= 0:
            continue
        tot += sw
        for m in models:
            r = wpearson(ryf, Rf[m], w[idx])
            out[m] += sw * (r if np.isfinite(r) else 0.0)
    return {m: (v / tot if tot > 0 else np.nan) for m, v in out.items()}


def within_fold_groups(ent, fold, y, p, min_n=10):
    """Per (fold, entity) Spearman, entity = compound or protein. Returns (entity ids, values): the correct way to ask 'rank
    the proteins for THIS compound' when the pooled predictions come from differently-trained fold models."""
    ents, vals = [], []
    for f in np.unique(fold):
        mf = fold == f
        for k in np.unique(ent[mf]):
            m = mf & (ent == k)
            if m.sum() >= min_n and np.ptp(y[m]) > 0 and np.ptp(p[m]) > 0:
                ents.append(k); vals.append(spearmanr(y[m], p[m])[0])
    return np.array(ents), np.array(vals)


def cluster_mean_ci(ents, vals, seed=1):
    """Mean of the values and a bootstrap CI that resamples ENTITIES (a compound seen in several folds keeps its values together)."""
    if len(vals) == 0:
        return np.nan, np.nan, np.nan, 0
    u, inv = np.unique(ents, return_inverse=True)
    sm = np.bincount(inv, vals, len(u)); cn = np.bincount(inv, minlength=len(u)).astype(float)
    r = np.random.default_rng(seed); bm = []
    for _ in range(B):
        k = r.integers(0, len(u), len(u)); bm.append(sm[k].sum() / cn[k].sum())
    lo, hi = ci(bm) if len(u) > 1 else (np.nan, np.nan)
    return float(vals.mean()), lo, hi, int(len(u))


def davis_dedup():
    """Davis stores the wild-type sequence under every mutant name, so a (compound, mutant) pair can have an IDENTICAL twin
    (same compound, identical sequence) in the training folds of a random split. Score the random-split test pairs that have no twin."""
    from pcm import data
    f = DERIVED / "preds_davis.csv.gz"
    if not f.exists():
        return
    ds = data.load_davis(); sid = pd.factorize(ds.proteins.seq)[0]
    d = pd.read_csv(f); d = d[d.scheme == "random"]
    out = []
    for m, g in d.groupby("model"):
        key = g.cmp.values.astype(np.int64) * 100000 + sid[g.prot.values]
        folds_of = pd.Series(g.fold.values).groupby(key).nunique()
        dup = folds_of.reindex(key).values > 1          # the same (compound, sequence) is also a test pair of another fold = in this fold's training set
        out.append(dict(model=m, n=len(g), twin_frac=float(dup.mean()), spearman_all=float(spearmanr(g.y, g.pred)[0]),
                        spearman_no_twin=float(spearmanr(g.y[~dup], g.pred[~dup])[0]), n_no_twin=int((~dup).sum())))
    pd.DataFrame(out).to_csv(TABLES / "oof_davis_random_dedup.csv", index=False)


def main():
    rows, prow = [], []
    for f in sorted(DERIVED.glob("preds_*.csv.gz")):
        d = pd.read_csv(f)
        for sch, ds_ in d.groupby("scheme"):
            W = ds_.pivot_table(index=["cmp", "prot", "fold"], columns="model", values="pred").dropna(subset=[m for m in MODELS if m in set(ds_.model)]).reset_index()
            y = ds_.drop_duplicates(["cmp", "prot", "fold"]).set_index(["cmp", "prot", "fold"]).y.reindex(pd.MultiIndex.from_frame(W[["cmp", "prot", "fold"]])).values
            models = [m for m in MODELS if m in W]
            cm, pm = W.cmp.values, W.prot.values
            uc, up = np.unique(cm), np.unique(pm)
            ic, ip = np.searchsorted(uc, cm), np.searchsorted(up, pm)
            ry = rankdata(y); R = {m: rankdata(W[m].values) for m in models}
            fo = W.fold.values
            rfold = [np.where(fo == f)[0] for f in np.unique(fo)]
            ry_f = [rankdata(y[ix]) for ix in rfold]; R_f = [{m: rankdata(W[m].values[ix]) for m in models} for ix in rfold]
            ones = np.ones(len(y))
            wf_pt = wf_stat(rfold, ry_f, R_f, ones, models)
            wf_unw = {m: float(np.mean([spearmanr(y[ix], W[m].values[ix])[0] for ix in rfold])) for m in models}
            rng = np.random.default_rng(0)
            boots = {m: [] for m in models}; wboots = {m: [] for m in models}; diffs = {}
            for _ in range(B):
                wc = np.bincount(rng.integers(0, len(uc), len(uc)), minlength=len(uc)); wp = np.bincount(rng.integers(0, len(up), len(up)), minlength=len(up))
                w = (wc[ic] * wp[ip]).astype(float)
                for m in models:
                    boots[m].append(wpearson(ry, R[m], w))
                for m, v in wf_stat(rfold, ry_f, R_f, w, models).items():
                    wboots[m].append(v)
            # family-level bootstrap: whole identity families are resampled, because proteins inside a family are not independent draws
            fb, fwb = None, None
            fam_f = TABLES / f"family_clusters_{ds_.dataset.iloc[0]}.csv"
            if sch in FAMILY_SCHEMES and fam_f.exists():
                fam = pd.read_csv(fam_f).family.values[pm]
                uf = np.unique(fam); inf_ = np.searchsorted(uf, fam)
                rngf = np.random.default_rng(5); fb = {m: [] for m in models}; fwb = {m: [] for m in models}
                for _ in range(B):
                    wc = np.bincount(rngf.integers(0, len(uc), len(uc)), minlength=len(uc)); wq = np.bincount(rngf.integers(0, len(uf), len(uf)), minlength=len(uf))
                    w = (wc[ic] * wq[inf_]).astype(float)
                    for m in models:
                        fb[m].append(wpearson(ry, R[m], w))
                    for m, v in wf_stat(rfold, ry_f, R_f, w, models).items():
                        fwb[m].append(v)
            for m in models:
                a = float(spearmanr(y, W[m].values)[0]); lo, hi = ci(boots[m])
                pp = per_group_mean(pm, y, W[m].values); pc = per_group_mean(cm, y, W[m].values)
                def gci(vals):
                    v = np.array(list(vals.values())); r = np.random.default_rng(1)
                    bm = [v[r.integers(0, len(v), len(v))].mean() for _ in range(B)] if len(v) > 1 else []
                    return (v.mean() if len(v) else np.nan,) + (ci(bm) if len(v) > 1 else (np.nan, np.nan))
                if m == "additive_means":
                    # by construction it has NO information on a held-out axis; pooling folds with different fitted offsets then makes artefacts
                    # (leave-one-out means anti-correlate with the truth), so only the meaningful cells are kept
                    if sch.startswith("cold_both"):
                        a, lo, hi = np.nan, np.nan, np.nan
                    if sch not in ("random", "cold_protein", "cold_family"):
                        pp = {}
                    if sch not in ("random", "cold_compound", "cold_compound_sim"):
                        pc = {}
                (pm_, pl, ph), (cm_, cl, ch) = gci(pp), gci(pc)
                wf, wlo, whi = wf_pt[m], *ci(wboots[m])
                fam_lo = fam_hi = fam_wlo = fam_whi = np.nan
                if fb is not None:
                    fam_lo, fam_hi = ci(fb[m]); fam_wlo, fam_whi = ci(fwb[m])
                # per-group Spearman computed INSIDE each fold (pooling a compound's pairs across folds mixes differently-trained models)
                ep, vp = within_fold_groups(pm, fo, y, W[m].values); ec, vc = within_fold_groups(cm, fo, y, W[m].values)
                if m == "additive_means":
                    if sch.startswith("cold_both"):
                        wf = wlo = whi = wf_unw[m] = fam_wlo = fam_whi = np.nan
                    if sch not in ("random", "cold_protein", "cold_family"):
                        ep, vp = np.array([]), np.array([])
                    if sch not in ("random", "cold_compound", "cold_compound_sim"):
                        ec, vc = np.array([]), np.array([])
                wpm, wpl, wph, wpn = cluster_mean_ci(ep, vp); wcm, wcl, wch, wcn = cluster_mean_ci(ec, vc)
                rows.append(dict(dataset=ds_.dataset.iloc[0], scheme=sch, model=m, n_pairs=len(y), n_prot=len(up), n_cmp=len(uc),
                                 spearman_pooled_oof=a, lo=lo, hi=hi, per_protein_spearman=pm_, pp_lo=pl, pp_hi=ph, n_prot_scored=len(pp),
                                 per_compound_spearman=cm_, pc_lo=cl, pc_hi=ch, n_cmp_scored=len(pc),
                                 spearman_within_fold=wf, wf_lo=wlo, wf_hi=whi, spearman_within_fold_mean=wf_unw[m], n_folds=len(rfold),
                                 fam_lo=fam_lo, fam_hi=fam_hi, wf_fam_lo=fam_wlo, wf_fam_hi=fam_whi,
                                 pc_wf=wcm, pc_wf_lo=wcl, pc_wf_hi=wch, n_cmp_wf=wcn, pp_wf=wpm, pp_wf_lo=wpl, pp_wf_hi=wph, n_prot_wf=wpn))
            # paired contrasts, same replicate weights re-drawn with the same seed so they are comparable
            pairs = [("stack_nnls", "ecfp|esm35m"), ("stack_nnls", "additive_means"), ("ecfp|esm35m", "additive_means")]
            dd = {p: [] for p in pairs if p[0] in models and p[1] in models}
            for b in range(B):
                for p in dd:
                    dd[p].append(boots[p[0]][b] - boots[p[1]][b])
            for (a_, b_), v in dd.items():
                if "additive_means" in (a_, b_) and sch.startswith("cold_both"):
                    continue                      # additive means is a constant per fold at cold-both: no contrast to report
                lo, hi = ci(v)
                prow.append(dict(dataset=ds_.dataset.iloc[0], scheme=sch, a=a_, b=b_, diff_pooled=float(spearmanr(y, W[a_].values)[0] - spearmanr(y, W[b_].values)[0]), lo=lo, hi=hi))
            print(ds_.dataset.iloc[0], sch, "done", flush=True)
    pd.DataFrame(rows).to_csv(TABLES / "oof_summary.csv", index=False)
    davis_dedup()
    pd.DataFrame(prow).to_csv(TABLES / "oof_paired.csv", index=False)


if __name__ == "__main__":
    main()
