"""Turn raw per-fold results into the tables and figures the docs/dashboard quote. Everything printed here is computed, none typed."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr
from pcm import metrics
from pcm.paths import TABLES, FIGS, DERIVED

SCHEMES = ["random", "cold_compound", "cold_compound_sim", "cold_protein", "cold_family", "cold_both", "cold_both_strict"]


def summarize():
    out = []
    for f in sorted(TABLES.glob("bench_*.csv")):
        d = pd.read_csv(f)
        for (ds, sch, m), g in d.groupby(["dataset", "scheme", "model"]):
            row = dict(dataset=ds, scheme=sch, model=m, n_units=len(g), n_test_mean=g.n.mean())
            for k in ("rmse", "spearman", "pearson", "auroc", "spearman_uncensored"):
                if k in g:
                    # unweighted mean over folds + a FOLD-level bootstrap interval (folds share training data and are not exchangeable
                    # when fold sizes differ: treat as exploratory; the headline intervals are the cluster bootstrap in analyze_oof.py)
                    mm, lo, hi = metrics.boot_ci(g[k].values)
                    row.update({k: mm, k + "_lo": lo, k + "_hi": hi})
                    ok = g[k].notna().values
                    row[k + "_pairweighted"] = float(np.average(g[k].values[ok], weights=g.n.values[ok])) if ok.any() else np.nan
            out.append(row)
    s = pd.DataFrame(out); s.to_csv(TABLES / "summary.csv", index=False); return s


def paired(metric="spearman"):
    rows = []
    for f in sorted(TABLES.glob("bench_*.csv")):
        d = pd.read_csv(f)
        pv = d.pivot_table(index=["dataset", "scheme", "rep", "fold"], columns="model", values=metric)
        comps = [("stack_nnls", "ecfp|esm35m"), ("stack_nnls", "stack_mean"), ("stack_nnls", "additive_means"), ("ecfp|esm35m", "additive_means"),
                 ("ecfp|esm35m", "ecfp|aac"), ("ecfp|esm150m", "ecfp|esm8m"), ("ecfp|esm35m", "ecfp|esm8m"), ("ecfp|esm150m", "ecfp|esm35m"),
                 ("rdkit|esm35m", "ecfp|esm35m"), ("smiles|esm35m", "ecfp|esm35m"), ("graph|esm35m", "ecfp|esm35m"), ("ecfp|esm35m", "ecfp|none"),
                 ("ecfp|esm35m", "none|esm35m")]
        for (ds, sch), g in pv.groupby(level=[0, 1]):
            for a, b in comps:
                if a in g and b in g and g[a].notna().any() and g[b].notna().any():
                    m, lo, hi = metrics.paired_boot(g[a].values, g[b].values)
                    rows.append(dict(dataset=ds, scheme=sch, a=a, b=b, metric=metric, diff=m, lo=lo, hi=hi, n_units=len(g)))
    p = pd.DataFrame(rows); p.to_csv(TABLES / "paired.csv", index=False); return p


def fig_splits(s):
    for ds in s.dataset.unique():
        d = s[s.dataset == ds]
        models_ = [m for m in ("additive_means", "ecfp|aac", "ecfp|esm35m", "stack_nnls") if m in set(d.model)]
        fig, ax = plt.subplots(figsize=(7, 3.6)); w = 0.8 / len(models_)
        for i, m in enumerate(models_):
            x = [SCHEMES.index(c) + i * w for c in d[d.model == m].scheme]
            r = d[d.model == m]
            ax.bar(x, r.spearman, w, yerr=[r.spearman - r.spearman_lo, r.spearman_hi - r.spearman], label=m, capsize=2)
        ax.set_xticks(np.arange(len(SCHEMES)) + 0.4 - w / 2); ax.set_xticklabels(SCHEMES, rotation=15)
        ax.set_ylabel("Spearman rho (95% CI)"); ax.set_title(f"{ds}: rank accuracy by split regime"); ax.legend(fontsize=7); ax.axhline(0, c="k", lw=.5)
        fig.tight_layout(); fig.savefig(FIGS / f"splits_{ds}.png", dpi=130); plt.close(fig)


def scan_analysis(model="esm35m"):
    f = TABLES / f"alascan_residues_{model}.csv.gz"
    if not f.exists():
        return None
    d = pd.read_csv(f); d = d[~d.is_ala].copy()
    # residue-type prior, leave-one-kinase-out: fraction of annotated residues of that type in OTHER kinases
    fam_of = d.groupby("kinase").family.first() if "family" in d else None
    def others(k):   # every scanned kinase that is NOT k and NOT a sequence-identity relative of k (SRC<->LCK, CDK2<->..., EGFR<->ERBB2)
        return d[d.family != fam_of[k]] if fam_of is not None else d[d.kinase != k]
    for k in d.kinase.unique():
        o = others(k); pr = o.groupby("aa").label.mean()
        d.loc[d.kinase == k, "prior"] = d.loc[d.kinase == k, "aa"].map(pr).fillna(o.label.mean())
    scores = ["d_emb", "d_aff", "llr", "prior"]
    # type-adjusted: subtract the mean score of that residue type computed on OTHER kinases (removes 'big residues move more')
    for sc in ("d_emb", "d_aff", "llr"):
        adj = np.zeros(len(d))
        for k in d.kinase.unique():
            o = others(k); mu = o.groupby("aa")[sc].mean()
            m = d.kinase == k; adj[m.values] = d.loc[m, sc].values - d.loc[m, "aa"].map(mu).fillna(o[sc].mean()).values
        d[sc + "_adj"] = adj
    allsc = scores + [s + "_adj" for s in ("d_emb", "d_aff", "llr")]
    rows = []
    rng = np.random.default_rng(0)
    for k, g in d.groupby("kinase"):
        if g.label.nunique() < 2:
            continue
        r = dict(kinase=k, n_res=len(g), n_pos=int(g.label.sum()))
        for sc in allsc:
            r[sc] = roc_auc_score(g.label, g[sc].fillna(g[sc].median()))
        rows.append(r)
    t = pd.DataFrame(rows); t.to_csv(TABLES / f"alascan_auroc_{model}.csv", index=False)
    summ = []
    for sc in allsc:
        m, lo, hi = metrics.boot_ci(t[sc].values)
        # permutation null: shuffle labels within each kinase, recompute the mean AUROC across kinases
        null = []
        for _ in range(500):
            v = []
            for k, g in d.groupby("kinase"):
                if g.label.nunique() < 2:
                    continue
                v.append(roc_auc_score(rng.permutation(g.label.values), g[sc].fillna(g[sc].median())))
            null.append(np.mean(v))
        p = float((np.sum(np.array(null) >= m) + 1) / (len(null) + 1))
        summ.append(dict(score=sc, mean_auroc=m, lo=lo, hi=hi, n_kinases=len(t), perm_p=p, kinases_above_half=int((t[sc] > .5).sum())))
    pd.DataFrame(summ).to_csv(TABLES / f"alascan_summary_{model}.csv", index=False)
    # paired per-kinase differences (same kinases, same residues): the claim "LLR adds a little over the residue-type prior" needs THIS, not two overlapping intervals
    from scipy.stats import wilcoxon
    prow = []
    for a_, b_ in (("llr", "prior"), ("llr_adj", "prior"), ("llr_adj", "llr"), ("d_emb", "prior")):
        dd = (t[a_] - t[b_]).values; m_, lo_, hi_ = metrics.boot_ci(dd)
        prow.append(dict(a=a_, b=b_, mean_diff=m_, lo=lo_, hi=hi_, kinases_a_better=int((dd > 0).sum()), n_kinases=len(dd),
                         wilcoxon_p=float(wilcoxon(dd).pvalue) if np.any(dd != 0) else np.nan))
    pd.DataFrame(prow).to_csv(TABLES / f"alascan_paired_{model}.csv", index=False)
    return t, pd.DataFrame(summ), d


def mutant_analysis(model="esm35m"):
    f = DERIVED / f"mutant_validation_{model}.csv"
    if not f.exists():
        return None
    d = pd.read_csv(f); u = d[~d.any_censored]
    out = []
    def row(name, g):
        if len(g) > 10 and g.pred_delta.std() > 0 and g.exp_delta.std() > 0:
            out.append(dict(subset=name, n=len(g), spearman=spearmanr(g.pred_delta, g.exp_delta)[0],
                            abs_spearman=spearmanr(g.pred_delta.abs(), g.exp_delta.abs())[0]))
    row("all pairs where neither side is at the ceiling", u)
    for gname, g in u.groupby("gene"):
        row(f"gene {gname}", g)
    # per mutant: does mean |predicted shift| rank mutants like mean |experimental shift|? (>=5 usable compounds)
    pm = u.groupby(["gene", "mutant"]).agg(p=("pred_delta", lambda x: x.abs().mean()), e=("exp_delta", lambda x: x.abs().mean()), n=("cmp", "size")).reset_index().set_index("mutant")
    pm = pm[pm.n >= 5]
    if len(pm) > 5:
        r0 = spearmanr(pm.p, pm.e)[0]
        out.append(dict(subset="per-mutant mean |shift| (mutants with >=5 usable compounds)", n=len(pm), spearman=r0, abs_spearman=np.nan))
        # permutation test that respects genes: shuffle the measured |shift| only among mutants of the same gene (one-sided, 5000 shuffles)
        rng = np.random.default_rng(0); null = []
        for _ in range(5000):
            e = pm.e.copy()
            for g_, ix in pm.groupby("gene").groups.items():
                e.loc[ix] = rng.permutation(pm.e.loc[ix].values)
            null.append(spearmanr(pm.p, e)[0])
        out.append(dict(subset="per-mutant mean |shift|: within-gene permutation p (one-sided; genes with >= 2 mutants carry the information)", n=len(pm), spearman=float((np.array(null) >= r0).mean()), abs_spearman=np.nan))
    # per compound within mutant: is the sign right? (only where |exp| > 0.5)
    big = u[u.exp_delta.abs() > 0.5]
    if len(big):
        out.append(dict(subset="sign agreement where |measured shift| > 0.5 pKd", n=len(big), spearman=float((np.sign(big.pred_delta) == np.sign(big.exp_delta)).mean()), abs_spearman=np.nan))
    r = pd.DataFrame(out); r.to_csv(TABLES / f"mutant_summary_{model}.csv", index=False); return r, pm


def fig_scan(t, summ, d, model="esm35m"):
    fig, ax = plt.subplots(figsize=(6.5, 3.4)); s = summ.set_index("score")
    order = ["d_emb", "d_aff", "llr", "prior", "d_emb_adj", "d_aff_adj", "llr_adj"]
    ax.bar(range(len(order)), [s.loc[o, "mean_auroc"] for o in order], yerr=[[s.loc[o, "mean_auroc"] - s.loc[o, "lo"] for o in order], [s.loc[o, "hi"] - s.loc[o, "mean_auroc"] for o in order]], capsize=3)
    ax.axhline(.5, c="r", ls="--", lw=1); ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=30, fontsize=8)
    ax.set_ylabel("AUROC for annotated ATP-site / active-site residues"); ax.set_title(f"alanine scan ({model}): mean over {int(s.n_kinases.iloc[0])} kinases, 95% CI")
    fig.tight_layout(); fig.savefig(FIGS / "alascan_auroc.png", dpi=130); plt.close(fig)
    k = t.sort_values("d_aff", ascending=False).kinase.iloc[0]; g = d[d.kinase == k]
    fig, ax = plt.subplots(2, 1, figsize=(7.5, 3.8), sharex=True)
    for a, sc in zip(ax, ("d_emb", "d_aff")):
        a.plot(g.pos, g[sc], lw=.8); a.scatter(g.pos[g.label], g[sc][g.label], c="r", s=14, zorder=3); a.set_ylabel(sc, fontsize=8)
    ax[0].set_title(f"{k}: score per residue; red = UniProt-annotated ATP/active-site residue"); ax[1].set_xlabel("residue position in construct")
    fig.tight_layout(); fig.savefig(FIGS / "alascan_track.png", dpi=130); plt.close(fig)


def fig_mutants(model="esm35m"):
    f = DERIVED / f"mutant_validation_{model}.csv"
    if not f.exists():
        return
    d = pd.read_csv(f); u = d[~d.any_censored]
    fig, ax = plt.subplots(figsize=(4.4, 4)); ax.scatter(u.exp_delta, u.pred_delta, s=5, alpha=.3)
    ax.set_xlabel("measured change in pKd (mutant - wild type)"); ax.set_ylabel("predicted change"); ax.axhline(0, c="k", lw=.5); ax.axvline(0, c="k", lw=.5)
    ax.set_title("Davis point mutants, model trained without the gene and its relatives", fontsize=9); fig.tight_layout(); fig.savefig(FIGS / "mutants.png", dpi=130); plt.close(fig)


if __name__ == "__main__":
    s = summarize(); paired("spearman"); fig_splits(s)
    pd.set_option("display.width", 200)
    print(s[s.model.isin(["global_mean", "additive_means", "ecfp|esm35m", "stack_nnls"])][["dataset", "scheme", "model", "spearman", "spearman_lo", "spearman_hi", "rmse"]].round(3).to_string())
    r = scan_analysis()
    if r:
        t, summ, d = r; print(summ.round(3).to_string()); fig_scan(t, summ, d)
    m = mutant_analysis()
    if m:
        print(m[0].round(3).to_string()); fig_mutants()
