"""Print the markdown tables quoted in README / FINDINGS from the result files (nothing typed by hand).
    python -P scripts/headline_tables.py > results/headline_tables.md"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from pcm.paths import TABLES

SCH = ["random", "cold_compound", "cold_compound_sim", "cold_protein", "cold_family", "cold_both", "cold_both_strict"]
O = pd.read_csv(TABLES / "oof_summary.csv"); S = pd.read_csv(TABLES / "summary.csv"); Dg = pd.read_csv(TABLES / "split_diagnostics.csv")


def cell(ds, sch, m, a, lo=None, hi=None):
    r = O[(O.dataset == ds) & (O.scheme == sch) & (O.model == m)]
    if r.empty or pd.isna(r.iloc[0][a]):
        return "n/a"
    r = r.iloc[0]
    n_ok = {"per_compound_spearman": r.n_cmp_scored, "per_protein_spearman": r.n_prot_scored}.get(a, 99)
    if n_ok < 10:
        return f"n/a (only {int(n_ok)} groups with >= 10 test pairs)"
    return f"{r[a]:.3f}" + (f" [{r[lo]:.2f}, {r[hi]:.2f}]" if lo else "")


def table(title, a, lo, hi, m="stack_nnls"):
    print(f"\n### {title}\n\n| Dataset | " + " | ".join(SCH) + " |\n|---|" + "---|" * len(SCH))
    for ds in ["davis", "kiba", "chembl", "bindingdb"]:
        print(f"| {ds} | " + " | ".join(cell(ds, s, m, a, lo, hi) for s in SCH) + " |")


table("Pooled out-of-fold Spearman, stacked model [95% cluster-bootstrap CI]", "spearman_pooled_oof", "lo", "hi")
table("Mean per-compound Spearman (within each compound: rank the proteins), stacked model [CI]", "per_compound_spearman", "pc_lo", "pc_hi")
table("Mean per-protein Spearman (within each protein: rank the compounds), stacked model [CI]", "per_protein_spearman", "pp_lo", "pp_hi")
table("Pooled OOF Spearman, additive-means baseline (no chemistry, no sequence)", "spearman_pooled_oof", "lo", "hi", "additive_means")
print("\n### Fold-level means (older summary.csv): unweighted vs pair-weighted, stacked model\n\n| Dataset | scheme | unweighted mean | pair-weighted mean | n folds | smallest / largest test fold |\n|---|---|---|---|---|---|")
for ds in ["davis", "kiba", "chembl", "bindingdb"]:
    for s in SCH:
        r = S[(S.dataset == ds) & (S.scheme == s) & (S.model == "stack_nnls")]
        d = Dg[(Dg.dataset == ds) & (Dg.scheme == s)]
        if len(r):
            r = r.iloc[0]; print(f"| {ds} | {s} | {r.spearman:.3f} | {r.spearman_pairweighted:.3f} | {int(r.n_units)} | {int(d.n_test.min())} / {int(d.n_test.max())} |")
print("\n### How cold is each split? (mean over folds and repeats)\n\n| Dataset | scheme | median nearest-training Tanimoto | share of test compounds with a >= 0.7 neighbour | median nearest-training protein identity | share of test proteins with a >= 40% identical relative | highest identity |\n|---|---|---|---|---|---|---|")
g = Dg.groupby(["dataset", "scheme"]).agg(t=("tani_median", "mean"), t7=("tani_frac_ge_0p7", "mean"), i=("ident_median", "mean"), i4=("ident_frac_ge_0p4", "mean"), im=("ident_max", "max")).reset_index()
for ds in ["davis", "kiba", "chembl", "bindingdb"]:
    for s in SCH:
        r = g[(g.dataset == ds) & (g.scheme == s)]
        if len(r):
            r = r.iloc[0]; print(f"| {ds} | {s} | {r.t:.2f} | {r.t7:.2f} | {r.i:.2f} | {r.i4:.2f} | {r.im:.3f} |")
P = pd.read_csv(TABLES / "oof_paired.csv")
print("\n### Paired contrasts on pooled OOF Spearman (cluster bootstrap)\n\n| Dataset | scheme | a minus b | difference [95% CI] |\n|---|---|---|---|")
for _, r in P.iterrows():
    print(f"| {r.dataset} | {r.scheme} | {r.a} - {r.b} | {r.diff_pooled:+.3f} [{r.lo:+.3f}, {r.hi:+.3f}] |")
dd = TABLES / "oof_davis_random_dedup.csv"
if dd.exists():
    print("\n### Davis random split with and without identical twins\n"); print("```\n" + pd.read_csv(dd).round(3).to_string(index=False) + "\n```")
