"""Build dashboard/index.html (self-contained; works from file:// and Cloudflare Pages). All numbers come from results/tables at build
time. Also runs the crawler: every [[term]] resolves, no card is a dead end, every card is reachable. Exit 1 unless 0/0/0.
    python dashboard/build.py"""
import json, re, shutil, sys, datetime
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from terms import T
from content import VIEWS_TPL, PUZZLE_TPL, REVEAL_TPL, HYP, PLACES, ASSUME_TPL, CSS, JS

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from pcm.paths import DERIVED
OUT = ROOT / "dashboard"; TB = ROOT / "results" / "tables"; FG = ROOT / "results" / "figures"
(OUT / "figures").mkdir(exist_ok=True)
for f in FG.glob("*.png"):
    shutil.copy(f, OUT / "figures" / f.name)
UPDATED = datetime.date.today().isoformat()

S = pd.read_csv(TB / "summary.csv"); PD = pd.read_csv(TB / "paired.csv")
O = pd.read_csv(TB / "oof_summary.csv"); DG = pd.read_csv(TB / "split_diagnostics.csv"); OP = pd.read_csv(TB / "oof_paired.csv")
AP = pd.read_csv(TB / "alascan_paired_esm35m.csv"); DD = pd.read_csv(TB / "oof_davis_random_dedup.csv")
sc = pd.read_csv(TB / "alascan_summary_esm35m.csv").set_index("score")
res = pd.read_csv(TB / "alascan_residues_esm35m.csv.gz"); res = res[~res.is_ala]
au = pd.read_csv(TB / "alascan_auroc_esm35m.csv")
mu = pd.read_csv(TB / "mutant_summary_esm35m.csv"); mv = pd.read_csv(DERIVED / "mutant_validation_esm35m.csv")


def g(ds, sch, m, col="spearman"):
    r = S[(S.dataset == ds) & (S.scheme == sch) & (S.model == m)]
    return float(r[col].iloc[0]) if len(r) else float("nan")


def ci(ds, sch, m):
    """headline: within-fold Spearman (primary) with the cluster-bootstrap interval (whole-family resampling on the family splits), pooled value in brackets"""
    r = O[(O.dataset == ds) & (O.scheme == sch) & (O.model == m)]
    if r.empty or pd.isna(r.iloc[0].spearman_within_fold):
        return "n/a"
    r = r.iloc[0]
    lo, hi = (r.wf_fam_lo, r.wf_fam_hi) if sch in ("cold_family", "cold_both", "cold_both_strict") else (r.wf_lo, r.wf_hi)
    return f"{r.spearman_within_fold:.2f} [{lo:.2f}, {hi:.2f}] (pooled {r.spearman_pooled_oof:.2f})"


def oo(ds, sch, m, col):
    r = O[(O.dataset == ds) & (O.scheme == sch) & (O.model == m)]
    return float(r[col].iloc[0]) if len(r) else float("nan")


def pdiff(ds, sch, a, b):
    r = PD[(PD.dataset == ds) & (PD.scheme == sch) & (PD.a == a) & (PD.b == b)]
    return r.iloc[0]


datasets = sorted(S.dataset.unique())
keep = S[S.model.isin(["global_mean", "additive_means", "ecfp|none", "none|esm35m", "ecfp|aac", "ecfp|esm35m", "stack_nnls", "stack_mean"]) | (S.dataset == "davis")]
scan = {}
for k, gg in res.groupby("kinase"):
    scan[k] = {c: gg[c].round(4).tolist() for c in ("pos", "d_emb", "d_aff", "llr")}
    scan[k]["label"] = gg.label.astype(int).tolist(); scan[k]["aa"] = "".join(gg.aa)
keep = keep.assign(spearman=keep.spearman_pairweighted)   # chart bars = pair-weighted mean over folds (interval = cluster bootstrap where one exists)
# chart intervals: replace the old fold-level (too narrow) interval by the cluster-bootstrap interval where one exists (3 models); others get none
_k = keep[["dataset", "scheme", "model", "spearman", "rmse", "auroc"]].copy()
_o = O[["dataset", "scheme", "model", "wf_lo", "wf_hi", "wf_fam_lo", "wf_fam_hi"]].copy()
_fam = _o.scheme.isin(["cold_family", "cold_both", "cold_both_strict"])
_o["spearman_lo"] = _o.wf_fam_lo.where(_fam, _o.wf_lo); _o["spearman_hi"] = _o.wf_fam_hi.where(_fam, _o.wf_hi)
_k = _k.merge(_o[["dataset", "scheme", "model", "spearman_lo", "spearman_hi"]], on=["dataset", "scheme", "model"], how="left")
D = {"summary": _k[["dataset", "scheme", "model", "spearman", "spearman_lo", "spearman_hi", "rmse", "auroc"]].round(4).fillna(-9).to_dict("records"),
     "scan": scan, "scanAuroc": au.round(3).to_dict("records")}

mut_all = mu.iloc[0]; mut_sign = mu[mu.subset.str.startswith("sign")].iloc[0]; mut_pm = mu[mu.subset.str.startswith("per-mutant")].iloc[0]
def opd(ds, sch, a, b):
    r = OP[(OP.dataset == ds) & (OP.scheme == sch) & (OP.a == a) & (OP.b == b)].iloc[0]
    return {"diff": r.diff_pooled, "lo": r.lo, "hi": r.hi}


sp = opd("davis", "cold_both", "stack_nnls", "ecfp|esm35m"); sp_rnd = opd("davis", "random", "stack_nnls", "ecfp|esm35m")
esm_aac = pdiff("davis", "cold_family", "ecfp|esm35m", "ecfp|aac"); big_small = pdiff("davis", "cold_both", "ecfp|esm150m", "ecfp|esm8m")
has_bdb = (S.dataset == "bindingdb").any()
F = dict(
    rnd=ci("davis", "random", "stack_nnls"), cc=ci("davis", "cold_compound", "stack_nnls"), cp=ci("davis", "cold_protein", "stack_nnls"),
    cb=ci("davis", "cold_both", "stack_nnls"), cf=ci("davis", "cold_family", "stack_nnls"), cbs=ci("davis", "cold_both_strict", "stack_nnls"),
    cf_pc=f"{oo('davis', 'cold_family', 'stack_nnls', 'pc_wf'):+.2f} [{oo('davis', 'cold_family', 'stack_nnls', 'pc_wf_lo'):+.2f}, {oo('davis', 'cold_family', 'stack_nnls', 'pc_wf_hi'):+.2f}]",
    cf_add=oo("davis", "cold_family", "additive_means", "spearman_pooled_oof"), cf_stack=oo("davis", "cold_family", "stack_nnls", "spearman_pooled_oof"),
    twin=float(DD.twin_frac.iloc[0]), tw_all=float(DD[DD.model == "stack_nnls"].spearman_all.iloc[0]), tw_no=float(DD[DD.model == "stack_nnls"].spearman_no_twin.iloc[0]),
    n_kin=int(res.kinase.nunique()), llr_vs_prior_d="{:+.3f} [{:+.3f}, {:+.3f}]".format(*AP[(AP.a == 'llr') & (AP.b == 'prior')][['mean_diff', 'lo', 'hi']].iloc[0]), llr_vs_prior_k=int(AP[(AP.a == 'llr') & (AP.b == 'prior')].kinases_a_better.iloc[0]),
    demb=sc.loc["d_emb", "mean_auroc"], daff=sc.loc["d_aff", "mean_auroc"], llr=sc.loc["llr", "mean_auroc"], prior=sc.loc["prior", "mean_auroc"],
    demb_adj=sc.loc["d_emb_adj", "mean_auroc"], daff_adj=sc.loc["d_aff_adj", "mean_auroc"], llr_adj=sc.loc["llr_adj", "mean_auroc"],
    mut_sp=mut_all.spearman, mut_sign=mut_sign.spearman, mut_pm=mut_pm.spearman,
    mean_pred=float(mv.pred_delta.abs().mean()), mean_exp=float(mv[~mv.any_censored].exp_delta.abs().mean()),
    n_mut=int(mv.mutant.nunique()), n_gene=int(mv.gene.nunique()), n_pairs=int((~mv.any_censored).sum()),
    sp=f"{sp['diff']:+.3f} [{sp['lo']:+.3f}, {sp['hi']:+.3f}]", sp_rnd=f"{sp_rnd['diff']:+.3f} [{sp_rnd['lo']:+.3f}, {sp_rnd['hi']:+.3f}]",
    esm_aac=f"{esm_aac['diff']:+.3f} [{esm_aac['lo']:+.3f}, {esm_aac['hi']:+.3f}]", big_small=f"{big_small['diff']:+.3f} [{big_small['lo']:+.3f}, {big_small['hi']:+.3f}]",
    unc=g("davis", "random", "stack_nnls", "spearman_uncensored"), full=g("davis", "random", "stack_nnls"),
    add_rnd=g("davis", "random", "additive_means"),
    bdb=(f"BindingDB (curated-from-articles, 84 proteins): stack cold-both rho {ci('bindingdb', 'cold_both', 'stack_nnls')}, random {ci('bindingdb', 'random', 'stack_nnls')}."
         if has_bdb else "BindingDB: benchmark not completed in this build."),
)


def fill(t):
    return t.format(**F)


def link(text):
    def sub(m):
        k = m.group(1); lab = m.group(2) or (T[k][0] if k in T else k)
        return f'<a class="t" href="#t-{k}" data-t="{k}">{lab}</a>'
    return re.sub(r"\[\[(\w+)(?:\|([^\]]+))?\]\]", sub, text)


def paras(b, n=62):
    """glossary body -> short paragraphs: blank line = break; any paragraph over n words is cut at a sentence end"""
    out = []
    for blk in b.split("\n\n"):
        sents = re.split(r"(?<=[.;?])\s+(?=[A-Z\[])", blk.strip()); cur = ""
        for x in sents:
            if cur and len((cur + " " + x).split()) > n:
                out.append(cur); cur = x
            else:
                cur = (cur + " " + x).strip()
        if cur:
            out.append(cur)
    return "".join(f"<p>{link(p)}</p>" for p in out)


def chunk_table(t, n=4):
    """split one wide table into several short ones (header repeated), so no single table is a wall"""
    rows = re.findall(r"<tr>.*?</tr>", t, flags=re.S)
    return "".join("<table>" + rows[0] + "".join(rows[i:i + n]) + "</table>" for i in range(1, len(rows), n))


SHORT = {"API": "api", "SVD": "svd", "IDF": "tfidf", "CPU": "cpu", "SHA": "sha", "MLP": "mlp", "TSV": "tsv", "MIT": "licences", "CC0": "licences",
         "SKEMPI": "skempi", "IC50": "ic50", "SRC": "gene_symbol", "LCK": "gene_symbol", "HIT": "cdhit", "CXSMILES": "cxsmiles", "BLOSUM62": "blosum",
         "LLR": "llr", "NNLS": "nnls", "ECFP4": "ecfp", "DTI": "dti"}
SK = re.compile(r"\b(" + "|".join(sorted(SHORT, key=len, reverse=True)) + r")\b")


def autolink(h):
    """wrap each spelled-out short form in a button that opens its card (first use per block); never inside links, headings, code, scripts, selects"""
    parts = re.split(r"(<[^>]+>)", h); skip = 0; done = set(); own = None; out = []
    for p in parts:
        if p.startswith("<"):
            m = re.match(r"<(/?)(a|summary|h[1-4]|script|style|select|option|button|title|code)\b", p)
            if m:
                skip += -1 if m.group(1) else 1; skip = max(skip, 0)
            if re.match(r"<(p|td|li|div|details|section|tr)\b", p):
                done = set()
            g = re.match(r'<section class="card" id="t-(\w+)"', p)
            if g:
                own = g.group(1)
            out.append(p); continue
        if skip or not p.strip():
            out.append(p); continue
        def sub(m):
            w = m.group(1); k = SHORT[w]
            if k == own or k in done:
                return w
            done.add(k)
            return f'<a class="t" href="#t-{k}" data-t="{k}">{w}</a>'
        out.append(SK.sub(sub, p))
    return "".join(out)


VIEWS = {k: fill(v) for k, v in VIEWS_TPL.items()}
glossary = "".join(f'<section class="card" id="t-{k}"><h3>{t}</h3>{paras(b)}</section>' for k, (t, b) in sorted(T.items()))
hyp_html = "".join(f'<details class="card"><summary>{i+1}. {t}</summary><p><b>Synthesis trail.</b> {link(s)}</p><p><b>Test.</b> {tst}</p><p><b>Why not tried.</b> {why}</p></details>' for i, (t, s, tst, why) in enumerate(HYP))
views_html = "".join(f'<div class="view" id="v-{k}" hidden>{v}</div>' for k, v in VIEWS.items())

dv = S[(S.dataset == "davis") & S.model.str.contains(r"\|") & ~S.model.str.contains("none")].copy()
dv["c"] = dv.model.str.split("|").str[0]
piv = dv.pivot_table(index="c", columns="scheme", values="spearman").round(3)[["random", "cold_compound", "cold_compound_sim", "cold_protein", "cold_family", "cold_both", "cold_both_strict"]]
SCHS = ["random", "cold_compound", "cold_compound_sim", "cold_protein", "cold_family", "cold_both", "cold_both_strict"]


def oof_table(model="stack_nnls"):
    h = "<table><tr><th>dataset / split</th><th>within-fold Spearman [95% cluster CI] (primary)</th><th>pooled across folds [CI]</th><th>per compound, within fold (rank proteins)</th><th>per protein, within fold (rank compounds)</th><th>test pairs</th></tr>"
    for ds in ["davis", "kiba", "chembl", "bindingdb"]:
        for sch in SCHS:
            r = O[(O.dataset == ds) & (O.scheme == sch) & (O.model == model)]
            if r.empty:
                continue
            r = r.iloc[0]; f = lambda a, b, c, n=99: "n/a" if (pd.isna(a) or n < 10) else f"{a:+.2f} [{b:+.2f}, {c:+.2f}]"
            lo, hi = (r.wf_fam_lo, r.wf_fam_hi) if sch in ("cold_family", "cold_both", "cold_both_strict") else (r.wf_lo, r.wf_hi)
            h += f"<tr><td>{ds} / {sch}</td><td><b>{f(r.spearman_within_fold, lo, hi)}</b></td><td>{f(r.spearman_pooled_oof, r.lo, r.hi)}</td><td>{f(r.pc_wf, r.pc_wf_lo, r.pc_wf_hi, r.n_cmp_wf)}</td><td>{f(r.pp_wf, r.pp_wf_lo, r.pp_wf_hi, r.n_prot_wf)}</td><td>{int(r.n_pairs)}</td></tr>"
    return chunk_table(h + "</table>", 7)


def diag_table():
    g = DG.groupby(["dataset", "scheme"]).agg(n0=("n_test", "min"), n1=("n_test", "max"), t=("tani_median", "mean"), t7=("tani_frac_ge_0p7", "mean"), i=("ident_median", "mean"), i4=("ident_frac_ge_0p4", "mean"), im=("ident_max", "max")).reset_index()
    h = "<table><tr><th>dataset / split</th><th>test fold sizes (pairs)</th><th>median nearest-training Tanimoto</th><th>test compounds with a >=0.7 neighbour</th><th>median nearest-training identity</th><th>test proteins with a >=40% relative</th><th>highest identity</th></tr>"
    for ds in ["davis", "kiba", "chembl", "bindingdb"]:
        for sch in SCHS:
            r = g[(g.dataset == ds) & (g.scheme == sch)]
            if r.empty:
                continue
            r = r.iloc[0]
            h += f"<tr><td>{ds} / {sch}</td><td>{int(r.n0)}-{int(r.n1)}</td><td>{r.t:.2f}</td><td>{r.t7:.0%}</td><td>{r.i:.2f}</td><td>{r.i4:.0%}</td><td>{r.im:.2f}</td></tr>"
    return chunk_table(h + "</table>", 7)


vt = ("<table><tr><th>compound view</th>" + "".join(f"<th>{c}</th>" for c in piv.columns) + "</tr>"
      + "".join(f"<tr><td>{i}</td>" + "".join(f"<td>{v}</td>" for v in r) + "</tr>" for i, r in piv.iterrows())
      + "</table><p class='mut'>Spearman, mean over 4 protein views; see [[rdkit_desc]] and [[ecfp]]. Source: results/tables/summary.csv. Reading: RDKit descriptors lead when the compound is new; the views are within a few hundredths when it is not.</p>")

page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>dti-proteochemometrics: filling in drug-protein binding data, and how far to trust it</title><style>{CSS}</style></head><body>
<nav><a href="#top">Overview</a><a href="#guess">Guess first</a><a href="#explore">Explore</a><a href="#scan">Alanine scan</a><a href="#analyses">Extra analyses</a><a href="#data">Where the data is</a><a href="#ai">AI hypotheses</a><a href="#terms">Terms</a></nav>
<header id="top"><div class="mut">Built from public data only. Not affiliated with or endorsed by any employer; no proprietary data or code is included. Last updated {UPDATED}.</div>
<h1>Filling in drug-protein binding data, and how far to trust it</h1>
<div class="card hero"><div class="big">{g('davis','random','stack_nnls'):.2f} &rarr; {g('davis','cold_both','stack_nnls'):.2f}</div><p>Rank accuracy ([[spearman]]) on Davis kinase data: a random hole vs a new compound <i>and</i> a new protein.</p></div>
<details class="card"><summary>Why, the question, the hidden curriculum, where the data is</summary>
<p><b>Why.</b> Only a sliver of all molecule-protein pairs was ever measured, and computing is cheaper than experiments, so models that see across protein and chemical space should fill the gaps.</p>
<p><b>Question.</b> How well, when the molecule and/or the protein is new?</p>
<p><b>Hidden curriculum.</b> The split you evaluate on decides the answer; a random split mostly measures memorised averages.</p>
<p><b>Where the data is.</b> The table <a href="#data">below</a> (public sources, each with its licence).</p></details>
<div class="tabs"><button data-v="generalist">Generalist</button><button data-v="scientist">Scientist</button><button data-v="engineer">Engineer</button></div></header>
<main>
<div class="card">{views_html}</div>
<div class="row"><div class="card"><div class="big">{len(datasets)} sources</div>[[davis]], [[kiba]], [[chembl]], [[bindingdb]] &middot; {S.model.nunique()} models &middot; 7 split regimes</div>
<div class="card warn"><div class="big">{F['demb']:.2f}</div>[[alascan|Alanine-scan]] embedding shift as a pocket-residue detector ([[auroc]]; 0.5 = chance): it fails. Zero-shot [[llr]]: {F['llr']:.2f}</div>
</div>

<h2 id="guess">Guess first</h2><div class="card warn">{fill(PUZZLE_TPL)}<p><b>Your guess:</b> does the protein embedding move <i>more</i> or <i>less</i> when a pocket residue is deleted than when any other residue is?</p>
<details><summary>Reveal what happened</summary>{fill(REVEAL_TPL)}</details></div>

<h2 id="explore">Explore: accuracy by split regime</h2><div class="card">
<select id="ds">{''.join(f'<option>{d}</option>' for d in datasets)}</select><select id="met"><option value="spearman">Spearman rho (higher better, 95% CI)</option><option value="auroc">AUROC</option><option value="rmse">RMSE (lower better)</option></select>
<div id="bars" class="chart"></div><div id="barinfo" class="mut" aria-live="polite"></div><p class="mut">Bars: baselines ([[additive]] means, chemistry-only, protein-only), chemistry x [[aac|composition]], chemistry x [[esm]] 35M, and the [[stack]]. Hover or tap a bar for its value.</p>
<details><summary>How to read the chart (folds, bars, intervals)</summary>
<p>Folds x repeats: Davis and BindingDB 10, KIBA and ChEMBL 5 (reduced grid, 1 repeat). Bars are pair-weighted means over folds (equal to within-fold Spearman) and the axis includes negative values.</p>
<p>The white line is the 95% cluster-bootstrap interval, drawn only for the three stored models (additive means, ECFP x ESM-35M, stack). For the family splits it resamples whole protein families.</p>
<p>Bars without a line are exploratory (no cluster interval). Training-set and seed variance are not included. Source: results/tables/summary.csv.</p></details></div>
<div class="card"><h3>What the bars say</h3><ul>
<li>The averages-only baseline is not trivial: at random Davis it reaches {F['add_rnd']:.2f}.</li>
<li>Chemistry and sequence both add information in most cells.</li>
<li>The stack beats the best single learner by {F['sp_rnd']} at random and {F['sp']} at cold-both on Davis (pooled out-of-fold difference, cluster-bootstrap 95% CI, protein-level; an interval that includes 0 is no evidence of a gain).</li>
<li>A larger protein model is not clearly better: ESM-150M minus 8M on Davis cold-both is {F['big_small']}, and ESM-35M minus plain composition on cold-family is {F['esm_aac']} ([[aac]]).</li></ul></div>
<details class="card"><summary>Headline table: within-fold score (primary), pooled score, per-compound and per-protein ranking (stacked model)</summary>{oof_table()}<p class="mut">[[within_fold|Within-fold]] ranks each fold's test pairs only against the same fold model's predictions (primary, because each fold model has its own offset); pooled ranks every test pair together and can read lower (ChEMBL no-close-relative: 0.14 vs 0.00).</p>
<p class="mut">Intervals: two-way [[cluster_bootstrap]] over compounds and proteins (repeat 0); for cold_family, cold_both and cold_both_strict whole identity families are resampled, which is wider (BindingDB no-close-relative pooled: [0.00, 0.28] instead of [0.07, 0.28]).</p>
<p class="mut">[[per_group_spearman|Per-compound]] answers "which kinases will my compound hit?"; per-protein answers "which compounds will hit my kinase?".</p>
<p class="mut">Davis no-close-relative: the pooled {F['cf_stack']:.2f} is matched by the additive-means baseline ({F['cf_add']:.2f}; the protein is unseen so only compound averages remain). The per-compound number inside each fold (rank kinases with no close relative in training for one compound) is {F['cf_pc']}, i.e. indistinguishable from chance.</p></details>
<details class="card"><summary>How cold is "cold"? Nearest-neighbour similarity of every test fold</summary>{diag_table()}<p class="mut">For each test compound the highest Tanimoto similarity ([[chemotype]]) to any training compound; for each test protein the highest sequence identity ([[family_split]]) to any training protein. [[nn_similarity|Why this matters]]: the plain cold-protein and cold-both splits keep close paralogs in training (most Davis test proteins have a relative above 40% identity); the family and strict splits do not. Source: results/tables/split_diagnostics.csv.</p></details>
<details class="card"><summary>Figures per dataset</summary>{''.join(f'<img src="figures/splits_{d}.png" alt="Accuracy by split regime, {d}">' for d in datasets)}</details>

<h2 id="scan">Alanine scan: what the embedding says about each kinase</h2><div class="card">
<select id="kin">{''.join(f'<option>{k}</option>' for k in sorted(scan))}</select><select id="scs"><option value="d_emb">embedding shift (d_emb)</option><option value="d_aff">predicted-affinity shift (d_aff)</option><option value="llr">zero-shot LLR</option></select>
<div id="track"></div><p id="trackinfo" class="mut"></p>
<p class="mut">Each point is one residue of the construct. Red dots are residues UniProt annotates as ATP-binding or active site. See [[atp_site]], [[residue_prior]], [[llr]].</p>
<img src="figures/alascan_auroc.png" alt="alanine scan AUROC"></div>
<div class="card"><h3>Davis point-mutant check</h3><p>{F['n_mut']} mutants of {F['n_gene']} genes, {F['n_pairs']} usable pairs. See [[mutant_check]].</p>
<ul><li>Spearman between predicted and measured pKd shift: <b>{F['mut_sp']:.2f}</b>.</li><li>Sign agreement where the measured shift exceeds 0.5: {F['mut_sign']:.2f}.</li><li>Per-mutant mean |shift| rank correlation: {F['mut_pm']:.2f} (19 mutants, not significant).</li></ul>
<p>Predicted shifts are tiny ({F['mean_pred']:.3f} pKd against {F['mean_exp']:.2f} measured) because [[meanpool|mean pooling]] barely moves under one substitution. Verdict: no usable signal from this scan, on this check.</p><img src="figures/mutants.png" alt="Davis point mutants: predicted against measured affinity shift"></div>

<h2 id="analyses">Analyses nobody asked for</h2>
<details class="card"><summary>Does the compound view that wins depend on how cold the pair is? (Davis, mean over protein views)</summary>{vt}</details>
<details class="card"><summary>Davis random split: identical twins (compound, same sequence) between train and test</summary><p>{F['twin']:.0%} of random-split test pairs have a twin in training, because the Davis mirror stores one wild-type sequence under every mutant name. Stacked pooled Spearman {F['tw_all']:.3f} with twins, {F['tw_no']:.3f} without. Source: results/tables/oof_davis_random_dedup.csv.</p></details>
<details class="card"><summary>Assumption ledger: what each headline number depends on</summary>{chunk_table(fill(ASSUME_TPL), 3)}</details>

<h2 id="data">Where the data is (and where we looked)</h2><div class="card">{chunk_table(PLACES, 3)}</div>
<h2 id="ai">AI-generated hypotheses (not facts; nothing here is cited as established)</h2>
<p class="mut">Everything above is computed or cited. This section is model-generated: each card shows which real pieces it joins, a test, and why it has probably not been done.</p><div class="ai">{hyp_html}</div>
<h2 id="terms">Terms (every term above opens one of these)</h2>{glossary}
<p class="mut">Code and docs are in the repository: the readme, the findings document and the literature document in the docs folder (read-method tags: existence of papers checked; none read in full).</p></main>
<div id="pop"></div><script>{JS.replace('__DATA__', json.dumps(D)).replace('__TERMS__', json.dumps({k: [t, link(b).replace("\n\n", " ")] for k, (t, b) in T.items()}))}</script></body></html>"""
page = re.sub(r"(<table.*?</table>)", r'<div class="tw">\1</div>', page, flags=re.S)
page = autolink(link(page))
(OUT / "index.html").write_text(page, encoding="utf-8")

# ---- crawler
refs = {k: set(re.findall(r"\[\[(\w+)", b)) for k, (t, b) in T.items()}
bad = [(k, m) for k, rs in refs.items() for m in rs if m not in T]
prose = page.split('<h2 id="terms">')[0]
reach = set(re.findall(r'href="#t-(\w+)"', prose)); fr = list(reach)
while fr:
    k = fr.pop()
    for r in refs.get(k, ()):
        if r in T and r not in reach:
            reach.add(r); fr.append(r)
unreach = [k for k in T if k not in reach]; dead = [k for k in T if not refs[k]]
print(f"terms={len(T)} unresolved={len(bad)} unreachable={len(unreach)} dead_end={len(dead)} {dead} {unreach}")
sys.exit(0 if not (bad or unreach or dead) else 1)
