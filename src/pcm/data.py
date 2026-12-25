"""Loaders that turn each public source into one common long table.

Every loader returns a Dataset: pairs (cmp, prot, y), compounds (smiles, scaffold), proteins (name, seq, group), and
`thr` = the pAffinity cut-off used for the 'binder' AUROC. y is always 'bigger = tighter binding'.

Davis    pKd = -log10(Kd[nM]/1e9).  70% of values are the assay ceiling (Kd reported as >10,000 nM): they are kept at
         pKd 5.0 and FLAGGED (`censored`); the main tables report all pairs, the censoring-free view is in the findings.
KIBA     DeepDTA 'v2' transformed KIBA score (higher = tighter).
ChEMBL   pChEMBL of Kd (relation '='), single human protein, biochemical assay, no mutant; duplicates -> median.
BindingDB 'curated from articles' file, Kd or Ki (nM, exact values, no > or <), single chain, UniProt known.
"""
import json, re
from dataclasses import dataclass
import numpy as np
import pandas as pd
from .paths import RAW
from rdkit import Chem, RDLogger
from . import features as F
RDLogger.DisableLog("rdApp.*")


@dataclass
class Dataset:
    name: str
    pairs: pd.DataFrame        # cmp, prot (int indices), y, censored
    compounds: pd.DataFrame    # smiles, scaffold
    proteins: pd.DataFrame     # name, seq, group
    thr: float
    notes: str = ""


def _finish(name, pairs, smiles, pnames, seqs, groups, thr, notes=""):
    comp = pd.DataFrame({"smiles": smiles}); comp["scaffold"] = [F.scaffold(s) for s in comp.smiles]
    prot = pd.DataFrame({"name": pnames, "seq": seqs, "group": groups})
    return Dataset(name, pairs.reset_index(drop=True), comp, prot, thr, notes)


def load_davis():
    d = RAW / "deepdta" / "davis"
    L = json.loads((d / "ligands_can.txt").read_text()); P = json.loads((d / "proteins.txt").read_text())
    A = np.genfromtxt(d / "aff.txt", dtype=float)  # (68 compounds, 442 proteins), Kd in nM
    ci, pi = np.indices(A.shape)
    y = -np.log10(A.ravel() / 1e9)
    pairs = pd.DataFrame({"cmp": ci.ravel(), "prot": pi.ravel(), "y": y, "censored": A.ravel() >= 10000})
    names = list(P)
    groups = [re.split(r"\(", n)[0] for n in names]
    return _finish("davis", pairs, list(L.values()), names, [P[n] for n in names], groups, 7.0,
                   "Kd>=10 uM reported at the assay ceiling (pKd 5), flagged censored")


def load_kiba():
    d = RAW / "deepdta" / "kiba"
    L = json.loads((d / "ligands_can.txt").read_text()); P = json.loads((d / "proteins.txt").read_text())
    A = np.genfromtxt(d / "aff.txt", dtype=float)
    ok = ~np.isnan(A); ci, pi = np.where(ok)
    pairs = pd.DataFrame({"cmp": ci, "prot": pi, "y": A[ok], "censored": False})
    names = list(P)
    return _finish("kiba", pairs, list(L.values()), names, [P[n] for n in names], names, 12.1,
                   "KIBA score (He et al. 2017); binder threshold 12.1 as in that paper")


def load_chembl(min_per_target=40):
    """ChEMBL 37 Kd + Ki (pChEMBL, relation '=', biochemical, no mutant, no validity flag, human single-protein targets),
    read from the TSV that scripts/extract_chembl.py writes from the bulk SQLite release."""
    df = pd.read_csv(RAW / "chembl_kdki.tsv", sep="\t", dtype={"mol": str, "tgt": str, "acc": str})
    df = df.groupby(["mol", "acc"], as_index=False).agg(smiles=("smiles", "first"), seq=("seq", "first"), y=("y", "median"))
    keep = df.acc.value_counts(); df = df[df.acc.isin(keep[keep >= min_per_target].index)]
    df["smiles"] = df.smiles.map(lambda s: max(s.split("."), key=len))  # largest fragment (drops salts)
    cm = {m: i for i, m in enumerate(sorted(df.mol.unique()))}; pm = {t: i for i, t in enumerate(sorted(df.acc.unique()))}
    sm = df.drop_duplicates("mol").set_index("mol").smiles; sq = df.drop_duplicates("acc").set_index("acc").seq
    pairs = pd.DataFrame({"cmp": df.mol.map(cm), "prot": df.acc.map(pm), "y": df.y, "censored": False})
    pt = sorted(pm, key=pm.get)
    return _finish("chembl", pairs, [sm[m] for m in sorted(cm, key=cm.get)], pt, [sq[a] for a in pt], pt, 7.0,
                   "ChEMBL 37 Kd/Ki pChEMBL, exact, human single-protein targets with >= %d measurements" % min_per_target)


def load_bindingdb(min_per_target=40):
    f = RAW / "bdb" / "BindingDB_BindingDB_Articles_202612.tsv"
    hdr = pd.read_csv(f, sep="\t", nrows=0, low_memory=False).columns
    seqc = [c for c in hdr if c.startswith("BindingDB Target Chain Sequence")]
    cols = {"smiles": "Ligand SMILES", "ki": "Ki (nM)", "kd": "Kd (nM)", "acc": "UniProt (SwissProt) Primary ID of Target Chain 1",
            "nchain": "Number of Protein Chains in Target (>1 implies a multichain complex)", "seq": seqc[0],
            "org": "Target Source Organism According to Curator or DataSource", "src": "Curation/DataSource"}
    cols = {k: (v if v in hdr else next(c for c in hdr if c.startswith(v[:40]))) for k, v in cols.items()}
    df = pd.read_csv(f, sep="\t", usecols=list(cols.values()), low_memory=False, dtype=str)
    df = df.rename(columns={v: k for k, v in cols.items()})  # read_csv returns file order, not dict order
    df = df[(df.nchain.astype(str).str.strip() == "1") & df.acc.notna() & df.seq.notna() & df.smiles.notna()]
    df = df[df.org.fillna("").str.contains("Homo sapiens")]
    # rows BindingDB imported from ChEMBL carry ChEMBL's CC BY-SA 3.0 term, not BindingDB's CC BY 4.0: keep them out (0 survive the filters above in the 202612 file)
    df = df[df.src.fillna("") != "ChEMBL"]

    def val(x):
        try:
            return float(x)  # fails for '>5000' / '<0.1' strings: censored values are dropped
        except (TypeError, ValueError):
            return np.nan
    df["v"] = pd.to_numeric(df.kd.map(val), errors="coerce").astype(float).fillna(pd.to_numeric(df.ki.map(val), errors="coerce").astype(float))
    df = df[(df.v > 0) & df.v.notna()]
    df["y"] = -np.log10(df.v.astype(float) / 1e9)
    # BindingDB SMILES may carry a CXSMILES suffix after a space ("... |w:7.8|"): keep the first token, drop unparseable rows
    df["smiles"] = df.smiles.map(lambda s: max(s.split()[0].split("."), key=len))
    ok = {s: Chem.MolFromSmiles(s) is not None for s in df.smiles.unique()}
    df = df[df.smiles.map(ok)]
    df = df.groupby(["smiles", "acc"], as_index=False).agg(y=("y", "median"), seq=("seq", "first"))
    keep = df.acc.value_counts(); df = df[df.acc.isin(keep[keep >= min_per_target].index)]
    cm = {m: i for i, m in enumerate(sorted(df.smiles.unique()))}; pm = {t: i for i, t in enumerate(sorted(df.acc.unique()))}
    seqs = df.drop_duplicates("acc").set_index("acc").seq
    pairs = pd.DataFrame({"cmp": df.smiles.map(cm), "prot": df.acc.map(pm), "y": df.y, "censored": False})
    pt = sorted(pm, key=pm.get)
    return _finish("bindingdb", pairs, sorted(cm, key=cm.get), pt, [seqs[a] for a in pt], pt, 7.0,
                   "BindingDB 'curated from articles' subset, exact Kd or Ki, human, single chain, >= %d measurements" % min_per_target)


LOADERS = {"davis": load_davis, "kiba": load_kiba, "chembl": load_chembl, "bindingdb": load_bindingdb}


def subsample(ds: Dataset, max_compounds=None, max_proteins=None, max_pairs=None, seed=0):
    """THE documented seeded rule (identical for every dataset): keep the `max_proteins` proteins and `max_compounds`
    compounds that have the most measurements (ties broken by a seeded shuffle), then, if still above `max_pairs`, a seeded
    uniform sample of pairs. 'Most measured' favours well-studied chemistry/biology; the dashboard states this bias."""
    rng = np.random.default_rng(seed)
    p = ds.pairs.copy()
    if max_proteins:
        c = p.prot.value_counts(); c = c.iloc[np.lexsort((rng.random(len(c)), -c.values))]
        p = p[p.prot.isin(c.index[:max_proteins])]
    if max_compounds:
        c = p.cmp.value_counts(); c = c.iloc[np.lexsort((rng.random(len(c)), -c.values))]
        p = p[p.cmp.isin(c.index[:max_compounds])]
    if max_pairs and len(p) > max_pairs:
        p = p.iloc[np.sort(rng.choice(len(p), max_pairs, replace=False))]
    cu, pu = np.sort(p.cmp.unique()), np.sort(p.prot.unique())
    cm = {c: i for i, c in enumerate(cu)}; pm = {q: i for i, q in enumerate(pu)}
    p = p.assign(cmp=p.cmp.map(cm), prot=p.prot.map(pm)).reset_index(drop=True)
    return Dataset(ds.name, p, ds.compounds.iloc[cu].reset_index(drop=True), ds.proteins.iloc[pu].reset_index(drop=True), ds.thr, ds.notes)
