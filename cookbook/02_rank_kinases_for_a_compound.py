"""Recipe 2 - "Which kinases will my compound hit?" Train on Davis with the compound (and every compound sharing its scaffold) LEFT OUT,
then rank all 442 kinases for it and compare with the measurement. Use your own SMILES with --smiles (then no truth is shown).
    python cookbook/02_rank_kinases_for_a_compound.py [--compound 3] [--smiles "CC(=O)Nc1ccc(O)cc1"] [--model esm35m]"""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from pcm import data, models, features as F

ap = argparse.ArgumentParser(); ap.add_argument("--compound", type=int, default=None, help="Davis compound index; default = the compound with the most measurable (not at the ceiling) kinases"); ap.add_argument("--smiles"); ap.add_argument("--model", default="esm35m")
a = ap.parse_args()
ds = data.load_davis(); P = ds.pairs
cX = models.compound_matrix(ds.compounds.smiles, "ecfp"); pX = models.protein_matrix(ds.proteins.seq, a.model)
if a.smiles:
    new = F.ecfp([a.smiles]); train = P; truth = None; label = a.smiles
else:
    if a.compound is None:
        a.compound = int(P[~P.censored].groupby("cmp").size().idxmax())
    sc = ds.compounds.scaffold.values; held = np.where(sc == sc[a.compound])[0]
    train = P[~P.cmp.isin(held)]; new = cX[[a.compound]]; label = ds.compounds.smiles[a.compound]
    truth = P[P.cmp == a.compound].set_index("prot").y
Xtr = np.hstack([cX[train.cmp.values], pX[train.prot.values]])
Xte = np.hstack([np.repeat(new, len(pX), 0), pX])
pred = models.lgbm(Xtr, train.y.values, Xte)
df = pd.DataFrame({"kinase": ds.proteins.name, "predicted_pKd": pred})
if truth is not None:
    df["measured_pKd"] = truth.reindex(range(len(pX))).values
    print(f"compound {label}\nSpearman(predicted, measured) over {len(df)} kinases: {spearmanr(df.predicted_pKd, df.measured_pKd)[0]:.3f}")
    print("(most Davis values sit at the assay ceiling pKd=5, so look at the top of the ranking)")
print(df.sort_values("predicted_pKd", ascending=False).head(12).round(2).to_string(index=False))
