import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
from pcm import data, models
ds = data.load_davis()
t=time.time(); cX = models.compound_matrix(ds.compounds.smiles, "ecfp"); print("ecfp", cX.shape, time.time()-t)
for r in ("rdkit","smiles","graph"):
    t=time.time(); X = models.compound_matrix(ds.compounds.smiles, r); print(r, X.shape, round(time.time()-t,1))
pX = models.protein_matrix(ds.proteins.seq, "esm8m"); print(pX.shape)
X = models.pair_X(cX, pX, ds.pairs); y = ds.pairs.y.values
t=time.time(); p = models.lgbm(X[:24000], y[:24000], X[24000:]); print("lgbm", X.shape, time.time()-t, np.corrcoef(p, y[24000:])[0,1])
