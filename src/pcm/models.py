"""Feature assembly, base learners, baselines and the stacked (meta) learner."""
import hashlib, os
import numpy as np
from scipy.optimize import nnls
from sklearn.decomposition import PCA
from .paths import CACHE
from . import features as F, embed
from .config import PROT_DIM

try:
    import lightgbm as lgb
except Exception:  # noqa
    lgb = None


def _h(items):
    return hashlib.sha1("\n".join(items).encode()).hexdigest()[:16]


def compound_matrix(smiles, rep):
    f = CACHE / "cmp" / f"{rep}_{_h(smiles)}.npy"
    f.parent.mkdir(exist_ok=True, parents=True)
    if f.exists():
        return np.load(f)
    X = F.REGISTRY[rep](list(smiles)); np.save(f, X); return X


def protein_matrix(seqs, rep, dim=PROT_DIM, seed=0):
    """Protein representation, reduced to `dim` PCA components fitted on the dataset's own proteins (label-free)."""
    X = F.protein_composition(list(seqs)) if rep == "aac" else embed.embed_sequences(list(seqs), rep)
    d = min(dim, X.shape[0] - 1, X.shape[1])
    Z = PCA(d, random_state=seed).fit_transform((X - X.mean(0)) / (X.std(0) + 1e-6))
    return (Z / (Z.std() + 1e-9)).astype(np.float32)


def pair_X(cX, pX, pairs):
    return np.hstack([cX[pairs.cmp.values], pX[pairs.prot.values]])


def lgbm(Xtr, ytr, Xte, seed=0, n=300):
    m = lgb.LGBMRegressor(n_estimators=n, learning_rate=0.08, num_leaves=31, min_child_samples=20, subsample=0.8,
                          subsample_freq=1, colsample_bytree=0.4, reg_lambda=1.0, n_jobs=int(os.environ.get("PCM_THREADS", 4)),
                          random_state=seed, verbose=-1)
    m.fit(Xtr, ytr)
    return m.predict(Xte)


def baseline_additive(tr, te):
    """No chemistry, no sequence: global mean + protein offset + compound offset (offsets only where seen in training)."""
    g = tr.y.mean()
    pm = tr.groupby("prot").y.mean() - g; cm = tr.groupby("cmp").y.mean() - g
    return g + te.prot.map(pm).fillna(0).values + te.cmp.map(cm).fillna(0).values


def baseline_global(tr, te):
    return np.full(len(te), tr.y.mean())


def fit_stack(P, y):
    """Meta learner: non-negative least squares on out-of-fold base predictions (+ intercept via centring)."""
    mu_p, mu_y = P.mean(0), y.mean()
    w, _ = nnls(P - mu_p, y - mu_y)
    return w, mu_y - mu_p @ w


def apply_stack(P, w, b):
    return P @ w + b
