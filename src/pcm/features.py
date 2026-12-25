"""Compound representations. Each function maps a list of SMILES -> float32 matrix (n_compounds x d).
Everything is deterministic (fixed seeds) and cached by the caller.

  ecfp    Morgan/ECFP counts, radius 2, folded to 1024, log1p       (substructure bag)
  rdkit   ~200 RDKit physico-chemical descriptors, clipped + standardised  (whole-molecule properties)
  smiles  SMILES string tokens (regex tokeniser) -> 1-3-gram TF-IDF -> 64-d truncated SVD  (text view)
  graph   untrained, random-weight 3-layer GIN message passing over the atom graph, sum+mean readout
          (a *fixed random* graph network: honest label, not a trained GNN)
  selfies NOT RUN: the `selfies` package is not installed in the reference environment.
"""
import re
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")
_SMI_RE = re.compile(r"(\[[^\]]+]|Br?|Cl?|N|O|S|P|F|I|b|c|n|o|s|p|\(|\)|\.|=|#|-|\+|\\|/|:|~|@|\?|>|\*|\$|%[0-9]{2}|[0-9])")


def mol(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        raise ValueError(f"unparseable SMILES: {smi[:60]}")
    return m


def ecfp(smiles, n_bits=1024, radius=2):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
    return np.log1p(np.stack([gen.GetCountFingerprintAsNumPy(mol(s)) for s in smiles]).astype(np.float32))


def rdkit_desc(smiles):
    names = [n for n, _ in Descriptors.descList]
    rows = []
    for s in smiles:
        m = mol(s)
        r = []
        for _, f in Descriptors.descList:
            try:
                r.append(f(m))
            except Exception:  # noqa
                r.append(np.nan)
        rows.append(r)
    X = np.array(rows, dtype=np.float64)
    X[~np.isfinite(X)] = np.nan
    keep = np.nanstd(X, axis=0) > 1e-9
    X = X[:, keep]
    lo, hi = np.nanpercentile(X, 1, axis=0), np.nanpercentile(X, 99, axis=0)
    X = np.clip(X, lo, hi)
    X = np.where(np.isnan(X), np.nanmedian(X, axis=0), X)
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    return X.astype(np.float32)


def tokenize(smi):
    return _SMI_RE.findall(smi)


def smiles_tokens(smiles, dim=64, seed=0):
    from sklearn.feature_extraction.text import TfidfVectorizer
    from sklearn.decomposition import TruncatedSVD
    docs = [" ".join(tokenize(s)) for s in smiles]
    tf = TfidfVectorizer(token_pattern=r"\S+", lowercase=False, ngram_range=(1, 3), min_df=2, sublinear_tf=True)
    X = tf.fit_transform(docs)  # label-free, fitted on all compounds of the dataset (transductive, documented)
    d = min(dim, X.shape[1] - 1, X.shape[0] - 1)
    return TruncatedSVD(d, random_state=seed).fit_transform(X).astype(np.float32)


_ATOMS = [6, 7, 8, 9, 15, 16, 17, 35, 53, 5, 14, 34]
_HYB = [Chem.HybridizationType.SP, Chem.HybridizationType.SP2, Chem.HybridizationType.SP3]


def _atom_feats(a):
    z = a.GetAtomicNum()
    f = [1.0 if z == k else 0.0 for k in _ATOMS] + [0.0 if z in _ATOMS else 1.0]
    f += [a.GetDegree() / 4.0, a.GetFormalCharge() / 2.0, float(a.GetIsAromatic()), a.GetTotalNumHs() / 4.0,
          float(a.IsInRing())]
    f += [1.0 if a.GetHybridization() == h else 0.0 for h in _HYB]
    return f


def graph_random_gin(smiles, hidden=64, layers=3, seed=0):
    """Untrained GIN: h <- ReLU(((1+eps) h + sum_nbr h) W_l). Weights are random but fixed by `seed`.
    Readout concatenates sum- and mean-pooled node states of every layer: 2*layers*hidden dims."""
    rng = np.random.default_rng(seed)
    d0 = len(_ATOMS) + 1 + 5 + len(_HYB)
    Ws = [rng.normal(0, 1 / np.sqrt(d0 if i == 0 else hidden), (d0 if i == 0 else hidden, hidden)) for i in range(layers)]
    out = []
    for s in smiles:
        m = mol(s)
        n = m.GetNumAtoms()
        H = np.array([_atom_feats(a) for a in m.GetAtoms()], dtype=np.float64)
        A = np.zeros((n, n))
        for b in m.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            A[i, j] = A[j, i] = 1.0
        parts = []
        for W in Ws:
            H = np.maximum(((1.0 + 0.0) * H + A @ H) @ W, 0.0)
            H = H / (np.linalg.norm(H, axis=1, keepdims=True) + 1e-6)  # keep scales comparable across depth
            parts += [H.sum(0), H.mean(0)]
        out.append(np.concatenate(parts))
    X = np.array(out, dtype=np.float32)
    return (X - X.mean(0)) / (X.std(0) + 1e-6)


def scaffold(smi):
    from rdkit.Chem.Scaffolds import MurckoScaffold
    try:
        return MurckoScaffold.MurckoScaffoldSmiles(mol=mol(smi), includeChirality=False) or "acyclic"
    except Exception:  # noqa
        return "unk"


REGISTRY = {"ecfp": ecfp, "rdkit": rdkit_desc, "smiles": smiles_tokens, "graph": graph_random_gin}


def selfies_available():
    try:
        import selfies  # noqa
        return True
    except Exception:  # noqa
        return False


def protein_composition(seqs):
    """Amino-acid composition (20) + dipeptide composition (400): the classical, embedding-free protein baseline."""
    aa = "ACDEFGHIKLMNPQRSTVWY"; ix = {a: i for i, a in enumerate(aa)}
    X = np.zeros((len(seqs), 420), dtype=np.float32)
    for r, s in enumerate(seqs):
        s = [c for c in s if c in ix]
        for c in s:
            X[r, ix[c]] += 1
        X[r, :20] /= max(len(s), 1)
        for a, b in zip(s[:-1], s[1:]):
            X[r, 20 + ix[a] * 20 + ix[b]] += 1
        X[r, 20:] /= max(len(s) - 1, 1)
    return X
