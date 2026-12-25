"""Similarity-aware grouping: real sequence-identity families and Tanimoto chemotype clusters, plus the per-fold
"how close is the nearest training neighbour?" diagnostics that gene-name or scaffold groups cannot give.

Sequence identity here = identical residues in the best local alignment (BLOSUM62, gap open -11 / extend -1) divided by the
length of the SHORTER sequence (so a kinase domain inside a long full-length protein still scores as its relative).
Families = average-linkage clusters of (1 - identity), cut at the lowest identity threshold that keeps every cluster at or
below `max_frac` of the proteins (so no single family can swallow a whole fold).
"""
import numpy as np


def _init_worker():
    global _AL
    from Bio import Align
    from Bio.Align import substitution_matrices
    _AL = Align.PairwiseAligner(); _AL.mode = "local"
    _AL.substitution_matrix = substitution_matrices.load("BLOSUM62"); _AL.open_gap_score = -11; _AL.extend_gap_score = -1


def _row(args):
    i, seqs = args
    out = np.zeros(len(seqs), dtype=np.float32)
    for j in range(i + 1, len(seqs)):
        out[j] = _AL.align(seqs[i], seqs[j])[0].counts().identities / max(1, min(len(seqs[i]), len(seqs[j])))
    return i, out


def identity_matrix(seqs, workers=2):
    """Symmetric (n x n) identity matrix over the UNIQUE sequences, expanded back to the input order. Diagonal = 1."""
    seqs = [str(s) for s in seqs]
    uniq = sorted(set(seqs)); ix = {s: i for i, s in enumerate(uniq)}
    n = len(uniq); M = np.eye(n, dtype=np.float32)
    if n > 1:
        import multiprocessing as mp
        jobs = [(i, uniq) for i in range(n - 1)]
        if workers > 1:
            with mp.get_context("spawn").Pool(workers, initializer=_init_worker) as pool:
                for i, r in pool.imap_unordered(_row, jobs, chunksize=4):
                    M[i, i + 1:] = r[i + 1:]
        else:
            _init_worker()
            for j in jobs:
                i, r = _row(j); M[i, i + 1:] = r[i + 1:]
        M = np.triu(M, 1); M = M + M.T + np.eye(n, dtype=np.float32)
    idx = np.array([ix[s] for s in seqs])
    return M[np.ix_(idx, idx)]


def protein_families(ident, max_frac=0.2, thresholds=(0.5, 0.4, 0.3, 0.25, 0.2, 0.15)):
    """Cluster proteins from an identity matrix. Returns (labels, chosen_identity_cut). The lowest identity threshold whose
    largest cluster holds at most `max_frac` of the proteins is used; if none does, the strictest-balanced one is returned."""
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    D = 1.0 - np.asarray(ident, float); np.fill_diagonal(D, 0.0); D = np.clip((D + D.T) / 2, 0, 1)
    Z = linkage(squareform(D, checks=False), "average")
    best = None
    for t in thresholds:                       # high identity first -> small clusters; we want the LOWEST t that is still balanced
        lab = fcluster(Z, 1 - t, "distance")
        frac = np.bincount(lab).max() / len(lab)
        if frac <= max_frac:
            best = (lab, t)
        elif best is not None:
            break
    if best is None:
        lab = fcluster(Z, 1 - thresholds[0], "distance"); best = (lab, thresholds[0])
    return best


def compound_clusters(smiles, cut=0.6):
    """Butina clustering of ECFP4 (2048-bit) fingerprints: two compounds share a cluster only if Tanimoto distance <= cut
    to the cluster centre (cut=0.6 -> similarity >= 0.4). Unlike a Bemis-Murcko scaffold it groups analogues whose ring core
    changed, and does not lump every ring-free compound into one 'acyclic' group."""
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.ML.Cluster import Butina
    RDLogger.DisableLog("rdApp.*")
    g = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        fps.append(g.GetFingerprint(m) if m is not None else DataStructs.ExplicitBitVect(2048))
    n = len(fps); d = []
    for i in range(1, n):
        d.extend(1.0 - np.array(DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])))
    cl = Butina.ClusterData(d, n, cut, isDistData=True)
    lab = np.zeros(n, int)
    for k, c in enumerate(cl):
        lab[list(c)] = k
    return lab


def fingerprints(smiles):
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")
    g = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return [g.GetFingerprint(Chem.MolFromSmiles(s)) if Chem.MolFromSmiles(s) is not None else DataStructs.ExplicitBitVect(2048) for s in smiles]


def nn_tanimoto(fps, train_ids, test_ids):
    """For each test compound, max Tanimoto similarity to any compound in train_ids."""
    from rdkit import DataStructs
    tr = [fps[i] for i in train_ids]
    return np.array([max(DataStructs.BulkTanimotoSimilarity(fps[i], tr)) if len(tr) else 0.0 for i in test_ids])


def nn_identity(ident, train_ids, test_ids):
    """For each test protein, max sequence identity to any protein in train_ids."""
    if len(train_ids) == 0:
        return np.zeros(len(test_ids))
    return np.asarray(ident)[np.ix_(test_ids, train_ids)].max(1)
