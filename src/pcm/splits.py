"""Honest train/test splits for pair data (compound, protein, value).

random         pairs shuffled: the test compound AND the test protein are usually seen in training (easy, optimistic)
cold_compound  whole compound GROUPS held out (Bemis-Murcko scaffolds, or Butina similarity clusters for cold_compound_sim)
cold_protein   whole protein GROUPS held out (gene name, or sequence-identity family for cold_family: no close relative left in training)
cold_both      fold i holds out compound-group i AND protein-group i; test = pairs where BOTH are held out,
               train = pairs where NEITHER is (pairs with exactly one held-out side are dropped: using them would leak)
"""
import numpy as np

SCHEMES = ("random", "cold_compound", "cold_protein", "cold_both")


def _group_folds(groups, k, rng):
    """Assign each distinct group to one of k folds, balancing group sizes (largest-first greedy with random ties)."""
    u, cnt = np.unique(groups, return_counts=True)
    order = np.lexsort((rng.random(len(u)), -cnt))
    load = np.zeros(k); fold = {}
    for i in order:
        f = int(np.argmin(load + rng.random(k) * 1e-6)); fold[u[i]] = f; load[f] += cnt[i]
    return np.array([fold[g] for g in groups])


def make_folds(scheme, cmp_group, prot_group, k=5, seed=0):
    """cmp_group / prot_group: per-PAIR arrays of group labels. Returns list of (train_idx, test_idx)."""
    rng = np.random.default_rng(seed)
    n = len(cmp_group)
    if scheme == "random":
        f = rng.permutation(n) % k
        return [(np.where(f != i)[0], np.where(f == i)[0]) for i in range(k)]
    if scheme == "cold_compound":
        f = _group_folds(np.asarray(cmp_group), k, rng)
        return [(np.where(f != i)[0], np.where(f == i)[0]) for i in range(k)]
    if scheme == "cold_protein":
        f = _group_folds(np.asarray(prot_group), k, rng)
        return [(np.where(f != i)[0], np.where(f == i)[0]) for i in range(k)]
    if scheme == "cold_both":
        fc = _group_folds(np.asarray(cmp_group), k, rng)
        fp = _group_folds(np.asarray(prot_group), k, rng)
        return [(np.where((fc != i) & (fp != i))[0], np.where((fc == i) & (fp == i))[0]) for i in range(k)]
    raise ValueError(scheme)


def check_no_leak(scheme, folds, cmp_group, prot_group):
    """Raises if a held-out group appears in training. Used by the tests and by every benchmark run."""
    cg, pg = np.asarray(cmp_group), np.asarray(prot_group)
    for tr, te in folds:
        assert not (set(tr) & set(te)), "pair in both train and test"
        if scheme in ("cold_compound", "cold_both"):
            assert not (set(cg[tr]) & set(cg[te])), "compound group leaked"
        if scheme in ("cold_protein", "cold_both"):
            assert not (set(pg[tr]) & set(pg[te])), "protein group leaked"
    return True


# Every scheme = (base split rule, which compound grouping, which protein grouping).
#   scaffold  = Bemis-Murcko scaffold      chemotype = Butina cluster of ECFP4 Tanimoto (analogues stay together)
#   gene      = gene name / UniProt accession   family = sequence-identity cluster (see similarity.protein_families)
SPECS = {
    "random":            ("random", None, None),
    "cold_compound":     ("cold_compound", "scaffold", None),
    "cold_compound_sim": ("cold_compound", "chemotype", None),
    "cold_protein":      ("cold_protein", None, "gene"),
    "cold_family":       ("cold_protein", None, "family"),
    "cold_both":         ("cold_both", "scaffold", "gene"),
    "cold_both_strict":  ("cold_both", "chemotype", "family"),
}


def scheme_folds(scheme, groups, k=5, seed=0):
    """groups: dict with per-PAIR label arrays under 'scaffold', 'chemotype', 'gene', 'family'."""
    base, cg, pg = SPECS[scheme]
    n = len(next(iter(groups.values())))
    cgl = groups[cg] if cg else np.zeros(n, int)
    pgl = groups[pg] if pg else np.zeros(n, int)
    folds = make_folds(base, cgl, pgl, k=k, seed=seed)
    check_no_leak(base, folds, cgl, pgl)
    return folds, cgl, pgl
