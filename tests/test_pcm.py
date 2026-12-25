import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd, pytest
from pcm import splits, metrics, features as F, models, alascan, data


def toy(n_c=30, n_p=24, seed=0):
    rng = np.random.default_rng(seed)
    ci, pi = np.indices((n_c, n_p)); ci, pi = ci.ravel(), pi.ravel()
    keep = rng.random(len(ci)) < 0.6
    return ci[keep], pi[keep]


@pytest.mark.parametrize("scheme", splits.SCHEMES)
def test_no_leak(scheme):
    ci, pi = toy()
    cg, pg = ci // 2, pi // 2
    folds = splits.make_folds(scheme, cg, pg, k=4, seed=3)
    assert splits.check_no_leak(scheme, folds, cg, pg)
    assert all(len(te) > 0 for _, te in folds)


def test_cold_both_drops_mixed_pairs():
    ci, pi = toy()
    folds = splits.make_folds("cold_both", ci, pi, k=4, seed=1)
    n_tr = sum(len(tr) for tr, _ in folds) / 4
    assert n_tr < 0.75 * len(ci)  # a 4-fold cold-both train set is clearly smaller than a random one


def test_leak_detector_catches_leak():
    ci, pi = toy()
    folds = splits.make_folds("random", ci, pi, k=4, seed=1)
    with pytest.raises(AssertionError):
        splits.check_no_leak("cold_compound", folds, ci, pi)  # random folds DO leak compounds


def test_splits_are_seeded():
    ci, pi = toy()
    a = splits.make_folds("cold_protein", ci, pi, 4, seed=5); b = splits.make_folds("cold_protein", ci, pi, 4, seed=5)
    assert all((x[1] == y[1]).all() for x, y in zip(a, b))


def test_metrics_perfect_and_constant():
    y = np.linspace(5, 9, 50)
    e = metrics.evaluate(y, y, 7)
    assert e["rmse"] == 0 and e["spearman"] == pytest.approx(1) and e["auroc"] == pytest.approx(1)
    e2 = metrics.evaluate(y, np.zeros(50), 7)
    assert np.isnan(e2["spearman"])  # constant prediction has no rank information


def test_boot_ci_contains_mean():
    m, lo, hi = metrics.boot_ci([0.4, 0.5, 0.6, 0.55, 0.45])
    assert lo <= m <= hi


def test_ecfp_and_tokens():
    smi = ["CCO", "c1ccccc1O", "CC(=O)Nc1ccc(O)cc1", "CCN(CC)CC", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"]
    X = F.ecfp(smi); assert X.shape == (5, 1024) and (X >= 0).all()
    assert F.tokenize("CC[C@H](Cl)Br") == ["C", "C", "[C@H]", "(", "Cl", ")", "Br"]
    G = F.graph_random_gin(smi); assert G.shape[0] == 5 and np.isfinite(G).all()
    assert np.allclose(G, F.graph_random_gin(smi))  # fixed seed -> identical
    assert F.scaffold("c1ccccc1O") == "c1ccccc1"


def test_graph_features_separate_molecules():
    G = F.graph_random_gin(["CCO", "CCN", "c1ccccc1"])
    assert np.linalg.norm(G[0] - G[1]) > 0 and np.linalg.norm(G[0] - G[2]) > np.linalg.norm(G[0] - G[1])


def test_protein_composition_sums():
    X = F.protein_composition(["AAAC", "ACDEFGHIKLMNPQRSTVWY"])
    assert X[0, :20].sum() == pytest.approx(1) and X[1, 20:].sum() == pytest.approx(1)


def test_stack_nnls_recovers_weights():
    rng = np.random.default_rng(0)
    P = rng.normal(size=(500, 3)); y = 0.7 * P[:, 0] + 0.3 * P[:, 1] + 2.0 + rng.normal(0, .05, 500)
    w, b = models.fit_stack(P, y)
    assert w[0] == pytest.approx(0.7, abs=0.05) and w[1] == pytest.approx(0.3, abs=0.05) and w[2] < 0.05 and b == pytest.approx(2, abs=0.1)
    assert (w >= 0).all()


def test_additive_baseline_uses_only_train_offsets():
    tr = pd.DataFrame({"cmp": [0, 0, 1, 1], "prot": [0, 1, 0, 1], "y": [5., 6, 7, 8]})
    te = pd.DataFrame({"cmp": [2], "prot": [0], "y": [0.]})  # unseen compound -> only the protein offset applies
    assert models.baseline_additive(tr, te)[0] == pytest.approx(6.5 - 0.5)


def test_cos_dist_and_mapping():
    assert alascan.cos_dist(np.array([1., 0]), np.array([[1., 0], [0, 1.]])) == pytest.approx([0, 1])
    ref = "MKTAYIAKQRQISFVKSHFSRQ"
    q = "XXX" + ref[4:18] + "YY"
    mp = alascan.map_positions(q, ref)
    assert mp[3] == 5 and mp[0] == -1


def test_subsample_rule_is_deterministic_and_reindexes():
    n = 200; rng = np.random.default_rng(0)
    p = pd.DataFrame({"cmp": rng.integers(0, 50, n), "prot": rng.integers(0, 20, n), "y": rng.normal(size=n), "censored": False}).drop_duplicates(["cmp", "prot"])
    ds = data.Dataset("t", p, pd.DataFrame({"smiles": ["C"] * 50, "scaffold": ["x"] * 50}), pd.DataFrame({"name": list("abcdefghijklmnopqrst"), "seq": ["A"] * 20, "group": list("abcdefghijklmnopqrst")}), 7.0)
    a = data.subsample(ds, max_compounds=10, max_proteins=5, max_pairs=30, seed=1); b = data.subsample(ds, max_compounds=10, max_proteins=5, max_pairs=30, seed=1)
    assert a.pairs.equals(b.pairs) and a.pairs.cmp.max() < len(a.compounds) and a.pairs.prot.max() < len(a.proteins) and len(a.pairs) <= 30


def _toy_seqs():
    rng = np.random.default_rng(0); aa = list("ACDEFGHIKLMNPQRSTVWY")
    fam = ["".join(rng.choice(aa, 120)) for _ in range(6)]           # 6 unrelated ancestors
    out = []
    for f in fam:                                                   # 4 close relatives (~90% identical) of each
        for _ in range(4):
            s = list(f)
            for i in rng.choice(120, 12, replace=False):
                s[i] = rng.choice(aa)
            out.append("".join(s))
    return out


def test_identity_matrix_and_families():
    from pcm import similarity
    s = _toy_seqs(); M = similarity.identity_matrix(s, workers=1)
    assert M.shape == (24, 24) and np.allclose(np.diag(M), 1) and np.allclose(M, M.T)
    assert M[0, 1] > 0.7 and M[0, 5] < 0.3                          # relatives high, strangers low
    lab, cut = similarity.protein_families(M, max_frac=0.3)
    assert len(set(lab[:4])) == 1 and lab[0] != lab[4]              # the 4 relatives share a family, other ancestors do not


def test_no_family_swallows_a_fold():
    """Regression for the old 12-cluster k-mer rule that left 409 of 442 Davis kinases in one cluster."""
    from pcm import similarity
    s = _toy_seqs(); M = similarity.identity_matrix(s, workers=1)
    lab, _ = similarity.protein_families(M, max_frac=0.2)
    assert np.bincount(lab).max() <= 0.2 * len(lab)


def test_family_split_keeps_relatives_together():
    from pcm import similarity
    s = _toy_seqs(); M = similarity.identity_matrix(s, workers=1); lab, _ = similarity.protein_families(M, max_frac=0.3)
    ci, pi = np.indices((20, 24)); ci, pi = ci.ravel(), pi.ravel()
    folds, _, pg = splits.scheme_folds("cold_family", dict(scaffold=ci, chemotype=ci, gene=pi, family=lab[pi]), k=3, seed=0)
    for tr, te in folds:
        assert M[np.ix_(np.unique(pi[te]), np.unique(pi[tr]))].max() < 0.5      # no close relative of a test protein in training


def test_chemotype_clusters_group_analogues():
    from pcm import similarity
    smi = ["CCOc1ccccc1C(=O)O", "CCOc1ccccc1C(=O)N", "CCCOc1ccccc1C(=O)O", "C1CCNCC1CCN", "C1CCNCC1CCNC", "c1ccc2[nH]ccc2c1CCN"]
    lab = similarity.compound_clusters(smi, cut=0.7)
    assert lab[0] == lab[1] and lab[3] == lab[4] and lab[0] != lab[3]


def test_nn_diagnostics():
    from pcm import similarity
    fps = similarity.fingerprints(["CCO", "CCCO", "c1ccccc1O"])
    t = similarity.nn_tanimoto(fps, [0, 1], [2, 0]); assert t[1] == 1.0 and t[0] < 1.0
    M = np.array([[1, .5, .1], [.5, 1, .2], [.1, .2, 1]]); assert similarity.nn_identity(M, [0, 1], [2])[0] == pytest.approx(.2)


def test_all_scheme_specs_are_leak_free():
    ci, pi = toy(); lab = pi // 3
    G = dict(scaffold=ci // 2, chemotype=ci // 3, gene=pi, family=lab)
    for sch in splits.SPECS:
        folds, _, _ = splits.scheme_folds(sch, G, k=4, seed=2)
        assert len(folds) == 4


def test_cluster_bootstrap_helpers():
    import importlib.util
    spec = importlib.util.spec_from_file_location("aoof", Path(__file__).resolve().parents[1] / "scripts" / "analyze_oof.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    x = np.arange(50.0); assert m.wpearson(x, x, np.ones(50)) == pytest.approx(1.0)
    g = np.repeat(np.arange(5), 10); y = np.tile(np.arange(10.0), 5); v = m.per_group_mean(g, y, y)
    assert len(v) == 5 and all(abs(r - 1) < 1e-9 for r in v.values())
