"""How cold is each split, really? For every dataset x scheme x repeat x fold: the size of the test fold and the similarity of each
test compound / test protein to its NEAREST training neighbour (max ECFP4 Tanimoto; max local-alignment sequence identity).
A 'cold' split whose test compounds still have a 0.8-Tanimoto analogue in training is not cold in the way a reader assumes.
    python -P scripts/split_diagnostics.py davis kiba chembl bindingdb [--repeats 2]
Writes results/tables/split_diagnostics.csv (one row per fold). No models are trained."""
import sys, argparse
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src")); sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from pcm import data, splits, similarity
from pcm.config import SUBSAMPLE, K
from pcm.paths import TABLES
from run_benchmarks import group_labels
from build_similarity import get_ident

ap = argparse.ArgumentParser(); ap.add_argument("datasets", nargs="+"); ap.add_argument("--repeats", type=int, default=2); a = ap.parse_args()
rows = []
for name in a.datasets:
    ds = data.subsample(data.LOADERS[name](), **SUBSAMPLE[name]); P = ds.pairs
    sid = pd.factorize(ds.proteins.seq)[0][P.prot.values]; key = P.cmp.values.astype(np.int64) * 100000 + sid   # (compound, identical sequence) pair id
    G = group_labels(ds); ident = get_ident(name, ds); fps = similarity.fingerprints(list(ds.compounds.smiles))
    for scheme in splits.SPECS:
        for rep in range(a.repeats):
            folds, _, _ = splits.scheme_folds(scheme, G, k=K, seed=1000 * rep + 7)
            for fi, (tr, te) in enumerate(folds):
                if len(te) < 20:
                    continue
                trc, tec = np.unique(P.cmp.values[tr]), np.unique(P.cmp.values[te])
                trp, tep = np.unique(P.prot.values[tr]), np.unique(P.prot.values[te])
                t = similarity.nn_tanimoto(fps, trc, tec); q = similarity.nn_identity(ident, trp, tep)
                rows.append(dict(dataset=name, scheme=scheme, rep=rep, fold=fi, n_train=len(tr), n_test=len(te), n_test_cmp=len(tec), n_test_prot=len(tep),
                                 tani_median=np.median(t), tani_p90=np.quantile(t, .9), tani_frac_ge_0p7=(t >= .7).mean(),
                                 ident_median=np.median(q), ident_p90=np.quantile(q, .9), ident_max=q.max(), ident_frac_ge_0p4=(q >= .4).mean(), dup_pair_frac=float(np.isin(key[te], key[tr]).mean())))
        print(name, scheme, "done", flush=True)
D = pd.DataFrame(rows); out = TABLES / "split_diagnostics.csv"
if out.exists():
    D = pd.concat([pd.read_csv(out)[lambda d: ~d.dataset.isin(a.datasets)], D])
D.to_csv(out, index=False)
