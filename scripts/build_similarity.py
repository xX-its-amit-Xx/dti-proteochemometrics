"""Pairwise protein sequence identity (cached) and the family / chemotype cluster labels used by the family-cold splits.
    python -P scripts/build_similarity.py davis kiba chembl bindingdb
Writes CACHE/ident_<dataset>.npy (identity matrix of the benchmark's proteins) and results/tables/family_clusters_<dataset>.csv."""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from pcm import data, similarity
from pcm.config import SUBSAMPLE
from pcm.paths import CACHE, TABLES


def get_ident(name, ds, workers=2):
    f = CACHE / f"ident_{name}.npy"
    if f.exists():
        return np.load(f)
    t = time.time(); M = similarity.identity_matrix(list(ds.proteins.seq), workers); np.save(f, M)
    print(name, "identity matrix", M.shape, f"{time.time()-t:.0f}s", flush=True); return M


if __name__ == "__main__":
    for name in sys.argv[1:]:
        ds = data.subsample(data.LOADERS[name](), **SUBSAMPLE[name])
        M = get_ident(name, ds)
        lab, cut = similarity.protein_families(M)
        sz = np.sort(np.bincount(lab)[1:])[::-1]
        print(name, "proteins", len(lab), "families", len(sz), "identity cut", cut, "largest", sz[:8].tolist(), flush=True)
        pd.DataFrame({"protein": ds.proteins.name, "family": lab}).to_csv(TABLES / f"family_clusters_{name}.csv", index=False)
