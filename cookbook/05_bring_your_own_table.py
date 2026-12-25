"""Recipe 5 - Your own data. Give a CSV with columns smiles, sequence, value (bigger = tighter binding, e.g. pKd) and get the honest
four-regime report. With no argument it first builds a demo CSV from a seeded 12-compound x 25-kinase corner of Davis (real data).
    python cookbook/05_bring_your_own_table.py [my.csv]"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from pcm import data, api
from pcm.paths import CACHE

if len(sys.argv) > 1:
    df = pd.read_csv(sys.argv[1])
else:
    d = data.load_davis(); rng = np.random.default_rng(0)
    c = rng.choice(len(d.compounds), 40, replace=False); p = rng.choice(len(d.proteins), 60, replace=False)
    s = d.pairs[d.pairs.cmp.isin(c) & d.pairs.prot.isin(p)]
    df = pd.DataFrame({"smiles": d.compounds.smiles.values[s.cmp], "sequence": d.proteins.seq.values[s.prot], "value": s.y.values})
    df.to_csv(CACHE / "demo_table.csv", index=False); print("demo table:", len(df), "rows ->", CACHE / "demo_table.csv")
ds = api.dataset_from_table(df)
print(api.honest_report(ds, "ecfp", "esm8m", repeats=1).round(3).to_string(index=False))
print("\nA model that beats additive_means in the cold rows has learned something about interaction; one that does not has only memorised averages.")
