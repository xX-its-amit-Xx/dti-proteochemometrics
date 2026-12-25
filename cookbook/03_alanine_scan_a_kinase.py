"""Recipe 3 - In-silico alanine scan of one kinase. Mutates every residue to Ala, re-embeds with ESM-2, and ranks residues by how far the
embedding and a held-out-kinase affinity model move. Prints the top residues and whether UniProt annotates them as ATP-site / active-site.
    python cookbook/03_alanine_scan_a_kinase.py [--kinase CDK2] [--model esm35m]     (CPU: ~1-3 minutes for a 300-residue kinase)"""
import argparse, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np, pandas as pd
from pcm.paths import TABLES

ap = argparse.ArgumentParser(); ap.add_argument("--kinase", default="CDK2"); ap.add_argument("--model", default="esm35m"); ap.add_argument("--top", type=int, default=15)
a = ap.parse_args()
f = TABLES / f"alascan_residues_{a.model}.csv.gz"
if not f.exists() or a.kinase not in set(pd.read_csv(f).kinase):
    sys.argv = ["run_alascan"]; import importlib.util
    spec = importlib.util.spec_from_file_location("ra", Path(__file__).resolve().parents[1] / "scripts" / "run_alascan.py"); ra = importlib.util.module_from_spec(spec)
    import pcm.config as C; C.SCAN_KINASES[:] = [a.kinase]; spec.loader.exec_module(ra); ra.main()
d = pd.read_csv(f); d = d[(d.kinase == a.kinase) & (~d.is_ala)]
print(f"{a.kinase}: {len(d)} scanned residues, {int(d.label.sum())} annotated (UniProt binding/active site)")
for sc in ("d_aff", "d_emb", "llr"):
    t = d.sort_values(sc, ascending=False).head(a.top)
    print(f"\ntop {a.top} by {sc}: " + " ".join(f"{r.aa}{r.pos}{'*' if r.label else ''}" for r in t.itertuples()) + f"   ({int(t.label.sum())}/{a.top} annotated; * = annotated)")
print(f"\nbase rate of annotated residues: {d.label.mean():.3f}  (a random top-{a.top} would hit about {a.top*d.label.mean():.1f})")
