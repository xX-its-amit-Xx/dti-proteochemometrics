"""Embed every unique protein sequence of the chosen datasets with the chosen ESM-2 sizes (CPU, cached)."""
import sys, argparse
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pcm import data, embed
from pcm.config import SUBSAMPLE

ap = argparse.ArgumentParser()
ap.add_argument("--datasets", nargs="+", default=["davis", "kiba", "chembl", "bindingdb"])
ap.add_argument("--models", nargs="+", default=["esm8m", "esm35m", "esm150m"])
a = ap.parse_args()
for m in a.models:
    seqs = []
    for d in a.datasets:
        try:
            ds = data.subsample(data.LOADERS[d](), **SUBSAMPLE[d])
        except FileNotFoundError:
            print("skip (not fetched)", d); continue
        seqs += list(ds.proteins.seq)
    print(m, "unique sequences:", len(set(seqs)), flush=True)
    embed.embed_sequences(seqs, m)
