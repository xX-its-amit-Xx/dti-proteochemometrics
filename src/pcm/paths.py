"""Where things live. Big files (raw downloads, embeddings) go to a scratch folder, never into the repo."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRATCH = Path(os.environ.get("PCM_SCRATCH", str(Path.home() / "pcm_scratch")))   # set PCM_SCRATCH to any folder with ~30 GB free
RAW = SCRATCH / "raw"
CACHE = SCRATCH / "cache"          # embeddings, fingerprints, per-fold predictions
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
DERIVED = CACHE / "derived"        # per-pair predictions and per-pair mutant checks: derived from third-party measurements, so kept OUT of the repo tree
for _p in (RAW, CACHE, TABLES, FIGS, DERIVED):
    _p.mkdir(parents=True, exist_ok=True)
