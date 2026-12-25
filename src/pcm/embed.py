"""Protein embeddings from public ESM-2 checkpoints (MIT licence, facebook/esm2_*), run on CPU.

Mean-pooled last-layer residue states: one fixed-length vector per protein. Embed each UNIQUE sequence once and cache
to the scratch folder, keyed by (model, sha1 of sequence). Sequences longer than 1022 residues (the model's window) are cut
into consecutive windows whose residue states are averaged residue-weighted.

ProtT5 (Rostlab/prot_t5_xl_uniref50, ~1.2 B parameters encoder, needs `sentencepiece`, which is not installed here)
was NOT RUN. See docs/METHODS.md.
"""
import hashlib, os, time
from pathlib import Path
import numpy as np
from .paths import CACHE

MODELS = {"esm8m": "facebook/esm2_t6_8M_UR50D", "esm35m": "facebook/esm2_t12_35M_UR50D",
          "esm150m": "facebook/esm2_t30_150M_UR50D"}
WIN = 1022


def _key(model, seq):
    return hashlib.sha1(f"{model}|{seq}".encode()).hexdigest()


def _load(model):
    import torch
    from transformers import AutoTokenizer, EsmModel
    torch.set_num_threads(int(os.environ.get("PCM_THREADS", "4")))
    tok = AutoTokenizer.from_pretrained(MODELS[model])
    m = EsmModel.from_pretrained(MODELS[model], add_pooling_layer=False).eval()
    return tok, m


def _clean(seq):
    return "".join(c if c in "ACDEFGHIKLMNPQRSTVWY" else "X" for c in seq.upper())


def embed_sequences(seqs, model="esm35m", verbose=True):
    """-> float32 array (len(seqs), hidden). Cached per unique sequence."""
    import torch
    d = CACHE / "emb" / model
    d.mkdir(parents=True, exist_ok=True)
    uniq = sorted(set(seqs), key=len)
    todo = [s for s in uniq if not (d / f"{_key(model, s)}.npy").exists()]
    if todo:
        tok, m = _load(model)
        t0 = time.time()
        for n, s in enumerate(todo):
            s = _clean(s)
            tot, cnt = None, 0
            for i in range(0, len(s), WIN):
                chunk = s[i:i + WIN]
                enc = tok(chunk, return_tensors="pt")
                with torch.no_grad():
                    h = m(**enc).last_hidden_state[0, 1:-1]  # drop <cls>, <eos>
                v = h.sum(0).numpy()
                tot = v if tot is None else tot + v
                cnt += h.shape[0]
            np.save(d / f"{_key(model, todo[n])}.npy", (tot / cnt).astype(np.float32))
            if verbose and (n % 25 == 0):
                print(f"[{model}] {n+1}/{len(todo)} len={len(s)} {time.time()-t0:.0f}s", flush=True)
    return np.stack([np.load(d / f"{_key(model, s)}.npy") for s in seqs])


def embed_one(seq, model_bundle):
    """Embed ONE sequence with an already loaded (tok, model); used by the alanine scan (many mutants)."""
    import torch
    tok, m = model_bundle
    s = _clean(seq)
    tot, cnt = None, 0
    for i in range(0, len(s), WIN):
        enc = tok(s[i:i + WIN], return_tensors="pt")
        with torch.no_grad():
            h = m(**enc).last_hidden_state[0, 1:-1]
        v = h.sum(0).numpy()
        tot = v if tot is None else tot + v
        cnt += h.shape[0]
    return (tot / cnt).astype(np.float32)


load_model = _load
