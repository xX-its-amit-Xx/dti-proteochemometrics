"""In-silico alanine scan in embedding space.

For a protein of length L: replace residue i by alanine (i = 1..L, skipping residues that already are Ala), re-embed the
mutant with the SAME frozen protein language model, and read two numbers per position:

  d_emb    1 - cos(e_wt, e_mut)                      how far the whole-protein embedding moved
  d_aff    mean over reference compounds of |f(c, e_mut) - f(c, e_wt)|   how far a trained affinity model's prediction moved
           (f is trained WITHOUT the scanned protein and its relatives: same gene group, same sequence-identity family, or >= 40% identity)

plus two controls: a residue-type prior (what fraction of annotated residues across OTHER proteins have this amino acid)
and the language model's own zero-shot score, log p(wt) - log p(Ala) at that position (Meier et al. 2021 'wt-marginal').
"""
import numpy as np
import torch
from . import embed

AA = "ACDEFGHIKLMNPQRSTVWY"


class AffinityMLP(torch.nn.Module):
    def __init__(self, dc, dp, h=256, drop=0.15):
        super().__init__()
        self.c = torch.nn.Sequential(torch.nn.Linear(dc, h), torch.nn.ReLU(), torch.nn.Dropout(drop))
        self.p = torch.nn.Sequential(torch.nn.Linear(dp, h), torch.nn.ReLU(), torch.nn.Dropout(drop))
        self.o = torch.nn.Sequential(torch.nn.Linear(2 * h + h, h), torch.nn.ReLU(), torch.nn.Linear(h, 1))

    def forward(self, c, p):
        a, b = self.c(c), self.p(p)
        return self.o(torch.cat([a, b, a * b], 1)).squeeze(1)  # product term lets compound and protein interact smoothly


def train_affinity(C, Pm, ci, pi, y, epochs=25, seed=0, lr=2e-3, wd=1e-4):
    """C: compound features (n_c,dc), Pm: protein embeddings (n_p,dp) already standardised. Returns (model, y_mean)."""
    torch.manual_seed(seed); import os; torch.set_num_threads(int(os.environ.get("PCM_THREADS", "2")))
    m = AffinityMLP(C.shape[1], Pm.shape[1])
    opt = torch.optim.AdamW(m.parameters(), lr=lr, weight_decay=wd)
    Ct, Pt = torch.tensor(C), torch.tensor(Pm)
    ci, pi = torch.tensor(ci), torch.tensor(pi); yt = torch.tensor(y, dtype=torch.float32); mu = float(yt.mean())
    n = len(yt); g = torch.Generator().manual_seed(seed)
    for _ in range(epochs):
        perm = torch.randperm(n, generator=g)
        m.train()
        for i in range(0, n, 256):
            b = perm[i:i + 256]
            loss = torch.nn.functional.mse_loss(m(Ct[ci[b]], Pt[pi[b]]), yt[b] - mu)
            opt.zero_grad(); loss.backward(); opt.step()
    return m.eval(), mu


def predict(m, mu, C, pvec):
    """Predict for every row of C against ONE protein vector -> (n_c,)"""
    with torch.no_grad():
        return m(torch.tensor(C), torch.tensor(np.repeat(pvec[None], len(C), 0))).numpy() + mu


def wt_marginal_llr(seq, model_name="esm35m"):
    """Zero-shot language-model score per position: log p(wt aa) - log p(Ala aa), one unmasked forward pass."""
    from transformers import AutoTokenizer, EsmForMaskedLM
    tok = AutoTokenizer.from_pretrained(embed.MODELS[model_name]); lm = EsmForMaskedLM.from_pretrained(embed.MODELS[model_name]).eval()
    s = embed._clean(seq)[:embed.WIN]
    enc = tok(s, return_tensors="pt")
    with torch.no_grad():
        lp = torch.log_softmax(lm(**enc).logits[0, 1:-1], -1)
    ia = tok.convert_tokens_to_ids("A")
    iw = enc["input_ids"][0, 1:-1]
    out = np.full(len(seq), np.nan)
    out[:len(s)] = (lp[torch.arange(len(s)), iw] - lp[:, ia]).numpy()
    return out


def scan(seq, bundle, max_len=embed.WIN):
    """Embeddings of the wild type and every Ala mutant. Returns (e_wt, E_mut (L,d), is_ala)."""
    seq = embed._clean(seq)
    e_wt = embed.embed_one(seq, bundle)
    E = np.full((len(seq), len(e_wt)), np.nan, dtype=np.float32)
    isala = np.array([c == "A" for c in seq])
    for i, c in enumerate(seq):
        if c == "A":
            E[i] = e_wt
        else:
            E[i] = embed.embed_one(seq[:i] + "A" + seq[i + 1:], bundle)
    return e_wt, E, isala


def cos_dist(a, B):
    a = a / np.linalg.norm(a); B = B / np.linalg.norm(B, axis=1, keepdims=True)
    return 1 - B @ a


def map_positions(query, ref):
    """Map each residue of `query` (our construct) to the 1-based position in `ref` (UniProt canonical), -1 if unaligned.
    Local alignment, exact matches only count."""
    from Bio import Align
    al = Align.PairwiseAligner(); al.mode = "local"; al.match_score = 2; al.mismatch_score = -1
    al.open_gap_score = -4; al.extend_gap_score = -1
    best = al.align(query, ref)[0]
    mp = np.full(len(query), -1)
    for (qs, qe), (rs, re_) in zip(*best.aligned):
        for k in range(qe - qs):
            if query[qs + k] == ref[rs + k]:
                mp[qs + k] = rs + k + 1
    return mp
