"""Validate 'embed the mutant, predict the shift' against REAL experimental point-mutant data inside Davis:
for each gene that has a wild-type entry and mutant entries (different sequence), the experimental effect of the mutation on
compound c is dpKd = pKd(mutant, c) - pKd(wild type, c). The model is trained WITHOUT that gene and its relatives (same gene group, same sequence-identity family, or >= 40% identity).
    python -P scripts/run_mutant_validation.py [--model esm35m]
Writes $PCM_SCRATCH/cache/derived/mutant_validation_<model>.csv (one row per mutant x compound)."""
import argparse, re, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src")); sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from pcm import data, embed, alascan, models, similarity
from pcm.config import SUBSAMPLE
from pcm.paths import TABLES, DERIVED


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--model", default="esm35m"); ap.add_argument("--seeds", type=int, default=2)
    a = ap.parse_args()
    from build_similarity import get_ident
    ds = data.subsample(data.load_davis(), **SUBSAMPLE["davis"]); ident = get_ident("davis", ds); fam, _ = similarity.protein_families(ident); names = ds.proteins.name.tolist(); seqs = ds.proteins.seq.tolist(); grp = ds.proteins.group.values
    # FINDING: the DeepDTA protein file stores the WILD-TYPE sequence under every mutant name (75 mutant entries, 0 differ).
    # So we build each mutant sequence ourselves from the single substitution in its name (e.g. T315I) and keep it only if
    # the residue at that position in the wild-type sequence equals the stated original residue (numbering sanity check).
    sub = re.compile(r"^\(([A-Z])(\d+)([A-Z])\)$")
    mut_seq, n_try, n_ok = {}, 0, 0
    for i, nm in enumerate(names):
        g = nm.split("(")[0]
        m = sub.match(nm[len(g):]) if "(" in nm and g in names else None
        if m:
            n_try += 1; w = seqs[names.index(g)]; aa0, pos, aa1 = m.group(1), int(m.group(2)), m.group(3)
            if pos <= len(w) and w[pos - 1] == aa0:
                mut_seq[i] = w[:pos - 1] + aa1 + w[pos:]; n_ok += 1
    print(f"single-substitution mutant entries: {n_try}; wild-type residue matched at the stated position: {n_ok}", flush=True)
    seqs_mut = list(seqs)
    for i, q in mut_seq.items():
        seqs_mut[i] = q
    C = models.compound_matrix(ds.compounds.smiles, "ecfp")
    E = embed.embed_sequences(seqs_mut, a.model); mu, sd = E.mean(0), E.std(0) + 1e-6; Ez = ((E - mu) / sd).astype(np.float32)
    Y = np.full((len(ds.compounds), len(names)), np.nan); Y[ds.pairs.cmp, ds.pairs.prot] = ds.pairs.y; cens = np.zeros_like(Y, bool)
    cens[ds.pairs.cmp, ds.pairs.prot] = ds.pairs.censored
    rows = []
    for g in sorted(set(grp)):
        if g not in names:
            continue
        w = names.index(g)
        muts = [i for i in mut_seq if grp[i] == g]
        if not muts:
            continue
        t0 = time.time()
        relative = (grp == g) | (fam == fam[w]) | (ident[w] >= 0.4)
        train = ds.pairs[~relative[ds.pairs.prot.values]]
        ms = [alascan.train_affinity(C, Ez, train.cmp.values, train.prot.values, train.y.values, seed=s) for s in range(a.seeds)]
        pw = np.mean([alascan.predict(m, y0, C, Ez[w]) for m, y0 in ms], 0)
        for i in muts:
            pmut = np.mean([alascan.predict(m, y0, C, Ez[i]) for m, y0 in ms], 0)
            nd = 1
            for c in range(len(C)):
                rows.append(dict(gene=g, mutant=names[i], n_subst=nd, cmp=c, pred_delta=pmut[c] - pw[c], exp_delta=Y[c, i] - Y[c, w],
                                 both_censored=bool(cens[c, i] and cens[c, w]), any_censored=bool(cens[c, i] or cens[c, w])))
        print(g, len(muts), "mutants", f"{time.time()-t0:.0f}s", flush=True)
    pd.DataFrame(rows).to_csv(DERIVED / f"mutant_validation_{a.model}.csv", index=False)


if __name__ == "__main__":
    main()
