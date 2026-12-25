"""In-silico alanine scan of Davis kinases in ESM-2 embedding space, with held-out-protein affinity models.
For every scanned kinase K: train an affinity MLP on all Davis pairs whose protein is NOT a relative of K (same gene group, same
sequence-identity family cluster, or >= 40% local-alignment identity to K: SRC/LCK, CDK2/CDK5 and the like are all removed), scan K
(each residue -> Ala, re-embed), and write one row per residue with the scores and the UniProt annotation label.
    python -P scripts/run_alascan.py [--model esm35m] [--max-len 700]
Skip-if-done per kinase (scan embeddings cached in the scratch folder)."""
import argparse, json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src")); sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from pcm import data, embed, alascan, models, similarity
from pcm.config import SUBSAMPLE
from pcm.config import SCAN_KINASES
from pcm.paths import RAW, CACHE, TABLES


def labels_for(name, seq):
    j = json.loads((RAW / "uniprot" / f"{name}.json").read_text())["results"][0]
    ref = j["sequence"]["value"]
    mp = alascan.map_positions(seq, ref)
    pos = set()
    for ft in j["features"]:
        a, b = ft["location"]["start"]["value"], ft["location"]["end"]["value"]
        if ft["type"] in ("Binding site", "Active site") and a is not None and b is not None:
            pos.update(range(a, b + 1))
    lab = np.array([(m in pos) for m in mp]); return lab, mp, j["primaryAccession"], len(pos)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--model", default="esm35m"); ap.add_argument("--max-len", type=int, default=700)
    ap.add_argument("--seeds", type=int, default=2); a = ap.parse_args()
    from build_similarity import get_ident
    ds = data.subsample(data.load_davis(), **SUBSAMPLE["davis"])
    ident = get_ident("davis", ds); fam, _cut = similarity.protein_families(ident)
    names = ds.proteins.name.tolist(); seqd = dict(zip(names, ds.proteins.seq))
    C = models.compound_matrix(ds.compounds.smiles, "ecfp")
    E = embed.embed_sequences(list(ds.proteins.seq), a.model)
    mu, sd = E.mean(0), E.std(0) + 1e-6
    Ez = ((E - mu) / sd).astype(np.float32)
    P = ds.pairs
    bundle = None
    out = TABLES / f"alascan_residues_{a.model}.csv.gz"
    done = set(pd.read_csv(out).kinase.unique()) if out.exists() else set()
    for k in SCAN_KINASES:
        if k in done or k not in seqd or not (RAW / "uniprot" / f"{k}.json").exists():
            continue
        seq = seqd[k]
        if len(seq) > a.max_len:
            print("skip (too long for the CPU budget)", k, len(seq)); continue
        t0 = time.time()
        lab, mp, acc, npos = labels_for(k, seq)
        if lab.sum() == 0:
            print("skip (no annotated residues in construct)", k); continue
        grp = ds.proteins.group.values; ki = names.index(k)
        relative = (grp == grp[ki]) | (fam == fam[ki]) | (ident[ki] >= 0.4)      # includes k itself
        train = P[~relative[P.prot.values]]
        max_id_train = float(ident[ki][~relative].max())
        preds = []
        for s in range(a.seeds):
            m, y0 = alascan.train_affinity(C, Ez, train.cmp.values, train.prot.values, train.y.values, seed=s)
            preds.append((m, y0))
        bundle = bundle or embed.load_model(a.model)
        f = CACHE / "scan" / a.model / f"{k}.npz"; f.parent.mkdir(parents=True, exist_ok=True)
        if f.exists():
            z = np.load(f); e_wt, Em, isala = z["e_wt"], z["Em"], z["isala"]
        else:
            e_wt, Em, isala = alascan.scan(seq, bundle); np.savez(f, e_wt=e_wt, Em=Em, isala=isala)
        wt_z = (e_wt - mu) / sd; mz = ((Em - mu) / sd).astype(np.float32)
        base = np.mean([alascan.predict(m, y0, C, wt_z.astype(np.float32)) for m, y0 in preds], 0)
        d_aff = np.zeros(len(seq)); d_signed = np.zeros(len(seq))
        for i in range(len(seq)):
            if isala[i]:
                continue
            pm = np.mean([alascan.predict(m, y0, C, mz[i]) for m, y0 in preds], 0)
            d_aff[i] = np.abs(pm - base).mean(); d_signed[i] = (pm - base).mean()
        d_emb = alascan.cos_dist(e_wt, Em)
        d_emb[isala] = np.nan; d_aff[isala] = np.nan; d_signed[isala] = np.nan   # an Ala->Ala "mutation" has no score: NaN, never 0
        llr = alascan.wt_marginal_llr(seq, a.model)
        df = pd.DataFrame({"kinase": k, "acc": acc, "pos": np.arange(1, len(seq) + 1), "uniprot_pos": mp, "aa": list(seq), "label": lab,
                           "is_ala": isala, "family": int(fam[ki]), "n_excluded_relatives": int(relative.sum() - 1), "max_identity_to_training": max_id_train, "d_emb": d_emb, "d_aff": d_aff, "d_aff_signed": d_signed, "llr": llr})
        df.loc[df.is_ala, "llr"] = np.nan
        df.to_csv(out, mode="a", header=not out.exists(), index=False)
        print(f"{k}: L={len(seq)} annotated={int(lab.sum())} {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
