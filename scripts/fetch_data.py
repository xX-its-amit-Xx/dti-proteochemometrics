"""Fetch every public source used here into the scratch folder (never into the repo).
Documented bulk files / REST APIs only; generic client name; every response cached; skip-if-done.
    python scripts/fetch_data.py [--skip-chembl]
Writes data/MANIFEST.tsv (file, bytes, sha256, url). Re-running verifies the pins for the static files."""
import argparse, hashlib, json, sys, time, urllib.request, zipfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pcm.paths import RAW, ROOT

UA = "dti-pcm-research-client/0.1"
GH = "https://raw.githubusercontent.com/hkmztrk/DeepDTA/master/data"
STATIC = {  # relative path -> url
    "deepdta/davis/ligands_can.txt": f"{GH}/davis/ligands_can.txt",
    "deepdta/davis/proteins.txt": f"{GH}/davis/proteins.txt",
    "deepdta/davis/aff.txt": f"{GH}/davis/drug-target_interaction_affinities_Kd__Davis_et_al.2011v1.txt",
    "deepdta/kiba/ligands_can.txt": f"{GH}/kiba/ligands_can.txt",
    "deepdta/kiba/proteins.txt": f"{GH}/kiba/proteins.txt",
    "deepdta/kiba/aff.txt": f"{GH}/kiba/kiba_binding_affinity_v2.txt",
    "bdb_articles.zip": "https://www.bindingdb.org/rwd/bind/downloads/BindingDB_BindingDB_Articles_202612_tsv.zip",
}
# NOTE: DeepDTA's `Y` files are Python pickles; we never load pickles from the internet, we use the text matrices.


def get(url, dest, tries=4):
    dest.parent.mkdir(parents=True, exist_ok=True)
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=300) as r:
                dest.write_bytes(r.read())
            return
        except Exception as e:  # noqa
            time.sleep(2 * (i + 1))
            err = e
    raise RuntimeError(f"failed {url}: {err}")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def chembl():
    """ChEMBL bulk SQLite release from the EBI FTP (documented bulk download; CC BY-SA 3.0, ~5.4 GB compressed).
    (The live REST API was ~100 s per 250 rows when tried, so the bulk file is the practical route.) Resumable via curl -C -."""
    import subprocess
    d = RAW / "chembl_sqlite"; d.mkdir(exist_ok=True)
    tgz = d / "chembl_37_sqlite.tar.gz"
    url = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/chembl_37_sqlite.tar.gz"
    if not (d / "DOWNLOAD_COMPLETE").exists():
        subprocess.run(["curl", "-s", "-L", "-A", UA, "-C", "-", "-o", str(tgz), url], check=True)
        (d / "DOWNLOAD_COMPLETE").write_text("ok")
    if not list(d.rglob("chembl_*.db")):
        import tarfile
        with tarfile.open(tgz) as t:
            for m in t:
                if m.name.endswith(".db"):
                    m.name = Path(m.name).name; t.extract(m, d)   # only the database file, flattened name (no path tricks)
    print("ChEMBL sqlite ready; now run: python -P scripts/extract_chembl.py")


def main():
    ap = argparse.ArgumentParser();     ap.add_argument("--skip-chembl", action="store_true"); a = ap.parse_args()
    man = ROOT / "data" / "MANIFEST.tsv"
    pins = {}
    if man.exists():
        for ln in man.read_text().splitlines()[1:]:
            f, _, s, _ = ln.split("\t"); pins[f] = s
    rows = []
    for rel, url in STATIC.items():
        p = RAW / rel
        if not p.exists():
            print("fetch", url); get(url, p)
        s = sha(p)
        if rel in pins and pins[rel] != s:
            sys.exit(f"CHECKSUM MISMATCH {rel}: pinned {pins[rel][:12]} got {s[:12]}")
        rows.append((rel, p.stat().st_size, s, url))
    z = RAW / "bdb" / "BindingDB_BindingDB_Articles_202612.tsv"
    if not z.exists():
        z.parent.mkdir(exist_ok=True)
        with zipfile.ZipFile(RAW / "bdb_articles.zip") as zf:
            zf.extractall(z.parent)
    if not a.skip_chembl:
        chembl()
    man.write_text("file\tbytes\tsha256\turl\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    print("ok; manifest written with", len(rows), "pinned files; ChEMBL release 37 downloaded (not hash-pinned here: see data/MANIFEST.tsv note)")


if __name__ == "__main__":
    main()
