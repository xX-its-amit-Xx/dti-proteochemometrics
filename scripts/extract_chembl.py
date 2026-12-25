"""Read the ChEMBL SQLite (read-only) and write one small TSV of Kd/Ki records for human single-protein targets.
Run as: python -P scripts/extract_chembl.py     (the database is third-party data: opened read-only, no extensions loaded)
Filters: pChEMBL present, relation '=', biochemical ('B') assay, no mutant variant, no data-validity flag, human target."""
import sqlite3, sys, csv
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pcm.paths import RAW

db = next((RAW / "chembl_sqlite").rglob("chembl_*.db"))
out = RAW / "chembl_kdki.tsv"
con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
con.execute("PRAGMA query_only=ON")
q = """
SELECT md.chembl_id, cs.canonical_smiles, td.chembl_id, cseq.accession, cseq.sequence, act.standard_type, act.pchembl_value
FROM activities act
JOIN assays a ON a.assay_id = act.assay_id
JOIN target_dictionary td ON td.tid = a.tid
JOIN target_components tc ON tc.tid = td.tid
JOIN component_sequences cseq ON cseq.component_id = tc.component_id
JOIN molecule_dictionary md ON md.molregno = act.molregno
JOIN compound_structures cs ON cs.molregno = md.molregno
WHERE act.standard_type IN ('Kd','Ki') AND act.standard_relation = '=' AND act.pchembl_value IS NOT NULL
  AND a.assay_type = 'B' AND a.variant_id IS NULL AND act.data_validity_comment IS NULL
  AND td.target_type = 'SINGLE PROTEIN' AND td.organism = 'Homo sapiens' AND cseq.sequence IS NOT NULL
"""
n = 0
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["mol", "smiles", "tgt", "acc", "seq", "type", "y"])
    for r in con.execute(q):
        w.writerow(r); n += 1
print("rows:", n, "->", out)
print("database file:", db.name)
