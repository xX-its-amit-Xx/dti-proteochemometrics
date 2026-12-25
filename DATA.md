# Data

Everything is public and fetched by scripts (no sign-in, no credentials, generic client name `dti-pcm-research-client`). Raw files live
in a scratch folder (`PCM_SCRATCH`, default `~/pcm_scratch`; set it to any folder with ~30 GB free), **never in the repo**; the repo
carries only `data/MANIFEST.tsv` (bytes + SHA-256 + URL of every pinned file). **Read method** says how I read each source:
FULL = the files themselves were opened and parsed; the licence column says what I read the terms from.

| Source | What it gives | Where | Licence / terms (as read) | Read | Fetched by |
|---|---|---|---|---|---|
| **Davis** kinase-inhibitor Kd matrix | 68 compounds x 442 kinases (incl. mutants), Kd in nM; 30,056 pairs, 69.6% at the assay ceiling | text matrices mirrored in the DeepDTA GitHub repo (`hkmztrk/DeepDTA`, `data/davis/`); original: Davis et al. 2011 supplement | **The mirror repo declares no licence** (GitHub API: `license: null`). Original data come from a Nature Biotechnology paper's supplement. We **download for local analysis only and do not redistribute** the files (they are not in this repo). | FULL (parsed) | `scripts/fetch_data.py` (SHA-256 pinned) |
| **KIBA** | 2,111 compounds x 229 kinases, KIBA score (higher = tighter), 118,254 pairs | same mirror (`kiba_binding_affinity_v2.txt`); original: Tang et al. 2014 | same as above: no licence declared on the mirror; not redistributed | FULL | same |
| **ChEMBL 37** Kd/Ki | human single-protein targets, biochemical assays, relation "=", pChEMBL, no mutant, no validity flag | EBI FTP `chembl_37_sqlite.tar.gz` (5.4 GB), read-only SQLite query in `scripts/extract_chembl.py` | **CC BY-SA 3.0** (ChEMBL's stated licence). Share-alike: any redistributed derivative of ChEMBL rows must carry the same licence. We redistribute none of the rows. | FULL | `scripts/fetch_data.py`, `scripts/extract_chembl.py` |
| **BindingDB** "curated from articles" | 93,709 rows; we use exact Kd/Ki, human, single-chain targets: 10,341 pairs, 84 proteins (>= 40 measurements each) | `https://www.bindingdb.org/rwd/bind/downloads/BindingDB_BindingDB_Articles_202612_tsv.zip` (release **202612**) | Read from BindingDB's own info page on 2026-12-25 (full page text): "All data curated by BindingDB staff are provided under the **Creative Commons Attribution 4.0** License"; rows imported from ChEMBL keep ChEMBL's **CC BY-SA 3.0**. The file's `Curation/DataSource` column marks 426 of 93,709 rows as `ChEMBL`; **0 of them survive our filters** (human, single chain, exact Kd/Ki) and the loader drops that source explicitly, so the CC BY 4.0 term is the one that applies. Attribution: BindingDB (bindingdb.org), release 202612. | FULL | `scripts/fetch_data.py` |
| **UniProt** annotations | canonical sequence + "Binding site" + "Active site" features for the 24 scanned kinases | `https://rest.uniprot.org` (documented REST) | **CC BY 4.0** (UniProt's stated licence). **Attribution: "UniProt: the Universal Protein Knowledgebase" (The UniProt Consortium, Nucleic Acids Research); the residue labels in `results/tables/alascan_residues_esm35m.csv.gz` (columns `label`, `uniprot_pos`, `acc`) derive from these entries (entries fetched through the REST API on 2026-12-24; release number not recorded).** | FULL | `scripts/fetch_uniprot_sites.py` |
| **ESM-2** weights | 8M, 35M, 150M parameter checkpoints | Hugging Face `facebook/esm2_t6_8M_UR50D`, `_t12_35M_UR50D`, `_t30_150M_UR50D` | MIT (model-card licence; **not re-checked against the live card in this session**) | weights loaded | `src/pcm/embed.py` (cached) |

## Where else the data live (searched; and what happened)
| Place | Result |
|---|---|
| Therapeutics Data Commons on Harvard Dataverse (Davis, KIBA, BindingDB Kd/Ki/IC50; listed as CC0 by a search result) | **wall**: the Dataverse API redirected to a status page / returned 403 for our client; not retried or worked around. Same underlying data reached through the DeepDTA mirror and BindingDB directly. |
| ChEMBL REST API | reachable, but ~100 s per 250 rows when tried, so the bulk SQLite release was used instead |
| ChEMBL IC50 / Ki beyond what we pulled; BindingDB patents / PubChem / ChEMBL-derived files | **not fetched** in this version (IC50 is noisier and mixes assay formats; the ChEMBL-derived BindingDB file would duplicate ChEMBL). |
| PDBbind, BioLiP (structure-based affinity) | not fetched: need structures and a separate structure-based pipeline |
| SKEMPI 2.0 / ASEdb (experimental alanine scans for protein-protein interfaces) | **not fetched**; they describe protein-protein, not protein-small-molecule binding. Used instead: UniProt-annotated ATP-site residues and the real point mutants inside Davis (see FINDINGS) |
| Papers' supplements, Zenodo, Kaggle | Davis/KIBA exist as third-party reposts on Kaggle (one listed CC BY-SA 4.0 by a search result); not used because they are not the originals |
| "Public experimental alanine-scan data for kinase-inhibitor binding" | **not found by**: (a) the sources above, (b) one PubMed title query. A systematic literature sweep for kinase alanine scans was not done. |

## Subsampling rule (identical everywhere, seeded; `src/pcm/data.py::subsample`)
Keep the `max_proteins` proteins and `max_compounds` compounds with the most measurements (ties broken by a seeded shuffle), then, if
still above `max_pairs`, a seeded uniform sample of pairs. Settings in `src/pcm/config.py`. "Most measured" favours well-studied
chemistry and biology, which makes numbers on ChEMBL/BindingDB optimistic relative to the long tail.

**Pick this up from nothing:** `pip install -r requirements.txt && make all` (about the fetch above, then 1-3 hours on a laptop CPU).
