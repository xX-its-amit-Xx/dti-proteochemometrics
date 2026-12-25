"""Run configuration in one place: the seeded subsampling rule per dataset and the benchmark grid."""
SEED = 0
SUBSAMPLE = {   # kwargs for data.subsample (documented rule: most-measured first, seeded tie-break, then seeded pair sample)
    "davis": dict(),
    "kiba": dict(max_compounds=800),             # all 229 proteins, the 800 most-measured of 2,111 compounds
    "chembl": dict(max_proteins=250, max_compounds=6000, max_pairs=45000, seed=SEED),
    "bindingdb": dict(max_proteins=250, max_compounds=6000, max_pairs=45000, seed=SEED),
}
COMPOUND_REPS = ["ecfp", "rdkit", "smiles", "graph"]
PROTEIN_REPS = ["aac", "esm8m", "esm35m", "esm150m"]
PROT_DIM = 48        # PCA dimension for protein embeddings (fitted on the dataset's proteins, label-free)
STACK_BASES = [("ecfp", "esm35m"), ("rdkit", "esm35m"), ("smiles", "esm35m"), ("graph", "esm35m"),
               ("ecfp", "esm150m"), ("ecfp", "aac")]
K = 5
# kinases scanned in silico (names as they appear in Davis; all have a UniProt entry with annotated ATP-binding / active-site residues)
SCAN_KINASES = ["ABL1", "EGFR", "SRC", "CDK2", "AURKA", "BRAF", "MET", "KIT", "FLT3", "LCK", "CHEK1", "PLK1", "ALK", "BTK",
                "GSK3B", "PIM1", "SYK", "FGFR1", "ERBB2", "RET", "PAK1", "ROCK1", "AKT1", "CSNK2A1"]
