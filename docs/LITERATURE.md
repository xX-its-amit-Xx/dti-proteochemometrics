# Literature (read-method tags are honest)

**Tags.** `EXISTS` = I searched PubMed by title/authors and a PMID came back for that paper; I did **not** read the paper
body here. `NOT READ` = cited from knowledge, not checked against any database in this session. **A resolving identifier is not a verified
citation**: none of the entries below has had its claims checked against its full text in this build. Claims in the docs that lean on a
paper are therefore "as the paper is generally described", and the numbers in FINDINGS.md are ours, measured here.

| Topic | Paper | Tag |
|---|---|---|
| Davis kinase data | Davis MI et al. Comprehensive analysis of kinase inhibitor selectivity. *Nat Biotechnol* 2011. PMID 22037378 | EXISTS |
| KIBA data | Tang J et al. Making sense of large-scale kinase inhibitor bioactivity data sets: a comparative and integrative analysis. *J Chem Inf Model* 2014. PMID 24521231 | EXISTS |
| KIBA binder threshold 12.1 | He T et al. SimBoost: a read-across approach for predicting drug-target binding affinities using gradient boosting machines. *J Cheminform* 2017 | NOT READ (threshold taken from the DeepDTA/SimBoost literature convention; not verified here) |
| Deep drug-target affinity | Öztürk H, Özgür A, Ozkirimli E. DeepDTA. *Bioinformatics* 2018. PMID 30423097 | EXISTS (also the source of the mirror we download Davis/KIBA matrices from) |
| Protein language model | Lin Z et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science* 2023. PMID 36927031 | EXISTS (ESM-2 weights: `facebook/esm2_*`, MIT licence per the model cards) |
| Protein language model (ProtT5) | Elnaggar A et al. ProtTrans. *IEEE TPAMI* 2022. PMID 34232869 | EXISTS; model **not run** here |
| Zero-shot mutation effects | Meier J et al. Language models enable zero-shot prediction of the effects of mutations on protein function. *NeurIPS* 2021 | NOT READ |
| Evaluation flaws for pair inputs | Park Y, Marcotte EM. Flaws in evaluation schemes for pair-input computational predictions. *Nat Methods* 2012. PMID 23223166 | EXISTS |
| Realistic DTI evaluation | Pahikkala T et al. Toward more realistic drug-target interaction predictions. *Brief Bioinform* 2015. PMID 24723570 | EXISTS |
| Proteochemometrics, descriptor benchmark | van Westen GJP et al. Benchmarking of protein descriptor sets in proteochemometric modeling (parts 1 and 2). *J Cheminform* 2013. PMIDs 24059694 and 24059743 (which is part 1 vs 2 not checked) | EXISTS |
| ECFP | Rogers D, Hahn M. Extended-connectivity fingerprints. *J Chem Inf Model* 2010. PMID 20426451 | EXISTS |
| SMILES regex tokeniser | Schwaller P et al. Molecular Transformer. *ACS Cent Sci* 2019 | NOT READ (a PubMed title search did not return it; the regex we use is a common re-implementation, not copied from the paper) |
| GIN message passing | Xu K et al. How powerful are graph neural networks? *ICLR* 2019 (arXiv 1810.00826) | NOT READ |
| SELFIES | Krenn M et al. Self-referencing embedded strings (SELFIES). *Mach Learn: Sci Technol* 2020 | NOT READ; **not run** (package not installed) |
| Alanine scanning | Cunningham BC, Wells JA. High-resolution epitope mapping of hGH-receptor interactions by alanine-scanning mutagenesis. *Science* 1989. PMID 2471267 | EXISTS |
| Stacked generalisation | Wolpert DH. Stacked generalization. *Neural Networks* 1992. doi 10.1016/S0893-6080(05)80023-1 | NOT READ |
| Gradient boosting | Ke G et al. LightGBM. *NeurIPS* 2017 | NOT READ |
| Databases | ChEMBL (Zdrazil et al. *NAR* 2024), BindingDB (Liu T et al. 2007 and the 2024 update), UniProt (UniProt Consortium *NAR* 2023) | NOT READ here; licences read from the providers' pages, see DATA.md |

**What was searched and not found.** Searching PubMed by title for "A hot spot of binding energy in a hormone-receptor interface"
(Clackson & Wells, a classic hot-spot paper) returned nothing under our phrasing, so it is not cited. *Not found by one PubMed
title query*, not proof it is absent.

## Related work and baselines that were NOT compared (added 2026-12-25 after an independent critique)
None of the following was run, and **none was read for this build**: the names and venues are from general knowledge and carry the tag
`NOT READ` (existence not checked in a database either; check before citing).
* **Learned drug-target affinity networks**: DeepDTA (Öztürk et al. 2018, already listed, used here only as the source of the data mirror),
  GraphDTA (Nguyen et al., *Bioinformatics* 2021) and later graph/attention models. Not trained: this repo uses frozen embeddings +
  boosted trees on CPU, so its numbers are **not** comparable to those papers' numbers, which mostly use random splits.
* **Cold-start DTI benchmarks**: the cold-start evaluation literature (Pahikkala et al. 2015, already listed; the TDC benchmark suites,
  Huang et al., NeurIPS Datasets & Benchmarks 2021; further work on protein-family and scaffold splits). We did not re-implement their splits.
  Our new `cold_family` and `cold_both_strict` are our own identity/Tanimoto-cut constructions.
* **Zero-shot mutation-effect benchmarks**: ProteinGym (Notin et al., NeurIPS 2023) evaluates language-model mutation scores against
  deep mutational scans. Our alanine-scan check is much smaller (annotation labels, 14 kinases) and is not a ProteinGym-style evaluation.
* **Sequence clustering tools**: MMseqs2, CD-HIT (not installed here). `similarity.py` uses Biopython local alignment instead.
