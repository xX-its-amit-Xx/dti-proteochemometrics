# one command reproduces every number: make all   (fetch -> test -> embed -> bench -> scan -> analyze -> dashboard)
all: data test embed sim bench scan analyze dashboard
data:      ; python scripts/fetch_data.py && python -P scripts/extract_chembl.py && python scripts/fetch_uniprot_sites.py
test:      ; python -m pytest -q tests
embed:     ; python -P scripts/embed_all.py
sim:       ; python -P scripts/build_similarity.py davis kiba chembl bindingdb && python -P scripts/split_diagnostics.py davis kiba chembl bindingdb
bench:     ; python -P scripts/run_benchmarks.py --datasets davis bindingdb --repeats 2 && python -P scripts/run_benchmarks.py --datasets kiba chembl --repeats 1
scan:      ; python -P scripts/run_alascan.py && python -P scripts/run_mutant_validation.py
analyze:   ; python -P scripts/analyze.py && python -P scripts/analyze_oof.py
show:      ; python -P scripts/headline_tables.py
dashboard: ; python dashboard/build.py
quick:     ; python -m pytest -q tests && python cookbook/01_splits_and_leakage.py
