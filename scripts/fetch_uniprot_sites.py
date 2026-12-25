"""UniProt REST (documented; CC BY 4.0): canonical sequence + 'Binding site' + 'Active site' features for the scanned kinases.
Cached to the scratch folder as JSON. Generic client name."""
import json, sys, time, urllib.request
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from pcm.paths import RAW
from pcm.config import SCAN_KINASES

d = RAW / "uniprot"; d.mkdir(exist_ok=True)
for g in SCAN_KINASES:
    f = d / f"{g}.json"
    if f.exists():
        continue
    u = ("https://rest.uniprot.org/uniprotkb/search?query=gene_exact:%s+AND+organism_id:9606+AND+reviewed:true"
         "&fields=accession,gene_names,sequence,ft_binding,ft_act_site&format=json&size=1" % g)
    r = urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "dti-pcm-research-client/0.1"}), timeout=60).read()
    f.write_bytes(r); time.sleep(0.5)
    print("fetched", g)
