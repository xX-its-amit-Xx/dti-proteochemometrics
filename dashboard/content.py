"""Prose, hypotheses, tables, CSS and JS for the dashboard. {name} placeholders are filled from computed results by build.py."""

VIEWS_TPL = {
 "generalist": """<h2>Can a computer fill in the lab results nobody has measured yet?</h2>
<h3>The problem</h3>
<p>Testing a [[dti|drug-target interaction]] (how tightly a drug-like molecule sticks to a [[target|protein]]) costs days and money. Only a sliver of all molecule-protein pairs has ever been tested.</p>
<p>So we trained models on public tables of past results to guess the missing ones. The real question is not "how accurate is it?" but <b>"how accurate when the molecule, or the protein, or both, are new?"</b></p>
<h3>What we found</h3>
<p>The answer depends on what is held out. On a famous public kinase table, rank accuracy ([[spearman]], 1 = perfect order) of our best blended model is <b>{rnd}</b> when the test pair is a random hole.</p>
<p>It is only <b>{cbs}</b> when the molecule is from a new chemical neighbourhood <i>and</i> the protein has no close relative (below about 40% sequence identity) in training. See [[cold_split]].</p>
<p>That drop is the honest size of the gap that experiments, not more computing, still have to fill.</p>
<h3>What did not work</h3>
<p>We also tried to find a protein's key residues by deleting each one in the computer ([[alascan]]). It did <b>not</b> work the way we hoped: see the guess-first box.</p>""",
 "scientist": """<h2>Proteochemometric affinity prediction under seven split regimes, with stacking and an embedding-space alanine scan</h2>
<h3>Design</h3>
<p>Public sources: Davis Kd, KIBA, ChEMBL 37 Kd/Ki, BindingDB curated Kd/Ki. 4 compound views (ECFP counts, RDKit descriptors, SMILES-token TF-IDF/SVD, random-weight GIN readout) x 4 protein views (composition, ESM-2 8M/35M/150M mean-pooled, PCA-48), LightGBM base learners, NNLS stack on inner out-of-fold predictions of the same cold kind.</p>
<h3>Davis result</h3>
<p>Within-fold Spearman of the stack [95% cluster-bootstrap CI; whole-family resampling for the family splits] (pooled across folds in brackets): random {rnd}; cold-compound {cc}; cold-protein {cp}; no-close-relative (&lt;40% identity) {cf}; cold-both {cb}; cold-both-strict {cbs}.</p>
<p>Per-compound Spearman inside each fold at no-close-relative (rank kinases for one compound; indistinguishable from chance): {cf_pc}. Paired stack-minus-best-single (ECFP x ESM-35M) at cold-both {sp}; at random {sp_rnd}.</p>
<h3>Alanine scan</h3>
<p>ESM-2 35M, {n_kin} kinases with their relatives held out of training, annotated ATP/active-site residues: embedding-shift AUROC {demb:.2f}; held-out-kinase predicted-affinity shift {daff:.2f} (both below 0.5); zero-shot LLR {llr:.2f}; residue-type prior {prior:.2f}.</p>
<p>Davis point-mutant check: predicted shifts near zero (mean |shift| {mean_pred:.3f} vs measured {mean_exp:.2f} pKd), Spearman {mut_sp:.2f}. {bdb}</p>
<h3>Limits</h3>
<p>ESM-2 up to 150M only; [[prott5|ProtT5]] and [[selfies|SELFIES]] not run; untrained GIN; Davis 69.6% censored; Kd/Ki mixed in ChEMBL; KIBA and ChEMBL at 1 repeat with a reduced grid.</p>
<p>Intervals for the three stored models are cluster-bootstrap (wide; family-level for the family splits; training-set and seed variance not included). All other intervals are fold-level and too narrow. Labels are curated annotations, not ligand-specific Ala-scan energies. Terms: [[pcm]], [[stack]], [[bootstrap]].</p>""",
 "engineer": """<h2>A tested, seeded, leak-checked library: 4 compound views, 4 protein views, 7 split regimes, one command</h2>
<h3>Run it</h3>
<p><code>pip install -r requirements.txt &amp;&amp; make all</code>. Big files (raw data, embeddings) live in <code>PCM_SCRATCH</code>, never in git; embeddings are cached per (model, SHA-1 of sequence); every benchmark unit is saved and skipped if done.</p>
<p>17 unit tests, including one that proves the leak checker catches a leaky split. Per fold: about 40 LightGBM fits (seconds each on 2 CPU threads). See [[lightgbm]] and [[leak]].</p>
<h3>Gotchas we hit</h3>
<p>(1) the DeepDTA protein file stores the <i>wild-type</i> sequence under every mutant name, so mutants are identical to any sequence model unless rebuilt; (2) a pickle in that repo is never loaded (text matrices are used).</p>
<p>(3) BindingDB SMILES can carry a CXSMILES suffix that RDKit rejects; (4) the ChEMBL REST API took about 100 s per 250 rows, so the bulk SQLite is the practical route ([[chembl]]).</p>""",
}

PUZZLE_TPL = """<p><b>Observation.</b> We deleted each residue of {n_kin} kinases in turn (replacing it by alanine) and re-embedded the protein with a protein language model ([[esm]]). The ATP-pocket residues are known from UniProt ([[atp_site]]). If deleting a pocket residue hurts binding most, the embedding should move most when a pocket residue is deleted.</p>"""

REVEAL_TPL = """<p><b>What happened.</b> The opposite: pocket residues moved the embedding <i>less</i> than other residues (AUROC {demb:.2f}; the predicted-affinity version {daff:.2f}; 0.5 is chance, see [[auroc]]).</p>
<p>The language model's own "how surprised am I that this is not alanine" score found the pocket well ({llr:.2f}). A plain lookup of how common each amino-acid type is in pockets scored {prior:.2f} ([[residue_prior]]).</p>
<p>Paired per kinase the language model is ahead by {llr_vs_prior_d} ({llr_vs_prior_k} of {n_kin} kinases). That model was trained on databases that contain these kinases, so it is not held out.</p>
<p><b>Why we think so (hypotheses; not tested here).</b> [[meanpool|Mean pooling]] averages one residue among about 400, so the shift is dominated by what the residue is, not where it sits; glycine- and lysine-rich pocket loops are small residues whose removal changes little.</p>
<p>But the type-adjusted scores ({demb_adj:.2f} for the embedding shift, {daff_adj:.2f} for predicted affinity) are still below 0.5, so size alone does not explain it. A conserved residue may be one the model is so sure about that its context absorbs the change. We did not test these.</p>
<p><b>Surprise.</b> The check that humbled us: [[mutant_check|real point mutants in Davis]]. Predicted shifts averaged {mean_pred:.3f} pKd against a measured {mean_exp:.2f}, and their rank agreement with the measurements was {mut_sp:.2f}.</p>
<p>An exploratory per-mutant ordering reaches {mut_pm:.2f} on 19 mutants; a hypothesis, not a result.</p>"""

HYP = [
 ("Pocket-restricted pooling instead of whole-protein pooling", "Joins: our failure of mean-pooled scans (this repo) + UniProt/structure pocket annotations + attention pooling. Pool only the residues within 8 A of a docked ligand so one residue is a large share of the vector. [[meanpool]]", "Rerun the scan with pocket-pooled embeddings; compare AUROC with the values reported here.", "Needs structures or pocket predictions per protein; whole-protein pooling is the default in tutorials."),
 ("Fine-tune on mutant effects, then scan", "Joins: frozen ESM-2 (here) + Davis mutant measurements (rows in mutant_validation) + low-rank adapters. [[esm]]", "Hold out whole genes; test on the usable Davis mutants.", "Compute, and the fact that the common Davis mirror mis-encodes mutants (time and tediousness)."),
 ("Use the zero-shot LLR as a free feature for the stack", "Joins: the zero-shot score that beat our scan + the stacking idea. Add per-residue LLR summaries (mean, max over the pocket) as protein features. [[llr]] [[stack]]", "Add to the base learners; paired difference on cold-protein.", "Zero-shot mutation scores and DTI models live in different sub-fields."),
 ("Compound-view routing by how cold the pair is", "Joins: RDKit descriptors leading in cold-compound/both and ECFP in warm splits (this repo's grid) + mixture-of-experts gating on nearest-neighbour similarity. [[rdkit_desc]] [[ecfp]]", "Gate by max Tanimoto similarity to training; compare with the NNLS stack.", "Needs a per-pair cold-ness score; stacks are usually global."),
 ("Censoring-aware loss for Davis", "Joins: Davis's ceiling values + survival-analysis (Tobit) losses. Treat 10 uM as 'at most pKd 5'. [[censoring]]", "Compare Spearman on uncensored pairs between squared-error and Tobit boosting.", "Tedious in boosted trees; most papers ignore ceilings."),
 ("A 'new protein' budget: how many measurements make a cold protein warm?", "Joins: the cold-protein vs random gap in our tables + active learning. Add k measured pairs for the new protein and plot Spearman against k. [[cold_split]]", "Learning curve on held-out gene groups.", "Papers report one split, not the curve between cold and warm."),
 ("Dissect the failed scan: where does mean pooling mislead?", "Joins: the per-kinase AUROC spread (very different between kinases) + structural features. Maybe it works for surface or hinge residues. [[alascan]]", "Regress per-residue score on solvent exposure and conservation.", "Negative results are rarely dissected."),
 ("Transfer across families with a held-out-family curve", "Joins: cold_family splits + ChEMBL's coverage of GPCRs, proteases and nuclear receptors. Train on kinases, test other families. [[chembl]]", "Kinases-only training, other-family test.", "Kinase panels are convenient; cross-family tests need curation."),
 ("An expected-gain experiment picker", "Joins: disagreement between the six stack base learners + active learning. Order untested pairs by base-learner variance. [[stack]]", "Simulate on Davis: pick 1,000 pairs by variance vs at random, retrain.", "Needs a retrain loop; benchmarks are static."),
]

PLACES = """<table><tr><th>Place searched</th><th>What it holds</th><th>Terms</th><th>Result</th></tr>
<tr><td><a href="https://github.com/hkmztrk/DeepDTA">DeepDTA GitHub mirror</a></td><td>Davis and KIBA text matrices, SMILES, sequences</td><td>no licence declared (GitHub API: null); originals from paper supplements</td><td>fetched (SHA-256 pinned), analysed locally, <b>not redistributed</b></td></tr>
<tr><td><a href="https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/">ChEMBL 37 bulk SQLite (EBI FTP)</a></td><td>bioactivities of human single-protein targets</td><td>CC BY-SA 3.0</td><td>fetched; 417,739 Kd/Ki rows after filters; not redistributed</td></tr>
<tr><td><a href="https://www.bindingdb.org/rwd/bind/chemsearch/marvin/Download.jsp">BindingDB downloads</a></td><td>Articles-curated TSV (93,709 rows)</td><td>CC BY 4.0 for staff-curated data (read from BindingDB's info page, 2026-12-25); ChEMBL-imported rows (CC BY-SA 3.0) excluded; release 202612</td><td>fetched; human, single-chain, exact Kd/Ki used (10,341 pairs, 84 proteins)</td></tr>
<tr><td><a href="https://rest.uniprot.org">UniProt REST</a></td><td>binding / active site residues (attribution: UniProt Consortium, UniProt: the Universal Protein Knowledgebase)</td><td>CC BY 4.0</td><td>fetched for 24 kinases; 18 scanned (the others exceed ESM-2's 1,022-residue window)</td></tr>
<tr><td>Hugging Face <code>facebook/esm2_*</code></td><td>ESM-2 8M, 35M, 150M weights</td><td>MIT per model cards (not re-read live)</td><td>used</td></tr>
<tr><td>Therapeutics Data Commons on Harvard Dataverse</td><td>Davis, KIBA, BindingDB tables</td><td>listed CC0 by a search result</td><td><b>wall</b>: API redirected to a status page / 403; not retried or worked around</td></tr>
<tr><td>ChEMBL REST API</td><td>same as bulk</td><td>CC BY-SA 3.0</td><td>reachable but about 100 s per 250 rows; bulk file used instead</td></tr>
<tr><td>Experimental kinase alanine-scan energies</td><td>would validate the scan directly</td><td>-</td><td><b>not found by</b> the sources above and one PubMed title query; no systematic sweep done</td></tr>
<tr><td>SKEMPI 2.0, ASEdb, PDBbind, BioLiP</td><td>protein-protein Ala scans; structure-based affinities</td><td>-</td><td>not fetched (different problem, or needs structures)</td></tr></table>"""

ASSUME_TPL = """<table><tr><th>Assumption</th><th>Ours</th><th>Alternatives and what they would change</th></tr>
<tr><td>Davis ceiling values</td><td>kept at pKd 5, flagged ([[censoring]])</td><td>Spearman on uncensored pairs is lower ({unc:.2f} vs {full:.2f} at random), so the headline is flattered by easy non-binder ranks</td></tr>
<tr><td>Protein reduction</td><td>PCA to 48, fitted label-free on the dataset's proteins ([[pca]])</td><td>raw 320-640 dims or another size: not tried</td></tr>
<tr><td>Cold-compound groups</td><td>Bemis-Murcko scaffolds ([[scaffold]]) and, separately, Butina clusters of ECFP similarity ([[chemotype]])</td><td>Davis has 68 distinct scaffolds, so there the scaffold split is leave-one-drug-out. The similarity split is stricter but still leaves analogues at Tanimoto >= 0.7 for 10-15% of ChEMBL/BindingDB test compounds ([[nn_similarity]]); another cut-off would move it</td></tr>
<tr><td>Cold-family groups</td><td>average-linkage clusters of local-alignment identity, cut at the lowest threshold that keeps every cluster under 20% of proteins ([[family_split]])</td><td>the 20% cap and the 0.15-0.50 threshold grid are our choices; MMseqs2/CD-HIT clustering or database family labels would differ. Residual leakage is measured (Davis max 0.376 identity), not zero. The earlier 12-cluster k-mer rule put 409 of 442 Davis kinases in one cluster and was discarded</td></tr>
<tr><td>Headline statistic</td><td>[[within_fold|within-fold]] Spearman (pair-weighted over folds) is primary; pooled-across-folds shown beside it</td><td>pooling mixes each fold model's offset into the ranking (ChEMBL no-close-relative: 0.14 within-fold vs 0.00 pooled); within-fold ignores fold-to-fold differences in how well calibrated the models are</td></tr>
<tr><td>Uncertainty</td><td>two-way [[cluster_bootstrap]] (400 replicates, ranks fixed), resampling whole identity families on the family splits; fold-level bootstrap kept only for exploratory contrasts</td><td>fold-level intervals are too narrow (folds share training data). Cluster intervals use repeat 0 and three stored models; no multiplicity correction across the many contrasts</td></tr>
<tr><td>Mutant sequences</td><td>rebuilt from names; 20 of 40 passed the residue check</td><td>numbering of the rest differs from the stored sequence; isoform alignment could fix it</td></tr>
<tr><td>Scan model</td><td>MLP trained without the scanned kinase and its relatives (same gene group, same identity family, or >= 40% identity); ESM-2 35M</td><td>the zero-shot LLR comes from a language model trained on UniRef, which contains these kinases, so it is not held out; a larger ESM could change the picture</td></tr>
<tr><td>Mixed measures</td><td>Kd and Ki pooled in ChEMBL/BindingDB</td><td>separate models per measure: not run</td></tr>
<tr><td>Subsampling</td><td>most-measured proteins/compounds first</td><td>favours well-studied biology; long-tail numbers will be lower</td></tr></table>"""

CSS = """:root{--bg:#0f1419;--fg:#e6e9ee;--mut:#98a2b3;--ac:#5ec8a0;--warn:#f2b84b;--card:#171e27;--line:#263040}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);font:16px/1.55 system-ui,Segoe UI,sans-serif}
header{padding:28px 18px 8px;max-width:1000px;margin:auto}h1{font-size:1.7rem;margin:.2em 0}h2{font-size:1.25rem;margin:1.4em 0 .4em}h3{font-size:1.02rem;margin:.9em 0 .25em;color:var(--ac)}.view h3{margin-top:.8em}li{margin:.2em 0}
main{max-width:1000px;margin:auto;padding:0 18px 80px}.mut{color:var(--mut);font-size:.9rem}
nav{position:sticky;top:0;background:#0f1419ee;padding:8px 18px;border-bottom:1px solid var(--line);z-index:5;overflow-x:auto;white-space:nowrap}nav a{color:var(--mut);margin-right:14px;text-decoration:none;font-size:.9rem}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px;margin:10px 0}
details.card summary{cursor:pointer;font-weight:600}a.t{color:var(--ac);border-bottom:1px dotted var(--ac);text-decoration:none;cursor:help;padding:.25em 0}a.t:focus-visible,.tabs button:focus-visible,#pop .x:focus-visible{outline:2px solid var(--warn);outline-offset:2px}
.tabs button,select{background:var(--card);color:var(--fg);border:1px solid var(--line);padding:10px 16px;min-height:44px;border-radius:22px;margin:0 6px 6px 0;cursor:pointer}.tabs button.on{background:var(--ac);color:#04251a}
.tw{overflow-x:auto;-webkit-overflow-scrolling:touch;margin:6px 0}.tw table{min-width:560px}table{width:100%;border-collapse:collapse;font-size:.85rem}td,th{border-bottom:1px solid var(--line);padding:5px 6px;text-align:left;vertical-align:top}
.big{font-size:1.8rem;font-weight:700;color:var(--ac)}.row{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:10px}
a{color:#8fd3ff}img{max-width:100%;border-radius:8px;background:#fff}.warn{border-color:var(--warn)}.ai{border-color:#8b7cf6}
#pop{position:fixed;left:0;right:0;bottom:0;max-height:45vh;overflow:auto;background:#1c2634;border-top:2px solid var(--ac);padding:14px 18px;display:none;z-index:9}
#pop .x{float:right;cursor:pointer;color:var(--fg);background:var(--card);border:1px solid var(--line);border-radius:8px;min-width:44px;min-height:44px;font-size:1rem}svg text{fill:var(--mut);font-size:13px}.chart{overflow-x:auto}.chart svg{min-width:640px}#barinfo{min-height:1.4em;font-size:.9rem}
@media(max-width:600px){h1{font-size:1.35rem}nav a{display:inline-block;padding:10px 6px}td,th{padding:7px 6px}}@media(pointer:coarse){a.t{padding:.45em 2px}}"""

JS = r"""const D=__DATA__,TERMS=__TERMS__;const $=s=>document.querySelector(s);
function show(v){document.querySelectorAll('.view').forEach(e=>e.hidden=e.id!=='v-'+v);document.querySelectorAll('.tabs button[data-v]').forEach(b=>b.classList.toggle('on',b.dataset.v===v));}
document.querySelectorAll('.tabs button[data-v]').forEach(b=>b.onclick=()=>show(b.dataset.v));show('generalist');
let lastT=null;function openT(a){const k=a.dataset.t,p=$('#pop');lastT=a;p.innerHTML='<button class=x type=button aria-label="Close">&times;</button><h3>'+TERMS[k][0]+'</h3><p>'+TERMS[k][1]+'</p>';p.style.display='block';p.setAttribute('role','dialog');p.setAttribute('aria-label',TERMS[k][0]);p.querySelector('.x').focus();}
function closeT(){const p=$('#pop');p.style.display='none';if(lastT)lastT.focus();}
document.querySelectorAll('a.t').forEach(a=>{a.setAttribute('tabindex','0');a.setAttribute('role','button');});
document.addEventListener('click',e=>{const a=e.target.closest('a.t');if(a){e.preventDefault();openT(a);return;}if(e.target.closest('#pop .x'))closeT();});
document.addEventListener('keydown',e=>{if(e.key==='Escape'&&$('#pop').style.display==='block'){closeT();return;}const a=e.target.closest&&e.target.closest('a.t');if(a&&(e.key==='Enter'||e.key===' ')){e.preventDefault();openT(a);}});
const SCH=['random','cold_compound','cold_compound_sim','cold_protein','cold_family','cold_both','cold_both_strict'],COL=['#98a2b3','#f2b84b','#7aa2f7','#9ece6a','#5ec8a0','#f7768e'];
function bars(){const ds=$('#ds').value,met=$('#met').value;const M=['additive_means','ecfp|none','none|esm35m','ecfp|aac','ecfp|esm35m','stack_nnls'];const W=640,H=250,L=44,gw=(W-L)/SCH.length;
 const rows=D.summary.filter(r=>r.dataset===ds);let lo=0,hi=met==='rmse'?1.4:1;
 if(met==='spearman'){let m=0;rows.forEach(r=>{if(r.spearman>-8)m=Math.min(m,r.spearman);if(r.spearman_lo>-8)m=Math.min(m,r.spearman_lo)});lo=Math.floor(m*5-0.001)/5;}
 const Y=v=>H-(Math.min(Math.max(v,lo),hi)-lo)/(hi-lo)*H+10;let s='<svg viewBox="0 0 '+W+' '+(H+84)+'" width="100%" role="img" aria-label="Accuracy by split regime and model">';
 for(let v=lo;v<=hi+1e-9;v+=0.2){const y=Y(v);s+='<line x1='+L+' x2='+W+' y1='+y+' y2='+y+' stroke="'+(Math.abs(v)<1e-9?'#98a2b3':'#263040')+'"/><text x=2 y='+(y+4)+'>'+v.toFixed(1)+'</text>'}
 const y0=Y(0);
 SCH.forEach((sc,i)=>{M.forEach((m,j)=>{const r=rows.find(x=>x.scheme===sc&&x.model===m);if(!r)return;const v=r[met];if(v<-8)return;const bw=gw/(M.length+1),x=L+i*gw+j*bw+4,y=Y(v);
  const t=m+' | '+sc+' | '+met+' = '+v+(met==='spearman'?(r.spearman_lo>-8?' [95% cluster interval '+r.spearman_lo+', '+r.spearman_hi+']':' (no cluster interval: exploratory model)'):'');
  s+='<rect tabindex=0 data-i="'+t+'" x='+x+' y='+Math.min(y,y0)+' width='+(bw-2)+' height='+Math.max(Math.abs(y0-y),1)+' fill="'+COL[j]+'"><title>'+t+'</title></rect>';
  if(met==='spearman'&&r.spearman_lo>-8){const a=Y(r.spearman_lo),b=Y(r.spearman_hi);s+='<line x1='+(x+bw/2-1)+' x2='+(x+bw/2-1)+' y1='+a+' y2='+b+' stroke="#fff" stroke-width=1.5 />'}});
  s+='<text x='+(L+i*gw+2)+' y='+(H+34+(i%2)*15)+'>'+sc.replace('cold_','').replace('compound','cmp')+'</text>'});
 M.forEach((m,j)=>{const cx=L+(j%3)*195,cy=H+68+Math.floor(j/3)*17;s+='<rect x='+cx+' y='+(cy-10)+' width=11 height=11 fill="'+COL[j]+'"/><text x='+(cx+15)+' y='+cy+'>'+m+'</text>'});
 $('#bars').innerHTML=s+'</svg>';$('#barinfo').textContent='Tap or focus a bar for its value and interval.';
 document.querySelectorAll('#bars rect[data-i]').forEach(r=>{const f=()=>{$('#barinfo').textContent=r.dataset.i};r.addEventListener('click',f);r.addEventListener('focus',f)});}
$('#ds').onchange=$('#met').onchange=bars;bars();
function track(){const k=$('#kin').value,sc=$('#scs').value,d=D.scan[k];const W=640,H=160,L=36;const v=d[sc].map(x=>x===null?0:x);const mx=Math.max(...v),mn=Math.min(...v);
 let s='<svg viewBox="0 0 '+W+' '+(H+30)+'" width="100%">';const X=i=>L+i/(v.length-1)*(W-L-6),Y=x=>H-(x-mn)/(mx-mn+1e-9)*H+8;
 s+='<polyline fill=none stroke="#7aa2f7" stroke-width=1 points="'+v.map((x,i)=>X(i)+','+Y(x)).join(' ')+'"/>';
 d.label.forEach((l,i)=>{if(l)s+='<circle cx='+X(i)+' cy='+Y(v[i])+' r=3.5 fill="#f7768e"><title>'+d.aa[i]+d.pos[i]+'</title></circle>'});
 s+='<text x='+L+' y='+(H+24)+'>residue position (red = UniProt ATP/active-site residue)</text></svg>';$('#track').innerHTML=s;
 const a=D.scanAuroc.find(r=>r.kinase===k);$('#trackinfo').textContent=k+': '+d.pos.length+' residues, '+d.label.reduce((x,y)=>x+y,0)+' annotated. AUROC: embedding shift '+a.d_emb+', affinity shift '+a.d_aff+', LLR '+a.llr+', residue-type prior '+a.prior;}
$('#kin').onchange=$('#scs').onchange=track;track();
"""
