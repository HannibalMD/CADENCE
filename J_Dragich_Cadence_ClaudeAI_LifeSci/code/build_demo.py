"""build_demo.py — multi-gene demo with a LRRK2 / GBA1 toggle."""
import base64, csv, json
import pd_genes

OUT = "/mnt/user-data/outputs"

def b64(path):
    with open(path, "rb") as f:
        return base64.b64encode(f.read()).decode()

STRUCT = {
    "LRRK2": {"uniprot": "Q5S007",
        "domains": [[1,705,"#8da0cb"],[983,1319,"#66c2a5"],[1335,1510,"#fc8d62"],
                    [1511,1878,"#e78ac3"],[1879,2138,"#a6d854"],[2142,2498,"#ffd92f"]],
        "highlights": {"1437":"N1437H","1441":"R1441C/G/H","1699":"Y1699C",
                       "2019":"G2019S","2020":"I2020T"}},
    "GBA1": {"uniprot": "P04062",
        "domains": [[1,39,"#8da0cb"],[40,536,"#66c2a5"]],
        "highlights": {"274":"E274","379":"E379","409":"N409S"}},
    "SNCA": {"uniprot": "P37840",
        "domains": [[1,60,"#8da0cb"],[61,95,"#fc8d62"],[96,140,"#66c2a5"]],
        "highlights": {"30":"A30","46":"E46","50":"H50","53":"A53"}},
    "PINK1": {"uniprot": "Q9BXM7",
        "domains": [[1,34,"#8da0cb"],[94,110,"#ffd92f"],[156,509,"#a6d854"],[510,581,"#66c2a5"]],
        "highlights": {"240":"E240K","271":"H271","309":"G309","347":"L347P"}},
    "PRKN": {"uniprot": "O60260",
        "domains": [[1,76,"#8da0cb"],[141,225,"#fc8d62"],[238,293,"#a6d854"],
                    [313,377,"#e78ac3"],[378,410,"#ffd92f"],[418,449,"#66c2a5"]],
        "highlights": {"42":"R42P","161":"K161N","275":"R275W","289":"C289","430":"G430D","431":"C431"}},
    "VPS35": {"uniprot": "Q96QK1",
        "domains": [[1,796,"#66c2a5"]],
        "highlights": {"620":"D620N"}},
    "PARK7": {"uniprot": "Q99497",
        "domains": [[1,189,"#66c2a5"]],
        "highlights": {"26":"M26","106":"C106","166":"L166"}},
}
SUB = {
    "LRRK2": "A large multidomain scaffold: most missense variants are tolerated, and damage concentrates in the ROC and kinase core.",
    "GBA1": "A small, compact lysosomal enzyme: most missense variants are damaging \u2014 far more than LRRK2 \u2014 yet the key risk variant N409S is under-rated by predictors.",
    "SNCA": "A tiny (140 aa), intrinsically disordered protein where predictors struggle \u2014 several known variants are under-called. Disease also arises from gene multiplication, not just missense.",
    "PINK1": "A recessive loss-of-function kinase. Here the known pathogenic variants ARE well-predicted (they destabilize the kinase \u2014 the 'classic' signature). Caveat: missense is only part of PINK1 disease, which also involves truncating and copy-number variants, and usually needs two hits.",
    "PRKN": "A recessive loss-of-function E3 ligase; pathogenic missense clusters in its zinc-coordinating RING domains. Predictors catch the clear ones, but the most common variant R275W sits right at the line. Caveat: Parkin disease is dominated by exon copy-number deletions \u2014 missense is a minority \u2014 and usually needs two hits.",
    "VPS35": "A large \u03b1-solenoid retromer subunit, mostly tolerant to missense (like LRRK2). Its one established pathogenic variant, D620N, is so rare it is absent from 730k population genomes \u2014 only a synonymous change appears at that codon. Mechanism is debated (dominant-negative vs partial loss of function).",
    "PARK7": "A small, compact recessive protein (DJ-1) where \u2014 like GBA1 \u2014 most missense is damaging. Its known variants (L166P, M26I) are too rare to appear in gnomAD. Caveat: recessive loss-of-function, usually needs two hits; disease is very rare.",
}
EXAMPLES = {
    "LRRK2": ("G2019S", "G2019S, R1441C, Y1699C"),
    "GBA1": ("N409S", "N409S, E274K, G416R"),
    "SNCA": ("A30G", "A30G, H50Q, A53V"),
    "PINK1": ("L347P", "L347P, E240K"),
    "PRKN": ("R275W", "R275W, G430D, R42P"),
    "VPS35": ("G146C", "G146C, F270C, R196Q (D620N absent from gnomAD)"),
    "PARK7": ("G74R", "G74R, T154I, T154R (L166P absent from gnomAD)"),
}

def _fmt(v):
    return v if v not in ("", "nan", None) else "\u2014"

def build_gene(gene, csv_path, needle_png, scatter_png):
    with open(csv_path) as f:
        R = list(csv.DictReader(f))
    def num(x):
        try: return float(x)
        except: return None
    rows = [[r["variant"], r["position"], r["domain"], r.get("revel",""),
             r.get("cadd",""), r.get("polyphen",""), r.get("sift",""),
             r.get("clinvar",""), r.get("allele_freq",""), r.get("known_pathogenic","")]
            for r in R]
    revs = [num(r["revel"]) for r in R if num(r.get("revel")) is not None]
    n = len(R)
    count_high = sum(1 for v in revs if v > 0.75)
    kp = [r for r in R if r.get("known_pathogenic") == "True"]
    kp = sorted(kp, key=lambda r: -(num(r.get("revel")) or 0))
    kp_rows = ""
    for r in kp:
        rv = r.get("revel","")
        hi = num(rv) is not None and num(rv) > 0.75
        rv_td = f'<td style="color:#c00;font-weight:700">{_fmt(rv)}</td>' if hi else f'<td>{_fmt(rv)}</td>'
        dom = r["domain"].split(" (")[0].split(" ")[0]
        kp_rows += (f"<tr><td><b>{r['variant']}</b></td><td>{dom}</td>{rv_td}"
                    f"<td>{_fmt(r.get('polyphen'))}</td><td>{_fmt(r.get('cadd'))}</td>"
                    f"<td>{_fmt(r.get('sift'))}</td><td>{_fmt(r.get('clinvar'))}</td></tr>")
    kp_table = ("<table class='ptab'><thead><tr><th>Variant</th><th>Domain</th><th>REVEL</th>"
                "<th>PolyPhen</th><th>CADD</th><th>SIFT</th><th>ClinVar</th></tr></thead><tbody>"
                + (kp_rows or "<tr><td colspan=7>none present in this gnomAD export</td></tr>")
                + "</tbody></table>")
    return {
        "label": gene, "n": n, "count_high": count_high, "kp_found": len(kp),
        "domains": len(pd_genes.domains(gene)), "sub": SUB[gene],
        "rows": rows, "kpTable": kp_table,
        "needle": b64(needle_png), "scatter": b64(scatter_png),
        "structure": STRUCT[gene], "ph": EXAMPLES[gene][0], "hint": EXAMPLES[gene][1],
    }

GENES = {
    "LRRK2": build_gene("LRRK2", f"{OUT}/lrrk2_missense_processed.csv",
                        f"{OUT}/fig_needle_protein.png", f"{OUT}/fig_revel_vs_cadd.png"),
    "GBA1": build_gene("GBA1", f"{OUT}/gba1_missense_processed.csv",
                       f"{OUT}/fig_gba1_needle.png", f"{OUT}/fig_gba1_scatter.png"),
    "SNCA": build_gene("SNCA", f"{OUT}/snca_missense_processed.csv",
                       f"{OUT}/fig_snca_needle.png", f"{OUT}/fig_snca_scatter.png"),
    "PINK1": build_gene("PINK1", f"{OUT}/pink1_missense_processed.csv",
                        f"{OUT}/fig_pink1_needle.png", f"{OUT}/fig_pink1_scatter.png"),
    "PRKN": build_gene("PRKN", f"{OUT}/prkn_missense_processed.csv",
                       f"{OUT}/fig_prkn_needle.png", f"{OUT}/fig_prkn_scatter.png"),
    "VPS35": build_gene("VPS35", f"{OUT}/vps35_missense_processed.csv",
                        f"{OUT}/fig_vps35_needle.png", f"{OUT}/fig_vps35_scatter.png"),
    "PARK7": build_gene("PARK7", f"{OUT}/park7_missense_processed.csv",
                        f"{OUT}/fig_park7_needle.png", f"{OUT}/fig_park7_scatter.png"),
}

# shared PD gene panel table
_inh = {"AD":"dominant","AR":"recessive","risk factor":"risk factor"}
_grows = ""
for g, cfg in pd_genes.GENE_REGISTRY.items():
    kps = sorted(cfg["known_pathogenic"]); kt = ", ".join(kps[:4]) + (", \u2026" if len(kps)>4 else "")
    tag = " <span style='color:#2e9e6a;font-weight:600'>(built out)</span>" if g in GENES else ""
    _grows += (f"<tr><td><b>{g}</b>{tag}</td><td>{_inh.get(cfg['inheritance'],cfg['inheritance'])}</td>"
               f"<td>{cfg['mechanism']}</td><td>{kt}</td></tr>")
GENE_PANEL = ("<table class='ptab'><thead><tr><th>Gene</th><th>Inheritance</th><th>Mechanism</th>"
              "<th>Example pathogenic variants</th></tr></thead><tbody>" + _grows + "</tbody></table>")

TEMPLATE = """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>Parkinson's Disease Genetic Predictor Tool for Biomarker Discovery</title>
<style>
  body{font-family:system-ui,sans-serif;color:#1a1a1a;max-width:980px;margin:0 auto;padding:24px;}
  h1{font-size:24px;margin:0 0 4px;} .sub{color:#666;margin:0 0 16px;}
  h2{font-size:18px;margin:26px 0 10px;border-bottom:1px solid #eee;padding-bottom:6px;}
  .toggle{display:flex;gap:8px;margin:6px 0 14px;}
  .toggle button{font-size:15px;padding:8px 18px;border:1px solid #bbb;border-radius:20px;background:#fff;cursor:pointer;}
  .toggle button.on{background:#1a1a1a;color:#fff;border-color:#1a1a1a;}
  .cards{display:flex;gap:12px;flex-wrap:wrap;}
  .card{background:#f6f6f4;border-radius:10px;padding:14px 18px;min-width:150px;}
  .card .num{font-size:26px;font-weight:600;} .card .lab{font-size:13px;color:#666;}
  .frame{background:#eef6f1;border-left:4px solid #2e9e6a;padding:12px 16px;margin:16px 0;font-size:14px;}
  input{font-size:16px;padding:9px 12px;border:1px solid #ccc;border-radius:8px;width:220px;}
  button.go{font-size:15px;padding:9px 16px;border:1px solid #bbb;border-radius:8px;background:#fff;cursor:pointer;}
  #result{margin-top:14px;}
  .vcard{border:1px solid #e2e2e2;border-radius:10px;padding:16px;}
  .vcard h3{margin:0 0 8px;font-size:18px;}
  .kv{display:flex;gap:8px;font-size:14px;padding:3px 0;} .kv b{min-width:130px;color:#555;font-weight:500;}
  .pill{display:inline-block;font-size:12px;font-weight:600;padding:2px 10px;border-radius:20px;}
  .path{background:#fdeaea;color:#c00;} .ben{background:#eaf6ec;color:#177a2e;} .amb{background:#f0f0f0;color:#555;}
  img.fig{width:100%;border:1px solid #eee;border-radius:8px;margin:8px 0;}
  table.ptab{border-collapse:collapse;width:100%;font-size:14px;margin:8px 0;}
  table.ptab th,table.ptab td{border:1px solid #e5e5e5;padding:8px 10px;text-align:left;}
  table.ptab th{background:#f6f6f4;font-weight:600;}
  #viewer{width:100%;height:560px;border:1px solid #ddd;border-radius:8px;position:relative;}
  .note{font-size:13px;color:#777;} code{background:#f2f2f2;padding:1px 5px;border-radius:4px;}
</style></head><body>
<h1>Parkinson's Disease Genetic Predictor Tool for Biomarker Discovery</h1>
<p class="sub">Scoring every missense variant in a Parkinson's gene for predicted damage to surface high-confidence candidates worth pursuing as genetic biomarkers. Built with Claude for the Gladstone / Built with Claude: Life Sciences hackathon.</p>

<div class="toggle" id="toggle"></div>
<div class="frame" id="frame"></div>
<div class="cards" id="cards"></div>

<h2>Look up a variant</h2>
<div><input id="q" placeholder="e.g. G2019S"/> <button class="go" onclick="doLookup()">Look up</button>
<span class="note" id="hint"></span></div>
<div id="result"></div>

<h2>Variants across the protein</h2>
<img class="fig" id="needle"/>
<p class="note">Every missense variant by position; height = REVEL; the dashed red line is REVEL 0.75 (high-confidence damaging); known-pathogenic variants labeled in red.</p>

<h2>Known / curated pathogenic variants</h2>
<div id="kptable"></div>
<p class="note">Direction: REVEL, PolyPhen, CADD higher = more damaging; SIFT lower = more damaging. REVEL shown in red when it clears 0.75.</p>

<h2>Why one predictor isn't enough: REVEL vs CADD</h2>
<img class="fig" id="scatter"/>
<p class="note">CADD stacks into a narrow band while REVEL spreads across the range \u2014 two different yardsticks, only loosely correlated. Where they disagree is where a single-score tool fails.</p>

<h2>3D structure (AlphaFold)</h2>
<div id="viewer"></div>
<p class="note" id="structnote"></p>

<h2>Extending to the full PD gene panel</h2>
__PANEL__
<p class="note">The same pipeline runs on all seven ClinGen PD genes \u2014 adding one is a registry entry, not new code. Mechanisms differ (gain- vs loss-of-function). For GBA1, clinical "legacy" numbering (N370S, L444P) maps to N409S and L483P here.</p>

<script>
const GENES = __GENES__;
let CUR = "__DEFAULT__";
let viewer = null;

function esc(s){return (s==null?"":String(s));}
function buildToggle(){
  const t=document.getElementById("toggle");
  t.innerHTML = Object.keys(GENES).map(g =>
    '<button id="tg-'+g+'" onclick="selectGene(\\''+g+'\\')">'+g+'</button>').join("");
}
function idxOf(g){const m={};GENES[g].rows.forEach(r=>m[String(r[0]).toUpperCase()]=r);return m;}
let INDEX={};

function cls(kp, revel){
  if(kp==="True") return ["path","known / curated"];
  if(revel!=="" && +revel>0.75) return ["path","high-confidence damaging"];
  if(revel!=="" && +revel<0.2) return ["ben","predicted benign"];
  return ["amb","uncertain"];
}
function doLookup(){
  const q=document.getElementById("q").value.trim().toUpperCase();
  const el=document.getElementById("result");
  if(!q){el.innerHTML="";return;}
  const r=INDEX[q];
  if(!r){el.innerHTML='<div class="vcard">No variant <b>'+q+'</b> in the '+CUR+' dataset.</div>';return;}
  const [c,label]=cls(r[9],r[3]);
  const hi=(r[3]!=="" && +r[3]>0.75);
  const rvStyle=hi?'color:#c00;font-weight:700':'';
  const rv=esc(r[3]||"\u2014")+(hi?'  \u25B2 above 0.75':'');
  const kvs=[["Domain",r[2],""],["REVEL (damage)",rv,rvStyle],["CADD",r[4]||"\u2014",""],
    ["PolyPhen",r[5]||"\u2014",""],["SIFT",r[6]||"\u2014",""],["ClinVar",r[7]||"not classified",""],
    ["Allele frequency",r[8]||"\u2014",""]];
  el.innerHTML='<div class="vcard"><h3>'+CUR+' '+r[0]+' <span class="pill '+c+'">'+label+'</span></h3>'+
    kvs.map(x=>'<div class="kv"><b>'+x[0]+'</b><span style="'+x[2]+'">'+x[1]+'</span></div>').join("")+'</div>';
}
function selectGene(g){
  CUR=g; INDEX=idxOf(g);
  Object.keys(GENES).forEach(k=>document.getElementById("tg-"+k).className=(k===g?"on":""));
  const G=GENES[g];
  document.getElementById("frame").innerHTML="<b>"+g+".</b> "+G.sub+" "+G.count_high+" of "+G.n+" missense variants clear REVEL 0.75.";
  document.getElementById("cards").innerHTML=
    card(G.n,"missense variants")+card(G.count_high,"high-confidence (REVEL > 0.75)")+
    card(G.kp_found,"known-pathogenic in gnomAD")+card(G.domains,"domains annotated");
  document.getElementById("needle").src="data:image/png;base64,"+G.needle;
  document.getElementById("scatter").src="data:image/png;base64,"+G.scatter;
  document.getElementById("kptable").innerHTML=G.kpTable;
  document.getElementById("q").placeholder = "e.g. " + G.ph;
  document.getElementById("hint").textContent = "try " + G.hint;
  document.getElementById("result").innerHTML="";
  loadStructure(g);
}
function card(num,lab){return '<div class="card"><div class="num">'+num+'</div><div class="lab">'+lab+'</div></div>';}

function loadStructure(g){
  const S=GENES[g].structure;
  const note=document.getElementById("structnote");
  note.innerHTML='Loading AlphaFold model ('+S.uniprot+')\u2026';
  if(!viewer){ viewer=$3Dmol.createViewer("viewer",{backgroundColor:"white"}); }
  viewer.clear();
  if(viewer.removeAllLabels) viewer.removeAllLabels();
  fetch("https://alphafold.ebi.ac.uk/files/AF-"+S.uniprot+"-F1-model_v4.pdb")
    .then(r=>{if(!r.ok)throw new Error("HTTP "+r.status);return r.text();})
    .then(pdb=>{
      viewer.addModel(pdb,"pdb");
      viewer.setStyle({},{cartoon:{color:"#dddddd"}});
      S.domains.forEach(d=>viewer.setStyle({resi:d[0]+"-"+d[1]},{cartoon:{color:d[2]}}));
      Object.entries(S.highlights).forEach(([resi,lab])=>{
        viewer.addStyle({resi:resi},{sphere:{color:"red",scale:0.6}});
        viewer.addLabel(lab,{fontSize:11,backgroundColor:"black",fontColor:"white"},{resi:resi});
      });
      viewer.zoomTo(); viewer.render();
      note.innerHTML='Real '+g+' AlphaFold model ('+S.uniprot+'), colored by domain, key residues as red spheres. '+
        '<a href="https://alphafold.ebi.ac.uk/entry/'+S.uniprot+'">View on AlphaFold DB</a>.';
    })
    .catch(e=>{note.innerHTML='Structure needs internet ('+e.message+'). View at '+
        '<a href="https://alphafold.ebi.ac.uk/entry/'+S.uniprot+'">alphafold.ebi.ac.uk/entry/'+S.uniprot+'</a>.';});
}
document.getElementById("q").addEventListener("keydown",e=>{if(e.key==="Enter")doLookup();});
</script>
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<script>buildToggle(); selectGene("__DEFAULT__");</script>
</body></html>"""

html = (TEMPLATE
        .replace("__GENES__", json.dumps(GENES))
        .replace("__PANEL__", GENE_PANEL)
        .replace("__DEFAULT__", "LRRK2"))
with open(f"{OUT}/lrrk2_demo.html", "w") as f:
    f.write(html)
print(f"wrote {OUT}/lrrk2_demo.html ({len(html)//1024} KB) with genes: {list(GENES)}")
