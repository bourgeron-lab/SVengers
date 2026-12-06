"""CSS and JavaScript of the cohort report and the family events pages."""

from __future__ import annotations

_CSS = """
body{font-family:system-ui,sans-serif;margin:2em auto;max-width:1100px;color:#1a1a2e;background:#fafafa}
h1{border-bottom:3px solid #2a6f97}h2{color:#2a6f97;margin-top:2em}h3{color:#444}
table{border-collapse:collapse;margin:1em 0;font-size:.9em;background:#fff}
th,td{border:1px solid #ccc;padding:4px 10px;text-align:right}
th{background:#2a6f97;color:#fff;text-align:center}
td:first-child,th:first-child{text-align:left}
tr:nth-child(even){background:#f0f4f8}
.kpi{display:inline-block;background:#fff;border:1px solid #ccc;border-radius:8px;
     padding:10px 22px;margin:6px;text-align:center}
.kpi b{display:block;font-size:1.7em;color:#2a6f97}
img{max-width:100%;background:#fff;border:1px solid #ddd;padding:4px}
.warn{color:#b23}
details{margin:.6em 0}summary{cursor:pointer;font-weight:600}
"""


_EVENTS_CSS = """
body{font-family:system-ui,sans-serif;font-size:13px;margin:16px;color:#1a1a2e;background:#fafafa}
h1{font-size:1.3rem}
.bar{position:sticky;top:0;background:#fafafa;padding:8px 0;border-bottom:1px solid #dde2de;
     display:flex;gap:1.2em;align-items:center;flex-wrap:wrap;z-index:2}
.bar select{font-size:13px;padding:2px 6px}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;background:#fff}
th,td{border-bottom:1px solid #dde2de;padding:3px 8px;text-align:right;white-space:nowrap}
th{position:sticky;top:44px;background:#eef1ee;font-size:11px;text-transform:uppercase;cursor:pointer;user-select:none}
th.sorted::after{content:" \\25b4"} th.sorted.desc::after{content:" \\25be"}
td:first-child,th:first-child{text-align:left}
tr.del td.t{color:#b3362b;font-weight:600} tr.dup td.t{color:#2a6f97;font-weight:600} tr.inv td.t{color:#7c3aed;font-weight:600}
tr.nopass{opacity:.55} .g{text-align:left;max-width:26ch;overflow:hidden;text-overflow:ellipsis}
.c{text-align:left;font-family:monospace;font-size:11px} .muted{color:#5c6763}
td.val{text-align:left;white-space:nowrap} td.val label{margin-right:.4em}
a.igv{font-size:11px;padding:1px 6px;border:1px solid #9ab;border-radius:4px;text-decoration:none;color:#2a6f97}
.bar button{font-size:12px;padding:2px 8px;cursor:pointer}
td.qcw{color:#b3362b}
"""

_EVENTS_JS = """
const rows = Array.from(document.querySelectorAll("tbody tr"));
const chrSel = document.getElementById("chr"), typeSel = document.getElementById("type"),
      valSel = document.getElementById("val"), ownSel = document.getElementById("own"),
      supSel = document.getElementById("sup"), qcSel = document.getElementById("qc"),
      passCb = document.getElementById("pass"), subCb = document.getElementById("sub"),
      count = document.getElementById("count");
function apply(){
  const c = chrSel.value, t = typeSel.value, v = valSel.value, p = passCb.checked,
        o = ownSel.value, sp = supSel.value, q = qcSel.value;
  let n = 0;
  for (const r of rows){
    const ok = (c === "all" || r.dataset.chr === c)
            && (t === "all" || r.dataset.type === t)
            && (v === "all" || (r.dataset.val || "none") === v)
            && (o === "all" || (o === "any" ? r.dataset.own !== "aucun" : r.dataset.own === o))
            && (sp === "all" || r.dataset.support === sp)
            && (q === "all" || r.dataset.qc === q)
            && (subCb.checked || r.dataset.sub !== "1")
            && (!p || r.dataset.pass === "1" || (subCb.checked && r.dataset.sub === "1"));
    r.hidden = !ok;
    if (ok) n++;
  }
  count.textContent = n.toLocaleString("fr-FR") + " / " + rows.length.toLocaleString("fr-FR");
}
chrSel.onchange = typeSel.onchange = valSel.onchange = ownSel.onchange = supSel.onchange
  = qcSel.onchange = passCb.onchange = subCb.onchange = apply;

// manual validation (IGV check): three exclusive radio buttons per row
// (vrai/faux/incertain — a forced binary choice pollutes labels on genuinely
// ambiguous calls: borderline coverage, fuzzy breakpoint, repeat region),
// remembered in this browser (localStorage) and exportable as TSV
const PAGE = "svengers-val:" + document.title + ":";
// before v2.0 (Vedette) the key prefix, the page title and the site ids carried
// the old name: still read, so a regenerated report keeps the checks made on it
const OLD_PAGE = "vedette-val:" + document.title.replace(/^SVengers/, "Vedette") + ":";
function oldKey(site){ return OLD_PAGE + site.replace(/^svengers_site_/, "vedette_site_"); }
const VAL_LABEL = {true: "vrai", false: "faux", unsure: "incertain"};
function store(){ try { return window.localStorage; } catch (e) { return null; } }
function setVal(r, v){
  r.dataset.val = v || "";
  for (const opt of ["true", "false", "unsure"]) r.querySelector(".v-" + opt).checked = v === opt;
  const s = store();
  if (s) { try {
    if (v) s.setItem(PAGE + r.dataset.site, v);
    else { s.removeItem(PAGE + r.dataset.site); s.removeItem(oldKey(r.dataset.site)); }
  } catch (e) {} }
}
for (const r of rows){
  const s = store(); let v = "";
  if (s) { try { v = s.getItem(PAGE + r.dataset.site) || s.getItem(oldKey(r.dataset.site)) || ""; } catch (e) {} }
  if (v) setVal(r, v);
  for (const opt of ["true", "false", "unsure"])
    r.querySelector(".v-" + opt).onchange = e => { setVal(r, e.target.checked ? opt : ""); apply(); };
  // send the locus (with 20% flanks) to a running IGV desktop (batch port).
  // A background fetch from a file:// page to localhost is blocked by some
  // browsers (private-network access): try it, and fall back to a real
  // navigation in a dedicated tab, which is never blocked (IGV answers "OK").
  r.querySelector(".igv").onclick = e => {
    e.preventDefault();
    const url = e.currentTarget.href;
    fetch(url, {mode: "no-cors"}).catch(() => window.open(url, "igv"));
  };
}
document.getElementById("export").onclick = () => {
  // resolve columns by header text: hardcoded cell indices break silently
  // every time a column is inserted
  const COL = {};
  document.querySelectorAll("thead th").forEach((th, i) => { COL[th.textContent.trim()] = i; });
  const EXPORT = [["filter", "FILTER"], ["sqmax", "SQmax"], ["carrier_frac", "% port."],
                  ["ref_carrier_frac", "fréq. réf."], ["lcr", "LCR"], ["segdup", "segdup"],
                  ["heritage", "héritage"], ["porteurs", "porteurs"], ["appel_propre", "appel propre"],
                  ["support", "support"], ["qc_porteur", "QC porteur"]];
  const head = ["site_id", "chr", "pos", "end", "type", "taille",
                ...EXPORT.map(c => c[0]), "validation"];
  const lines = [head.join("\\t")];
  for (const r of rows){
    if (!r.dataset.val) continue;
    const td = r.children;
    lines.push([r.dataset.site, r.dataset.chr, r.dataset.pos, r.dataset.end, r.dataset.type,
                r.dataset.size,
                ...EXPORT.map(c => (td[COL[c[1]]] || {textContent: ""}).textContent),
                VAL_LABEL[r.dataset.val] || r.dataset.val].join("\\t"));
  }
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([lines.join("\\n") + "\\n"], {type: "text/tab-separated-values"}));
  a.download = document.title.replace(/[^\\w.-]+/g, "_") + ".validation.tsv";
  a.click();
};
document.getElementById("import").onchange = e => {
  const f = e.target.files[0]; if (!f) return;
  f.text().then(txt => {
    // site ids are positional (svengers_site_N) and renumber when the cohort is
    // re-merged: match by id, then by exact locus, then by RO >= 0.9 same type;
    // a TSV exported before v2.0 names the same site vedette_site_N
    const bySite = {}, byLocus = {};
    for (const r of rows){
      bySite[r.dataset.site] = r;
      bySite[r.dataset.site.replace(/^svengers_site_/, "vedette_site_")] = r;
      byLocus[r.dataset.chr + ":" + r.dataset.pos + "-" + r.dataset.end + ":" + r.dataset.type] = r;
    }
    const L = txt.split(/\\r?\\n/); const h = L[0].split("\\t");
    const iS = h.indexOf("site_id"), iV = h.indexOf("validation"),
          iC = h.indexOf("chr"), iP = h.indexOf("pos"), iE = h.indexOf("end"), iT = h.indexOf("type");
    if (iS < 0 || iV < 0) { alert("TSV attendu avec colonnes site_id et validation"); return; }
    function findRow(c){
      let r = bySite[c[iS]];
      if (r || iC < 0 || iP < 0 || iE < 0 || iT < 0) return r;
      r = byLocus[c[iC] + ":" + c[iP] + "-" + c[iE] + ":" + c[iT]];
      if (r) return r;
      const p = parseInt(c[iP]), e = parseInt(c[iE]); let best = null, bestRo = 0;
      for (const q of rows){
        if (q.dataset.chr !== c[iC] || q.dataset.type !== c[iT]) continue;
        const qp = parseInt(q.dataset.pos), qe = parseInt(q.dataset.end);
        const ov = Math.min(e, qe) - Math.max(p, qp);
        if (ov <= 0) continue;
        const ro = ov / Math.max(e - p, qe - qp);
        if (ro >= 0.9 && ro > bestRo) { best = q; bestRo = ro; }
      }
      return best;
    }
    let n = 0;
    for (const line of L.slice(1)){
      const c = line.split("\\t"); const r = findRow(c); if (!r) continue;
      const v = (c[iV] || "").trim().toLowerCase();
      const norm = v === "vrai" ? "true" : v === "faux" ? "false"
        : v === "incertain" ? "unsure" : ["true", "false", "unsure"].includes(v) ? v : "";
      setVal(r, norm);
      n++;
    }
    apply(); alert(n + " validations importées");
  });
};
apply();

// column sorting: click a header to sort, click again to reverse
const tbody = document.querySelector("tbody");
const ths = Array.from(document.querySelectorAll("th"));
const NUM = /^-?[0-9]+([.][0-9]+)?$/;
function cellKey(r, i){
  const k = ths[i].dataset.key;
  if (k) { const v = r.dataset[k] || ""; return NUM.test(v) ? parseFloat(v) : v; }
  const t = r.children[i].textContent.trim().replace(/[\\s,\\u202f]/g, "");
  return NUM.test(t) ? parseFloat(t) : r.children[i].textContent.trim().toLowerCase();
}
document.querySelectorAll("th").forEach((th, i) => {
  th.onclick = () => {
    const desc = th.classList.contains("sorted") && !th.classList.contains("desc");
    document.querySelectorAll("th").forEach(h => h.classList.remove("sorted", "desc"));
    th.classList.add("sorted");
    if (desc) th.classList.add("desc");
    const sorted = rows.slice().sort((a, b) => {
      const ka = cellKey(a, i), kb = cellKey(b, i);
      const c = (typeof ka === "number" && typeof kb === "number")
        ? ka - kb : String(ka).localeCompare(String(kb), "fr");
      return desc ? -c : c;
    });
    tbody.append(...sorted);
  };
});
"""
