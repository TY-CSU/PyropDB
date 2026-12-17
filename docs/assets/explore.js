"use strict";

const panel = document.getElementById("record");
const genes = [...document.querySelectorAll("[data-gene]")];
const asNumber = (v) => v === "" ? "NA" : Number(v).toFixed(3).replace("-", "−");

function node(tag, text, parent, cls) {
  const n = document.createElement(tag);
  if (text) n.textContent = text;
  if (cls) n.className = cls;
  parent.append(n);
  return n;
}

function selectGene(gene) {
  const item = entries[gene];
  genes.forEach(b => b.setAttribute("aria-pressed", String(b.dataset.gene === gene)));
  panel.replaceChildren();
  const heading = node("div", null, panel, "recordhead");
  node("h3", gene, heading);
  node("a", "Live API ↗", heading).href = item.records[0].api_url;

  const t = node("table", null, panel);
  t.setAttribute("aria-label", gene + " in three ranked profiles");
  const h = node("tr", null, node("thead", null, t));
  ["Dataset", "Leading edge", "log₂ FC"].forEach(x => node("th", x, h).scope = "col");
  const body = node("tbody", null, t);
  for (const [ds, leading, value] of item.rows) {
    const line = node("tr", null, body);
    node("td", ds, line);
    node("td", leading ? "Yes" : "—", line);
    node("td", asNumber(value), line);
  }
  for (const r of item.records) {
    const block = node("div", null, panel, "evidence");
    const role = r.role.charAt(0).toUpperCase() + r.role.slice(1);
    node("b", "Record " + r.id + "  ·  " + role + "  ·  " + r.confidence, block);
    const disease = r.disease === "Unknown" ? "Disease unspecified" : r.disease;
    node("span", r.species + "  ·  " + disease, block);
  }
  if (gene === "KLF6") {
    const p = node("p", null, panel);
    node("a", "Gao et al. (2022)", p).href = "https://doi.org/10.1097/SHK.0000000000001881";
    p.append(" reported that KLF6 promoted pyroptosis in renal tubular epithelial cells in sepsis-associated acute kidney injury.");
  }
  if (item.rows.some(row => row[2] === "")) {
    node("p", "NA indicates that the gene was absent from the ranked profile.", panel);
  }
}

genes.forEach(button => button.addEventListener("click", () => selectGene(button.dataset.gene)));
selectGene("KLF6");

// Project Pages on the default GitHub domain can link back to their source.
const host = location.hostname.match(/^([a-z0-9-]+)\.github\.io$/i);
const project = location.pathname.split("/")[1];
if (host && /^[a-z0-9_-]+$/i.test(project)) {
  const link = document.getElementById("repourl");
  link.href = "https://github.com/" + host[1] + "/" + project;
  link.hidden = false;
}
