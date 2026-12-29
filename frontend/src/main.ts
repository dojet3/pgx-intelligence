// PGx Intelligence frontend - typed client for the FastAPI backend.
// No framework: the UI is small, and plain TypeScript keeps it dependency-free.

interface GeneSummary { gene: string; diplotypes: string[]; phenotype: string | null; status: string; concordant: boolean | null; }
interface SampleSummary { sample: string; display_name: string; generated_at: string; genes: GeneSummary[]; conflicts: number; recommendations: number; }
interface Job { id: string; kind: string; label: string; status: "queued" | "running" | "done" | "failed"; stage: string | null; sample?: string; detail?: string; }
interface EvidenceVariant { position: number; rsid: string | null; genotype: string[] | null; source: string; consequence: string | null; hgvsp: string | null; gnomad_af: number | null; clinvar: string | null; }
interface ResolvingPosition { position: number; rsid: string | null; source: string; resolves_fully?: boolean; outcomes_by_genotype: Record<string, string[]>; }
interface NoCallDetail {
  missing: number; total: number; threshold: number; missing_by_source: Record<string, number>;
  next_steps?: string[]; hypothetical_status?: "resolved" | "no_match" | "incomplete";
  hypothetical_diplotype: string | null; hypothetical_phenotype: string | null;
}
interface GeneFinding {
  gene: string; status: string; diplotypes: string[]; phenotype: string | null; activity_score: string | null;
  allele_functions: Record<string, string | null>; alternatives: string[]; evidence_variants: EvidenceVariant[];
  positions_total: number; position_sources: Record<string, number>; alleles_not_excluded: string[];
  genotype_only?: boolean;
  resolving_positions?: ResolvingPosition[]; no_call_detail?: NoCallDetail | null;
  messages: string[]; pharmcat_diplotypes: string[] | null; concordant_with_pharmcat: boolean | null;
  phenotype_concordant_with_pharmcat: boolean | null; diplotype_resolution: string; phenotype_resolution: string;
}
interface Recommendation { provisional?: boolean; provisional_reason?: string | null;
  provisional_impact?: "same_advice" | "different_advice" | "unknown";
  alternative_text?: string | null; alternative_outcome?: string | null;
  alternative_strength?: string | null; strength_differs?: boolean; more_alternatives?: boolean; drug: string; guideline: string; guideline_url: string | null; genes: Record<string, string>; population: string | null; strength: string | null; text: string; }
interface Findings {
  sample: string; generated_at: string; pipeline_version: string; provenance: Record<string, unknown>;
  quality: { ingestion?: Record<string, any>; normalization?: Record<string, any>; qc?: Record<string, any> };
  genes: GeneFinding[]; drug_guidance: { matched: Recommendation[]; not_evaluable: { guideline: string; genes_without_result: string[] }[] };
  conflicts: string[]; limitations: string[]; explanations: Record<string, { summary: string; uncertainty: string; source: string; note?: string }>;
}

const STAGES = ["0_fetch", "1_ingestion", "1b_region_subset", "2_normalization", "3_quality_control", "4_pgx_targets",
  "5_annotation", "6_interpretation", "7_evidence_integration", "8_explanations", "9_report"];

const $ = <T extends HTMLElement>(sel: string) => document.querySelector(sel) as T;
const esc = (s: unknown) => String(s ?? "").replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]!));
const short = (d: string) => {
  const m = d.match(/^(rs\d+) \w+ \((\w+)\)\/rs\d+ \w+ \((\w+)\)$/);
  return m ? `${m[1]} ${m[2]}/${m[3]}` : d;
};

async function api<T>(path: string, init?: RequestInit): Promise<T> {
  const r = await fetch(path, init);
  if (!r.ok) throw new Error(`${r.status}: ${(await r.text()).slice(0, 200)}`);
  return r.json() as Promise<T>;
}

// ---------------------------------------------------------------- state
let activeSample: string | null = null;
const watched = new Set<string>();

// ---------------------------------------------------------------- health + registry
async function loadHealth() {
  const el = $("#health");
  try {
    const h = await api<{ version: string; pharmcat: boolean }>("/api/health");
    el.textContent = `API v${h.version} · PharmCAT ${h.pharmcat ? "available" : "not installed"}`;
    el.classList.add("ok");
  } catch { el.textContent = "API unreachable"; }
  const g = await api<{ giab: { sample: string; coriell: string }[] }>("/api/genomes");
  $("#giab-samples").innerHTML = g.giab.map(s => `<option value="${s.sample}">${s.sample} (${s.coriell})</option>`).join("");
}

// ---------------------------------------------------------------- samples
async function loadSamples() {
  const list = await api<SampleSummary[]>("/api/samples");
  const el = $("#samples");
  if (!list.length) { el.className = "empty"; el.textContent = "No analysed samples yet."; return; }
  el.className = "";
  el.innerHTML = list.map(s => {
    const called = s.genes.filter(g => g.diplotypes.length).length;
    return `<button class="sample-item ${s.sample === activeSample ? "active" : ""}" data-sample="${esc(s.sample)}">
      ${esc(s.display_name)}<small>${called}/${s.genes.length} genes called · ${s.recommendations} CPIC recs${s.conflicts ? ` · ${s.conflicts} conflicts` : ""}</small></button>`;
  }).join("");
  el.querySelectorAll<HTMLButtonElement>(".sample-item").forEach(b => b.onclick = () => showSample(b.dataset.sample!));
}

// ---------------------------------------------------------------- jobs
function renderJob(j: Job): string {
  const i = Math.max(0, STAGES.indexOf(j.stage ?? ""));
  const pct = j.status === "done" ? 100 : Math.round((i / STAGES.length) * 100);
  const label = j.status === "failed" ? `failed - ${esc(j.detail)}` : j.status === "done" ? "done" : `${j.status} · ${esc(j.stage ?? "")}`;
  return `<div class="job ${j.status}"><b>${esc(j.label)}</b> <span class="muted">${label}</span>
    <div class="bar"><span style="width:${pct}%"></span></div></div>`;
}

async function pollJobs() {
  const jobs = await api<Job[]>("/api/runs");
  const el = $("#jobs");
  if (jobs.length) { el.className = ""; el.innerHTML = jobs.slice().reverse().map(renderJob).join(""); }
  for (const j of jobs) {
    if (watched.has(j.id) && j.status === "done") {
      watched.delete(j.id);
      await loadSamples();
      if (j.sample) showSample(j.sample);
    } else if (watched.has(j.id) && j.status === "failed") { watched.delete(j.id); }
  }
}

// ---------------------------------------------------------------- forms
function setupForms() {
  document.querySelectorAll<HTMLButtonElement>(".tab").forEach(t => t.onclick = () => {
    document.querySelectorAll(".tab").forEach(x => x.classList.toggle("active", x === t));
    $("#public-form").classList.toggle("hidden", t.dataset.tab !== "public");
    $("#upload-form").classList.toggle("hidden", t.dataset.tab !== "upload");
  });
  $<HTMLSelectElement>("#source").onchange = e => {
    const v = (e.target as HTMLSelectElement).value;
    $<HTMLInputElement>("#public-sample").placeholder = v === "giab" ? "HG002" : "HG00096";
    $<HTMLInputElement>("#public-sample").setAttribute("list", v === "giab" ? "giab-samples" : "");
    $("#source-hint").textContent = v === "giab"
      ? "GIAB truth calls + confident-region BED. Only PGx regions are downloaded."
      : "Raw joint-called GATK genotypes (VQSR filters kept). No callable BED, so more positions stay missing.";
  };
  $<HTMLFormElement>("#public-form").onsubmit = async e => {
    e.preventDefault();
    const fd = new FormData(e.target as HTMLFormElement);
    const job = await api<Job>("/api/runs/public", { method: "POST", headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ source: fd.get("source"), sample: String(fd.get("sample")).trim() }) });
    watched.add(job.id); pollJobs();
  };
  $<HTMLFormElement>("#upload-form").onsubmit = async e => {
    e.preventDefault();
    const form = e.target as HTMLFormElement;
    const fd = new FormData(form);
    fd.set("annotate", String((form.elements.namedItem("annotate") as HTMLInputElement).checked));
    fd.set("pharmcat", String((form.elements.namedItem("pharmcat") as HTMLInputElement).checked));
    if (!(fd.get("bed") as File)?.size) fd.delete("bed");
    try { const job = await api<Job>("/api/runs", { method: "POST", body: fd }); watched.add(job.id); pollJobs(); }
    catch (err) { alert(`Upload failed: ${(err as Error).message}`); }
  };
}

// ---------------------------------------------------------------- sample view
function geneRow(g: GeneFinding, f: Findings): string {
  const pc = g.concordant_with_pharmcat === null ? `<span class="muted">not run</span>`
    : `<span class="pill ${g.concordant_with_pharmcat ? "yes" : "no"}">${g.concordant_with_pharmcat ? "agrees" : "differs"}</span>
       <span class="muted">${esc((g.pharmcat_diplotypes ?? []).map(short).join(", ") || "no call")}</span>
       ${g.phenotype_concordant_with_pharmcat === null ? "" : `<br><span class="muted">phenotype ${g.phenotype_concordant_with_pharmcat ? "agrees" : "differs"}</span>`}`;
  const s = g.position_sources;
  const called = (s.OBSERVED ?? 0) + (s.REF_CALL ?? 0) + (s.INFERRED_REF ?? 0);
  const ex = f.explanations[g.gene];
  const resolve = (g.resolving_positions ?? []).length ? `<div class="resolve">
      <b>What would resolve this:</b> ${(g.resolving_positions ?? []).map(p => `<div>${esc(p.rsid ?? String(p.position))}
        <span class="muted">(${esc(p.source)}, ${p.resolves_fully ? "may settle it" : "narrows only"})</span>: ${Object.entries(p.outcomes_by_genotype)
          .map(([gt, oc]) => `<code>${esc(gt)}</code> &rarr; ${esc(oc.join(" or "))}`).join("; ")}</div>`).join("")}
    </div>` : "";
  const d = g.no_call_detail;
  const nocall = d ? `<div class="resolve"><b>Why there is no call:</b> ${d.missing} of ${d.total} defining
      positions are uncalled (${Object.entries(d.missing_by_source).map(([k, v]) => `${esc(k)} ${v}`).join(", ")}),
      above the ${Math.round(d.threshold * 100)}% limit. Whether the sequencing covered these positions is a separate question this VCF alone cannot answer.
      ${(d.next_steps ?? []).length ? `<div><b>What would resolve it</b>, by the evidence actually missing:
        <ul>${(d.next_steps ?? []).map(step => `<li>${esc(step)}</li>`).join("")}</ul>
        Raising <code>--max-missing</code> relaxes the threshold and lets the matcher proceed on the evidence present; it may or may not identify a diplotype, and does not turn a missing genotype into a reference one.</div>` : ""}
      <div class="hypothetical"><b>Hypothetical — not a result.</b> ${
        d.hypothetical_status === "incomplete"
          ? "This could not be evaluated: assuming reference still leaves a search too large to enumerate, so nothing follows about whether a diplotype would fit."
        : d.hypothetical_diplotype
          ? `If every uncalled position were reference, the call would be <code>${esc(d.hypothetical_diplotype)}</code>${
              d.hypothetical_phenotype ? ` (${esc(d.hypothetical_phenotype)})` : ""}. Not used for any drug guidance.`
        : "The search finished: even reading every uncalled position as reference, no known diplotype explains the genotypes."}</div>
    </div>` : "";
  const variants = g.evidence_variants.map(v => `<tr><td>${v.position}</td><td>${esc(v.rsid ?? "-")}</td>
    <td>${esc(v.genotype?.join("/") ?? "-")}</td><td>${esc(v.source)}</td><td>${esc(v.consequence ?? "-")}</td>
    <td>${esc((v.hgvsp ?? "-").split(":").pop())}</td><td>${v.gnomad_af?.toFixed(3) ?? "-"}</td></tr>`).join("");
  return `<tr class="clickable" data-gene="${g.gene}">
      <td><b>${g.gene}</b></td><td>${esc(g.diplotypes.map(short).join(" or ") || "-")}</td>
      <td>${g.genotype_only
        ? `<span class="muted" title="CPIC publishes no phenotype table for this gene; the result is the diplotype">genotype only</span>`
        : esc(g.phenotype ?? "-")}${g.activity_score ? ` <span class="muted">(AS ${g.activity_score})</span>` : ""}</td>
      <td><span class="pill ${g.status}">${g.status}</span><br><span class="muted">diplotype ${esc(g.diplotype_resolution.toLowerCase())}${g.genotype_only ? "" : ` · phenotype ${esc(g.phenotype_resolution.toLowerCase())}`}</span></td><td>${pc}</td><td>${called}/${g.positions_total}</td></tr>
    <tr class="detail hidden" id="detail-${g.gene}"><td colspan="6">
      ${ex ? `<div class="explain">${esc(ex.summary)}<br><span class="muted">${esc(ex.uncertainty)} · source: ${esc(ex.source)}</span></div>` : ""}
      ${g.messages.map(m => `<div class="muted">• ${esc(m)}</div>`).join("")}
      ${g.alternatives.length ? `<div class="muted">Alternative phasings: ${esc(g.alternatives.slice(0, 4).join(", "))}</div>` : ""}
      ${resolve}${nocall}
      ${variants ? `<table style="margin-top:8px"><tr><th>Position</th><th>rsID</th><th>Genotype</th><th>Evidence</th><th>VEP</th><th>Protein</th><th>gnomAD</th></tr>${variants}</table>` : ""}
    </td></tr>`;
}

function renderGuidance(f: Findings) {
  const q = $<HTMLInputElement>("#drug-filter").value.toLowerCase();
  const gene = $<HTMLSelectElement>("#gene-filter").value;
  const rows = f.drug_guidance.matched
    .filter(r => (!q || r.drug.toLowerCase().includes(q)) && (!gene || gene in r.genes))
    .sort((a, b) => a.drug.localeCompare(b.drug))
    .map(r => `<tr><td><b>${esc(r.drug)}</b>${r.guideline_url ? `<br><a href="${esc(r.guideline_url)}" target="_blank">guideline</a>` : ""}</td>
      <td>${Object.entries(r.genes).map(([k, v]) => `${esc(k)}: ${esc(v)}`).join("<br>")}</td>
      <td>${esc(r.population ?? "-")}</td><td>${esc(r.strength ?? "-")}${r.provisional ? `<br><span class="pill AMBIGUOUS" title="${esc(r.provisional_reason)}">provisional</span>${
        r.provisional_impact === "same_advice" ? `<br><span class="pill yes" title="the competing result gives the same CPIC text">same advice${r.strength_differs ? "*" : ""}</span>`
        : r.provisional_impact === "different_advice" ? `<br><span class="pill AMBIGUOUS">different advice</span>`
        : `<br><span class="muted">impact not determined</span>`}` : ""}</td>
      <td>${esc(r.text)}${
        r.provisional_impact === "different_advice" ? `<div class="alt"><b>If ${esc(r.alternative_outcome)} instead${r.more_alternatives ? " (one example)" : ""}:</b> ${
          r.alternative_text ? esc(r.alternative_text) + (r.alternative_strength && r.alternative_strength !== r.strength ? ` <span class="muted">(evidence: ${esc(r.alternative_strength)})</span>` : "")
                             : "CPIC has no recommendation that applies to that combination."}</div>`
        : r.strength_differs ? `<div class="alt"><span class="muted">Same CPIC text for ${esc(r.alternative_outcome)}, but the evidence strength differs: ${esc(r.strength)} here, ${esc(r.alternative_strength)} there.</span></div>`
        : ""}</td></tr>`).join("");
  $("#guidance").innerHTML = `<tr><th>Drug</th><th>Genes (lookup)</th><th>Population</th><th>Strength</th><th>CPIC recommendation</th></tr>${rows || `<tr><td colspan="5" class="muted">No matching recommendations.</td></tr>`}`;
}

async function showSample(sample: string) {
  activeSample = sample;
  loadSamples();
  const f = await api<Findings>(`/api/samples/${encodeURIComponent(sample)}/findings`);
  const called = f.genes.filter(g => g.diplotypes.length).length;
  const agree = f.genes.filter(g => g.concordant_with_pharmcat).length;
  const ing = f.quality.ingestion ?? {}, qc = f.quality.qc ?? {}, nm = f.quality.normalization ?? {};
  $("#main").innerHTML = `
    <div class="banner">Research use only - not clinically validated. Do not use for treatment decisions.</div>
    <div class="titlebar"><h2>${esc(f.sample)}</h2>
      <a href="/api/samples/${encodeURIComponent(sample)}/report" target="_blank">Open full HTML report ↗</a></div>
    <div class="tiles">
      <div class="tile"><div class="k">Genes called</div><div class="v">${called}/${f.genes.length}</div></div>
      <div class="tile"><div class="k">Agree with PharmCAT</div><div class="v">${agree}/${f.genes.length}</div></div>
      <div class="tile"><div class="k">CPIC recommendations</div><div class="v">${f.drug_guidance.matched.length}</div></div>
      <div class="tile"><div class="k">PASS variant genotypes</div><div class="v">${qc.pass_variant_genotypes ?? "-"}</div></div>
    </div>
    <h3>Pharmacogenes <span class="muted" style="font-weight:400">(click a row for evidence)</span></h3>
    <table id="genes"><tr><th>Gene</th><th>Diplotype</th><th>Phenotype</th><th>Status</th><th>PharmCAT</th><th>Positions called</th></tr>
      ${f.genes.map(g => geneRow(g, f)).join("")}</table>
    ${f.conflicts.length ? `<div class="conflicts"><b>Conflicts with PharmCAT (kept, not resolved):</b><br>${f.conflicts.map(esc).join("<br>")}</div>` : ""}
    <h3>CPIC drug guidance</h3>
    <div class="toolbar"><input id="drug-filter" placeholder="Filter by drug..."><select id="gene-filter"><option value="">All genes</option>
      ${f.genes.map(g => `<option>${g.gene}</option>`).join("")}</select></div>
    <table id="guidance"></table>
    <h3>Data quality</h3>
    <div class="grid2">
      <div class="card"><b>Input</b><br>Build ${esc(ing.genome_build)} (${esc(ing.build_evidence)})<br>
        gVCF ${esc(ing.is_gvcf)} · phased ${esc(ing.phased_genotypes)} · ${esc(ing.records_scanned)} records<br>
        Normalisation: ${esc(nm.split_records)} split, ${esc(nm.realigned_records)} realigned, ${esc(nm.het_alt_sites)} het-alt, ${esc(nm.ref_mismatches)} REF mismatches</div>
      <div class="card"><b>Quality control</b><br>${Object.entries(qc.status_counts ?? {}).map(([k, v]) => `${esc(k)} ${v}`).join(" · ")}<br>
        Ti/Tv ${esc(qc.ti_tv)} · het/hom ${esc(qc.het_hom_ratio)} · call rate ${esc(qc.call_rate)}</div>
    </div>
    <h3>Limitations</h3><ul>${f.limitations.map(l => `<li>${esc(l)}</li>`).join("")}</ul>`;
  document.querySelectorAll<HTMLTableRowElement>("#genes tr.clickable").forEach(tr =>
    tr.onclick = () => $(`#detail-${tr.dataset.gene}`).classList.toggle("hidden"));
  $<HTMLInputElement>("#drug-filter").oninput = () => renderGuidance(f);
  $<HTMLSelectElement>("#gene-filter").onchange = () => renderGuidance(f);
  renderGuidance(f);
}

// ---------------------------------------------------------------- boot
setupForms();
loadHealth();
loadSamples();
pollJobs();
setInterval(pollJobs, 2500);
