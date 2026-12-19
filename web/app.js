"use strict";

// ---------------------------------------------------------------------------
// What each check means, in plain words. Codes match label_audit.checks.
const CHECKS = {
  C1_LETTER_MIC: {
    name: "Letter contradicts the MIC",
    desc: "The lab named the EUCAST edition it used, and under that edition the MIC cannot give this letter.",
  },
  C2_NO_EDITION: {
    name: "No edition explains the letter",
    desc: "No EUCAST table from 2009 to 2026 gives this letter for this MIC.",
  },
  C3_OLD_EDITION: {
    name: "Letter from an old table",
    desc: "The letter fits an older EUCAST edition but not the current one. Often an out-of-date lab system rather than a mistake.",
    info: true,
  },
  C4_SWAP: {
    name: "S and R look reversed",
    desc: "For one lab and one drug with at least 20 results, 20% or fewer letters agree with the MICs, and 90% or more agree once S and R are swapped.",
  },
  C5_DUPLICATE: {
    name: "Same isolate, different answers",
    desc: "One isolate was tested against the same drug more than once, with different letters or MICs.",
  },
  C6_FORMAT: {
    name: "Can't be read",
    desc: "The MIC or the letter can't be parsed, so nothing else can be checked.",
  },
  G1_GENE_CONFLICT: {
    name: "Genome: resistance gene, but letter S",
    desc: "The isolate carries a gene that usually makes this drug fail, but the lab reported S. Runs only when you add genotypes.",
    genome: true,
  },
  AI_UNUSUAL: {
    name: "AI: unusual letter for this MIC",
    desc: "A model trained on the other labs, with no breakpoint table, finds this letter unlikely for this MIC. It means most labs report a different letter here, not that this one is wrong.",
    ai: true,
  },
};
const CODES = Object.keys(CHECKS);
const LETTER_OF = {
  s: "S", susceptible: "S", i: "I", intermediate: "I", "susceptible increased exposure": "I",
  sdd: "I", "susceptible dose dependent": "I", r: "R", resistant: "R",
  ns: "NS", nonsusceptible: "NS", "non susceptible": "NS",
};
const FLAG_ROWS_SHOWN = 500;
const tagClass = (code) => (CHECKS[code].ai ? "ai" : CHECKS[code].genome ? "genome" : CHECKS[code].info ? "info" : "");

const $ = (sel) => document.querySelector(sel);
const esc = (v) => String(v ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);
const fmt = (n) => Number(n).toLocaleString("en-US");
const pct = (x) => `${(100 * x).toFixed(x > 0 && x < 0.01 ? 1 : 0)}%`;
const year = (d) => (d ? d.slice(0, 4) : "");
const cap = (t) => (t ? t[0].toUpperCase() + t.slice(1) : "The letter");
const letterOf = (text) => LETTER_OF[String(text || "").trim().toLowerCase().replace(/[\s,_-]+/g, " ")] || null;

// ---------------------------------------------------------------------------
// The checker runs in a Web Worker so the page stays responsive.
const worker = new Worker("worker.js");
const pending = new Map();
let nextId = 1;
let workerReady = false;

worker.onmessage = (event) => {
  const msg = event.data;
  if (msg.id === 0) {
    if (msg.error) return setStatus(msg.error, "error");
    workerReady = true;
    if (!busy) setStatus("Ready. Run the example or drop a file.");
    return;
  }
  const job = pending.get(msg.id);
  if (!job) return;
  pending.delete(msg.id);
  msg.error ? job.reject(new Error(msg.error)) : job.resolve(msg);
};

function call(payload, transfer = []) {
  const id = nextId++;
  return new Promise((resolve, reject) => {
    pending.set(id, { resolve, reject });
    worker.postMessage({ id, ...payload }, transfer);
  });
}

function setStatus(text, kind = "") {
  const el = $("#status");
  el.textContent = text;
  el.className = `status ${kind}`;
}

// ---------------------------------------------------------------------------
// How it works: one row of a broth microdilution plate under two EUCAST editions.
const STRIP = {
  concs: [0.015, 0.03, 0.06, 0.125, 0.25, 0.5, 1, 2, 4, 8],
  mic: 0.5,
  editions: { "6.0": { s: 0.5, r: 1 }, "7.1": { s: 0.25, r: 0.5 } },
};

function drawStrip() {
  const svg = $("#strip-svg");
  const x0 = 30, dx = 46, y = 64, r = 17;
  const cx = (i) => x0 + i * dx;
  const micIdx = STRIP.concs.indexOf(STRIP.mic);
  let s = "";
  s += `<text x="${cx(micIdx)}" y="20" text-anchor="middle" font-size="13" font-weight="700" fill="var(--ink)">MIC</text>`;
  s += `<path d="M${cx(micIdx)} 26 l0 14 m-5 -6 l5 6 l5 -6" stroke="var(--agar)" stroke-width="2.5" fill="none" stroke-linecap="round"/>`;
  STRIP.concs.forEach((c, i) => {
    const grow = c < STRIP.mic;
    s += `<circle class="well ${grow ? "grow" : "clear"}" cx="${cx(i)}" cy="${y}" r="${r}"/>`;
    s += `<text x="${cx(i)}" y="${y + 36}" text-anchor="middle" font-size="12" fill="var(--ink-2)">${c}</text>`;
  });
  s += `<text x="${x0 - r}" y="${y + 56}" font-size="11" fill="var(--ink-2)">mg/L</text>`;
  const bandY = 132;
  for (const z of ["S", "I", "R"]) {
    s += `<rect class="zone" id="zone-${z}" y="${bandY}" height="16" rx="3" fill="var(--${z.toLowerCase()})"/>`;
    s += `<text class="zone-label" id="zl-${z}" y="${bandY + 34}" text-anchor="middle" font-size="13" font-weight="700" fill="var(--ink)">${z}</text>`;
  }
  s += `<text x="532" y="44" text-anchor="middle" font-size="12" fill="var(--ink-2)">reads as</text>`;
  s += `<text id="strip-letter" class="big-letter" x="532" y="112" text-anchor="middle">S</text>`;
  svg.innerHTML = s;
  svg.dataset.x0 = x0; svg.dataset.dx = dx; svg.dataset.r = r;
}

function setEdition(ed) {
  const svg = $("#strip-svg");
  const x0 = +svg.dataset.x0, dx = +svg.dataset.dx, r = +svg.dataset.r;
  const { s, r: rgt } = STRIP.editions[ed];
  const idx = (c) => STRIP.concs.indexOf(c);
  const left = x0 - r, right = x0 + (STRIP.concs.length - 1) * dx + r;
  const edge = (i) => x0 + i * dx + dx / 2; // boundary after well i
  const sEnd = edge(idx(s)), iEnd = edge(idx(rgt));
  const gap = 2;
  const zones = { S: [left, sEnd - gap / 2], I: [sEnd + gap / 2, iEnd - gap / 2], R: [iEnd + gap / 2, right] };
  for (const [z, [a, b]] of Object.entries(zones)) {
    const w = Math.max(0, b - a);
    const rect = $(`#zone-${z}`);
    rect.setAttribute("x", a); rect.setAttribute("width", w);
    rect.style.x = `${a}px`; rect.style.width = `${w}px`;
    const label = $(`#zl-${z}`);
    label.setAttribute("x", a + w / 2);
    label.style.opacity = w > 4 ? 1 : 0;
  }
  const letter = STRIP.mic <= s ? "S" : STRIP.mic <= rgt ? "I" : "R";
  const big = $("#strip-letter");
  big.textContent = letter;
  big.setAttribute("fill", `var(--${letter.toLowerCase()})`);
  document.querySelectorAll(".toggle button").forEach((b) => b.setAttribute("aria-pressed", String(b.dataset.ed === ed)));
}

let stripTouched = false;
function initStrip() {
  drawStrip();
  setEdition("6.0");
  document.querySelectorAll(".toggle button").forEach((b) =>
    b.addEventListener("click", () => { stripTouched = true; setEdition(b.dataset.ed); }));
  // Flip to the newer edition once, when the strip comes into view.
  if (!matchMedia("(prefers-reduced-motion: reduce)").matches && "IntersectionObserver" in window) {
    const seen = new IntersectionObserver((entries) => {
      if (!entries.some((e) => e.isIntersecting)) return;
      seen.disconnect();
      setTimeout(() => { if (!stripTouched) setEdition("7.1"); }, 1200);
    }, { threshold: 0.6 });
    seen.observe($("#strip-svg"));
  }
}

// ---------------------------------------------------------------------------
// Running a file.
let busy = false;
let data = null;
let isExample = false;
let activeFilter = "all";

let genoFile = null;    // { name, bytes } the person added
let tableFile = null;   // { name, bytes } a breakpoint table the person added
let lastInput = null;   // the last file checked, to rerun when genotypes are added

async function runFile(name, bytes, example = false, exampleGenotypes = null) {
  if (busy) return;
  busy = true;
  lastInput = { name, bytes: bytes.slice(0), example };
  document.querySelectorAll("#run-example, #run-example-2, #choose-file, #choose-file-2").forEach((b) => (b.disabled = true));
  setStatus(workerReady ? `Checking ${name}…` : "Loading the checker, then checking your file…", "busy");
  const started = performance.now();
  try {
    const blankStandard = $("#blank-eucast").checked ? "eucast" : "skip";
    const genoBytes = example ? exampleGenotypes : genoFile ? genoFile.bytes.slice(0) : null;
    const userTable = !example && tableFile ? tableFile.bytes.slice(0) : null;
    const names = JSON.stringify({
      input: name,
      genotypes: example ? "example_genotypes.csv" : genoFile ? genoFile.name : "",
      table: tableFile ? tableFile.name : "",
    });
    const res = await call({ type: "analyse", name, bytes, blankStandard, genotypes: genoBytes, userTable, names }, [bytes]);
    data = JSON.parse(res.json);
    isExample = example;
    const secs = ((performance.now() - started) / 1000).toFixed(1);
    const ct = data.custom_table;
    setStatus(`Checked ${fmt(data.n_records)} records from ${name} in ${secs} s.${ct ? ` Your table ${ct.name} added ${fmt(ct.rows)} ${ct.standards.join(" and ")} rows.` : ""}`);
    render();
    buildJump();
    $("#results").hidden = false;
    $("#results").scrollIntoView({ block: "start" });
  } catch (err) {
    // A message that already names the file stands on its own.
    const msg = String(err.message);
    setStatus(msg.startsWith(`${name} `) ? msg : `Couldn't check ${name}: ${msg}`, "error");
  } finally {
    busy = false;
    document.querySelectorAll("#run-example, #run-example-2, #choose-file, #choose-file-2").forEach((b) => (b.disabled = false));
  }
}

// Links to each result section that this file filled, so a long report stays easy to move around.
function buildJump() {
  const nav = $("#jump");
  const targets = [...document.querySelectorAll("#results [data-jump]")].filter((el) => !el.hidden);
  nav.innerHTML = targets.map((el) => `<a href="#${el.id}">${el.dataset.jump}</a>`).join("");
}

$("#jump").addEventListener("click", (event) => {
  const link = event.target.closest("a");
  const target = link && document.querySelector(link.getAttribute("href"));
  if (target && target.tagName === "DETAILS") target.open = true;
});

async function runExample() {
  const [buf, geno] = await Promise.all([
    fetch("example_records.csv").then((r) => r.arrayBuffer()),
    fetch("example_genotypes.csv").then((r) => (r.ok ? r.arrayBuffer() : null)),
  ]);
  runFile("example_records.csv", buf, true, geno);
}

async function addTable(file) {
  if (!file) return;
  tableFile = { name: file.name, bytes: await file.arrayBuffer() };
  $("#table-name").textContent = `Using ${file.name}.`;
  if (lastInput && !lastInput.example) runFile(lastInput.name, lastInput.bytes.slice(0), false);
  else setStatus(`${file.name} will be used with the next file you check (not with the made-up example).`);
}

function downloadTemplate() {
  const text = "standard,version,organism_group,drug,s_le,r_gt,r_ge,source\n";
  const url = URL.createObjectURL(new Blob([text], { type: "text/csv" }));
  const a = document.createElement("a");
  a.href = url; a.download = "breakpoints_template.csv";
  document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}

async function addGenotypes(file) {
  if (!file) return;
  genoFile = { name: file.name, bytes: await file.arrayBuffer() };
  $("#geno-name").textContent = `Using ${file.name}.`;
  if (lastInput && !lastInput.example) runFile(lastInput.name, lastInput.bytes.slice(0), false);
  else setStatus(`Genotypes from ${file.name} will be used for the next file you check.`);
}

async function runUpload(file) {
  if (!file) return;
  if (file.size > 150 * 1024 * 1024) {
    setStatus(`${file.name} is ${(file.size / 1048576).toFixed(0)} MB. Files over 150 MB are too large to check in a browser.`, "error");
    return;
  }
  runFile(file.name, await file.arrayBuffer(), false);
}

// ---------------------------------------------------------------------------
// Results.
function render() {
  $("#example-note").hidden = !isExample;
  renderStats();
  renderCheckBars();
  renderEditions();
  renderAI();
  renderGenome();
  renderLabs();
  renderSwaps();
  activeFilter = "all";
  renderFilters();
  renderFlags();
  renderTimeMachine();
  renderAntibiogram();
  renderSimulator();
  renderDownloads();
  renderHarmonize();
  $("#stress-out").innerHTML = "";
}

function renderStats() {
  const d = data;
  const shareChecked = d.n_records ? d.n_checkable / d.n_records : 0;
  const shareFlagged = d.n_checkable ? d.n_records_flagged / d.n_checkable : 0;
  const tiles = [
    [fmt(d.n_records), "records read"],
    [fmt(d.n_checkable), `checked by the rules (${pct(shareChecked)})`],
    [fmt(d.n_records_flagged), `records flagged${d.n_checkable ? ` (${pct(shareFlagged)} of checked)` : ""}`],
    [`${fmt(d.n_labs_flagged)} of ${fmt(d.n_labs)}`, "labs with at least one flag"],
  ];
  $("#stats").innerHTML = tiles.map(([b, s]) => `<div class="stat"><b>${b}</b><span>${s}</span></div>`).join("");
}

function renderCheckBars() {
  const max = Math.max(1, ...data.checks.map((c) => c.records));
  $("#checks-chart").innerHTML = `<div class="bars">${data.checks.map((c) => {
    const info = CHECKS[c.code];
    const w = (100 * c.records) / max;
    return `<div class="bar-row ${tagClass(c.code)} ${c.records ? "" : "zero"}" title="${esc(info.desc)}">
      <span class="bar-label">${esc(info.name)}${info.info ? "<small>for information</small>" : ""}</span>
      <span class="bar-val">${fmt(c.records)} record${c.records === 1 ? "" : "s"}</span>
      <div class="bar-track"><div class="bar-fill" style="width:${w}%"></div></div>
    </div>`;
  }).join("")}</div>`;
}

function renderLabs() {
  const labs = data.labs.filter((l) => l.n_flagged > 0).slice(0, 12);
  if (!labs.length) {
    $("#labs-table").innerHTML = `<p class="panel-sub">No lab has a flagged record.</p>`;
    return;
  }
  const rows = labs.map((l) => {
    const top = Object.entries(l.checks).sort((a, b) => b[1] - a[1])[0];
    return `<tr><td>${esc(l.bioproject)}</td><td class="num">${fmt(l.n_records)}</td>
      <td class="num">${fmt(l.n_flagged)}</td>
      <td class="num">${pct(l.share_flagged)}</td>
      <td class="wrap">${top ? esc(CHECKS[top[0]].name) : ""}</td></tr>`;
  }).join("");
  $("#labs-table").innerHTML = `<div class="table-wrap"><table>
    <thead><tr><th>Lab (BioProject)</th><th class="num">Records</th><th class="num">Flagged</th><th class="num">Share</th><th>Most common flag</th></tr></thead>
    <tbody>${rows}</tbody></table></div>`;
}

const RAMP = ["#f1f4f3", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac"];
function renderSwaps() {
  const panel = $("#swap-panel");
  if (!data.swaps.length) {
    panel.hidden = false;
    $("#swaps").innerHTML = `<p class="panel-sub">No lab and drug in this file has its S and R reversed.</p>`;
    return;
  }
  panel.hidden = false;
  $("#swaps").innerHTML = data.swaps.map((g) => {
    const max = Math.max(1, ...["S", "I", "R"].flatMap((a) => ["S", "I", "R"].map((b) => g.cells[a][b])));
    const cell = (sub, imp) => {
      const n = g.cells[sub][imp];
      const step = n ? Math.min(RAMP.length - 1, 1 + Math.floor((n / max) * (RAMP.length - 2))) : 0;
      const dark = step >= 4;
      const diag = sub === imp;
      return `<td class="cell" style="background:${RAMP[step]};color:${dark ? "#fff" : "var(--ink)"};${diag ? "outline:2px dashed var(--ink);outline-offset:-3px;" : ""}"
        data-tip="${esc(`${n} result${n === 1 ? "" : "s"} submitted as ${sub}, MIC says ${imp}`)}">${n || ""}</td>`;
    };
    return `<div class="swap"><h4>${esc(g.bioproject)}</h4>
      <p>${esc(g.drug)}, ${g.n_decidable} results. ${pct(g.agreement)} agree as submitted, ${pct(g.swapped_agreement)} after swapping S and R.</p>
      <table aria-label="Submitted letter by the letter the MIC gives"><thead>
        <tr><th class="axis-label">Submitted</th><th colspan="3" class="axis-label">MIC says</th></tr>
        <tr><th></th><th>S</th><th>I</th><th>R</th></tr></thead>
      <tbody>${["S", "I", "R"].map((sub) => `<tr><th>${sub}</th>${["S", "I", "R"].map((imp) => cell(sub, imp)).join("")}</tr>`).join("")}</tbody></table></div>`;
  }).join("");
}

function renderFilters() {
  const counts = {};
  for (const f of data.flags) counts[f.check] = (counts[f.check] || 0) + 1;
  const total = data.checks.reduce((n, c) => n + c.rows, 0);
  const chips = [["all", `All (${fmt(total)})`]].concat(
    CODES.filter((c) => counts[c]).map((c) => [c, `${CHECKS[c].name} (${fmt(data.checks.find((x) => x.code === c).rows)})`]),
  );
  $("#filters").innerHTML = chips.map(([k, label]) =>
    `<button type="button" class="chip" data-filter="${k}" aria-pressed="${k === activeFilter}">${esc(label)}</button>`).join("");
  $("#filters").querySelectorAll(".chip").forEach((b) => b.addEventListener("click", () => {
    activeFilter = b.dataset.filter;
    renderFilters();
    renderFlags();
  }));
}

function letterChip(text) {
  const parts = String(text || "").split("/").map((t) => t.trim()).filter(Boolean);
  if (!parts.length) return `<span class="letter x">–</span>`;
  return parts.map((t) => {
    const l = letterOf(t) || (/^(S|I|R|NS|SDD)$/.test(t) ? t : null);
    return l && "SIR".includes(l) ? `<span class="letter ${l}">${l}</span>` : `<span class="letter x">${esc(t)}</span>`;
  }).join(" ");
}

function renderFlags() {
  const rows = data.flags.filter((f) => activeFilter === "all" || f.check === activeFilter);
  const shown = rows.slice(0, FLAG_ROWS_SHOWN);
  if (!rows.length) {
    $("#flags-table").innerHTML = `<p class="panel-sub" style="padding:12px">No flags. Every checked letter matches its MIC.</p>`;
  } else {
    $("#flags-table").innerHTML = `<table><thead><tr><th>Kind</th><th>Lab</th><th>Isolate</th><th>Drug</th><th class="num">MIC</th><th>Submitted</th><th>MIC says</th></tr></thead><tbody>${
      shown.map((f, i) => `<tr class="clickable" tabindex="0" data-i="${data.flags.indexOf(f)}" aria-label="${esc(`${CHECKS[f.check].name}: ${f.biosample} ${f.drug}`)}">
        <td><span class="tag ${tagClass(f.check)}">${esc(CHECKS[f.check].name)}</span></td>
        <td>${esc(f.bioproject)}</td><td>${esc(f.biosample)}</td><td>${esc(f.drug)}</td>
        <td class="num">${esc(f.mic)}</td><td>${letterChip(f.submitted)}</td><td>${letterChip(f.implied)}</td></tr>`).join("")
    }</tbody></table>`;
  }
  const more = $("#flags-more");
  const total = activeFilter === "all" ? data.checks.reduce((n, c) => n + c.rows, 0) : data.checks.find((c) => c.code === activeFilter).rows;
  more.hidden = total <= shown.length;
  more.textContent = `Showing ${fmt(shown.length)} of ${fmt(total)} flags. All of them are in flags.csv below.`;
  $("#flags-table").querySelectorAll("tr.clickable").forEach((tr) => {
    const open = () => openDetail(data.flags[+tr.dataset.i], tr);
    tr.addEventListener("click", open);
    tr.addEventListener("keydown", (e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); open(); } });
  });
}

// ---------------------------------------------------------------------------
// What the AI learned.
const mgl = (v) => (v == null ? "" : v >= 1 ? String(v) : String(+v.toPrecision(3)));
const cutText = (range) => (!range ? "–" : range[0] === range[1] ? mgl(range[0]) : `${mgl(range[0])} to ${mgl(range[1])}`);
const STATUS = {
  learned: "learned from this file",
  "public model": "public NCBI model",
  "too few results": "too few results",
  "too few labs": "too few labs",
  "almost all one letter": "almost all one letter",
  "letters don't rise with MIC": "letters don't rise with MIC",
};

function renderAI() {
  const ai = data.ai;
  const clsi = ai.scored_by_standard.CLSI || 0;
  const ag = ai.agreement;
  const ruleFlags = ag.both + ag.rules_only;
  const tiles = [
    [fmt(ai.n_scored), `results the AI scored (${pct(data.n_records ? ai.n_scored / data.n_records : 0)} of the file)`],
    [fmt(clsi), "of them tested under CLSI, which the rules can't check"],
    [fmt(ai.n_flagged), "results the AI flags"],
    [ruleFlags ? pct(ag.both / ruleFlags) : "–", ruleFlags ? `of rule flags on EUCAST results the AI also found (${fmt(ag.both)} of ${fmt(ruleFlags)})` : "no rule flags to compare with"],
  ];
  $("#ai-stats").innerHTML = tiles.map(([b, s]) => `<div class="stat"><b>${b}</b><span>${s}</span></div>`).join("");
  const rows = ai.groups.filter((g) => g.status === "learned" || g.status === "public model" || g.n >= 30).slice(0, 24);
  if (!rows.length) {
    $("#ai-groups").innerHTML = `<p class="panel-sub" style="padding:12px">No drug in this file has enough results for the model.</p>`;
    return;
  }
  const match = (learnedRange, published) => {
    if (!learnedRange || published == null) return "";
    const k = Math.round(Math.log2(published));
    const ok = Math.round(Math.log2(learnedRange[0])) <= k && k <= Math.round(Math.log2(learnedRange[1]));
    return `<span class="match ${ok ? "yes" : "no"}">${ok ? "✓" : "≠"}</span>`;
  };
  $("#ai-groups").innerHTML = `<table><thead><tr><th>Drug</th><th>Standard</th><th class="num">Results</th><th class="num">Labs</th>
    <th>Learned S ≤</th><th>Learned R ></th><th>Newest EUCAST</th><th class="num">AI flags</th><th>Scored by</th></tr></thead><tbody>${
    rows.map((g) => {
      const pub = g.published;
      return `<tr><td>${esc(g.drug)}, <i>${esc(g.organism)}</i></td><td>${esc(g.standard)}</td>
        <td class="num">${fmt(g.n)}</td><td class="num">${fmt(g.labs)}</td>
        <td>${g.status === "learned" ? `${cutText(g.learned_s_le)} ${match(g.learned_s_le, pub && pub.s_le)}` : "–"}</td>
        <td>${g.status === "learned" ? `${cutText(g.learned_r_gt)} ${match(g.learned_r_gt, pub && pub.r_gt)}` : "–"}</td>
        <td>${pub ? `S ≤ ${mgl(pub.s_le)}, R > ${mgl(pub.r_gt)} (${esc(pub.version)})` : "–"}</td>
        <td class="num">${g.status === "learned" || g.status === "public model" ? fmt(g.flags) : ""}</td>
        <td class="wrap">${esc(STATUS[g.status] || g.status)}</td></tr>`;
    }).join("")}</tbody></table>`;
}

function curveSVG(ai, d) {
  const pts = ai.curve.points;
  const W = 600, H = 230, left = 44, right = 16, top = 14, bottom = 40;
  const kMin = pts[0].k, kMax = pts.at(-1).k;
  const x = (k) => left + ((k - kMin) / Math.max(1, kMax - kMin)) * (W - left - right);
  const y = (p) => top + (1 - p) * (H - top - bottom);
  let s = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(`Predicted chance of S, I and R by MIC for ${d.drug}`)}">`;
  for (const v of [0, 0.5, 1]) {
    s += `<line x1="${left}" x2="${W - right}" y1="${y(v)}" y2="${y(v)}" stroke="${v === 0 ? "var(--axis)" : "#e7ebe9"}" stroke-width="1"/>`;
    s += `<text x="${left - 6}" y="${y(v) + 4}" text-anchor="end" font-size="10" fill="var(--ink-2)">${v * 100}%</text>`;
  }
  pts.forEach((p, i) => {
    if (i % (pts.length > 14 ? 2 : 1) === 0) s += `<text x="${x(p.k)}" y="${H - bottom + 16}" text-anchor="middle" font-size="10" fill="var(--ink-2)">${stepLabel(p.k)}</text>`;
  });
  s += `<text x="${left}" y="${H - 6}" font-size="10" fill="var(--ink-2)">MIC, mg/L</text>`;
  const kx = ai.curve.k;
  s += `<line x1="${x(kx)}" x2="${x(kx)}" y1="${top}" y2="${H - bottom}" stroke="var(--agar)" stroke-width="3" opacity=".8"/>`;
  for (const [L, c] of [["S", "--s"], ["I", "--i"], ["R", "--r"]]) {
    const path = pts.map((p, i) => `${i ? "L" : "M"}${x(p.k).toFixed(1)},${y(p[L]).toFixed(1)}`).join(" ");
    s += `<path d="${path}" fill="none" stroke="var(${c})" stroke-width="2.5" stroke-linejoin="round"/>`;
    const last = pts.at(-1), first = pts[0];
    const end = L === "S" ? first : last;
    s += `<text x="${x(end.k) + (L === "S" ? 6 : -6)}" y="${y(end[L]) + (end[L] > 0.9 ? 14 : -6)}" text-anchor="${L === "S" ? "start" : "end"}" font-size="11" font-weight="700" fill="var(--ink)">${L}</text>`;
  }
  const L = d.letter && "SIR".includes(d.letter) ? d.letter : null;
  if (L) {
    const p = ai.probs[L];
    s += `<circle cx="${x(kx)}" cy="${y(p)}" r="6" fill="#fff" stroke="var(--ink)" stroke-width="2.5"/>`;
    s += `<text x="${x(kx) + 10}" y="${y(p) - 8}" font-size="11" font-weight="700" fill="var(--ink)">submitted ${L}: ${Math.round(100 * p)}%</text>`;
  }
  return s + "</svg>";
}


// ---------------------------------------------------------------------------
// Which table is each lab using?
const VERDICT_CLASS = {
  "older table": "older", "current table": "current",
  "fits no single table well": "bad", "many letters fit no table": "bad",
};

function renderEditions() {
  const all = data.lab_editions;
  const shown = all.filter((l) => !l.verdict.startsWith("too few"));
  const few = all.length - shown.length;
  if (!shown.length) {
    $("#editions-table").innerHTML = `<p class="panel-sub">No lab has enough results that tell the tables apart${few ? ` (${fmt(few)} lab${few === 1 ? "" : "s"} checked)` : ""}.</p>`;
    return;
  }
  const span = (l) => (!l.best.length ? "–" : l.best.length === 1 ? `${esc(l.best[0])}${l.best_from ? ` (${esc(l.best_from)})` : ""}`
    : `${esc(l.best[0])} to ${esc(l.best.at(-1))}${l.best_from ? ` (${esc(l.best_from)} to ${esc(l.best_to)})` : ""}`);
  $("#editions-table").innerHTML = `<div class="table-wrap"><table><thead><tr><th>Lab (BioProject)</th><th>Standard</th>
    <th class="num">Results that tell tables apart</th><th>Best-fitting editions</th><th class="num">Best fit</th><th class="num">Newest edition fits</th><th>Reading</th></tr></thead><tbody>${
    shown.map((l) => `<tr><td>${esc(l.bioproject)}</td><td>${esc(l.standard)}</td><td class="num">${fmt(l.n_discriminating)}</td>
      <td>${span(l)}</td><td class="num">${l.best_share == null ? "–" : pct(l.best_share)}</td>
      <td class="num">${l.newest_share == null ? "–" : pct(l.newest_share)}</td>
      <td><span class="verdict-tag ${VERDICT_CLASS[l.verdict] || ""}">${esc(l.verdict)}</span>${l.verdict === "many letters fit no table" ? `<br><span class="ci">${fmt(l.n_no_fit)} letters fit no edition</span>` : ""}</td></tr>`).join("")
  }</tbody></table></div>${few ? `<p class="panel-sub" style="margin-top:8px">${fmt(few)} more lab${few === 1 ? " has" : "s have"} too few results that tell the tables apart.</p>` : ""}`;
}

// ---------------------------------------------------------------------------
// Genome cross-check.
function renderGenome() {
  const g = data.genome;
  if (!g) {
    $("#genome-body").innerHTML = `<p class="panel-sub">Add a genotype file above to cross-check letters against resistance genes. The made-up example comes with made-up genotypes.</p>`;
    return;
  }
  const tiles = [
    [fmt(g.n_with_genotype), `results with a genotype (${fmt(g.n_samples)} isolates)`],
    [fmt(g.n_predicted), "where a gene predicts the drug will fail"],
    [fmt(g.n_conflicts), "gene found, but the letter is S"],
    [`${fmt(g.supports_mic)} : ${fmt(g.supports_letter)}`, "rule flags the genome settles: siding with the MIC : siding with the letter"],
  ];
  const labs = g.labs.filter((l) => l.predicted > 0).slice(0, 10);
  const labRows = labs.map((l) => `<tr><td>${esc(l.bioproject)}</td><td class="num">${fmt(l.predicted)}</td><td class="num">${fmt(l.conflicts)}</td><td class="num">${pct(l.conflicts / l.predicted)}</td></tr>`).join("");
  const rules = g.rules.map((r) => `<tr><td>${esc(r.gene)}</td><td class="gene">${esc(r.symbol)}</td><td class="wrap">${esc(r.drugs.join(", "))}</td></tr>`).join("");
  $("#genome-body").innerHTML = `<div class="stats ai-stats">${tiles.map(([b, s]) => `<div class="stat"><b>${b}</b><span>${s}</span></div>`).join("")}</div>
    ${labs.length ? `<div class="table-wrap"><table><thead><tr><th>Lab (BioProject)</th><th class="num">Results where a gene predicts failure</th><th class="num">Gene found, letter S</th><th class="num">Share</th></tr></thead><tbody>${labRows}</tbody></table></div>` : ""}
    <details class="rules"><summary>Gene-to-drug links used</summary>
      <div class="table-wrap" style="margin-top:10px"><table><thead><tr><th>Gene</th><th>Symbols</th><th>Drugs it usually makes fail</th></tr></thead><tbody>${rules}</tbody></table></div>
      <p class="panel-sub" style="margin-top:8px">Only complete genes and point mutations count; partial or broken genes are ignored. OXA-48-like carbapenemases are left out because isolates carrying them often test susceptible to meropenem.</p>
    </details>`;
}

function genomeSection(d) {
  if (!d.has_genotypes) return "";
  const g = d.genome;
  if (!g) return `<h4>What the genome says</h4><p class="panel-sub">No genotype for this isolate in your genotype file.</p>`;
  if (!g.genes.length) return `<h4>What the genome says</h4><p class="panel-sub">No gene on the list predicts that ${esc(d.drug)} will fail. That doesn't mean the isolate is susceptible: resistance has other causes.</p>`;
  const verdict = g.verdict === "supports_mic" ? "The MIC agrees with the gene, so the letter is the likely error."
    : g.verdict === "supports_letter" ? "The letter agrees with the gene. Either the MIC is wrong, or the gene is present but not doing much, which happens."
    : g.conflict ? "The lab still reported S." : "The letter fits the gene.";
  return `<h4>What the genome says</h4><p class="panel-sub">Found <span class="gene">${esc(g.genes.join(", "))}</span>, which usually ${g.genes.length > 1 ? "make" : "makes"} ${esc(d.drug)} fail. <b>${verdict}</b></p>`;
}

// ---------------------------------------------------------------------------
// "Why was this flagged?" drawer with the dilution ladder.
const LADDER_LABELS = { "-9": "0.002", "-8": "0.004", "-7": "0.008", "-6": "0.016", "-5": "0.03", "-4": "0.06", "-3": "0.125", "-2": "0.25", "-1": "0.5" };
const stepLabel = (k) => LADDER_LABELS[k] ?? String(2 ** k);
const log2 = (v) => Math.round(Math.log2(v));
let lastRow = null;

async function openDetail(flag, row) {
  document.querySelectorAll("tr.selected").forEach((t) => t.classList.remove("selected"));
  row.classList.add("selected");
  lastRow = row;
  const res = await call({ type: "explain", recordId: flag.record_id });
  const d = JSON.parse(res.json);
  const others = data.flags.filter((f) => f.record_id === flag.record_id);
  const fitting = d.editions.filter((e) => e.fits).map((e) => e.version);
  const fitText = !d.editions.length ? "No EUCAST breakpoints for this organism and drug."
    : !fitting.length ? `No EUCAST edition from ${d.editions[0].version} to ${d.editions.at(-1).version} gives ${esc(d.letter_word)} for this MIC.`
    : fitting.length === d.editions.length ? `Every EUCAST edition allows ${esc(d.letter_word)} for this MIC.`
    : `${esc(cap(d.letter_word))} fits EUCAST ${ranges(d.editions)} only.`;
  $("#detail-body").innerHTML = `
    <dl class="facts">
      <dt>Lab</dt><dd>${esc(d.bioproject)}</dd>
      <dt>Isolate</dt><dd>${esc(d.biosample)}, <i>${esc(d.organism)}</i></dd>
      <dt>Drug</dt><dd>${esc(d.drug)}</dd>
      <dt>MIC</dt><dd>${esc(d.mic)} mg/L</dd>
      <dt>Submitted</dt><dd>${letterChip(d.submitted)} ${esc(d.submitted)}</dd>
      <dt>Edition named</dt><dd>${d.standard_version ? `EUCAST ${esc(d.standard_version)}` : "none"}</dd>
    </dl>
    <div class="verdict">${others.map((f) => `<p><span class="tag ${tagClass(f.check)}">${esc(CHECKS[f.check].name)}</span> ${esc(f.reason)}</p>`).join("")}
      <p><b>${fitText}</b></p></div>
    ${genomeSection(d)}
    ${d.ai && d.ai.curve ? `<h4>What the AI expects</h4>
      <p class="panel-sub">${d.ai.curve.source === "public" ? `Trained on public NCBI results from ${fmt(d.ai.curve.trained_labs)} labs.` : `Trained on ${fmt(d.ai.curve.trained_on)} results from ${fmt(d.ai.curve.trained_labs)} other labs in this file; this lab's own results were left out.`} The lines show the predicted chance of S, I and R at each MIC. It expects <b>${esc(d.ai.ai_letter)}</b> here and gives the submitted letter ${Math.round(100 * d.ai.p_given)}%.</p>
      <div class="legend"><span><i style="background:var(--s)"></i>S</span><span><i style="background:var(--i)"></i>I</span><span><i style="background:var(--r)"></i>R</span><span><i style="background:var(--agar)"></i>this MIC</span></div>
      <div id="curve">${curveSVG(d.ai, d)}</div>` : ""}
    ${d.editions.length ? `<h4>What the EUCAST rules say</h4>
    <div class="legend"><span><i style="background:var(--s)"></i>S</span><span><i style="background:var(--i)"></i>I</span><span><i style="background:var(--r)"></i>R</span><span><i style="background:none;outline:2.5px solid var(--agar);outline-offset:-2px"></i>this MIC</span></div>
    <div id="ladder">${ladderSVG(d)}</div>
    <p class="panel-sub">Each row is one EUCAST edition. The colored cells show which dilution steps read as S, I or R in that edition; the outlined column is this result's MIC.</p>` : `<p class="panel-sub">No EUCAST breakpoints apply to this result${d.standard === "CLSI" ? ", because it was tested under CLSI" : ""}, so only the AI can judge it.</p>`}`;
  const panel = $("#detail");
  panel.hidden = false;
  panel.focus();
}

function ranges(editions) {
  const out = [];
  let start = null, prev = null;
  editions.forEach((e, i) => {
    if (e.fits && start === null) start = e;
    if (e.fits) prev = e;
    if ((!e.fits || i === editions.length - 1) && start) {
      out.push(start === prev ? start.version : `${start.version} to ${prev.version}`);
      start = null;
    }
  });
  return out.join(", ");
}

function ladderSVG(d) {
  const eds = d.editions;
  const values = eds.flatMap((e) => [e.s_le, e.r_gt].filter((v) => v != null));
  if (d.mic_low) values.push(d.mic_low);
  if (d.mic_high) values.push(d.mic_high);
  let kMin = Math.min(...values.map(log2)) - 2, kMax = Math.max(...values.map(log2)) + 2;
  kMin = Math.max(-9, kMin); kMax = Math.min(9, kMax);
  const ks = []; for (let k = kMin; k <= kMax; k++) ks.push(k);
  const W = 600, left = 92, right = 96, top = 26, rowH = 20, gap = 2;
  const cw = (W - left - right) / ks.length;
  const H = top + eds.length * rowH + 30;
  const lo = d.mic_low ? log2(d.mic_low) : kMin;
  const hi = d.mic_high ? log2(d.mic_high) : kMax;
  let s = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(`Breakpoints for ${d.drug} in ${eds.length} EUCAST editions, with this MIC marked`)}">`;
  ks.forEach((k, j) => {
    if (j % (ks.length > 14 ? 2 : 1) === 0) s += `<text x="${left + j * cw + cw / 2}" y="${top - 8}" text-anchor="middle" font-size="10" fill="var(--ink-2)">${stepLabel(k)}</text>`;
  });
  eds.forEach((e, i) => {
    const y = top + i * rowH;
    const sK = log2(e.s_le), rK = e.r_gt != null ? log2(e.r_gt) : sK;
    s += `<text x="${left - 8}" y="${y + rowH / 2 + 4}" text-anchor="end" font-size="11" fill="var(--ink)" font-weight="${e.named ? 800 : 500}">${esc(e.version)} (${year(e.valid_from)})</text>`;
    ks.forEach((k, j) => {
      const cat = k <= sK ? "s" : k <= rK ? "i" : "r";
      s += `<rect x="${left + j * cw + gap / 2}" y="${y + gap / 2}" width="${cw - gap}" height="${rowH - gap}" rx="2" fill="var(--${cat})" opacity="${e.fits ? 1 : 0.42}"/>`;
    });
    s += `<text x="${W - right + 10}" y="${y + rowH / 2 + 4}" font-size="11" fill="var(--ink)">${e.fits ? "✓ fits" : "✗ doesn't fit"}</text>`;
  });
  const xa = left + (Math.max(lo, kMin) - kMin) * cw, xb = left + (Math.min(hi, kMax) - kMin + 1) * cw;
  s += `<rect x="${xa}" y="${top - 2}" width="${xb - xa}" height="${eds.length * rowH + 4}" fill="none" stroke="var(--agar)" stroke-width="3" rx="4"/>`;
  s += `<text x="${(xa + xb) / 2}" y="${top + eds.length * rowH + 20}" text-anchor="middle" font-size="11" font-weight="700" fill="var(--ink)">MIC ${esc(d.mic)}</text>`;
  s += `<text x="${left}" y="${top + eds.length * rowH + 20}" font-size="10" fill="var(--ink-2)">mg/L</text>`;
  return s + "</svg>";
}

function closeDetail() {
  $("#detail").hidden = true;
  if (lastRow) lastRow.focus();
}

// ---------------------------------------------------------------------------
// Breakpoint time machine.
function renderTimeMachine() {
  const tm = data.time_machine;
  const panel = $("#tm-panel");
  panel.hidden = !tm.length;
  if (!tm.length) return;
  const sel = $("#tm-select");
  const best = tm.reduce((a, b, i) => (b.moved > tm[a].moved ? i : a), 0);
  sel.innerHTML = tm.map((t, i) => `<option value="${i}" ${i === best ? "selected" : ""}>${esc(t.drug)}, ${esc(t.organism)} (${fmt(t.n)} MICs)</option>`).join("");
  sel.onchange = () => drawTimeMachine(tm[+sel.value]);
  $("#tm-legend").innerHTML = `<span><i style="background:var(--s)"></i>S</span><span><i style="background:var(--i)"></i>I</span><span><i style="background:var(--r)"></i>R</span><span><i style="background:var(--unc)"></i>can't tell (MIC given as ≤ or > a value)</span>`;
  drawTimeMachine(tm[best]);
}

function drawTimeMachine(t) {
  const W = 640, left = 92, right = 150, top = 6, rowH = 22, gap = 2;
  const H = top + t.by_edition.length * rowH + 8;
  const scale = (W - left - right) / Math.max(1, t.n);
  let s = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(`S, I and R counts for ${t.drug} under each EUCAST edition`)}">`;
  let prev = null;
  t.by_edition.forEach((e, i) => {
    const y = top + i * rowH;
    const tip = `EUCAST ${e.version} (${year(e.valid_from)}): S ≤ ${e.s_le}, R > ${e.r_gt}. S ${e.S}, I ${e.I}, R ${e.R}${e.uncertain ? `, can't tell ${e.uncertain}` : ""}`;
    s += `<g class="tm-row" data-tip="${esc(tip)}"><rect class="tm-hit" x="0" y="${y}" width="${W}" height="${rowH}" fill="transparent"/>`;
    s += `<text x="${left - 8}" y="${y + rowH / 2 + 4}" text-anchor="end" font-size="11" fill="var(--ink)">${esc(e.version)} (${year(e.valid_from)})</text>`;
    let x = left;
    for (const [k, color] of [["S", "--s"], ["I", "--i"], ["R", "--r"], ["uncertain", "--unc"]]) {
      const w = e[k] * scale;
      if (w > 0) s += `<rect x="${x}" y="${y + 3}" width="${Math.max(0, w - gap)}" height="${rowH - 6}" rx="2" fill="var(${color})"/>`;
      x += w;
    }
    const changed = !prev || prev.s_le !== e.s_le || prev.r_gt !== e.r_gt;
    if (changed) s += `<text x="${W - right + 10}" y="${y + rowH / 2 + 4}" font-size="11" fill="var(--ink-2)" font-weight="${prev ? 700 : 400}">${prev ? "new: " : ""}S ≤ ${e.s_le}, R > ${e.r_gt}</text>`;
    s += "</g>";
    prev = e;
  });
  $("#tm-chart").innerHTML = s + "</svg>";
  const changes = t.by_edition.filter((e, i) => i && (e.s_le !== t.by_edition[i - 1].s_le || e.r_gt !== t.by_edition[i - 1].r_gt));
  $("#tm-note").textContent = changes.length
    ? `EUCAST changed this breakpoint ${changes.length} time${changes.length === 1 ? "" : "s"} (${changes.map((e) => `${e.version}, ${year(e.valid_from)}`).join("; ")}). Between the first and the newest edition, ${fmt(t.moved)} of these ${fmt(t.n)} results change letter.`
    : `EUCAST has not changed this breakpoint since ${t.by_edition[0].version}.`;
}

// ---------------------------------------------------------------------------
// Impact: antibiogram, breakpoint simulator, harmonized labels.
const pctCI = (x) => (x.pct == null ? "–" : `<b>${pct(x.pct)}</b> <span class="ci">${pct(x.ci[0])} to ${pct(x.ci[1])}</span>`);

function abgDots(r) {
  // One row of a dot plot: 0–100% S, each version with its 95% interval.
  const W = 150, H = 30, pad = 6;
  const x = (p) => pad + p * (W - 2 * pad);
  const marks = [["submitted", "hollow"], ["rederived", "filled"], ["flags_dropped", "diamond"]];
  let s = `<svg class="abg-dot" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" aria-hidden="true">`;
  s += `<line x1="${pad}" x2="${W - pad}" y1="${H / 2}" y2="${H / 2}" stroke="var(--line)" stroke-width="1"/>`;
  for (const t of [0, 0.5, 1]) s += `<line x1="${x(t)}" x2="${x(t)}" y1="${H / 2 - 4}" y2="${H / 2 + 4}" stroke="var(--axis)"/>`;
  marks.forEach(([k, kind], i) => {
    const v = r[k];
    if (v.pct == null) return;
    const y = H / 2 + (i - 1) * 7;
    s += `<line x1="${x(v.ci[0])}" x2="${x(v.ci[1])}" y1="${y}" y2="${y}" stroke="${kind === "diamond" ? "var(--agar)" : "var(--ink)"}" stroke-width="1.5" opacity=".6"/>`;
    if (kind === "diamond") s += `<rect x="${x(v.pct) - 4}" y="${y - 4}" width="8" height="8" transform="rotate(45 ${x(v.pct)} ${y})" fill="var(--agar)"/>`;
    else s += `<circle cx="${x(v.pct)}" cy="${y}" r="4.5" fill="${kind === "filled" ? "var(--ink)" : "#fff"}" stroke="var(--ink)" stroke-width="2"/>`;
  });
  return s + "</svg>";
}

function renderAntibiogram() {
  const rows = data.impact.antibiogram;
  $("#abg-panel").hidden = false;
  $("#abg-legend").innerHTML = `<span><svg width="12" height="12"><circle cx="6" cy="6" r="4.5" fill="#fff" stroke="var(--ink)" stroke-width="2"/></svg>as submitted</span>
    <span><svg width="12" height="12"><circle cx="6" cy="6" r="4.5" fill="var(--ink)"/></svg>MIC re-read under newest EUCAST</span>
    <span><svg width="12" height="12"><rect x="2" y="2" width="8" height="8" transform="rotate(45 6 6)" fill="var(--agar)"/></svg>flagged results left out</span>
    <span>lines: 95% intervals</span>`;
  if (!rows.length) {
    $("#abg-table").innerHTML = `<p class="panel-sub" style="padding:12px">No drug in this file has ${data.impact.min_isolates} or more isolates that the EUCAST rules can read.</p>`;
    return;
  }
  $("#abg-table").innerHTML = `<table><thead><tr><th>Drug</th><th>Percent S (0–100%)</th><th class="num">Isolates</th><th>As submitted</th><th>MIC re-read</th><th>Flags left out</th><th class="num">Letters changed</th></tr></thead><tbody>${
    rows.map((r) => {
      const d = r.delta == null ? "" : `${r.delta > 0 ? "+" : ""}${(100 * r.delta).toFixed(0)} pts`;
      return `<tr><td>${esc(r.drug)}, <i>${esc(r.organism)}</i><br><span class="ci">re-read under ${esc(r.standard || "EUCAST")} ${esc(r.edition)}</span></td>
        <td>${abgDots(r)}</td><td class="num">${fmt(r.submitted.n)}</td><td>${pctCI(r.submitted)}</td>
        <td>${pctCI(r.rederived)} <span class="delta">${esc(d)}</span></td><td>${pctCI(r.flags_dropped)}</td>
        <td class="num">${fmt(r.changed)}</td></tr>`;
    }).join("")}</tbody></table>`;
}

const simCat = (m, sK, rK) => (m.hi <= sK ? "S" : m.lo > rK ? "R" : m.lo > sK && m.hi <= rK ? "I" : "uncertain");
let simPair = null;

function renderSimulator() {
  const sims = data.impact.simulator;
  $("#sim-panel").hidden = !sims.length;
  if (!sims.length) return;
  const sel = $("#sim-select");
  // Open on the drug where an older edition changes the most letters.
  const flips = (t, e) => {
    const n = t.editions.at(-1);
    return t.mics.reduce((acc, m) => {
      const a = simCat(m, log2(n.s_le), log2(n.r_gt)), b = simCat(m, log2(e.s_le), log2(e.r_gt));
      return acc + (a !== b && a !== "uncertain" && b !== "uncertain" ? m.n : 0);
    }, 0);
  };
  let best = 0, bestScore = -1;
  sims.forEach((t, i) => {
    const score = Math.max(0, ...t.editions.map((e) => flips(t, e)));
    if (score > bestScore) { best = i; bestScore = score; }
  });
  sel.innerHTML = sims.map((t, i) => `<option value="${i}" ${i === best ? "selected" : ""}>${esc(t.drug)}, ${esc(t.organism)} (${fmt(t.n)} isolates)</option>`).join("");
  sel.onchange = () => setSimPair(sims[+sel.value]);
  setSimPair(sims[best]);
}

function startEdition(t) {
  // The latest edition whose cutoffs differ from the newest, so the first view shows a change.
  const n = t.editions.at(-1);
  for (let i = t.editions.length - 2; i >= 0; i--) {
    const e = t.editions[i];
    if (e.s_le !== n.s_le || e.r_gt !== n.r_gt) return i;
  }
  return t.editions.length - 1;
}

function setSimPair(t) {
  simPair = t;
  const eds = t.editions;
  const ed = $("#sim-edition");
  const start = startEdition(t);
  ed.innerHTML = eds.map((e, i) => `<option value="${i}" ${i === start ? "selected" : ""}>EUCAST ${esc(e.version)} (${year(e.valid_from)})</option>`).join("");
  const ks = eds.flatMap((e) => [log2(e.s_le), log2(e.r_gt)]).concat(t.mics.flatMap((m) => [m.lo, m.hi]).filter((k) => Math.abs(k) < 90));
  const lo = Math.max(-9, Math.min(...ks) - 2), hi = Math.min(9, Math.max(...ks) + 2);
  for (const id of ["#sim-s", "#sim-r"]) { $(id).min = lo; $(id).max = hi; }
  const fromEdition = () => {
    const e = eds[+ed.value];
    $("#sim-s").value = log2(e.s_le); $("#sim-r").value = log2(e.r_gt);
    drawSim();
  };
  ed.onchange = fromEdition;
  $("#sim-s").oninput = () => { if (+$("#sim-r").value < +$("#sim-s").value) $("#sim-r").value = $("#sim-s").value; drawSim(); };
  $("#sim-r").oninput = () => { if (+$("#sim-s").value > +$("#sim-r").value) $("#sim-s").value = $("#sim-r").value; drawSim(); };
  fromEdition();
}

function drawSim() {
  const t = simPair;
  const newest = t.editions.at(-1);
  const sK = +$("#sim-s").value, rK = +$("#sim-r").value;
  $("#sim-s-val").textContent = stepLabel(sK);
  $("#sim-r-val").textContent = stepLabel(rK);
  const tally = (s, r) => {
    const out = { S: 0, I: 0, R: 0, uncertain: 0 };
    for (const m of t.mics) out[simCat(m, s, r)] += m.n;
    return out;
  };
  const base = tally(log2(newest.s_le), log2(newest.r_gt));
  const mine = tally(sK, rK);
  let changed = 0;
  for (const m of t.mics) {
    const a = simCat(m, log2(newest.s_le), log2(newest.r_gt)), b = simCat(m, sK, rK);
    if (a !== b && a !== "uncertain" && b !== "uncertain") changed += m.n;
  }
  const W = 660, left = 196, right = 16, rowH = 34;
  const scale = (W - left - right) / Math.max(1, t.n);
  const bar = (y, c, label) => {
    let s = `<text x="${left - 10}" y="${y + rowH / 2 + 4}" text-anchor="end" font-size="12" fill="var(--ink)">${esc(label)}</text>`;
    let x = left;
    for (const [k, color] of [["S", "--s"], ["I", "--i"], ["R", "--r"], ["uncertain", "--unc"]]) {
      const w = c[k] * scale;
      if (w > 0) {
        s += `<rect x="${x}" y="${y + 4}" width="${Math.max(0, w - 2)}" height="${rowH - 8}" rx="3" fill="var(${color})" data-tip="${esc(`${k === "uncertain" ? "can't tell" : k}: ${fmt(c[k])}`)}"/>`;
        if (w > 34) s += `<text x="${x + w / 2 - 1}" y="${y + rowH / 2 + 4}" text-anchor="middle" font-size="12" font-weight="700" fill="${k === "uncertain" ? "var(--ink)" : "#fff"}">${fmt(c[k])}</text>`;
      }
      x += w;
    }
    return s;
  };
  $("#sim-chart").innerHTML = `<svg viewBox="0 0 ${W} ${rowH * 2 + 8}" role="img" aria-label="S, I and R counts under the newest EUCAST cutoffs and under the chosen cutoffs">
    ${bar(0, base, `EUCAST ${newest.version}: S ≤ ${newest.s_le}, R > ${newest.r_gt}`)}
    ${bar(rowH + 6, mine, `Yours: S ≤ ${stepLabel(sK)}, R > ${stepLabel(rK)}`)}</svg>`;
  const readable = (c) => c.S + c.I + c.R;
  const pS = (c) => (readable(c) ? c.S / readable(c) : null);
  const a = pS(base), b = pS(mine);
  $("#sim-note").textContent = `${fmt(changed)} of ${fmt(t.n)} isolates change letter. Percent S goes from ${a == null ? "–" : pct(a)} to ${b == null ? "–" : pct(b)}.${mine.uncertain ? ` ${fmt(mine.uncertain)} can't be read to one letter, because the MIC was reported as ≤ or > a value that spans a cutoff.` : ""}`;
}

function renderHarmonize() {
  const vs = data.impact.versions;
  $("#harm-edition").innerHTML = vs.map((v, i) => `<option value="${esc(v.version)}" ${i === vs.length - 1 ? "selected" : ""}>EUCAST ${esc(v.version)} (${year(v.valid_from)})</option>`).join("");
  $("#harm-note").textContent = "";
}

async function runHarmonize() {
  const btn = $("#harm-run");
  btn.disabled = true;
  try {
    const res = JSON.parse((await call({ type: "harmonize", version: $("#harm-edition").value, others: $("#harm-others").checked })).json);
    await downloadFile(res.name);
    const blank = res["left blank"] || 0;
    $("#harm-note").textContent = `${fmt(res.relabeled || 0)} results relabeled under EUCAST ${$("#harm-edition").value}, ${fmt(res.changed || 0)} of them with a new letter.${blank ? ` ${fmt(blank)} left blank, with the reason in the note column.` : ""}`;
  } catch (err) {
    $("#harm-note").textContent = `Couldn't make the file: ${err.message}`;
  } finally {
    btn.disabled = false;
  }
}

// ---------------------------------------------------------------------------
// Downloads.
const DOWNLOAD_ORDER = ["adjudication_report.html", "labels_checked.csv", "flags.csv", "ai_flags.csv", "report.html", "bioproject_summary.csv", "run_record.json", "records.csv", "records.import_summary.json"];
function renderDownloads() {
  const names = DOWNLOAD_ORDER.filter((n) => data.downloads.includes(n));
  $("#downloads").innerHTML = names.map((n) => `<button type="button" class="btn" data-name="${esc(n)}">${esc(n)}</button>`).join("");
  $("#downloads").querySelectorAll("button").forEach((b) => b.addEventListener("click", () => downloadFile(b.dataset.name)));
}

async function openReport() {
  // Open the tab first, while the click still counts as the person's action.
  const tab = window.open("", "_blank");
  const res = await call({ type: "file", name: "adjudication_report.html" });
  const url = URL.createObjectURL(new Blob([res.data], { type: "text/html" }));
  if (tab) tab.location = url;
  else downloadFile("adjudication_report.html");
  setTimeout(() => URL.revokeObjectURL(url), 60000);
}

async function downloadFile(name) {
  const res = await call({ type: "file", name });
  const type = name.endsWith(".html") ? "text/html" : name.endsWith(".json") ? "application/json" : "text/csv";
  const url = URL.createObjectURL(new Blob([res.data], { type }));
  const a = document.createElement("a");
  a.href = url; a.download = name;
  document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}

// ---------------------------------------------------------------------------
// Fetch antibiograms live from NCBI (E-utilities allows browser requests).
// 39 BioSamples from one public BioProject with no flags, for trying it out.
const SAMPLE_ACCESSIONS = "SAMN46544977 SAMN46544979 SAMN46544980 SAMN46544982 SAMN46544983 SAMN46544984 SAMN46544985 SAMN46544987 SAMN46544988 SAMN46544991 SAMN46558231 SAMN46558233 SAMN46558234 SAMN46558236 SAMN46558237 SAMN46558240 SAMN46558873 SAMN46558874 SAMN46558875 SAMN46558876 SAMN46558877 SAMN46558878 SAMN46558879 SAMN46558884 SAMN46558885 SAMN46558887 SAMN46558888 SAMN46558889 SAMN46558890 SAMN46558892 SAMN46558893 SAMN46558894 SAMN46558895 SAMN46558896 SAMN46558897 SAMN46558898 SAMN46558899 SAMN46558900 SAMN46558901";
const EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/";
const NCBI_COLUMNS = ["BioSample", "BioProject", "Organism", "Antibiotic", "Resistance phenotype",
  "Measurement sign", "Measurement", "Measurement units", "Laboratory typing method", "Testing standard"];
const MAX_ACCESSIONS = 1000;
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

async function eutils(tool, params) {
  // POST keeps long ID lists out of the URL. Spaced to stay under NCBI's 3 requests a second.
  const res = await fetch(EUTILS + tool, { method: "POST", body: new URLSearchParams({ ...params, tool: "label_audit_demo" }) });
  await sleep(380);
  if (!res.ok) throw new Error(`NCBI answered ${res.status} to ${tool}`);
  return res;
}

function speciesOf(name) {
  // NCBI organism names can carry a strain ("Klebsiella pneumoniae MGH 59"); the table is per species.
  for (const sp of ["Escherichia coli", "Klebsiella pneumoniae"]) if (name.startsWith(sp)) return sp;
  return name;
}

function bioprojectOf(bs) {
  const link = [...bs.querySelectorAll("Link")].find((k) => k.getAttribute("target") === "bioproject");
  if (!link) return "";
  const label = link.getAttribute("label") || "";
  return label.startsWith("PRJ") ? label : `PRJNA${link.textContent.trim()}`;
}

async function fetchNCBI() {
  if (busy) return;
  const accs = [...new Set(($("#accessions").value.match(/SAM[NED][A-Z]?\d+/gi) || []).map((a) => a.toUpperCase()))];
  if (!accs.length) return setStatus("Paste at least one BioSample accession, such as SAMN46544977.", "error");
  if (accs.length > MAX_ACCESSIONS) return setStatus(`That is ${fmt(accs.length)} accessions. Paste ${fmt(MAX_ACCESSIONS)} or fewer.`, "error");
  const buttons = document.querySelectorAll("#fetch-ncbi, #run-example, #run-example-2, #choose-file, #choose-file-2");
  buttons.forEach((b) => (b.disabled = true));
  busy = true;
  try {
    const ids = [];
    for (let i = 0; i < accs.length; i += 100) {
      setStatus(`Looking up ${fmt(accs.length)} BioSamples at NCBI…`, "busy");
      const chunk = accs.slice(i, i + 100);
      const res = await eutils("esearch.fcgi", { db: "biosample", term: chunk.map((a) => `${a}[Accession]`).join(" OR "), retmax: String(chunk.length), retmode: "json" });
      ids.push(...(await res.json()).esearchresult.idlist);
    }
    if (!ids.length) throw new Error("NCBI found none of those accessions");
    const lines = [NCBI_COLUMNS.join("\t")];
    let withTable = 0;
    for (let i = 0; i < ids.length; i += 200) {
      setStatus(`Downloading antibiograms from NCBI (${fmt(Math.min(i + 200, ids.length))} of ${fmt(ids.length)})…`, "busy");
      const res = await eutils("efetch.fcgi", { db: "biosample", id: ids.slice(i, i + 200).join(",") });
      const doc = new DOMParser().parseFromString(await res.text(), "text/xml");
      for (const bs of doc.querySelectorAll("BioSample")) {
        const tables = [...bs.querySelectorAll("Table")].filter((t) => (t.getAttribute("class") || "").startsWith("Antibiogram"));
        if (tables.length) withTable++;
        const base = [bs.getAttribute("accession") || "", bioprojectOf(bs), speciesOf(bs.querySelector("Organism")?.getAttribute("taxonomy_name") || "")];
        for (const t of tables) {
          const head = [...t.querySelector("Header").children].map((c) => c.textContent.trim());
          for (const row of t.querySelector("Body")?.children || []) {
            const cells = Object.fromEntries([...row.children].map((c, k) => [head[k], c.textContent.trim()]));
            lines.push(base.concat(NCBI_COLUMNS.slice(3).map((h) => cells[h] || "")).map((v) => v.replace(/[\t\r\n]+/g, " ")).join("\t"));
          }
        }
      }
    }
    if (lines.length === 1) throw new Error("none of those BioSamples has an antibiogram table");
    setStatus(`Got ${fmt(lines.length - 1)} results from ${fmt(withTable)} BioSamples. Checking…`, "busy");
    busy = false;
    await runFile("ncbi_biosamples.tsv", new TextEncoder().encode(lines.join("\n") + "\n").buffer, false);
  } catch (err) {
    busy = false;
    setStatus(`Couldn't fetch from NCBI: ${err.message}. Try again in a minute, or download the data and drop the file above.`, "error");
  } finally {
    buttons.forEach((b) => (b.disabled = false));
  }
}

// ---------------------------------------------------------------------------
// Self-test: plant known errors and count what the checks catch.
const PLANTED = {
  typo: { name: "Wrong letter on one result", desc: "a random other letter on a result with an exact MIC" },
  old_table: { name: "Letter from an older table", desc: "the letter an older EUCAST edition gives that MIC" },
  swapped_lab: { name: "One lab's S and R reversed", desc: "every S and R for one randomly chosen lab and drug with at least 20 results" },
};
let stressSeed = 1;

async function runStress() {
  const btn = $("#run-stress");
  btn.disabled = true;
  $("#stress-out").innerHTML = `<p class="status busy">Planting errors and rerunning every check…</p>`;
  try {
    const rate = +$("#stress-rate").value;
    const d = JSON.parse((await call({ type: "stress", rate, seed: stressSeed++ })).json);
    if (!d.n_base) {
      $("#stress-out").innerHTML = `<p class="panel-sub">This file has no clean, checkable results to plant errors in.</p>`;
      return;
    }
    const ci = (c) => (c[0] == null ? "" : `<span class="ci">${pct(c[0])} to ${pct(c[1])}</span>`);
    const rows = d.rows.map((r) => {
      const share = r.planted ? r.caught / r.planted : null;
      const by = Object.entries(r.checks).sort((a, b) => b[1] - a[1]).map(([c]) => CHECKS[c].name).join(", ");
      return `<tr><td class="wrap"><b>${PLANTED[r.kind].name}</b><br><span class="ci">${PLANTED[r.kind].desc}</span></td>
        <td class="num">${fmt(r.planted)}</td><td class="num">${fmt(r.caught)}</td>
        <td>${share == null ? "none planted" : `<b>${pct(share)}</b> ${ci(r.ci)}`}</td>
        <td>${share == null ? "" : `<b>${pct(r.ai_caught / r.planted)}</b> ${ci(r.ai_ci)}`}</td><td class="wrap">${esc(by)}</td></tr>`;
    }).join("");
    const lab = d.swapped_lab ? ` The reversed lab was picked at random (${esc(d.swapped_lab.drug)}, ${fmt(d.swapped_lab.n)} results) and isn't named, because its real letters were fine.` : " No lab and drug had 20 clean S and R results, so no lab was reversed.";
    $("#stress-out").innerHTML = `<div class="table-wrap"><table>
      <thead><tr><th>Planted error</th><th class="num">Planted</th><th class="num">Caught by rules</th><th>Rules: share caught (95% CI)</th><th>AI: share caught (95% CI)</th><th>Rules that caught it</th></tr></thead>
      <tbody>${rows}</tbody></table></div>
      <p class="panel-sub" style="margin-top:12px">Clean results wrongly flagged: rules <b>${fmt(d.false_flags)} of ${fmt(d.n_clean)}</b> ${ci(d.false_ci)}, AI <b>${fmt(d.ai_false_flags)} of ${fmt(d.n_clean)}</b> ${ci(d.ai_false_ci)}. Errors were planted among ${fmt(d.n_base)} clean results.${lab} The rules catch every planted error by design; the AI never sees a breakpoint table, so its misses show where learning from data alone falls short. Run it again for a new random draw.</p>`;
  } catch (err) {
    $("#stress-out").innerHTML = `<p class="status error">The self-test failed: ${esc(err.message)}</p>`;
  } finally {
    btn.disabled = false;
  }
}

// ---------------------------------------------------------------------------
// Tooltip for chart marks.
function initTips() {
  const tip = $("#tip");
  document.addEventListener("mousemove", (e) => {
    const t = e.target.closest("[data-tip]");
    if (!t) { tip.hidden = true; return; }
    tip.textContent = t.dataset.tip;
    tip.hidden = false;
    const x = Math.min(e.clientX + 14, innerWidth - tip.offsetWidth - 8);
    tip.style.left = `${x}px`;
    tip.style.top = `${e.clientY + 16}px`;
  });
}

// ---------------------------------------------------------------------------
function initHow() {
  $("#check-list").innerHTML = CODES.map((c) =>
    `<div class="${tagClass(c)}"><dt>${esc(CHECKS[c].name)}</dt><dd>${esc(CHECKS[c].desc)}</dd></div>`).join("");
}

function initInputs() {
  const input = $("#file-input");
  const choose = () => input.click();
  $("#choose-file").addEventListener("click", choose);
  $("#choose-file-2").addEventListener("click", choose);
  input.addEventListener("change", () => { runUpload(input.files[0]); input.value = ""; });
  $("#run-example").addEventListener("click", runExample);
  $("#run-example-2").addEventListener("click", runExample);
  const drop = $("#drop");
  ["dragenter", "dragover"].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.add("over"); }));
  ["dragleave", "drop"].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.remove("over"); }));
  drop.addEventListener("drop", (e) => runUpload(e.dataTransfer.files[0]));
  $("#fetch-ncbi").addEventListener("click", fetchNCBI);
  $("#fill-sample").addEventListener("click", () => { $("#accessions").value = SAMPLE_ACCESSIONS; $("#accessions").focus(); });
  $("#run-stress").addEventListener("click", runStress);
  $("#harm-run").addEventListener("click", runHarmonize);
  $("#choose-geno").addEventListener("click", () => $("#geno-input").click());
  $("#choose-table").addEventListener("click", () => $("#table-input").click());
  $("#table-input").addEventListener("change", () => { addTable($("#table-input").files[0]); $("#table-input").value = ""; });
  $("#table-template").addEventListener("click", downloadTemplate);
  $("#open-report").addEventListener("click", openReport);
  $("#geno-input").addEventListener("change", () => { addGenotypes($("#geno-input").files[0]); $("#geno-input").value = ""; });
  $("#detail-close").addEventListener("click", closeDetail);
  $("#copy-snippet").addEventListener("click", async () => {
    const btn = $("#copy-snippet");
    try {
      await navigator.clipboard.writeText($("#ci-snippet").textContent);
      btn.textContent = "Copied";
    } catch {
      btn.textContent = "Select the text to copy";
    }
    setTimeout(() => { btn.textContent = "Copy the workflow"; }, 2000);
  });
  document.addEventListener("keydown", (e) => { if (e.key === "Escape" && !$("#detail").hidden) closeDetail(); });
  fetch("version.json").then((r) => (r.ok ? r.json() : null)).then((v) => { if (v) $("#version").textContent = v.version; }).catch(() => {});
}

initStrip();
initHow();
initInputs();
initTips();
