"use strict";
const $ = id => document.getElementById(id);
const records = JSON.parse($("purify-data").textContent || "[]");
const cfg = JSON.parse($("purify-config").textContent || "{}");

const AUDIT_COLS = [
  "event_sample_count", "umi_match_mode", "total_umi_count", "shared_umi_count",
  "exclusive_umi_count", "shared_umi_pct", "umi_role", "sharing_peer_count",
  "top_sharing_peer", "top_sharing_peer_umis", "shared_with_top_peer",
  "purify_status", "shared_umis_preview"
];

const VIEWS = {
  all: "全部 MAIN",
  pass: "再筛选保留 (PASS)",
  filtered: "疑似污染剔除 (FILTERED)",
  shared_only: "存在 UMI 共享",
  multi_sample: "多样本同断点"
};

const ROLE_LABELS = {
  unique_event: ["单样本独有", "unique"],
  multi_no_share: ["多样本无共享", "clean"],
  dominant_donor: ["疑似主供体", "donor"],
  shared_recipient: ["疑似污染受体", "recipient"],
  shared_tied: ["主次并列", "tied"]
};

const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({
  "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"
}[c]));
const fmt = n => (n == null || n === "") ? "—" : Number(n).toLocaleString("en-US");
const norm = s => String(s ?? "").toLowerCase().replace(/[,，]/g, "");

let maxSharedPct = Number(cfg.default_max_shared_pct ?? 20);
let matchMode = cfg.default_match_mode === "tube_umi" ? "tube_umi" : "umi_only";
let requireMinExcl = Number(cfg.min_exclusive_umi ?? 0) >= 2;
let currentView = "all";
let currentPage = 0;
let openIdx = -1;
let shown = [];
let tabButtons = [];

$("pct-slider").value = String(maxSharedPct);
$("pct-input").value = String(maxSharedPct);
$("match-mode").value = matchMode;
$("min-excl-check").checked = requireMinExcl;

for (const r of records) {
  const peerNames = new Set();
  for (const m of ["umi_only", "tube_umi"]) {
    for (const p of r.modes[m].peers) peerNames.add(p.sample);
  }
  r.search = norm([
    r.sample, ...r.genes, r.hpv, r.hpv_ref,
    r.hpv + ":" + r.hpv_pos, r.chrom + ":" + r.human_pos,
    ...peerNames
  ].join(" "));
}

function getMetrics(r) {
  return r.modes[matchMode];
}

function isPass(m) {
  if (m.shared_pct > maxSharedPct) return false;
  if (requireMinExcl && m.shared_umi > 0 && m.exclusive_umi < 2) return false;
  return true;
}

function inView(r, key) {
  const m = getMetrics(r);
  if (key === "all") return true;
  if (key === "pass") return isPass(m);
  if (key === "filtered") return !isPass(m);
  if (key === "shared_only") return m.shared_umi > 0;
  if (key === "multi_sample") return m.event_sample_count >= 2;
  return true;
}

function renderPresets() {
  const presets = cfg.preset_thresholds || [0, 5, 10, 20, 50, 100];
  $("presets").replaceChildren();
  for (const val of presets) {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.textContent = val === 0 ? "0% (零共享)" : val === 100 ? "100% (全保留)" : `${val}%`;
    if (Math.abs(maxSharedPct - val) < 1e-9) btn.className = "active";
    btn.onclick = () => setThreshold(val);
    $("presets").append(btn);
  }
}

function setThreshold(val) {
  const num = Math.max(0, Math.min(100, Number(val)));
  if (Number.isNaN(num)) return;
  maxSharedPct = num;
  $("pct-slider").value = String(Math.round(num));
  $("pct-input").value = String(num);
  refreshSummaryAndTable(false);
}

function refreshSummaryAndTable(resetFilters) {
  renderPresets();
  const exclText = requireMinExcl ? " 且（若有共享则独有 UMI ≥ 2）" : "";
  $("rule-text").textContent = `保留条件：共享 UMI 比例 ≤ ${maxSharedPct}%${exclText}（超过则判定为疑似污染并剔除）`;
  $("mode-note").textContent = matchMode === "umi_only"
    ? "当前口径：按 UMI 序列匹配（同一 UMI 在同断点不同样本间出现，即使分别来自 A/B 不同管也计入共享）。"
    : "当前口径：严格同管匹配（要求同一断点的不同样本在同一 A/B 管编号下出现相同 UMI 才计入共享）。";

  const total = records.length;
  const passCount = records.filter(r => inView(r, "pass")).length;
  const filtCount = total - passCount;
  const sharedCount = records.filter(r => inView(r, "shared_only")).length;
  const multiCount = records.filter(r => inView(r, "multi_sample")).length;
  const retention = total ? ((100 * passCount) / total).toFixed(1) : "0.0";

  $("cards").innerHTML = [
    `<div class="card"><div>全部 MAIN 候选</div><strong>${fmt(total)}</strong><small>来自 Target.MAIN.tsv</small></div>`,
    `<div class="card emphasized"><div>再筛选保留 (PASS)</div><strong>${fmt(passCount)}</strong><small>保留率 ${retention}%（≤ ${maxSharedPct}%）</small></div>`,
    `<div class="card alerted"><div>疑似污染剔除 (FILTERED)</div><strong>${fmt(filtCount)}</strong><small>共享 UMI &gt; ${maxSharedPct}%${requireMinExcl ? " 或独有 &lt; 2" : ""}</small></div>`,
    `<div class="card"><div>多样本同断点 / 共享 UMI</div><strong>${fmt(multiCount)} / ${fmt(sharedCount)}</strong><small>同断点多样本数 / 有 UMI 共享数</small></div>`
  ].join("");

  $("view").replaceChildren();
  $("tabs").replaceChildren();
  tabButtons = [];
  for (const [key, label] of Object.entries(VIEWS)) {
    const cnt = records.filter(r => inView(r, key)).length;
    $("view").add(new Option(`${label} · ${fmt(cnt)}`, key));
    const btn = document.createElement("button");
    btn.type = "button";
    btn.textContent = `${label} · ${fmt(cnt)}`;
    btn.setAttribute("aria-pressed", String(key === currentView));
    btn.onclick = () => {
      currentView = key;
      $("view").value = key;
      updateTabStates();
      populateSamples();
      updateTable();
      $("records").scrollIntoView({ block: "start" });
    };
    $("tabs").append(btn);
    tabButtons.push([key, btn]);
  }
  $("view").value = currentView;
  $("download-purified").disabled = passCount === 0;

  if (resetFilters) {
    $("query").value = "";
    $("role").value = "";
    $("sort").value = "shared_pct";
  }
  populateSamples();
  updateTable();
}

function updateTabStates() {
  for (const [key, btn] of tabButtons) {
    btn.setAttribute("aria-pressed", String(key === currentView));
  }
}

function populateSamples() {
  const prev = $("sample").value;
  const samples = [...new Set(records.filter(r => inView(r, currentView)).map(r => r.sample))]
    .sort((a, b) => a.localeCompare(b, "zh", { numeric: true }));
  $("sample").replaceChildren(new Option("全部样本", ""), ...samples.map(s => new Option(s, s)));
  if (samples.includes(prev)) $("sample").value = prev;
}

function sortKeyVal(r, mode) {
  const m = getMetrics(r);
  if (mode === "shared_pct") return m.shared_pct;
  if (mode === "shared_umi") return m.shared_umi;
  if (mode === "cohort_size") return m.event_sample_count;
  if (mode === "total_umi") return m.total_umi;
  return 0;
}

function updateTable() {
  const sampleFilter = $("sample").value;
  const roleFilter = $("role").value;
  const sortMode = $("sort").value;
  const terms = norm($("query").value).trim().split(/\s+/).filter(Boolean);

  shown = records.filter(r => {
    if (!inView(r, currentView)) return false;
    const m = getMetrics(r);
    if (sampleFilter && r.sample !== sampleFilter) return false;
    if (roleFilter && m.role !== roleFilter) return false;
    if (terms.length && !terms.every(t => r.search.includes(t))) return false;
    return true;
  });

  shown.sort((a, b) => {
    if (sortMode === "sample") {
      return a.sample.localeCompare(b.sample, "zh", { numeric: true }) || getMetrics(b).shared_pct - getMetrics(a).shared_pct;
    }
    return sortKeyVal(b, sortMode) - sortKeyVal(a, sortMode)
      || getMetrics(b).shared_pct - getMetrics(a).shared_pct
      || getMetrics(b).shared_umi - getMetrics(a).shared_umi
      || a.sample.localeCompare(b.sample, "zh", { numeric: true });
  });

  currentPage = 0;
  openIdx = -1;
  drawTable();
}

function roleBadge(role) {
  const [label, cls] = ROLE_LABELS[role] || [role, "unique"];
  return `<span class="pill ${cls}">${esc(label)}</span>`;
}

function detailPanel(r) {
  const m = getMetrics(r);
  const cohortRows = m.cohort.map(c => {
    const keep = isPass(c);
    const selfCls = c.sample === r.sample ? " class='self-row'" : "";
    return `<tr${selfCls}>`
      + `<td>${esc(c.sample)}${c.sample === r.sample ? " (当前)" : ""}</td>`
      + `<td>${esc(c.source_class)}</td>`
      + `<td class="num">${fmt(c.fragments)}</td>`
      + `<td class="num">${fmt(c.total_umi)}</td>`
      + `<td class="num">${fmt(c.shared_umi)}</td>`
      + `<td class="num">${fmt(c.exclusive_umi)}</td>`
      + `<td class="num">${c.shared_pct.toFixed(1)}%</td>`
      + `<td>${roleBadge(c.role)}</td>`
      + `<td><span class="pill ${keep ? "pass" : "filtered"}">${keep ? "PASS" : "FILTERED"}</span></td>`
      + `</tr>`;
  }).join("");

  const peerList = m.peers.length
    ? m.peers.map(p => `<p><strong>${esc(p.sample)}</strong>：共享 <strong>${fmt(p.shared)}</strong> 个 UMI（对端总 UMI ${fmt(p.peer_total_umi)}，片段 ${fmt(p.peer_fragments)}）<br><span class="dna">${esc(p.shared_preview.join(", "))}${p.shared > p.shared_preview.length ? " …" : ""}</span></p>`).join("")
    : "<p>未发现与其他同断点样本共享的 UMI。</p>";

  const seqInfo = [
    `<p>来源分类：<strong>${esc(r.source_class)}</strong> · 提取方式：<code>${esc(r.umi_source_method || "—")}</code></p>`,
    r.v5_fragments != null || r.v5_reads != null ? `<p>常规 v5：reads ${fmt(r.v5_reads)} · 片段 ${fmt(r.v5_fragments)} · 校正 UMI ${fmt(r.v5_umi)} · <code>${esc(r.v5_event_ids || "—")}</code></p>` : "",
    r.primer_fragments != null ? `<p>226 专项：片段 ${fmt(r.primer_fragments)} · 校正 UMI ${fmt(r.primer_umi)} · <code>${esc(r.primer_event_ids || "—")}</code></p>` : "",
    r.v5_preview ? `<p>v5 断点序列：<span class="dna">${esc(r.v5_preview)}</span></p>` : "",
    r.primer_previews.length ? `<p>226 断点序列：<span class="dna">${esc(r.primer_previews.join(" ; "))}</span></p>` : ""
  ].filter(Boolean).join("");

  return `<tr class="expand"><td colspan="11">`
    + `<div class="detail-grid">`
    + `<div class="detail-card"><h3>同断点全部 MAIN 样本对照 (${m.event_sample_count} 个样本)</h3>`
    + `<table class="cohort-table"><thead><tr><th>样本</th><th>来源</th><th>片段</th><th>总 UMI</th><th>共享</th><th>独有</th><th>共享%</th><th>角色</th><th>状态</th></tr></thead><tbody>${cohortRows}</tbody></table>`
    + `</div>`
    + `<div class="detail-card"><h3>跨样本共享 UMI 对端明细</h3>${peerList}</div>`
    + `<div class="detail-card"><h3>原始证据与断点序列</h3>${seqInfo}</div>`
    + `</div></td></tr>`;
}

function drawTable() {
  const size = 25;
  const start = currentPage * size;
  $("status").textContent = `${VIEWS[currentView]} · ${fmt(shown.length)} 条符合条件（阈值 ≤ ${maxSharedPct}%）`;

  $("rows").innerHTML = shown.slice(start, start + size).map((r, i) => {
    const pos = start + i;
    const m = getMetrics(r);
    const keep = isPass(m);
    const barCls = m.shared_pct > maxSharedPct ? "high" : m.shared_umi > 0 ? "warn" : "";
    const peerSummary = m.top_sharing_peer
      ? `${esc(m.top_sharing_peer)} (${fmt(m.shared_with_top_peer)}/${fmt(m.top_sharing_peer_umis)}) `
      : "";

    return `<tr>`
      + `<td><button type="button" class="event-toggle" data-pos="${pos}" aria-expanded="${pos === openIdx}">${esc(r.sample)}</button></td>`
      + `<td class="locus">${esc(r.hpv + ":" + r.hpv_pos)}</td>`
      + `<td class="locus">${esc(r.chrom + ":" + fmt(r.human_pos))}</td>`
      + `<td>${esc(r.genes.join(" / ") || "—")}</td>`
      + `<td class="num">${fmt(m.event_sample_count)}</td>`
      + `<td class="num">${fmt(m.total_umi)}</td>`
      + `<td class="num">${fmt(m.shared_umi)}</td>`
      + `<td class="num">${fmt(m.exclusive_umi)}</td>`
      + `<td><div class="pct-cell"><span class="num">${m.shared_pct.toFixed(1)}%</span><div class="pct-track"><div class="pct-bar ${barCls}" style="width:${Math.min(100, m.shared_pct)}%"></div></div></div></td>`
      + `<td>${peerSummary}${roleBadge(m.role)}</td>`
      + `<td><span class="pill ${keep ? "pass" : "filtered"}">${keep ? "PASS" : "FILTERED"}</span></td>`
      + `</tr>`
      + (pos === openIdx ? detailPanel(r) : "");
  }).join("") || `<tr><td colspan="11">当前筛选条件下没有结果。</td></tr>`;

  $("page").textContent = shown.length
    ? `${fmt(start + 1)}–${fmt(Math.min(start + size, shown.length))} / ${fmt(shown.length)}`
    : "0 条";
  $("prev").disabled = currentPage <= 0;
  $("next").disabled = start + size >= shown.length;
  $("download-view").disabled = shown.length === 0;
}

function buildTsvAndDownload(list, filename) {
  const header = [...(cfg.orig_fields || []), ...AUDIT_COLS];
  const lines = [header.join("\t")];
  for (const r of list) {
    const m = getMetrics(r);
    const keep = isPass(m);
    const audit = [
      m.event_sample_count,
      matchMode,
      m.total_umi,
      m.shared_umi,
      m.exclusive_umi,
      m.shared_pct.toFixed(2),
      m.role,
      m.sharing_peer_count,
      m.top_sharing_peer,
      m.top_sharing_peer_umis,
      m.shared_with_top_peer,
      keep ? "PASS" : "FILTERED_UMI_CONTAM",
      m.shared_umis_preview
    ];
    const row = [...(r.raw_tsv_row || []), ...audit]
      .map(v => String(v ?? "").replace(/[\t\r\n]/g, " "))
      .join("\t");
    lines.push(row);
  }
  const blob = new Blob([lines.join("\n") + "\n"], { type: "text/tab-separated-values;charset=utf-8" });
  const link = document.createElement("a");
  link.href = URL.createObjectURL(blob);
  link.download = filename;
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 1000);
}

$("pct-slider").oninput = e => setThreshold(e.target.value);
$("pct-input").onchange = e => setThreshold(e.target.value);
$("match-mode").onchange = e => {
  matchMode = e.target.value;
  refreshSummaryAndTable(false);
};
$("min-excl-check").onchange = e => {
  requireMinExcl = e.target.checked;
  refreshSummaryAndTable(false);
};
$("view").onchange = () => {
  currentView = $("view").value;
  updateTabStates();
  populateSamples();
  updateTable();
};
$("clear").onclick = () => {
  currentView = "all";
  $("view").value = "all";
  updateTabStates();
  refreshSummaryAndTable(true);
};
$("sample").onchange = updateTable;
$("role").onchange = updateTable;
$("sort").onchange = updateTable;
$("query").oninput = updateTable;
$("prev").onclick = () => { currentPage--; openIdx = -1; drawTable(); };
$("next").onclick = () => { currentPage++; openIdx = -1; drawTable(); };
$("rows").onclick = e => {
  const btn = e.target.closest("[data-pos]");
  if (!btn) return;
  const pos = Number(btn.dataset.pos);
  openIdx = openIdx === pos ? -1 : pos;
  drawTable();
  $("rows").querySelector(`[data-pos="${pos}"]`)?.focus();
};
$("download-purified").onclick = () => {
  const kept = records.filter(r => isPass(getMetrics(r)));
  buildTsvAndDownload(kept, `Target.MAIN.purified_le${maxSharedPct}pct.tsv`);
};
$("download-view").onclick = () => {
  buildTsvAndDownload(shown, `Target.MAIN.umi_view_${currentView}_le${maxSharedPct}pct.tsv`);
};

refreshSummaryAndTable(true);
