// PanDarkDB Client Application — Static GitHub Pages + Streaming Gzip Loader
const STATE = {
  summary: null,
  donors: [],
  ncorfs: [],
  loci: [],
  traits: [],
  rescued: [],
  line1: [],
  sololtr: [],
  hml2: [],
  gwas: [],
  fasta: [],
};

const POP_COLORS = {
  AFR: '#e69f00', AMR: '#d55e00', EAS: '#009e73', EUR: '#0072b2', SAS: '#cc79a7',
};
const PAGE_SIZE = 50;
let ncPage = 1, lociPage = 1, traitsPage = 1, catPage = 1;
let activeSubcat = 'rescued';
let filteredNcorfs = [];
let filteredFasta = [];

async function fetchJsonMaybeGz(path) {
  const res = await fetch(path);
  if (!res.ok) throw new Error(`HTTP ${res.status} for ${path}`);
  const buf = await res.arrayBuffer();
  const u8 = new Uint8Array(buf);
  if (u8.length >= 2 && u8[0] === 0x1f && u8[1] === 0x8b) {
    const ds = new DecompressionStream('gzip');
    const stream = new Blob([u8]).stream().pipeThrough(ds);
    return await new Response(stream).json();
  }
  return JSON.parse(new TextDecoder().decode(u8));
}

function esc(s) {
  return String(s ?? '').replace(/[&<>"']/g, m => ({ '&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;' }[m]));
}

function fmtPct(v) {
  if (v === null || v === undefined || Number.isNaN(v)) return '—';
  return (v <= 1.0 && v >= 0 && v !== 0 ? (v * 100).toFixed(1) : Number(v).toFixed(1)) + '%';
}

function fmtFreq(v) {
  if (v === null || v === undefined) return '—';
  return Number(v).toFixed(3);
}

function sparkHtml(afr, amr, eas, eur, sas, scale100 = false) {
  const vals = [['AFR', afr], ['AMR', amr], ['EAS', eas], ['EUR', eur], ['SAS', sas]];
  const bars = vals.map(([p, v]) => {
    const num = v == null ? 0 : (scale100 ? v : v * 100);
    const h = Math.max(2, Math.round((Math.min(100, Math.max(0, num)) / 100) * 20));
    const tip = `${p}: ${v == null ? 'NA' : num.toFixed(1) + '%'}`;
    return `<span class="anc-bar" title="${tip}" style="height:${h}px;background:${POP_COLORS[p]}"></span>`;
  }).join('');
  return `<span class="anc-spark">${bars}</span>`;
}

function popBarSvg(afr, amr, eas, eur, sas, scale100 = false, title = 'Superpopulation Frequency (%)') {
  const pops = [['AFR', afr], ['AMR', amr], ['EAS', eas], ['EUR', eur], ['SAS', sas]];
  const rows = pops.map(([p, v], i) => {
    const pct = v == null ? 0 : (scale100 ? Number(v) : Number(v) * 100);
    const w = Math.max(2, (Math.min(100, Math.max(0, pct)) / 100) * 320);
    const y = 26 + i * 24;
    return `
      <text x="0" y="${y + 12}" font-size="11" font-weight="600" fill="#334155" font-family="monospace">${p}</text>
      <rect x="42" y="${y}" width="320" height="15" rx="3" fill="#f1f5f9"/>
      <rect x="42" y="${y}" width="${w.toFixed(1)}" height="15" rx="3" fill="${POP_COLORS[p]}"/>
      <text x="370" y="${y + 12}" font-size="11" font-weight="600" fill="#0f172a" font-family="monospace">${v == null ? 'NA' : pct.toFixed(1) + '%'}</text>
    `;
  }).join('');
  return `<svg viewBox="0 0 430 152" width="100%" style="max-width:440px;display:block;margin:8px 0;">
    <text x="0" y="14" font-size="11.5" font-weight="700" fill="#0f2942">${esc(title)}</text>
    ${rows}
  </svg>`;
}

// Navigation
function switchTab(tabId) {
  document.querySelectorAll('.nav-tab').forEach(b => b.classList.toggle('active', b.dataset.tab === tabId));
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.toggle('active', p.id === `tab-${tabId}`));
  window.location.hash = tabId;
  if (tabId === 'ncorfs') renderNcorfs();
  if (tabId === 'loci') renderLoci();
  if (tabId === 'traits') renderTraits();
  if (tabId === 'catalogs') renderSubcat();
  if (tabId === 'fasta') updateFastaPreview();
}

document.querySelectorAll('.nav-tab').forEach(btn => {
  btn.addEventListener('click', () => switchTab(btn.dataset.tab));
});

// Initialization
async function init() {
  try {
    const [summary, donors, ncorfs, fasta] = await Promise.all([
      fetchJsonMaybeGz('data/summary.json'),
      fetchJsonMaybeGz('data/donors_377.json'),
      fetchJsonMaybeGz('data/ncorfs.json'),
      fetchJsonMaybeGz('data/fasta_catalog.json'),
    ]);
    STATE.summary = summary;
    STATE.donors = donors;
    STATE.ncorfs = ncorfs;
    STATE.fasta = fasta;

    renderKpis();
    renderDonorChart();
    renderFstChart();
    renderHighlights();
    updateFastaPreview();

    const banner = document.getElementById('status-banner');
    banner.textContent = 'Core dark ncORFs loaded. Streaming full 9,988 TE loci & 2,489 polymorphic traits...';

    const [loci, traits, rescued, line1, sololtr, hml2, gwas] = await Promise.all([
      fetchJsonMaybeGz('data/te_loci.json.gz'),
      fetchJsonMaybeGz('data/poly_traits.json.gz'),
      fetchJsonMaybeGz('data/rescued_orfs.json.gz'),
      fetchJsonMaybeGz('data/line1_catalog.json.gz'),
      fetchJsonMaybeGz('data/sololtr_217.json'),
      fetchJsonMaybeGz('data/hml2_322.json'),
      fetchJsonMaybeGz('data/gwas_qtl_441.json'),
    ]);
    STATE.loci = loci;
    STATE.traits = traits;
    STATE.rescued = rescued;
    STATE.line1 = line1;
    STATE.sololtr = sololtr;
    STATE.hml2 = hml2;
    STATE.gwas = gwas;

    populateFilterOptions();
    banner.style.display = 'none';

    const hash = window.location.hash.replace('#', '');
    if (hash && document.getElementById(`tab-${hash}`)) switchTab(hash);
  } catch (err) {
    const banner = document.getElementById('status-banner');
    banner.style.background = '#fee2e2';
    banner.style.borderColor = '#fca5a5';
    banner.style.color = '#991b1b';
    banner.textContent = `Error loading PanDarkDB data bundle: ${err.message}. Ensure this page is served over HTTP(S) (e.g., python3 -m http.server or GitHub Pages).`;
  }
}

function populateFilterOptions() {
  const chroms = [...new Set(STATE.loci.map(x => x.c))].sort((a, b) => {
    const na = parseInt(a.replace('chr',''), 10), nb = parseInt(b.replace('chr',''), 10);
    if (!isNaN(na) && !isNaN(nb)) return na - nb;
    return a.localeCompare(b);
  });
  const selC = document.getElementById('loci-chr');
  chroms.forEach(c => { const o = document.createElement('option'); o.value = c; o.textContent = c; selC.appendChild(o); });

  const cats = Object.keys(STATE.summary.trait_categories).sort();
  const selT = document.getElementById('tr-cat');
  cats.forEach(c => { const o = document.createElement('option'); o.value = c; o.textContent = `${c} (${STATE.summary.trait_categories[c]})`; selT.appendChild(o); });
}

function renderKpis() {
  const c = STATE.summary.counts;
  const kpis = [
    ['Phased Haplotypes', `${STATE.summary.cohorts.te_haplotypes}`, `${STATE.summary.cohorts.te_donors} HPRC R2+R3 donors (5 superpops)`],
    ['TE & Retroelement Loci', c.te_loci.toLocaleString(), `5,237 LINE-1 · 4,250 HERV · 448 Other TE`],
    ['Pfam TE ATG-ORFs', c.pfam_te_orfs.toLocaleString(), `${c.rescued_te_orfs.toLocaleString()} GRCh38-disrupted ORFs rescued`],
    ['Polymorphic Traits', c.poly_traits.toLocaleString(), `${c.sololtr_purified} solo-LTRs · 389 long-read-only`],
    ['Active Dual-Intact L1s', c.line1_rc.toLocaleString(), `Of ${c.line1_coding.toLocaleString()} coding LINE-1 loci`],
    ['Dark ncORFs & Aim (a)', c.ncorf_records.toLocaleString(), `${c.aim_a_nonref} GRCh38-absent non-ref & Alu ORFs`],
  ];
  document.getElementById('kpi-grid').innerHTML = kpis.map(([l, v, s]) => `
    <div class="kpi">
      <div class="kpi-label">${l}</div>
      <div class="kpi-val">${v}</div>
      <div class="kpi-sub">${s}</div>
    </div>
  `).join('');
}

function renderDonorChart() {
  const metric = document.getElementById('donor-metric').value;
  const pops = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'];
  const stats = pops.map(p => {
    const vals = STATE.donors.filter(d => d.sp === p).map(d => d[metric]).sort((a,b) => a - b);
    const mean = vals.reduce((a,b) => a + b, 0) / Math.max(1, vals.length);
    const med = vals[Math.floor(vals.length / 2)] || 0;
    const p10 = vals[Math.floor(vals.length * 0.1)] || 0;
    const p90 = vals[Math.floor(vals.length * 0.9)] || 0;
    return { p, n: vals.length, mean, med, p10, p90 };
  });
  const maxVal = Math.max(...stats.map(s => s.p90), 1) * 1.1;
  const rows = stats.map((s, i) => {
    const y = 18 + i * 32;
    const x10 = 46 + (s.p10 / maxVal) * 340;
    const x90 = 46 + (s.p90 / maxVal) * 340;
    const xm = 46 + (s.med / maxVal) * 340;
    return `
      <text x="0" y="${y + 13}" font-size="11.5" font-weight="700" fill="#334155" font-family="monospace">${s.p}</text>
      <rect x="46" y="${y + 2}" width="340" height="14" rx="3" fill="#f1f5f9"/>
      <rect x="${x10.toFixed(1)}" y="${y + 4}" width="${Math.max(4, x90 - x10).toFixed(1)}" height="10" rx="3" fill="${POP_COLORS[s.p]}" fill-opacity="0.35"/>
      <circle cx="${xm.toFixed(1)}" cy="${y + 9}" r="5.5" fill="${POP_COLORS[s.p]}" stroke="#fff" stroke-width="1.5"/>
      <text x="394" y="${y + 13}" font-size="11" font-family="monospace" fill="#0f172a">med ${s.med.toLocaleString()} (${s.p10}–${s.p90})</text>
    `;
  }).join('');
  document.getElementById('chart-donors').innerHTML = `
    <svg viewBox="0 0 530 185" width="100%" style="display:block;">
      ${rows}
      <text x="46" y="180" font-size="10.5" fill="#64748b">Dots = superpopulation median; shaded bar = 10th–90th percentile across 377 HPRC donors</text>
    </svg>`;
}

function renderFstChart() {
  const bins = STATE.summary.fst_bins_0p05;
  const maxB = Math.max(...bins, 1);
  const bars = bins.map((v, i) => {
    const h = Math.max(2, (v / maxB) * 95);
    const x = 28 + i * 24;
    const y = 110 - h;
    const fill = i >= 4 ? '#0d9488' : '#0f2942';
    return `<rect x="${x}" y="${y.toFixed(1)}" width="19" height="${h.toFixed(1)}" rx="2" fill="${fill}"><title>Fst ${(i*0.05).toFixed(2)}–${((i+1)*0.05).toFixed(2)}: ${v} traits</title></rect>`;
  }).join('');
  document.getElementById('chart-fst').innerHTML = `
    <svg viewBox="0 0 470 135" width="100%" style="display:block;">
      ${bars}
      <line x1="26" y1="110" x2="462" y2="110" stroke="#cbd5e1"/>
      <text x="28" y="125" font-size="10.5" font-family="monospace" fill="#64748b">0.00</text>
      <text x="122" y="125" font-size="10.5" font-family="monospace" fill="#0d9488" font-weight="600">0.20 (95th pct)</text>
      <text x="268" y="125" font-size="10.5" font-family="monospace" fill="#64748b">0.50</text>
      <text x="422" y="125" font-size="10.5" font-family="monospace" fill="#64748b">0.85</text>
    </svg>`;

  const tt = STATE.summary.tag_tiers;
  const tot = Object.values(tt).reduce((a,b) => a + b, 0) || 1;
  const items = [
    ['GOLD_TAG (r² ≥ 0.80)', tt.GOLD_TAG || 0, '#047857'],
    ['UNTAGGED (Long-Read Only)', tt.UNTAGGED || 0, '#b91c1c'],
    ['ANCESTRY_SPECIFIC', tt.ANCESTRY_SPECIFIC_TAG || 0, '#b45309'],
    ['SUGGESTIVE', tt.SUGGESTIVE_TAG || 0, '#475569'],
    ['Unassessed / NA', tt.NA || 0, '#94a3b8'],
  ];
  document.getElementById('tag-tier-bars').innerHTML = `
    <div style="font-size:12px;font-weight:600;color:var(--navy);margin-bottom:6px;">1KGP 30× Short-Read Tag-SNP Imputability (n = ${tot.toLocaleString()})</div>
    <div style="display:flex;height:14px;border-radius:6px;overflow:hidden;margin-bottom:8px;">
      ${items.map(([l,v,col]) => `<div style="width:${(v/tot*100).toFixed(1)}%;background:${col}" title="${l}: ${v}"></div>`).join('')}
    </div>
    <div style="display:flex;gap:12px;flex-wrap:wrap;font-size:11.5px;color:var(--ink-muted);">
      ${items.map(([l,v,col]) => `<span><i class="pop-dot" style="background:${col}"></i>${l}: <strong class="mono">${v.toLocaleString()}</strong></span>`).join('')}
    </div>`;
}

function renderHighlights() {
  const picks = [
    ['RP4-718J7.4 (-7 bp 120 aa)', 'Aim (a) Non-Ref Fusion', 'GRCh38 98 aa -> HPRC 120 aa fusion', '20.0% EUR (42 7D reads in HS294T); 20 HLA SBs across 12/12 alleles', 'Aim (a) Flagship', () => { const x = STATE.ncorfs.find(n => n.sym==='RP4-718J7.4' && n.aa===120); if (x) openNcorfDrawer(x); }],
    ['RP4-566L20.1 (102 aa)', 'Aim (a) Non-Ref ORF', 'GRCh38 0 aa -> HPRC 102 aa (3 edits)', '74.3% AFR vs 15.0% EUR (5x ancestry enrichment; verified in NOMO-1)', 'Aim (a) Equity', () => { const x = STATE.ncorfs.find(n => n.sym==='RP4-566L20.1' && n.aa===102); if (x) openNcorfDrawer(x); }],
    ['XXbac-BPG254F23.7 (+337 bp Alu)', 'Aim (a2) Polymorphic TE', 'GRCh38 absent -> +337 bp Alu insertion', '64.7% EAS vs 18.6% AFR (43.3% global); opens novel 74 aa/32 aa ORFs', 'TE Insertion', () => { const x = STATE.ncorfs.find(n => n.sym==='XXbac-BPG254F23.7'); if (x) openNcorfDrawer(x); }],
    ['HML2_SCAN_00010 (chr15:63.08M)', 'Polymorphic HML-2 LTR5_Hs', '968 bp polymorphic solo-LTR (TSD=TTTTTC)', 'LACTB (+16 tissues) / TPM1 sQTL; eGFR P=3.6e-36, IDL Chol P=6.5e-25', 'Tier 1 GWAS/QTL', () => { switchTab('catalogs'); switchSubcat('hml2'); document.getElementById('cat-q').value='HML2_SCAN_00010'; renderSubcat(); }],
    ['ERVV-2 (chr19q13.41, 535 aa)', 'Radiation-Triggered HERV', '100.0% intact across 462 haplotypes', 'Silent in 0/1,009 untreated CCLE lines & normal organs; RT on-switch', 'RT Switch', () => { const x = STATE.ncorfs.find(n => n.sym==='ERVV-2'); if (x) openNcorfDrawer(x); }],
    ['LINE1_L1HS_chr5_119684785', 'Active Dual-Intact LINE-1', 'ORF1p 338 aa + ORF2p 1,275 aa intact', 'AFR 70.5% vs EAS 9.2% (global Fst=0.237, tag r²=0.91)', 'Active L1HS', () => { switchTab('catalogs'); switchSubcat('line1'); document.getElementById('cat-q').value='chr5_119684785'; renderSubcat(); }],
  ];
  const tb = document.querySelector('#highlights-table tbody');
  tb.innerHTML = '';
  picks.forEach(([name, cls, diff, ev, badge, fn]) => {
    const tr = document.createElement('tr');
    tr.innerHTML = `<td><strong class="mono">${esc(name)}</strong></td><td>${esc(cls)}</td><td>${esc(diff)}</td><td>${esc(ev)}</td><td><span class="badge b-teal">${esc(badge)}</span></td>`;
    tr.onclick = fn;
    tb.appendChild(tr);
  });
}

// Global Search
function quickSearch(term) {
  document.getElementById('global-q').value = term;
  runGlobalSearch();
}

function runGlobalSearch() {
  const q = document.getElementById('global-q').value.trim().toLowerCase();
  const box = document.getElementById('global-search-results');
  if (!q) { box.style.display = 'none'; return; }
  const nc = STATE.ncorfs.filter(x => `${x.sym} ${x.id} ${x.ensg} ${x.c} ${x.edits} ${x.cancer}`.toLowerCase().includes(q));
  const lo = STATE.loci.filter(x => `${x.id} ${x.c} ${x.fam} ${x.sub} ${x.gn} ${x.gc}`.toLowerCase().includes(q));
  const tr = STATE.traits.filter(x => `${x.tid} ${x.sub} ${x.fam} ${x.c} ${x.tgw} ${x.tqtl}`.toLowerCase().includes(q));
  const gw = STATE.gwas.filter(x => `${x.tid} ${x.rsid} ${x.target} ${x.sub}`.toLowerCase().includes(q));

  box.style.display = 'block';
  box.innerHTML = `
    <div class="card-header">
      <h3>Global Search Results for "<code>${esc(q)}</code>"</h3>
      <button class="btn btn-sm" onclick="document.getElementById('global-search-results').style.display='none'">Clear</button>
    </div>
    <div style="display:flex;gap:10px;flex-wrap:wrap;margin-bottom:10px;">
      <button class="btn btn-sm btn-primary" onclick="document.getElementById('nc-q').value='${esc(q)}';switchTab('ncorfs')">Dark ncORFs (${nc.length})</button>
      <button class="btn btn-sm" onclick="document.getElementById('loci-q').value='${esc(q)}';switchTab('loci')">TE Loci (${lo.length})</button>
      <button class="btn btn-sm" onclick="document.getElementById('tr-q').value='${esc(q)}';switchTab('traits')">Polymorphic Traits (${tr.length})</button>
      <button class="btn btn-sm" onclick="switchTab('catalogs');switchSubcat('gwas');document.getElementById('cat-q').value='${esc(q)}';renderSubcat()">GWAS/QTL (${gw.length})</button>
    </div>
    ${nc.length ? `<div style="margin-bottom:8px;"><strong>Top Dark ncORF Matches:</strong> ${nc.slice(0,6).map(x => `<span class="chip" onclick='openNcorfById("${esc(x.id)}")'>${esc(x.sym)} (${x.aa}aa · ${x.intact}%)</span>`).join(' ')}</div>` : ''}
    ${tr.length ? `<div><strong>Top Polymorphic Trait Matches:</strong> ${tr.slice(0,6).map(x => `<span class="chip" onclick='openTraitById("${esc(x.tid)}")'>${esc(x.tid.slice(0,40))} (AF ${fmtFreq(x.af)}, Fst ${fmtFreq(x.fst)})</span>`).join(' ')}</div>` : ''}
  `;
}
document.getElementById('global-q').addEventListener('keydown', e => { if (e.key === 'Enter') runGlobalSearch(); });

// TAB 2: Dark ncORFs
function renderNcorfs() {
  const q = document.getElementById('nc-q').value.trim().toLowerCase();
  const track = document.getElementById('nc-track').value;
  const minInt = parseFloat(document.getElementById('nc-min-intact').value) || 0;
  const ancGap = document.getElementById('nc-anc-gap').checked;
  const svOnly = document.getElementById('nc-sv-only').checked;

  filteredNcorfs = STATE.ncorfs.filter(x => {
    if (track && x.track !== track) return false;
    if ((x.intact ?? 0) < minInt) return false;
    if (ancGap && (x.gap ?? 0) < 20) return false;
    if (svOnly && !x.sv) return false;
    if (q && !`${x.sym} ${x.id} ${x.ensg} ${x.c} ${x.edits} ${x.cancer} ${x.source}`.toLowerCase().includes(q)) return false;
    return true;
  });

  document.getElementById('ncorf-count').textContent = `Showing ${filteredNcorfs.length} of ${STATE.ncorfs.length} dark ncORFs`;
  const totalPages = Math.max(1, Math.ceil(filteredNcorfs.length / PAGE_SIZE));
  ncPage = Math.min(ncPage, totalPages);
  const slice = filteredNcorfs.slice((ncPage - 1) * PAGE_SIZE, ncPage * PAGE_SIZE);

  const tb = document.getElementById('ncorf-tbody');
  tb.innerHTML = '';
  slice.forEach(x => {
    const tr = document.createElement('tr');
    const bCls = x.track.startsWith('Aim (a)') ? 'b-teal' : (x.track.startsWith('RT') ? 'b-amber' : 'b-slate');
    const gapBadge = (x.gap ?? 0) >= 20 ? `<span class="badge b-red">${x.gap}%</span>` : `<span class="mono">${x.gap ?? 0}%</span>`;
    tr.innerHTML = `
      <td><strong>${esc(x.sym)}</strong></td>
      <td><span class="badge ${bCls}">${esc(x.track.replace('Aim (b) ','').replace('Aim (a) ', 'Aim(a) '))}</span></td>
      <td class="mono" style="max-width:210px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.id)}">${esc(x.id)}</td>
      <td class="mono">${esc(x.c)}</td>
      <td class="mono">${x.aa}${x.ref_aa !== x.aa ? ` <span style="color:var(--teal)">(ref ${x.ref_aa})</span>` : ''}</td>
      <td class="mono"><strong>${x.intact ?? '—'}%</strong></td>
      <td>${sparkHtml(x.afr, x.amr, x.eas, x.eur, x.sas, true)}</td>
      <td>${gapBadge}</td>
      <td style="max-width:200px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.cancer)}">${esc(x.cancer || 'GTEx-quiet')}</td>
    `;
    tr.onclick = () => openNcorfDrawer(x);
    tb.appendChild(tr);
  });
  renderPager('ncorf-pager', ncPage, totalPages, filteredNcorfs.length, p => { ncPage = p; renderNcorfs(); });
}

function openNcorfById(id) {
  const x = STATE.ncorfs.find(n => n.id === id);
  if (x) openNcorfDrawer(x);
}

function openNcorfDrawer(x) {
  openDrawer(`${x.sym} — ${x.aa} aa`, `${x.track} · ${x.id}`, `
    <div class="kv-grid">
      <div class="kv"><div class="kv-k">Global Intact / Freq</div><div class="kv-v">${x.intact ?? '—'}%</div></div>
      <div class="kv"><div class="kv-k">Max Ancestry Gap</div><div class="kv-v">${x.gap ?? 0}%</div></div>
      <div class="kv"><div class="kv-k">Chromosome / Ensembl</div><div class="kv-v">${esc(x.c)} ${esc(x.st)} ${esc(x.ensg)}</div></div>
      <div class="kv"><div class="kv-k">GRCh38 -> HPRC Length</div><div class="kv-v">${x.ref_aa} aa &rarr; ${x.aa} aa (${esc(x.start_codon)})</div></div>
      <div class="kv"><div class="kv-k">GTEx Somatic / TCGA Norm</div><div class="kv-v">${x.gtex ?? '—'} / ${x.norm ?? '—'}</div></div>
      <div class="kv"><div class="kv-k">Cancer Context</div><div class="kv-v">${esc(x.cancer || 'Pan-tissue GTEx-quiet')}</div></div>
    </div>
    ${popBarSvg(x.afr, x.amr, x.eas, x.eur, x.sas, true, 'HPRC Release 2 Superpopulation Intactness / Carrier Frequency (%)')}
    <div style="margin:12px 0;">
      <div class="kv-k" style="margin-bottom:4px;">Variants / Edits / Structural Changes</div>
      <div class="kv-v" style="background:var(--surface-alt);padding:8px 10px;border-radius:6px;font-weight:400;">${esc(x.edits || 'Invariant across evaluated haplotypes')}</div>
    </div>
    ${x.seq ? `
      <div style="margin:12px 0;">
        <div class="kv-k" style="margin-bottom:4px;">Translated Protein Sequence (${x.seq.length} aa)</div>
        <div class="seq-box">&gt;${esc(x.id)} ${esc(x.sym)}<br/>${esc(x.seq)}</div>
        <div style="margin-top:8px;display:flex;gap:8px;flex-wrap:wrap;">
          <button class="btn btn-sm" onclick="navigator.clipboard.writeText('${esc(x.seq)}')">Copy Sequence</button>
          <a class="btn btn-sm btn-teal" href="https://dmworstell.github.io/DarkEpi/#screener?seq=${encodeURIComponent(x.seq)}&name=${encodeURIComponent(x.sym)}" target="_blank" rel="noopener">Screen in DarkEpi TCR Safety &rarr;</a>
        </div>
      </div>` : ''}
  `);
}

function exportNcorfsTsv() {
  const hdr = ['id','track','sym','ensg','chrom','aa_len','ref_aa','intact_pct','AFR','AMR','EAS','EUR','SAS','max_gap','cancer','edits','seq'];
  const lines = [hdr.join('\t')].concat(filteredNcorfs.map(x => [x.id,x.track,x.sym,x.ensg,x.c,x.aa,x.ref_aa,x.intact,x.afr,x.amr,x.eas,x.eur,x.sas,x.gap,x.cancer,x.edits,x.seq].join('\t')));
  triggerDownload('PanDarkDB_ncorfs_filtered.tsv', lines.join('\n'), 'text/tab-separated-values');
}

// TAB 3: TE LOCI (9,988)
function renderLoci() {
  const q = document.getElementById('loci-q').value.trim().toLowerCase();
  const cls = document.getElementById('loci-cls').value;
  const chr = document.getElementById('loci-chr').value;
  const poly = document.getElementById('loci-poly').checked;
  const sltr = document.getElementById('loci-sltr').checked;
  const gwas = document.getElementById('loci-gwas').checked;

  const filt = STATE.loci.filter(x => {
    if (cls && x.cls !== cls) return false;
    if (chr && x.c !== chr) return false;
    if (poly && !x.nt) return false;
    if (sltr && !x.sltr) return false;
    if (gwas && !(x.gw || x.qtl)) return false;
    if (q && !`${x.id} ${x.fam} ${x.sub} ${x.gn} ${x.gc} ${x.c}`.toLowerCase().includes(q)) return false;
    return true;
  });

  document.getElementById('loci-count').textContent = `Showing ${filt.length.toLocaleString()} of ${STATE.loci.length.toLocaleString()} TE loci`;
  const totalPages = Math.max(1, Math.ceil(filt.length / PAGE_SIZE));
  lociPage = Math.min(lociPage, totalPages);
  const slice = filt.slice((lociPage - 1) * PAGE_SIZE, lociPage * PAGE_SIZE);

  const tb = document.getElementById('loci-tbody');
  tb.innerHTML = '';
  slice.forEach(x => {
    const tr = document.createElement('tr');
    const gwHtml = (x.gw ? `<span class="badge b-green">GWAS</span> ` : '') + (x.qtl ? `<span class="badge b-navy">eQTL</span>` : '');
    tr.innerHTML = `
      <td class="mono"><strong>${esc(x.id)}</strong>${x.gn ? ` <span class="badge b-teal">${esc(x.gn)}</span>` : ''}</td>
      <td class="mono">${esc(x.c)}:${x.s.toLocaleString()}-${x.e.toLocaleString()} (${esc(x.st)})</td>
      <td>${esc(x.fam)}</td>
      <td class="mono">${esc(x.sub)}</td>
      <td class="mono">${(x.pf * 100).toFixed(1)}% (${x.np}/${x.nh})</td>
      <td class="mono">${x.prv} / ${x.sltr}</td>
      <td class="mono">${x.nf} ${x.ft ? `<span class="muted">(${esc(x.ft.slice(0,18))})</span>` : ''}</td>
      <td class="mono">${x.fst != null ? x.fst.toFixed(3) : '—'}</td>
      <td>${gwHtml || '—'}</td>
    `;
    tr.onclick = () => openLocusDrawer(x);
    tb.appendChild(tr);
  });
  renderPager('loci-pager', lociPage, totalPages, filt.length, p => { lociPage = p; renderLoci(); });
}

function openLocusDrawer(x) {
  const linked = STATE.traits.filter(t => t.lid === x.id);
  const absN = Math.max(0, x.nh - x.np);
  const tot = Math.max(1, x.nh);
  openDrawer(x.id, `${x.cls} · ${x.fam} / ${x.sub} · ${x.c}:${x.s.toLocaleString()}-${x.e.toLocaleString()}`, `
    <div class="kv-grid">
      <div class="kv"><div class="kv-k">Presence Frequency</div><div class="kv-v">${(x.pf*100).toFixed(2)}% (${x.np}/${x.nh} haps)</div></div>
      <div class="kv"><div class="kv-k">Reference State</div><div class="kv-v">${esc(x.rs)}</div></div>
      <div class="kv"><div class="kv-k">Provirus / Solo-LTR / Multi</div><div class="kv-v">${x.prv} / ${x.sltr} / ${x.mc}</div></div>
      <div class="kv"><div class="kv-k">Pfam Intact ORFs</div><div class="kv-v">${x.nf} (${esc(x.ft || 'none')})</div></div>
      <div class="kv"><div class="kv-k">Gene / GENCODE Overlap</div><div class="kv-v">${esc(x.gn || x.gc || 'Intergenic')}</div></div>
      <div class="kv"><div class="kv-k">Top Trait Fst / 1KGP r²</div><div class="kv-v">${x.fst ?? '—'} / ${x.r2 ?? '—'}</div></div>
    </div>
    <div style="margin:12px 0;">
      <div class="kv-k" style="margin-bottom:5px;">Haplotype Structural Composition (${x.nh} haplotypes)</div>
      <div style="display:flex;height:18px;border-radius:6px;overflow:hidden;background:#f1f5f9;">
        <div style="width:${(x.prv/tot*100).toFixed(1)}%;background:#0f2942" title="Provirus/Full: ${x.prv}"></div>
        <div style="width:${(x.sltr/tot*100).toFixed(1)}%;background:#e69f00" title="Solo-LTR: ${x.sltr}"></div>
        <div style="width:${(absN/tot*100).toFixed(1)}%;background:#cbd5e1" title="Absent: ${absN}"></div>
      </div>
      <div style="font-size:11.5px;color:var(--ink-muted);margin-top:4px;">Navy = Full/Provirus (${x.prv}) · Gold = Solo-LTR (${x.sltr}) · Gray = Absent (${absN})</div>
    </div>
    ${linked.length ? `<div style="margin-top:14px;"><div class="kv-k" style="margin-bottom:6px;">Linked Polymorphic Traits (${linked.length})</div>
      ${linked.map(t => `<div style="padding:8px;border:1px solid var(--border);border-radius:6px;margin-bottom:6px;cursor:pointer;" onclick='openTraitDrawer(${JSON.stringify(t).replace(/'/g,"&#39;")})'>
        <div class="mono" style="font-weight:600;color:var(--navy);">${esc(t.tid)}</div>
        <div class="muted">AF=${fmtFreq(t.af)} · Fst=${fmtFreq(t.fst)} · Tag=${esc(t.ttier)} (r²=${fmtFreq(t.r2)})</div>
      </div>`).join('')}</div>` : ''}
    <div style="margin-top:14px;">
      <a class="btn btn-sm" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${x.c}:${Math.max(1,x.s-500)}-${x.e+500}" target="_blank" rel="noopener">View in UCSC Genome Browser (hg38) &rarr;</a>
    </div>
  `);
}

// TAB 4: POLYMORPHIC TRAITS (2,489)
function renderTraits() {
  const q = document.getElementById('tr-q').value.trim().toLowerCase();
  const cat = document.getElementById('tr-cat').value;
  const tier = document.getElementById('tr-tier').value;
  const minFst = parseFloat(document.getElementById('tr-fst').value) || 0;
  const gwasOnly = document.getElementById('tr-gwas').checked;

  const filt = STATE.traits.filter(x => {
    if (cat && x.cat !== cat) return false;
    if (tier && x.ttier !== tier) return false;
    if ((x.fst ?? 0) < minFst) return false;
    if (gwasOnly && !(x.ngw || x.nqtl)) return false;
    if (q && !`${x.tid} ${x.fam} ${x.sub} ${x.c} ${x.def} ${x.tgw} ${x.tqtl}`.toLowerCase().includes(q)) return false;
    return true;
  }).sort((a, b) => (b.fst ?? -1) - (a.fst ?? -1));

  document.getElementById('traits-count').textContent = `Showing ${filt.length.toLocaleString()} of ${STATE.traits.length.toLocaleString()} polymorphic traits`;
  const totalPages = Math.max(1, Math.ceil(filt.length / PAGE_SIZE));
  traitsPage = Math.min(traitsPage, totalPages);
  const slice = filt.slice((traitsPage - 1) * PAGE_SIZE, traitsPage * PAGE_SIZE);

  const tb = document.getElementById('traits-tbody');
  tb.innerHTML = '';
  slice.forEach(x => {
    const tr = document.createElement('tr');
    const tBadge = x.ttier === 'GOLD_TAG' ? 'b-green' : (x.ttier === 'UNTAGGED' ? 'b-red' : 'b-amber');
    tr.innerHTML = `
      <td class="mono" style="max-width:250px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.tid)}"><strong>${esc(x.tid)}</strong></td>
      <td><span class="badge b-slate">${esc(x.cat)}</span></td>
      <td class="mono">${esc(x.sub)}</td>
      <td class="mono">${fmtFreq(x.af)}</td>
      <td>${sparkHtml(x.afr, x.amr, x.eas, x.eur, x.sas, false)}</td>
      <td class="mono"><strong>${fmtFreq(x.fst)}</strong></td>
      <td><span class="badge ${tBadge}">${x.r2 != null ? 'r²=' + x.r2.toFixed(2) : esc(x.ttier)}</span></td>
      <td style="max-width:190px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.tgw || x.tqtl)}">${esc(x.tgw || x.tqtl || '—')}</td>
    `;
    tr.onclick = () => openTraitDrawer(x);
    tb.appendChild(tr);
  });
  renderPager('traits-pager', traitsPage, totalPages, filt.length, p => { traitsPage = p; renderTraits(); });
}

function openTraitById(tid) {
  const x = STATE.traits.find(t => t.tid === tid);
  if (x) openTraitDrawer(x);
}

function openTraitDrawer(x) {
  openDrawer(x.tid, `${x.cat} · ${x.fam} / ${x.sub} · ${x.c}:${x.s.toLocaleString()}-${x.e.toLocaleString()}`, `
    <div class="kv-grid">
      <div class="kv"><div class="kv-k">Global AF / MAF</div><div class="kv-v">${fmtFreq(x.af)} / ${fmtFreq(x.maf)} (n=${x.nh})</div></div>
      <div class="kv"><div class="kv-k">Global / Max Pairwise Fst</div><div class="kv-v">${fmtFreq(x.fst)} / ${fmtFreq(x.mfst)} (${esc(x.fpair)})</div></div>
      <div class="kv"><div class="kv-k">Population Specificity</div><div class="kv-v">${esc(x.pspec)} (Δ=${fmtFreq(x.dpop)})</div></div>
      <div class="kv"><div class="kv-k">Exact Autosomal HWE P</div><div class="kv-v">${esc(x.hwe)}</div></div>
      <div class="kv"><div class="kv-k">Best 1KGP 30× Tag SNP</div><div class="kv-v">${esc(x.tag || 'UNTAGGED')}</div></div>
      <div class="kv"><div class="kv-k">Ancestry-Adjusted r² / Tier</div><div class="kv-v">${fmtFreq(x.r2)} (${esc(x.ttier)})</div></div>
    </div>
    ${popBarSvg(x.afr, x.amr, x.eas, x.eur, x.sas, false, '5-Superpopulation Allele Frequency (754 HPRC Haplotypes)')}
    <div class="kv" style="margin-bottom:8px;"><div class="kv-k">Allele 1 Definition</div><div class="kv-v">${esc(x.def)}</div></div>
    ${x.tgw ? `<div class="kv" style="margin-bottom:8px;"><div class="kv-k">Top GWAS Gold Association (${x.ngw})</div><div class="kv-v">${esc(x.tgw)}</div></div>` : ''}
    ${x.tqtl ? `<div class="kv" style="margin-bottom:8px;"><div class="kv-k">Top MAGE eQTL/sQTL (${x.nqtl})</div><div class="kv-v">${esc(x.tqtl)}</div></div>` : ''}
    ${x.mc5 != null ? `<div class="kv"><div class="kv-k">PacBio 5mC Heterozygote Flank Delta</div><div class="kv-v">${x.mc5}</div></div>` : ''}
  `);
}

// TAB 5: SPECIALIZED CATALOGS
function switchSubcat(sub) {
  activeSubcat = sub;
  catPage = 1;
  document.querySelectorAll('.subtab').forEach(b => b.classList.toggle('active', b.dataset.sub === sub));
  renderSubcat();
}

function renderSubcat() {
  const q = document.getElementById('cat-q').value.trim().toLowerCase();
  const thead = document.querySelector('#cat-table thead');
  const tbody = document.querySelector('#cat-table tbody');
  let arr = [], cols = [], rowFn = null;

  if (activeSubcat === 'rescued') {
    arr = STATE.rescued.filter(x => !q || `${x.lid} ${x.fam} ${x.sub} ${x.gn} ${x.ft} ${x.dom} ${x.c}`.toLowerCase().includes(q));
    cols = ['Locus ID','Family / Subfamily','Feature','Pfam Domain','GRCh38 -> Modal/Max aa','Intact Haps (754)','Rescued Haps'];
    rowFn = x => `<td class="mono"><strong>${esc(x.lid)}</strong></td><td>${esc(x.fam)} / <span class="mono">${esc(x.sub)}</span></td><td class="mono">${esc(x.ft)}</td><td class="mono">${esc(x.dom || '—')}</td><td class="mono">${x.ref_aa} &rarr; <strong>${x.mod_aa}</strong> (max ${x.max_aa})</td><td class="mono">${x.n_int} (${(x.freq*100).toFixed(1)}%)</td><td class="mono">${x.n_res}</td>`;
  } else if (activeSubcat === 'line1') {
    arr = STATE.line1.filter(x => !q || `${x.lid} ${x.sub} ${x.tier} ${x.c}`.toLowerCase().includes(q));
    cols = ['Locus ID','Coords','Subfamily','RC Tier','ORF1p Intact (aa)','ORF2p Intact (aa)','AF (All)','AFR/AMR/EAS/EUR/SAS','Fst'];
    rowFn = x => `<td class="mono"><strong>${esc(x.lid)}</strong></td><td class="mono">${esc(x.c)}:${x.s.toLocaleString()}</td><td class="mono">${esc(x.sub)}</td><td><span class="badge ${x.tier==='FULL_DUAL_INTACT_RC'?'b-teal':'b-slate'}">${esc(x.tier)}</span></td><td class="mono">${x.o1h} (${x.o1aa}aa)</td><td class="mono">${x.o2h} (${x.o2aa}aa)</td><td class="mono">${fmtFreq(x.af)}</td><td>${sparkHtml(x.afr,x.amr,x.eas,x.eur,x.sas,false)}</td><td class="mono">${fmtFreq(x.fst)}</td>`;
  } else if (activeSubcat === 'sololtr') {
    arr = STATE.sololtr.filter(x => !q || `${x.lid} ${x.fam} ${x.sub} ${x.pur} ${x.c} ${x.gwas}`.toLowerCase().includes(q));
    cols = ['Locus ID','Family / Sub','Purity Class','Length','AF','AFR/AMR/EAS/EUR/SAS','Fst','5mC Δ','ENCODE cCRE'];
    rowFn = x => `<td class="mono"><strong>${esc(x.lid)}</strong></td><td>${esc(x.fam)} / <span class="mono">${esc(x.sub)}</span></td><td><span class="badge ${x.pur.includes('CANONICAL')?'b-green':'b-amber'}">${esc(x.pur.slice(0,22))}</span></td><td class="mono">${x.bp} bp</td><td class="mono">${fmtFreq(x.af)}</td><td>${sparkHtml(x.afr,x.amr,x.eas,x.eur,x.sas,false)}</td><td class="mono">${fmtFreq(x.fst)}</td><td class="mono">${x.mc5 ?? '—'}</td><td class="mono">${esc(x.ccre || '—')}</td>`;
  } else if (activeSubcat === 'hml2') {
    arr = STATE.hml2.filter(x => !q || `${x.id} ${x.et} ${x.c} ${x.ft} ${x.gwas}`.toLowerCase().includes(q));
    cols = ['HML-2 ID','Element Type','Coords (hg38)','Presence (754)','Provirus / Solo-LTR','Pfam ORFs','Fst','GWAS Gold'];
    rowFn = x => `<td class="mono"><strong>${esc(x.id)}</strong></td><td><span class="badge b-navy">${esc(x.et)}</span></td><td class="mono">${esc(x.c)}:${x.s.toLocaleString()}-${x.e.toLocaleString()}</td><td class="mono">${(x.pf*100).toFixed(1)}% (${x.np}/${x.nh})</td><td class="mono">${x.prv} / ${x.sltr}</td><td class="mono">${esc(x.ft)}</td><td class="mono">${fmtFreq(x.fst)}</td><td>${esc(x.gwas || '—')}</td>`;
  } else {
    arr = STATE.gwas.filter(x => !q || `${x.tid} ${x.type} ${x.sub} ${x.rsid} ${x.target} ${x.stat}`.toLowerCase().includes(q));
    cols = ['Evidence','Trait ID','Subfamily','Tag rsID (r²)','Target Gene / GWAS Trait','Stat Detail'];
    rowFn = x => `<td><span class="badge ${x.type.includes('GWAS')?'b-green':'b-navy'}">${esc(x.type)}</span></td><td class="mono" style="max-width:220px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.tid)}">${esc(x.tid)}</td><td class="mono">${esc(x.sub)}</td><td class="mono">${esc(x.rsid)} (${fmtFreq(x.r2)})</td><td><strong>${esc(x.target)}</strong></td><td class="mono">${esc(x.stat)}</td>`;
  }

  document.getElementById('cat-count').textContent = `${arr.length.toLocaleString()} records`;
  thead.innerHTML = `<tr>${cols.map(c => `<th>${c}</th>`).join('')}</tr>`;
  const totalPages = Math.max(1, Math.ceil(arr.length / PAGE_SIZE));
  catPage = Math.min(catPage, totalPages);
  const slice = arr.slice((catPage - 1) * PAGE_SIZE, catPage * PAGE_SIZE);
  tbody.innerHTML = slice.map(x => `<tr>${rowFn(x)}</tr>`).join('');
  renderPager('cat-pager', catPage, totalPages, arr.length, p => { catPage = p; renderSubcat(); });
}

// TAB 6: FASTA BUILDER
function updateFastaPreview() {
  const a1 = document.getElementById('fb-a1').checked;
  const a2 = document.getElementById('fb-a2').checked;
  const b = document.getElementById('fb-b').checked;
  const alt = document.getElementById('fb-alt').checked;
  const k113 = document.getElementById('fb-k113').checked;
  const minAa = parseInt(document.getElementById('fb-minaa').value, 10) || 8;
  const gf = document.getElementById('fb-gene').value.trim().toLowerCase();

  filteredFasta = STATE.fasta.filter(r => {
    const id = r.id;
    const okCat = (a1 && id.startsWith('HPRC_A1|')) ||
                  (a2 && id.startsWith('HPRC_A2|')) ||
                  (b && (id.startsWith('GENC_B|') || id.startsWith('NUORF_B|') || id.startsWith('POSCTRL|'))) ||
                  (alt && id.startsWith('HPRC_ALT|')) ||
                  (k113 && id.includes('HERV-K113'));
    if (!okCat) return false;
    if (r.seq.length < minAa) return false;
    if (gf && !`${r.id} ${r.desc}`.toLowerCase().includes(gf)) return false;
    return true;
  });

  document.getElementById('fb-count').textContent = filteredFasta.length;
  const prev = filteredFasta.slice(0, 12).map(r => `>${r.id} ${r.desc}\n${r.seq}`).join('\n');
  document.getElementById('fb-preview').textContent = prev + (filteredFasta.length > 12 ? `\n... (+${filteredFasta.length - 12} more sequences)` : '');
}

function downloadCustomFasta() {
  const txt = filteredFasta.map(r => `>${r.id} ${r.desc}\n${r.seq}`).join('\n') + '\n';
  triggerDownload(`PanDarkDB_HPRC_${filteredFasta.length}seqs.fasta`, txt, 'text/plain');
}

function downloadCustomManifest() {
  const txt = ['id\tlen_aa\tdesc\tseq'].concat(filteredFasta.map(r => `${r.id}\t${r.seq.length}\t${r.desc}\t${r.seq}`)).join('\n');
  triggerDownload(`PanDarkDB_HPRC_${filteredFasta.length}seqs_manifest.tsv`, txt, 'text/tab-separated-values');
}

// Helpers
function renderPager(elId, page, totalPages, totalRows, onGo) {
  const el = document.getElementById(elId);
  el.innerHTML = `
    <span>Page <strong>${page}</strong> of <strong>${totalPages}</strong> (${totalRows.toLocaleString()} matching rows)</span>
    <div style="display:flex;gap:6px;">
      <button class="btn btn-sm" ${page <= 1 ? 'disabled' : ''} id="${elId}-prev">&larr; Prev</button>
      <button class="btn btn-sm" ${page >= totalPages ? 'disabled' : ''} id="${elId}-next">Next &rarr;</button>
    </div>`;
  const pBtn = document.getElementById(`${elId}-prev`);
  const nBtn = document.getElementById(`${elId}-next`);
  if (pBtn && page > 1) pBtn.onclick = () => onGo(page - 1);
  if (nBtn && page < totalPages) nBtn.onclick = () => onGo(page + 1);
}

function openDrawer(title, sub, html) {
  document.getElementById('drawer-title').textContent = title;
  document.getElementById('drawer-sub').textContent = sub;
  document.getElementById('drawer-body').innerHTML = html;
  document.getElementById('drawer-backdrop').classList.add('open');
  document.getElementById('detail-drawer').classList.add('open');
}

function closeDrawer() {
  document.getElementById('drawer-backdrop').classList.remove('open');
  document.getElementById('detail-drawer').classList.remove('open');
}
document.addEventListener('keydown', e => { if (e.key === 'Escape') closeDrawer(); });

function triggerDownload(filename, content, mime) {
  const blob = new Blob([content], { type: mime });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = filename;
  a.click();
  URL.revokeObjectURL(a.href);
}

init();
