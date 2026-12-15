// PanDarkDB — Clean Academic Interface (v1.2: Non-Coding, Regulatory, All 7,264 GENCODE Ribo-seq ORFs + All 16,013 TE ORFs)
const DB = {
  summary: null, donors: [], ncorfs: [], noncoding: [], epigenome: [], fasta: [],
  loci: [], teorfs: [], traits: [], rescued: [], line1: [], sololtr: [], hml2: [], gwas: [],
};

const PAGE_SIZE = 50;
let ncPage = 1, tePage = 1, regPage = 1, activeTeSub = 'loci', activeRegSub = 'transcripts';
let filteredNcorfs = [], filteredFasta = [];

const LABELS = {
  NonLTR_Retrotransposon_LINE1: 'LINE-1',
  HERV_Retroviridae: 'HERV',
  Other_Retrotransposon: 'Other retrotransposon',
  LTR_Retrotransposon_Metaviridae: 'Metaviridae',
  Other_LTR_Retroelement: 'Other LTR',
  HERV_ORF_RESTORED: 'HERV ORF restored',
  HERV_ORF_POLYMORPHIC_LOSS: 'HERV ORF loss',
  HERV_PROVIRUS_STRUCTURAL: 'HERV provirus SV',
  POLYMORPHIC_SOLO_LTR: 'Solo-LTR',
  LINE1_ORF_RESTORED: 'LINE-1 ORF restored',
  LINE1_INTACT_POLY: 'LINE-1 intact SV',
  METAVIRIDAE_CODING_POLY: 'Metaviridae coding',
  GOLD_TAG: 'Well-tagged (r² ≥ 0.8)',
  UNTAGGED: 'Long-read only',
  ANCESTRY_SPECIFIC_TAG: 'Ancestry-specific tag',
  SUGGESTIVE_TAG: 'Suggestive tag',
  'Aim (a) HPRC Non-Ref ORF': 'Non-ref restored / fused',
  'Aim (a) Polymorphic TE Insertion': 'Polymorphic TE insertion',
  'Aim (b) nuORFdb Ribo-seq': 'nuORFdb pan-cancer',
  'Aim (b) GENCODE Ribo-seq': 'GENCODE Ribo-seq',
  'RT-Inducible Dark Matter (GBM)': 'Radiation-inducible',
  processed_transcript: 'Processed tx',
};

function lbl(s) { return LABELS[s] || String(s || '—').replace(/_/g, ' '); }
function esc(s) { return String(s ?? '').replace(/[&<>"']/g, m => ({ '&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;' }[m])); }
function num(v, d = 1) { return (v === null || v === undefined || Number.isNaN(Number(v))) ? '—' : Number(v).toFixed(d); }

const DATA_V = '1.3';
async function fetchJsonMaybeGz(path) {
  const sep = path.includes('?') ? '&' : '?';
  const res = await fetch(`${path}${sep}v=${DATA_V}`);
  if (!res.ok) throw new Error(`HTTP ${res.status} for ${path}`);
  const buf = await res.arrayBuffer();
  const u8 = new Uint8Array(buf);
  if (u8.length >= 2 && u8[0] === 0x1f && u8[1] === 0x8b) {
    const stream = new Blob([u8]).stream().pipeThrough(new DecompressionStream('gzip'));
    return await new Response(stream).json();
  }
  return JSON.parse(new TextDecoder().decode(u8));
}

function switchTab(id) {
  document.querySelectorAll('.nav-btn').forEach(b => b.classList.toggle('active', b.dataset.tab === id));
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.toggle('active', p.id === `tab-${id}`));
  window.location.hash = id;
  if (id === 'noncoding') renderRegSub();
  if (id === 'ncorfs') renderNcorfs();
  if (id === 'transposons') renderTeSub();
  if (id === 'data') updateFastaPreview();
}
document.querySelectorAll('.nav-btn').forEach(b => b.addEventListener('click', () => switchTab(b.dataset.tab)));

async function init() {
  try {
    const [summary, donors, ncorfs, noncoding, epigenome, fasta] = await Promise.all([
      fetchJsonMaybeGz('data/summary.json'),
      fetchJsonMaybeGz('data/donors_377.json'),
      fetchJsonMaybeGz('data/ncorfs.json.gz'),
      fetchJsonMaybeGz('data/noncoding_1992.json.gz'),
      fetchJsonMaybeGz('data/epigenome_76.json'),
      fetchJsonMaybeGz('data/fasta_catalog.json'),
    ]);
    Object.assign(DB, { summary, donors, ncorfs, noncoding, epigenome, fasta });
    renderStatsStrip();
    renderNotable();
    renderDonorSummary();
    renderImputability();
    updateFastaPreview();

    const [loci, teorfs, traits, rescued, line1, sololtr, hml2, gwas] = await Promise.all([
      fetchJsonMaybeGz('data/te_loci.json.gz'),
      fetchJsonMaybeGz('data/te_orfs_16013.json.gz'),
      fetchJsonMaybeGz('data/poly_traits.json.gz'),
      fetchJsonMaybeGz('data/rescued_orfs.json.gz'),
      fetchJsonMaybeGz('data/line1_catalog.json.gz'),
      fetchJsonMaybeGz('data/sololtr_217.json'),
      fetchJsonMaybeGz('data/hml2_322.json'),
      fetchJsonMaybeGz('data/gwas_qtl_441.json'),
    ]);
    Object.assign(DB, { loci, teorfs, traits, rescued, line1, sololtr, hml2, gwas });
    document.getElementById('status-banner').style.display = 'none';
    buildRegControls();
    buildTeControls();

    const hash = window.location.hash.replace('#', '');
    if (hash && document.getElementById(`tab-${hash}`)) switchTab(hash);
  } catch (err) {
    const b = document.getElementById('status-banner');
    b.style.color = '#991b1b';
    b.textContent = `Could not load data bundle: ${err.message}`;
  }
}

function renderStatsStrip() {
  const c = DB.summary.counts;
  const items = [
    ['754', 'Phased HPRC haplotypes (377 donors)'],
    [c.te_loci.toLocaleString(), 'TE & retroelement SV loci'],
    [(c.noncoding_transcripts || 1992).toLocaleString(), 'Non-coding dark transcripts'],
    [(c.sololtr_purified + c.epigenome_leads + c.gwas_qtl_links).toLocaleString(), 'Solo-LTR, epigenome & QTL links'],
    [c.ncorf_records.toLocaleString(), 'GENCODE Ribo-seq & non-ref ORFs'],
    [c.pfam_te_orfs.toLocaleString(), 'Pfam-verified TE ORFs'],
  ];
  document.getElementById('stats-strip').innerHTML = items.map(([n, l]) =>
    `<div class="stat-item"><div class="stat-num">${n}</div><div class="stat-lbl">${l}</div></div>`
  ).join('');
}

function renderNotable() {
  const picks = [
    ['RP4-718J7.4', 'Non-ref fusion', '7 bp deletion fuses two ORFs into a 120 aa protein absent from GRCh38', '20.0% EUR haplotypes; verified in HS294T melanoma (42 gapped reads)', () => openNcorfBySymLen('RP4-718J7.4', 120)],
    ['RP4-566L20.1', 'Non-ref ORF', 'Three linked variants open a 102 aa ORF absent from GRCh38', '74.3% AFR vs. 15.0% EUR haplotypes; verified in NOMO-1 AML', () => openNcorfBySymLen('RP4-566L20.1', 102)],
    ['XXbac-BPG254F23.7', 'Polymorphic Alu', '+337 bp Alu insertion creates novel coding sequence', '64.7% EAS vs. 18.6% AFR (43.3% global)', () => openNcorfBySymLen('XXbac-BPG254F23.7', 32)],
    ['HML2_SCAN_00010', 'Polymorphic HML-2', '968 bp LTR5_Hs insertion on chr15:63.08M', 'LACTB / TPM1 sQTL; eGFR P = 3.6e-36, IDL cholesterol P = 6.5e-25', () => { switchTab('transposons'); switchTeSub('hml2'); document.getElementById('te-q').value = 'HML2_SCAN_00010'; renderTeSub(); }],
    ['ERVV-2', 'HERV envelope', '535 aa ORF intact in 100% of evaluated haplotypes (462/462)', 'Silent in normal organs and untreated cancers; induced by fractionated radiation', () => openNcorfBySymLen('ERVV-2', 535)],
    ['LINE1_L1HS_chr5_119684785', 'Active LINE-1', 'Dual-intact ORF1p (338 aa) + ORF2p (1,275 aa)', '70.5% AFR vs. 9.2% EAS (Hudson Fst = 0.237)', () => { switchTab('transposons'); switchTeSub('line1'); document.getElementById('te-q').value = 'chr5_119684785'; renderTeSub(); }],
  ];
  const tb = document.querySelector('#notable-table tbody');
  tb.innerHTML = '';
  picks.forEach(([name, cat, diff, sum, fn]) => {
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    tr.innerHTML = `<td class="mono"><strong>${esc(name)}</strong></td><td>${esc(cat)}</td><td>${esc(diff)}</td><td style="color:var(--muted)">${esc(sum)}</td>`;
    tr.onclick = fn;
    tb.appendChild(tr);
  });
}

function renderDonorSummary() {
  const m = document.getElementById('donor-metric').value;
  const pops = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'];
  document.getElementById('donor-tbody').innerHTML = pops.map(p => {
    const vals = DB.donors.filter(d => d.sp === p).map(d => d[m]).sort((a,b) => a - b);
    const med = vals[Math.floor(vals.length / 2)] || 0;
    const p10 = vals[Math.floor(vals.length * 0.1)] || 0;
    const p90 = vals[Math.floor(vals.length * 0.9)] || 0;
    return `<tr><td class="mono"><strong>${p}</strong></td><td class="num">${vals.length}</td><td class="num">${med.toLocaleString()}</td><td class="num">${p10.toLocaleString()}–${p90.toLocaleString()}</td></tr>`;
  }).join('');
}

function renderImputability() {
  const tt = DB.summary.tag_tiers;
  const rows = [
    ['Well-tagged (r² ≥ 0.80)', tt.GOLD_TAG || 0],
    ['Long-read only (untagged)', tt.UNTAGGED || 0],
    ['Ancestry-specific tag', tt.ANCESTRY_SPECIFIC_TAG || 0],
    ['Suggestive tag', tt.SUGGESTIVE_TAG || 0],
    ['Unassessed', tt.NA || 0],
  ];
  const tot = rows.reduce((a, r) => a + r[1], 0) || 1;
  document.getElementById('imputability-box').innerHTML = rows.map(([name, cnt]) => {
    const pct = (cnt / tot * 100).toFixed(1);
    return `<div style="margin-bottom:9px;">
      <div style="display:flex;justify-content:space-between;font-size:12.5px;margin-bottom:3px;">
        <span>${name}</span><span class="mono">${cnt.toLocaleString()} (${pct}%)</span>
      </div>
      <div class="bar-track"><div class="bar-fill" style="width:${pct}%"></div></div>
    </div>`;
  }).join('');
}

// Global Search
function quickSearch(term) { document.getElementById('global-q').value = term; runGlobalSearch(); }
function runGlobalSearch() {
  const q = document.getElementById('global-q').value.trim().toLowerCase();
  const box = document.getElementById('global-results');
  if (!q) { box.style.display = 'none'; return; }
  const nc = DB.ncorfs.filter(x => `${x.sym} ${x.id} ${x.ensg} ${x.c} ${x.cls} ${x.edits} ${x.cancer}`.toLowerCase().includes(q));
  const ncg = DB.noncoding.filter(x => `${x.sym} ${x.ensg} ${x.bt} ${x.c} ${x.top}`.toLowerCase().includes(q));
  const epi = DB.epigenome.filter(x => `${x.mod} ${x.tid} ${x.sub} ${x.fam} ${x.c} ${x.notes}`.toLowerCase().includes(q));
  const to = DB.teorfs.filter(x => `${x.lid} ${x.fam} ${x.sub} ${x.gn} ${x.ft} ${x.dom} ${x.c}`.toLowerCase().includes(q));
  const lo = DB.loci.filter(x => `${x.id} ${x.c} ${x.fam} ${x.sub} ${x.gn} ${x.gc}`.toLowerCase().includes(q));
  const tr = DB.traits.filter(x => `${x.tid} ${x.sub} ${x.fam} ${x.c} ${x.tgw} ${x.tqtl}`.toLowerCase().includes(q));
  const gw = DB.gwas.filter(x => `${x.tid} ${x.rsid} ${x.target} ${x.sub}`.toLowerCase().includes(q));

  box.style.display = 'block';
  box.innerHTML = `
    <div class="sec-head">
      <h2>Matches for "${esc(q)}"</h2>
      <button class="btn btn-sm" onclick="document.getElementById('global-results').style.display='none'">Clear</button>
    </div>
    <div style="display:flex;gap:10px;flex-wrap:wrap;margin-bottom:12px;">
      <button class="btn btn-sm" onclick="switchTab('noncoding');switchRegSub('transcripts');document.getElementById('reg-q').value='${esc(q)}';renderRegSub()">Non-Coding Transcripts (${ncg.length.toLocaleString()})</button>
      <button class="btn btn-sm" onclick="switchTab('noncoding');switchRegSub('epigenome');document.getElementById('reg-q').value='${esc(q)}';renderRegSub()">Epigenome / 5mC / FIRE (${epi.length.toLocaleString()})</button>
      <button class="btn btn-sm" onclick="document.getElementById('nc-q').value='${esc(q)}';switchTab('ncorfs')">Dark ORFs (${nc.length.toLocaleString()})</button>
      <button class="btn btn-sm" onclick="switchTab('transposons');switchTeSub('loci');document.getElementById('te-q').value='${esc(q)}';renderTeSub()">TE Loci (${lo.length.toLocaleString()})</button>
      <button class="btn btn-sm" onclick="switchTab('transposons');switchTeSub('teorfs');document.getElementById('te-q').value='${esc(q)}';renderTeSub()">TE ORFs (${to.length.toLocaleString()})</button>
      <button class="btn btn-sm" onclick="switchTab('transposons');switchTeSub('traits');document.getElementById('te-q').value='${esc(q)}';renderTeSub()">Polymorphic Traits (${tr.length.toLocaleString()})</button>
      <button class="btn btn-sm" onclick="switchTab('noncoding');switchRegSub('gwas');document.getElementById('reg-q').value='${esc(q)}';renderRegSub()">GWAS &amp; QTL (${gw.length.toLocaleString()})</button>
    </div>
    ${nc.length ? `<div class="table-wrap"><table><thead><tr><th>Gene</th><th>Class</th><th>ORF</th><th class="num">Length</th><th class="num">Global %</th><th>Context</th></tr></thead><tbody>
      ${nc.slice(0, 6).map(x => `<tr class="row-click" onclick='openNcorfById("${esc(x.id)}")'><td class="mono"><strong>${esc(x.sym)}</strong></td><td>${esc(lbl(x.cls))}</td><td class="mono">${esc(x.id)}</td><td class="num">${x.aa} aa</td><td class="num">${num(x.intact)}%</td><td>${esc(x.cancer || '—')}</td></tr>`).join('')}
    </tbody></table></div>` : ''}
  `;
}
document.getElementById('global-q').addEventListener('keydown', e => { if (e.key === 'Enter') runGlobalSearch(); });

// TAB 2: NON-CODING & REGULATORY (TRANSCRIPTS, EPIGENOME, SOLO-LTRs, GWAS/QTL)
function switchRegSub(sub) {
  activeRegSub = sub;
  regPage = 1;
  document.querySelectorAll('#reg-subnav button').forEach(b => b.classList.toggle('active', b.dataset.rsub === sub));
  buildRegControls();
  renderRegSub();
}

function buildRegControls() {
  const box = document.getElementById('reg-controls');
  if (!box) return;
  if (activeRegSub === 'transcripts') {
    box.innerHTML = `
      <input id="reg-q" type="text" placeholder="Filter gene, ENSG, biotype, cancer..." oninput="regPage=1;renderRegSub()" style="min-width:230px;" />
      <select id="reg-bt" onchange="regPage=1;renderRegSub()">
        <option value="">All non-coding biotypes</option>
        <option value="lincRNA">lincRNA (132)</option>
        <option value="antisense">Antisense RNA (200)</option>
        <option value="TEC">To be experimentally confirmed (66)</option>
        <option value="sense_intronic">Sense intronic (37)</option>
        <option value="processed_pseudogene">Processed pseudogene (1,355)</option>
        <option value="unprocessed_pseudogene">Unprocessed pseudogene (122)</option>
        <option value="transcribed_processed_pseudogene">Transcribed processed pseudogene (38)</option>
      </select>
      <label><input id="reg-noribo" type="checkbox" onchange="regPage=1;renderRegSub()" /> Strictly non-coding (no Ribo-seq)</label>`;
  } else if (activeRegSub === 'epigenome') {
    box.innerHTML = `
      <input id="reg-q" type="text" placeholder="Filter locus, subfamily, gene..." oninput="regPage=1;renderRegSub()" style="min-width:230px;" />
      <select id="reg-mod" onchange="regPage=1;renderRegSub()">
        <option value="">All assays (76)</option>
        <option value="PacBio_5mC_Screen">PacBio 5mC methylation (28)</option>
        <option value="Kinnex_LongRead_RNA">Kinnex long-read RNA (26)</option>
        <option value="PacBio_5mC_127SoloLTR">Solo-LTR 5mC methylation (11)</option>
        <option value="HiC_TAD_Insulation">Hi-C TAD insulation (7)</option>
        <option value="FiberSeq_FIRE">Fiber-seq FIRE chromatin (4)</option>
      </select>`;
  } else {
    box.innerHTML = `<input id="reg-q" type="text" placeholder="Filter records..." oninput="regPage=1;renderRegSub()" style="min-width:260px;" />`;
  }
}

function renderRegSub() {
  const q = (document.getElementById('reg-q')?.value || '').trim().toLowerCase();
  const thead = document.querySelector('#reg-table thead');
  const tbody = document.querySelector('#reg-table tbody');
  let arr = [], cols = [], buildRow = null;

  if (activeRegSub === 'transcripts') {
    const bt = document.getElementById('reg-bt')?.value || '';
    const noRibo = document.getElementById('reg-noribo')?.checked;
    arr = DB.noncoding.filter(x => {
      if (bt && x.bt !== bt) return false;
      if (noRibo && x.ribo) return false;
      if (q && !`${x.sym} ${x.ensg} ${x.bt} ${x.c} ${x.top}`.toLowerCase().includes(q)) return false;
      return true;
    });
    cols = [['Transcript',''], ['Biotype',''], ['Coordinates (hg38)',''], ['Coding Status',''], ['Healthy Ceiling (GTEx)','num'], ['Top Cancer Expression','']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.className = 'row-click';
      tr.innerHTML = `<td><strong>${esc(x.sym)}</strong><span class="subtext mono">${esc(x.ensg)}</span></td>
        <td>${esc(lbl(x.bt))}</td>
        <td class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()}</td>
        <td>${x.ribo ? 'Has Ribo-seq ORF' : 'Non-coding (no Ribo-seq)'}</td>
        <td class="num">${num(x.gtex, 2)} TPM</td>
        <td style="max-width:240px;color:var(--muted);font-size:12.5px;">${esc(x.top || `${x.bc} ${x.bpct}%`)}</td>`;
      tr.onclick = () => openSheet(x.sym, `${lbl(x.bt)} · ${x.ensg}`, `
        <dl class="meta-list">
          <dt>Coordinates</dt><dd>${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${esc(x.st)}, ${x.bp.toLocaleString()} bp)</dd>
          <dt>Coding status</dt><dd>${x.ribo ? 'Overlaps GENCODE Ribo-seq ORF' : 'Strictly non-coding (no Ribo-seq ORF)'}</dd>
          <dt>GTEx max somatic</dt><dd>${num(x.gtex, 3)} TPM (${esc(x.gtis || '—')})</dd>
          <dt>GTEx testis</dt><dd>${num(x.tes, 3)} TPM</dd>
          <dt>TCGA normal p90</dt><dd>${num(x.tnorm, 3)} RPKM</dd>
          <dt>Top cancers</dt><dd>${esc(x.top || '—')}</dd>
        </dl>
        <a class="btn btn-sm" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${x.c}:${Math.max(1,x.s-500)}-${x.e+500}" target="_blank" rel="noopener">Open in UCSC Genome Browser (hg38) &nearr;</a>
      `);
      return tr;
    };
  } else if (activeRegSub === 'epigenome') {
    const mod = document.getElementById('reg-mod')?.value || '';
    arr = DB.epigenome.filter(x => {
      if (mod && x.mod !== mod) return false;
      if (q && !`${x.mod} ${x.tid} ${x.fam} ${x.sub} ${x.c} ${x.notes}`.toLowerCase().includes(q)) return false;
      return true;
    });
    cols = [['Assay / Modality',''], ['TE Trait',''], ['Subfamily',''], ['Global AF','num'], ['Effect','num'], ['FDR q-val & Notes','']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.innerHTML = `<td><strong>${esc(lbl(x.mod))}</strong></td>
        <td class="mono" style="max-width:230px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.tid)}">${esc(x.tid)}</td>
        <td class="mono">${esc(x.sub)}<span class="subtext">${esc(x.c)}:${x.pos.toLocaleString()}</span></td>
        <td class="num">${num(x.af, 3)}</td>
        <td class="num">${num(x.eff, 3)}</td>
        <td style="font-size:12.5px;color:var(--muted);">q=${esc(x.q)} · ${esc(x.notes)}</td>`;
      return tr;
    };
  } else if (activeRegSub === 'sololtr') {
    arr = DB.sololtr.filter(x => !q || `${x.lid} ${x.fam} ${x.sub} ${x.pur} ${x.c} ${x.gwas}`.toLowerCase().includes(q));
    cols = [['Solo-LTR Locus',''], ['Family / Subfamily',''], ['Classification',''], ['Length','num'], ['AF / Fst','num'], ['5mC Δ & ENCODE cCRE','']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.innerHTML = `<td class="mono"><strong>${esc(x.lid)}</strong></td><td>${esc(x.fam)} / ${esc(x.sub)}</td><td>${esc(lbl(x.pur))}</td><td class="num">${x.bp} bp</td><td class="num">${num(x.af,3)} / ${num(x.fst,3)}</td><td class="mono" style="font-size:12px;">${x.mc5 ?? '—'} · ${esc(x.ccre || '—')}</td>`;
      return tr;
    };
  } else {
    arr = DB.gwas.filter(x => !q || `${x.tid} ${x.type} ${x.sub} ${x.rsid} ${x.target} ${x.stat}`.toLowerCase().includes(q));
    cols = [['Evidence',''], ['Trait',''], ['Subfamily',''], ['Tag SNP (r²)',''], ['Target Gene / Phenotype',''], ['Detail','']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.innerHTML = `<td>${esc(lbl(x.type))}</td><td class="mono" style="max-width:210px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.tid)}">${esc(x.tid)}</td><td class="mono">${esc(x.sub)}</td><td class="mono">${esc(x.rsid)} (${num(x.r2,2)})</td><td><strong>${esc(x.target)}</strong></td><td class="mono">${esc(x.stat)}</td>`;
      return tr;
    };
  }

  document.getElementById('reg-count').textContent = `${arr.length.toLocaleString()} records`;
  thead.innerHTML = `<tr>${cols.map(([c, cl]) => `<th class="${cl}">${c}</th>`).join('')}</tr>`;
  const totalPages = Math.max(1, Math.ceil(arr.length / PAGE_SIZE));
  regPage = Math.min(regPage, totalPages);
  const slice = arr.slice((regPage - 1) * PAGE_SIZE, regPage * PAGE_SIZE);
  tbody.innerHTML = '';
  slice.forEach(x => tbody.appendChild(buildRow(x)));
  renderPager('reg-pager', regPage, totalPages, arr.length, p => { regPage = p; renderRegSub(); });
}

// TAB 3: ALL DARK ORFS (7,391)
function renderNcorfs() {
  const q = document.getElementById('nc-q').value.trim().toLowerCase();
  const track = document.getElementById('nc-track').value;
  const cls = document.getElementById('nc-cls').value;
  const poly = document.getElementById('nc-poly').checked;
  const ancGap = document.getElementById('nc-anc-gap').checked;
  const quiet = document.getElementById('nc-quiet').checked;

  filteredNcorfs = DB.ncorfs.filter(x => {
    if (track && x.track !== track) return false;
    if (cls && x.cls !== cls) return false;
    if (poly && (x.intact ?? 100) >= 95) return false;
    if (ancGap && (x.gap ?? 0) < 20) return false;
    if (quiet && (x.gtex === null || x.gtex > 0.5)) return false;
    if (q && !`${x.sym} ${x.id} ${x.ensg} ${x.c} ${x.cls} ${x.edits} ${x.cancer}`.toLowerCase().includes(q)) return false;
    return true;
  });

  document.getElementById('ncorf-count').textContent = `${filteredNcorfs.length.toLocaleString()} of ${DB.ncorfs.length.toLocaleString()} ORFs`;
  const totalPages = Math.max(1, Math.ceil(filteredNcorfs.length / PAGE_SIZE));
  ncPage = Math.min(ncPage, totalPages);
  const slice = filteredNcorfs.slice((ncPage - 1) * PAGE_SIZE, ncPage * PAGE_SIZE);

  const tb = document.getElementById('ncorf-tbody');
  tb.innerHTML = '';
  slice.forEach(x => {
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    const pops = [['AFR', x.afr], ['AMR', x.amr], ['EAS', x.eas], ['EUR', x.eur], ['SAS', x.sas]].filter(([, v]) => v != null);
    let freqHtml = '';
    if ((x.intact ?? 0) >= 99.5 && (x.gap ?? 0) < 2) {
      freqHtml = `<span class="tag-ok">Conserved (${num(x.intact)}%)</span><span class="subtext">Invariant across ancestries</span>`;
    } else if (pops.length) {
      const hi = pops.reduce((a, b) => b[1] > a[1] ? b : a);
      const lo = pops.reduce((a, b) => b[1] < a[1] ? b : a);
      const clsTag = (x.gap ?? 0) >= 20 ? 'tag-warn' : '';
      freqHtml = `<span class="${clsTag}"><strong>${num(x.intact)}%</strong> global</span><span class="subtext">${hi[0]} ${num(hi[1],0)}% · ${lo[0]} ${num(lo[1],0)}%</span>`;
    } else {
      freqHtml = `<strong>${num(x.intact)}%</strong>`;
    }
    const shortEdits = (!x.edits || x.edits === 'LoF: none | Mis: none') ? 'No coding variants' : x.edits.replace(/^LoF:\s*none\s*\|\s*/, '').replace(/\s*\|\s*Mis:\s*none$/, '');
    tr.innerHTML = `
      <td><strong>${esc(x.sym)}</strong><span class="subtext mono">${esc(x.id)} · ${esc(x.c)}</span></td>
      <td>${esc(lbl(x.cls))}<span class="subtext">${esc(lbl(x.track))}</span></td>
      <td class="num">${x.aa} aa${x.ref_aa !== x.aa ? `<span class="subtext">ref ${x.ref_aa} aa</span>` : ''}</td>
      <td>${freqHtml}</td>
      <td style="max-width:190px;">${esc(x.cancer || '—')}</td>
      <td style="max-width:220px;color:var(--muted);font-size:12.5px;" title="${esc(x.edits)}">${esc(shortEdits.slice(0, 64))}${shortEdits.length > 64 ? '…' : ''}</td>
    `;
    tr.onclick = () => openNcorfSheet(x);
    tb.appendChild(tr);
  });
  renderPager('ncorf-pager', ncPage, totalPages, filteredNcorfs.length, p => { ncPage = p; renderNcorfs(); });
}

function openNcorfById(id) { const x = DB.ncorfs.find(n => n.id === id); if (x) openNcorfSheet(x); }
function openNcorfBySymLen(sym, aa) { const x = DB.ncorfs.find(n => n.sym === sym && n.aa === aa) || DB.ncorfs.find(n => n.sym === sym); if (x) openNcorfSheet(x); }

function popBarsHtml(afr, amr, eas, eur, sas, scale100 = true) {
  return [['AFR', afr], ['AMR', amr], ['EAS', eas], ['EUR', eur], ['SAS', sas]].map(([p, v]) => {
    const pct = v == null ? 0 : (scale100 ? Number(v) : Number(v) * 100);
    return `<div class="bar-row"><span>${p}</span><div class="bar-track"><div class="bar-fill" style="width:${Math.min(100, Math.max(0, pct)).toFixed(1)}%"></div></div><span class="num">${v == null ? '—' : pct.toFixed(1) + '%'}</span></div>`;
  }).join('');
}

function openNcorfSheet(x) {
  const coord = x.s ? `${x.c}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${x.st})` : `${x.c} ${x.st}`;
  openSheet(`${x.sym} (${x.aa} aa)`, `${lbl(x.cls)} · ${lbl(x.track)} · ${x.id}`, `
    <dl class="meta-list">
      <dt>Global intact / freq</dt><dd>${num(x.intact)}% (ref-identical AA: ${num(x.refprot)}%)</dd>
      <dt>Max ancestry gap</dt><dd>${num(x.gap)}%</dd>
      <dt>Coordinates</dt><dd>${esc(coord)} ${esc(x.ensg)}</dd>
      <dt>GRCh38 -> HPRC</dt><dd>${x.ref_aa} aa -> ${x.aa} aa (${esc(x.sc)})</dd>
      <dt>GTEx max somatic</dt><dd>${x.gtex !== null ? x.gtex + ' TPM' : 'Not in GTEx v8'}${x.tis ? ' (' + esc(x.tis) + ')' : ''}</dd>
      <dt>Context</dt><dd>${esc(x.cancer || '—')}</dd>
      <dt>Variants</dt><dd>${esc(x.edits || 'Invariant')}</dd>
    </dl>
    <div style="font-size:12px;font-weight:600;color:var(--muted);margin-bottom:6px;">Superpopulation frequency (HPRC Release 2)</div>
    ${popBarsHtml(x.afr, x.amr, x.eas, x.eur, x.sas, true)}
    ${x.seq ? `
      <div style="margin-top:16px;">
        <div style="font-size:12px;font-weight:600;color:var(--muted);margin-bottom:6px;">Protein sequence (${x.seq.length} aa)</div>
        <div class="code-block">&gt;${esc(x.id)} ${esc(x.sym)}\n${esc(x.seq)}</div>
        <div style="margin-top:10px;display:flex;gap:8px;flex-wrap:wrap;">
          <button class="btn btn-sm" onclick="navigator.clipboard.writeText('${esc(x.seq)}')">Copy sequence</button>
          <a class="btn btn-primary btn-sm" href="https://dmworstell.github.io/DarkEpi/#screener?seq=${encodeURIComponent(x.seq)}&name=${encodeURIComponent(x.sym)}" target="_blank" rel="noopener">Screen in DarkEpi &nearr;</a>
        </div>
      </div>` : ''}
  `);
}

function exportNcorfsTsv() {
  const hdr = ['id','track','orf_class','sym','ensg','chrom','start','end','strand','aa_len','ref_aa','global_pct','AFR','AMR','EAS','EUR','SAS','max_gap','gtex_som_tpm','context','edits','seq'];
  const lines = [hdr.join('\t')].concat(filteredNcorfs.map(x => [x.id,lbl(x.track),x.cls,x.sym,x.ensg,x.c,x.s,x.e,x.st,x.aa,x.ref_aa,x.intact,x.afr,x.amr,x.eas,x.eur,x.sas,x.gap,x.gtex??'',x.cancer,x.edits,x.seq].join('\t')));
  dl('PanDarkDB_dark_orfs.tsv', lines.join('\n'), 'text/tab-separated-values');
}

function exportFilteredNcorfsFasta() {
  const withSeq = filteredNcorfs.filter(x => x.seq && x.seq.length >= 8);
  const txt = withSeq.map(x => `>${x.id}|${x.sym}|${x.cls}|intact=${num(x.intact)}%\n${x.seq}`).join('\n') + '\n';
  dl(`PanDarkDB_filtered_${withSeq.length}_orfs.fasta`, txt, 'text/plain');
}

// TAB 3: TRANSPOSONS (UNIFIED, INCLUDING ALL 16,013 TE ORFS)
function switchTeSub(sub) {
  activeTeSub = sub;
  tePage = 1;
  document.querySelectorAll('#tab-transposons .subnav button').forEach(b => b.classList.toggle('active', b.dataset.sub === sub));
  buildTeControls();
  renderTeSub();
}

function buildTeControls() {
  const box = document.getElementById('te-controls');
  if (activeTeSub === 'loci') {
    box.innerHTML = `
      <input id="te-q" type="text" placeholder="Search locus, subfamily, gene..." oninput="tePage=1;renderTeSub()" style="min-width:220px;" />
      <select id="te-cls" onchange="tePage=1;renderTeSub()">
        <option value="">All classes</option>
        <option value="NonLTR_Retrotransposon_LINE1">LINE-1 (5,237)</option>
        <option value="HERV_Retroviridae">HERV (4,250)</option>
        <option value="Other_Retrotransposon">Other retrotransposon (448)</option>
        <option value="LTR_Retrotransposon_Metaviridae">Metaviridae (42)</option>
        <option value="Other_LTR_Retroelement">Other LTR (11)</option>
      </select>
      <label><input id="te-poly" type="checkbox" onchange="tePage=1;renderTeSub()" /> Polymorphic only</label>
      <label><input id="te-gwas" type="checkbox" onchange="tePage=1;renderTeSub()" /> GWAS / eQTL linked</label>`;
  } else if (activeTeSub === 'teorfs') {
    box.innerHTML = `
      <input id="te-q" type="text" placeholder="Search locus, family, subfamily, feature, Pfam domain..." oninput="tePage=1;renderTeSub()" style="min-width:260px;" />
      <select id="te-cls" onchange="tePage=1;renderTeSub()">
        <option value="">All TE classes</option>
        <option value="NonLTR_Retrotransposon_LINE1">LINE-1</option>
        <option value="HERV_Retroviridae">HERV</option>
        <option value="Other_Retrotransposon">Other retrotransposon</option>
        <option value="LTR_Retrotransposon_Metaviridae">Metaviridae</option>
      </select>
      <label><input id="te-poly" type="checkbox" onchange="tePage=1;renderTeSub()" /> Polymorphic coding only</label>
      <label><input id="te-res" type="checkbox" onchange="tePage=1;renderTeSub()" /> Restored relative to GRCh38</label>`;
  } else if (activeTeSub === 'traits') {
    box.innerHTML = `
      <input id="te-q" type="text" placeholder="Search trait, subfamily, GWAS, eQTL..." oninput="tePage=1;renderTeSub()" style="min-width:230px;" />
      <select id="te-tier" onchange="tePage=1;renderTeSub()">
        <option value="">All 1KGP tag tiers</option>
        <option value="GOLD_TAG">Well-tagged (r² ≥ 0.80)</option>
        <option value="UNTAGGED">Long-read only (untagged)</option>
        <option value="ANCESTRY_SPECIFIC_TAG">Ancestry-specific tag</option>
        <option value="SUGGESTIVE_TAG">Suggestive tag</option>
      </select>
      <label>Min Fst <input id="te-fst" type="number" step="0.05" min="0" max="1" value="0" style="width:62px;" oninput="tePage=1;renderTeSub()" /></label>`;
  } else {
    box.innerHTML = `<input id="te-q" type="text" placeholder="Filter records..." oninput="tePage=1;renderTeSub()" style="min-width:260px;" />`;
  }
}

function renderTeSub() {
  const q = (document.getElementById('te-q')?.value || '').trim().toLowerCase();
  const thead = document.querySelector('#te-table thead');
  const tbody = document.querySelector('#te-table tbody');
  let arr = [], cols = [], buildRow = null;

  if (activeTeSub === 'loci') {
    const cls = document.getElementById('te-cls')?.value || '';
    const poly = document.getElementById('te-poly')?.checked;
    const gwas = document.getElementById('te-gwas')?.checked;
    arr = DB.loci.filter(x => {
      if (cls && x.cls !== cls) return false;
      if (poly && !x.nt) return false;
      if (gwas && !(x.gw || x.qtl)) return false;
      if (q && !`${x.id} ${x.fam} ${x.sub} ${x.gn} ${x.gc} ${x.c}`.toLowerCase().includes(q)) return false;
      return true;
    });
    cols = [['Locus & Gene',''], ['Coordinates (hg38)',''], ['Class / Subfamily',''], ['Presence','num'], ['Provirus / Solo-LTR','num'], ['Pfam ORFs','num']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.className = 'row-click';
      tr.innerHTML = `<td class="mono"><strong>${esc(x.id)}</strong>${x.gn ? `<span class="subtext">${esc(x.gn)}</span>` : ''}</td>
        <td class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()}</td>
        <td>${esc(lbl(x.cls))}<span class="subtext mono">${esc(x.sub)}</span></td>
        <td class="num">${(x.pf*100).toFixed(1)}%</td><td class="num">${x.prv} / ${x.sltr}</td>
        <td class="num">${x.nf}</td>`;
      tr.onclick = () => openLocusSheet(x);
      return tr;
    };
  } else if (activeTeSub === 'teorfs') {
    const cls = document.getElementById('te-cls')?.value || '';
    const poly = document.getElementById('te-poly')?.checked;
    const resOnly = document.getElementById('te-res')?.checked;
    arr = DB.teorfs.filter(x => {
      if (cls && x.cls !== cls) return false;
      if (poly && !x.poly) return false;
      if (resOnly && !(x.n_res > 0)) return false;
      if (q && !`${x.lid} ${x.fam} ${x.sub} ${x.gn} ${x.ft} ${x.dom} ${x.c}`.toLowerCase().includes(q)) return false;
      return true;
    });
    cols = [['Locus',''], ['Family / Subfamily',''], ['ORF & Domain',''], ['Length (Ref → Modal)','num'], ['Intact (754 haps)','num'], ['Divergence (Fst)','num']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.className = 'row-click';
      tr.innerHTML = `<td class="mono" style="max-width:210px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.lid)}"><strong>${esc(x.lid)}</strong>${x.gn ? `<span class="subtext">${esc(x.gn)}</span>` : ''}</td>
        <td>${esc(x.fam)}<span class="subtext mono">${esc(x.sub)}</span></td>
        <td class="mono" style="max-width:190px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.dom || '')}">${esc(x.ft)}<span class="subtext">${esc(x.dom || '—')}</span></td>
        <td class="num">${x.ref_aa} → ${x.mod_aa} aa</td>
        <td class="num">${(x.freq*100).toFixed(1)}%<span class="subtext">${x.n_int} / 754</span></td>
        <td class="num">${num(x.fst, 3)}</td>`;
      tr.onclick = () => openTeOrfSheet(x);
      return tr;
    };
  } else if (activeTeSub === 'traits') {
    const tier = document.getElementById('te-tier')?.value || '';
    const minFst = parseFloat(document.getElementById('te-fst')?.value) || 0;
    arr = DB.traits.filter(x => {
      if (tier && x.ttier !== tier) return false;
      if ((x.fst ?? 0) < minFst) return false;
      if (q && !`${x.tid} ${x.fam} ${x.sub} ${x.c} ${x.tgw} ${x.tqtl}`.toLowerCase().includes(q)) return false;
      return true;
    }).sort((a,b) => (b.fst ?? -1) - (a.fst ?? -1));
    cols = [['Trait',''], ['Type',''], ['Subfamily',''], ['Global AF','num'], ['Divergence (Fst)','num'], ['Short-Read Tagging','']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.className = 'row-click';
      const tCls = x.ttier === 'UNTAGGED' ? 'tag-danger' : (x.ttier === 'GOLD_TAG' ? 'tag-ok' : '');
      tr.innerHTML = `<td class="mono" style="max-width:250px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.tid)}"><strong>${esc(x.tid)}</strong></td>
        <td>${esc(lbl(x.cat))}</td><td class="mono">${esc(x.sub)}</td>
        <td class="num">${num(x.af, 3)}</td>
        <td class="num"><strong>${num(x.fst, 3)}</strong></td>
        <td class="${tCls}">${x.r2 != null ? 'r² = ' + x.r2.toFixed(2) : esc(lbl(x.ttier))}</td>`;
      tr.onclick = () => openTraitSheet(x);
      return tr;
    };
  } else if (activeTeSub === 'rescued') {
    arr = DB.rescued.filter(x => !q || `${x.lid} ${x.fam} ${x.sub} ${x.gn} ${x.ft} ${x.dom} ${x.c}`.toLowerCase().includes(q));
    cols = [['Locus',''], ['Family / Subfamily',''], ['Feature',''], ['Domain',''], ['GRCh38 -> Modal (Max) aa','num'], ['Intact (754)','num'], ['Rescued haps','num']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.className = 'row-click';
      tr.innerHTML = `<td class="mono"><strong>${esc(x.lid)}</strong></td><td>${esc(x.fam)} / ${esc(x.sub)}</td><td class="mono">${esc(x.ft)}</td><td class="mono">${esc(x.dom || '—')}</td><td class="num">${x.ref_aa} -> ${x.mod_aa} (${x.max_aa})</td><td class="num">${x.n_int} (${(x.freq*100).toFixed(1)}%)</td><td class="num">${x.n_res}</td>`;
      tr.onclick = () => openTeOrfSheet(x);
      return tr;
    };
  } else if (activeTeSub === 'line1') {
    arr = DB.line1.filter(x => !q || `${x.lid} ${x.sub} ${x.tier} ${x.c}`.toLowerCase().includes(q));
    cols = [['Locus',''], ['Coords',''], ['Subfamily',''], ['Status',''], ['ORF1p haps','num'], ['ORF2p haps','num'], ['AFR','num'], ['EUR','num'], ['Fst','num']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.innerHTML = `<td class="mono"><strong>${esc(x.lid)}</strong></td><td class="mono">${esc(x.c)}:${x.s.toLocaleString()}</td><td class="mono">${esc(x.sub)}</td><td>${x.tier==='FULL_DUAL_INTACT_RC'?'Dual-intact RC':lbl(x.tier)}</td><td class="num">${x.o1h} (${x.o1aa}aa)</td><td class="num">${x.o2h} (${x.o2aa}aa)</td><td class="num">${num(x.afr,2)}</td><td class="num">${num(x.eur,2)}</td><td class="num">${num(x.fst,3)}</td>`;
      return tr;
    };
  } else if (activeTeSub === 'sololtr') {
    arr = DB.sololtr.filter(x => !q || `${x.lid} ${x.fam} ${x.sub} ${x.pur} ${x.c} ${x.gwas}`.toLowerCase().includes(q));
    cols = [['Locus',''], ['Family / Subfamily',''], ['Classification',''], ['Length','num'], ['AF','num'], ['Fst','num'], ['5mC Δ','num'], ['ENCODE cCRE','']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.innerHTML = `<td class="mono"><strong>${esc(x.lid)}</strong></td><td>${esc(x.fam)} / ${esc(x.sub)}</td><td>${esc(lbl(x.pur))}</td><td class="num">${x.bp} bp</td><td class="num">${num(x.af,3)}</td><td class="num">${num(x.fst,3)}</td><td class="num">${x.mc5 ?? '—'}</td><td class="mono">${esc(x.ccre || '—')}</td>`;
      return tr;
    };
  } else if (activeTeSub === 'hml2') {
    arr = DB.hml2.filter(x => !q || `${x.id} ${x.et} ${x.c} ${x.ft} ${x.gwas}`.toLowerCase().includes(q));
    cols = [['HML-2 ID',''], ['Type',''], ['Coords (hg38)',''], ['Presence','num'], ['Provirus / Solo-LTR','num'], ['Intact ORFs',''], ['GWAS','']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.innerHTML = `<td class="mono"><strong>${esc(x.id)}</strong></td><td>${esc(lbl(x.et))}</td><td class="mono">${esc(x.c)}:${x.s.toLocaleString()}</td><td class="num">${(x.pf*100).toFixed(1)}%</td><td class="num">${x.prv} / ${x.sltr}</td><td class="mono">${esc(x.ft)}</td><td>${esc(x.gwas || '—')}</td>`;
      return tr;
    };
  } else {
    arr = DB.gwas.filter(x => !q || `${x.tid} ${x.type} ${x.sub} ${x.rsid} ${x.target} ${x.stat}`.toLowerCase().includes(q));
    cols = [['Evidence',''], ['Trait',''], ['Subfamily',''], ['Tag SNP (r²)',''], ['Target Gene / Phenotype',''], ['Detail','']];
    buildRow = x => {
      const tr = document.createElement('tr');
      tr.innerHTML = `<td>${esc(lbl(x.type))}</td><td class="mono" style="max-width:210px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(x.tid)}">${esc(x.tid)}</td><td class="mono">${esc(x.sub)}</td><td class="mono">${esc(x.rsid)} (${num(x.r2,2)})</td><td><strong>${esc(x.target)}</strong></td><td class="mono">${esc(x.stat)}</td>`;
      return tr;
    };
  }

  document.getElementById('te-count').textContent = `${arr.length.toLocaleString()} records`;
  thead.innerHTML = `<tr>${cols.map(([c, cl]) => `<th class="${cl}">${c}</th>`).join('')}</tr>`;
  const totalPages = Math.max(1, Math.ceil(arr.length / PAGE_SIZE));
  tePage = Math.min(tePage, totalPages);
  const slice = arr.slice((tePage - 1) * PAGE_SIZE, tePage * PAGE_SIZE);
  tbody.innerHTML = '';
  slice.forEach(x => tbody.appendChild(buildRow(x)));
  renderPager('te-pager', tePage, totalPages, arr.length, p => { tePage = p; renderTeSub(); });
}

function openLocusSheet(x) {
  openSheet(x.id, `${lbl(x.cls)} · ${x.fam} / ${x.sub}`, `
    <dl class="meta-list">
      <dt>Coordinates</dt><dd>${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${esc(x.st)})</dd>
      <dt>Presence (754)</dt><dd>${(x.pf*100).toFixed(2)}% (${x.np}/${x.nh})</dd>
      <dt>Provirus / Solo-LTR</dt><dd>${x.prv} / ${x.sltr} (multi-copy: ${x.mc})</dd>
      <dt>Pfam ORFs</dt><dd>${x.nf} (${esc(x.ft || 'none')})</dd>
      <dt>Gene overlap</dt><dd>${esc(x.gn || x.gc || 'Intergenic')}</dd>
      <dt>Top Fst / 1KGP r²</dt><dd>${num(x.fst, 3)} / ${num(x.r2, 3)}</dd>
    </dl>
    <a class="btn btn-sm" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${x.c}:${Math.max(1,x.s-500)}-${x.e+500}" target="_blank" rel="noopener">Open in UCSC Genome Browser (hg38) &nearr;</a>
  `);
}

function openTeOrfSheet(x) {
  openSheet(`${x.lid} · ${x.ft}`, `${lbl(x.cls)} · ${x.fam} / ${x.sub}`, `
    <dl class="meta-list">
      <dt>Coordinates</dt><dd>${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${esc(x.st)})</dd>
      <dt>Pfam domain</dt><dd>${esc(x.dom || '—')}</dd>
      <dt>GRCh38 -> Modal (Max)</dt><dd>${x.ref_aa} aa -> ${x.mod_aa} aa (max ${x.max_aa} aa)</dd>
      <dt>Intact haplotypes</dt><dd>${x.n_int} / 754 (${(x.freq*100).toFixed(2)}%)</dd>
      <dt>Restored / Lost haps</dt><dd>${x.n_res} restored${x.n_lost !== undefined ? ` / ${x.n_lost} lost` : ''}</dd>
      <dt>Hudson Fst</dt><dd>${num(x.fst, 3)}</dd>
      <dt>Gene overlap</dt><dd>${esc(x.gn || 'Intergenic')}</dd>
    </dl>
    <div style="font-size:12px;font-weight:600;color:var(--muted);margin-bottom:6px;">Superpopulation intact frequency (754 HPRC haplotypes)</div>
    ${popBarsHtml(x.afr, x.amr, x.eas, x.eur, x.sas, false)}
    <div style="margin-top:14px;">
      <a class="btn btn-sm" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${x.c}:${Math.max(1,x.s-500)}-${x.e+500}" target="_blank" rel="noopener">Open in UCSC Genome Browser (hg38) &nearr;</a>
    </div>
  `);
}

function openTraitSheet(x) {
  openSheet(x.tid, `${lbl(x.cat)} · ${x.fam} / ${x.sub}`, `
    <dl class="meta-list">
      <dt>Coordinates</dt><dd>${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()}</dd>
      <dt>Global AF / MAF</dt><dd>${num(x.af, 3)} / ${num(x.maf, 3)} (n=${x.nh})</dd>
      <dt>Hudson Fst</dt><dd>${num(x.fst, 3)} (max pairwise ${num(x.mfst, 3)}, ${esc(x.fpair)})</dd>
      <dt>Autosomal HWE P</dt><dd>${esc(x.hwe)}</dd>
      <dt>1KGP 30× tag</dt><dd>${esc(x.tag || 'Untagged')} (${esc(lbl(x.ttier))}, r²=${num(x.r2, 2)})</dd>
      <dt>Allele definition</dt><dd>${esc(x.def)}</dd>
      ${x.tgw ? `<dt>GWAS</dt><dd>${esc(x.tgw)}</dd>` : ''}
      ${x.tqtl ? `<dt>MAGE QTL</dt><dd>${esc(x.tqtl)}</dd>` : ''}
    </dl>
    <div style="font-size:12px;font-weight:600;color:var(--muted);margin-bottom:6px;">Superpopulation allele frequency (754 HPRC haplotypes)</div>
    ${popBarsHtml(x.afr, x.amr, x.eas, x.eur, x.sas, false)}
  `);
}

// TAB 4: FASTA BUILDER
function updateFastaPreview() {
  const a1 = document.getElementById('fb-a1').checked;
  const a2 = document.getElementById('fb-a2').checked;
  const b = document.getElementById('fb-b').checked;
  const alt = document.getElementById('fb-alt').checked;
  const k113 = document.getElementById('fb-k113').checked;
  const minAa = parseInt(document.getElementById('fb-minaa').value, 10) || 8;
  const gf = document.getElementById('fb-gene').value.trim().toLowerCase();

  filteredFasta = DB.fasta.filter(r => {
    const id = r.id;
    const ok = (a1 && id.startsWith('HPRC_A1|')) || (a2 && id.startsWith('HPRC_A2|')) ||
               (b && (id.startsWith('GENC_B|') || id.startsWith('NUORF_B|') || id.startsWith('POSCTRL|'))) ||
               (alt && id.startsWith('HPRC_ALT|')) || (k113 && id.includes('HERV-K113'));
    return ok && r.seq.length >= minAa && (!gf || `${r.id} ${r.desc}`.toLowerCase().includes(gf));
  });
  document.getElementById('fb-count').textContent = filteredFasta.length;
  const prev = filteredFasta.slice(0, 10).map(r => `>${r.id} ${r.desc}\n${r.seq}`).join('\n');
  document.getElementById('fb-preview').textContent = prev + (filteredFasta.length > 10 ? `\n\n# ... ${filteredFasta.length - 10} additional sequences` : '');
}

function downloadCustomFasta() {
  dl(`PanDarkDB_HPRC_${filteredFasta.length}seqs.fasta`, filteredFasta.map(r => `>${r.id} ${r.desc}\n${r.seq}`).join('\n') + '\n', 'text/plain');
}
function downloadCustomManifest() {
  dl(`PanDarkDB_HPRC_${filteredFasta.length}seqs.tsv`, ['id\tlen_aa\tdesc\tseq'].concat(filteredFasta.map(r => `${r.id}\t${r.seq.length}\t${r.desc}\t${r.seq}`)).join('\n'), 'text/tab-separated-values');
}

function renderPager(elId, page, totalPages, totalRows, onGo) {
  const el = document.getElementById(elId);
  el.innerHTML = `<span>Page ${page} of ${totalPages} (${totalRows.toLocaleString()} rows)</span>
    <div style="display:flex;gap:6px;">
      <button class="btn btn-sm" ${page <= 1 ? 'disabled' : ''} id="${elId}-p">Previous</button>
      <button class="btn btn-sm" ${page >= totalPages ? 'disabled' : ''} id="${elId}-n">Next</button>
    </div>`;
  if (page > 1) document.getElementById(`${elId}-p`).onclick = () => onGo(page - 1);
  if (page < totalPages) document.getElementById(`${elId}-n`).onclick = () => onGo(page + 1);
}

function openSheet(title, sub, html) {
  document.getElementById('sheet-title').textContent = title;
  document.getElementById('sheet-sub').textContent = sub;
  document.getElementById('sheet-body').innerHTML = html;
  document.getElementById('backdrop').classList.add('open');
  document.getElementById('sheet').classList.add('open');
}
function closeSheet() {
  document.getElementById('backdrop').classList.remove('open');
  document.getElementById('sheet').classList.remove('open');
}
document.addEventListener('keydown', e => { if (e.key === 'Escape') closeSheet(); });
function dl(name, txt, mime) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([txt], { type: mime }));
  a.download = name; a.click(); URL.revokeObjectURL(a.href);
}

init();
