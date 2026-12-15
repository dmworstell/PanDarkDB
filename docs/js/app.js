// PanDarkDB — Human Pangenome Variation of Dark-Genome & Transposon Elements
const DB = {
  unified: [], fasta: [], donors: [], gwasAll: [], hapDiv: null,
  cytobands: [], cytoByName: {},
  traitsByLocus: {}, orfsByLocus: {}, epiByLocus: {}, gwasByLocus: {}, l1ByLocus: {},
  byUid: {},
  subfamSummary: [], tfSummary: [], suggestItems: [],
};

const PAGE_SIZE = 50;
let lookupMode = 'single';
let lookupHitsAll = [];
let lookupHits = [];
let lookupUnmatched = [];
let lookupSubFilter = 'all';
let lookupPage = 1;
let browseView = 'elements'; // 'elements' | 'subfam' | 'tf'
let browseHits = [];
let bPage = 1;
let donorHits = [];
let dPage = 1;
let featuredPicks = [];
let filteredFasta = [];
let currentSheetUid = '';
let lastFetchedDna = { header: '', seq: '', filename: '', primer3: '' };
const compareMap = new Map();

const SORT_STATE = {
  featured: { col: 'var', dir: 1 },
  lookup:   { col: 'var', dir: 1 },
  browse:   { col: 'var', dir: 1 },
  subfam:   { col: 'total', dir: -1 },
  tf:       { col: 'total', dir: -1 },
  donors:   { col: 'herv_orf', dir: -1 },
};

// Sort indicators are rendered via CSS triangles on .sort-ico (.sort-asc / .sort-desc)

const EXAMPLE_SETS = {
  hml2_1q22: { mode: 'single', text: 'HML-2 1q22' },
  arrays: {
    mode: 'batch',
    text: 'HML-2_7p22.1\nHML-2_1p31.1b\nHML-2_21p13\nHML-2_15p13a\nHML-2_12q24.33\nHML-2_13p13',
  },
  alu_sva_reg: {
    mode: 'batch',
    text: 'chr20-34205640-INS-329\nchr16-67479903-DEL-318\nchr2-101740139-DEL-315\nchr20-38423497-INS-3701\nchr12-66133856-DEL-2241',
  },
  rna_te: {
    mode: 'batch',
    text: 'BANCR\nUCA1\nHULC\nLINC-ROR\nLINC00520\nPVT1\nhsa-mir-4727\nhsa-mir-1302-2\nhsa-mir-548b',
  },
  hml2_t1_t2: {
    mode: 'batch',
    text: 'HML-2_1q22\nHML-2_7p22.1\nK113\nHML-2_22q11.21\nHML-2_3q27.2\nHML-2_11q22.1',
  },
  bed: {
    mode: 'batch',
    text: 'chr1\t155625000\t155636000\tHML2_1q22_region\nchr15\t63080000\t63085000\tHML2_15q22_sQTL\nchr5\t119680000\t119695000\tL1HS_5q23',
  },
  gwas: {
    mode: 'batch',
    text: 'rs12030596\nrs1952527\nrs821400\nrs11264734',
  },
};

function esc(s) {
  return String(s ?? '').replace(/[&<>"']/g, m => ({ '&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;' }[m]));
}

function trimText(s, max = 50) {
  const str = String(s || '').trim();
  if (str.length <= max) return str;
  const cut = str.slice(0, max);
  const sp = cut.lastIndexOf(' ');
  return (sp > max * 0.55 ? cut.slice(0, sp) : cut).replace(/[.,;:\s]+$/, '') + '…';
}

let activeLookupMode = false;

function bi(name, sz = 13) {
  return `<svg class="bi" width="${sz}" height="${sz}" aria-hidden="true"><use href="#bi-${name}"></use></svg>`;
}

function decodeExons(s0, relEx) {
  if (!Array.isArray(relEx) || !relEx.length) return null;
  const base = Number(s0) || 0;
  return relEx.map(pair => [base + pair[0], base + pair[0] + pair[1] - 1]);
}

function goHome() {
  closeSheet();
  toggleBatchDrawer(false);
  activeLookupMode = false;
  document.getElementById('lookup-results').style.display = 'none';
  document.getElementById('single-q').value = '';
  setBrowseView('elements', false);
  resetBrowseFilters(false);
  switchTab('browse');
  window.scrollTo({ top: 0, behavior: 'smooth' });
}

function switchTab(id) {
  if (id === 'lookup') id = 'browse';
  document.querySelectorAll('.nav-btn').forEach(b => b.classList.toggle('active', b.dataset.tab === id));
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.toggle('active', p.id === `tab-${id}`));
  if (!window.location.hash.startsWith(`#${id}?`)) window.location.hash = id;
  if (id === 'browse') {
    if (activeLookupMode) renderLookupPage();
    else renderBrowse();
  }
  if (id === 'donors') renderDonors();
}
document.querySelectorAll('.nav-btn').forEach(b => b.addEventListener('click', () => switchTab(b.dataset.tab)));

function toggleBatchDrawer(force) {
  const box = document.getElementById('lookup-batch-box');
  const btn = document.getElementById('btn-toggle-batch');
  if (!box) return;
  const open = typeof force === 'boolean' ? force : box.style.display === 'none';
  box.style.display = open ? 'block' : 'none';
  if (btn) btn.classList.toggle('active', open);
  lookupMode = open ? 'batch' : 'single';
  if (open) document.getElementById('batch-q')?.focus();
}

function setLookupMode(mode) {
  lookupMode = mode;
  toggleBatchDrawer(mode === 'batch');
}

function handleHeaderSearchInput() {
  updateSuggest();
  const val = document.getElementById('single-q').value.trim();
  if (!val && activeLookupMode && lookupMode === 'single') {
    clearLookup();
  }
}

function runHeaderSearch() {
  const val = document.getElementById('single-q').value.trim();
  if (!document.getElementById('tab-browse').classList.contains('active')) switchTab('browse');
  if (!val) { clearLookup(); return; }
  if (browseView !== 'elements') setBrowseView('elements', false);
  lookupMode = 'single';
  toggleBatchDrawer(false);
  runLookup();
}

async function fetchJsonMaybeGz(path) {
  const sep = path.includes('?') ? '&' : '?';
  const res = await fetch(`${path}${sep}v=4.0`);
  if (!res.ok) throw new Error(`HTTP ${res.status} loading ${path}`);
  const buf = await res.arrayBuffer();
  const u8 = new Uint8Array(buf);
  if (u8.length >= 2 && u8[0] === 0x1f && u8[1] === 0x8b) {
    const ds = new DecompressionStream('gzip');
    const txt = await new Response(new Blob([u8]).stream().pipeThrough(ds)).text();
    return JSON.parse(txt);
  }
  return JSON.parse(new TextDecoder().decode(u8));
}

function indexCytobands(arr) {
  const byChr = {};
  const byName = {};
  arr.forEach(b => {
    (byChr[b[0]] ||= []).push(b);
    byName[b[3].toLowerCase()] = b;
  });
  DB.cytobands = byChr;
  DB.cytoByName = byName;
}

function findBand(chrom, pos) {
  const list = DB.cytobands[chrom];
  if (!list || !pos) return '';
  let lo = 0, hi = list.length - 1;
  while (lo <= hi) {
    const mid = (lo + hi) >> 1;
    const b = list[mid];
    if (pos < b[1]) hi = mid - 1;
    else if (pos >= b[2]) lo = mid + 1;
    else return b[3];
  }
  return '';
}

function popExtremes(afr, amr, eas, eur, sas, isPct100 = true) {
  const vals = [['AFR', afr], ['AMR', amr], ['EAS', eas], ['EUR', eur], ['SAS', sas]]
    .filter(([, v]) => v != null && !Number.isNaN(Number(v)))
    .map(([k, v]) => [k, isPct100 ? Number(v) : Number(v) * 100]);
  if (vals.length < 2) return { hi: '', lo: '', delta: '', text: '' };
  vals.sort((a, b) => b[1] - a[1]);
  const hi = vals[0], lo = vals[vals.length - 1];
  const d = hi[1] - lo[1];
  return {
    hi: `${hi[0]} ${hi[1].toFixed(1)}%`,
    lo: `${lo[0]} ${lo[1].toFixed(1)}%`,
    delta: d.toFixed(1),
    text: d >= 8 ? `${hi[0]} ${Math.round(hi[1])}% vs. ${lo[0]} ${Math.round(lo[1])}%` : '',
  };
}

function popDeltaText(afr, amr, eas, eur, sas, isPct100 = true) {
  return popExtremes(afr, amr, eas, eur, sas, isPct100).text;
}

function statusDot(tier, label) {
  const cls = tier === 'nonref' ? 'st-accent' : (tier === 'divergent' || tier === 'variable' ? 'st-warn' : (tier === 'conserved' ? 'st-ok' : 'st-muted'));
  return `<span class="status-txt ${cls}">${esc(label)}</span>`;
}

function ccreHuman(code) {
  if (!code) return '';
  const mp = {
    PLS: 'Promoter · PLS',
    pELS: 'Proximal enhancer · pELS',
    dELS: 'Distal enhancer · dELS',
    'DNase-H3K4me3': 'Poised regulatory',
    'CTCF-only': 'CTCF insulator',
    CTCF: 'CTCF-bound',
    'CTCF-bound': 'CTCF-bound',
  };
  return code.split(',').map(t => mp[t.trim()] || t.trim()).join(' · ');
}

function ccreSearchTerms(code) {
  if (!code) return '';
  const out = ['ccre', 'encode', code.toLowerCase()];
  if (code.includes('PLS')) out.push('promoter pls');
  if (code.includes('pELS') || code.includes('dELS')) out.push('enhancer els');
  if (code.includes('CTCF')) out.push('ctcf insulator');
  return out.join(' ');
}

function regContextText(ccre, tfbs, ntf, fallback) {
  const parts = [];
  if (ccre) parts.push(ccre.replace(/,/g, ', '));
  if (ntf > 0) {
    const t2 = (tfbs || '').split(',').slice(0, 2).filter(Boolean).join(', ');
    parts.push(`${ntf} TF${ntf === 1 ? '' : 's'}${t2 ? ': ' + t2 : ''}`);
  }
  if (fallback && parts.length < 2) parts.push(fallback);
  return parts.join(' · ') || fallback || '—';
}

function formatRoutesSummary(rt, pt) {
  if (!rt || !rt.n) return '';
  const p = [];
  if (rt.gag) p.push(`Gag ${rt.gag}/${rt.n}`);
  if (rt.gag_pro) p.push(`Gag-Pro ${rt.gag_pro}/${rt.n}`);
  if (rt.gag_pro_pol) p.push(`Gag-Pro-Pol ${rt.gag_pro_pol}/${rt.n}`);
  if (pt === 'Type 1' && rt.gag_pro_pol_env) p.push(`Gag-Pro-Pol-Env ${rt.gag_pro_pol_env}/${rt.n}`);
  if (pt === 'Type 1' && rt.t1_env) p.push(`Type 1 Env (theoretical) ${rt.t1_env}/${rt.n}`);
  if (pt === 'Type 2' && rt.env) p.push(`Env ${rt.env}/${rt.n}`);
  if (pt === 'Type 2' && rt.rec) p.push(`Rec ${rt.rec}/${rt.n}`);
  if (pt === 'Type 1' && rt.np9) p.push(`Np9 ${rt.np9}/${rt.n}`);
  return p.join('; ');
}

function cleanClassLabel(cls) {
  const map = {
    NonLTR_Retrotransposon_LINE1: 'LINE-1',
    HERV_Retroviridae: 'HERV',
    Other_Retrotransposon: 'Retrotransposon',
    LTR_Retrotransposon_Metaviridae: 'Metaviridae LTR',
    HERV_SOLO_LTR: 'Polymorphic solo-LTR',
    HERV_PROVIRUS: 'Polymorphic provirus',
    HERV_RESCUED_ORF: 'Restored HERV ORF',
    HERV_CODING_POLY: 'Polymorphic HERV ORF',
    HERV_POLYMORPHIC_ENV: 'Polymorphic Env ORF',
    LINE1_ACTIVE_RC: 'Active LINE-1',
    LINE1_RESCUED_ORF: 'Restored LINE-1 ORF',
    LINE1_INTACT_POLY: 'Polymorphic LINE-1 ORF',
    OTHER_TE_CODING_POLY: 'Polymorphic TE ORF',
    OTHER_TE_RESCUED_ORF: 'Restored TE ORF',
    METAVIRIDAE_CODING_POLY: 'Polymorphic Metaviridae ORF',
    NOVEL_HPRC_ORF: 'Non-reference',
    EXTENDED_HPRC_ORF: 'Extended non-ref',
    FUSED_HPRC_ORF: 'Fused non-ref',
    RESTORED_HPRC_ORF: 'Restored non-ref',
    processed_transcript: 'Processed transcript',
    processed_pseudogene: 'Processed pseudogene',
    unprocessed_pseudogene: 'Unprocessed pseudogene',
    transcribed_processed_pseudogene: 'Transcribed processed pseudogene',
    transcribed_unprocessed_pseudogene: 'Transcribed unprocessed pseudogene',
    transcribed_unitary_pseudogene: 'Transcribed unitary pseudogene',
    translated_processed_pseudogene: 'Translated pseudogene',
    unitary_pseudogene: 'Unitary pseudogene',
    lincRNA: 'lncRNA',
    lncRNA: 'lncRNA',
    antisense: 'Antisense RNA',
    sense_intronic: 'Intronic ncRNA',
    TEC: 'Uncharacterized RNA',
    PacBio_5mC_Screen: '5mC methylation',
    PacBio_5mC_127SoloLTR: 'Solo-LTR 5mC',
    Kinnex_LongRead_RNA: 'Long-read RNA',
    HiC_TAD_Insulation: 'Hi-C TAD boundary',
    FiberSeq_FIRE: 'FIRE accessibility',
    hml2_nonref_scan: 'Non-ref insertion',
    provirus: 'Provirus',
    HML2_PROVIRUS: 'Provirus',
    solo_ltr: 'Solo-LTR',
    HML2_SOLO_LTR: 'Solo-LTR',
    empty_site: 'Empty in GRCh38',
    tandem_array: 'Tandem array',
    array_bucket: 'Array bucket',
    FULL_DUAL_INTACT_RC: 'Dual-intact active L1',
    DUAL_INTACT_PARTIAL: 'Dual-intact partial L1',
    SINGLE_ORF_INTACT: 'Single-ORF L1',
    GWAS_GOLD_5e8: 'GWAS',
    MAGE_sQTL_GOLD: 'MAGE sQTL',
    MAGE_eQTL_GOLD: 'MAGE eQTL',
    DIRECT_MAGE_cis_eQTL: 'Direct cis-eQTL',
  };
  return map[cls] || String(cls || 'Dark locus').replace(/_/g, ' ');
}

const TCGA_NAME = {
  SKCM: 'Melanoma', LAML: 'AML', HNSC: 'Head & Neck', ESCA: 'Esophageal',
  COAD: 'Colorectal', READ: 'Rectal', STAD: 'Stomach', LUAD: 'Lung adeno', LUSC: 'Lung sq.',
  UVM: 'Uveal melanoma', LIHC: 'Liver HCC', CHOL: 'Bile duct', OV: 'Ovarian', BRCA: 'Breast',
  THYM: 'Thymoma', DLBC: 'Lymphoma', UCS: 'Uterine', UCEC: 'Endometrial', CESC: 'Cervical',
  GBM: 'Glioblastoma', LGG: 'Glioma', BLCA: 'Bladder', PAAD: 'Pancreatic', PRAD: 'Prostate',
  KIRC: 'Kidney cc', KIRP: 'Kidney pap', KICH: 'Kidney ch',
  THCA: 'Thyroid', SARC: 'Sarcoma', TGCT: 'Testicular', MESO: 'Mesothelioma',
  ACC: 'Adrenocortical', PCPG: 'Pheochromocytoma',
};
const CANCER_SYNONYMS = {
  COAD: 'colorectal cancer crc colon gi gastrointestinal',
  READ: 'colorectal cancer crc rectal rectum gi gastrointestinal',
  GBM:  'glioblastoma gbm brain cns glioma cancer',
  LGG:  'glioma lgg brain cancer',
  LAML: 'aml laml acute myeloid leukemia blood heme cancer',
  LIHC: 'liver hcc hepatocellular carcinoma lihc gi hepatobiliary cancer',
  CHOL: 'cholangiocarcinoma bile duct chol gi hepatobiliary cancer',
  PAAD: 'pancreatic pdac pancreas paad gi cancer',
  SKCM: 'melanoma skcm skin cutaneous cancer',
  UVM:  'uveal ocular melanoma uvm eye cancer',
  HNSC: 'head neck hnscc hnsc oral squamous cancer',
  LUAD: 'lung nsclc adenocarcinoma luad thoracic cancer',
  LUSC: 'lung nsclc squamous lusc thoracic cancer',
  BRCA: 'breast brca mammary cancer',
  OV:   'ovarian ov ovary gyn cancer',
  ESCA: 'esophageal esophagus esca gi cancer',
  STAD: 'stomach gastric stad gi cancer',
  BLCA: 'bladder urothelial blca gu cancer',
  UCEC: 'uterine endometrial ucec gyn cancer',
  UCS:  'uterine carcinosarcoma ucs gyn cancer',
  CESC: 'cervical cervix cesc gyn cancer',
  PRAD: 'prostate prad gu cancer',
  KIRC: 'kidney renal rcc clear cell kirc gu cancer',
  KIRP: 'kidney renal rcc papillary kirp gu cancer',
  KICH: 'kidney renal chromophobe kich gu cancer',
  DLBC: 'lymphoma dlbcl dlbc heme blood cancer',
  THYM: 'thymoma thymic thym cancer',
  THCA: 'thyroid thca endocrine cancer',
  SARC: 'sarcoma sarc soft tissue cancer',
  TGCT: 'testicular germ cell tgct cancer',
  MESO: 'mesothelioma meso pleural thoracic cancer',
  ACC:  'adrenocortical adrenal acc endocrine cancer',
  PCPG: 'pheochromocytoma paraganglioma pcpg cancer',
};
function expandCancerSearch(s) {
  if (!s) return '';
  const codes = String(s).match(/\b[A-Z]{2,4}\b/g) || [];
  const out = new Set();
  codes.forEach(c => { if (CANCER_SYNONYMS[c]) out.add(CANCER_SYNONYMS[c]); });
  return [...out].join(' ');
}
function cleanCancerText(s) {
  if (!s) return '';
  return s.replace(/\(p90=[^)]+\)/g, '').replace(/\b([A-Z]{2,4}):(\d+(?:\.\d+)?)%/g, (_, c, p) => `${TCGA_NAME[c] || c} ${Math.round(Number(p))}%`).replace(/;\s*/g, ', ').trim();
}

// Retrovirologically accurate HML-2 ORF labels (no bogus pol-env; pol has no AUG start)
function formatOrfLabel(o, parentPt) {
  const pt = o.pt || parentPt || '';
  if (o.ft === 'env' && pt === 'Type 1') {
    const spansPol = /(RVT_1|RNase_H|Integrase|IN_DBD_C)/.test(o.dom || '');
    return {
      title: spansPol ? 'Gag-Pro-Pol-Env frame' : 'Δ292 Env frame',
      note: spansPol
        ? 'Requires Gag-Pro-Pol frameshift; Δ292 deletes canonical Env start'
        : 'Δ292 deletes canonical Env start and Rec exon 1',
    };
  }
  if (o.ft === 'env' && pt === 'Type 2') {
    return { title: 'Env', note: 'Canonical Type 2 Env' };
  }
  if (o.ft === 'pol' && o.cls === 'HERV_Retroviridae') {
    return { title: 'Pol', note: 'Translated via Gag-Pro-Pol frameshift' };
  }
  return { title: o.ft, note: '' };
}

function buildUnifiedIndex(ncorfs, noncoding, loci, teorfs, traits, sololtr, epigenome, gwas, hml2, line1, meis, mirnas, lncrnas, pseudos) {
  const traitsByLoc = {};
  const topTraitByLoc = {};
  traits.forEach(t => {
    (traitsByLoc[t.lid] ||= []).push(t);
    if (!topTraitByLoc[t.lid] || (t.fst ?? 0) > (topTraitByLoc[t.lid].fst ?? 0)) topTraitByLoc[t.lid] = t;
  });
  DB.traitsByLocus = traitsByLoc;

  const orfsByLoc = {};
  teorfs.forEach(o => { (orfsByLoc[o.lid] ||= []).push(o); });
  DB.orfsByLocus = orfsByLoc;

  const gwasByLoc = {};
  gwas.forEach(g => {
    const lid = (g.tid || '').split('::')[0];
    if (lid) (gwasByLoc[lid] ||= []).push(g);
  });
  DB.gwasByLocus = gwasByLoc;
  DB.gwasAll = gwas;

  const epiByLoc = {};
  epigenome.forEach(e => { (epiByLoc[e.tid.split('::')[0]] ||= []).push(e); });
  DB.epiByLocus = epiByLoc;

  const l1ByLoc = {};
  line1.forEach(l => { l1ByLoc[l.lid] = l; });
  DB.l1ByLocus = l1ByLoc;

  const unified = [];
  const hml2Ids = new Set();

  // 0. HML-2 Reference, Polymorphic & Tandem Array / CNV Elements (349)
  hml2.forEach(x => {
    hml2Ids.add(x.id);
    const band = (x.s > 0 ? findBand(x.c, x.s) : '') || (x.loc ? x.loc.replace(/^HML-2_/, '').replace(/_.*$/, '') : '');
    const tr = topTraitByLoc[x.id];
    const gList = gwasByLoc[x.id] || [];
    const cnv = x.cnv || null;
    const rt = x.routes || null;
    const hasCnv = Boolean(cnv && (cnv.mc > 0 || cnv.max_cp > 1));
    const isArray = Boolean(cnv && (cnv.mc >= 5 || cnv.max_cp >= 3 || (cnv.dist && cnv.dist.length > 0)));
    const pf = (x.pf ?? 0) * 100;
    const isEmptyRef = x.et === 'empty_site' || x.src === 'HPRC_R3_netnew' || x.src === 'NOVEL_NONREF_LTR5_HS_SOLO_LTR' || (x.src === 'HML2_CURATED_S5' && x.s === 0);
    const isPoly = hasCnv || (pf > 0.5 && pf < 98.5) || (x.prv > 0 && x.sltr > 0) || Boolean(tr);
    const fst = tr ? (tr.fst ?? x.fst ?? 0) : (x.fst ?? 0);

    let varTier = isEmptyRef ? 'nonref' : (fst >= 0.14 ? 'divergent' : (isPoly ? 'variable' : 'conserved'));
    let varLabel = isEmptyRef ? (x.src === 'HML2_CURATED_S5' ? 'CHM13 / Array CNV' : 'Absent from GRCh38')
      : (isArray ? 'Tandem array / CNV' : (fst >= 0.14 ? 'Ancestry-divergent' : (hasCnv ? 'Copy-number variable' : (isPoly ? 'Polymorphic' : 'Fixed / conserved'))));
    if (isArray && varTier === 'conserved') varTier = 'variable';

    const pDelta = tr
      ? popDeltaText(tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false)
      : popDeltaText(x.afr, null, x.eas, x.eur, null, false);

    let how = '';
    if (isArray && cnv) {
      const scopeTag = cnv.scope !== 'physical_locus' ? 'Array bucket' : 'Tandem array';
      how = `${scopeTag}: ${cnv.mc}/${cnv.el || cnv.kn} multi-copy haps, up to ${cnv.max_cp}x`;
    } else if (isEmptyRef && x.src !== 'HML2_CURATED_S5') {
      how = `Non-ref insertion in ${pf.toFixed(1)}% of haps (${x.np}/${x.nh})` + (pDelta ? ` · ${pDelta}` : '');
    } else if (x.prv > 0 && x.sltr > 0) {
      how = `${x.prv} provirus vs. ${x.sltr} solo-LTR haps` + (hasCnv ? ` · ${cnv.mc} multi-copy` : '') + (pDelta ? ` · ${pDelta}` : '');
    } else if (tr) {
      how = `${cleanClassLabel(tr.cat)} · ${Math.round((tr.af ?? 0) * 100)}% global` + (pDelta ? ` · ${pDelta}` : '');
    } else if (rt && rt.gag_pro_pol_env > 0) {
      how = `Type 1 provirus · Gag-Pro-Pol-Env intact in ${rt.gag_pro_pol_env}/${rt.n} haps · Np9 ${rt.np9}/${rt.n}`;
    } else if (rt && rt.gag_pro_pol > 0) {
      how = `${x.pt || 'Provirus'} · Gag-Pro-Pol ${rt.gag_pro_pol}/${rt.n}` + (rt.env ? ` · Env ${rt.env}/${rt.n}` : '');
    } else if (cnv && cnv.obs) {
      how = trimText(cnv.obs, 92);
    } else {
      how = `Present in ${Math.round(pf)}% of haplotypes · ${cleanClassLabel(x.et).toLowerCase()}` + (pDelta ? ` · ${pDelta}` : '');
    }

    const ccre = x.ccre || '';
    const tfbs = x.tfbs || '';
    const ntf = x.ntf || 0;
    const rna = x.rna || '';
    const gwasTxt = x.gwas || (tr && tr.tgw) || (gList[0] ? `${gList[0].target} ${gList[0].rsid}` : '');
    let fallbackNote = gwasTxt ? `GWAS: ${trimText(gwasTxt, 44)}`
      : (rna ? `Overlaps ${trimText(rna, 42)}`
      : (isArray ? `Max ${cnv.max_cp}x/hap`
      : (rt && rt.gag_pro_pol_env ? `Gag-Pro-Pol-Env · Np9`
      : (tr && tr.ttier === 'UNTAGGED' ? 'Long-read only' : (tr && tr.r2 != null ? `Tag SNP r²=${tr.r2.toFixed(2)}` : cleanClassLabel(x.et))))));
    const note = regContextText(ccre, tfbs, ntf, fallbackNote);

    const canonicalShort = x.loc ? x.loc.replace(/^HML-2_/, '') : '';
    const firstAlias = x.alias ? x.alias.split(',')[0].trim() : '';
    let displayName = x.id;
    if (x.loc && firstAlias) displayName = `HML-2 ${canonicalShort} · ${firstAlias}`;
    else if (x.loc) displayName = `HML-2 ${canonicalShort}`;

    let typeSub = cleanClassLabel(x.et);
    if (x.pt === 'Type 1') typeSub = isArray ? 'Type 1 · Np9 · Array' : 'Type 1 · Np9';
    else if (x.pt === 'Type 2') typeSub = isArray ? 'Type 2 · Rec · Env · Array' : 'Type 2 · Rec · Env';

    const rsids = gList.map(g => g.rsid).filter(Boolean).join(' ');
    const gwasTargets = gList.map(g => g.target).filter(Boolean).join(' ');
    const ptSearch = x.pt === 'Type 1' ? 'type1 type 1 delta292 d292 np9 gag-pro-pol-env gag-pro-pol gag-pro frameshift' : (x.pt === 'Type 2' ? 'type2 type 2 rec canonical env gag-pro-pol gag-pro frameshift' : 'solo-ltr noncoding');
    const cnvSearch = hasCnv ? `cnv copy number multi-copy multicopy duplication ${isArray ? 'array tandem acrocentric' : ''}` : '';
    const teleNames = x.loc ? `${x.loc} ${x.loc.replace('HML-2_', 'HML2_')} ${x.loc.replace('HML-2_', 'HERVK_')} ${canonicalShort}` : '';

    unified.push({
      uid: `hml2:${x.id}`, cat: 'herv', band,
      name: displayName, subId: displayName !== x.id ? x.id : (x.alias || cleanClassLabel(x.et)),
      chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
      refGenome: isEmptyRef ? (x.chm13 ? 'T2T-CHM13 / HPRC' : 'Absent from GRCh38') : 'GRCh38',
      chm13: x.chm13 || '', uniprot: x.up || '', ensg: '', tx: '',
      origin: x.src === 'HML2_CURATED_S5' ? 'HML-2 artifact-filtered pangenome catalog · Table S5' : 'HPRC Release 2+3 pangenome & HML-2 Type 1/2 catalog',
      typeLabel: 'HERV-K HML-2', typeSub, hml2Type: x.pt || '', accOrf: x.acc || '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: rna, hasTeExon: Boolean(rna), polyTeInfo: '', hasPolyTe: Boolean(rna),
      routesStr: formatRoutesSummary(rt, x.pt),
      globalFreq: tr ? tr.af : x.pf,
      afr: tr ? tr.afr : x.afr, amr: tr ? tr.amr : null, eas: tr ? tr.eas : x.eas, eur: tr ? tr.eur : x.eur, sas: tr ? tr.sas : null,
      tagSnp: tr?.tag || gList[0]?.rsid || '', tagR2: tr?.r2 ?? gList[0]?.r2 ?? null,
      hasCnv, isArray, cnv,
      untagged: tr ? tr.ttier === 'UNTAGGED' : false,
      hasGwas: Boolean(x.gwas || gList.length || (tr && (tr.ngw || tr.nqtl))),
      isQuiet: false, isActiveL1: false,
      search: `${x.id} ${displayName} ${teleNames} ${band} ${x.alias || ''} ${ptSearch} ${cnvSearch} hml2 hml-2 herv herv-k ${x.et} ${x.c} ${x.ft} ${x.gwas} ${x.up || ''} ${ccreSearchTerms(ccre)} ${tfbs} ${rna} ${rsids} ${gwasTargets} ${tr ? tr.tgw + ' ' + tr.tqtl + ' ' + tr.tag : ''}`.toLowerCase(),
      raw: x, trait: tr, kind: 'hml2',
    });
  });

  // 1. HGSVC3 Polymorphic Alu, SVA, Non-ref LINE-1 & HERV-K MEIs (14,793)
  meis.forEach(m => {
    const band = findBand(m.c, m.s);
    const isNonref = m.src === 'NONREF';
    const cat = m.cls === 'Alu' ? 'alu' : (m.cls === 'SVA' ? 'sva' : (m.cls === 'LINE1' ? 'line1' : 'herv'));
    const fst = m.fst || 0;
    const varTier = isNonref ? 'nonref' : (fst >= 0.15 ? 'divergent' : 'variable');
    const varLabel = isNonref ? 'Absent from GRCh38' : (fst >= 0.15 ? 'Ancestry-divergent' : 'Polymorphic in GRCh38');
    const pDelta = popDeltaText(m.afr, m.amr, m.eas, m.eur, m.sas, false);
    const pct = Math.round((m.af ?? 0) * 100);
    const how = isNonref
      ? `Non-ref ${m.sub} · ${m.len.toLocaleString()} bp · ${pct}% global` + (pDelta ? ` · ${pDelta}` : '')
      : `Polymorphic GRCh38 ${m.sub} · present in ${pct}%` + (pDelta ? ` · ${pDelta}` : '');
    const ccre = m.ccre || '';
    const tfbs = m.tfbs || '';
    const ntf = m.ntf || 0;
    const rna = m.rna || '';
    const fallbackNote = rna ? `Hits ${trimText(rna, 42)}` : (isNonref ? 'HGSVC3 non-ref MEI' : 'HGSVC3 ref-poly MEI');
    const note = regContextText(ccre, tfbs, ntf, fallbackNote);
    const typeLbl = m.cls === 'Alu' ? 'Alu SINE' : (m.cls === 'SVA' ? 'SVA retroposon' : (m.cls === 'LINE1' ? 'LINE-1 MEI' : 'HERV-K MEI'));
    const displayName = `${m.sub} · ${band || m.c}`;

    unified.push({
      uid: `mei:${m.id}`, cat, band,
      name: displayName, subId: m.id,
      chrom: m.c, start: m.s, end: m.e, strand: m.st || '',
      refGenome: isNonref ? 'Absent from GRCh38' : 'GRCh38',
      chm13: '', uniprot: '', ensg: '', tx: '',
      origin: 'HGSVC3 long-read mobile element callset · 130 phased haplotypes',
      typeLabel: typeLbl, typeSub: `${m.sub} · ${m.len.toLocaleString()} bp`, hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: rna, hasTeExon: Boolean(rna), polyTeInfo: '', hasPolyTe: Boolean(rna),
      routesStr: '',
      globalFreq: m.af, afr: m.afr, amr: m.amr, eas: m.eas, eur: m.eur, sas: m.sas,
      tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: isNonref, hasGwas: false, isQuiet: false, isActiveL1: false,
      search: `${m.id} ${displayName} ${band} ${m.cls} ${m.sub} ${m.c} mei transposon retrotransposon ${isNonref ? 'nonref insertion' : 'reference polymorphic deletion'} ${ccreSearchTerms(ccre)} ${tfbs} ${rna}`.toLowerCase(),
      raw: m, kind: 'mei',
    });
  });

  // 2. Human miRNAs with RepeatMasker & Polymorphic TE Overlaps (1,918)
  mirnas.forEach(m => {
    const band = findBand(m.c, m.s);
    const hasTe = Boolean(m.te_sub);
    const hasPoly = Boolean(m.poly_te);
    const varTier = hasPoly ? 'variable' : 'noncoding';
    const varLabel = hasPoly ? 'Polymorphic TE overlap' : (hasTe ? 'TE-derived miRNA' : 'Reference miRNA');
    const how = hasPoly
      ? `Overlaps polymorphic TE: ${trimText(m.poly_te, 55)}` + (hasTe ? ` · ${m.te_pct}% TE (${m.te_sub})` : '')
      : (hasTe ? `${m.te_pct}% TE-derived · ${m.te_cls}: ${m.te_sub}` : `${m.bp} bp miRNA hairpin · no TE overlap`);
    const ccre = m.ccre || '';
    const tfbs = m.tfbs || '';
    const ntf = m.ntf || 0;
    const note = regContextText(ccre, tfbs, ntf, hasTe ? `TE: ${trimText(m.te_sub, 34)}` : 'miRBase / UCSC wgRna');

    unified.push({
      uid: `mir:${m.id}`, cat: 'mirna', band,
      name: m.sym, subId: `${m.bp} bp · ${m.c}:${m.s.toLocaleString()}`,
      chrom: m.c, start: m.s, end: m.e, strand: m.st || '',
      refGenome: 'GRCh38', chm13: '', uniprot: '', ensg: '', tx: '',
      origin: 'UCSC GRCh38 miRBase / wgRna intersected with RepeatMasker, HPRC/HGSVC3 & ENCODE',
      typeLabel: 'miRNA', typeSub: hasTe ? `TE-overlapping · ${m.te_cls}` : 'Canonical miRNA', hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: hasTe ? `${m.te_pct}% TE (${m.te_sub})` : '', hasTeExon: hasTe || hasPoly,
      polyTeInfo: m.poly_te || '', hasPolyTe: hasPoly,
      routesStr: '',
      globalFreq: null, afr: null, amr: null, eas: null, eur: null, sas: null,
      tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: false, isQuiet: false, isActiveL1: false,
      search: `${m.sym} ${m.sym.replace(/^hsa-/, '')} mirna microRNA ${band} ${m.c} ${m.te_sub || ''} ${m.te_cls || ''} ${hasTe ? 'te exon te-exon te-derived' : ''} ${m.poly_te || ''} ${ccreSearchTerms(ccre)} ${tfbs}`.toLowerCase(),
      raw: m, kind: 'mirna',
    });
  });

  // 3. GENCODE v46 lncRNAs with Exact TE-Exon & Polymorphic TE Overlaps (17,277)
  const lncEnsgSet = new Set();
  lncrnas.forEach(g => {
    lncEnsgSet.add(g.ensg);
    const band = findBand(g.c, g.s);
    const hasTe = (g.te_nx || 0) > 0;
    const hasPoly = Boolean(g.poly_te);
    const varTier = hasPoly ? 'variable' : 'noncoding';
    const varLabel = hasPoly ? 'Polymorphic TE exon' : (hasTe ? 'TE-exon lncRNA' : 'Reference lncRNA');
    const how = hasPoly
      ? `Poly TE in exon: ${trimText(g.poly_te, 46)}` + (hasTe ? ` · ${g.te_nx}/${g.nx} exons TE · ${g.te_pct}%` : '')
      : (hasTe ? `${g.te_nx}/${g.nx} exons overlap TEs · ${g.te_pct}% exonic bp · ${trimText(g.te_sub, 34)}` : `${g.nx} exons · ${(g.exbp / 1000).toFixed(1)} kb spliced · no TE exons`);
    const ccre = g.ccre || '';
    const tfbs = g.tfbs || '';
    const ntf = g.ntf || 0;
    const tumorTxt = g.top ? `Tumor: ${cleanCancerText(g.top.split(';')[0])}` : '';
    const note = regContextText(ccre, tfbs, ntf, tumorTxt || (hasTe ? g.te_cls : 'GENCODE v46'));
    const quiet = g.gtex != null && g.gtex <= 0.5;

    unified.push({
      uid: `lnc:${g.ensg}`, cat: 'lncrna', band,
      name: g.sym, subId: `${g.ensg} · ${g.nx} exon${g.nx === 1 ? '' : 's'}`,
      chrom: g.c, start: g.s, end: g.e, strand: g.st || '', exons: decodeExons(g.s, g.ex),
      refGenome: 'GRCh38', chm13: '', uniprot: '', ensg: g.ensg, tx: '',
      origin: 'GENCODE v46 lncRNA exons intersected with RepeatMasker, HPRC/HGSVC3 & ENCODE',
      typeLabel: 'lncRNA', typeSub: hasTe ? `${g.te_pct}% exonic TE · ${trimText(g.te_cls, 22)}` : 'Non-TE lncRNA', hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: hasTe ? `${g.te_nx}/${g.nx} exons (${g.te_pct}%): ${g.te_sub}` : '', hasTeExon: hasTe || hasPoly,
      polyTeInfo: g.poly_te || '', hasPolyTe: hasPoly,
      routesStr: '',
      globalFreq: null, afr: null, amr: null, eas: null, eur: null, sas: null,
      tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: false, isQuiet: quiet, isActiveL1: false,
      search: `${g.sym} ${g.ensg} lncrna lincrna ${band} ${g.c} ${g.te_sub || ''} ${g.te_cls || ''} ${hasTe ? 'te exon te-exon' : ''} ${g.poly_te || ''} ${g.top || ''} ${expandCancerSearch((g.bc || '') + ' ' + (g.top || ''))} ${ccreSearchTerms(ccre)} ${tfbs}`.toLowerCase(),
      raw: g, kind: 'lncrna',
    });
  });

  // 3b. GENCODE v46 Transcribed & TE-Exon Pseudogenes (processed, unprocessed, unitary)
  const pgEnsgSet = new Set();
  (pseudos || []).forEach(g => {
    pgEnsgSet.add(g.ensg);
    const band = findBand(g.c, g.s);
    const hasTe = (g.te_nx || 0) > 0;
    const hasPoly = Boolean(g.poly_te);
    const varTier = hasPoly ? 'variable' : 'noncoding';
    const varLabel = hasPoly ? 'Polymorphic TE exon' : (g.tr ? 'Transcribed pseudogene' : (hasTe ? 'TE-exon pseudogene' : 'Pseudogene'));
    const btClean = cleanClassLabel(g.bt);
    const how = hasPoly
      ? `Poly TE in exon: ${trimText(g.poly_te, 44)}` + (hasTe ? ` · ${g.te_nx}/${g.nx} exons TE · ${g.te_pct}%` : '')
      : (hasTe ? `${g.te_nx}/${g.nx} exons overlap TEs · ${g.te_pct}% exonic bp · ${trimText(g.te_sub, 32)}` : `${g.nx} exon${g.nx === 1 ? '' : 's'} · ${(g.exbp / 1000).toFixed(1)} kb · ${btClean.toLowerCase()}`);
    const ccre = g.ccre || '';
    const tfbs = g.tfbs || '';
    const ntf = g.ntf || 0;
    const tumorTxt = g.top ? `Tumor: ${cleanCancerText(g.top.split(';')[0])}` : '';
    const note = regContextText(ccre, tfbs, ntf, tumorTxt || (hasTe ? g.te_cls : btClean));
    const quiet = g.gtex != null && g.gtex <= 0.5;

    unified.push({
      uid: `pg:${g.ensg}`, cat: 'pseudogene', band,
      name: g.sym, subId: `${g.ensg} · ${g.nx} exon${g.nx === 1 ? '' : 's'}`,
      chrom: g.c, start: g.s, end: g.e, strand: g.st || '', exons: decodeExons(g.s, g.ex),
      refGenome: 'GRCh38', chm13: '', uniprot: '', ensg: g.ensg, tx: '',
      origin: `GENCODE v46 ${btClean.toLowerCase()} intersected with RepeatMasker, HPRC/HGSVC3 & ENCODE`,
      typeLabel: btClean, typeSub: hasTe ? `${g.te_pct}% exonic TE · ${trimText(g.te_cls, 22)}` : (g.tr ? 'Transcribed' : 'Reference'), hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: hasTe ? `${g.te_nx}/${g.nx} exons (${g.te_pct}%): ${g.te_sub}` : '', hasTeExon: hasTe || hasPoly,
      polyTeInfo: g.poly_te || '', hasPolyTe: hasPoly,
      routesStr: '',
      globalFreq: null, afr: null, amr: null, eas: null, eur: null, sas: null,
      tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: false, isQuiet: quiet, isActiveL1: false,
      search: `${g.sym} ${g.ensg} pseudogene ${g.bt} ${btClean} ${g.tr ? 'transcribed pseudogene' : ''} ${band} ${g.c} ${g.te_sub || ''} ${g.te_cls || ''} ${hasTe ? 'te exon te-exon' : ''} ${g.poly_te || ''} ${g.top || ''} ${expandCancerSearch((g.bc || '') + ' ' + (g.top || ''))} ${ccreSearchTerms(ccre)} ${tfbs}`.toLowerCase(),
      raw: g, kind: 'pseudogene',
    });
  });

  // 4. Non-canonical & Non-reference ORFs (7,391)
  ncorfs.forEach(x => {
    const isNonref = x.track.startsWith('Aim (a)');
    const gap = x.gap ?? 0;
    const intact = x.intact ?? 100;
    const varTier = isNonref ? 'nonref' : (gap >= 20 ? 'divergent' : (intact < 95 ? 'variable' : 'conserved'));
    const varLabel = isNonref ? 'Absent from GRCh38'
      : (gap >= 20 ? 'Ancestry-divergent' : (intact < 95 ? 'Polymorphic' : 'Conserved'));

    const pDelta = popDeltaText(x.afr, x.amr, x.eas, x.eur, x.sas, true);
    let how = '';
    if (isNonref) {
      how = `${x.aa} aa non-ref ORF · ${x.ref_aa} aa in GRCh38` + (pDelta ? ` · ${pDelta}` : ` · ${Math.round(intact)}% global`);
    } else if (intact >= 99.5 && gap < 5) {
      how = `Intact ${x.aa} aa ORF across ancestries · ${intact.toFixed(1)}%`;
    } else {
      const lof = (x.edits || '').split('|')[0].replace(/^LoF:\s*/, '').trim();
      how = `Intact in ${Math.round(intact)}% of haplotypes` + (pDelta ? ` · ${pDelta}` : '') + (lof && lof !== 'none' ? ` · ${lof}` : '');
    }

    const quiet = x.gtex !== null && x.gtex <= 0.5;
    const ccre = x.ccre || '';
    const tfbs = x.tfbs || '';
    const ntf = x.ntf || 0;
    const fallbackNote = cleanCancerText(x.cancer) || (quiet ? 'Quiet in healthy organs' : (x.tis ? `GTEx max: ${x.tis}` : 'GENCODE Ribo-seq'));
    const note = regContextText(ccre, tfbs, ntf, fallbackNote);
    const cLbl = cleanClassLabel(x.cls);
    const typeLabel = cLbl.toLowerCase().includes('orf') ? cLbl : `${cLbl} ORF`;

    unified.push({
      uid: `orf:${x.id}`, cat: 'ncorf',
      name: x.sym, subId: x.id, chrom: x.c, start: x.s || 0, end: x.e || 0, strand: x.st || '',
      exons: Array.isArray(x.exons) && x.exons.length > 1 ? x.exons.map(ex => Array.isArray(ex) ? [ex[0], ex[1]] : [ex.s || ex.start, ex.e || ex.end]) : null,
      refGenome: isNonref ? 'Absent / disrupted in GRCh38' : 'GRCh38',
      chm13: '', uniprot: x.up || '', ensg: (x.ensg || '').split('.')[0], tx: x.tx || '',
      origin: x.origin || x.track,
      typeLabel, typeSub: `${x.aa} aa`, hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: '', hasTeExon: false, polyTeInfo: '', hasPolyTe: false,
      routesStr: '',
      globalFreq: intact / 100,
      afr: x.afr != null ? x.afr / 100 : null, amr: x.amr != null ? x.amr / 100 : null,
      eas: x.eas != null ? x.eas / 100 : null, eur: x.eur != null ? x.eur / 100 : null, sas: x.sas != null ? x.sas / 100 : null,
      tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: isNonref, hasGwas: false, isQuiet: quiet, isActiveL1: false,
      search: `${x.sym} ${x.id} ${(x.ensg || '').split('.')[0]} ${x.tx || ''} ${x.up || ''} ${x.c} ${x.cls} ${x.cancer} ${expandCancerSearch(x.cancer)} ${x.edits} ${ccreSearchTerms(ccre)} ${tfbs}`.toLowerCase(),
      raw: x, kind: 'ncorf',
    });
  });

  // 5. Other Non-coding Dark Transcripts not already in GENCODE v46 lncRNAs or pseudogenes
  noncoding.forEach(x => {
    const eid = (x.ensg || '').split('.')[0];
    if (lncEnsgSet.has(eid) || pgEnsgSet.has(eid)) return;
    const quiet = (x.gtex ?? 99) <= 0.5;
    unified.push({
      uid: `ncg:${x.ensg}`, cat: 'noncoding',
      name: x.sym, subId: eid, chrom: x.c, start: x.s, end: x.e, strand: x.st || '', exons: decodeExons(x.s, x.ex),
      refGenome: 'GRCh38', chm13: '', uniprot: '', ensg: eid, tx: '',
      origin: `GRCh38 · GENCODE ${cleanClassLabel(x.bt)}`,
      typeLabel: cleanClassLabel(x.bt), typeSub: x.ribo ? 'Overlaps Ribo-seq' : 'Non-coding RNA', hml2Type: '', accOrf: '',
      varTier: 'noncoding', varLabel: 'Reference RNA',
      how: `${(x.bp / 1000).toFixed(1)} kb transcript · ${x.ribo ? 'translated smORF' : 'non-coding'}`,
      note: x.top ? `Tumor: ${cleanCancerText(x.top.split(';')[0])}` : (quiet ? 'Quiet in healthy organs' : `Max GTEx: ${x.gtis}`),
      ccre: '', tfbs: '', ntf: 0, hasCcre: false, hasTfbs: false,
      teExonInfo: '', hasTeExon: false, polyTeInfo: '', hasPolyTe: false, routesStr: '',
      globalFreq: null, afr: null, amr: null, eas: null, eur: null, sas: null, tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: false, isQuiet: quiet, isActiveL1: false,
      search: `${x.sym} ${eid} ${x.bt} ${x.c} ${x.bc || ''} ${x.top} ${expandCancerSearch((x.bc || '') + ' ' + (x.top || ''))}`.toLowerCase(),
      raw: x, kind: 'noncoding',
    });
  });

  // 6. Master TE & Retroelement Structural Loci (9,988)
  loci.forEach(x => {
    if (hml2Ids.has(x.id)) return;
    const tr = topTraitByLoc[x.id];
    const l1 = l1ByLoc[x.id];
    const gList = gwasByLoc[x.id] || [];
    const band = findBand(x.c, x.s);
    const isHerv = x.cls === 'HERV_Retroviridae';
    const isL1 = x.cls === 'NonLTR_Retrotransposon_LINE1';
    const isActiveL1 = Boolean(l1 && l1.tier === 'FULL_DUAL_INTACT_RC');
    const cat = isHerv ? 'herv' : (isL1 ? 'line1' : 'other_te');
    const pf = (x.pf ?? 0) * 100;
    const isPoly = x.nt > 0 || (pf > 1 && pf < 98) || Boolean(l1 && l1.af != null && l1.af < 0.95);
    const fst = x.fst ?? (tr ? tr.fst : (l1 ? l1.fst : null));
    const varTier = x.rs === 'ABSENT' ? 'nonref'
      : ((fst != null && fst >= 0.15) ? 'divergent' : (isPoly ? 'variable' : 'conserved'));
    const varLabel = x.rs === 'ABSENT' ? 'Absent from GRCh38'
      : ((fst != null && fst >= 0.15) ? 'Ancestry-divergent' : (isPoly ? 'Polymorphic' : 'Fixed / conserved'));

    const pDelta = tr
      ? popDeltaText(tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false)
      : (l1 ? popDeltaText(l1.afr, l1.amr, l1.eas, l1.eur, l1.sas, false) : '');
    let how = '';
    if (isActiveL1) {
      how = `Dual-intact active L1 · ORF1 ${l1.o1h}/754 · ORF2 ${l1.o2h}/754` + (pDelta ? ` · ${pDelta}` : '');
    } else if (x.prv > 0 && x.sltr > 0) {
      how = `${x.prv} provirus vs. ${x.sltr} solo-LTR haplotypes` + (pDelta ? ` · ${pDelta}` : '');
    } else if (pf < 98) {
      how = `Insertion present in ${Math.round(pf)}% of haplotypes` + (pDelta ? ` · ${pDelta}` : '');
    } else if (tr) {
      how = `${cleanClassLabel(tr.cat)} · ${Math.round((tr.af ?? 0) * 100)}% global` + (pDelta ? ` · ${pDelta}` : '');
    } else {
      how = `Fixed locus · ${Math.round(pf)}%` + (x.nf ? ` · ${x.nf} intact Pfam ORF${x.nf > 1 ? 's' : ''}` : ' · non-coding');
    }

    const untagged = tr ? tr.ttier === 'UNTAGGED' : (l1 && l1.r2 != null ? l1.r2 < 0.5 : false);
    const hasGwas = Boolean(x.gw || x.qtl || gList.length);
    const r2Val = tr?.r2 ?? l1?.r2 ?? null;
    const ccre = x.ccre || '';
    const tfbs = x.tfbs || '';
    const ntf = x.ntf || 0;
    const rna = x.rna || '';
    let fallbackNote = untagged ? 'Long-read only' : (r2Val != null ? `Tag SNP r²=${r2Val.toFixed(2)}` : 'Fixed reference');
    if (tr && tr.tgw) fallbackNote = `GWAS: ${trimText(tr.tgw, 42)}`;
    else if (gList[0]) fallbackNote = `${cleanClassLabel(gList[0].type)}: ${trimText(gList[0].target, 40)}`;
    else if (tr && tr.tqtl) fallbackNote = `eQTL/sQTL: ${trimText(tr.tqtl, 40)}`;
    else if (rna) fallbackNote = `Overlaps ${trimText(rna, 40)}`;
    const note = regContextText(ccre, tfbs, ntf, fallbackNote);

    const rsids = gList.map(g => g.rsid).filter(Boolean).join(' ');
    const gwasTargets = gList.map(g => g.target).filter(Boolean).join(' ');

    unified.push({
      uid: `loc:${x.id}`, cat, band,
      name: x.id, subId: `${x.sub}${x.gn ? ' · near ' + x.gn : ''}`,
      chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
      refGenome: x.rs === 'ABSENT' ? 'Absent from GRCh38' : 'GRCh38',
      chm13: '', uniprot: isL1 && isActiveL1 ? 'Q9UN81 LORF1_HUMAN; O00370 LORF2_HUMAN' : '', ensg: '', tx: '',
      origin: 'HPRC Release 2+3 long-read retroelement pangenome',
      typeLabel: cleanClassLabel(x.cls), typeSub: isActiveL1 ? `${x.sub} · Dual-intact RC` : x.sub, hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: rna, hasTeExon: Boolean(rna), polyTeInfo: '', hasPolyTe: Boolean(rna && isPoly),
      routesStr: '',
      globalFreq: tr?.af ?? l1?.af ?? x.pf,
      afr: tr?.afr ?? l1?.afr ?? null, amr: tr?.amr ?? l1?.amr ?? null,
      eas: tr?.eas ?? l1?.eas ?? null, eur: tr?.eur ?? l1?.eur ?? null, sas: tr?.sas ?? l1?.sas ?? null,
      tagSnp: tr?.tag || gList[0]?.rsid || '', tagR2: r2Val, hasCnv: false, isArray: false, cnv: null,
      untagged, hasGwas, isQuiet: false, isActiveL1,
      search: `${x.id} ${band} ${x.fam} ${x.sub} ${x.gn} ${x.gc} ${x.c} ${cleanClassLabel(x.cls)} ${isActiveL1 ? 'active dual-intact l1 retrotransposition' : ''} ${ccreSearchTerms(ccre)} ${tfbs} ${rna} ${rsids} ${gwasTargets} ${tr ? tr.tgw + ' ' + tr.tqtl + ' ' + tr.tag : ''}`.toLowerCase(),
      raw: x, trait: tr, l1, kind: 'locus',
    });
  });

  // 7. Polymorphic Non-Coding Solo-LTRs (217)
  sololtr.forEach(x => {
    const gList = gwasByLoc[x.lid] || [];
    const pDelta = popDeltaText(x.afr, x.amr, x.eas, x.eur, x.sas, false);
    const fst = x.fst ?? 0;
    const rsids = gList.map(g => g.rsid).filter(Boolean).join(' ');
    const ccre = x.ccre || '';
    const tfbs = x.tfbs || '';
    const ntf = x.ntf || 0;
    const rna = x.rna || '';
    const fallbackNote = x.gwas ? `GWAS: ${trimText(x.gwas, 42)}` : (rna ? `Overlaps ${trimText(rna, 40)}` : (x.mc5 != null ? `Flanking 5mC Δ ${x.mc5}` : 'Polymorphic LTR'));
    const note = regContextText(ccre, tfbs, ntf, fallbackNote);
    unified.push({
      uid: `sltr:${x.lid}`, cat: 'sololtr',
      name: x.lid, subId: `${x.sub} · ${x.bp} bp solo-LTR`,
      chrom: x.c, start: x.s, end: x.e, strand: '',
      refGenome: 'GRCh38', chm13: '', uniprot: '', ensg: '', tx: '',
      origin: 'HPRC Release 2+3 polymorphic solo-LTR catalog',
      typeLabel: 'Solo-LTR', typeSub: x.fam, hml2Type: '', accOrf: '',
      varTier: fst >= 0.15 ? 'divergent' : 'variable',
      varLabel: fst >= 0.15 ? 'Ancestry-divergent' : 'Polymorphic',
      how: `Non-coding LTR present at ${Math.round((x.af ?? 0) * 100)}%` + (pDelta ? ` · ${pDelta}` : ''),
      note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: rna, hasTeExon: Boolean(rna), polyTeInfo: '', hasPolyTe: Boolean(rna), routesStr: '',
      globalFreq: x.af, afr: x.afr, amr: x.amr, eas: x.eas, eur: x.eur, sas: x.sas,
      tagSnp: gList[0]?.rsid || '', tagR2: x.r2 ?? null, hasCnv: false, isArray: false, cnv: null,
      untagged: x.r2 == null || x.r2 < 0.5, hasGwas: Boolean(x.gwas || gList.length), isQuiet: false, isActiveL1: false,
      search: `${x.lid} ${x.tid} ${x.fam} ${x.sub} ${x.c} ${x.gwas} ${ccreSearchTerms(ccre)} ${tfbs} ${rna} ${rsids}`.toLowerCase(),
      raw: x, kind: 'sololtr',
    });
  });

  // 8. Epigenome, Methylation, Chromatin & Long-Read RNA (76)
  epigenome.forEach(x => {
    unified.push({
      uid: `epi:${x.mod}:${x.tid}`, cat: 'epigenome',
      name: x.tid.split('::')[0], subId: `${x.sub} · ${cleanClassLabel(x.mod)}`,
      chrom: x.c, start: x.pos, end: x.pos + 500, strand: '',
      refGenome: 'GRCh38', chm13: '', uniprot: '', ensg: '', tx: '',
      origin: `HPRC multi-omic epigenome screen · ${cleanClassLabel(x.mod)}`,
      typeLabel: cleanClassLabel(x.mod), typeSub: x.fam, hml2Type: '', accOrf: '',
      varTier: 'variable', varLabel: 'Regulatory variant',
      how: `AF ${Math.round((x.af ?? 0) * 100)}% · alters ${cleanClassLabel(x.mod).toLowerCase()} · effect ${x.eff}`,
      note: trimText(x.notes.replace(/;priority=NA/g, ''), 50),
      ccre: '', tfbs: '', ntf: 0, hasCcre: false, hasTfbs: false,
      teExonInfo: '', hasTeExon: false, polyTeInfo: '', hasPolyTe: false, routesStr: '',
      globalFreq: x.af, afr: null, amr: null, eas: null, eur: null, sas: null, tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: true, isQuiet: false, isActiveL1: false,
      search: `${x.mod} ${x.tid} ${x.fam} ${x.sub} ${x.c} ${x.notes}`.toLowerCase(),
      raw: x, kind: 'epigenome',
    });
  });

  // 9. All 16,013 Pfam-verified TE ORFs
  teorfs.forEach(x => {
    const rescued = x.n_res > 0;
    const pDelta = popDeltaText(x.afr, x.amr, x.eas, x.eur, x.sas, false);
    const varTier = rescued ? 'nonref' : ((x.fst ?? 0) >= 0.15 ? 'divergent' : (x.poly ? 'variable' : 'conserved'));
    const varLabel = rescued ? 'Rescued vs. GRCh38' : ((x.fst ?? 0) >= 0.15 ? 'Ancestry-divergent' : (x.poly ? 'Polymorphic ORF' : 'Conserved ORF'));
    const fl = formatOrfLabel(x, x.pt);
    const how = rescued
      ? `GRCh38 ${x.ref_aa} aa → intact ${x.mod_aa} aa in ${x.n_res} haplotypes`
      : (x.env_cls ? `${x.env_cls} · ${x.mod_aa} aa · ${Math.round((x.freq ?? 0) * 100)}%`
        : `Intact ${x.mod_aa} aa ${fl.title} in ${Math.round((x.freq ?? 0) * 100)}% of haps` + (pDelta ? ` · ${pDelta}` : ''));
    unified.push({
      uid: `teorf:${x.lid}:${x.ft}`, cat: 'teorf',
      name: `${x.lid}`, subId: `${x.sub} · ${fl.title}`,
      chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
      refGenome: rescued ? 'Disrupted in GRCh38' : 'GRCh38',
      chm13: '', uniprot: '', ensg: '', tx: '',
      origin: 'HPRC Release 2+3 Pfam-verified TE ORF catalog',
      typeLabel: `${cleanClassLabel(x.cls)} ORF`, typeSub: fl.title, hml2Type: x.pt || '', accOrf: '',
      varTier, varLabel, how,
      note: x.gn ? `Near ${x.gn}` : `${x.n_int} / 754 intact`,
      ccre: '', tfbs: '', ntf: 0, hasCcre: false, hasTfbs: false,
      teExonInfo: '', hasTeExon: false, polyTeInfo: '', hasPolyTe: false, routesStr: '',
      globalFreq: x.freq, afr: x.afr, amr: x.amr, eas: x.eas, eur: x.eur, sas: x.sas, tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: false, isQuiet: false, isActiveL1: false,
      search: `${x.lid} ${x.fam} ${x.sub} ${x.gn} ${x.ft} ${fl.title} ${x.pt || ''} ${x.dom} ${x.c}`.toLowerCase(),
      raw: x, kind: 'teorf',
    });
  });

  unified.forEach(r => {
    if (!r.band && r.chrom && r.start > 0) {
      r.band = findBand(r.chrom, r.start);
      if (r.band) r.search += ' ' + r.band.toLowerCase();
    }
    if (r.kind === 'ncorf') r.divScore = (r.raw.gap || 0) / 100;
    else if (r.trait && r.trait.fst != null) r.divScore = r.trait.fst;
    else if (r.l1 && r.l1.fst != null) r.divScore = r.l1.fst;
    else if (r.raw && r.raw.fst != null) r.divScore = r.raw.fst;
    else if (r.cnv && r.cnv.mc > 0) r.divScore = Math.min(0.99, r.cnv.mc / Math.max(1, r.cnv.el || 584));
    else if (r.hasPolyTe) r.divScore = 0.5;
    else if (r.ntf > 0) r.divScore = Math.min(0.45, r.ntf / 500);
    else r.divScore = 0;
    DB.byUid[r.uid] = r;
  });

  const rankMap = { nonref: 0, divergent: 1, variable: 2, noncoding: 3, conserved: 4 };
  unified.sort((a, b) => (rankMap[a.varTier] ?? 5) - (rankMap[b.varTier] ?? 5) || (b.divScore || 0) - (a.divScore || 0));
  DB.unified = unified;
}

async function init() {
  initDropzone();
  updateSortHeaders('featured');
  updateSortHeaders('lookup');
  updateSortHeaders('browse');
  updateSortHeaders('donors');

  try {
    const [cytobands, ncorfs, noncoding, loci, teorfs, traits, sololtr, epigenome, gwas, hml2, line1, donors, fasta, meis, mirnas, lncrnas, pseudos, hapDiv] = await Promise.all([
      fetchJsonMaybeGz('data/cytobands_hg38.json'),
      fetchJsonMaybeGz('data/ncorfs.json.gz'),
      fetchJsonMaybeGz('data/noncoding_1992.json.gz'),
      fetchJsonMaybeGz('data/te_loci.json.gz?v=4.2'),
      fetchJsonMaybeGz('data/te_orfs_16013.json.gz?v=4.2'),
      fetchJsonMaybeGz('data/poly_traits.json.gz?v=4.2'),
      fetchJsonMaybeGz('data/sololtr_217.json'),
      fetchJsonMaybeGz('data/epigenome_76.json'),
      fetchJsonMaybeGz('data/gwas_qtl_441.json'),
      fetchJsonMaybeGz('data/hml2_322.json'),
      fetchJsonMaybeGz('data/line1_catalog.json.gz'),
      fetchJsonMaybeGz('data/donors_377.json'),
      fetchJsonMaybeGz('data/fasta_catalog.json'),
      fetchJsonMaybeGz('data/mei_alu_sva.json.gz'),
      fetchJsonMaybeGz('data/mirnas_1918.json.gz'),
      fetchJsonMaybeGz('data/lncrna_te_exons.json.gz'),
      fetchJsonMaybeGz('data/pseudogenes_te.json.gz'),
      fetchJsonMaybeGz('data/hap_diversity.json.gz?v=4.2'),
    ]);
    DB.fasta = fasta;
    DB.donors = donors;
    DB.hapDiv = hapDiv;
    indexCytobands(cytobands);
    buildUnifiedIndex(ncorfs, noncoding, loci, teorfs, traits, sololtr, epigenome, gwas, hml2, line1, meis, mirnas, lncrnas, pseudos);

    document.getElementById('load-note').textContent = `${DB.unified.filter(x => x.cat !== 'teorf').length.toLocaleString()} loci · HPRC + HGSVC3 + ENCODE cCRE / TFBS`;
    populateFacetCounts();
    syncAllMasterCheckboxes();
    buildSummaryViews();
    buildSuggestIndex();
    buildFeaturedPicks();
    renderBrowse();
    populateCohortStratControls();
    renderCohortStrat();
    renderDonorSummary();
    updateFastaPreview();

    const rawHash = window.location.hash.replace(/^#/, '');
    const [tabPart, queryPart] = rawHash.split('?');
    if (tabPart && (tabPart === 'lookup' || document.getElementById(`tab-${tabPart}`))) switchTab(tabPart);
    if (queryPart) {
      const params = new URLSearchParams(queryPart);
      const qParam = params.get('q');
      const uidParam = params.get('uid');
      if (qParam) {
        lookupMode = 'single';
        toggleBatchDrawer(false);
        document.getElementById('single-q').value = qParam;
        runLookup();
      }
      if (uidParam && DB.byUid[uidParam]) {
        openRecordSheet(DB.byUid[uidParam]);
      }
    }
  } catch (err) {
    document.getElementById('load-note').textContent = `Could not load catalog: ${err.message}`;
  }
}

function buildFeaturedPicks() {
  featuredPicks = [
    DB.byUid['hml2:GEVE_HML-2_chr1_155627590'],
    DB.byUid['hml2:GEVE_HML-2_chr7_4591854'],
    DB.byUid['hml2:DISCOV_HERV_K_chr19_21658733_21658734'],
    DB.byUid['mei:chr20-34205640-INS-329'],
    DB.byUid['mei:chr20-38423497-INS-3701'],
    DB.byUid['lnc:ENSG00000285219'], // HULC
    DB.byUid['lnc:ENSG00000214049'], // UCA1
    DB.byUid['mir:miR:hsa-mir-4727:chr17:38825837'],
    DB.byUid['loc:LINE1_L1HS_chr5_119684785'],
    DB.unified.find(x => x.kind === 'ncorf' && x.name === 'ERVV-2' && x.raw.aa === 535),
  ].filter(Boolean);
}

function renderFeatured() {
  if (!activeLookupMode && browseView === 'elements') renderBrowse();
}

function ccreDotClass(tok) {
  const t = tok.trim();
  if (t === 'PLS') return 'ccre-pls';
  if (t === 'pELS') return 'ccre-pels';
  if (t === 'dELS') return 'ccre-dels';
  if (t.includes('CTCF')) return 'ccre-ctcf';
  return 'ccre-poised';
}

function renderAncSpark(r) {
  const vals = [['AFR', r.afr], ['AMR', r.amr], ['EAS', r.eas], ['EUR', r.eur], ['SAS', r.sas]].filter(([, v]) => v != null && !Number.isNaN(Number(v)));
  if (vals.length < 3) return '';
  const tip = vals.map(([k, v]) => `${k} ${Math.round(Number(v) * 100)}%`).join(' · ');
  const bars = vals.map(([, v]) => `<i style="height:${Math.max(2, Math.round(Math.min(1, Math.max(0, Number(v))) * 12))}px"></i>`).join('');
  return `<div class="anc-mini" title="${esc(tip)}">${bars}</div>`;
}

function renderContextCellHtml(r) {
  const topBits = [];
  if (r.ccre) {
    r.ccre.split(',').slice(0, 2).forEach(t => {
      const tok = t.trim();
      topBits.push(`<span class="ccre-item"><span class="ccre-dot ${ccreDotClass(tok)}"></span>${esc(tok)}</span>`);
    });
  }
  const subBits = [];
  if (r.ntf > 0) {
    const tfPreview = (r.tfbs || '').split(',').slice(0, 3).join(', ');
    subBits.push(`${r.ntf} TF${r.ntf === 1 ? '' : 's'}${tfPreview ? ' · ' + tfPreview : ''}`);
  }
  if ((r.kind === 'lncrna' || r.kind === 'pseudogene') && r.raw.te_nx > 0) {
    subBits.push(`${r.raw.te_pct}% TE exon`);
  } else if (r.kind === 'mirna' && r.raw.te_pct > 0) {
    subBits.push(`${r.raw.te_pct}% TE`);
  }
  if (topBits.length || subBits.length) {
    const line1 = topBits.length ? `<div class="reg-inline">${topBits.join('')}</div>` : '';
    const line2 = subBits.length ? `<span class="sub">${esc(subBits.join(' · '))}</span>` : '';
    return line1 + line2;
  }
  return `<span style="color:var(--muted);font-size:12.5px;">${esc(r.note)}</span>`;
}

function renderRecordRows(tbodyId, rows) {
  const tb = document.getElementById(tbodyId);
  if (!tb) return;
  tb.innerHTML = '';
  if (!rows.length) {
    tb.innerHTML = `<tr><td colspan="7" style="color:var(--faint);padding:24px 22px;">No matching elements found. Try clearing filters or searching a cytoband, HERV, Alu, SVA, miRNA, lncRNA, pseudogene, TF name, enhancer class, GWAS rsID, or hg38 BED region.</td></tr>`;
    return;
  }
  rows.forEach(r => {
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    const posMain = r.band || r.chrom || '—';
    const posSub = r.start ? `${r.chrom}:${(r.start / 1e6).toFixed(2)} Mb` : (r.chm13 ? `CHM13 ${r.chm13.split(':')[0]}` : (r.chrom || ''));
    const subTag = r.matchedQuery ? `Query: ${r.matchedQuery} · ${r.subId}` : r.subId;
    const pinned = compareMap.has(r.uid);
    tr.innerHTML = `
      <td><span class="cell-link">${esc(r.name)}</span><span class="sub mono">${esc(subTag)}</span></td>
      <td class="pos-cell"><span class="cell-primary mono">${esc(posMain)}</span>${posSub ? `<span class="sub mono">${esc(posSub)}</span>` : ''}</td>
      <td><span class="cell-primary">${esc(r.typeLabel)}</span><span class="sub">${esc(r.typeSub)}</span></td>
      <td>${statusDot(r.varTier, r.varLabel)}${renderAncSpark(r)}</td>
      <td>${esc(r.how)}</td>
      <td>${renderContextCellHtml(r)}</td>
      <td style="text-align:right;vertical-align:middle;"><button class="pin-btn ${pinned ? 'pinned' : ''}" onclick="event.stopPropagation();togglePin('${esc(r.uid)}')" title="Pin to compare side by side">${pinned ? bi('check2', 12) + ' Pinned' : bi('plus-lg', 13)}</button></td>
    `;
    tr.onclick = () => openRecordSheet(r);
    tb.appendChild(tr);
  });
}

// =====================================================================
// AUTOSUGGEST (GNOMAD-STYLE OMNI-SEARCH) + SIDE-BY-SIDE COMPARE
// =====================================================================
function buildSuggestIndex() {
  const items = [];
  DB.unified.forEach(r => {
    if (r.kind === 'hml2') {
      items.push({ label: r.name, meta: `HERV-K HML-2 · ${r.band || r.chrom}`, key: `${r.name} ${r.raw.loc || ''} ${r.raw.alias || ''} ${r.band || ''}`.toLowerCase(), action: 'uid', val: r.uid, prio: 0 });
    } else if (r.kind === 'mirna') {
      items.push({ label: r.name, meta: `miRNA · ${r.band || r.chrom}${r.raw.te_sub ? ' · ' + r.raw.te_sub.split(',')[0] : ''}`, key: `${r.name} ${r.name.replace(/^hsa-/,'')}`.toLowerCase(), action: 'uid', val: r.uid, prio: 1 });
    } else if (r.kind === 'lncrna' && !/^(ENSG|AC0|AC1|AL0|AL1|AL3|AL5|AP0)/.test(r.name)) {
      items.push({ label: r.name, meta: `lncRNA · ${r.raw.te_pct || 0}% TE exon · ${r.band || r.chrom}`, key: `${r.name} ${r.ensg}`.toLowerCase(), action: 'uid', val: r.uid, prio: 1 });
    } else if (r.kind === 'pseudogene' && (r.raw.tr || !/^(ENSG|AC0|AC1|AL0|AL1|AL3|AL5|AP0)/.test(r.name))) {
      items.push({ label: r.name, meta: `${r.typeLabel} · ${r.band || r.chrom}`, key: `${r.name} ${r.ensg}`.toLowerCase(), action: 'uid', val: r.uid, prio: 1 });
    } else if (r.kind === 'ncorf' && r.raw.cancer) {
      items.push({ label: r.name, meta: `${r.typeLabel} · ${r.raw.aa} aa · ${r.band || r.chrom}`, key: `${r.name} ${r.ensg || ''}`.toLowerCase(), action: 'uid', val: r.uid, prio: 1 });
    }
  });
  DB.subfamSummary.slice(0, 120).forEach(s => {
    items.push({ label: s.sub, meta: `TE Subfamily · ${s.total.toLocaleString()} loci · ${s.cls}`, key: s.sub.toLowerCase(), action: 'subfam', val: s.sub, prio: 2 });
  });
  DB.tfSummary.slice(0, 150).forEach(t => {
    items.push({ label: t.tf, meta: `Bound TF · ${t.total.toLocaleString()} dark elements`, key: t.tf.toLowerCase(), action: 'tf', val: t.tf, prio: 2 });
  });
  Object.keys(DB.cytoByName).forEach(b => {
    items.push({ label: b, meta: `Cytoband · ${DB.cytoByName[b][0]}`, key: b, action: 'query', val: b, prio: 3 });
  });
  DB.suggestItems = items;
}

function updateSuggest() {
  const inp = document.getElementById('single-q');
  const menu = document.getElementById('search-suggest');
  if (!inp || !menu) return;
  const q = inp.value.trim().toLowerCase();
  if (q.length < 2 || q.startsWith('chr')) { menu.style.display = 'none'; return; }
  const prefix = [];
  const substr = [];
  for (let i = 0; i < DB.suggestItems.length; i++) {
    const it = DB.suggestItems[i];
    if (it.key.startsWith(q) || it.label.toLowerCase().startsWith(q)) prefix.push(it);
    else if (it.key.includes(q)) substr.push(it);
    if (prefix.length >= 24 && substr.length >= 16) break;
  }
  prefix.sort((a, b) => a.prio - b.prio || a.label.length - b.label.length);
  substr.sort((a, b) => a.prio - b.prio || a.label.length - b.label.length);
  const picks = [];
  const seen = new Set();
  for (const it of prefix.concat(substr)) {
    const k = `${it.action}:${it.label}`;
    if (!seen.has(k)) { seen.add(k); picks.push(it); }
    if (picks.length >= 8) break;
  }
  if (!picks.length) { menu.style.display = 'none'; return; }
  menu.innerHTML = picks.map((it, idx) =>
    `<button type="button" class="suggest-item" onmousedown="event.preventDefault();pickSuggest(${idx})"><span class="mono"><strong>${esc(it.label)}</strong></span><span class="suggest-meta">${esc(it.meta)}</span></button>`
  ).join('');
  menu._picks = picks;
  menu.style.display = 'block';
}

function hideSuggest() {
  const menu = document.getElementById('search-suggest');
  if (menu) menu.style.display = 'none';
}

function pickSuggest(idx) {
  const menu = document.getElementById('search-suggest');
  const it = menu?._picks?.[idx];
  hideSuggest();
  if (!it) return;
  if (it.action === 'uid' && DB.byUid[it.val]) {
    document.getElementById('single-q').value = it.label;
    openRecordSheet(DB.byUid[it.val]);
  } else if (it.action === 'tf') {
    jumpToTfBrowse(it.val);
  } else if (it.action === 'subfam') {
    jumpToSubfamBrowse(it.val);
  } else {
    document.getElementById('single-q').value = it.val;
    runLookup();
  }
}
document.addEventListener('click', e => {
  if (!e.target.closest('.hdr-search')) hideSuggest();
});

function togglePin(uid) {
  const r = DB.byUid[uid];
  if (!r) return;
  if (compareMap.has(uid)) compareMap.delete(uid);
  else if (compareMap.size < 6) compareMap.set(uid, r);
  updateCompareBars();
  if (activeLookupMode) renderLookupPage();
  else if (browseView === 'elements') renderBrowse();
}

function clearCompare() {
  compareMap.clear();
  updateCompareBars();
  if (activeLookupMode) renderLookupPage();
  else if (browseView === 'elements') renderBrowse();
}

function updateCompareBars() {
  const html = compareMap.size
    ? `<span><strong>Pinned to compare (${compareMap.size}/6):</strong> ${[...compareMap.values()].map(r => `<span class="mono">${esc(r.name)}</span>`).join(' · ')}</span>
       <div style="display:flex;gap:6px;flex-wrap:wrap;">
         <button class="btn btn-primary btn-sm" onclick="openCompareSheet()">Compare side-by-side</button>
         <button class="btn btn-sm" onclick="exportCompare('tsv')">Export TSV</button>
         <button class="btn btn-sm" onclick="clearCompare()">Clear</button>
       </div>`
    : '';
  ['compare-bar-lookup', 'compare-bar-browse'].forEach(id => {
    const el = document.getElementById(id);
    if (!el) return;
    el.style.display = compareMap.size ? 'flex' : 'none';
    el.innerHTML = html;
  });
}

function openCompareSheet() {
  const arr = [...compareMap.values()];
  if (!arr.length) return;
  currentSheetUid = '';
  const f = v => v != null && !Number.isNaN(Number(v)) ? `${(Number(v) * 100).toFixed(1)}%` : '—';
  const fields = [
    ['Position', r => `${r.band || ''} ${r.chrom}:${r.start ? r.start.toLocaleString() : '—'}`],
    ['Type', r => `${r.typeLabel} · ${r.typeSub}`],
    ['Variability', r => r.varLabel],
    ['Global AF', r => f(r.globalFreq)],
    ['AFR', r => f(r.afr)],
    ['AMR', r => f(r.amr)],
    ['EAS', r => f(r.eas)],
    ['EUR', r => f(r.eur)],
    ['SAS', r => f(r.sas)],
    ['ENCODE cCRE', r => r.ccre || '—'],
    ['Bound TFs', r => r.ntf ? `${r.ntf} (${r.tfbs.split(',').slice(0, 3).join(', ')})` : '—'],
    ['TE-Exon / RNA', r => r.teExonInfo || r.polyTeInfo || '—'],
    ['CNV / Array', r => r.cnv ? `${r.cnv.mc} multi-copy · max ${r.cnv.max_cp}x` : '—'],
    ['Tag SNP', r => r.tagSnp ? `${r.tagSnp} (r²=${r.tagR2?.toFixed(2) ?? '—'})` : (r.untagged ? 'Long-read only' : '—')],
  ];
  const tbl = `<div class="table-surface"><table>
    <thead><tr><th>Feature</th>${arr.map(r => `<th class="mono">${esc(r.name)}</th>`).join('')}</tr></thead>
    <tbody>${fields.map(([lbl, fn]) => `<tr><td><strong>${esc(lbl)}</strong></td>${arr.map(r => `<td style="font-size:12.5px;">${esc(fn(r))}</td>`).join('')}</tr>`).join('')}</tbody>
  </table></div>
  <div style="margin-top:12px;display:flex;gap:8px;flex-wrap:wrap;">
    <button class="btn btn-sm" onclick="exportCompare('tsv')">Export Comparison TSV</button>
    <button class="btn btn-sm" onclick="exportCompare('csv')">CSV</button>
    <button class="btn btn-sm" onclick="clearCompare();closeSheet()">Clear Pinned</button>
  </div>`;
  openSheet(`Side-by-side comparison · ${arr.length} elements`, 'Compare ancestry frequencies, enhancers, TFBS, CNV, and TE-exon overlaps', tbl);
}

function exportCompare(fmt = 'tsv') {
  const arr = [...compareMap.values()];
  if (!arr.length) return;
  const { hdr, rows } = buildUnifiedExportRows(arr);
  exportTable(hdr, rows, `PanDarkDB_compare_${arr.length}_elements`, fmt);
}

// =====================================================================
// FILE UPLOAD (.BED / .narrowPeak / .VCF / .TXT / .TSV / .CSV)
// =====================================================================
function initDropzone() {
  const dz = document.getElementById('bed-dropzone');
  if (!dz) return;
  ['dragenter', 'dragover'].forEach(ev => dz.addEventListener(ev, e => { e.preventDefault(); dz.classList.add('dragover'); }));
  ['dragleave', 'drop'].forEach(ev => dz.addEventListener(ev, e => { e.preventDefault(); dz.classList.remove('dragover'); }));
  dz.addEventListener('drop', e => {
    const f = e.dataTransfer?.files?.[0];
    if (f) handleBatchFile(f);
  });
}

function handleBatchFile(file) {
  if (!file) return;
  const reader = new FileReader();
  reader.onload = () => {
    const raw = String(reader.result || '');
    const isVcf = /\.vcf$/i.test(file.name) || raw.startsWith('##fileformat=VCF');
    const lines = raw.split(/\r?\n/).map(l => l.trim()).filter(l => l && !l.startsWith('#') && !l.startsWith('track ') && !l.startsWith('browser '));
    const parsed = [];
    for (let i = 0; i < lines.length; i++) {
      const l = lines[i];
      const cols = l.split(/[\t,]+/).map(c => c.trim());
      if (i === 0 && /^(chrom|chr|gene|symbol|locus|id|name|orf|element|rsid|snp)/i.test(cols[0]) && !/^chr[\dXYM]+$/i.test(cols[0])) continue;
      if (isVcf && cols.length >= 3 && /^\d+$/.test(cols[1])) {
        const chr = cols[0].toLowerCase().startsWith('chr') ? 'chr' + cols[0].slice(3).toUpperCase() : 'chr' + cols[0].toUpperCase();
        const label = (cols[2] && cols[2] !== '.') ? cols[2] : `${chr}:${cols[1]}`;
        parsed.push(`${chr}\t${cols[1]}\t${cols[1]}\t${label}`);
      } else if (cols.length >= 3 && /^(chr)?(\d{1,2}|X|Y|M)$/i.test(cols[0]) && /^\d+$/.test(cols[1]) && /^\d+$/.test(cols[2])) {
        const chr = cols[0].toLowerCase().startsWith('chr') ? 'chr' + cols[0].slice(3).toUpperCase() : 'chr' + cols[0].toUpperCase();
        parsed.push(cols[3] ? `${chr}\t${cols[1]}\t${cols[2]}\t${cols[3]}` : `${chr}\t${cols[1]}\t${cols[2]}`);
      } else {
        parsed.push(cols[0]);
      }
    }
    setLookupMode('batch');
    document.getElementById('batch-q').value = parsed.slice(0, 1500).join('\n');
    const extra = parsed.length > 1500 ? ` · first 1,500 of ${parsed.length} loaded` : '';
    document.getElementById('batch-note').textContent = `Loaded ${Math.min(1500, parsed.length)} items from ${file.name}${extra}`;
    runLookup();
  };
  reader.readAsText(file);
}

// =====================================================================
// TAB 1: SINGLE & BATCH LOOKUP
// =====================================================================
function parseCoordQuery(token) {
  const bedCols = token.split(/\t+/);
  if (bedCols.length >= 3 && /^(chr)?(\d{1,2}|X|Y|M)$/i.test(bedCols[0]) && /^\d+$/.test(bedCols[1]) && /^\d+$/.test(bedCols[2])) {
    const c = bedCols[0].toLowerCase().startsWith('chr') ? 'chr' + bedCols[0].slice(3).toUpperCase() : 'chr' + bedCols[0].toUpperCase();
    return { chrom: c, s: parseInt(bedCols[1], 10), e: parseInt(bedCols[2], 10), label: bedCols[3] || `${c}:${bedCols[1]}-${bedCols[2]}` };
  }
  const m = token.match(/^(chr[\dXYM]+)\s*[: ]\s*([\d,]+)\s*[- ]\s*([\d,]+)/i);
  if (m) {
    const c = 'chr' + m[1].slice(3).toUpperCase();
    return { chrom: c, s: parseInt(m[2].replace(/,/g, ''), 10), e: parseInt(m[3].replace(/,/g, ''), 10), label: token };
  }
  const pt = token.match(/^(chr[\dXYM]+):([\d,]+)$/i);
  if (pt) {
    const c = 'chr' + pt[1].slice(3).toUpperCase();
    const pos = parseInt(pt[2].replace(/,/g, ''), 10);
    return { chrom: c, s: pos, e: pos, label: token, isPoint: true };
  }
  return null;
}

function loadExampleSet(key) {
  const ex = EXAMPLE_SETS[key];
  if (!document.getElementById('tab-browse').classList.contains('active')) switchTab('browse');
  if (browseView !== 'elements') setBrowseView('elements', false);
  setLookupMode(ex.mode);
  if (ex.mode === 'batch') document.getElementById('batch-q').value = ex.text;
  else document.getElementById('single-q').value = ex.text;
  runLookup();
}

function normalizeQuery(raw) {
  return raw.trim().replace(/\b(ENSG\d{11})\.\d+\b/gi, '$1');
}

function matchTokens(r, rawQuery) {
  const clean = normalizeQuery(rawQuery).toLowerCase().replace(/[.,;:!?]+$/g, '');
  if (r.search.includes(clean)) return true;
  const toks = clean.replace(/[_/]+/g, ' ').split(/\s+/).map(t => t.replace(/[.,;:!?]+$/g, '')).filter(Boolean);
  if (!toks.length) return false;
  return toks.every(tok => r.search.includes(tok));
}

function setLookupSubFilter(f) {
  lookupSubFilter = f;
  document.querySelectorAll('#lookup-filter-bar .chip-btn').forEach(b => b.classList.toggle('active', b.dataset.lf === f));
  applyLookupSubFilter();
}

function applyLookupSubFilter() {
  let arr = lookupHitsAll;
  if (lookupSubFilter === 'poly') arr = arr.filter(x => ['variable', 'divergent', 'nonref'].includes(x.varTier));
  else if (lookupSubFilter === 'ccre') arr = arr.filter(x => x.hasCcre);
  else if (lookupSubFilter === 'tfbs') arr = arr.filter(x => x.hasTfbs);
  else if (lookupSubFilter === 'te_exon') arr = arr.filter(x => x.hasTeExon);
  else if (lookupSubFilter === 'cnv') arr = arr.filter(x => x.hasCnv);
  else if (lookupSubFilter === 'nonref') arr = arr.filter(x => x.varTier === 'nonref');
  else if (lookupSubFilter === 'untagged') arr = arr.filter(x => x.untagged);
  lookupHits = sortRecords(arr, SORT_STATE.browse);
  lookupPage = 1;
  const hasOrfBreakdown = lookupHits.some(r => (DB.orfsByLocus[r.raw?.id] || []).length > 0);
  const orfBtn = document.getElementById('btn-export-orfs');
  if (orfBtn) orfBtn.style.display = hasOrfBreakdown ? 'inline-flex' : 'none';
  renderLookupPage();
}

function runLookup() {
  const raw = lookupMode === 'batch'
    ? document.getElementById('batch-q').value
    : document.getElementById('single-q').value;
  const queries = lookupMode === 'batch'
    ? raw.split(/\r?\n/).map(s => s.trim()).filter(s => s && !s.startsWith('#'))
    : (raw.trim() ? [raw.trim()] : []);

  if (!queries.length) {
    clearLookup();
    return;
  }

  const flank = parseInt(document.getElementById('coord-flank').value, 10) || 0;
  const matched = [];
  const seen = new Set();
  const unmatched = [];

  for (const qLine of queries) {
    const normQ = normalizeQuery(qLine);
    const coord = parseCoordQuery(normQ);
    let hits = [];
    if (coord) {
      const pad = coord.isPoint ? Math.max(flank, 10000) : flank;
      const qs = Math.max(0, coord.s - pad);
      const qe = coord.e + pad;
      hits = DB.unified.filter(r => r.cat !== 'teorf' && r.chrom.toLowerCase() === coord.chrom.toLowerCase() && r.start > 0 && r.end >= qs && r.start <= qe);
    } else {
      const ql = normQ.toLowerCase();
      const exactBand = DB.cytoByName[ql];
      if (exactBand) {
        hits = DB.unified.filter(r => r.cat !== 'teorf' && r.chrom === exactBand[0] && r.start > 0 && r.end >= exactBand[1] && r.start <= exactBand[2]);
      } else {
        const primary = DB.unified.filter(r => r.cat !== 'teorf' && (
          r.name.toLowerCase() === ql || r.subId.toLowerCase() === ql ||
          (r.raw.loc && r.raw.loc.toLowerCase() === ql) ||
          (r.raw.id && r.raw.id.toLowerCase() === ql) ||
          (r.ensg && r.ensg.toLowerCase() === ql)
        ));
        if (primary.length) hits = primary;
        else {
          hits = DB.unified.filter(r => r.cat !== 'teorf' && matchTokens(r, normQ));
          if (!hits.length) hits = DB.unified.filter(r => r.cat === 'teorf' && matchTokens(r, normQ));
        }
      }
    }
    if (!hits.length) unmatched.push(qLine);
    else {
      const cap = queries.length > 1 ? 25 : 250;
      const qLbl = coord ? coord.label : qLine;
      hits.slice(0, cap).forEach(h => {
        if (!seen.has(h.uid)) {
          seen.add(h.uid);
          matched.push(queries.length > 1 ? { ...h, matchedQuery: qLbl } : h);
        }
      });
    }
  }

  lookupHitsAll = matched;
  lookupUnmatched = unmatched;
  lookupSubFilter = 'all';
  activeLookupMode = true;
  document.querySelectorAll('#lookup-filter-bar .chip-btn').forEach(b => b.classList.toggle('active', b.dataset.lf === 'all'));
  document.getElementById('lookup-results').style.display = 'block';
  document.getElementById('lookup-filter-bar').style.display = matched.length > 1 ? 'flex' : 'none';
  const unmBtn = document.getElementById('btn-export-unmatched');
  if (unmBtn) unmBtn.style.display = unmatched.length ? 'inline-flex' : 'none';

  const nPoly = matched.filter(x => ['variable', 'divergent', 'nonref'].includes(x.varTier)).length;
  const nCcre = matched.filter(x => x.hasCcre).length;
  const nTfbs = matched.filter(x => x.hasTfbs).length;
  const nTeEx = matched.filter(x => x.hasTeExon).length;
  const nCnv = matched.filter(x => x.hasCnv).length;
  const nNonref = matched.filter(x => x.varTier === 'nonref').length;
  const parts = [
    `<span><strong>${queries.length - unmatched.length}</strong> of ${queries.length} queried matched</span>`,
    `<span><strong>${nPoly}</strong> polymorphic</span>`,
  ];
  if (nCcre) parts.push(`<span><strong>${nCcre}</strong> enhancer / promoter</span>`);
  if (nTfbs) parts.push(`<span><strong>${nTfbs}</strong> TFBS</span>`);
  if (nTeEx) parts.push(`<span><strong>${nTeEx}</strong> TE-exon overlap</span>`);
  if (nCnv) parts.push(`<span><strong>${nCnv}</strong> multi-copy CNV</span>`);
  if (nNonref) parts.push(`<span><strong>${nNonref}</strong> absent vs. GRCh38</span>`);
  if (unmatched.length) parts.push(`<span style="color:var(--warn);">No match: ${esc(unmatched.slice(0, 4).join(', '))}${unmatched.length > 4 ? ` +${unmatched.length - 4}` : ''}</span>`);
  document.getElementById('lookup-summary').innerHTML = parts.join(' · ');

  const bbEl = document.getElementById('batch-breakdown');
  if (bbEl) {
    if (queries.length > 1 && matched.length > 0) {
      const catNames = { herv: 'HERVs', alu: 'Alu', sva: 'SVA', line1: 'LINE-1', sololtr: 'Solo-LTR', lncrna: 'lncRNA', mirna: 'miRNA', pseudogene: 'Pseudogene', ncorf: 'ncORF', other_te: 'Other TE' };
      const counts = {};
      matched.forEach(m => { counts[m.cat] = (counts[m.cat] || 0) + 1; });
      const pills = Object.entries(counts)
        .sort((a, b) => b[1] - a[1])
        .map(([k, v]) => `<span class="bb-pill"><strong>${v}</strong> ${catNames[k] || k}</span>`);
      bbEl.innerHTML = pills.join('');
      bbEl.style.display = 'flex';
    } else {
      bbEl.style.display = 'none';
    }
  }

  const alertEl = document.getElementById('lookup-alert');
  if (queries.length > 1 && (nPoly > 0 || nNonref > 0 || nCnv > 0)) {
    alertEl.style.display = 'block';
    alertEl.textContent = `${nPoly} of ${matched.length} matched elements are polymorphic across HPRC / HGSVC3 haplotypes (${nCcre} overlap ENCODE cCREs, ${nTfbs} overlap TF binding sites, ${nCnv} are multi-copy CNV, ${nNonref} are absent from GRCh38).`;
  } else {
    alertEl.style.display = 'none';
  }

  if (lookupMode === 'batch') document.getElementById('batch-note').textContent = `${queries.length} queried · ${queries.length - unmatched.length} matched`;
  updateSortHeaders('browse');
  applyLookupSubFilter();
}

const CHROM_ORDER = {};
for (let i = 1; i <= 22; i++) CHROM_ORDER[`chr${i}`] = i;
CHROM_ORDER.chrX = 23; CHROM_ORDER.chrY = 24; CHROM_ORDER.chrM = 25;

function chromNum(c) { return CHROM_ORDER[c] || 99; }

function sortRecords(arr, st) {
  const rankMap = { nonref: 0, divergent: 1, variable: 2, noncoding: 3, conserved: 4 };
  const col = st.col || 'var';
  const dir = st.dir || 1;
  const copy = [...arr];
  copy.sort((a, b) => {
    let cmp = 0;
    if (col === 'chr') {
      cmp = (chromNum(a.chrom) - chromNum(b.chrom)) || ((a.start || 0) - (b.start || 0)) || a.name.localeCompare(b.name);
    } else if (col === 'name') {
      cmp = a.name.localeCompare(b.name, undefined, { numeric: true, sensitivity: 'base' });
    } else if (col === 'type') {
      cmp = a.typeLabel.localeCompare(b.typeLabel) || (a.typeSub || '').localeCompare(b.typeSub || '') || a.name.localeCompare(b.name);
    } else if (col === 'note') {
      cmp = ((b.ntf || 0) - (a.ntf || 0)) || (b.hasCcre ? 1 : 0) - (a.hasCcre ? 1 : 0) || (a.note || '').localeCompare(b.note || '');
    } else {
      cmp = ((rankMap[a.varTier] ?? 5) - (rankMap[b.varTier] ?? 5)) || ((b.divScore || 0) - (a.divScore || 0)) || a.name.localeCompare(b.name);
    }
    return cmp * dir;
  });
  return copy;
}

function updateSortHeaders(tableKey) {
  const thead = document.getElementById(`${tableKey}-thead`);
  if (!thead) return;
  const st = SORT_STATE[tableKey];
  thead.querySelectorAll('th.sortable').forEach(th => {
    const active = th.dataset.sort === st.col;
    th.classList.toggle('sorted', active);
    const ico = th.querySelector('.sort-ico');
    if (ico) ico.innerHTML = active ? (st.dir === 1 ? bi('caret-up-fill', 10) : bi('caret-down-fill', 10)) : bi('chevron-expand', 11);
  });
}

function toggleSort(tableKey, col) {
  const st = SORT_STATE[tableKey];
  if (st.col === col) st.dir *= -1;
  else { st.col = col; st.dir = ((tableKey === 'donors' && col !== 'id' && col !== 'sp') || ((tableKey === 'subfam' || tableKey === 'tf') && col !== 'sub' && col !== 'cls' && col !== 'tf')) ? -1 : 1; }
  updateSortHeaders(tableKey);
  if (tableKey === 'browse') {
    if (activeLookupMode) { lookupHits = sortRecords(lookupHits, st); lookupPage = 1; renderLookupPage(); }
    else { bPage = 1; renderBrowse(); }
  }
  else if (tableKey === 'subfam') renderSubfamSummary();
  else if (tableKey === 'tf') renderTfSummary();
  else if (tableKey === 'donors') { dPage = 1; renderDonors(); }
}

function renderLookupPage() {
  updateSortHeaders('browse');
  const totalPages = Math.max(1, Math.ceil(lookupHits.length / PAGE_SIZE));
  lookupPage = Math.min(lookupPage, totalPages);
  document.getElementById('browse-count').textContent = `${lookupHits.length.toLocaleString()} matched element${lookupHits.length === 1 ? '' : 's'}`;
  renderRecordRows('browse-tbody', lookupHits.slice((lookupPage - 1) * PAGE_SIZE, lookupPage * PAGE_SIZE));
  renderPager('browse-pager', lookupPage, totalPages, lookupHits.length, p => { lookupPage = p; renderLookupPage(); });
}

function clearLookup() {
  activeLookupMode = false;
  document.getElementById('lookup-results').style.display = 'none';
  document.getElementById('single-q').value = '';
  bPage = 1;
  renderBrowse();
}
document.getElementById('single-q').addEventListener('keydown', e => {
  if (e.key === 'Escape') hideSuggest();
});

function jumpToTfBrowse(tf) {
  closeSheet();
  activeLookupMode = false;
  document.getElementById('lookup-results').style.display = 'none';
  setBrowseView('elements', false);
  resetBrowseFilters(false);
  document.getElementById('single-q').value = tf;
  const tfCb = document.querySelector('.b-feat-box[value="tfbs"]');
  if (tfCb) tfCb.checked = true;
  syncAllMasterCheckboxes();
  bPage = 1;
  switchTab('browse');
}

function jumpToSubfamBrowse(sub) {
  closeSheet();
  activeLookupMode = false;
  document.getElementById('lookup-results').style.display = 'none';
  setBrowseView('elements', false);
  resetBrowseFilters(false);
  document.getElementById('single-q').value = sub;
  bPage = 1;
  switchTab('browse');
}

function buildSummaryViews() {
  const subMap = new Map();
  const tfMap = new Map();
  const teCats = new Set(['herv', 'line1', 'alu', 'sva', 'sololtr', 'other_te']);

  DB.unified.forEach(r => {
    if (r.cat === 'teorf') return;
    if (teCats.has(r.cat)) {
      const sub = r.kind === 'hml2' ? 'HERV-K (HML-2)' : (r.raw.sub || r.typeSub || r.typeLabel);
      if (sub) {
        let s = subMap.get(sub);
        if (!s) { s = { sub, cls: r.typeLabel, total: 0, poly: 0, ccre: 0, tfbs: 0, rna: 0 }; subMap.set(sub, s); }
        s.total++;
        if (['variable', 'divergent', 'nonref'].includes(r.varTier)) s.poly++;
        if (r.hasCcre) s.ccre++;
        if (r.hasTfbs) s.tfbs++;
        if (r.hasTeExon) s.rna++;
      }
    }
    if (r.tfbs) {
      r.tfbs.split(',').forEach(rawTf => {
        const tf = rawTf.trim();
        if (!tf) return;
        let t = tfMap.get(tf);
        if (!t) { t = { tf, total: 0, aluSva: 0, hervLtr: 0, line1: 0, rna: 0, ccre: 0 }; tfMap.set(tf, t); }
        t.total++;
        if (r.cat === 'alu' || r.cat === 'sva') t.aluSva++;
        else if (r.cat === 'herv' || r.cat === 'sololtr') t.hervLtr++;
        else if (r.cat === 'line1') t.line1++;
        else if (r.cat === 'mirna' || r.cat === 'lncrna' || r.cat === 'pseudogene') t.rna++;
        if (r.hasCcre) t.ccre++;
      });
    }
  });
  DB.subfamSummary = [...subMap.values()].sort((a, b) => b.total - a.total);
  DB.tfSummary = [...tfMap.values()].sort((a, b) => b.total - a.total);
}

function setBrowseView(v, doRender = true) {
  browseView = v;
  document.querySelectorAll('#browse-view-seg .view-tab').forEach(b => b.classList.toggle('active', b.dataset.bview === v));
  document.getElementById('view-browse-elements').style.display = v === 'elements' ? 'block' : 'none';
  document.getElementById('view-browse-subfam').style.display = v === 'subfam' ? 'block' : 'none';
  document.getElementById('view-browse-tf').style.display = v === 'tf' ? 'block' : 'none';
  document.getElementById('browse-export-btns').style.display = v === 'elements' ? 'flex' : 'none';
  if (doRender) {
    if (v === 'elements' && activeLookupMode) renderLookupPage();
    else renderBrowse();
  }
}

function renderSubfamSummary() {
  const q = document.getElementById('single-q').value.trim().toLowerCase();
  let rows = DB.subfamSummary.filter(s => !q || `${s.sub} ${s.cls}`.toLowerCase().includes(q));
  const st = SORT_STATE.subfam;
  rows.sort((a, b) => {
    const c = (st.col === 'sub' || st.col === 'cls') ? a[st.col].localeCompare(b[st.col]) : (a[st.col] - b[st.col]);
    return c * st.dir;
  });
  updateSortHeaders('subfam');
  document.getElementById('browse-count').textContent = `${rows.length.toLocaleString()} TE subfamilies`;
  document.getElementById('subfam-tbody').innerHTML = rows.slice(0, 150).map(s => `<tr class="row-click" onclick="jumpToSubfamBrowse('${esc(s.sub === 'HERV-K (HML-2)' ? 'HML-2' : s.sub)}')">
    <td class="mono"><span class="cell-link">${esc(s.sub)}</span></td>
    <td>${esc(s.cls)}</td>
    <td class="mono">${s.total.toLocaleString()}</td>
    <td class="mono">${s.poly.toLocaleString()}</td>
    <td class="mono">${s.ccre.toLocaleString()}</td>
    <td class="mono">${s.tfbs.toLocaleString()}</td>
    <td class="mono">${s.rna.toLocaleString()}</td>
  </tr>`).join('');
}

function renderTfSummary() {
  const q = document.getElementById('single-q').value.trim().toLowerCase();
  let rows = DB.tfSummary.filter(t => !q || t.tf.toLowerCase().includes(q));
  const st = SORT_STATE.tf;
  rows.sort((a, b) => {
    const c = st.col === 'tf' ? a.tf.localeCompare(b.tf) : (a[st.col] - b[st.col]);
    return c * st.dir;
  });
  updateSortHeaders('tf');
  document.getElementById('browse-count').textContent = `${rows.length.toLocaleString()} ENCODE transcription factors`;
  document.getElementById('tf-tbody').innerHTML = rows.slice(0, 200).map(t => `<tr class="row-click" onclick="jumpToTfBrowse('${esc(t.tf)}')">
    <td class="mono"><span class="cell-link">${esc(t.tf)}</span></td>
    <td class="mono">${t.total.toLocaleString()}</td>
    <td class="mono">${t.aluSva.toLocaleString()}</td>
    <td class="mono">${t.hervLtr.toLocaleString()}</td>
    <td class="mono">${t.line1.toLocaleString()}</td>
    <td class="mono">${t.rna.toLocaleString()}</td>
    <td class="mono">${t.ccre.toLocaleString()}</td>
  </tr>`).join('');
}

// =====================================================================
// FACET COUNTS + MASTER "ALL" CHECK-ON / CHECK-OFF LOGIC
// =====================================================================
function populateFacetCounts() {
  const cats = {};
  const vars = {};
  const feats = { ccre: 0, tfbs: 0, te_exon: 0, poly_te: 0, cnv: 0, hml2_t1: 0, hml2_t2: 0, l1_active: 0, untagged: 0, gwas: 0 };
  DB.unified.forEach(r => {
    cats[r.cat] = (cats[r.cat] || 0) + 1;
    if (r.cat === 'teorf') return;
    vars[r.varTier] = (vars[r.varTier] || 0) + 1;
    if (r.hasCcre) feats.ccre++;
    if (r.hasTfbs) feats.tfbs++;
    if (r.hasTeExon) feats.te_exon++;
    if (r.hasPolyTe) feats.poly_te++;
    if (r.hasCnv) feats.cnv++;
    if (r.hml2Type === 'Type 1') feats.hml2_t1++;
    if (r.hml2Type === 'Type 2') feats.hml2_t2++;
    if (r.isActiveL1) feats.l1_active++;
    if (r.untagged) feats.untagged++;
    if (r.hasGwas) feats.gwas++;
  });
  Object.entries(cats).forEach(([k, v]) => { const el = document.getElementById(`cnt-cat-${k}`); if (el) el.textContent = v.toLocaleString(); });
  Object.entries(feats).forEach(([k, v]) => { const el = document.getElementById(`cnt-feat-${k}`); if (el) el.textContent = v.toLocaleString(); });
  Object.entries(vars).forEach(([k, v]) => { const el = document.getElementById(`cnt-var-${k}`); if (el) el.textContent = v.toLocaleString(); });
}

function syncMasterBox(selector, masterId) {
  const boxes = [...document.querySelectorAll(selector)];
  const master = document.getElementById(masterId);
  if (!master || !boxes.length) return;
  const n = boxes.filter(b => b.checked).length;
  master.checked = n === boxes.length;
  master.indeterminate = n > 0 && n < boxes.length;
}

function syncAllMasterCheckboxes() {
  syncMasterBox('.b-cat-box', 'b-cat-all');
  syncMasterBox('.b-feat-box', 'b-feat-all');
  syncMasterBox('.b-var-box', 'b-var-all');
}

function toggleFacetGroup(selector, checked) {
  document.querySelectorAll(selector).forEach(cb => { cb.checked = checked; });
  onFacetChange();
}

function onFacetChange() {
  syncAllMasterCheckboxes();
  if (activeLookupMode) {
    activeLookupMode = false;
    document.getElementById('lookup-results').style.display = 'none';
  }
  bPage = 1;
  renderBrowse();
}

function resetBrowseFilters(doRender = true) {
  document.getElementById('single-q').value = '';
  activeLookupMode = false;
  document.getElementById('lookup-results').style.display = 'none';
  document.querySelectorAll('.b-cat-box').forEach(cb => { cb.checked = cb.value !== 'teorf'; });
  document.querySelectorAll('.b-feat-box').forEach(cb => { cb.checked = false; });
  document.querySelectorAll('.b-var-box').forEach(cb => { cb.checked = true; });
  syncAllMasterCheckboxes();
  bPage = 1;
  if (doRender) renderBrowse();
}

function renderBrowse() {
  if (browseView === 'subfam') { renderSubfamSummary(); return; }
  if (browseView === 'tf') { renderTfSummary(); return; }
  const q = document.getElementById('single-q').value.trim().toLowerCase();

  const catBoxes = [...document.querySelectorAll('.b-cat-box')];
  const featBoxes = [...document.querySelectorAll('.b-feat-box')];
  const varBoxes = [...document.querySelectorAll('.b-var-box')];

  const catSet = new Set(catBoxes.filter(c => c.checked).map(c => c.value));
  const featSet = new Set(featBoxes.filter(c => c.checked).map(c => c.value));
  const varSet = new Set(varBoxes.filter(c => c.checked).map(c => c.value));

  const defaultCats = catBoxes.filter(c => c.value !== 'teorf').every(c => c.checked) && !catSet.has('teorf');
  const narrowed = Boolean(q || featSet.size > 0 || !defaultCats || varSet.size < varBoxes.length);
  const resetBtn = document.getElementById('btn-reset-browse');
  if (resetBtn) resetBtn.style.display = narrowed ? 'inline-flex' : 'none';

  browseHits = DB.unified.filter(r => {
    if (!catSet.has(r.cat)) return false;
    if (!varSet.has(r.varTier)) return false;
    if (featSet.size) {
      let ok = false;
      if (featSet.has('ccre') && r.hasCcre) ok = true;
      if (featSet.has('tfbs') && r.hasTfbs) ok = true;
      if (featSet.has('te_exon') && r.hasTeExon) ok = true;
      if (featSet.has('poly_te') && r.hasPolyTe) ok = true;
      if (featSet.has('cnv') && r.hasCnv) ok = true;
      if (featSet.has('hml2_t1') && r.hml2Type === 'Type 1') ok = true;
      if (featSet.has('hml2_t2') && r.hml2Type === 'Type 2') ok = true;
      if (featSet.has('l1_active') && r.isActiveL1) ok = true;
      if (featSet.has('untagged') && r.untagged) ok = true;
      if (featSet.has('gwas') && r.hasGwas) ok = true;
      if (!ok) return false;
    }
    if (q && !matchTokens(r, q)) return false;
    return true;
  });

  browseHits = sortRecords(browseHits, SORT_STATE.browse);
  updateSortHeaders('browse');

  document.getElementById('browse-count').textContent = `${browseHits.length.toLocaleString()} elements`;
  const totalPages = Math.max(1, Math.ceil(browseHits.length / PAGE_SIZE));
  bPage = Math.min(bPage, totalPages);
  renderRecordRows('browse-tbody', browseHits.slice((bPage - 1) * PAGE_SIZE, bPage * PAGE_SIZE));
  renderPager('browse-pager', bPage, totalPages, browseHits.length, p => { bPage = p; renderBrowse(); });
}

// =====================================================================
// CRYSTAL-CLEAR EXPORTS (TSV, RFC-4180 CSV, BED6, PER-ORF, FASTA)
// =====================================================================
function csvCell(v) {
  const s = String(v ?? '');
  return /[",\r\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
}
function tsvCell(v) {
  return String(v ?? '').replace(/[\t\r\n]+/g, ' ');
}
function exportTable(headers, rows, filenameBase, fmt = 'tsv') {
  if (!rows.length) return;
  if (fmt === 'csv') {
    const out = [headers.map(csvCell).join(',')].concat(rows.map(r => r.map(csvCell).join(','))).join('\r\n') + '\r\n';
    dl(`${filenameBase}.csv`, out, 'text/csv;charset=utf-8');
  } else {
    const out = [headers.map(tsvCell).join('\t')].concat(rows.map(r => r.map(tsvCell).join('\t'))).join('\n') + '\n';
    dl(`${filenameBase}.tsv`, out, 'text/tab-separated-values;charset=utf-8');
  }
}

function fmtPct(v) { return (v != null && !Number.isNaN(Number(v))) ? (Number(v) * 100).toFixed(1) : ''; }

function buildUnifiedExportRows(arr) {
  const hdr = [
    'query_input', 'element_name', 'canonical_id', 'aliases', 'reference_genome',
    'chrom_hg38', 'start_hg38', 'end_hg38', 'strand', 'cytoband', 'chm13_coords',
    'element_type', 'hml2_subtype', 'canonical_frameshift_routes', 'variability_class', 'how_it_varies',
    'global_freq_pct', 'afr_pct', 'amr_pct', 'eas_pct', 'eur_pct', 'sas_pct',
    'highest_ancestry', 'lowest_ancestry', 'max_ancestry_diff_or_fst',
    'encode_ccre', 'encode_tfbs_top', 'encode_tfbs_count', 'te_exon_overlap', 'polymorphic_te_overlap',
    'multicopy_haps', 'max_copies_per_hap', 'array_cn_distribution', 'structural_spectrum',
    'short_read_tag_snp', 'tag_r2', 'ensembl_id', 'transcript_id', 'uniprot_ref',
    'origin_provenance', 'gwas_or_context', 'ucsc_hg38_url',
  ];
  const rows = arr.map(r => {
    const ext = popExtremes(r.afr, r.amr, r.eas, r.eur, r.sas, false);
    const cnv = r.cnv;
    const distStr = (cnv && cnv.dist && cnv.dist.length) ? cnv.dist.map(([cp, n]) => `${cp}x:${n}`).join('; ') : '';
    const ucsc = (r.chrom && r.start > 0) ? `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${r.chrom}:${Math.max(1, r.start - 500)}-${Math.max(r.end, r.start + 500) + 500}` : '';
    return [
      r.matchedQuery || '', r.name, r.subId, r.raw?.alias || '', r.refGenome || 'GRCh38',
      r.chrom || '', r.start || '', r.end || '', r.strand || '', r.band || '', r.chm13 || '',
      r.typeLabel, r.hml2Type || '', r.routesStr || '', r.varLabel, r.how,
      fmtPct(r.globalFreq), fmtPct(r.afr), fmtPct(r.amr), fmtPct(r.eas), fmtPct(r.eur), fmtPct(r.sas),
      ext.hi, ext.lo, r.divScore ? r.divScore.toFixed(3) : '',
      r.ccre || '', r.tfbs || '', r.ntf || '', r.teExonInfo || '', r.polyTeInfo || '',
      cnv ? cnv.mc : '', cnv ? cnv.max_cp : '', distStr, cnv ? cnv.obs : '',
      r.tagSnp || '', r.tagR2 != null ? Number(r.tagR2).toFixed(2) : '',
      r.ensg || '', r.tx || '', r.uniprot || '', r.origin || '', r.note || '', ucsc,
    ];
  });
  return { hdr, rows };
}

function exportUnifiedBed6(arr, filenameBase) {
  const withCoords = arr.filter(r => r.chrom && r.chrom.startsWith('chr') && r.start > 0);
  if (!withCoords.length) return;
  const lines = withCoords.map(r => {
    const s0 = Math.max(0, r.start - 1);
    const e0 = Math.max(r.start, r.end || r.start + 1);
    const nm = `${r.name.replace(/\s+/g, '_')}|${r.varLabel.replace(/\s+/g, '_')}`;
    const score = r.globalFreq != null ? Math.min(1000, Math.max(0, Math.round(r.globalFreq * 1000))) : 0;
    const strand = (r.strand === '+' || r.strand === '-') ? r.strand : '.';
    return `${r.chrom}\t${s0}\t${e0}\t${nm}\t${score}\t${strand}`;
  });
  dl(`${filenameBase}_hg38.bed`, lines.join('\n') + '\n', 'text/plain');
}

function exportOrfFaa(arr, filenameBase) {
  const withSeq = arr.filter(r => r.kind === 'ncorf' && r.raw?.seq);
  if (!withSeq.length) return;
  const txt = withSeq.map(r => {
    const x = r.raw;
    const coords = x.s ? `${x.c}:${x.s}-${x.e}(${x.st})` : x.c;
    return `>${x.id}|${x.sym}|${coords}|${r.refGenome}|${r.ensg || 'NA'}|${r.tx || 'NA'}|${r.uniprot || 'novel_dark_orf'} ${r.origin}\n${x.seq}`;
  }).join('\n') + '\n';
  dl(`${filenameBase}_AA.faa`, txt, 'text/plain');
}

function exportUnifiedBed9(arr, filenameBase) {
  const withCoords = arr.filter(r => r.chrom && r.chrom.startsWith('chr') && r.start > 0);
  if (!withCoords.length) return;
  const header = `track name="${filenameBase}" description="PanDarkDB dark-genome & transposon loci (hg38)" itemRgb="On"`;
  const lines = [header].concat(withCoords.map(r => {
    const s0 = Math.max(0, r.start - 1);
    const e0 = Math.max(r.start, r.end || r.start + 1);
    const nm = `${r.name.replace(/\s+/g, '_')}|${r.ccre || r.varLabel.replace(/\s+/g, '_')}`;
    const score = r.globalFreq != null ? Math.min(1000, Math.max(0, Math.round(r.globalFreq * 1000))) : 500;
    const strand = (r.strand === '+' || r.strand === '-') ? r.strand : '.';
    let rgb = '120,113,108';
    if (r.hasCcre) rgb = '234,88,12';
    else if (r.hasCnv) rgb = '127,29,58';
    else if (r.varTier === 'nonref') rgb = '30,58,95';
    else if (r.cat === 'mirna' || r.cat === 'lncrna') rgb = '21,128,61';
    else if (r.varTier === 'divergent' || r.varTier === 'variable') rgb = '180,83,9';
    return `${r.chrom}\t${s0}\t${e0}\t${nm}\t${score}\t${strand}\t${s0}\t${e0}\t${rgb}`;
  }));
  dl(`${filenameBase}_IGV_UCSC_hg38.bed`, lines.join('\n') + '\n', 'text/plain');
}

function exportUnmatched() {
  if (!lookupUnmatched.length) return;
  dl('PanDarkDB_unmatched_queries.txt', lookupUnmatched.join('\n') + '\n', 'text/plain');
}

function exportLookup(fmt) {
  if (fmt === 'bed') return exportUnifiedBed6(lookupHits, 'PanDarkDB_lookup');
  if (fmt === 'bed9') return exportUnifiedBed9(lookupHits, 'PanDarkDB_lookup');
  const { hdr, rows } = buildUnifiedExportRows(lookupHits);
  exportTable(hdr, rows, 'PanDarkDB_lookup_variation', fmt);
}
function exportLookupFasta() { exportOrfFaa(lookupHits, 'PanDarkDB_lookup_ORFs'); }
function exportLookupOrfs() {
  const hdr = ['element_name', 'locus_id', 'chrom_hg38', 'start_hg38', 'end_hg38', 'hml2_subtype', 'orf_feature', 'orf_note', 'pfam_domains', 'ref_aa', 'modal_aa', 'max_aa', 'intact_haps', 'total_haps', 'intact_pct', 'restored_vs_grch38_haps', 'afr_pct', 'amr_pct', 'eas_pct', 'eur_pct', 'sas_pct'];
  const rows = [];
  lookupHits.forEach(r => {
    const lid = r.raw?.id;
    (DB.orfsByLocus[lid] || []).forEach(o => {
      const fl = formatOrfLabel(o, r.hml2Type);
      rows.push([
        r.name, lid, o.c, o.s, o.e, r.hml2Type || '', fl.title, fl.note, (o.dom || '').replace(/;/g, ', '),
        o.ref_aa, o.mod_aa, o.max_aa, o.n_int, 754, ((o.freq ?? 0) * 100).toFixed(1), o.n_res,
        fmtPct(o.afr), fmtPct(o.amr), fmtPct(o.eas), fmtPct(o.eur), fmtPct(o.sas),
      ]);
    });
  });
  exportTable(hdr, rows, 'PanDarkDB_per_ORF_intactness', 'tsv');
}

function exportActiveTable(fmt) {
  if (activeLookupMode) return exportLookup(fmt);
  return exportBrowse(fmt);
}
function exportActiveFasta() {
  if (activeLookupMode) return exportLookupFasta();
  return exportBrowseFasta();
}

function exportBrowse(fmt) {
  if (fmt === 'bed') return exportUnifiedBed6(browseHits, 'PanDarkDB_browse');
  if (fmt === 'bed9') return exportUnifiedBed9(browseHits, 'PanDarkDB_browse');
  const { hdr, rows } = buildUnifiedExportRows(browseHits);
  exportTable(hdr, rows, 'PanDarkDB_browse_variation', fmt);
}
function exportBrowseFasta() { exportOrfFaa(browseHits, 'PanDarkDB_browse_ORFs'); }

function exportSlice(kind, fmt) {
  let arr = [];
  const teCats = new Set(['herv', 'line1', 'alu', 'sva', 'sololtr', 'other_te']);
  if (kind === 'alu_sva') arr = DB.unified.filter(x => x.cat === 'alu' || x.cat === 'sva');
  else if (kind === 'reg_te') arr = DB.unified.filter(x => teCats.has(x.cat) && (x.hasCcre || x.hasTfbs));
  else if (kind === 'rna_te') arr = DB.unified.filter(x => (x.cat === 'mirna' || x.cat === 'lncrna' || x.cat === 'pseudogene') && x.hasTeExon);
  else if (kind === 'pseudogene') arr = DB.unified.filter(x => x.cat === 'pseudogene');
  else if (kind === 'poly') arr = DB.unified.filter(x => x.cat !== 'teorf' && ['variable', 'divergent', 'nonref'].includes(x.varTier));
  else if (kind === 'herv') arr = DB.unified.filter(x => x.kind === 'hml2');
  else if (kind === 'cnv') arr = DB.unified.filter(x => x.hasCnv);
  else if (kind === 'nonref') arr = DB.unified.filter(x => x.cat !== 'teorf' && x.varTier === 'nonref');
  else if (kind === 'ncorf') arr = DB.unified.filter(x => x.kind === 'ncorf');
  else if (kind === 'l1_active') arr = DB.unified.filter(x => x.isActiveL1);
  else if (kind === 'untagged') arr = DB.unified.filter(x => x.cat !== 'teorf' && x.untagged);

  if (fmt === 'bed') return exportUnifiedBed6(arr, `PanDarkDB_${kind}`);
  if (fmt === 'faa') return exportOrfFaa(arr, `PanDarkDB_${kind}`);
  const { hdr, rows } = buildUnifiedExportRows(arr);
  exportTable(hdr, rows, `PanDarkDB_${kind}`, fmt);
}

function exportGwas(fmt = 'tsv') {
  if (!DB.gwasAll.length) return;
  const hdr = ['type', 'trait_id', 'class', 'family', 'subfamily', 'chrom_hg38', 'pos_hg38', 'allele_freq_pct', 'fst', 'rsid', 'tag_r2', 'trait_or_gene', 'stat'];
  const rows = DB.gwasAll.map(g => [
    cleanClassLabel(g.type), g.tid, g.cls, g.fam, g.sub, g.c, g.pos, fmtPct(g.af), g.fst ?? '', g.rsid || '', g.r2 ?? '', g.target || '', g.stat || '',
  ]);
  exportTable(hdr, rows, 'PanDarkDB_gwas_qtl_441', fmt);
}

// =====================================================================
// TAB 3: HPRC DONORS (377 INDIVIDUALS)
// =====================================================================
function medianAndIqr(nums) {
  if (!nums.length) return '—';
  const s = [...nums].sort((a, b) => a - b);
  const q = p => s[Math.min(s.length - 1, Math.floor(p * (s.length - 1)))];
  return `${q(0.5).toLocaleString()} <span class="note-line">(${q(0.25).toLocaleString()}–${q(0.75).toLocaleString()})</span>`;
}

function populateCohortStratControls() {
  const sel = document.getElementById('cs-marker');
  const markers = DB.hapDiv?.cohort?.markers || [];
  if (!sel || !markers.length) return;
  sel.innerHTML = `<option value="">No ORF condition (all donors)</option>` +
    markers.map(m => `<option value="${esc(m.id)}">[${esc(m.clade)}] ${esc(m.label)} (${m.n_car}/377 carriers)</option>`).join('');
}

function resetCohortStrat() {
  document.querySelectorAll('.cs-sp').forEach(cb => { cb.checked = true; });
  const sel = document.getElementById('cs-marker');
  const st = document.getElementById('cs-state');
  if (sel) sel.value = '';
  if (st) st.value = 'carrier';
  renderCohortStrat();
}

function fmtDeltaNum(val, base) {
  const d = val - base;
  if (Math.abs(d) < 0.05) return `<span class="delta-zero">0</span>`;
  return d > 0 ? `<span class="delta-pos">+${d.toFixed(1)}</span>` : `<span class="delta-neg">${d.toFixed(1)}</span>`;
}
function fmtDeltaPct(val, base) {
  const d = val - base;
  if (Math.abs(d) < 0.2) return `<span class="delta-zero">0.0%</span>`;
  return d > 0 ? `<span class="delta-pos">+${d.toFixed(1)}%</span>` : `<span class="delta-neg">${d.toFixed(1)}%</span>`;
}

function renderCohortStrat() {
  const host = document.getElementById('cohort-strat-out');
  const coh = DB.hapDiv?.cohort;
  if (!host || !coh) return;
  const spSet = new Set([...document.querySelectorAll('.cs-sp:checked')].map(cb => cb.value));
  const markerId = document.getElementById('cs-marker')?.value || '';
  const state = document.getElementById('cs-state')?.value || 'carrier';
  const dosStr = markerId ? (coh.dosages[markerId] || '') : '';
  const stSel = document.getElementById('cs-state');
  if (stSel) stSel.disabled = !markerId;

  const allIdx = coh.donors.map((_, i) => i);
  const subIdx = allIdx.filter(i => {
    const d = coh.donors[i];
    if (spSet.size < 5 && !spSet.has(d.sp)) return false;
    if (markerId && dosStr) {
      const dos = Number(dosStr[i] || 0);
      if (state === 'carrier' && dos < 1) return false;
      if (state === 'hom' && dos < 2) return false;
      if (state === 'noncarrier' && dos !== 0) return false;
    }
    return true;
  });

  if (!subIdx.length) {
    host.innerHTML = `<p class="note-line">No HPRC donors match this filter combination. Select additional ancestries or relax the ORF condition.</p>`;
    return;
  }

  const med = arr => {
    if (!arr.length) return 0;
    const s = [...arr].sort((a, b) => a - b);
    return s[Math.floor((s.length - 1) / 2)];
  };

  const metrics = [
    ['Intact HERV-K ORFs (diploid)', 'hervk'],
    ['Intact HERV-H ORFs (diploid)', 'hervh'],
    ['Intact HERV-W ORFs (diploid)', 'hervw'],
    ['Intact HERV-E ORFs (diploid)', 'herve'],
    ['Intact LINE-1 ORFs (diploid)', 'l1'],
    ['Rescued HERV ORFs (absent in GRCh38)', 'rest_herv'],
    ['Dual-intact active LINE-1s', 'l1rc'],
    ['Polymorphic proviruses', 'prov'],
    ['Polymorphic solo-LTRs', 'sltr'],
  ];

  const burdenRows = metrics.map(([lbl, key]) => {
    const subM = med(subIdx.map(i => coh.donors[i][key]));
    const allM = med(allIdx.map(i => coh.donors[i][key]));
    return `<tr>
      <td>${esc(lbl)}</td>
      <td class="mono"><strong>${subM.toLocaleString()}</strong></td>
      <td class="mono">${allM.toLocaleString()}</td>
      <td class="mono">${fmtDeltaNum(subM, allM)}</td>
    </tr>`;
  }).join('');

  // Ancestry composition of filtered subgroup
  const pops = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'];
  const spCounts = Object.fromEntries(pops.map(p => [p, 0]));
  const allSpCounts = Object.fromEntries(pops.map(p => [p, 0]));
  allIdx.forEach(i => { const p = coh.donors[i].sp; if (p in allSpCounts) allSpCounts[p]++; });
  subIdx.forEach(i => { const p = coh.donors[i].sp; if (p in spCounts) spCounts[p]++; });
  const spHtml = pops.map(p => {
    const pct = (spCounts[p] / subIdx.length) * 100;
    const base = (allSpCounts[p] / allIdx.length) * 100;
    return `<div class="bar-row" style="grid-template-columns:40px 1fr 118px;">
      <span>${p}</span>
      <div class="bar-track"><div class="bar-fill" style="width:${pct.toFixed(1)}%"></div></div>
      <span style="text-align:right;">${pct.toFixed(1)}% (${spCounts[p]}) ${fmtDeltaPct(pct, base)}</span>
    </div>`;
  }).join('');

  // Co-variation of all OTHER polymorphic markers in this subgroup (sorted by absolute % shift)
  const otherMarkers = coh.markers
    .filter(m => m.id !== markerId)
    .map(m => {
      const ds = coh.dosages[m.id] || '';
      let subCar = 0, allCar = 0;
      allIdx.forEach(i => { if (Number(ds[i] || 0) > 0) allCar++; });
      subIdx.forEach(i => { if (Number(ds[i] || 0) > 0) subCar++; });
      const subPct = (subCar / subIdx.length) * 100;
      const allPct = (allCar / allIdx.length) * 100;
      return { m, subPct, allPct, diff: subPct - allPct };
    })
    .sort((a, b) => Math.abs(b.diff) - Math.abs(a.diff))
    .slice(0, 10);

  const markerRows = otherMarkers.map(x => `<tr>
    <td><strong>${esc(x.m.label)}</strong><span class="sub">${esc(x.m.clade)}</span></td>
    <td class="mono"><strong>${x.subPct.toFixed(1)}%</strong></td>
    <td class="mono">${x.allPct.toFixed(1)}%</td>
    <td class="mono">${fmtDeltaPct(x.subPct, x.allPct)}</td>
  </tr>`).join('');

  const mObj = coh.markers.find(m => m.id === markerId);
  const descBits = [];
  if (spSet.size < 5) descBits.push(`Ancestry: ${[...spSet].join(', ')}`);
  if (mObj) descBits.push(`${mObj.label} (${state === 'hom' ? 'homozygous 2 copies' : (state === 'noncarrier' ? 'non-carrier' : 'carrier ≥1 copy')})`);

  host.innerHTML = `
    <p style="margin:0 0 10px;font-size:13px;"><strong>Selected subgroup:</strong> <span class="mono">${subIdx.length} / ${allIdx.length}</span> donors (${((subIdx.length / allIdx.length) * 100).toFixed(1)}%)${descBits.length ? ' &middot; ' + esc(descBits.join(' · ')) : ' &middot; Full cohort'}</p>
    <div class="two-col" style="margin-top:8px;">
      <div>
        <div class="note-line" style="font-weight:700;color:var(--ink);margin-bottom:6px;">Clade ORF &amp; retroelement burden (median vs. all 377)</div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Metric</th><th>Subgroup</th><th>All 377</th><th>&Delta;</th></tr></thead>
            <tbody>${burdenRows}</tbody>
          </table>
        </div>
        <div class="note-line" style="font-weight:700;color:var(--ink);margin:14px 0 6px;">Ancestry composition of selected subgroup (vs. full cohort)</div>
        ${spHtml}
      </div>
      <div>
        <div class="note-line" style="font-weight:700;color:var(--ink);margin-bottom:6px;">How other polymorphic dark-genome ORFs co-vary (largest % shifts)</div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Other ORF / Locus</th><th>Subgroup</th><th>All 377</th><th>&Delta;</th></tr></thead>
            <tbody>${markerRows}</tbody>
          </table>
        </div>
      </div>
    </div>`;
}

function renderDonorSummary() {
  const tb = document.getElementById('donor-summary-tbody');
  if (!tb || !DB.donors.length) return;
  const pops = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'];
  tb.innerHTML = pops.map(sp => {
    const sub = DB.donors.filter(d => d.sp === sp);
    return `<tr>
      <td><strong class="mono">${sp}</strong></td>
      <td class="mono">${sub.length}</td>
      <td class="mono">${medianAndIqr(sub.map(d => d.herv_orf))}</td>
      <td class="mono">${medianAndIqr(sub.map(d => d.rest_herv))}</td>
      <td class="mono">${medianAndIqr(sub.map(d => d.poly_l1rc))}</td>
      <td class="mono">${medianAndIqr(sub.map(d => d.poly_prov))}</td>
      <td class="mono">${medianAndIqr(sub.map(d => d.poly_sltr))}</td>
    </tr>`;
  }).join('');
}

function renderDonors() {
  const q = document.getElementById('d-q').value.trim().toLowerCase();
  const sp = document.getElementById('d-sp').value;
  const sex = document.getElementById('d-sex').value;

  donorHits = DB.donors.filter(d => {
    if (sp && d.sp !== sp) return false;
    if (sex && d.sex !== sex) return false;
    if (q && !`${d.id} ${d.sp} ${d.pop}`.toLowerCase().includes(q)) return false;
    return true;
  });

  const st = SORT_STATE.donors;
  donorHits.sort((a, b) => {
    let cmp = 0;
    if (st.col === 'id') cmp = a.id.localeCompare(b.id);
    else if (st.col === 'sp') cmp = (a.sp || 'ZZ').localeCompare(b.sp || 'ZZ') || (a.pop || '').localeCompare(b.pop || '');
    else cmp = (Number(a[st.col]) || 0) - (Number(b[st.col]) || 0);
    return cmp * st.dir;
  });
  updateSortHeaders('donors');

  document.getElementById('donor-count').textContent = `${donorHits.length} HPRC donors`;
  const totalPages = Math.max(1, Math.ceil(donorHits.length / PAGE_SIZE));
  dPage = Math.min(dPage, totalPages);
  const slice = donorHits.slice((dPage - 1) * PAGE_SIZE, dPage * PAGE_SIZE);
  document.getElementById('donors-tbody').innerHTML = slice.map(d => `<tr>
    <td class="mono"><strong>${esc(d.id)}</strong></td>
    <td><span class="mono">${esc(d.sp)}</span> <span class="note-line">${esc(d.pop)} · ${esc(d.sex)}</span></td>
    <td class="mono">${d.herv_orf.toLocaleString()}</td>
    <td class="mono">${d.rest_herv.toLocaleString()}</td>
    <td class="mono">${d.poly_l1rc.toLocaleString()}</td>
    <td class="mono">${d.poly_prov.toLocaleString()}</td>
    <td class="mono">${d.poly_sltr.toLocaleString()}</td>
  </tr>`).join('');
  renderPager('donors-pager', dPage, totalPages, donorHits.length, p => { dPage = p; renderDonors(); });
}

function exportDonors(fmt = 'tsv') {
  const arr = donorHits.length ? donorHits : DB.donors;
  const hdr = ['sample_id', 'superpopulation', 'population', 'karyotype', 'intact_herv_orfs', 'intact_l1_orfs', 'rescued_herv_orfs', 'rescued_l1_orfs', 'poly_proviruses', 'poly_solo_ltrs', 'active_dual_intact_l1s'];
  const rows = arr.map(d => [d.id, d.sp, d.pop, d.sex, d.herv_orf, d.l1_orf, d.rest_herv, d.rest_l1, d.poly_prov, d.poly_sltr, d.poly_l1rc]);
  exportTable(hdr, rows, 'PanDarkDB_HPRC_377_donors', fmt);
}

// =====================================================================
// LIVE DNA SEQUENCE FETCHER (UCSC hg38 & T2T-CHM13 hs1 CORS API)
// =====================================================================
function revComp(dna) {
  const mp = { A:'T', T:'A', C:'G', G:'C', N:'N', a:'t', t:'a', c:'g', g:'c', n:'n' };
  let out = '';
  for (let i = dna.length - 1; i >= 0; i--) out += mp[dna[i]] || 'N';
  return out;
}

async function fetchSheetDna(genome) {
  const r = DB.byUid[currentSheetUid];
  if (!r) return;
  const box = document.getElementById('dna-fetch-box');
  if (!box) return;
  box.style.display = 'block';
  box.innerHTML = `<div class="note-line">Fetching ${genome === 'hs1' ? 'T2T-CHM13' : 'GRCh38'} DNA sequence from UCSC...</div>`;

  try {
    let chrom = r.chrom;
    let intervals = [];
    let strand = r.strand || '+';
    let label = '';

    if (genome === 'hs1' && r.chm13) {
      const m = r.chm13.match(/^(chr[\dXYM]+):([\d,]+)-([\d,]+)$/);
      if (!m) throw new Error('T2T-CHM13 coordinates unavailable.');
      chrom = m[1];
      const s = parseInt(m[2].replace(/,/g, ''), 10);
      const e = parseInt(m[3].replace(/,/g, ''), 10);
      if (e - s > 25000) throw new Error(`Locus spans ${(e - s).toLocaleString()} bp (>25 kb cap). Use UCSC link below.`);
      intervals = [[s, e]];
      label = `T2T-CHM13 ${chrom}:${s.toLocaleString()}-${e.toLocaleString()} ${strand}`;
    } else if (r.kind === 'ncorf' && r.raw?.exons && r.raw.exons.length) {
      intervals = r.raw.exons;
      label = `GRCh38 spliced CDS · ${intervals.length} exon${intervals.length > 1 ? 's' : ''}`;
    } else if (r.kind === 'mei' && r.raw?.src === 'NONREF' && r.chrom && r.start > 0) {
      const s = Math.max(1, r.start - 250);
      const e = r.start + 250;
      intervals = [[s, e]];
      strand = '+';
      label = `GRCh38 flanking insertion site ±250 bp · ${chrom}:${s.toLocaleString()}-${e.toLocaleString()}`;
    } else if (r.chrom && r.chrom.startsWith('chr') && r.start > 0) {
      const e = Math.max(r.end || r.start + 1, r.start + 1);
      if (e - r.start > 25000) throw new Error(`Locus spans ${(e - r.start).toLocaleString()} bp (>25 kb cap). Use UCSC link below.`);
      intervals = [[r.start, e]];
      label = `GRCh38 genomic DNA · ${chrom}:${r.start.toLocaleString()}-${e.toLocaleString()} ${strand}`;
    } else {
      throw new Error('No contiguous coordinates available.');
    }

    const parts = [];
    for (const [s1, e1] of intervals) {
      const url = `https://api.genome.ucsc.edu/getData/sequence?genome=${genome};chrom=${chrom};start=${Math.max(0, s1 - 1)};end=${e1}`;
      const resp = await fetch(url);
      if (!resp.ok) throw new Error(`UCSC API HTTP ${resp.status}`);
      const d = await resp.json();
      parts.push((d.dna || '').toUpperCase());
    }
    let seq = parts.join('');
    if (strand === '-') seq = revComp(seq);

    const header = `>${r.name.replace(/\s+/g, '_')}|${genome}|${label}|${r.ensg || r.subId}`;
    lastFetchedDna = { header, seq, filename: `${r.name.replace(/[^A-Za-z0-9._-]+/g, '_')}_${genome}.fna` };
    const nonrefNote = (r.varTier === 'nonref' && genome === 'hg38' && r.raw?.edits)
      ? `<div class="confound-note" style="margin:6px 0 8px;">GRCh38 reference shown below. Non-ref HPRC ORF edits: <span class="mono">${esc(r.raw.edits)}</span></div>`
      : '';
    box.innerHTML = `${nonrefNote}<div class="code-block" style="max-height:170px;">${esc(header)}\n${esc(seq)}</div>
      <div style="margin-top:8px;display:flex;gap:8px;flex-wrap:wrap;align-items:center;">
        <button class="btn btn-sm" onclick="navigator.clipboard?.writeText(lastFetchedDna.header + '\\n' + lastFetchedDna.seq)">Copy DNA</button>
        <button class="btn btn-sm" onclick="dl(lastFetchedDna.filename, lastFetchedDna.header + '\\n' + lastFetchedDna.seq + '\\n', 'text/plain')">Download DNA (.fna)</button>
        <span class="note-line">${seq.length.toLocaleString()} nt · ${esc(label)}</span>
      </div>`;
  } catch (err) {
    box.innerHTML = `<div class="note-line" style="color:var(--warn);">Could not fetch DNA sequence: ${esc(err.message)}</div>`;
  }
}

async function fetchGenotypingFlanks() {
  const r = DB.byUid[currentSheetUid];
  if (!r || !r.chrom || !r.chrom.startsWith('chr') || !r.start) return;
  const box = document.getElementById('dna-fetch-box');
  if (!box) return;
  box.style.display = 'block';
  box.innerHTML = `<div class="note-line">Fetching GRCh38 ±400 bp genotyping flanks from UCSC...</div>`;
  try {
    const flank = 400;
    const ls = Math.max(1, r.start - flank);
    const le = Math.max(ls + 1, r.start - 1);
    const rs = Math.max(r.start, r.end || r.start) + 1;
    const re = rs + flank - 1;
    const [rL, rR] = await Promise.all([
      fetch(`https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=${r.chrom};start=${ls - 1};end=${le}`).then(x => x.json()),
      fetch(`https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=${r.chrom};start=${rs - 1};end=${re}`).then(x => x.json()),
    ]);
    const leftSeq = (rL.dna || '').toUpperCase();
    const rightSeq = (rR.dna || '').toUpperCase();
    const slug = r.name.replace(/[^A-Za-z0-9._-]+/g, '_');
    const fasta = `>${slug}_left_flank_400bp|hg38:${r.chrom}:${ls}-${le}\n${leftSeq}\n>${slug}_right_flank_400bp|hg38:${r.chrom}:${rs}-${re}\n${rightSeq}`;
    const primer3 = `${leftSeq}[NNNNNNNNNN]${rightSeq}`;
    lastFetchedDna = { header: '', seq: fasta, filename: `${slug}_PCR_flanks_400bp_hg38.fna`, primer3 };
    box.innerHTML = `<div class="code-block" style="max-height:170px;">${esc(fasta)}</div>
      <div style="margin-top:8px;display:flex;gap:8px;flex-wrap:wrap;align-items:center;">
        <button class="btn btn-sm" onclick="navigator.clipboard?.writeText(lastFetchedDna.primer3)">Copy Primer3 template</button>
        <button class="btn btn-sm" onclick="dl(lastFetchedDna.filename, lastFetchedDna.seq + '\\n', 'text/plain')">Download flanks (.fna)</button>
        <a class="btn btn-sm" href="https://www.primer3plus.com/" target="_blank" rel="noopener">Primer3Plus</a>
        <span class="note-line">400 bp upstream + 400 bp downstream · Primer3 target bracketed</span>
      </div>`;
  } catch (err) {
    box.innerHTML = `<div class="note-line" style="color:var(--warn);">Could not fetch flanking sequences: ${esc(err.message)}</div>`;
  }
}

// =====================================================================
// SLIDE-OVER DETAIL SHEET
// =====================================================================
function popBars(afr, amr, eas, eur, sas, isPct100 = true, cohortLabel = 'HPRC') {
  const rows = [['AFR', afr], ['AMR', amr], ['EAS', eas], ['EUR', eur], ['SAS', sas]].filter(([, v]) => v != null);
  if (!rows.length) return '';
  return `<div class="sheet-sec"><h4>Frequency by ancestry · ${esc(cohortLabel)}</h4>${rows.map(([p, v]) => {
    const pct = isPct100 ? Number(v) : Number(v) * 100;
    return `<div class="bar-row"><span>${p}</span><div class="bar-track"><div class="bar-fill" style="width:${Math.min(100, Math.max(0, pct)).toFixed(1)}%"></div></div><span style="text-align:right;">${pct.toFixed(1)}%</span></div>`;
  }).join('')}</div>`;
}

function arrayDistBars(dist, total) {
  if (!dist || !dist.length) return '';
  const maxN = Math.max(...dist.map(([, n]) => n), 1);
  return `<div class="sheet-sec"><h4>Tandem array copy-number distribution</h4>${dist.map(([cp, n]) => {
    const w = (n / maxN) * 100;
    const pct = total ? ((n / total) * 100).toFixed(1) : '';
    return `<div class="bar-row" style="grid-template-columns:64px 1fr 96px;"><span>${cp} cop${cp === 1 ? 'y' : 'ies'}</span><div class="bar-track"><div class="bar-fill" style="width:${w.toFixed(1)}%"></div></div><span style="text-align:right;">${n} · ${pct}%</span></div>`;
  }).join('')}</div>`;
}

function renderRegBlock(r) {
  if (!r.hasCcre && !r.hasTfbs && !r.teExonInfo && !r.polyTeInfo) return '';
  const tfBtns = r.tfbs
    ? r.tfbs.split(',').map(tf => `<button class="tf-btn" onclick="jumpToTfBrowse('${esc(tf.trim())}')">${esc(tf.trim())}</button>`).join(', ') +
      (r.ntf > 6 ? `<span class="note-line"> (+${r.ntf - 6} more TFs)</span>` : '')
    : '<span class="note-line">No ENCODE ChIP-seq TFBS cluster in window</span>';
  return `<div class="sheet-sec"><h4>Enhancers, TF binding sites &amp; TE-exon overlap</h4>
    <dl class="kv">
      <dt>ENCODE cCRE</dt><dd>${r.ccre ? `<strong>${esc(ccreHuman(r.ccre))}</strong>` : '<span class="note-line">None overlapping</span>'}</dd>
      <dt>Bound TFs (${r.ntf || 0})</dt><dd>${tfBtns}</dd>
      ${r.teExonInfo ? `<dt>${r.kind === 'mirna' || r.kind === 'lncrna' ? 'TE-exon overlap' : 'Overlapped RNA'}</dt><dd>${esc(r.teExonInfo)}</dd>` : ''}
      ${r.polyTeInfo ? `<dt>Polymorphic TE</dt><dd><strong>${esc(r.polyTeInfo)}</strong></dd>` : ''}
    </dl></div>`;
}

function renderFrameshiftRoutesTable(rt, pt) {
  if (!rt || !rt.n) return '';
  const n = rt.n;
  const rows = [
    ['Gag', 'AUG start', rt.gag],
    ['Gag-Pro', '−1 frameshift', rt.gag_pro],
    ['Gag-Pro-Pol', '−1/−1 frameshift', rt.gag_pro_pol],
  ];
  if (pt === 'Type 1') {
    rows.push(['Gag-Pro-Pol-Env', 'Frameshift + Δ292 Env frame', rt.gag_pro_pol_env || 0]);
    rows.push(['Type 1 Env (theoretical)', 'Δ292 Env reading frame · lacks signal peptide', rt.t1_env || 0]);
    rows.push(['Np9', 'Spliced accessory', rt.np9 || 0]);
  } else if (pt === 'Type 2') {
    rows.push(['Env', 'Spliced canonical Env', rt.env || 0]);
    rows.push(['Rec', 'Spliced accessory', rt.rec || 0]);
  } else {
    if (rt.env) rows.push(['Env', 'Spliced Env', rt.env]);
    if (rt.t1_env) rows.push(['Type 1 Env (theoretical)', 'Δ292 Env reading frame', rt.t1_env]);
    if (rt.rec) rows.push(['Rec', 'Spliced accessory', rt.rec]);
    if (rt.np9) rows.push(['Np9', 'Spliced accessory', rt.np9]);
  }
  const foot = pt === 'Type 1'
    ? 'Pol has no AUG start codon and requires Gag-Pro-Pol frameshifting. Type 1 Δ292 deletes the canonical Env signal peptide and Rec exon 1, but retains a theoretical Type 1 Env reading frame (and Gag-Pro-Pol-Env when upstream frameshifts are intact).'
    : 'Pol has no AUG start codon and is translated via Gag-Pro-Pol ribosomal frameshifting. Type 2 retains the canonical Env start/signal peptide and Rec exon 1.';
  return `<div class="sheet-sec"><h4>Canonical translation &amp; frameshift routes · ${n} haplotypes</h4>
    <div class="table-surface"><table>
      <thead><tr><th>Translation Route</th><th>Mechanism</th><th>Intact Haplotypes</th></tr></thead>
      <tbody>${rows.map(([name, mech, cnt]) => {
        const pct = ((cnt / n) * 100).toFixed(1);
        return `<tr><td class="mono"><strong>${esc(name)}</strong></td><td class="note-line">${esc(mech)}</td><td class="mono"><strong>${cnt}</strong> / ${n} · ${pct}%</td></tr>`;
      }).join('')}</tbody>
    </table></div>
    <p class="note-line" style="margin-top:6px;">${esc(foot)}</p></div>`;
}

function uniprotLinksHtml(upStr) {
  if (!upStr) return '<span class="note-line">Not in reviewed UniProtKB/Swiss-Prot</span>';
  return upStr.split(';').map(s => s.trim()).filter(Boolean).map(tok => {
    const acc = tok.split(/\s+/)[0];
    return `<a href="https://www.uniprot.org/uniprotkb/${esc(acc)}" target="_blank" rel="noopener">${esc(tok)}</a>`;
  }).join(' · ');
}

function humanizePfamDomains(domStr) {
  if (!domStr) return 'Retroviral / TE coding domain';
  const map = {
    RVT_1: 'Reverse transcriptase', RVT_2: 'Reverse transcriptase', RVT_thumb: 'RT thumb',
    RVT_connect: 'RT connection', RNase_H: 'RNase H', rve: 'Integrase core',
    Integrase_Zn: 'Integrase Zn-binding', IN_DBD_C: 'Integrase DNA-binding',
    Exo_endo_phos: 'Endonuclease (EN)', Transposase_22: 'ORF1p RNA chaperone',
    Gag_p10: 'Gag matrix (MA)', Gag_p24: 'Gag capsid (CA)', Gag_p24_C: 'Gag capsid C-term',
    Gag_p12: 'Gag p12', Gag_p30: 'Gag capsid (p30)', Retro_M: 'Gag matrix',
    'zf-CCHC': 'Nucleocapsid Zn-knuckle', RVP: 'Protease (PR)', RVP_2: 'Protease (PR)',
    Asp_protease: 'Protease', dUTPase: 'dUTPase', TLV_coat: 'Envelope (SU/TM)',
    'HERV-K_env_2': 'Envelope (SU/TM)', GP41: 'Envelope TM (gp41)', 'HERV-K_REC': 'Rec accessory',
  };
  const out = [];
  const seen = new Set();
  String(domStr).split(/[;,]+/).map(s => s.trim()).filter(Boolean).forEach(tok => {
    const nice = map[tok] || tok.replace(/_/g, ' ');
    if (!seen.has(nice)) { seen.add(nice); out.push(nice); }
  });
  return out.join(', ');
}

function classifyRetroClade(r) {
  const cls = r.raw?.cls || '';
  const fam = (r.raw?.fam || '').toUpperCase();
  const sub = (r.raw?.sub || '').toUpperCase();
  if (r.kind === 'hml2') return 'hml2';
  if (cls === 'NonLTR_Retrotransposon_LINE1' || fam === 'LINE-1' || sub.startsWith('L1')) return 'line1';
  if (fam === 'HERV-K' || /^HML-?\d/.test(sub)) return 'beta_hervk';
  if (fam === 'HERV-L' || fam === 'ERVL' || fam === 'MALR' || sub.startsWith('HERVL') || sub.startsWith('MLT') || sub.startsWith('THE1') || sub.startsWith('MST')) return 'spuma_hervl';
  if (cls === 'HERV_Retroviridae' || fam.startsWith('HERV') || fam.startsWith('ERV') || fam.startsWith('MER') || fam.startsWith('HARLEQUIN') || fam.startsWith('HUERS') || fam.startsWith('PRIMA')) return 'gamma_class1';
  return 'other';
}

function renderCladeArchitectureAndRoutes(r, linkedOrfs, l1) {
  const clade = classifyRetroClade(r);
  if (clade === 'hml2' || clade === 'other') return '';
  const byFt = {};
  (linkedOrfs || []).forEach(o => {
    const k = o.ft;
    if (!byFt[k] || (o.freq || 0) > (byFt[k].freq || 0)) byFt[k] = o;
  });
  const pctOf = o => o ? Math.round((o.freq || 0) * 100) : 0;
  const cntOf = o => o ? `${o.n_int} / 754` : '0 / 754';
  const fillOf = p => p >= 75 ? '#0b57a4' : (p >= 20 ? '#945200' : (p > 0 ? '#5c6670' : '#e6e6e6'));
  const txtOf = p => p > 0 ? '#ffffff' : '#525252';

  if (clade === 'line1') {
    const pO1 = l1 ? Math.round(((l1.o1h || 0) / 754) * 100) : pctOf(byFt.orf1p);
    const pO2 = l1 ? Math.round(((l1.o2h || 0) / 754) * 100) : Math.max(pctOf(byFt.orf2p), pctOf(byFt.pol), pctOf(byFt.orf2p_en));
    const nO1 = l1 ? `${l1.o1h} / 754` : cntOf(byFt.orf1p);
    const nO2 = l1 ? `${l1.o2h} / 754` : cntOf(byFt.orf2p || byFt.pol || byFt.orf2p_en);
    const dual = l1 ? (l1.tier === 'FULL_DUAL_INTACT_RC' ? 'Yes (dual-intact active)' : cleanClassLabel(l1.tier)) : (pO1 > 0 && pO2 > 0 ? 'Both ORFs detected' : 'Single / disrupted');
    return `<div class="sheet-sec"><h4>LINE-1 architecture &amp; bicistronic translation</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 76" width="100%" style="display:block;">
        <text x="2" y="13" font-size="10" font-weight="600" fill="#4d4d4d">${esc(r.raw?.sub || 'LINE-1')} non-LTR retrotransposon · intactness across 754 HPRC haplotypes</text>
        <rect x="2" y="23" width="66" height="25" rx="1" fill="#e0e0e0"/><text x="35" y="39" text-anchor="middle" font-size="9" font-weight="600" fill="#1a1a1a">5' UTR (Pol II)</text>
        <rect x="71" y="23" width="128" height="25" rx="1" fill="${fillOf(pO1)}"/><text x="135" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pO1)}">ORF1p ${pO1}%</text>
        <line x1="199" y1="35" x2="215" y2="35" stroke="#6b6b6b" stroke-width="1.5"/>
        <rect x="215" y="23" width="268" height="25" rx="1" fill="${fillOf(pO2)}"/><text x="349" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pO2)}">ORF2p (EN · RT · Cys) ${pO2}%</text>
        <rect x="486" y="23" width="52" height="25" rx="1" fill="#e0e0e0"/><text x="512" y="39" text-anchor="middle" font-size="9" font-weight="600" fill="#1a1a1a">3' Poly(A)</text>
        <text x="207" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">63 bp</text>
        <text x="349" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Unconventional termination–reinitiation (~1–5% ORF2p/ORF1p stoichiometry)</text>
      </svg></div>
      <div class="table-surface"><table>
        <thead><tr><th>Translation Route</th><th>Mechanism</th><th>Intact Haplotypes</th></tr></thead>
        <tbody>
          <tr><td class="mono"><strong>ORF1p</strong></td><td class="note-line">Cap-dependent AUG start · 338 aa RNA-binding chaperone</td><td class="mono"><strong>${nO1}</strong> (${pO1}%)</td></tr>
          <tr><td class="mono"><strong>ORF2p (EN + RT)</strong></td><td class="note-line">Bicistronic termination–reinitiation · 1,275 aa endonuclease &amp; RT</td><td class="mono"><strong>${nO2}</strong> (${pO2}%)</td></tr>
          <tr><td class="mono"><strong>Retrotransposition status</strong></td><td class="note-line">Requires cis-acting ORF1p + ORF2p</td><td class="mono">${esc(dual)}</td></tr>
        </tbody>
      </table></div></div>`;
  }

  const pGag = pctOf(byFt.gag);
  const pPro = pctOf(byFt.pro);
  const pPol = pctOf(byFt.pol);
  const pEnv = pctOf(byFt.env);

  if (clade === 'beta_hervk') {
    return `<div class="sheet-sec"><h4>Class II Betaretrovirus-like (${esc(r.raw?.sub || r.raw?.fam)}) architecture &amp; frameshift routes</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 76" width="100%" style="display:block;">
        <text x="2" y="13" font-size="10" font-weight="600" fill="#4d4d4d">${esc(r.raw?.sub || 'HERV-K')} provirus · coding intactness across 754 HPRC haplotypes</text>
        <rect x="2" y="23" width="44" height="25" rx="1" fill="#e0e0e0"/><text x="24" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="#1a1a1a">5' LTR</text>
        <rect x="49" y="23" width="95" height="25" rx="1" fill="${fillOf(pGag)}"/><text x="96" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pGag)}">Gag ${pGag}%</text>
        <rect x="147" y="23" width="64" height="25" rx="1" fill="${fillOf(pPro)}"/><text x="179" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pPro)}">Pro ${pPro}%</text>
        <rect x="214" y="23" width="136" height="25" rx="1" fill="${fillOf(pPol)}"/><text x="282" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pPol)}">Pol ${pPol}%</text>
        <rect x="353" y="23" width="138" height="25" rx="1" fill="${fillOf(pEnv)}"/><text x="422" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pEnv)}">Env ${pEnv}%</text>
        <rect x="494" y="23" width="44" height="25" rx="1" fill="#e0e0e0"/><text x="516" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="#1a1a1a">3' LTR</text>
        <text x="145" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">−1 fs</text>
        <text x="212" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">−1 fs</text>
        <text x="422" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Spliced subgenomic Env</text>
      </svg></div>
      <div class="table-surface"><table>
        <thead><tr><th>Canonical Route</th><th>Betaretrovirus Mechanism</th><th>Domain ORF Intactness</th></tr></thead>
        <tbody>
          <tr><td class="mono"><strong>Gag</strong></td><td class="note-line">AUG start on unspliced full-length transcript</td><td class="mono"><strong>${cntOf(byFt.gag)}</strong> (${pGag}%)</td></tr>
          <tr><td class="mono"><strong>Gag-Pro / Gag-Pro-Pol</strong></td><td class="note-line">Sequential −1 / −1 ribosomal frameshifts (Pol lacks an AUG start)</td><td class="mono">Pro ${pPro}% · Pol ${pPol}%</td></tr>
          <tr><td class="mono"><strong>Env</strong></td><td class="note-line">Spliced subgenomic envelope mRNA</td><td class="mono"><strong>${cntOf(byFt.env)}</strong> (${pEnv}%)</td></tr>
        </tbody>
      </table></div></div>`;
  }

  if (clade === 'spuma_hervl') {
    const pProPol = Math.max(pPro, pPol);
    return `<div class="sheet-sec"><h4>Class III Spumaretrovirus-like (${esc(r.raw?.sub || r.raw?.fam)}) architecture &amp; translation</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 76" width="100%" style="display:block;">
        <text x="2" y="13" font-size="10" font-weight="600" fill="#4d4d4d">${esc(r.raw?.sub || 'HERV-L')} Class III provirus · coding intactness across 754 HPRC haplotypes</text>
        <rect x="2" y="23" width="52" height="25" rx="1" fill="#e0e0e0"/><text x="28" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="#1a1a1a">5' LTR</text>
        <rect x="57" y="23" width="128" height="25" rx="1" fill="${fillOf(pGag)}"/><text x="121" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pGag)}">Gag ${pGag}%</text>
        <rect x="188" y="23" width="218" height="25" rx="1" fill="${fillOf(pProPol)}"/><text x="297" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pProPol)}">Pol (Pro · RT · IN · dUTPase) ${pProPol}%</text>
        <rect x="409" y="23" width="74" height="25" rx="1" fill="#f5f5f5" stroke="#cccccc" stroke-dasharray="3,2"/><text x="446" y="39" text-anchor="middle" font-size="8.5" fill="#6b6b6b">No Env</text>
        <rect x="486" y="23" width="52" height="25" rx="1" fill="#e0e0e0"/><text x="512" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="#1a1a1a">3' LTR</text>
        <text x="297" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Spumavirus-like spliced Pol mRNA · HERV-L / MaLR elements lack a canonical Env gene</text>
      </svg></div>
      <div class="table-surface"><table>
        <thead><tr><th>Canonical Route</th><th>Class III / Spumavirus-Like Mechanism</th><th>Domain ORF Intactness</th></tr></thead>
        <tbody>
          <tr><td class="mono"><strong>Gag</strong></td><td class="note-line">Unspliced full-length transcript</td><td class="mono"><strong>${cntOf(byFt.gag)}</strong> (${pGag}%)</td></tr>
          <tr><td class="mono"><strong>Pol (incl. dUTPase)</strong></td><td class="note-line">Independent spliced Pol mRNA (distinct from Gag-Pol fusion)</td><td class="mono">Pro ${pPro}% · Pol ${pPol}%</td></tr>
          <tr><td class="mono"><strong>Env</strong></td><td class="note-line">Absent in canonical HERV-L / ERVL clade</td><td class="mono">${pEnv ? cntOf(byFt.env) + ' (' + pEnv + '%)' : 'Absent'}</td></tr>
        </tbody>
      </table></div></div>`;
  }

  // Class I Gammaretrovirus-like (HERV-W, HERV-H, HERV-E, HERV-9, HERV-R, HERV-T, HERV-I, HERV-Fb1, etc.)
  const pPolAll = Math.max(pPro, pPol);
  return `<div class="sheet-sec"><h4>Class I Gammaretrovirus-like (${esc(r.raw?.sub || r.raw?.fam)}) architecture &amp; translation</h4>
    <div class="svg-flat"><svg viewBox="0 0 540 76" width="100%" style="display:block;">
      <text x="2" y="13" font-size="10" font-weight="600" fill="#4d4d4d">${esc(r.raw?.sub || r.raw?.fam)} Class I provirus · coding intactness across 754 HPRC haplotypes</text>
      <rect x="2" y="23" width="44" height="25" rx="1" fill="#e0e0e0"/><text x="24" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="#1a1a1a">5' LTR</text>
      <rect x="49" y="23" width="108" height="25" rx="1" fill="${fillOf(pGag)}"/><text x="103" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pGag)}">Gag ${pGag}%</text>
      <rect x="160" y="23" width="188" height="25" rx="1" fill="${fillOf(pPolAll)}"/><text x="254" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pPolAll)}">Pro-Pol (RT · IN) ${pPolAll}%</text>
      <rect x="351" y="23" width="140" height="25" rx="1" fill="${fillOf(pEnv)}"/><text x="421" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pEnv)}">Env ${pEnv}%</text>
      <rect x="494" y="23" width="44" height="25" rx="1" fill="#e0e0e0"/><text x="516" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="#1a1a1a">3' LTR</text>
      <text x="159" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">UAG readthrough</text>
      <text x="421" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Spliced subgenomic Env</text>
    </svg></div>
    <div class="table-surface"><table>
      <thead><tr><th>Canonical Route</th><th>Gammaretrovirus Mechanism</th><th>Domain ORF Intactness</th></tr></thead>
      <tbody>
        <tr><td class="mono"><strong>Gag</strong></td><td class="note-line">AUG start on unspliced full-length transcript</td><td class="mono"><strong>${cntOf(byFt.gag)}</strong> (${pGag}%)</td></tr>
        <tr><td class="mono"><strong>Gag-Pro-Pol</strong></td><td class="note-line">In-frame stop-codon suppression (UAG readthrough; Pol lacks an AUG start)</td><td class="mono">Pro ${pPro}% · Pol ${pPol}%</td></tr>
        <tr><td class="mono"><strong>Env</strong></td><td class="note-line">Spliced subgenomic envelope mRNA</td><td class="mono"><strong>${cntOf(byFt.env)}</strong> (${pEnv}%)</td></tr>
      </tbody>
    </table></div></div>`;
}

function renderMeiOrSoloSchematicSvg(r) {
  const x = r.raw;
  if (r.kind === 'mei' && x.cls === 'Alu') {
    return `<div class="sheet-sec"><h4>Alu SINE architecture (LINE-1 trans-mobilized)</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 66" width="100%" style="display:block;">
        <text x="2" y="13" font-size="10" font-weight="600" fill="#4d4d4d">${esc(x.sub)} · ${x.len} bp non-autonomous SINE (Pol III internal promoter; mobilized in trans by LINE-1 ORF2p)</text>
        <rect x="2" y="23" width="44" height="22" rx="1" fill="#e6e6e6"/><text x="24" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">5' TSD</text>
        <rect x="49" y="23" width="160" height="22" rx="1" fill="#0b57a4"/><text x="129" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">Left monomer (A/B box)</text>
        <rect x="212" y="23" width="44" height="22" rx="1" fill="#d4d4d4"/><text x="234" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">A-link</text>
        <rect x="259" y="23" width="168" height="22" rx="1" fill="#2c4c76"/><text x="343" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">Right monomer</text>
        <rect x="430" y="23" width="60" height="22" rx="1" fill="#e0e0e0"/><text x="460" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">Poly(A)</text>
        <rect x="493" y="23" width="45" height="22" rx="1" fill="#e6e6e6"/><text x="515" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">3' TSD</text>
        <text x="270" y="59" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Non-coding · frequently donates internal splice sites, Pol III promoters, or exonized Alu cassettes</text>
      </svg></div></div>`;
  }
  if (r.kind === 'mei' && x.cls === 'SVA') {
    return `<div class="sheet-sec"><h4>SVA composite retroposon architecture (LINE-1 trans-mobilized)</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 66" width="100%" style="display:block;">
        <text x="2" y="13" font-size="10" font-weight="600" fill="#4d4d4d">${esc(x.sub)} · ${x.len.toLocaleString()} bp hominid-specific composite retroposon</text>
        <rect x="2" y="23" width="38" height="22" rx="1" fill="#e6e6e6"/><text x="21" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">TSD</text>
        <rect x="43" y="23" width="76" height="22" rx="1" fill="#525252"/><text x="81" y="37" text-anchor="middle" font-size="8.5" font-weight="600" fill="#ffffff">(CCCTCT)n</text>
        <rect x="122" y="23" width="90" height="22" rx="1" fill="#2c4c76"/><text x="167" y="37" text-anchor="middle" font-size="8.5" font-weight="600" fill="#ffffff">Alu-like</text>
        <rect x="215" y="23" width="120" height="22" rx="1" fill="#0b57a4"/><text x="275" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">VNTR (GC-rich)</text>
        <rect x="338" y="23" width="110" height="22" rx="1" fill="#945200"/><text x="393" y="37" text-anchor="middle" font-size="8.5" font-weight="600" fill="#ffffff">SINE-R (HERV-K)</text>
        <rect x="451" y="23" width="46" height="22" rx="1" fill="#e0e0e0"/><text x="474" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">Poly(A)</text>
        <rect x="500" y="23" width="38" height="22" rx="1" fill="#e6e6e6"/><text x="519" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">TSD</text>
        <text x="270" y="59" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Mobilized in trans by LINE-1 ORF1p/ORF2p · VNTR &amp; SINE-R carry potent regulatory / KRAB-ZNF targets</text>
      </svg></div></div>`;
  }
  if (r.kind === 'sololtr') {
    return `<div class="sheet-sec"><h4>Recombined Solo-LTR architecture</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 64" width="100%" style="display:block;">
        <text x="2" y="13" font-size="10" font-weight="600" fill="#4d4d4d">${esc(x.sub)} · ${x.bp} bp solo-LTR (formed by 5'/3' LTR recombination deleting internal gag-pro-pol-env)</text>
        <rect x="2" y="23" width="54" height="22" rx="1" fill="#e6e6e6"/><text x="29" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">5' TSD</text>
        <rect x="59" y="23" width="212" height="22" rx="1" fill="#0b57a4"/><text x="165" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">U3 (Enhancer / Promoter · TFBS)</text>
        <rect x="274" y="23" width="94" height="22" rx="1" fill="#2c4c76"/><text x="321" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">R (TSS / PolyA)</text>
        <rect x="371" y="23" width="110" height="22" rx="1" fill="#525252"/><text x="426" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">U5</text>
        <rect x="484" y="23" width="54" height="22" rx="1" fill="#e6e6e6"/><text x="511" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">3' TSD</text>
        <text x="270" y="58" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Non-coding regulatory element · retains retroviral U3 transcription-factor binding sites</text>
      </svg></div></div>`;
  }
  return '';
}

// =====================================================================
// PER-LOCUS INTERACTIVE STRATIFIED / CONDITIONAL DIVERSITY EXPLORER
// =====================================================================
let LOCUS_STRAT_STATE = null;

function resolveLocusStratData(r) {
  if (!DB.hapDiv) return null;
  if (r.kind === 'hml2') {
    let entry = DB.hapDiv.hml2[r.raw?.loc] || DB.hapDiv.hml2[r.raw?.id];
    if (typeof entry === 'string') entry = DB.hapDiv.hml2[entry];
    if (entry && entry.rows && entry.rows.length) {
      return { mode: 'hml2', pt: entry.pt, n: entry.n, rows: entry.rows };
    }
  }
  const lid = r.raw?.id || r.raw?.lid;
  const pEntry = lid ? DB.hapDiv.poly[lid] : null;
  if (pEntry && pEntry.r && pEntry.r.length) {
    return { mode: 'poly', traits: pEntry.t, n: pEntry.n, rows: pEntry.r };
  }
  return null;
}

function renderLocusStratifierSection(r) {
  const data = resolveLocusStratData(r);
  LOCUS_STRAT_STATE = data ? { data } : null;
  if (!data) return '';

  const spChecks = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'].map(p =>
    `<label><input type="checkbox" class="ls-sp" value="${p}" checked onchange="updateLocusStratifier()" /> ${p}</label>`
  ).join('');

  let condControls = '';
  if (data.mode === 'hml2') {
    const isT1 = data.pt === 'Type 1';
    const orfOpts = [
      [0, 'Gag'],
      [1, 'Gag-Pro'],
      [2, 'Gag-Pro-Pol'],
      [3, isT1 ? 'Type 1 Env (theor.)' : 'Env'],
      [5, isT1 ? 'Np9' : 'Rec'],
    ];
    condControls = `
      <div class="strat-grp">
        <strong>Structure:</strong>
        <select id="ls-struct" onchange="updateLocusStratifier()">
          <option value="">Any structure</option>
          <option value="P">Provirus only</option>
          <option value="S">Solo-LTR only</option>
          <option value="F">Fragment only</option>
        </select>
      </div>
      <div class="strat-grp">
        <strong>Condition on ORF:</strong>
        <select id="ls-orf-bit" onchange="updateLocusStratifier()">
          <option value="">None (show all)</option>
          ${orfOpts.map(([b, lbl]) => `<option value="${b}">${esc(lbl)}</option>`).join('')}
        </select>
        <select id="ls-orf-val" onchange="updateLocusStratifier()">
          <option value="1">Intact</option>
          <option value="0">Disrupted / absent</option>
        </select>
      </div>`;
  } else {
    condControls = `
      <div class="strat-grp">
        <strong>Condition on feature:</strong>
        <select id="ls-orf-bit" onchange="updateLocusStratifier()">
          <option value="">None (show all)</option>
          ${data.traits.map((lbl, b) => `<option value="${b}">${esc(lbl)}</option>`).join('')}
        </select>
        <select id="ls-orf-val" onchange="updateLocusStratifier()">
          <option value="1">Present / intact</option>
          <option value="0">Absent / disrupted</option>
        </select>
      </div>`;
  }

  return `<div class="sheet-sec">
    <div style="display:flex;justify-content:space-between;align-items:baseline;gap:8px;border-bottom:1px solid var(--line);padding-bottom:5px;margin-bottom:8px;">
      <h4 style="margin:0;border:none;padding:0;">Explore conditional diversity by ancestry or intact ORF</h4>
      <button class="act-link" onclick="resetLocusStratifier()">Reset</button>
    </div>
    <div class="strat-controls">
      <div class="strat-grp"><strong>Ancestry:</strong> ${spChecks}</div>
      ${condControls}
    </div>
    <div id="locus-strat-body"></div>
  </div>`;
}

function resetLocusStratifier() {
  document.querySelectorAll('.ls-sp').forEach(cb => { cb.checked = true; });
  const st = document.getElementById('ls-struct'); if (st) st.value = '';
  const ob = document.getElementById('ls-orf-bit'); if (ob) ob.value = '';
  const ov = document.getElementById('ls-orf-val'); if (ov) ov.value = '1';
  updateLocusStratifier();
}

function updateLocusStratifier() {
  const host = document.getElementById('locus-strat-body');
  if (!host || !LOCUS_STRAT_STATE) return;
  const { data } = LOCUS_STRAT_STATE;
  const spSet = new Set([...document.querySelectorAll('.ls-sp:checked')].map(cb => cb.value));
  const structFilter = document.getElementById('ls-struct')?.value || '';
  const bitRaw = document.getElementById('ls-orf-bit')?.value ?? '';
  const hasBit = bitRaw !== '';
  const bitIdx = hasBit ? Number(bitRaw) : -1;
  const wantVal = Number(document.getElementById('ls-orf-val')?.value ?? 1);
  const valSel = document.getElementById('ls-orf-val');
  if (valSel) valSel.disabled = !hasBit;

  const pops = ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'];
  let totalAll = 0, totalSub = 0;
  const allSp = Object.fromEntries(pops.map(p => [p, 0]));
  const subSp = Object.fromEntries(pops.map(p => [p, 0]));

  if (data.mode === 'hml2') {
    const isT1 = data.pt === 'Type 1';
    const routes = [
      [0, 'Gag'],
      [1, 'Gag-Pro'],
      [2, 'Gag-Pro-Pol'],
      [3, isT1 ? 'Type 1 Env (theor.)' : 'Env'],
      ...(isT1 ? [[4, 'Gag-Pro-Pol-Env']] : []),
      [5, isT1 ? 'Np9' : 'Rec'],
    ];
    const allRt = Object.fromEntries(routes.map(([b]) => [b, 0]));
    const subRt = Object.fromEntries(routes.map(([b]) => [b, 0]));
    const subSt = { P: 0, S: 0, F: 0, A: 0 };

    data.rows.forEach(([sp, st, mask, cnt]) => {
      totalAll += cnt;
      if (sp in allSp) allSp[sp] += cnt;
      routes.forEach(([b]) => { if ((mask >> b) & 1) allRt[b] += cnt; });

      if (spSet.size < 5 && !spSet.has(sp)) return;
      if (structFilter && st !== structFilter) return;
      if (hasBit && (((mask >> bitIdx) & 1) !== wantVal)) return;

      totalSub += cnt;
      if (sp in subSp) subSp[sp] += cnt;
      subSt[st] = (subSt[st] || 0) + cnt;
      routes.forEach(([b]) => { if ((mask >> b) & 1) subRt[b] += cnt; });
    });

    if (!totalSub) {
      host.innerHTML = `<p class="note-line">0 haplotypes match this filter combination.</p>`;
      return;
    }

    const rtRows = routes.map(([b, lbl]) => {
      const sPct = (subRt[b] / totalSub) * 100;
      const aPct = (allRt[b] / totalAll) * 100;
      const isCond = hasBit && b === bitIdx;
      return `<tr>
        <td class="mono"><strong>${esc(lbl)}</strong>${isCond ? ' <span class="note-line">(conditioned)</span>' : ''}</td>
        <td class="mono"><strong>${sPct.toFixed(1)}%</strong> (${subRt[b]}/${totalSub})</td>
        <td class="mono">${aPct.toFixed(1)}%</td>
        <td class="mono">${fmtDeltaPct(sPct, aPct)}</td>
      </tr>`;
    }).join('');

    const spBars = pops.map(p => {
      const pct = (subSp[p] / totalSub) * 100;
      const base = (allSp[p] / totalAll) * 100;
      return `<div class="bar-row" style="grid-template-columns:40px 1fr 122px;">
        <span>${p}</span>
        <div class="bar-track"><div class="bar-fill" style="width:${pct.toFixed(1)}%"></div></div>
        <span style="text-align:right;">${pct.toFixed(1)}% (${subSp[p]}) ${fmtDeltaPct(pct, base)}</span>
      </div>`;
    }).join('');

    const stSummary = `Provirus ${subSt.P} · Solo-LTR ${subSt.S}${subSt.F ? ' · Fragment ' + subSt.F : ''}`;
    host.innerHTML = `
      <div class="note-line" style="margin-bottom:8px;color:var(--ink);"><strong>Matched:</strong> <span class="mono">${totalSub} / ${totalAll}</span> haplotypes (${((totalSub / totalAll) * 100).toFixed(1)}%) &middot; ${stSummary}</div>
      <div class="table-surface" style="margin-bottom:10px;"><table>
        <thead><tr><th>Translation Route</th><th>Filtered Subset</th><th>All Haps</th><th>&Delta;</th></tr></thead>
        <tbody>${rtRows}</tbody>
      </table></div>
      <div class="note-line" style="font-weight:700;color:var(--ink);margin-bottom:4px;">Ancestry breakdown of filtered haplotypes (vs. overall cohort)</div>
      ${spBars}`;
  } else {
    const allTr = data.traits.map(() => 0);
    const subTr = data.traits.map(() => 0);
    data.rows.forEach(([sp, mask, cnt]) => {
      totalAll += cnt;
      if (sp in allSp) allSp[sp] += cnt;
      data.traits.forEach((_, b) => { if ((mask >> b) & 1) allTr[b] += cnt; });

      if (spSet.size < 5 && !spSet.has(sp)) return;
      if (hasBit && (((mask >> bitIdx) & 1) !== wantVal)) return;

      totalSub += cnt;
      if (sp in subSp) subSp[sp] += cnt;
      data.traits.forEach((_, b) => { if ((mask >> b) & 1) subTr[b] += cnt; });
    });

    if (!totalSub) {
      host.innerHTML = `<p class="note-line">0 haplotypes match this filter combination.</p>`;
      return;
    }

    const trRows = data.traits.map((lbl, b) => {
      const sPct = (subTr[b] / totalSub) * 100;
      const aPct = (allTr[b] / totalAll) * 100;
      const isCond = hasBit && b === bitIdx;
      return `<tr>
        <td><strong>${esc(lbl)}</strong>${isCond ? ' <span class="note-line">(conditioned)</span>' : ''}</td>
        <td class="mono"><strong>${sPct.toFixed(1)}%</strong> (${subTr[b]}/${totalSub})</td>
        <td class="mono">${aPct.toFixed(1)}%</td>
        <td class="mono">${fmtDeltaPct(sPct, aPct)}</td>
      </tr>`;
    }).join('');

    const spBars = pops.map(p => {
      const pct = (subSp[p] / totalSub) * 100;
      const base = (allSp[p] / totalAll) * 100;
      return `<div class="bar-row" style="grid-template-columns:40px 1fr 122px;">
        <span>${p}</span>
        <div class="bar-track"><div class="bar-fill" style="width:${pct.toFixed(1)}%"></div></div>
        <span style="text-align:right;">${pct.toFixed(1)}% (${subSp[p]}) ${fmtDeltaPct(pct, base)}</span>
      </div>`;
    }).join('');

    host.innerHTML = `
      <div class="note-line" style="margin-bottom:8px;color:var(--ink);"><strong>Matched:</strong> <span class="mono">${totalSub} / ${totalAll}</span> HPRC haplotypes (${((totalSub / totalAll) * 100).toFixed(1)}%)</div>
      <div class="table-surface" style="margin-bottom:10px;"><table>
        <thead><tr><th>Polymorphic Feature / ORF</th><th>Filtered Subset</th><th>All 754</th><th>&Delta;</th></tr></thead>
        <tbody>${trRows}</tbody>
      </table></div>
      <div class="note-line" style="font-weight:700;color:var(--ink);margin-bottom:4px;">Ancestry breakdown of filtered haplotypes (vs. all 754)</div>
      ${spBars}`;
  }
}

function renderHml2SchematicSvg(x, pt) {
  const rt = x.routes;
  if (!rt || !rt.n) return '';
  const n = rt.n;
  const pct = c => Math.round(((c || 0) / n) * 100);
  const fillOf = p => p >= 75 ? '#0b57a4' : (p >= 20 ? '#945200' : (p > 0 ? '#5c6670' : '#e6e6e6'));
  const txtOf = p => p > 0 ? '#ffffff' : '#525252';
  const pGag = pct(rt.gag), pPro = pct(rt.gag_pro), pPol = pct(rt.gag_pro_pol);
  const pEnv = pt === 'Type 1' ? pct(rt.t1_env) : pct(rt.env);
  const pGppe = pct(rt.gag_pro_pol_env);
  const envLbl = pt === 'Type 1' ? `T1 Env (theor.) ${pEnv}%` : `Env ${pEnv}%`;
  const accLbl = pt === 'Type 1' ? `Np9 ${pct(rt.np9)}%` : `Rec ${pct(rt.rec)}%`;
  return `<div class="svg-flat">
    <svg viewBox="0 0 540 90" width="100%" style="display:block;">
      <text x="2" y="13" font-size="10" font-weight="600" fill="#4d4d4d">${esc(pt || 'HML-2')} provirus architecture · intactness across ${n} haplotypes</text>
      <rect x="2" y="23" width="44" height="25" rx="1" fill="#e0e0e0"/><text x="24" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="#1a1a1a">5' LTR</text>
      <rect x="49" y="23" width="95" height="25" rx="1" fill="${fillOf(pGag)}"/><text x="96" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pGag)}">Gag ${pGag}%</text>
      <rect x="147" y="23" width="64" height="25" rx="1" fill="${fillOf(pPro)}"/><text x="179" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pPro)}">Pro ${pPro}%</text>
      <rect x="214" y="23" width="136" height="25" rx="1" fill="${fillOf(pPol)}"/><text x="282" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(pPol)}">Gag-Pro-Pol ${pPol}%</text>
      <rect x="353" y="23" width="138" height="25" rx="1" fill="${fillOf(pEnv)}"/><text x="425" y="39" text-anchor="middle" font-size="9" font-weight="600" fill="${txtOf(pEnv)}">${esc(envLbl)}</text>
      <rect x="494" y="23" width="44" height="25" rx="1" fill="#e0e0e0"/><text x="516" y="39" text-anchor="middle" font-size="9.5" font-weight="600" fill="#1a1a1a">3' LTR</text>
      ${pt === 'Type 1' ? `<rect x="353" y="21" width="11" height="29" rx="1" fill="#ffffff" stroke="#a61c1c" stroke-width="1.2" stroke-dasharray="2,1"/><text x="358" y="61" text-anchor="middle" font-size="8.5" fill="#a61c1c">Δ292</text>` : ''}
      ${pt === 'Type 1' && pGppe > 0 ? `<text x="265" y="79" text-anchor="middle" font-size="8.5" fill="#4d4d4d">Gag-Pro-Pol-Env route: ${pGppe}%</text>` : ''}
      <path d="M 374 52 Q 438 72 494 52" fill="none" stroke="#0b57a4" stroke-width="1.2" stroke-dasharray="3,2"/>
      <text x="442" y="79" text-anchor="middle" font-size="9" font-weight="600" fill="#0b57a4">${esc(accLbl)} (spliced)</text>
      <text x="145" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">−1 fs</text>
      <text x="212" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">−1 fs</text>
    </svg></div>`;
}

function renderRnaTeBarSvg(r) {
  const pct = r.raw?.te_pct || 0;
  const lbl = (r.kind === 'lncrna' || r.kind === 'pseudogene') ? `${r.raw.te_nx}/${r.raw.nx} exons overlap TEs · ${pct}% of spliced length` : `${pct}% of miRNA hairpin derived from TEs`;
  const wTe = Math.max(0, Math.min(100, pct)) * 5.2;
  return `<div class="svg-card">
    <svg viewBox="0 0 540 48" width="100%" style="display:block;">
      <text x="10" y="13" font-size="10" font-weight="600" fill="#4b5563">${esc(lbl)}</text>
      <rect x="10" y="21" width="520" height="15" rx="1" fill="#e2e8f0"/>
      <rect x="10" y="21" width="${wTe.toFixed(1)}" height="15" rx="1" fill="${r.hasPolyTe ? '#a15500' : '#1b4f8a'}"/>
      <text x="16" y="32" font-size="9.5" font-weight="600" fill="${pct >= 18 ? '#ffffff' : '#1b2430'}">${pct > 0 ? esc((r.raw.te_cls || 'TE') + ' · ' + pct + '%') : '0% TE overlap'}</text>
    </svg></div>`;
}

// Interactive zoomable & pannable local genomic neighborhood track
let LOCUS_VIEW = { uid: '', chrom: '', origCenter: 0, center: 0, half: 50000 };

function fmtWindowBp(half) {
  if (half >= 1000000) return `±${(half / 1000000).toFixed(1)} Mb`;
  return `±${Math.round(half / 1000)} kb`;
}

function zoomLocusTrack(factor) {
  if (!LOCUS_VIEW.uid) return;
  LOCUS_VIEW.half = Math.max(2000, Math.min(1000000, Math.round(LOCUS_VIEW.half * factor)));
  renderLocalLocusTrackInto();
}

function resetLocusTrack() {
  if (!LOCUS_VIEW.uid) return;
  LOCUS_VIEW.center = LOCUS_VIEW.origCenter;
  LOCUS_VIEW.half = LOCUS_VIEW.origHalf || 50000;
  renderLocalLocusTrackInto();
}

function drawGeneModelSvg(item, yMid, xOf, winStart, winEnd, color, exonH, isCurrent) {
  const s = Math.max(winStart, item.start);
  const e = Math.min(winEnd, Math.max(item.end || item.start + 1, item.start + 1));
  const x1 = Math.max(20, Math.min(520, xOf(s)));
  const x2 = Math.max(20, Math.min(520, xOf(e)));
  const spanW = Math.max(isCurrent ? 6 : 4, x2 - x1);
  const halfH = exonH / 2;

  // Non-reference insertion site (e.g. K113, AluYb8, SVA_F absent from GRCh38): draw crisp insertion caret + vertical pin
  const isNonrefPoint = item.varTier === 'nonref' && ((item.end || item.start) - item.start) <= 10;
  if (isNonrefPoint) {
    const cx = Math.max(22, Math.min(518, xOf(item.start)));
    if (isCurrent) {
      return `<polygon points="${(cx - 5).toFixed(1)},${(yMid - 6).toFixed(1)} ${(cx + 5).toFixed(1)},${(yMid - 6).toFixed(1)} ${cx.toFixed(1)},${(yMid + 4).toFixed(1)}" fill="${color}"/>
        <line x1="${cx.toFixed(1)}" y1="${(yMid + 4).toFixed(1)}" x2="${cx.toFixed(1)}" y2="260" stroke="${color}" stroke-width="1.2" stroke-dasharray="3,2" opacity="0.55"/>`;
    }
    return `<polygon points="${(cx - 3.5).toFixed(1)},${(yMid - 4).toFixed(1)} ${(cx + 3.5).toFixed(1)},${(yMid - 4).toFixed(1)} ${cx.toFixed(1)},${(yMid + 3).toFixed(1)}" fill="${color}"/>`;
  }

  if (Array.isArray(item.exons) && item.exons.length > 1) {
    // True UCSC/Ensembl-style exon-intron gene model
    let out = `<line x1="${x1.toFixed(1)}" y1="${yMid}" x2="${Math.max(x1 + 2, x2).toFixed(1)}" y2="${yMid}" stroke="${color}" stroke-width="${isCurrent ? '1.6' : '1.2'}"/>`;
    // Subtle strand ticks along long introns
    if (spanW > 46 && (item.strand === '+' || item.strand === '-')) {
      const dir = item.strand === '+' ? 1 : -1;
      for (let tx = x1 + 20; tx < x2 - 14; tx += 34) {
        out += `<polyline points="${(tx - dir * 2.5).toFixed(1)},${(yMid - 2.3).toFixed(1)} ${tx.toFixed(1)},${yMid} ${(tx - dir * 2.5).toFixed(1)},${(yMid + 2.3).toFixed(1)}" fill="none" stroke="${color}" stroke-width="0.9" opacity="0.7"/>`;
      }
    }
    item.exons.forEach((ex, i) => {
      const es = ex[0], ee = ex[1];
      if (ee < winStart || es > winEnd) return;
      const ex1 = Math.max(20, Math.min(519, xOf(Math.max(winStart, es))));
      const ex2 = Math.max(20, Math.min(520, xOf(Math.min(winEnd, ee))));
      const ew = Math.max(isCurrent ? 2.6 : 2.2, ex2 - ex1);
      const ebp = Math.max(1, ee - es + 1);
      out += `<rect x="${ex1.toFixed(1)}" y="${(yMid - halfH).toFixed(1)}" width="${ew.toFixed(1)}" height="${exonH}" rx="0.5" fill="${color}"><title>${esc(item.name)} · Exon ${i + 1}/${item.exons.length} · ${esc(item.chrom)}:${es.toLocaleString()}-${ee.toLocaleString()} (${ebp.toLocaleString()} bp)</title></rect>`;
    });
    return out;
  }
  return `<rect x="${x1.toFixed(1)}" y="${(yMid - halfH).toFixed(1)}" width="${Math.min(spanW, 520 - x1).toFixed(1)}" height="${exonH}" rx="1" fill="${color}"/>`;
}

function renderLocalLocusTrackInto() {
  const r = DB.byUid[LOCUS_VIEW.uid];
  const host = document.getElementById('locus-track-svg-host');
  const lbl = document.getElementById('locus-win-lbl');
  const listEl = document.getElementById('locus-near-list');
  if (!r || !host) return;

  const { center, half } = LOCUS_VIEW;
  const winStart = Math.max(0, center - half);
  const winEnd = center + half;
  const trackChrom = LOCUS_VIEW.chrom || r.chrom;
  const nearAll = DB.unified
    .filter(x => x.uid !== r.uid && x.cat !== 'teorf' && x.chrom === trackChrom && x.start > 0 && x.end >= winStart && x.start <= winEnd)
    .sort((a, b) => {
      // Prioritize multi-exon overlapping/nearby transcripts & TEs closest to center
      const aOv = (a.end >= r.start && a.start <= r.end) ? 0 : 1;
      const bOv = (b.end >= r.start && b.start <= r.end) ? 0 : 1;
      if (aOv !== bOv) return aOv - bOv;
      return Math.abs((a.start + (a.end || a.start)) / 2 - center) - Math.abs((b.start + (b.end || b.start)) / 2 - center);
    });

  if (lbl) lbl.textContent = `${fmtWindowBp(half)} · ${nearAll.length} element${nearAll.length === 1 ? '' : 's'} in view`;

  const xOf = pos => 20 + ((pos - winStart) / Math.max(1, winEnd - winStart)) * 500;

  // Pack up to 16 nearby features into non-overlapping UCSC-style horizontal lanes (multi-exon models get full span)
  const plotted = nearAll.slice(0, 16);
  const lanes = []; // each lane stores array of [x1, x2]
  const placed = [];
  plotted.forEach(n => {
    const sx = Math.max(20, Math.min(516, xOf(Math.max(winStart, n.start))));
    const ex = Math.max(sx + 6, Math.min(520, xOf(Math.min(winEnd, Math.max(n.end || n.start + 1, n.start + 1)))));
    const shortLbl = trimText(String(n.name || '').replace(/^GEVE_/, ''), 18) + (n.exons && n.exons.length > 1 ? ` (${n.exons.length} ex)` : '');
    const lblW = Math.min(130, shortLbl.length * 5.2 + 8);
    const occStart = Math.max(20, sx);
    const occEnd = Math.max(ex + 6, Math.min(520, sx + lblW + 6));
    let laneIdx = lanes.findIndex(intervals => intervals.every(([a, b]) => occEnd < a || occStart > b));
    if (laneIdx === -1) {
      if (lanes.length >= 6) return;
      laneIdx = lanes.length;
      lanes.push([]);
    }
    lanes[laneIdx].push([occStart, occEnd]);
    placed.push({ n, laneIdx, sx, ex, shortLbl });
  });

  const laneH = 22;
  const topY = 24;
  const neighStartY = 50;
  const axisY = neighStartY + Math.max(1, lanes.length) * laneH + 6;
  const svgH = axisY + 20;

  // Grid ticks
  const ticks = [0, 0.25, 0.5, 0.75, 1].map(f => {
    const x = 20 + f * 500;
    const bp = winStart + f * (winEnd - winStart);
    const tStr = half < 15000 ? `${(bp / 1e6).toFixed(4)} Mb` : `${(bp / 1e6).toFixed(2)} Mb`;
    const anc = f === 0 ? 'start' : (f === 1 ? 'end' : 'middle');
    return `<line x1="${x.toFixed(1)}" y1="12" x2="${x.toFixed(1)}" y2="${axisY}" stroke="#ebebeb" stroke-width="1"/>
      <line x1="${x.toFixed(1)}" y1="${axisY}" x2="${x.toFixed(1)}" y2="${axisY + 4}" stroke="#888888" stroke-width="1"/>
      <text x="${x.toFixed(1)}" y="${axisY + 14}" text-anchor="${anc}" font-size="8.5" font-family="Menlo,Consolas,monospace" fill="#6b6b6b">${tStr}</text>`;
  }).join('');

  // Lane 0: Current focused locus (with separated exons if multi-exon, or insertion caret if non-ref!)
  const curItem = (r.start > 0) ? r : { ...r, chrom: trackChrom, start: LOCUS_VIEW.origCenter, end: LOCUS_VIEW.origCenter };
  const isNonrefPoint = curItem.varTier === 'nonref' && ((curItem.end || curItem.start) - curItem.start) <= 10;
  const curSuffix = isNonrefPoint
    ? ' · non-ref insertion (GRCh38)'
    : (curItem.varTier === 'nonref' ? ' · non-ref ORF (GRCh38 locus)' : '') + (curItem.exons && curItem.exons.length > 1 ? ` · ${curItem.exons.length} exons` : '');
  const curLabel = `${trimText(curItem.name, 22)}${curSuffix}`;
  const estLblW = curLabel.length * 5.2;
  const rawX = xOf(Math.max(winStart, curItem.start));
  const curX = Math.max(20, Math.min(520 - estLblW, rawX));
  const curModel = drawGeneModelSvg(curItem, topY, xOf, winStart, winEnd, '#0b57a4', 10, true);
  const curSvg = `<g>
    <title>${esc(curItem.name)} · ${esc(trackChrom)}:${curItem.start.toLocaleString()}-${(curItem.end || curItem.start).toLocaleString()} (current locus)</title>
    <text x="${curX.toFixed(1)}" y="14" font-size="8.5" font-weight="700" font-family="Menlo,Consolas,monospace" fill="#0b57a4">${esc(curLabel)}</text>
    ${curModel}
  </g>`;

  // Neighbor packed lanes
  const itemsSvg = placed.map(({ n, laneIdx, sx, shortLbl }) => {
    const yMid = neighStartY + laneIdx * laneH + 10;
    const isRna = n.cat === 'lncrna' || n.cat === 'mirna' || n.cat === 'pseudogene' || n.cat === 'noncoding';
    const color = isRna ? '#1b7340' : (n.hasCcre ? '#dc6803' : '#52606d');
    const model = drawGeneModelSvg(n, yMid, xOf, winStart, winEnd, color, isRna ? 8 : 7, false);
    const lx = Math.max(20, Math.min(430, sx));
    return `<g style="cursor:pointer" onclick="openRecordSheet(DB.byUid['${esc(n.uid)}'])">
      <title>${esc(n.name)} · ${esc(n.typeLabel)}${n.exons && n.exons.length > 1 ? ` (${n.exons.length} exons)` : ''} · ${esc(n.varLabel)}</title>
      <text x="${lx.toFixed(1)}" y="${(yMid - 5.5).toFixed(1)}" font-size="8" font-family="Menlo,Consolas,monospace" fill="#374151">${esc(shortLbl)}</text>
      ${model}
    </g>`;
  }).join('');

  host.innerHTML = `<svg id="locus-track-svg" viewBox="0 0 540 ${svgH}" width="100%" style="display:block;cursor:grab;user-select:none;">
    ${ticks}
    <line x1="20" y1="${topY + 13}" x2="520" y2="${topY + 13}" stroke="#e2e7ed" stroke-width="1" stroke-dasharray="2,2"/>
    ${curSvg}
    ${itemsSvg}
    <line x1="20" y1="${axisY}" x2="520" y2="${axisY}" stroke="#9aa5b4" stroke-width="1"/>
  </svg>`;

  if (listEl) {
    const shown = nearAll.slice(0, 8);
    listEl.innerHTML = shown.length
      ? shown.map(n => {
          const kb = Math.round((n.start - r.start) / 1000);
          const ov = n.end >= r.start && n.start <= r.end;
          const distLbl = ov ? 'overlaps' : `${kb > 0 ? '+' : ''}${kb} kb`;
          const exTag = n.exons && n.exons.length > 1 ? ` · ${n.exons.length} exons` : '';
          return `<button class="near-item" onclick="openRecordSheet(DB.byUid['${esc(n.uid)}'])">
            <span><strong class="mono">${esc(n.name)}</strong> <span class="note-line">· ${esc(n.typeLabel)}${exTag} · ${esc(n.varLabel)}</span></span>
            <span class="mono note-line" style="white-space:nowrap;">${distLbl}</span>
          </button>`;
        }).join('')
      : `<div class="note-line">No other elements in ${fmtWindowBp(half)}. Scroll out to widen the window.</div>`;
  }
}

function initLocusTrackControls() {
  const card = document.getElementById('locus-track-card');
  if (!card || card._bound) return;
  card._bound = true;
  card.addEventListener('wheel', e => {
    e.preventDefault();
    const factor = e.deltaY < 0 ? 0.72 : 1.38;
    zoomLocusTrack(factor);
  }, { passive: false });

  let dragStartX = null;
  let dragStartCenter = 0;
  card.addEventListener('mousedown', e => {
    if (e.target.closest('button, g')) return;
    dragStartX = e.clientX;
    dragStartCenter = LOCUS_VIEW.center;
  });
  window.addEventListener('mousemove', e => {
    if (dragStartX === null) return;
    const rect = card.getBoundingClientRect();
    const dxFrac = (e.clientX - dragStartX) / Math.max(200, rect.width);
    LOCUS_VIEW.center = Math.max(0, Math.round(dragStartCenter - dxFrac * (2 * LOCUS_VIEW.half)));
    renderLocalLocusTrackInto();
  });
  window.addEventListener('mouseup', () => { dragStartX = null; });
}

function renderNearbyHtml(r) {
  let chrom = r.chrom;
  let start = r.start;
  let end = r.end || r.start;
  let contextNote = '';
  if (!(chrom && chrom.startsWith('chr') && start > 0)) {
    const bandKey = (r.band || '').toLowerCase();
    const cb = bandKey && DB.cytoByName[bandKey];
    if (!cb) return '';
    chrom = cb[0];
    start = Math.round((cb[1] + cb[2]) / 2);
    end = start;
    contextNote = ` (${r.band} cytoband context)`;
  }
  const span = Math.max(1000, end - start);
  const initHalf = Math.max(25000, Math.min(250000, Math.round(span * 1.4)));
  const center = Math.round((start + end) / 2);
  LOCUS_VIEW = { uid: r.uid, chrom, origCenter: center, center, half: initHalf, origHalf: initHalf };
  return `<div class="sheet-sec">
    <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;margin-bottom:6px;flex-wrap:wrap;">
      <h4 style="margin:0;border:none;padding:0;">Local genomic neighborhood · ${esc(chrom)}${esc(contextNote)}</h4>
      <div class="link-bar">
        <span id="locus-win-lbl" class="note-line mono"></span>
        <span class="sep-dot">&middot;</span>
        <button class="act-link" onclick="zoomLocusTrack(0.5)">Zoom in</button><span class="sep-dot">&middot;</span>
        <button class="act-link" onclick="zoomLocusTrack(2)">Zoom out</button><span class="sep-dot">&middot;</span>
        <button class="act-link" onclick="resetLocusTrack()">Reset</button>
      </div>
    </div>
    <div id="locus-track-card" class="svg-flat" title="Scroll wheel to zoom · drag to pan">
      <div id="locus-track-svg-host"></div>
      <div class="note-line" style="margin-top:4px;">Blue = current (▼ = non-ref insertion site) · Green = lncRNA / pseudogene / miRNA (bars = exons, lines = introns) · Orange = ENCODE cCRE · Gray = TE · Scroll to zoom, drag to pan</div>
    </div>
    <div id="locus-near-list" class="near-list"></div>
  </div>`;
}

function linkifyPanBio(s) {
  let h = esc(s);
  h = h.replace(/\bPMID[:=\s]+(\d{6,9})\b/g, (m, id) =>
    `<a href="https://pubmed.ncbi.nlm.nih.gov/${id}/" target="_blank" rel="noopener">PMID:${id}</a>`);
  h = h.replace(/\b(rs\d{4,12})\b/g, (m, id) =>
    `<a href="https://www.ncbi.nlm.nih.gov/snp/${id}" target="_blank" rel="noopener">${id}</a>`);
  h = h.replace(/\b(ENSG\d{11}(?:\.\d+)?)\b/g, (m, id) =>
    `<a href="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=${id.split('.')[0]}" target="_blank" rel="noopener">${id}</a>`);
  h = h.replace(/\b(ENST\d{11}(?:\.\d+)?)\b/g, (m, id) =>
    `<a href="https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t=${id.split('.')[0]}" target="_blank" rel="noopener">${id}</a>`);
  return h;
}

function renderPanRefsHtml(r) {
  const refs = [];
  const seen = new Set();
  const add = (label, url) => {
    if (url && !seen.has(url)) { seen.add(url); refs.push({ label, url }); }
  };

  if (r.kind === 'mei') {
    add('Logsdon et al., Nature 2025 (HGSVC3 long-read MEIs)', 'https://pubmed.ncbi.nlm.nih.gov/40702183/');
  } else {
    add('Liao et al., Nature 2023 (HPRC human pangenome)', 'https://pubmed.ncbi.nlm.nih.gov/37165242/');
  }
  if (r.kind === 'hml2') {
    add('Subramanian et al., Retrovirology 2011 (HML-2 catalog)', 'https://pubmed.ncbi.nlm.nih.gov/22067224/');
    if (/K113/i.test(r.name + ' ' + (r.raw?.alias || ''))) {
      add('Turner et al., Curr Biol 2001 (HERV-K113)', 'https://pubmed.ncbi.nlm.nih.gov/11591322/');
    }
    if (r.hml2Type === 'Type 1') {
      add('Armbruester et al., Clin Cancer Res 2002 (Type 1 Np9)', 'https://pubmed.ncbi.nlm.nih.gov/12060620/');
    }
  }
  if (r.kind === 'lncrna' || r.kind === 'pseudogene' || r.kind === 'noncoding' || r.kind === 'mirna') {
    add('Frankish et al., Nucleic Acids Res 2023 (GENCODE)', 'https://pubmed.ncbi.nlm.nih.gov/36420896/');
  }
  if (r.kind === 'ncorf') {
    const orig = String(r.origin || '') + ' ' + String(r.raw?.id || '');
    if (/GENCODE|norep/i.test(orig)) add('Mudge et al., Nat Biotechnol 2022 (GENCODE Ribo-seq)', 'https://pubmed.ncbi.nlm.nih.gov/35831657/');
    if (/nuORF/i.test(orig)) add('Ouspenskaia et al., Nat Biotechnol 2022 (nuORFdb)', 'https://pubmed.ncbi.nlm.nih.gov/34663921/');
    if (/^ERVV-[12]/i.test(r.name)) add('Esnault et al., PLoS Genet 2013 (EnvV2)', 'https://pubmed.ncbi.nlm.nih.gov/23555306/');
    if (r.raw?.gtex != null) add('GTEx Consortium, Science 2020', 'https://pubmed.ncbi.nlm.nih.gov/32913098/');
  }
  if (r.hasCcre || r.hasTfbs) {
    add('ENCODE Project Consortium, Nature 2020 (ENCODE v3 cCREs / TFBS)', 'https://pubmed.ncbi.nlm.nih.gov/32728249/');
  }
  if (r.hasGwas || r.kind === 'epigenome') {
    add('Taylor et al., Nature 2024 (MAGE eQTL / sQTL)', 'https://pubmed.ncbi.nlm.nih.gov/39020179/');
  }
  const gList = DB.gwasByLocus[r.raw?.id || r.raw?.lid || ''] || [];
  gList.slice(0, 5).forEach(g => {
    const ms = String(g.stat || '').match(/PMID=(\d{6,9})/g) || [];
    ms.forEach(tok => {
      const id = tok.replace('PMID=', '');
      add(`GWAS PubMed PMID:${id} (${trimText(g.target, 42)})`, `https://pubmed.ncbi.nlm.nih.gov/${id}/`);
    });
  });

  if (!refs.length) return '';
  return `<div class="sheet-sec"><h4>Primary references &amp; data sources</h4>
    <ul class="ref-list">${refs.map(it =>
      `<li><a href="${esc(it.url)}" target="_blank" rel="noopener">${esc(it.label)} ${bi('box-arrow-up-right', 11)}</a></li>`
    ).join('')}</ul></div>`;
}

function openRecordSheet(r) {
  if (!r) return;
  currentSheetUid = r.uid;
  const copyBtn = document.getElementById('sheet-copy-btn');
  if (copyBtn) copyBtn.innerHTML = `${bi('link-45deg', 12)} Copy link`;

  const x = r.raw;
  let body = `<div class="sheet-sec"><h4>Summary &amp; Provenance</h4><p style="margin:0 0 12px;font-size:14px;">${statusDot(r.varTier, r.varLabel)} — ${esc(r.how)}</p>`;

  if (r.kind === 'mei') {
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} ${esc(x.st || '.')}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Element &amp; length</dt><dd><strong>${esc(x.sub)}</strong> · ${esc(x.cls)} · ${x.len.toLocaleString()} bp</dd>
      <dt>Reference status</dt><dd>${x.src === 'NONREF' ? 'Non-reference insertion absent from GRCh38' : 'Present in GRCh38, polymorphically absent in humans'}</dd>
      <dt>Allele frequency</dt><dd>${((x.af ?? 0) * 100).toFixed(1)}% · ${x.np}/${x.nh} haplotypes · Fst ${x.fst ?? 0}</dd>
      ${x.tsd ? `<dt>Target-site dup</dt><dd class="mono">${esc(x.tsd)}</dd>` : ''}
      ${x.tail ? `<dt>Poly-A/T tail</dt><dd>${esc(x.tail)}</dd>` : ''}
    </dl></div>`;
    body += renderMeiOrSoloSchematicSvg(r);
    body += popBars(x.afr, x.amr, x.eas, x.eur, x.sas, false, 'HGSVC3');
    body += renderRegBlock(r);
    body += `<div class="sheet-sec"><h4>Genomic DNA &amp; PCR genotyping flanks</h4>
      <div class="link-bar">
        <button class="act-link" onclick="fetchSheetDna('hg38')">Fetch ${x.src === 'NONREF' ? 'GRCh38 insertion site ±250 bp' : 'GRCh38 element DNA'} (.fna)</button><span class="sep-dot">&middot;</span>
        <button class="act-link" onclick="fetchGenotypingFlanks()">Genotyping flanks ±400 bp (Primer3)</button>
      </div>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
  } else if (r.kind === 'mirna') {
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} ${esc(x.st || '.')} · ${x.bp} bp${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>RepeatMasker TE</dt><dd>${x.te_sub ? `<strong>${x.te_pct}% TE-derived</strong> · ${esc(x.te_cls)}: ${esc(x.te_sub)}` : 'No RepeatMasker TE overlap'}</dd>
      ${x.poly_te ? `<dt>Polymorphic TE</dt><dd><strong>${esc(x.poly_te)}</strong></dd>` : ''}
    </dl></div>`;
    body += renderRnaTeBarSvg(r);
    body += renderRegBlock(r);
    body += `<div class="sheet-sec"><h4>Hairpin DNA sequence</h4>
      <button class="btn btn-sm" onclick="fetchSheetDna('hg38')">Fetch GRCh38 hairpin DNA (.fna)</button>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
  } else if (r.kind === 'lncrna' || r.kind === 'pseudogene') {
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>Biotype</dt><dd>${esc(r.typeLabel)}</dd>
      <dt>Ensembl ID</dt><dd class="mono">${linkifyPanBio(x.ensg)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} ${esc(x.st || '.')}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Exon structure</dt><dd>${x.nx} merged exon${x.nx === 1 ? '' : 's'} · ${x.exbp.toLocaleString()} exonic bp</dd>
      <dt>TE-exon overlap</dt><dd>${x.te_nx > 0 ? `<strong>${x.te_nx}/${x.nx} exons overlap TEs</strong> · ${x.te_bp.toLocaleString()} bp · ${x.te_pct}% of spliced length<br/><span class="note-line">${esc(x.te_cls)} — ${esc(x.te_sub)}</span>` : 'No TE-overlapping exons'}</dd>
      ${x.poly_te ? `<dt>Polymorphic TE</dt><dd><strong>${esc(x.poly_te)}</strong></dd>` : ''}
      ${x.gtex != null ? `<dt>Healthy GTEx max</dt><dd>${x.gtex} TPM · ${esc(x.gtis || '')}</dd>` : ''}
      ${x.top ? `<dt>Cancer RNA</dt><dd>${esc(cleanCancerText(x.top))}</dd>` : ''}
    </dl></div>`;
    body += renderRnaTeBarSvg(r);
    body += renderRegBlock(r);
    if (x.bp <= 25000) {
      body += `<div class="sheet-sec"><h4>Genomic DNA sequence</h4>
        <button class="btn btn-sm" onclick="fetchSheetDna('hg38')">Fetch GRCh38 DNA (.fna)</button>
        <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
    }
  } else if (r.kind === 'ncorf') {
    const exonStr = x.exons && x.exons.length ? `${x.exons.length} exon${x.exons.length > 1 ? 's' : ''} · ${x.exons.map(([a, b]) => `${a.toLocaleString()}–${b.toLocaleString()}`).join(', ')}` : '—';
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>Reference genome</dt><dd>${esc(r.refGenome)}</dd>
      <dt>ORF / Transcript</dt><dd class="mono">${linkifyPanBio([x.id, r.tx, r.ensg].filter(Boolean).join(' · '))}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${x.s ? `${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} ${esc(x.st)}` : `${esc(x.c)} ${esc(x.st)}`}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      ${x.exons && x.exons.length ? `<dt>CDS exons</dt><dd class="mono" style="font-size:12px;">${esc(exonStr)}</dd>` : ''}
      <dt>UniProtKB</dt><dd>${uniprotLinksHtml(r.uniprot)}</dd>
      <dt>Length / Start</dt><dd>${x.aa} aa · GRCh38 ${x.ref_aa} aa · start ${esc(x.sc)}</dd>
      <dt>Healthy ceiling</dt><dd>${x.gtex !== null ? `${x.gtex} TPM · ${esc(x.tis || 'GTEx max')}` : 'Not in GTEx v8'}</dd>
      <dt>Coding variants</dt><dd>${esc(x.edits || 'No coding variants')}</dd>
    </dl></div>`;
    body += popBars(x.afr, x.amr, x.eas, x.eur, x.sas, true);
    body += renderRegBlock(r);

    body += `<div class="sheet-sec"><h4>Amino acid &amp; genetic sequences</h4>`;
    if (x.seq) {
      const faaHdr = `>${x.id}|${x.sym}|${x.c}:${x.s}-${x.e}(${x.st})|${r.refGenome}`;
      body += `<div class="code-block" style="max-height:170px;">${esc(faaHdr)}\n${esc(x.seq)}</div>
        <div style="margin-top:8px;display:flex;gap:8px;flex-wrap:wrap;">
          <button class="btn btn-sm" onclick="navigator.clipboard?.writeText('${esc(x.seq)}')">Copy AA</button>
          <button class="btn btn-sm" onclick="dl('${esc(x.sym)}_${esc(x.id)}.faa','${esc(faaHdr)}\\n${esc(x.seq)}\\n','text/plain')">Download AA (.faa)</button>
          ${x.s > 0 ? `<button class="btn btn-sm" onclick="fetchSheetDna('hg38')">Fetch ${x.exons && x.exons.length ? 'spliced CDS DNA' : 'GRCh38 DNA'}</button>` : ''}
          <a class="btn btn-primary btn-sm" href="https://dmworstell.github.io/DarkEpi/#screen?seq=${encodeURIComponent(x.seq)}&name=${encodeURIComponent(x.sym)}" target="_blank" rel="noopener">Screen epitopes in DarkEpi</a>
        </div>`;
    } else if (x.s > 0) {
      body += `<button class="btn btn-sm" onclick="fetchSheetDna('hg38')">Fetch GRCh38 DNA sequence</button>`;
    }
    body += `<div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
  } else if (r.kind === 'hml2' || r.kind === 'locus') {
    const locId = x.id;
    const allTraits = DB.traitsByLocus[locId] || (r.trait ? [r.trait] : []);
    const tr = allTraits[0] || r.trait;
    const linkedOrfs = DB.orfsByLocus[locId] || [];
    const linkedEpi = DB.epiByLocus[locId] || [];
    const linkedGwas = DB.gwasByLocus[locId] || [];
    const l1 = r.l1 || DB.l1ByLocus[locId];
    const cnv = r.cnv;
    const hml2Pt = r.kind === 'hml2' ? (x.pt || '') : '';
    const hml2TypeLine = hml2Pt === 'Type 1'
      ? 'Type 1 · Δ292 · Np9'
      : (hml2Pt === 'Type 2' ? 'Type 2 · Canonical Env · Rec' : '');

    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${x.s > 0 ? `${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} ${esc(x.st || '.')}${r.band ? ' · ' + esc(r.band) : ''}` : `Not placed in GRCh38 · ${esc(x.c)}`}</dd>
      ${r.chm13 ? `<dt>T2T-CHM13 coords</dt><dd class="mono">${esc(r.chm13)}</dd>` : ''}
      <dt>Element</dt><dd>${r.kind === 'hml2' ? `HERV-K HML-2 · ${esc(cleanClassLabel(x.et))}${x.alias ? ' · ' + esc(x.alias) : ''}` : `${esc(x.fam)} / ${esc(x.sub)}`}</dd>
      ${hml2TypeLine ? `<dt>HML-2 subtype</dt><dd><strong>${esc(hml2TypeLine)}</strong></dd>` : ''}
      ${r.kind === 'hml2' && x.acc ? `<dt>Accessory ORF</dt><dd><strong>${esc(x.acc)}</strong>${x.acc_st ? ' — ' + esc(x.acc_st) : ''}</dd>` : ''}
      ${r.uniprot ? `<dt>UniProtKB</dt><dd>${uniprotLinksHtml(r.uniprot)}</dd>` : ''}
      <dt>Presence</dt><dd>${x.nh ? `${((x.pf ?? 0) * 100).toFixed(1)}% · ${x.np}/${x.nh} haplotypes` : 'See structural spectrum below'}</dd>
      <dt>Copy number / Array</dt><dd>${cnv ? (cnv.mc > 0 || cnv.max_cp > 1 ? `<strong>${cnv.mc} multi-copy haplotypes · max ${cnv.max_cp}x/hap</strong> · ${cnv.scope === 'physical_locus' ? 'Physical locus' : 'Array bucket'}` : `Single-copy across ${cnv.el} eligible haps`) : `${x.prv} provirus · ${x.sltr} solo-LTR`}</dd>
      ${l1 ? `<dt>LINE-1 activity</dt><dd><strong>${esc(cleanClassLabel(l1.tier))}</strong> · ORF1 ${l1.o1h}/754 (${l1.o1aa} aa) · ORF2 ${l1.o2h}/754 (${l1.o2aa} aa)</dd>` : ''}
      ${x.gn || x.gc ? `<dt>Nearest gene</dt><dd>${esc(x.gn || x.gc)}</dd>` : ''}
      ${tr ? `<dt>Polymorphic trait</dt><dd>${esc(cleanClassLabel(tr.cat))} — ${esc(tr.def || '')}</dd>` : ''}
      ${tr || l1 ? `<dt>Short-read tag</dt><dd>${tr?.tag ? `${linkifyPanBio(tr.tag)} · r² = ${tr.r2?.toFixed(2) ?? '—'}` : (l1?.r2 != null ? `Best 1KGP SNP r² = ${l1.r2.toFixed(2)}` : 'Long-read only')}</dd>` : ''}
    </dl></div>`;

    if (r.kind === 'hml2' && x.routes) {
      body += renderHml2SchematicSvg(x, hml2Pt);
      body += renderFrameshiftRoutesTable(x.routes, hml2Pt);
    } else {
      body += renderCladeArchitectureAndRoutes(r, linkedOrfs, l1);
    }
    body += renderLocusStratifierSection(r);
    if (cnv && cnv.dist && cnv.dist.length) {
      body += arrayDistBars(cnv.dist, cnv.kn || cnv.el);
    }
    if (cnv) {
      body += `<div class="sheet-sec"><h4>Structural &amp; copy-number spectrum</h4>
        <div class="table-surface"><table>
          <thead><tr><th>Pre-integ</th><th>Solo-LTR</th><th>Provirus</th><th>Del-prov</th><th>Remnant</th><th>Multi-copy</th><th>Max cp</th></tr></thead>
          <tbody><tr>
            <td class="mono">${cnv.pre}</td><td class="mono">${cnv.sltr}</td><td class="mono">${cnv.prv}</td>
            <td class="mono">${cnv.delp}</td><td class="mono">${cnv.rem}</td><td class="mono"><strong>${cnv.mc}</strong></td><td class="mono"><strong>${cnv.max_cp}</strong></td>
          </tr></tbody>
        </table></div>
        <p class="note-line" style="margin-top:6px;">${esc(cnv.obs)}</p></div>`;
    }

    if (tr) body += popBars(tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false);
    else if (l1 && l1.afr != null) body += popBars(l1.afr, l1.amr, l1.eas, l1.eur, l1.sas, false);
    else if (r.kind === 'hml2') body += popBars(x.afr, null, x.eas, x.eur, null, false);

    body += renderRegBlock(r);

    if (linkedOrfs.length) {
      body += `<div class="sheet-sec"><h4>Reading-frame coding intactness (754 HPRC haplotypes)</h4>
        <p class="note-line" style="margin:0 0 8px;">Share of HPRC haplotypes carrying an uninterrupted coding ORF matching canonical retroelement protein domains inside this locus (GRCh38 reference length &rarr; modal HPRC haplotype length).</p>
        <div class="table-surface"><table>
          <colgroup><col style="width:46%" /><col style="width:30%" /><col style="width:24%" /></colgroup>
          <thead><tr><th>Reading Frame &amp; Protein Domains</th><th>Ref &rarr; Modal</th><th>Intact</th></tr></thead>
          <tbody>${linkedOrfs.map(o => {
            const fl = formatOrfLabel(o, hml2Pt);
            return `<tr>
              <td><strong class="mono">${esc(fl.title)}</strong>${fl.note ? `<span class="sub" style="color:var(--warn);">${esc(fl.note)}</span>` : ''}<span class="sub">${esc(humanizePfamDomains(o.dom))}</span></td>
              <td class="mono">${o.ref_aa} &rarr; ${o.mod_aa} aa<span class="sub">max ${o.max_aa} aa${o.n_res ? ' · ' + o.n_res + ' restored' : ''}</span></td>
              <td class="mono">${((o.freq ?? 0) * 100).toFixed(1)}%<span class="sub">${o.n_int}/754 haps</span></td>
            </tr>`;
          }).join('')}</tbody>
        </table></div></div>`;
    }

    if ((x.s > 0 && x.c.startsWith('chr')) || r.chm13) {
      const dnaLinks = [];
      if (x.s > 0 && x.c.startsWith('chr')) {
        dnaLinks.push(`<button class="act-link" onclick="fetchSheetDna('hg38')">Fetch GRCh38 DNA (.fna)</button>`);
        dnaLinks.push(`<button class="act-link" onclick="fetchGenotypingFlanks()">Genotyping flanks ±400 bp</button>`);
      }
      if (r.chm13) dnaLinks.push(`<button class="act-link" onclick="fetchSheetDna('hs1')">Fetch T2T-CHM13 DNA (.fna)</button>`);
      body += `<div class="sheet-sec"><h4>Genomic DNA &amp; PCR genotyping flanks</h4>
        <div class="link-bar">${dnaLinks.join('<span class="sep-dot">&middot;</span>')}</div>
        <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
    }

    if (linkedGwas.length) {
      body += `<div class="sheet-sec"><h4>Linked GWAS &amp; MAGE eQTL/sQTL hits</h4>
        <div class="table-surface"><table>
          <colgroup><col style="width:22%" /><col style="width:28%" /><col style="width:50%" /></colgroup>
          <thead><tr><th>Type</th><th>Tag SNP</th><th>Trait / Gene</th></tr></thead>
          <tbody>${linkedGwas.slice(0, 8).map(g => `<tr>
            <td>${esc(cleanClassLabel(g.type))}</td>
            <td class="mono">${g.rsid ? linkifyPanBio(g.rsid) : '—'}<span class="sub">r² = ${g.r2 != null ? g.r2.toFixed(2) : '—'}</span></td>
            <td>${esc(g.target)}<span class="sub">${linkifyPanBio(g.stat)}</span></td>
          </tr>`).join('')}</tbody>
        </table></div></div>`;
    }

    if (linkedEpi.length) {
      body += `<div class="sheet-sec"><h4>Epigenome &amp; long-read RNA</h4>
        <dl class="kv">${linkedEpi.map(e => `<dt>${esc(cleanClassLabel(e.mod))}</dt><dd>Effect ${e.eff} · q=${esc(e.q)} · ${esc(e.notes)}</dd>`).join('')}</dl></div>`;
    }
  } else if (r.kind === 'noncoding') {
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>Ensembl ID</dt><dd class="mono">${linkifyPanBio(x.ensg)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} ${esc(x.st)} · ${x.bp.toLocaleString()} bp${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Healthy somatic</dt><dd>${x.gtex != null && x.gtex >= 0 ? x.gtex + ' TPM' : '—'} · ${esc(x.gtis || '—')}</dd>
      <dt>Cancer RNA</dt><dd>${esc(cleanCancerText(x.top) || `${x.bc} ${x.bpct}%`)}</dd>
    </dl></div>
    <div class="sheet-sec"><h4>Genomic DNA sequence</h4>
      <button class="btn btn-sm" onclick="fetchSheetDna('hg38')">Fetch GRCh38 DNA (.fna)</button>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div>
    </div>`;
  } else if (r.kind === 'sololtr') {
    const linkedGwas = DB.gwasByLocus[x.lid] || [];
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} · ${x.bp} bp${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Subfamily</dt><dd>${esc(x.fam)} / ${esc(x.sub)}</dd>
      <dt>Allele frequency</dt><dd>${((x.af ?? 0) * 100).toFixed(1)}% · Fst ${x.fst ?? '—'}</dd>
      <dt>Flanking 5mC &Delta;</dt><dd>${x.mc5 ?? '—'}</dd>
      ${x.gwas ? `<dt>GWAS</dt><dd>${esc(x.gwas)}</dd>` : ''}
    </dl></div>`;
    body += renderMeiOrSoloSchematicSvg(r);
    body += renderLocusStratifierSection(r);
    body += popBars(x.afr, x.amr, x.eas, x.eur, x.sas, false);
    body += renderRegBlock(r);
    body += `<div class="sheet-sec"><h4>Genomic DNA &amp; PCR genotyping flanks</h4>
      <div class="link-bar">
        <button class="act-link" onclick="fetchSheetDna('hg38')">Fetch GRCh38 DNA (.fna)</button><span class="sep-dot">&middot;</span>
        <button class="act-link" onclick="fetchGenotypingFlanks()">Genotyping flanks ±400 bp</button>
      </div>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
    if (linkedGwas.length) {
      body += `<div class="sheet-sec"><h4>Linked GWAS &amp; QTL hits</h4>
        <dl class="kv">${linkedGwas.slice(0, 6).map(g => `<dt>${esc(cleanClassLabel(g.type))}</dt><dd>${esc(g.target)} · ${g.rsid ? linkifyPanBio(g.rsid) : '—'} · r²=${g.r2?.toFixed(2) ?? '—'}${g.stat ? ' · ' + linkifyPanBio(g.stat) : ''}</dd>`).join('')}</dl></div>`;
    }
  } else if (r.kind === 'epigenome') {
    body += `<dl class="kv">
      <dt>Assay</dt><dd>${esc(cleanClassLabel(x.mod))}</dd>
      <dt>Trait ID</dt><dd class="mono">${esc(x.tid)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${esc(x.c)}:${x.pos.toLocaleString()}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Effect / FDR q</dt><dd>${x.eff} · q = ${esc(x.q)}</dd>
      <dt>Notes</dt><dd>${esc(x.notes)}</dd>
    </dl></div>`;
  } else if (r.kind === 'teorf') {
    const fl = formatOrfLabel(x, x.pt);
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} ${esc(x.st)}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Reading frame</dt><dd><strong>${esc(fl.title)}</strong>${fl.note ? ' — ' + esc(fl.note) : ''}<br/><span class="note-line mono">${esc((x.dom || '—').replace(/;/g, ', '))}</span></dd>
      <dt>GRCh38 &rarr; Modal</dt><dd>${x.ref_aa} aa &rarr; ${x.mod_aa} aa · max ${x.max_aa} aa</dd>
      <dt>Intact haplotypes</dt><dd>${x.n_int} / 754 · ${((x.freq ?? 0) * 100).toFixed(1)}%</dd>
      <dt>Restored / Lost</dt><dd>${x.n_res} restored · ${x.n_lost} lost</dd>
    </dl></div>`;
    body += popBars(x.afr, x.amr, x.eas, x.eur, x.sas, false);
    body += `<div class="sheet-sec"><h4>Genomic DNA &amp; PCR genotyping flanks</h4>
      <div style="display:flex;gap:8px;flex-wrap:wrap;">
        <button class="btn btn-sm" onclick="fetchSheetDna('hg38')">Fetch GRCh38 DNA (.fna)</button>
        <button class="btn btn-sm" onclick="fetchGenotypingFlanks()">Genotyping flanks ±400 bp</button>
      </div>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
  }

  body += renderNearbyHtml(r);
  body += renderPanRefsHtml(r);

  const linkRow = [];
  const isPinned = compareMap.has(r.uid);
  linkRow.push(`<button class="act-link ${isPinned ? 'active' : ''}" onclick="togglePin('${esc(r.uid)}');openRecordSheet(DB.byUid['${esc(r.uid)}'])">${isPinned ? '✓ Pinned to compare' : '+ Pin to compare'}</button>`);
  if (r.chrom && r.chrom.startsWith('chr') && r.start > 0) {
    linkRow.push(`<a class="act-link" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${r.chrom}:${Math.max(1, r.start - 500)}-${Math.max(r.end, r.start + 500) + 500}" target="_blank" rel="noopener">UCSC hg38 ${bi('box-arrow-up-right', 11)}</a>`);
  }
  if (r.chm13) {
    linkRow.push(`<a class="act-link" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hs1&position=${encodeURIComponent(r.chm13.replace(/,/g, ''))}" target="_blank" rel="noopener">UCSC T2T-CHM13 ${bi('box-arrow-up-right', 11)}</a>`);
  }
  const epSearch = r.kind === 'hml2' && r.raw.alias ? r.raw.alias.split(',')[0].trim() : r.name.split(' ')[0];
  linkRow.push(`<a class="act-link" href="https://dmworstell.github.io/DarkEpi/#find?q=${encodeURIComponent(epSearch)}" target="_blank" rel="noopener">Check epitopes in DarkEpi ${bi('box-arrow-up-right', 11)}</a>`);
  body += `<div class="link-bar" style="padding-top:10px;border-top:1px solid var(--line-soft);">${linkRow.join('<span class="sep-dot">&middot;</span>')}</div>`;

  openSheet(r.name, `${r.typeLabel}${r.typeSub ? ' · ' + r.typeSub : ''} · ${r.subId}`, body);
  if (LOCUS_STRAT_STATE) updateLocusStratifier();
  if (LOCUS_VIEW.uid === r.uid && document.getElementById('locus-track-svg-host')) {
    renderLocalLocusTrackInto();
    initLocusTrackControls();
  }
}

function exportCurrentSheetRecord() {
  if (!currentSheetUid && compareMap.size) return exportCompare('tsv');
  const r = DB.byUid[currentSheetUid];
  if (!r) return;
  const { hdr, rows } = buildUnifiedExportRows([r]);
  exportTable(hdr, rows, `PanDarkDB_${r.name.replace(/[^A-Za-z0-9._-]+/g, '_')}`, 'tsv');
}

function copyCurrentSheetLink() {
  if (!currentSheetUid) return;
  const url = `${window.location.origin}${window.location.pathname}#lookup?uid=${encodeURIComponent(currentSheetUid)}`;
  navigator.clipboard?.writeText(url).catch(() => {});
  const btn = document.getElementById('sheet-copy-btn');
  if (btn) { btn.innerHTML = `${bi('check2', 12)} Copied`; setTimeout(() => { btn.innerHTML = `${bi('link-45deg', 12)} Copy link`; }, 1500); }
}

// =====================================================================
// TAB 4: FASTA BUILDER
// =====================================================================
function updateFastaPreview() {
  const a1 = document.getElementById('fb-a1').checked;
  const a2 = document.getElementById('fb-a2').checked;
  const b = document.getElementById('fb-b').checked;
  const alt = document.getElementById('fb-alt').checked;
  const k113 = document.getElementById('fb-k113').checked;

  filteredFasta = DB.fasta.filter(r => {
    const id = r.id;
    return (a1 && id.startsWith('HPRC_A1|')) || (a2 && id.startsWith('HPRC_A2|')) ||
           (b && (id.startsWith('GENC_B|') || id.startsWith('NUORF_B|') || id.startsWith('POSCTRL|'))) ||
           (alt && id.startsWith('HPRC_ALT|')) || (k113 && id.includes('HERV-K113'));
  });
  document.getElementById('fb-count').textContent = filteredFasta.length;
  const prev = filteredFasta.slice(0, 8).map(r => `>${r.id} ${r.desc}\n${r.seq}`).join('\n');
  document.getElementById('fb-preview').textContent = prev + (filteredFasta.length > 8 ? `\n\n# ... ${filteredFasta.length - 8} more sequences` : '');
}

function downloadCustomFasta() {
  dl(`PanDarkDB_HPRC_${filteredFasta.length}seqs.fasta`, filteredFasta.map(r => `>${r.id} ${r.desc}\n${r.seq}`).join('\n') + '\n', 'text/plain');
}
function downloadCustomManifest() {
  dl(`PanDarkDB_HPRC_${filteredFasta.length}seqs.tsv`, ['id\tlen_aa\tdesc\tseq'].concat(filteredFasta.map(r => `${r.id}\t${r.seq.length}\t${r.desc}\t${r.seq}`)).join('\n'), 'text/tab-separated-values');
}

function renderPager(elId, page, totalPages, totalRows, onGo) {
  const el = document.getElementById(elId);
  el.innerHTML = `<span>Showing ${totalRows ? (page - 1) * PAGE_SIZE + 1 : 0}–${Math.min(page * PAGE_SIZE, totalRows)} of ${totalRows.toLocaleString()}</span>
    <div style="display:flex;gap:8px;">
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
