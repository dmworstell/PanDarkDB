// PanDarkDB — Human Dark-Genome Pangenome Variation Atlas
const DB = {
  unified: [], defaultCatalog: null, fasta: [], donors: [], gwasAll: [], hapDiv: null, hml2Gtex: null,
  hml2DepthCnv: {}, segdupDepthCnv: { _meta: {}, loci: {} }, consProfiles: { cons: {}, loci: {} },
  cytobands: [], cytoByName: {},
  traitsByLocus: {}, orfsByLocus: {}, epiByLocus: {}, gwasByLocus: {}, l1ByLocus: {},
  byUid: {}, legacyTeorfByUid: {},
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
let sheetHistory = [];
let currentSheetEntry = null;
let lastAppliedHash = '';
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

const FIBER_HUB_URL = 'https://fiberseq.github.io/UCSC-Fiber-seq-hub/hub.txt';
const FIBER_GROUPS = {
  cohort: { label: 'HPRC Cohort', color: '#0f766e' },
  stem:   { label: 'Stem / iPSC', color: '#6d28d9' },
  immune: { label: 'Immune / Blood', color: '#0f766e' },
  gi:     { label: 'GI / Liver', color: '#b45309' },
  solid:  { label: 'Lung / Breast / Kidney', color: '#1d4ed8' },
};
// [id, shortLbl, fullLbl, desc, group, ucscTrack] — all 15 distinct human cell lines in the UCSC Fiber-seq FIRE Compendium
const FIBER_LINEAGES = [
  ['H1',      'H1',      'H1 hESC',        'Embryonic stem cell',      'stem',   'fireCompendium_H1_PM00010_peaks'],
  ['H9',      'H9',      'H9 hESC',        'Embryonic stem cell',      'stem',   'fireCompendium_H9_PM00011_peaks'],
  ['WTC-11',  'WTC-11',  'WTC-11 iPSC',    'Induced pluripotent stem', 'stem',   'fireCompendium_WTC_11_PS01388_peaks'],
  ['GM12878', 'GM12878', 'GM12878 LCL',    'Lymphoblastoid B-cell',    'immune', 'fireCompendium_GM12878_PM00001_peaks'],
  ['K562',    'K562',    'K562 Myeloid',   'Erythroleukemia',          'immune', 'fireCompendium_K562_PM00004_peaks'],
  ['Jurkat',  'Jurkat',  'Jurkat T-cell',  'T-lymphocyte',             'immune', 'fireCompendium_Jurkat_PM00009_peaks'],
  ['THP-1',   'THP-1',   'THP-1 Monocyte', 'Monocyte / macrophage',    'immune', 'fireCompendium_THP_1_PM00007_peaks'],
  ['Hap1',    'Hap1',    'Hap1 Myeloid',   'Near-haploid CML',         'immune', 'fireCompendium_Hap1_PM00008_peaks'],
  ['HepG2',   'HepG2',   'HepG2 Liver',    'Hepatocellular / liver',   'gi',     'fireCompendium_HepG2_PM00005_peaks'],
  ['HCT116',  'HCT116',  'HCT116 Colon',   'Colorectal carcinoma',     'gi',     'fireCompendium_HCT116_PS01314_peaks'],
  ['Caco-2',  'Caco-2',  'Caco-2 Gut',     'Intestinal epithelial',    'gi',     'fireCompendium_Caco_2_PS01319_peaks'],
  ['Panc1',   'Panc1',   'Panc1 Pancreas', 'Pancreatic ductal',        'gi',     'fireCompendium_Panc1_PM00006_peaks'],
  ['A549',    'A549',    'A549 Lung',      'Lung adenocarcinoma',      'solid',  'fireCompendium_A549_PS01302_peaks'],
  ['MCF-7',   'MCF-7',   'MCF-7 Breast',   'Breast adenocarcinoma',    'solid',  'fireCompendium_MCF_7_PS01305_peaks'],
  ['Hek293T', 'HEK293T', 'HEK293T Kidney', 'Embryonic kidney',         'solid',  'fireCompendium_Hek293T_PM00012_peaks'],
];
const FIBER_LINEAGE_BY_ID = Object.fromEntries(FIBER_LINEAGES.map(x => [x[0], { id: x[0], short: x[1], full: x[2], desc: x[3], grp: x[4], trk: x[5], color: FIBER_GROUPS[x[4]].color }]));
const FIBER_SELECTED = new Set(['HPRC', ...FIBER_LINEAGES.map(x => x[0])]);
let FIBER_OPEN_ONLY = false;
let LOCUS_FIRE_EXPANDED = false;
function setLocusFireView(expanded) {
  LOCUS_FIRE_EXPANDED = Boolean(expanded);
  renderLocalLocusTrackInto();
}
let LOCUS_CARRIER_MODE = true;
function setLocusCarrierMode(enabled) {
  LOCUS_CARRIER_MODE = Boolean(enabled);
  renderLocalLocusTrackInto();
}
function getCarrierInsBp(r) {
  if (!r) return 0;
  const x = r.raw || {};
  if (x.ins_bp > 0) return Number(x.ins_bp);
  if (r.kind === 'mei' && x.len > 0) return Number(x.len);
  const isPoint = (r.varTier === 'nonref' || x.et === 'empty_site' || x.rs === 'empty_site' || x.rs === 'ABSENT') && ((r.end || r.start) - r.start) <= 10;
  if (!isPoint) return 0;
  if (r.kind === 'hml2') return (x.prv > 0 || x.pt || (Array.isArray(x.cov) && x.cov.length)) ? 9472 : 968;
  const sub = String(x.sub || x.fam || '').toUpperCase();
  if (/^L1HS|^LINE1|^L1PA/.test(sub)) return 6030;
  if (/^ALU/.test(sub)) return 300;
  if (/^SVA/.test(sub)) return 2000;
  return 0;
}
let LAST_LTR_ZOOM = null;
const FIBER_LINEAGE_CACHE = new Map();
const RNA_TE_RMSK_CACHE = new Map();

// Canonical retroviral & LINE-1 full-length protein thresholds so short gEVE domain fragments (e.g. 110 aa Gag_p30) are never misclassified as intact full-length ORFs
const CANON_ORF_SPECS = {
  gag:      { minFull: 350, canon: 550, label: 'Gag' },
  capsid:   { minFull: 300, canon: 500, label: 'Capsid / Gag' },
  pro:      { minFull: 110, canon: 200, label: 'Pro' },
  pol:      { minFull: 500, canon: 900, label: 'Pol' },
  env:      { minFull: 380, canon: 600, label: 'Env' },
  rec:      { minFull: 80,  canon: 105, label: 'Rec' },
  np9:      { minFull: 60,  canon: 74,  label: 'Np9' },
  orf1p:    { minFull: 169, canon: 338, label: 'ORF1p' },
  orf2p:    { minFull: 638, canon: 1275, label: 'ORF2p' },
  orf2p_en: { minFull: 638, canon: 1275, label: 'ORF2p EN' },
};

function getOrfLengthProfile(o) {
  if (!o) return { aa: 0, maxAa: 0, refAa: 0, canon: 500, minFull: 250, isFragment: false, isPartial: false, isFull: false, pctCanon: 0, label: '', tier: '' };
  const ft = String(o.ft || '').toLowerCase();
  const isL1 = o.cls === 'NonLTR_Retrotransposon_LINE1' || /^LINE1_/i.test(o.lid || '');
  const key = (isL1 && ft === 'pol') ? 'orf2p' : ft;
  const spec = CANON_ORF_SPECS[key] || { minFull: 250, canon: 500, label: ft.toUpperCase() };
  const hasBogusRecCanon = (key === 'rec' || key === 'np9') && o.canon_aa === 500;
  const canon = (!hasBogusRecCanon && o.canon_aa > 0) ? o.canon_aa : spec.canon;
  const modAa = o.mod_aa || 0;
  const maxAa = o.max_aa || 0;
  const refAa = o.ref_aa || 0;
  // Use modal HPRC ORF length (falling back to max/ref) so a single outlier haplotype cannot mask modal truncation
  const aa = modAa > 0 ? modAa : (maxAa > 0 ? maxAa : refAa);
  const fullMin = key === 'orf2p' ? 1240 : Math.round(0.85 * canon);
  const tier = hasBogusRecCanon ? '' : String(o.tier || '');
  const isMixedFull = Boolean((o.n_full || 0) > 0 && (o.n_int || 0) > (o.n_full || 0) && (tier === 'INTACT_FULL' || aa >= fullMin));
  const fullAa = aa >= fullMin ? aa : (maxAa >= fullMin ? maxAa : canon);
  const isFragment = isMixedFull ? false : (tier ? tier === 'DOMAIN_FRAGMENT' : (aa > 0 && aa < spec.minFull));
  const isL1O2Trunc = key === 'orf2p' && aa > 0 && aa < 1240;
  const isPartial = !isFragment && !isMixedFull && (isL1O2Trunc || (tier ? tier === 'PARTIAL_ORF' : (aa > 0 && aa < 0.85 * canon)));
  const isFull = !isFragment && !isPartial && (isMixedFull || (tier ? tier === 'INTACT_FULL' : aa > 0));
  const pctCanon = canon > 0 ? Math.min(100, Math.round((aa / canon) * 100)) : 0;
  return { aa, fullAa, maxAa, refAa, canon, minFull: spec.minFull, isFragment, isPartial, isFull, isMixedFull, nFull: o.n_full || 0, nPart: o.n_part || 0, nFrag: o.n_frag || 0, pctCanon, label: spec.label, tier };
}

function formatOrfRefToModal(o) {
  if (!o) return '—';
  const ref = o.ref_aa || 0;
  const mod = o.mod_aa || 0;
  if (ref === 0 && mod > 0 && !(o.n_res > 0) && (o.freq || 0) >= 0.5) {
    return `${mod} aa (modal)`;
  }
  return `${ref} → ${mod} aa`;
}

function humanizeNcorfEdits(s) {
  if (!s) return '';
  return String(s)
    .replace(/\bSV_DEL_OR_MISSING\b/g, 'SV del/missing')
    .replace(/\bSTART_LOSS\b/g, 'Start loss')
    .replace(/\bSPLICE_LOSS\b/g, 'Splice loss');
}

function findSiblingGeveSlices(r) {
  if (!r || r.kind !== 'locus' || !r.chrom || !r.start || !/^GEVE_/i.test(r.raw?.id || '')) return [];
  const sub = String(r.raw?.sub || r.raw?.fam || '').replace(/-int$/i, '').toLowerCase();
  const st = r.strand || '';
  return DB.unified.filter(x =>
    x.kind === 'locus' && x.uid !== r.uid && x.chrom === r.chrom && (!st || !x.strand || x.strand === st) &&
    /^GEVE_/i.test(x.raw?.id || '') &&
    Math.abs((x.start || 0) - r.start) <= 15000 &&
    String(x.raw?.sub || x.raw?.fam || '').replace(/-int$/i, '').toLowerCase() === sub
  ).sort((a, b) => a.start - b.start);
}

function summarizeParentProvirusFromRmsk(r, rmskList) {
  if (!r || !Array.isArray(rmskList) || !rmskList.length || !r.start) return null;
  const subRaw = String(r.raw?.sub || r.raw?.fam || '');
  const subBase = subRaw.replace(/-int$/i, '').toLowerCase();
  const st = r.strand || '';
  const hervs = rmskList.filter(t => t.bucket === 'herv' && (!st || t.strand === st)).sort((a, b) => a.start - b.start);
  const direct = hervs.filter(t => t.end >= r.start - 50 && t.start <= (r.end || r.start) + 50);
  if (!direct.length) return null;
  // Walk outward from direct RepeatMasker hit(s) across adjacent same-strand HERV internal & flanking LTR fragments (allowing ≤2 kb nested TE/L1/Alu interruptions)
  let pS = Math.min(...direct.map(t => t.start));
  let pE = Math.max(...direct.map(t => t.end));
  const famOf = t => String(t.name || '').toLowerCase();
  const isRelated = t => {
    const nm = famOf(t);
    if (nm.includes(subBase) || (subBase.length >= 4 && subBase.includes(nm.replace(/-int$/i, '')))) return true;
    // Allow flanking LTRs of the same HERV family (e.g. LTR12 flanking HERV9NC-int, LTR2 flanking HERVE, LTR7 flanking HERVH)
    if (!/-int$/i.test(nm) && (t.fam === direct[0].fam || /LTR|MER/i.test(nm))) return true;
    return false;
  };
  let changed = true;
  while (changed) {
    changed = false;
    for (const t of hervs) {
      if (t.start >= pS && t.end <= pE) continue;
      if (!isRelated(t)) continue;
      const gapL = pS - t.end;
      const gapR = t.start - pE;
      if ((gapL >= -50 && gapL <= 1800) || (gapR >= -50 && gapR <= 1800)) {
        pS = Math.min(pS, t.start);
        pE = Math.max(pE, t.end);
        changed = true;
      }
    }
  }
  const parts = hervs.filter(t => t.start >= pS && t.end <= pE);
  const spanBp = Math.max(1, pE - pS);
  const locBp = Math.max(1, (r.end || r.start) - r.start);
  if (spanBp <= locBp * 1.25) return null; // locus already covers the full provirus
  const isMinus = st === '-';
  const ordered = isMinus ? [...parts].reverse() : parts;
  const compactNames = [];
  ordered.forEach(t => {
    const bp = t.end - t.start;
    const prev = compactNames[compactNames.length - 1];
    if (prev && prev.name === t.name) prev.bp += bp;
    else compactNames.push({ name: t.name, bp });
  });
  const chainStr = compactNames.map(c => `${c.name} (${c.bp >= 1000 ? (c.bp / 1000).toFixed(1) + ' kb' : c.bp + ' bp'})`).join(' + ');
  return { pS, pE, spanBp, locBp, covPct: Math.min(100, Math.round((locBp / spanBp) * 100)), chainStr };
}

function updateParentProvirusBanner(r, rmskList) {
  const el = document.getElementById('geve-parent-provirus-note');
  if (!el || !r || currentSheetUid !== r.uid) return;
  const sum = summarizeParentProvirusFromRmsk(r, rmskList);
  if (!sum) return;
  el.innerHTML = `<strong>Parent GRCh38 RepeatMasker provirus:</strong> ${esc(sum.chainStr)} &middot; <span class="mono">${esc(r.chrom)}:${sum.pS.toLocaleString()}–${sum.pE.toLocaleString()}</span> (${sum.spanBp.toLocaleString()} bp total). This gEVE record spans only <strong>${sum.locBp.toLocaleString()} bp (${sum.covPct}%)</strong> of that provirus.`;
  el.style.display = 'block';
}

function buildHml2ExtraOrfRows(x, existingOrfs) {
  const rt = x?.routes;
  if (!rt || !rt.n) return [];
  const existingFts = new Set((existingOrfs || []).map(o => String(o.ft || '').toLowerCase()));
  const pt = x.pt || '';
  const n = rt.n;
  const extra = [];
  if (pt === 'Type 1' && (rt.t1_env || 0) > 0 && !existingFts.has('env')) {
    extra.push({
      ft: 't1_env', title: 'Type 1 Env (theoretical, Δ292)', dom: 'Δ292 reading frame (lacks Env signal peptide)',
      ref_aa: 581, mod_aa: 581, max_aa: 581, n_int: rt.t1_env, nh: n, freq: rt.t1_env / n, n_res: 0, isCuratedRoute: true,
    });
  }
  if ((pt === 'Type 2' || (rt.rec || 0) > 0) && !existingFts.has('rec')) {
    extra.push({
      ft: 'rec', title: 'Rec (spliced accessory)', dom: 'Rev-like nuclear RNA export factor (2-exon spliced)',
      ref_aa: 105, mod_aa: 105, max_aa: 105, n_int: rt.rec || 0, nh: n, freq: (rt.rec || 0) / n, n_res: 0, isCuratedRoute: true,
    });
  }
  if ((pt === 'Type 1' || (rt.np9 || 0) > 0) && !existingFts.has('np9')) {
    extra.push({
      ft: 'np9', title: 'Np9 (spliced accessory)', dom: 'Type 1 Δ292 spliced nuclear accessory protein (2-exon spliced)',
      ref_aa: 74, mod_aa: 74, max_aa: 74, n_int: rt.np9 || 0, nh: n, freq: (rt.np9 || 0) / n, n_res: 0, isCuratedRoute: true,
    });
  }
  return extra;
}

const EXAMPLE_SETS = {
  hml2_1q22: { mode: 'single', text: 'HML-2 1q22' },
  fiberseq_open: {
    mode: 'batch',
    text: 'HML-2_3q12.3\nHML-2_22q11.23\nHML-2_8p23.1c\nHML-2_14q11.2\nHML-2_4p16.3b\nHML-2_1q22\nHML-2_1p31.1a',
  },
  tandem_herv: {
    mode: 'tandem_filter',
  },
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

const PAN_BUILD_DATE = '2026-12-18';
const PAN_RELEASE_ID = '2026-12-18-c84d9848';
const PAN_UNLOC_MSG = 'Unlocalized group. Locus frequency unavailable.';

function isChm13OnlyRec(r) {
  return Boolean(r && r.refGenome === 'CHM13');
}

function getChromMaxHaps377(chrom) {
  if (chrom === 'chrX') return 561;
  if (chrom === 'chrY') return 190;
  return 754;
}

// Return verified sex-gated count & denominator for LINE-1 ORF1p/ORF2p (never hardcode the 754-hap autosomal denominator on chrX/chrY)
function getL1OrfStat(l1, x, which, linkedOrfs) {
  const chrom = l1?.c || x?.c || '';
  const maxExp = getChromMaxHaps377(chrom);
  const rawCnt = Number(which === 'orf1' ? (l1?.o1h ?? 0) : (l1?.o2h ?? 0));
  const locNh = (x && x.nh != null && x.nh > 0) ? Number(x.nh) : null;
  const orfList = Array.isArray(linkedOrfs) ? linkedOrfs : [];
  const wantFt = which === 'orf1' ? 'orf1p' : 'orf2p';
  const sgOrf = orfList.find(o => o.ft === wantFt && o.nh != null && o.nh > 0);
  const sgNh = sgOrf ? Number(sgOrf.nh) : null;
  const sgCnt = sgOrf ? Number(sgOrf.n_int ?? 0) : null;
  // Prefer sex-gated ORF table when raw line1_catalog count exceeds chromosome-eligible or callable denominator (e.g. XTR/PAR un-sex-gated hits)
  const cap = locNh != null ? Math.min(locNh, maxExp) : maxExp;
  if (rawCnt > cap) {
    if (sgOrf && sgCnt <= sgNh) {
      return { cnt: sgCnt, nh: sgNh, pct: (sgCnt / sgNh) * 100, text: `${sgCnt}/${sgNh}`, note: `sex-gated ${chrom || '377-donor'} Pfam scan (raw un-sex-gated L1 count ${rawCnt} exceeded ${cap})` };
    }
    return { cnt: rawCnt, nh: null, pct: null, text: `${rawCnt} (denom withheld)`, note: `raw L1 count (${rawCnt}) exceeds callable/sex-gated cap (${cap}); rate withheld` };
  }
  const denom = (locNh != null && locNh <= maxExp && rawCnt <= locNh) ? locNh : maxExp;
  const pct = denom > 0 ? (rawCnt / denom) * 100 : 0;
  return { cnt: rawCnt, nh: denom, pct, text: `${rawCnt}/${denom}`, note: chrom === 'chrX' || chrom === 'chrY' ? `${chrom} sex-gated HPRC haplotypes` : 'HPRC haplotypes' };
}
let activeLookupMode = false;
let lastFocusedEl = null;
let savedScrollY = 0;
let suppressHashSync = false;
let browseSortCustomized = false;
let lastBatchFilename = '';

function isUnlocalizedBucket(cnv, raw) {
  return Boolean((cnv && cnv.scope && cnv.scope !== 'physical_locus') || raw?.unlocalized);
}

function isSoloOnlyUnlocBucket(x) {
  const cnv = x?.cnv;
  return Boolean(isUnlocalizedBucket(cnv, x) && (cnv?.sltr || 0) > 0 && !(cnv?.prv > 0) && !(cnv?.delp > 0) && !(cnv?.rem > 0) && !(cnv?.ifrag > 0) && !(x?.routes?.n > 0));
}

function isPureSoloHml2(x, cnv) {
  if (!x) return false;
  if (isSoloOnlyUnlocBucket(x)) return true;
  const c = cnv || x.cnv;
  if (x.et !== 'solo_ltr' && x.et !== 'HML2_SOLO_LTR') return false;
  if (x.prv > 0 || x.routes || x.frag_routes || x.routes_all_prv || x.routes_s8 || x.frag) return false;
  if (c && ((c.prv > 0) || (c.delp > 0) || (c.ifrag > 0) || (c.rem > 0))) return false;
  if (x.r754 && ((x.r754.prv > 0) || (x.r754.mc > 0) || (x.r754.delp > 0) || (x.r754.rem > 0))) return false;
  if (x.r754?.frag > 0 && !(c && (c.sltr > 0 || c.pre > 0)) && !x.sltr) return false;
  return true;
}

function getOrfVerifiedNh(o) {
  return (o && o.nh != null && Number(o.nh) > 0 && !o.nh_flag) ? Number(o.nh) : null;
}

function getOrfVerifiedFreq(o) {
  const nh = getOrfVerifiedNh(o);
  if (nh == null) return null;
  if (o.freq != null && !Number.isNaN(Number(o.freq))) return Number(o.freq);
  return Number(o.n_int || 0) / nh;
}

function fmtOrfCount(o) {
  const nh = getOrfVerifiedNh(o);
  if (nh == null) return `${o.n_int} intact (denominator withheld)`;
  return `${o.n_int} / ${nh}`;
}

function fmtOrfPctText(o, digits = 1) {
  const f = getOrfVerifiedFreq(o);
  if (f == null) return 'Withheld';
  return `${(f * 100).toFixed(digits)}%`;
}

function getOrfWithheldNote(o) {
  if (!o) return '';
  if (o.nh_note) return o.nh_note;
  if (o.nh_flag === 'denom_mismatch_hg002_split') {
    return `Denominator withheld: intact count (${o.n_int}) exceeds the pre-split 753-haplotype catalog count (${o.nh_753 ?? '—'}) due to the hg002v1 split.`;
  }
  return 'Denominator withheld: no verified local callable haplotype count is available.';
}

async function copyTextSafe(text) {
  const str = String(text ?? '');
  try {
    if (navigator.clipboard && typeof navigator.clipboard.writeText === 'function') {
      await navigator.clipboard.writeText(str);
      return true;
    }
  } catch (_) {}
  try {
    const ta = document.createElement('textarea');
    ta.value = str;
    ta.setAttribute('readonly', '');
    ta.style.position = 'fixed';
    ta.style.left = '-9999px';
    document.body.appendChild(ta);
    ta.select();
    const ok = document.execCommand('copy');
    document.body.removeChild(ta);
    return Boolean(ok);
  } catch (_) {
    return false;
  }
}

function showViewCopyNotice(msg) {
  const el = document.getElementById('view-copy-notice');
  if (!el) return;
  if (!msg) { el.style.display = 'none'; el.textContent = ''; return; }
  el.textContent = msg;
  el.style.display = 'block';
  clearTimeout(el._t);
  el._t = setTimeout(() => { el.style.display = 'none'; }, 7000);
}

function collectPanSettings() {
  return {
    resource: 'PanDarkDB',
    release_id: PAN_RELEASE_ID,
    saved_at: new Date().toISOString(),
    tab: getActiveTabId(),
    lookupMode,
    q: document.getElementById('single-q')?.value || '',
    batchText: document.getElementById('batch-q')?.value || '',
    flank: document.getElementById('coord-flank')?.value || '0',
    lookupSubFilter,
    browseView,
    sort: { ...SORT_STATE.browse },
    browseSortCustomized,
    cat: [...document.querySelectorAll('.b-cat-box:checked')].map(c => c.value),
    feat: [...document.querySelectorAll('.b-feat-box:checked')].map(c => c.value),
    var: [...document.querySelectorAll('.b-var-box:checked')].map(c => c.value),
    struct: [...document.querySelectorAll('.b-struct-box:checked')].map(c => c.value),
    code: [...document.querySelectorAll('.b-code-box:checked')].map(c => c.value),
    orf: [...document.querySelectorAll('.b-orf-box:checked')].map(c => c.value),
    cmp: [...compareMap.keys()],
  };
}

function savePanSettingsFile() {
  const cfg = collectPanSettings();
  dl(`PanDarkDB_settings_${PAN_RELEASE_ID}.json`, JSON.stringify(cfg, null, 2) + '\n', 'application/json');
  showViewCopyNotice('Saved current filters and query inputs to a local JSON settings file.');
}

async function loadPanSettingsFile(file) {
  if (!file) return;
  try {
    const txt = await file.text();
    const cfg = JSON.parse(txt);
    if (!cfg || cfg.resource !== 'PanDarkDB') throw new Error('Not a PanDarkDB settings file.');
    suppressHashSync = true;
    try {
      const setBoxes = (sel, vals) => {
        if (!Array.isArray(vals)) return;
        const s = new Set(vals);
        document.querySelectorAll(sel).forEach(cb => { cb.checked = s.has(cb.value); });
      };
      setBoxes('.b-cat-box', cfg.cat);
      setBoxes('.b-feat-box', cfg.feat);
      setBoxes('.b-var-box', cfg.var);
      setBoxes('.b-struct-box', cfg.struct);
      setBoxes('.b-code-box', cfg.code);
      setBoxes('.b-orf-box', cfg.orf);
      syncAllMasterCheckboxes();
      const flEl = document.getElementById('coord-flank');
      if (flEl && cfg.flank != null) flEl.value = String(cfg.flank);
      if (cfg.sort && cfg.sort.col) {
        SORT_STATE.browse = { col: cfg.sort.col, dir: Number(cfg.sort.dir) || 1 };
        browseSortCustomized = Boolean(cfg.browseSortCustomized);
        syncSortPresetSelect();
      }
      compareMap.clear();
      if (Array.isArray(cfg.cmp)) {
        cfg.cmp.slice(0, 6).forEach(u => {
          const hit = DB.byUid[u] || (DB.legacyTeorfByUid[u]?.length === 1 ? DB.legacyTeorfByUid[u][0] : null);
          if (hit) compareMap.set(hit.uid, hit);
        });
      }
      updateCompareBars();
      document.getElementById('single-q').value = cfg.q || '';
      document.getElementById('batch-q').value = cfg.batchText || '';
      const targetLf = cfg.lookupSubFilter || 'all';
      const targetSortCustom = Boolean(cfg.browseSortCustomized);
      lookupSubFilter = targetLf;
      if (cfg.tab && document.getElementById(`tab-${cfg.tab}`)) switchTab(cfg.tab, false);
      if (cfg.lookupMode === 'batch' && (cfg.batchText || '').trim()) {
        lookupMode = 'batch';
        toggleBatchDrawer(true);
        runLookup(false, true);
        browseSortCustomized = targetSortCustom;
        syncSortPresetSelect();
        setLookupSubFilter(targetLf, false);
      } else if ((cfg.q || '').trim()) {
        lookupMode = 'single';
        toggleBatchDrawer(false);
        runLookup(false, true);
        browseSortCustomized = targetSortCustom;
        syncSortPresetSelect();
        setLookupSubFilter(targetLf, false);
      } else {
        activeLookupMode = false;
        lookupSubFilter = 'all';
        toggleBatchDrawer(false);
        document.getElementById('lookup-results').style.display = 'none';
        renderBrowse();
      }
      if (['elements', 'subfam', 'tf'].includes(cfg.browseView)) setBrowseView(cfg.browseView, true, false);
    } finally {
      suppressHashSync = false;
    }
    syncUrlState(false);
    showViewCopyNotice(`Loaded settings from ${file.name}.`);
  } catch (err) {
    showViewCopyNotice(`Could not load settings file: ${err?.message || 'invalid JSON'}`);
  }
}

function toggleMobileFilters(open) {
  const rail = document.getElementById('facet-rail');
  if (!rail) return;
  rail.classList.toggle('mobile-open', Boolean(open));
  if (open) rail.querySelector('button, input, select')?.focus();
}

function closeInlineMenus() {
  document.querySelectorAll('details.inline-menu[open]').forEach(d => d.removeAttribute('open'));
}
document.addEventListener('click', e => {
  if (!e.target.closest('details.inline-menu')) closeInlineMenus();
});

function toggleOptCol(colKey, show) {
  const tbl = document.getElementById('browse-table');
  if (!tbl) return;
  tbl.classList.toggle(`hide-col-${colKey}`, !show);
}

function getActiveTabId() {
  const act = document.querySelector('.nav-btn.active');
  return act ? act.dataset.tab : 'browse';
}

function syncUrlState(push = false) {
  if (suppressHashSync) return;
  const tab = getActiveTabId();
  const params = new URLSearchParams();
  if (tab === 'browse') {
    const q = (document.getElementById('single-q')?.value || '').trim();
    if (q && lookupMode === 'single') params.set('q', q);
    const flankVal = (document.getElementById('coord-flank')?.value || '0');
    if (flankVal && flankVal !== '0') params.set('flank', flankVal);
    if (activeLookupMode && lookupSubFilter && lookupSubFilter !== 'all') params.set('lf', lookupSubFilter);
    if (browseView && browseView !== 'elements') params.set('view', browseView);
    if (browseSortCustomized) {
      params.set('sort', SORT_STATE.browse.col);
      params.set('dir', String(SORT_STATE.browse.dir));
    }
    const featChecked = [...document.querySelectorAll('.b-feat-box:checked')].map(c => c.value);
    if (featChecked.length) params.set('feat', featChecked.join(','));
    const allCats = [...document.querySelectorAll('.b-cat-box')];
    const checkedCats = allCats.filter(c => c.checked).map(c => c.value);
    const isDefCats = checkedCats.length === allCats.length - 1 && !checkedCats.includes('teorf');
    if (!isDefCats && checkedCats.length) params.set('cat', checkedCats.join(','));
    const allVars = [...document.querySelectorAll('.b-var-box')];
    const checkedVars = allVars.filter(c => c.checked).map(c => c.value);
    if (checkedVars.length < allVars.length && checkedVars.length) params.set('var', checkedVars.join(','));
    const allStructs = [...document.querySelectorAll('.b-struct-box')];
    const checkedStructs = allStructs.filter(c => c.checked).map(c => c.value);
    if (checkedStructs.length < allStructs.length && checkedStructs.length) params.set('struct', checkedStructs.join(','));
    const allCodes = [...document.querySelectorAll('.b-code-box')];
    const checkedCodes = allCodes.filter(c => c.checked).map(c => c.value);
    if (checkedCodes.length < allCodes.length && checkedCodes.length) params.set('code', checkedCodes.join(','));
    const checkedOrfs = [...document.querySelectorAll('.b-orf-box:checked')].map(c => c.value);
    if (checkedOrfs.length) params.set('orf', checkedOrfs.join(','));
  } else if (tab === 'expr' && typeof window.getExprUrlParams === 'function') {
    for (const [k, v] of window.getExprUrlParams()) params.set(k, v);
  }
  if (compareMap.size > 0) {
    params.set('cmp', [...compareMap.keys()].join(','));
  }
  if (currentSheetUid && document.getElementById('sheet')?.classList.contains('open')) {
    params.set('uid', currentSheetUid);
  }
  const qs = params.toString();
  const nextHash = `#${tab}${qs ? '?' + qs : ''}`;
  if (window.location.hash !== nextHash) {
    if (push) history.pushState(null, '', nextHash);
    else history.replaceState(null, '', nextHash);
    lastAppliedHash = nextHash;
  }
}

async function copyCurrentViewLink() {
  syncUrlState(false);
  const url = window.location.href;
  const omitted = [];
  const batchTxt = (document.getElementById('batch-q')?.value || '').trim();
  if (lookupMode === 'batch' || batchTxt) omitted.push('pasted batch list / uploaded file contents');
  const ok = await copyTextSafe(url);
  const btn = document.getElementById('btn-copy-view');
  if (btn) {
    btn.textContent = ok ? 'View link copied' : 'Copy failed';
    setTimeout(() => { btn.textContent = 'Copy view'; }, 2200);
  }
  if (!ok) {
    showViewCopyNotice('Clipboard copy was blocked by the browser. Copy the URL directly from the address bar.');
  } else if (omitted.length) {
    showViewCopyNotice(`Link copied. Omitted from URL: ${omitted.join(', ')} (kept local for privacy and URL length). Use Settings → Save settings (.json) to export them.`);
  } else {
    showViewCopyNotice('');
  }
}

function applyUrlState() {
  suppressHashSync = true;
  try {
    const rawHash = window.location.hash.replace(/^#/, '');
    const [rawTab, queryPart] = rawHash.split('?');
    const tab = (rawTab === 'lookup' || !rawTab) ? 'browse' : rawTab;
    const params = new URLSearchParams(queryPart || '');

    if (params.has('cat')) {
      const s = new Set(params.get('cat').split(',').filter(Boolean));
      document.querySelectorAll('.b-cat-box').forEach(cb => { cb.checked = s.has(cb.value); });
    }
    if (params.has('feat')) {
      const s = new Set(params.get('feat').split(',').filter(Boolean));
      document.querySelectorAll('.b-feat-box').forEach(cb => { cb.checked = s.has(cb.value); });
      if (s.size) document.getElementById('facet-grp-reg')?.setAttribute('open', '');
    }
    if (params.has('var')) {
      const s = new Set(params.get('var').split(',').filter(Boolean));
      document.querySelectorAll('.b-var-box').forEach(cb => { cb.checked = s.has(cb.value); });
    }
    if (params.has('struct')) {
      const s = new Set(params.get('struct').split(',').filter(Boolean));
      document.querySelectorAll('.b-struct-box').forEach(cb => { cb.checked = s.has(cb.value); });
    }
    if (params.has('code')) {
      const s = new Set(params.get('code').split(',').filter(Boolean));
      document.querySelectorAll('.b-code-box').forEach(cb => { cb.checked = s.has(cb.value); });
    }
    if (params.has('orf')) {
      const s = new Set(params.get('orf').split(',').filter(Boolean));
      document.querySelectorAll('.b-orf-box').forEach(cb => { cb.checked = s.has(cb.value); });
    }
    syncAllMasterCheckboxes();

    if (params.get('sort')) {
      SORT_STATE.browse.col = params.get('sort');
      SORT_STATE.browse.dir = Number(params.get('dir') || 1) || 1;
      browseSortCustomized = true;
      syncSortPresetSelect();
    }

    const qParam = params.get('q') || '';
    const vParam = params.get('view') || 'elements';
    const uidParam = params.get('uid') || '';
    const flankParam = params.get('flank') || '0';
    const lfParam = params.get('lf') || 'all';
    const flankEl = document.getElementById('coord-flank');
    if (flankEl) {
      const targetFlank = [...flankEl.options].some(o => o.value === flankParam) ? flankParam : '0';
      flankEl.value = targetFlank;
      const optIdx = [...flankEl.options].findIndex(o => o.value === targetFlank);
      if (optIdx >= 0) flankEl.selectedIndex = optIdx;
    }

    compareMap.clear();
    const cmpParam = params.get('cmp') || '';
    if (cmpParam) {
      cmpParam.split(',').map(s => s.trim()).filter(Boolean).slice(0, 6).forEach(u => {
        const hit = DB.byUid[u] || (DB.legacyTeorfByUid[u]?.length === 1 ? DB.legacyTeorfByUid[u][0] : null);
        if (hit) compareMap.set(hit.uid, hit);
      });
    }
    updateCompareBars();

    if (tab === 'expr' && typeof window.setPendingExprParams === 'function') {
      window.setPendingExprParams(params);
    }
    if (document.getElementById(`tab-${tab}`)) switchTab(tab, false, tab !== 'browse');
    if (tab === 'browse') {
      const targetView = ['elements', 'subfam', 'tf', 'shards'].includes(vParam) ? vParam : 'elements';
      document.getElementById('single-q').value = qParam;
      setBrowseView(targetView, false, false);
      if (qParam) {
        lookupMode = 'single';
        toggleBatchDrawer(false);
        lookupSubFilter = lfParam || 'all';
        runLookup(false, true);
        if (lfParam && lfParam !== 'all') setLookupSubFilter(lfParam, false);
        if (targetView !== 'elements') setBrowseView(targetView, true, false);
      } else {
        activeLookupMode = false;
        lookupSubFilter = 'all';
        document.getElementById('lookup-results').style.display = 'none';
        setBrowseView(targetView, true, false);
      }
    }
    if (uidParam) {
      const direct = DB.byUid[uidParam] || (
        /^(lnc|pg|ncg):ENSG\d+/.test(uidParam)
          ? (['lnc', 'pg', 'ncg'].map(p => DB.byUid[`${p}:${uidParam.slice(uidParam.indexOf(':') + 1)}`]).find(Boolean) || null)
          : null
      );
      const legacyHits = direct ? null : (DB.legacyTeorfByUid[uidParam] || null);
      if (direct) openRecordSheet(direct, false, { fromBack: true });
      else if (legacyHits && legacyHits.length === 1) openRecordSheet(legacyHits[0], false, { fromBack: true });
      else if (legacyHits && legacyHits.length > 1) openTeOrfDisambiguationSheet(uidParam, legacyHits);
      else openMissingRecordSheet(uidParam);
    } else if (document.getElementById('sheet')?.classList.contains('open')) {
      closeSheet(false);
    }
    lastAppliedHash = window.location.hash;
  } finally {
    suppressHashSync = false;
  }
}
function handleBrowserHistoryNav() {
  if (!DB.unified.length || (typeof catalogBootstrapOnly !== 'undefined' && catalogBootstrapOnly)) {
    const rawHash = (window.location.hash || '').replace(/^#/, '');
    const [rawTab, queryPart] = rawHash.split('?');
    if (rawTab === 'expr' && typeof window.setPendingExprParams === 'function') {
      window.setPendingExprParams(new URLSearchParams(queryPart || ''));
      switchTab('expr', false, true);
      return;
    }
    if (typeof catalogBootstrapOnly !== 'undefined' && catalogBootstrapOnly) {
      if (!rawTab || rawTab === 'browse') {
        const params = new URLSearchParams(queryPart || '');
        const uid = params.get('uid');
        if (uid && DB.byUid[uid] && [...params.keys()].every(k => k === 'uid')) {
          openRecordSheet(DB.byUid[uid], false, { fromBack: true });
          lastAppliedHash = window.location.hash;
          return;
        }
        if (!queryPart) {
          closeSheet(false);
          lastAppliedHash = window.location.hash;
          return;
        }
      }
      pendingAfterFullCatalog = 'url';
      catalogYieldUrgent = true;
      if (typeof ensureFullCatalog === 'function') ensureFullCatalog(false);
    }
    return;
  }
  if (window.location.hash === lastAppliedHash && !suppressHashSync) return;
  applyUrlState();
}
window.addEventListener('hashchange', handleBrowserHistoryNav);
window.addEventListener('popstate', handleBrowserHistoryNav);

function bi(name, sz = 13) {
  return `<svg class="bi" width="${sz}" height="${sz}" aria-hidden="true"><use href="#bi-${name}"></use></svg>`;
}

function decodeExons(s0, relEx) {
  if (!Array.isArray(relEx) || !relEx.length) return null;
  const base = Number(s0) || 0;
  return relEx.map(pair => [base + pair[0], base + pair[0] + pair[1] - 1]);
}

function getRecordExons(r) {
  if (!r) return null;
  if (r.exons !== undefined) return r.exons;
  const x = r.raw;
  if (r.kind === 'ncorf') {
    r.exons = (Array.isArray(x?.exons) && x.exons.length > 1)
      ? x.exons.map(ex => Array.isArray(ex) ? [ex[0], ex[1]] : [ex.s || ex.start, ex.e || ex.end])
      : null;
  } else if (x?.ex) {
    r.exons = decodeExons(x.s, x.ex);
  } else {
    r.exons = null;
  }
  return r.exons;
}

function goHome() {
  closeSheet(false);
  toggleBatchDrawer(false);
  activeLookupMode = false;
  browseSortCustomized = false;
  SORT_STATE.browse = { col: 'var', dir: 1 };
  syncSortPresetSelect();
  document.getElementById('lookup-results').style.display = 'none';
  document.getElementById('single-q').value = '';
  setBrowseView('elements', false, false);
  resetBrowseFilters(false);
  switchTab('browse', true);
  window.scrollTo({ top: 0, behavior: 'smooth' });
}

function switchTab(id, pushUrl = true, doRender = true) {
  if (id === 'lookup') id = 'browse';
  if (typeof closeSheet === 'function' && document.getElementById('sheet')?.classList.contains('open')) closeSheet(false);
  document.querySelectorAll('.nav-btn').forEach(b => b.classList.toggle('active', b.dataset.tab === id));
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.toggle('active', p.id === `tab-${id}`));
  if (id === 'browse' && doRender) {
    if (typeof catalogYieldUrgent !== 'undefined') catalogYieldUrgent = true;
    if (Array.isArray(DB.unified) && !DB.unified.length && browseView !== 'shards') {
      if (typeof ensureBrowseBootstrapIfEmpty === 'function') ensureBrowseBootstrapIfEmpty();
      if (typeof ensureFullCatalog === 'function') ensureFullCatalog(false);
      return;
    }
    if (browseView === 'elements') {
      if (activeLookupMode) renderLookupPage();
      else renderBrowse();
    } else if (browseView === 'subfam') renderSubfamSummary();
    else if (browseView === 'shards') { if (window.initShardsView) window.initShardsView(); }
    else renderTfSummary();
  }
  if (id === 'expr' && doRender && window.initExprTab) window.initExprTab();
  if (id === 'donors' && doRender) {
    if (typeof detailDataLoaded !== 'undefined' && !detailDataLoaded && typeof ensureDetailData === 'function') {
      ensureDetailData().then(() => { populateCohortStratControls(); renderDonorSummary(); renderCohortStrat(); renderDonors(); });
    } else {
      renderCohortStrat(); renderDonors();
    }
  }
  if (id === 'data' && doRender && typeof detailDataLoaded !== 'undefined' && !detailDataLoaded && typeof ensureDetailData === 'function') {
    ensureDetailData().then(() => updateFastaPreview());
  }
  if (pushUrl) syncUrlState(true);
}
document.querySelectorAll('.nav-btn').forEach(b => b.addEventListener('click', () => switchTab(b.dataset.tab, true)));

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

const EMPTY_ORF_SET = Object.freeze(new Set());
const EMPTY_ARR = Object.freeze([]);
const VAR_RANK_MAP = { nonref: 0, divergent: 1, variable: 2, noncoding: 3, conserved: 4 };
const yieldMacro = (ms = 0) => new Promise(r => setTimeout(r, ms));
const nowPerf = () => (typeof performance !== 'undefined' && performance.now ? performance.now() : Date.now());

let catalogBootstrapOnly = false;
let fullCatalogLoaded = false;
let fullCatalogPromise = null;
let fullCatalogError = null;
let catalogYieldUrgent = false;
let BOOTSTRAP_TOTAL_CATALOG = 0;
let BOOTSTRAP_RENDERED_UIDS = null;
let pendingAfterFullCatalog = null;
let _parseQueue = Promise.resolve();

function parseJsonStaggered(txt, background = false) {
  if (txt.length <= 350000 || typeof setTimeout !== 'function') {
    return Promise.resolve(JSON.parse(txt));
  }
  const run = async () => {
    const d = background ? (catalogYieldUrgent ? 0 : 8) : 0;
    await yieldMacro(d);
    return JSON.parse(txt);
  };
  const next = _parseQueue.then(run, run);
  _parseQueue = next.then(
    () => yieldMacro(background ? (catalogYieldUrgent ? 0 : 8) : 0),
    () => yieldMacro(0)
  );
  return next;
}

function makeYieldCtrl(getBudget) {
  return {
    sliceStart: nowPerf(),
    getBudget: typeof getBudget === 'function' ? getBudget : () => ({ budgetMs: 0, delayMs: 0 }),
    shouldYield() {
      const { budgetMs } = this.getBudget();
      return budgetMs > 0 && (nowPerf() - this.sliceStart) >= budgetMs;
    },
    async pause() {
      const { delayMs } = this.getBudget();
      await yieldMacro(delayMs || 0);
      this.sliceStart = nowPerf();
    },
  };
}

async function forEachChunked(arr, fn, yc, stride = 128) {
  if (!arr || !arr.length) return;
  const mask = stride - 1;
  for (let i = 0; i < arr.length; i++) {
    fn(arr[i], i);
    if (yc && (i & mask) === mask && yc.shouldYield()) {
      await yc.pause();
    }
  }
}

async function stableMergeSortAsync(arr, cmp, yc) {
  const n = arr.length;
  if (n <= 1) return arr.slice();
  if (!yc || yc.getBudget().budgetMs <= 0) return arr.slice().sort(cmp);
  let src = arr.slice();
  let dst = new Array(n);
  for (let width = 1; width < n; width <<= 1) {
    for (let left = 0; left < n; left += width << 1) {
      const mid = Math.min(left + width, n);
      const right = Math.min(left + (width << 1), n);
      let i = left, j = mid, k = left;
      while (i < mid && j < right) {
        if (cmp(src[i], src[j]) <= 0) dst[k++] = src[i++];
        else dst[k++] = src[j++];
        if ((k & 255) === 0 && yc.shouldYield()) await yc.pause();
      }
      while (i < mid) dst[k++] = src[i++];
      while (j < right) dst[k++] = src[j++];
      if (yc.shouldYield()) await yc.pause();
    }
    const tmp = src; src = dst; dst = tmp;
  }
  return src;
}

async function bucketSortByVarAsync(arr, cmpWithin, yc) {
  const buckets = [[], [], [], [], [], []];
  for (let i = 0; i < arr.length; i++) {
    const r = arr[i];
    buckets[VAR_RANK_MAP[r.varTier] ?? 5].push(r);
    if (yc && (i & 255) === 255 && yc.shouldYield()) await yc.pause();
  }
  const out = [];
  for (let b = 0; b < 6; b++) {
    if (!buckets[b].length) continue;
    const sorted = await stableMergeSortAsync(buckets[b], cmpWithin, yc);
    for (let i = 0; i < sorted.length; i++) out.push(sorted[i]);
    if (yc && yc.shouldYield()) await yc.pause();
  }
  return out;
}

async function fetchJsonMaybeGz(path, opts = null) {
  const res = await fetch(path);
  if (!res.ok) throw new Error(`HTTP ${res.status} loading ${path}`);
  const buf = await res.arrayBuffer();
  const u8 = new Uint8Array(buf);
  let txt;
  if (u8.length >= 2 && u8[0] === 0x1f && u8[1] === 0x8b) {
    const ds = new DecompressionStream('gzip');
    txt = await new Response(new Blob([u8]).stream().pipeThrough(ds)).text();
  } else {
    txt = new TextDecoder().decode(u8);
  }
  if (opts && opts.immediate) return JSON.parse(txt);
  return parseJsonStaggered(txt, Boolean(opts && opts.background));
}

function buildCytobandIndex(arr) {
  const byChr = {};
  const byName = {};
  arr.forEach(b => {
    (byChr[b[0]] ||= []).push(b);
    byName[b[3].toLowerCase()] = b;
  });
  return { byChr, byName };
}

function indexCytobands(arr) {
  const idx = buildCytobandIndex(arr);
  DB.cytobands = idx.byChr;
  DB.cytoByName = idx.byName;
}

function findBandIn(byChr, chrom, pos) {
  const list = byChr ? byChr[chrom] : null;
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

function findBand(chrom, pos) {
  return findBandIn(DB.cytobands, chrom, pos);
}

function fmtInt(n) {
  return String(Math.round(Number(n) || 0)).replace(/\B(?=(\d{3})+(?!\d))/g, ',');
}

function popExtremes(afr, amr, eas, eur, sas, isPct100 = true) {
  const scale = isPct100 ? 1 : 100;
  let cnt = 0, hiK = '', hiV = -Infinity, loK = '', loV = Infinity;
  const check = (k, raw) => {
    if (raw == null) return;
    const v = Number(raw);
    if (Number.isNaN(v)) return;
    const sv = v * scale;
    cnt++;
    if (sv > hiV) { hiV = sv; hiK = k; }
    if (sv < loV) { loV = sv; loK = k; }
  };
  check('AFR', afr); check('AMR', amr); check('EAS', eas); check('EUR', eur); check('SAS', sas);
  if (cnt < 2) return { hi: '', lo: '', delta: '', text: '' };
  const d = hiV - loV;
  return {
    hi: `${hiK} ${hiV.toFixed(1)}%`,
    lo: `${loK} ${loV.toFixed(1)}%`,
    delta: d.toFixed(1),
    text: d >= 8 ? `${hiK} ${Math.round(hiV)}% vs. ${loK} ${Math.round(loV)}%` : '',
  };
}

function popDeltaText(afr, amr, eas, eur, sas, isPct100 = true) {
  return popExtremes(afr, amr, eas, eur, sas, isPct100).text;
}

function statusDot(tier, label) {
  const cls = tier === 'nonref' ? 'st-accent' : (tier === 'divergent' || tier === 'variable' ? 'st-warn' : (tier === 'conserved' ? 'st-ok' : 'st-muted'));
  return `<span class="status-txt ${cls}">${esc(label)}</span>`;
}

function parseCcreTokens(code) {
  if (!code) return [];
  const seen = new Set();
  const out = [];
  String(code).split(/[,;]+/).forEach(raw => {
    const t = raw.trim();
    if (!t) return;
    const base = t.replace(/\(\s*\d+\s*bp\s*\)$/i, '').trim();
    if (!base || seen.has(base)) return;
    seen.add(base);
    out.push(base);
  });
  return out;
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
  return parseCcreTokens(code).map(t => mp[t] || t).join(' · ');
}

function effTfCount(ntf, tfbs) {
  const n = Number(ntf) || 0;
  if (!tfbs) return n;
  const uniq = new Set(String(tfbs).split(',').map(s => s.trim()).filter(Boolean)).size;
  return Math.max(n, uniq);
}

function exactFreq(np, nh, fallback) {
  if (nh > 0 && np != null && Number.isFinite(Number(np))) {
    return Number(np) / Number(nh);
  }
  return fallback ?? null;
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
  if (!ccre && !(ntf > 0)) return fallback || '—';
  const parts = [];
  if (ccre) {
    const cToks = parseCcreTokens(ccre);
    if (cToks.length) parts.push(cToks.join(', '));
  }
  if (ntf > 0) {
    let t2 = '';
    if (tfbs) {
      const c1 = tfbs.indexOf(',');
      if (c1 < 0) t2 = tfbs;
      else {
        const c2 = tfbs.indexOf(',', c1 + 1);
        const a = tfbs.slice(0, c1);
        const b = c2 < 0 ? tfbs.slice(c1 + 1) : tfbs.slice(c1 + 1, c2);
        t2 = a && b ? `${a}, ${b}` : (a || b);
      }
    }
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

const CLEAN_CLASS_MAP = {
  NonLTR_Retrotransposon_LINE1: 'LINE-1',
  HERV_Retroviridae: 'HERV',
  Other_Retrotransposon: 'Retrotransposon',
  LTR_Retrotransposon_Metaviridae: 'Metaviridae LTR',
  HERV_SOLO_LTR: 'Polymorphic solo-LTR',
  HERV_PROVIRUS: 'Polymorphic provirus',
  HERV_RESCUED_ORF: 'Restored HERV ORF',
  HERV_ORF_RESTORED: 'HERV ORF restoration call (377-donor survey)',
  HERV_ORF_POLYMORPHIC_LOSS: 'HERV ORF domain-survey length-retained call (377-donor survey)',
  HERV_CODING_POLY: 'Polymorphic HERV ORF',
  HERV_POLYMORPHIC_ENV: 'Polymorphic Env ORF',
  LINE1_ACTIVE_RC: 'Active LINE-1',
  LINE1_RESCUED_ORF: 'Restored LINE-1 ORF',
  LINE1_ORF_RESTORED: 'LINE-1 ORF restoration call (377-donor survey)',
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
  empty_site: 'Absent from GRCh38',
  tandem_array: 'Tandem array',
  array_bucket: 'Array bucket',
  FULL_DUAL_INTACT_RC: 'Dual-intact active L1',
  DUAL_INTACT_PARTIAL: 'Dual-intact partial L1',
  SINGLE_ORF_INTACT: 'Single-ORF L1',
  GWAS_GOLD_5e8: 'GWAS',
  MAGE_sQTL_GOLD: 'MAGE sQTL',
  MAGE_eQTL_GOLD: 'MAGE eQTL',
  DIRECT_MAGE_cis_eQTL: 'Direct cis-eQTL',
  CANONICAL_SOLO_LTR_HIGH: 'Canonical solo-LTR (high confidence)',
  CANONICAL_SOLO_LTR_LIKELY: 'Canonical solo-LTR (likely)',
  SMALL_INDEL_OR_FRAGMENT: 'Small indel or LTR fragment',
  LTR_ADJACENT_VNTR: 'LTR-adjacent VNTR',
  LARGE_SV_OR_PROVIRUS: 'Large SV or provirus allele',
  COMPLEX_OR_MULTIMODAL: 'Complex / multimodal SV',
  UNRESOLVED_OR_COMPLEX: 'Unresolved / complex SV',
};
const _cleanClassCache = Object.assign(Object.create(null), CLEAN_CLASS_MAP);
function cleanClassLabel(cls) {
  if (!cls) return 'Dark locus';
  const hit = _cleanClassCache[cls];
  if (hit !== undefined) return hit;
  const val = String(cls).replace(/_/g, ' ');
  _cleanClassCache[cls] = val;
  return val;
}
function cleanSubLabel(s) {
  if (!s) return '';
  return String(s)
    .replace(/\bHERV_HMM_candidate\b/g, 'HERV-HMM candidate')
    .replace(/\bHERV_ORF_Discovery\b/g, 'HERV ORF discovery')
    .replace(/\bHERV-K_candidate\b/g, 'HERV-K candidate')
    .replace(/\bRT_Coding_Retroelement\b/g, 'RT-coding retroelement')
    .replace(/\bRVT_candidate\b/g, 'RT candidate')
    .replace(/\bL1_5prime_truncated_ORF2\b/g, "L1 5'-truncated (ORF2)")
    .replace(/\bL1_5prime_truncated\b/g, "L1 5'-truncated")
    .replace(/\b(L1\w*)_ORF1_ORF2_candidate\b/g, '$1 ORF1+ORF2 candidate')
    .replace(/\b(L1\w*)_ORF([12])_candidate\b/g, '$1 ORF$2 candidate')
    .replace(/\bMER_ERV1\b/g, 'MER (ERV1)');
}
function formatHml2CanonicalShort(loc) {
  const raw = String(loc || '').replace(/^HML-2_/, '').replace(/(_new|_hg38)$/i, '');
  if (!raw) return '';
  if (/^acro_type(\d+)$/i.test(raw)) return raw.replace(/^acro_type(\d+)$/i, 'Acrocentric Type $1');
  if (/_duplicate_group_unresolved$/i.test(raw)) return raw.replace(/_duplicate_group_unresolved$/i, ' (unresolved duplicates)').replace(/_/g, ' ');
  return raw.replace(/_/g, ' ');
}
function humanizePolyTeText(rawStr) {
  const s = String(rawStr || '').trim();
  if (!s) return '';
  return s.split(/;\s*/).filter(Boolean).map(part => {
    const m = part.match(/^(.+?)\s*\(([^()]+)\)\s*$/);
    if (m) {
      const lbl = cleanSubLabel(m[1].trim());
      const idTok = m[2].trim();
      if (/^non-ref$/i.test(idTok)) return `${lbl} (non-ref)`;
      if (/^(DISCOV_|POLYLTR_|CURATED_|GEVE_|HML2_SCAN_|KCON_)/i.test(idTok)) return lbl;
      const cleanId = idTok.replace(/^HML-2_/, '').replace(/_hg38$/i, '').replace(/_new$/i, '').replace(/_/g, ' ').trim();
      if (!cleanId || cleanId.toLowerCase() === lbl.toLowerCase()) return lbl;
      if (/^[A-Za-z0-9-]+\s+[0-9XY]+[pq]/i.test(cleanId)) return cleanId;
      if (/^[0-9XY]+[pq]/i.test(cleanId)) return `${lbl} ${cleanId}`;
      return `${lbl} (${cleanId})`;
    }
    return cleanSubLabel(part);
  }).join(' · ');
}
function fmtPctSmart(pct) {
  const v = Number(pct);
  if (!Number.isFinite(v)) return '0';
  if (v <= 0) return '0';
  if (v >= 100) return '100';
  if (v < 1 || v > 99 || Math.abs(v - Math.round(v)) >= 0.05) return v.toFixed(1);
  return String(Math.round(v));
}
function fmtRatioPct(num, den) {
  if (!den || den <= 0) return '0%';
  return `${fmtPctSmart((Number(num) / Number(den)) * 100)}%`;
}
function spaceCommas(s) {
  return String(s || '').replace(/,(?=\S)/g, ', ');
}
function fmtTePct(pct, bp) {
  const p = Number(pct);
  const b = Number(bp);
  if ((!Number.isFinite(p) || p === 0) && Number.isFinite(b) && b > 0) return '<1%';
  return `${Number.isFinite(p) ? p : 0}%`;
}
function formatEpiNotesParts(notes, linkify) {
  const wrap = linkify ? linkifyPanBio : esc;
  const raw = String(notes || '');
  const parts = [];
  const tokens = raw.split(';');
  const merged = [];
  for (const tok of tokens) {
    const t = tok.trim();
    if (!t) continue;
    const eq = t.indexOf('=');
    if (eq > 0) {
      merged.push({ k: t.slice(0, eq).trim(), v: t.slice(eq + 1).trim() });
    } else if (merged.length && merged[merged.length - 1].k.toLowerCase() === 'gene') {
      merged[merged.length - 1].v = merged[merged.length - 1].v ? `${merged[merged.length - 1].v},${t}` : t;
    } else {
      merged.push({ k: '', v: t });
    }
  }
  for (const it of merged) {
    const k = it.k.toLowerCase();
    const v = it.v;
    if (!v || v === 'NA') continue;
    if (k === 'n_het') {
      const n = Number(v);
      parts.push(Number.isFinite(n) ? `${n} het donor${n === 1 ? '' : 's'}` : `het donors: ${esc(v)}`);
    } else if (k === 'rho_dip') {
      parts.push(`diploid \u03c1 = ${esc(v)}`);
    } else if (k === 'het_asca_p') {
      parts.push(`het ASCA p = ${esc(v)}`);
    } else if (k === 'gene') {
      const genes = v.split(',').map(s => s.trim()).filter(Boolean);
      if (genes.length) parts.push(`${genes.length === 1 ? 'Gene' : 'Genes'}: ${genes.map(g => wrap(g)).join(', ')}`);
    } else if (k === 'priority') {
      const cleanP = v.split(',').map(s => s.trim().replace(/_/g, ' ')).filter(Boolean).join(', ');
      if (cleanP) parts.push(`Priority: ${esc(cleanP)}`);
    } else if (k === 'gtex') {
      if (v.toLowerCase() === 'none') {
        parts.push('No GTEx eQTL');
      } else {
        const m = v.match(/^([^:]+):([^(]+)(?:\((.*))?$/);
        if (m) {
          const gene = m[1].trim();
          const tis = m[2].trim().replace(/_/g, ' ');
          const rest = m[3] != null ? m[3].trim() : '';
          const closed = rest.endsWith(')');
          const inner = closed ? rest.slice(0, -1) : rest;
          let statToks = inner ? inner.split(',').map(s => s.trim()).filter(Boolean) : [];
          if (!closed && statToks.length) statToks = statToks.slice(0, -1);
          const fmtStats = [];
          for (const st of statToks) {
            if (/^nes=/i.test(st)) fmtStats.push(`NES = ${esc(st.slice(4))}`);
            else if (/^nT=/i.test(st)) {
              const nt = Number(st.slice(3));
              if (Number.isFinite(nt)) fmtStats.push(`${nt} tissue${nt === 1 ? '' : 's'}`);
            } else if (/^\d/.test(st)) {
              fmtStats.push(`p = ${esc(st)}`);
            } else {
              fmtStats.push(esc(st));
            }
          }
          const detail = [esc(tis), ...fmtStats].filter(Boolean).join(', ');
          parts.push(`GTEx eQTL: ${wrap(gene)}${detail ? ` (${detail})` : ''}`);
        } else {
          parts.push(`GTEx: ${wrap(v.replace(/_/g, ' '))}`);
        }
      }
    } else {
      parts.push(wrap(k ? `${k.replace(/_/g, ' ')}: ${v}` : v));
    }
  }
  return parts;
}
function formatEpiNotesHtml(notes) {
  const parts = formatEpiNotesParts(notes, true);
  return parts.length ? parts.join(' &middot; ') : '&mdash;';
}
function formatEpiNotesPlain(notes) {
  const parts = formatEpiNotesParts(notes, false);
  return parts.join(' · ').replace(/&amp;/g, '&').replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&quot;/g, '"');
}
function formatGwasStatHtml(stat) {
  const toks = String(stat || '').split(';').map(s => s.trim()).filter(Boolean);
  const out = [];
  for (const tok of toks) {
    const mIntron = tok.match(/^introns=(chr[0-9XYM]+):(\d+):(\d+):clu_\d+_([+-])(?::.*)?$/i);
    if (mIntron) {
      out.push(`intron ${esc(mIntron[1])}:${Number(mIntron[2]).toLocaleString()}&ndash;${Number(mIntron[3]).toLocaleString()} (${esc(mIntron[4])})`);
      continue;
    }
    const mPmid = tok.match(/^PMID=(\d{6,9})$/i);
    if (mPmid) {
      out.push(linkifyPanBio(`PMID:${mPmid[1]}`));
      continue;
    }
    const mKv = tok.match(/^([^=]+)=(.*)$/);
    if (mKv) {
      const k = mKv[1].trim();
      const v = mKv[2].trim();
      if (!v) continue;
      if (k === 'OR/B') out.push(`OR/\u03b2 = ${esc(v)}`);
      else if (k === 'beta') out.push(`\u03b2 = ${esc(v)}`);
      else if (k === 'q_all') out.push(`q = ${esc(v)}`);
      else out.push(`${esc(k)} = ${linkifyPanBio(v)}`);
      continue;
    }
    out.push(linkifyPanBio(tok));
  }
  return out.join(' &middot; ');
}
function getEffectiveL1Orf(l1, x, which, linkedOrfs, locusNh) {
  const stat = getL1OrfStat(l1, x, which, linkedOrfs);
  const orfList = Array.isArray(linkedOrfs) ? linkedOrfs : [];
  const oObj = which === 'orf1'
    ? (orfList.find(o => o.ft === 'orf1p') || null)
    : (orfList.find(o => o.ft === 'orf2p') || orfList.find(o => o.ft === 'pol') || orfList.find(o => o.ft === 'orf2p_en') || null);
  const oProfRaw = oObj ? getOrfLengthProfile(oObj) : null;
  const canon = which === 'orf1' ? 338 : 1275;
  const fullMin = which === 'orf1' ? 287 : 1240;
  const stubMax = which === 'orf1' ? 169 : 638;
  let cnt = stat.cnt, nh = stat.nh || locusNh || 0, aa = which === 'orf1' ? (l1?.o1aa || 0) : (l1?.o2aa || 0);
  let fromFallbackObj = false;
  if (which === 'orf2' && cnt === 0 && oObj && (oObj.n_int || 0) > 0) {
    cnt = Number(oObj.n_int);
    nh = getOrfVerifiedNh(oObj) || nh;
    aa = oProfRaw?.aa || oObj.mod_aa || 0;
    fromFallbackObj = true;
  }
  const pct = nh > 0 ? (cnt / nh) * 100 : (stat.pct ?? 0);
  const l1Direct = !fromFallbackObj && cnt > 0 && aa > 0 && (which === 'orf1' ? (l1?.o1h || 0) > 0 : (l1?.o2h || 0) > 0);
  const useObjProf = Boolean(oProfRaw && (!l1Direct || (oObj && oObj.ft === (which === 'orf1' ? 'orf1p' : 'orf2p') && Math.abs((oProfRaw.aa || 0) - aa) <= 15)));
  const isStub = Boolean(cnt > 0 && (useObjProf ? oProfRaw.isFragment : (aa > 0 && aa < stubMax)));
  const isPartial = Boolean(cnt > 0 && !isStub && (useObjProf ? oProfRaw.isPartial : (aa > 0 && aa < fullMin)));
  const isFull = Boolean(cnt > 0 && !isStub && !isPartial);
  const oProf = useObjProf
    ? oProfRaw
    : (cnt > 0 && aa > 0
      ? { aa, maxAa: aa, refAa: 0, canon, minFull: stubMax, isFragment: isStub, isPartial, isFull, pctCanon: Math.min(100, Math.round((aa / canon) * 100)), label: which === 'orf1' ? 'ORF1p' : 'ORF2p', tier: isFull ? 'INTACT_FULL' : (isPartial ? 'PARTIAL_ORF' : 'DOMAIN_FRAGMENT') }
      : oProfRaw);
  return { cnt, nh, pct, aa, canon, oObj, oProf, isStub, isPartial, isFull, note: stat.note, text: nh > 0 ? `${cnt}/${nh}` : stat.text };
}
function formatEffectiveL1Tier(l1, e1, e2) {
  if (!l1 || !e1 || !e2) return 'Disrupted (0 intact canonical ORFs)';
  if (l1.tier === 'FULL_DUAL_INTACT_RC' && e1.isFull && e2.isFull) return 'Dual-intact active L1';
  const anyFull = e1.isFull || e2.isFull;
  const anyPart = e1.isPartial || e2.isPartial;
  const anyStub = e1.isStub || e2.isStub;
  if (!anyFull && !anyPart) {
    return anyStub ? 'Disrupted (domain stubs only; 0 intact ORFs)' : 'Disrupted (0 intact canonical ORFs)';
  }
  if (e1.isFull && e2.isFull) return 'Dual-intact active L1';
  if (e1.isFull && e2.isPartial) {
    const max2 = e2.oObj?.max_aa || e2.aa || 0;
    if (max2 >= 1240) return `Polymorphic active L1 (modal ${e2.aa} aa; up to ${max2} aa)`;
    return `Dual-ORF L1 (truncated ORF2p, ${e2.aa}/1,275 aa)`;
  }
  if (e1.isPartial && e2.isFull) {
    return `Dual-ORF L1 (partial ORF1p, ${e1.aa}/338 aa; intact ORF2p)`;
  }
  if ((e1.isFull || e1.isPartial) && (e2.isFull || e2.isPartial)) return 'Dual partial L1 (truncated ORFs)';
  return anyFull ? 'Single-ORF L1' : 'Partial / single-ORF L1 (truncated)';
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
  const str = String(s).trim();
  if (!str) return '';
  const codes = str.match(/\b[A-Z]{2,4}\b/g);
  if (!codes || !codes.length) return '';
  const out = new Set();
  for (let i = 0; i < codes.length; i++) {
    const syn = CANCER_SYNONYMS[codes[i]];
    if (syn) out.add(syn);
  }
  return out.size ? [...out].join(' ') : '';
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
  const isL1Orf = o.cls === 'NonLTR_Retrotransposon_LINE1' || /^LINE1_/i.test(o.lid || '') || /^GEVE_L1/i.test(o.lid || '') || /^LINE[-_]?1$/i.test(o.fam || '');
  if (o.ft === 'orf1p') return { title: 'ORF1p', note: '' };
  if (o.ft === 'orf2p') return { title: 'ORF2p', note: '' };
  if (o.ft === 'orf2p_en') return { title: 'ORF2p (EN)', note: '' };
  if (o.ft === 'pol' && isL1Orf) return { title: 'ORF2p (RT)', note: '' };
  const capMap = { gag: 'Gag', pro: 'Pro', pol: 'Pol', env: 'Env', rec: 'Rec', np9: 'Np9', capsid: 'Capsid' };
  return { title: capMap[String(o.ft || '').toLowerCase()] || o.ft, note: '' };
}

function isRestoredOrfTrait(tr) {
  if (!tr) return false;
  const def = String(tr.def || '');
  const tid = String(tr.tid || tr.lid || '');
  const cat = String(tr.cat || '');
  return /^restored_intact_/i.test(def) || /ORF_RESTORED/i.test(cat) || /::RESTORED_ORF/i.test(tid);
}

function hml2CanonicalContrast(tr, rt) {
  if (!tr || !rt || !rt.n) return '';
  const ft = String(tr.ft || '').toLowerCase();
  const map = {
    gag: ['gag', 'canonical gag'],
    pro: ['gag_pro', 'canonical gag-pro'],
    pol: ['gag_pro_pol', 'canonical gag-pro-pol'],
    env: ['env', 'canonical env'],
    rec: ['rec', 'spliced rec'],
    np9: ['np9', 'spliced np9'],
  };
  const entry = map[ft];
  if (!entry || rt[entry[0]] == null) return '';
  const cnt = rt[entry[0]];
  return `292-donor ${entry[1]}: ${cnt}/${rt.n} (${((cnt / rt.n) * 100).toFixed(1)}%)`;
}

function traitEventLabel(tr) {
  if (!tr) return 'Allele frequency';
  const def = String(tr.def || '');
  const tid = String(tr.tid || tr.lid || '');
  const isL1 = /^LINE1_/i.test(tid) || /(?:^|_)L1(?:HS|PA|P|M)/i.test(tid) || /LINE-?1/i.test(tr.fam || '');
  const ftMap = { gag: 'Gag', pro: 'Pro', pol: 'Pol', env: 'Env', rec: 'Rec', np9: 'Np9', capsid: 'Capsid', orf1p: 'ORF1p', orf2p: 'ORF2p', orf2p_en: 'ORF2p EN' };
  const mRest = def.match(/restored_intact_([a-z0-9_]+?)(?:_ORF)?\(max=(\d+)aa_vs_ref=(\d+)aa\)/i);
  if (mRest || isRestoredOrfTrait(tr)) {
    const rawKey = (mRest ? mRest[1] : String(tr.ft || '')).toLowerCase();
    const orfNm = (isL1 && rawKey === 'pol') ? 'ORF2p (RT domain)' : (ftMap[rawKey] || (mRest ? mRest[1] : tr.ft || 'TE'));
    const maxAa = mRest ? Number(mRest[2]) : 0;
    const canonStubMap = { gag: 550, pro: 200, pol: 900, env: 550, capsid: 500, orf1p: 338, orf2p: 1275, orf2p_en: 1275 };
    const canonAa = canonStubMap[rawKey] || 0;
    if (maxAa > 0 && canonAa > 0 && maxAa < 0.5 * canonAa) {
      return `${orfNm} domain-stub (${maxAa}/${canonAa} aa, not intact) ORF restoration call (377-donor survey)`;
    }
    return `${orfNm} ORF restoration call (377-donor survey)`;
  }
  if (/L1_BOTH_INTACT/i.test(tid) || /L1_BOTH_INTACT/i.test(tr.cat || '')) return 'Dual-intact LINE-1 (ORF1p + ORF2p; 377-donor survey)';
  const mLoss = def.match(/^intact_([a-z0-9_]+?)(?:_ORF)?\(>=(\d+)aa,ref=(\d+)aa\)/i);
  if (mLoss) {
    const rawKey = mLoss[1].toLowerCase();
    const orfNm = (isL1 && rawKey === 'pol') ? 'ORF2p (RT domain)' : (ftMap[rawKey] || mLoss[1]);
    return `${orfNm} domain-survey ORF ≥${mLoss[2]} aa (377-donor survey)`;
  }
  if (isL1 && tr.ft === 'pol') return 'ORF2p (RT domain) ORF call (377-donor survey)';
  if (tr.ft && ftMap[tr.ft]) return `${ftMap[tr.ft]} ORF call (377-donor survey)`;
  if (/SOLOLTR/i.test(tid) || /SOLO_LTR/i.test(tr.cat || '')) return 'Solo-LTR presence';
  if (/STRUCT::PRESENT/i.test(tid) || /STRUCT/i.test(tr.cat || '')) return 'Element insertion presence';
  return cleanClassLabel(tr.cat || 'Polymorphic allele');
}

function exactTraitAf(tr) {
  if (!tr || tr.af == null) return null;
  const nh = tr.nh || 0;
  if (nh > 0) {
    const k = Math.round(tr.af * nh);
    if (Math.abs((k / nh) - tr.af) <= 0.00011) return k / nh;
  }
  return tr.af;
}

function humanTraitHeadline(tr, rt = null) {
  if (!tr) return '';
  const nh = tr.nh || 754;
  const effAf = exactTraitAf(tr) ?? 0;
  const pct = (effAf * 100).toFixed(1);
  const nCar = Math.round(effAf * nh);
  const def = String(tr.def || '');
  const mRest = def.match(/restored_intact_([a-z0-9_]+?)(?:_ORF)?\(max=(\d+)aa_vs_ref=(\d+)aa\)/i);
  const isRest = Boolean(mRest || isRestoredOrfTrait(tr));
  const isLoss = /^intact_([a-z0-9_]+?)(?:_ORF)?\(>=(\d+)aa,ref=(\d+)aa\)/i.test(def);
  let refAaDisp = mRest ? Number(mRest[3]) : null;
  if (mRest && refAaDisp === 0 && typeof DB !== 'undefined' && DB?.orfsByLocus?.[tr.lid]) {
    const ftKey = String(mRest[1] || tr.ft || '').toLowerCase();
    const matchO = DB.orfsByLocus[tr.lid].find(o => String(o.ft || '').toLowerCase() === ftKey && (o.ref_aa || 0) > 0);
    if (matchO) refAaDisp = matchO.ref_aa;
  }
  const lenNote = mRest ? `; max ${mRest[2]} vs. ref ${refAaDisp} aa` : '';
  const unit = (isRest || isLoss) ? 'scored haps' : 'HPRC haps';
  const base = `${traitEventLabel(tr)}: ${pct}% (${nCar}/${nh} ${unit}${lenNote})`;
  if ((isRest || isLoss) && rt) {
    const contrast = hml2CanonicalContrast(tr, rt);
    if (contrast) return `${base} · ${contrast}`;
  }
  return base;
}

function addOrfKey(set, k) {
  if (!k) return set;
  const out = set === EMPTY_ORF_SET ? new Set() : set;
  out.add(k);
  return out;
}

function isContradictoryHml2OrfTrait(t, x) {
  if (!t || !x) return false;
  const rt = (x.routes && x.routes.n) ? x.routes
    : ((x.routes_non_s5 && x.routes_non_s5.n) ? x.routes_non_s5
    : ((x.frag_routes && x.frag_routes.n) ? x.frag_routes : null));
  const ft = String(t.ft || '').toLowerCase();
  const rkMap = { gag: 'gag', pro: 'gag_pro', pol: 'gag_pro_pol', env: 'env', rec: 'rec', np9: 'np9' };
  const rk = rkMap[ft];
  if (!rk) return false;
  if (rt) {
    let canonCnt = rt[rk] || 0;
    if (ft === 'env' && x.pt === 'Type 1') {
      canonCnt = Math.max(canonCnt, rt.t1_env || 0, rt.gag_pro_pol_env || 0);
    }
    return canonCnt === 0 && (t.af || 0) > 0;
  }
  if (x.r754 && (x.r754.kn || 0) > 0) {
    const sc = x.r754.sc || {};
    const dr = x.r754.dr || {};
    const k754Map = { gag: 'gag', pro: 'gag_pro', pol: 'gag_pro_pol', env: 'env', rec: 'acc', np9: 'acc' };
    const drKey = (ft === 'rec' || ft === 'np9') ? 'acc' : ft;
    const drCnt = (ft === 'gag' || ft === 'env' || ft === 'rec' || ft === 'np9') ? (dr[drKey] || 0) : 0;
    const c754 = (sc[k754Map[ft]] || 0) + drCnt;
    return c754 === 0 && (t.af || 0) > 0;
  }
  return false;
}

function isChrXPar(c, s) {
  if (c !== 'chrX' || !(s > 0)) return false;
  return (s >= 10001 && s <= 2781479) || (s >= 155701383 && s <= 156030895);
}

function tandemAltFrac(t) {
  if (!t) return 0;
  if (t.n_hprc_ok > 0 && t.n_expanded_haps != null && t.n_contracted_haps != null) {
    return (Number(t.n_expanded_haps) + Number(t.n_contracted_haps)) / Number(t.n_hprc_ok);
  }
  return Number(t.alt_cn_af || 0);
}

async function buildUnifiedIndex(ncorfs, noncoding, loci, teorfs, traits, sololtr, epigenome, gwas, hml2, line1, meis, mirnas, lncrnas, pseudos, tandemDoc = null, opts = null) {
  const yc = opts && opts.yieldCtrl ? opts.yieldCtrl : null;
  const cytoByChr = opts && opts.cytoIdx ? opts.cytoIdx.byChr : DB.cytobands;
  const fireMap = opts && opts.fireByUid !== undefined ? (opts.fireByUid || {}) : (DB.fireByUid || {});
  const bandOf = (c, s) => findBandIn(cytoByChr, c, s);

  const traitsByLoc = {};
  const topTraitByLoc = {};
  await forEachChunked(traits, t => {
    (traitsByLoc[t.lid] ||= []).push(t);
    if (!topTraitByLoc[t.lid] || (t.fst ?? 0) > (topTraitByLoc[t.lid].fst ?? 0)) topTraitByLoc[t.lid] = t;
  }, yc, 256);

  const orfsByLoc = {};
  await forEachChunked(teorfs, o => { (orfsByLoc[o.lid] ||= []).push(o); }, yc, 512);

  const gwasByLoc = {};
  gwas.forEach(g => {
    const lid = (g.tid || '').split('::')[0];
    if (lid) (gwasByLoc[lid] ||= []).push(g);
  });

  const epiByLoc = {};
  epigenome.forEach(e => { (epiByLoc[e.tid.split('::')[0]] ||= []).push(e); });

  const l1ByLoc = {};
  await forEachChunked(line1, l => { l1ByLoc[l.lid] = l; }, yc, 512);

  const unified = [];
  const hml2Ids = new Set();

  // 0. HML-2 Reference, Polymorphic & Tandem Array / CNV Elements (349)
  await forEachChunked(hml2, x => {
    hml2Ids.add(x.id);
    const band = (x.s > 0 ? bandOf(x.c, x.s) : '') || (x.loc ? (/^HML-2_acro_/i.test(x.loc) ? 'Acrocentric' : x.loc.replace(/^HML-2_/, '').replace(/_.*$/, '')) : '');
    const hml2AllTraits = traitsByLoc[x.id] || [];
    const hml2ValidTraits = hml2AllTraits.filter(t => !isContradictoryHml2OrfTrait(t, x));
    const hasContraOnly = hml2AllTraits.length > 0 && hml2ValidTraits.length === 0;
    const tr = hml2ValidTraits.reduce((best, t) => (!best || (t.fst ?? 0) > (best.fst ?? 0)) ? t : best, null);
    const gList = gwasByLoc[x.id] || [];
    const cnv = x.cnv || null;
    const isUnloc = isUnlocalizedBucket(cnv, x);
    const rt = x.routes || null;
    const hasCnv = Boolean(cnv && (cnv.mc > 0 || cnv.max_cp > 1));
    const isArray = Boolean(cnv && (cnv.mc >= 5 || cnv.max_cp >= 3 || (cnv.dist && cnv.dist.length > 0)));
    const pfFrac = exactFreq(x.np, x.nh, x.pf);
    const pf = pfFrac != null ? pfFrac * 100 : null;
    const hasPolySv = Array.isArray(x.polyltr_sv) && x.polyltr_sv[1] > 0 && x.polyltr_sv[0] > 0;
    const isEmptyRef = x.et === 'empty_site' || x.src === 'HPRC_R3_netnew' || x.src === 'NOVEL_NONREF_LTR5_HS_SOLO_LTR' || (x.src === 'HML2_CURATED_S5' && x.s === 0);
    const isPoly = isUnloc ? true : (hasCnv || hasPolySv || (pf != null && x.nh > 0 && pf < 98.5) || (x.prv > 0 && x.sltr > 0) || Boolean(tr));
    const fst = tr ? (tr.fst ?? x.fst ?? 0) : ((hasContraOnly && pf != null && pf >= 99.5) ? 0 : (x.fst ?? 0));

    let varTier = isUnloc ? 'variable' : (isEmptyRef ? 'nonref' : (fst >= 0.14 ? 'divergent' : (isPoly ? 'variable' : 'conserved')));
    let varLabel = isUnloc ? 'Unlocalized group'
      : (isEmptyRef ? ((x.src === 'HML2_CURATED_S5' && x.et !== 'empty_site') ? 'CHM13 / Array CNV' : 'Absent from GRCh38')
      : (isArray ? 'Tandem array / CNV' : (fst >= 0.14 ? 'Ancestry-divergent' : (hasCnv ? 'Copy-number variable' : (isPoly ? 'Polymorphic' : 'Fixed / conserved')))));
    if (isArray && varTier === 'conserved') varTier = 'variable';

    const pDelta = isUnloc ? '' : (tr
      ? popDeltaText(tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false)
      : popDeltaText(x.afr, null, x.eas, x.eur, null, false));

    let how = '';
    if (isUnloc && cnv) {
      const obsN = cnv.grp_obs ?? x.np ?? 0;
      const mcBit = cnv.mc > 0 ? ` · ${cnv.mc} haplotypes with multiple records (max ${cnv.max_cp}x)` : '';
      how = `${PAN_UNLOC_MSG} ${obsN} observed haplotypes${mcBit}`;
    } else if (isArray && cnv) {
      const den = cnv.el || cnv.kn;
      how = `Tandem array: ${cnv.mc}/${den} (${den ? ((cnv.mc / den) * 100).toFixed(1) : '0.0'}%) multi-copy haps (up to ${cnv.max_cp}x)`;
    } else if (isEmptyRef && (x.src !== 'HML2_CURATED_S5' || x.et === 'empty_site')) {
      const insTag = x.ins_bp > 0 ? `+${x.ins_bp >= 1000 ? (x.ins_bp / 1000).toFixed(1) + ' kb' : x.ins_bp + ' bp'} ` : '';
      const isNonRefSolo = x.et === 'empty_site' && !(x.prv > 0) && !(x.r754?.prv > 0) && !(x.r754?.mc > 0) && (x.sltr > 0 || x.r754?.sltr > 0 || Boolean(x.sl));
      const noun = isNonRefSolo ? 'solo-LTR' : 'insertion';
      how = x.nh > 0
        ? `Non-ref ${insTag}${noun} present: ${(pf ?? 0).toFixed(1)}% (${x.np}/${x.nh} HPRC haps)` + (pDelta ? ` · ${pDelta}` : '')
        : `Non-ref ${insTag}${noun} (${x.np ?? 0} observed haplotypes)`;
    } else if (x.prv > 0 && x.sltr > 0 && x.nh > 0) {
      const isStructTr = !tr || /STRUCT|SOLOLTR|SOLO_LTR/i.test(`${tr.cat || ''} ${tr.tid || ''}`);
      const deltaBit = pDelta
        ? (isStructTr ? ` · ${pDelta}` : ` · ${tr.ft ? tr.ft[0].toUpperCase() + tr.ft.slice(1) + ' ORF ' : 'Trait '}${pDelta}`)
        : '';
      const mcBit = hasCnv
        ? ` · ${cnv.mc} multi-copy${x.r754?.mc != null && x.r754.mc !== cnv.mc ? ' (292-donor)' : ''}`
        : '';
      how = `Provirus ${x.prv}/${x.nh} (${((x.prv / x.nh) * 100).toFixed(1)}%) vs. solo-LTR ${x.sltr}/${x.nh} (${((x.sltr / x.nh) * 100).toFixed(1)}%) haps${mcBit}${deltaBit}`;
    } else if (tr) {
      how = humanTraitHeadline(tr, rt) + (pDelta ? ` · ${pDelta}` : '');
    } else if (rt && rt.gag_pro_pol_env > 0) {
      how = `Type 1 provirus · Gag-Pro-Pol-Env intact: ${((rt.gag_pro_pol_env / rt.n) * 100).toFixed(1)}% (${rt.gag_pro_pol_env}/${rt.n} haps) · Np9 ${rt.np9}/${rt.n} (${fmtRatioPct(rt.np9, rt.n)})`;
    } else if (rt && rt.gag_pro_pol > 0) {
      how = `${x.pt || 'Provirus'} · Gag-Pro-Pol intact: ${((rt.gag_pro_pol / rt.n) * 100).toFixed(1)}% (${rt.gag_pro_pol}/${rt.n} haps)` + (rt.env ? ` · Env ${rt.env}/${rt.n} (${fmtRatioPct(rt.env, rt.n)})` : '');
    } else if (rt && (rt.gag || rt.env || rt.t1_env || rt.rec || rt.np9)) {
      const parts = [];
      if (rt.gag) parts.push(`Gag ${fmtPctSmart((rt.gag / rt.n) * 100)}%`);
      if (rt.env) parts.push(`Env ${fmtPctSmart((rt.env / rt.n) * 100)}%`);
      if (rt.t1_env) parts.push(`T1 Env ${fmtPctSmart((rt.t1_env / rt.n) * 100)}%`);
      if (rt.rec) parts.push(`Rec ${fmtPctSmart((rt.rec / rt.n) * 100)}%`);
      if (rt.np9) parts.push(`Np9 ${fmtPctSmart((rt.np9 / rt.n) * 100)}%`);
      how = `${x.frag ? 'Proviral fragment' : (x.pt || 'Provirus')} · Partially intact (${parts.join(' · ')}; ${rt.n} single-copy provirus haps)`;
    } else if (rt && rt.n > 0) {
      const spanTxt = (x.s > 0 && x.e > x.s) ? ` (${fmtInt(x.e - x.s)} bp)` : '';
      how = `${x.frag ? 'Proviral fragment' + spanTxt : (x.pt || 'Provirus')} · All viral ORFs disrupted/deleted (0/${rt.n}, 0.0% intact)`;
    } else if (x.frag_routes && x.frag_routes.n > 0) {
      const fr = x.frag_routes;
      const fParts = [];
      if (fr.gag) fParts.push(`Gag ${fr.gag}/${fr.n} (${fmtRatioPct(fr.gag, fr.n)})`);
      if (fr.env) fParts.push(`Env ${fr.env}/${fr.n} (${fmtRatioPct(fr.env, fr.n)})`);
      if (fr.t1_env) fParts.push(`T1 Env ${fr.t1_env}/${fr.n} (${fmtRatioPct(fr.t1_env, fr.n)})`);
      if (fr.rec) fParts.push(`Rec ${fr.rec}/${fr.n} (${fmtRatioPct(fr.rec, fr.n)})`);
      if (fr.np9) fParts.push(`Np9 ${fr.np9}/${fr.n} (${fmtRatioPct(fr.np9, fr.n)})`);
      const mcExtra = x.routes_mc?.n ? ` · ${x.routes_mc.n} multi-copy haps` : '';
      how = fParts.length
        ? `Fragment/remnant (${fParts.join(' · ')}; ${fr.n} fragment haps${mcExtra})`
        : `Fragment/remnant · 0/${fr.n} (0.0%) intact viral ORFs${mcExtra}`;
    } else if (x.routes_non_s5 && x.routes_non_s5.n > 0) {
      const ns = x.routes_non_s5;
      const nsParts = [];
      if (ns.gag) nsParts.push(`Gag ${ns.gag}/${ns.n} (${fmtRatioPct(ns.gag, ns.n)})`);
      if (ns.env) nsParts.push(`Env ${ns.env}/${ns.n} (${fmtRatioPct(ns.env, ns.n)})`);
      if (ns.rec) nsParts.push(`Rec ${ns.rec}/${ns.n} (${fmtRatioPct(ns.rec, ns.n)})`);
      if (ns.np9) nsParts.push(`Np9 ${ns.np9}/${ns.n} (${fmtRatioPct(ns.np9, ns.n)})`);
      how = nsParts.length
        ? `${x.pt || 'Provirus'} · Partially intact (${nsParts.join(' · ')}; ${ns.n} primary provirus rows)`
        : `${x.pt || 'Provirus'} · All viral ORFs disrupted/deleted (0/${ns.n}, 0.0% intact)`;
    } else if (cnv && cnv.obs) {
      const fmtObs = String(cnv.obs).trim()
        .replace(/\bsolo-ltr\b/gi, 'solo-LTR')
        .replace(/\bltr-bearing\b/gi, 'LTR-bearing')
        .replace(/(\d+)\/(\d+)(?!\s*\()/g, (_, a, b) => `${a}/${b} (${Number(b) ? ((Number(a) / Number(b)) * 100).toFixed(1) : '0.0'}%)`);
      how = trimText(fmtObs ? fmtObs.charAt(0).toUpperCase() + fmtObs.slice(1) : '', 110);
    } else if (!x.nh && !isEmptyRef) {
      if (hasPolySv) {
        const [ac, an, minDl, maxDl] = x.polyltr_sv;
        const dl = minDl === maxDl ? `${minDl > 0 ? '+' : ''}${minDl} bp` : `${minDl > 0 ? '+' : ''}${minDl}..${maxDl > 0 ? '+' : ''}${maxDl} bp`;
        how = `HPRC Rel. 2 wave VCF: ${ac}/${an} (${((ac / an) * 100).toFixed(1)}%) carry ${dl} SV`;
      } else {
        const spanTxt = (x.s > 0 && x.e > x.s) ? ` (${fmtInt(x.e - x.s)} bp)` : '';
        how = `Present in GRCh38${spanTxt} · not callable in HPRC assemblies`;
      }
    } else if (hasPolySv && (pf == null || pf >= 98.5 || pf <= 0.5)) {
      const [ac, an, minDl, maxDl] = x.polyltr_sv;
      const dl = minDl === maxDl ? `${minDl > 0 ? '+' : ''}${minDl} bp` : `${minDl > 0 ? '+' : ''}${minDl}..${maxDl > 0 ? '+' : ''}${maxDl} bp`;
      how = `HPRC Rel. 2 wave VCF: ${ac}/${an} (${((ac / an) * 100).toFixed(1)}%) carry ${dl} SV · ${x.np}/${x.nh} (${(pf ?? 0).toFixed(1)}%) flanks present`;
    } else {
      how = `Element present: ${(pf ?? 0).toFixed(1)}% (${x.np}/${x.nh} HPRC haps)` + (pDelta ? ` · ${pDelta}` : '');
    }

    const ccre = x.ccre || '';
    const tfbs = x.tfbs || '';
    const ntf = effTfCount(x.ntf, tfbs);
    const rna = x.rna || '';
    const gwasTxt = x.gwas || (tr && tr.tgw) || (gList[0] ? `${gList[0].target} ${gList[0].rsid}` : '');
    let fallbackNote = gwasTxt ? `GWAS: ${trimText(gwasTxt, 44)}`
      : (rna ? `Overlaps ${trimText(rna, 42)}`
      : (isArray ? `Max ${cnv.max_cp}x/hap`
      : (rt && rt.gag_pro_pol_env ? `Gag-Pro-Pol-Env · Np9`
      : (tr && tr.ttier === 'UNTAGGED' ? 'Long-read only' : (tr && tr.r2 != null ? `Tag SNP r²=${tr.r2.toFixed(2)}` : cleanClassLabel(x.et))))));
    const note = regContextText(ccre, tfbs, ntf, fallbackNote);

    const canonicalShort = formatHml2CanonicalShort(x.loc);
    const firstAlias = x.alias ? x.alias.split(',')[0].trim() : '';
    let displayName = x.id;
    if (x.loc && firstAlias && firstAlias.toLowerCase() !== canonicalShort.toLowerCase()) displayName = `HML-2 ${canonicalShort} · ${firstAlias}`;
    else if (x.loc) displayName = `HML-2 ${canonicalShort}`;
    else if (x.et === 'HML2_SOLO_LTR' && x.s > 0) displayName = `HML-2 Solo-LTR · ${band || x.c} (${(x.s / 1e6).toFixed(2)} Mb)`;
    else if (/^(?:POLYLTR|KCON_NOVEL)_/i.test(x.id) && x.s > 0) {
      const mSub = x.id.match(/^(?:POLYLTR|KCON_NOVEL)_(.+?)_chr/i);
      const subTok = mSub ? mSub[1] : 'LTR5';
      displayName = `${isEmptyRef ? 'Non-ref ' : ''}HML-2 Solo-LTR (${subTok}) · ${band || x.c} (${(x.s / 1e6).toFixed(2)} Mb)`;
    } else if (/^(?:DISCOV|GEVE)_/i.test(x.id) && x.s > 0) {
      displayName = `${isEmptyRef ? 'Non-ref ' : ''}HML-2 · ${band || x.c} (${(x.s / 1e6).toFixed(2)} Mb)`;
    }

    const isPureSolo = isPureSoloHml2(x, cnv);
    let typeSub = isSoloOnlyUnlocBucket(x) ? 'Unlocalized solo-LTR group' : (x.frag ? 'Proviral fragment' : (x.et === 'empty_site' ? (((x.sltr > 0 || x.r754?.sltr > 0) && !(x.prv > 0) && !(x.r754?.prv > 0) && !(x.r754?.mc > 0)) || x.sl ? 'Non-ref solo-LTR' : 'Non-ref insertion') : cleanClassLabel(x.et)));
    if (!isPureSolo && x.pt === 'Type 1') typeSub = isArray ? 'Type 1 · Np9 · Array' : (x.frag ? 'Type 1 fragment · Np9' : 'Type 1 · Np9');
    else if (!isPureSolo && x.pt === 'Type 2') typeSub = isArray ? 'Type 2 · Rec · Env · Array' : (x.frag ? 'Type 2 fragment · Rec' : 'Type 2 · Rec · Env');

    unified.push({
      uid: `hml2:${x.id}`, cat: 'hml2', band,
      name: displayName, subId: displayName !== x.id ? x.id : (x.alias || cleanClassLabel(x.et)),
      chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
      refGenome: isUnloc ? 'Unresolved in GRCh38' : ((isEmptyRef || !(x.s > 0 && x.e > x.s)) ? (x.chm13 ? 'T2T-CHM13 / HPRC' : (isEmptyRef ? 'Absent from GRCh38' : 'Unresolved in GRCh38')) : 'GRCh38'),
      chm13: x.chm13 || '', uniprot: x.up || '', ensg: '', tx: '',
      origin: x.src === 'HML2_CURATED_S5' ? 'HML-2 artifact-filtered pangenome catalog' : 'HPRC Release 2+3 pangenome & HML-2 Type 1/2 catalog',
      typeLabel: 'HERV-K HML-2', typeSub, hml2Type: x.pt || '', accOrf: x.acc || '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: rna, hasTeExon: Boolean(rna), polyTeInfo: '', hasPolyTe: Boolean(rna),
      routesStr: formatRoutesSummary(rt, x.pt),
      globalFreq: isUnloc ? null : (tr ? exactTraitAf(tr) : (x.sl?.af ?? pfFrac ?? null)),
      afr: isUnloc ? null : (tr ? tr.afr : (x.afr ?? x.sl?.afr ?? null)), amr: isUnloc ? null : (tr ? tr.amr : (x.sl?.amr ?? null)), eas: isUnloc ? null : (tr ? tr.eas : (x.eas ?? x.sl?.eas ?? null)), eur: isUnloc ? null : (tr ? tr.eur : (x.eur ?? x.sl?.eur ?? null)), sas: isUnloc ? null : (tr ? tr.sas : (x.sl?.sas ?? null)),
      tagSnp: tr?.tag || gList[0]?.rsid || '', tagR2: tr?.r2 ?? gList[0]?.r2 ?? null,
      hasCnv, isArray, cnv, isUnlocalized: isUnloc,
      untagged: tr ? tr.ttier === 'UNTAGGED' : false,
      hasGwas: Boolean(x.gwas || gList.length || (tr && (tr.ngw || tr.nqtl))),
      isQuiet: false, isActiveL1: false,
      search: null,
      raw: x, trait: tr, kind: 'hml2',
    });
  }, yc, 64);

  // 1. HGSVC3 Polymorphic Alu, SVA, Non-ref LINE-1 & HERV-K MEIs (14,793)
  await forEachChunked(meis, m => {
    const band = bandOf(m.c, m.s);
    const isNonref = m.src === 'NONREF';
    const cat = m.cls === 'Alu' ? 'alu' : (m.cls === 'SVA' ? 'sva' : (m.cls === 'LINE1' ? 'line1' : 'herv'));
    const fst = m.fst || 0;
    const varTier = isNonref ? 'nonref' : (fst >= 0.15 ? 'divergent' : 'variable');
    const varLabel = isNonref ? 'Absent from GRCh38' : (fst >= 0.15 ? 'Ancestry-divergent' : 'Polymorphic in GRCh38');
    const pDelta = popDeltaText(m.afr, m.amr, m.eas, m.eur, m.sas, false);
    const mAf = exactFreq(m.np, m.nh, m.af);
    const pctStr = fmtPctSmart((mAf ?? 0) * 100);
    const how = isNonref
      ? `Non-ref ${m.sub} · ${fmtInt(m.len)} bp · ${pctStr}% global` + (pDelta ? ` · ${pDelta}` : '')
      : (m.np === 0 && m.nh > 0
        ? `GRCh38-private ${m.sub} · deleted in ${m.nh}/${m.nh} HGSVC3 haps`
        : `Polymorphic GRCh38 ${m.sub} · present in ${pctStr}%` + (pDelta ? ` · ${pDelta}` : ''));
    const ccre = m.ccre || '';
    const tfbs = m.tfbs || '';
    const ntf = effTfCount(m.ntf, tfbs);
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
      typeLabel: typeLbl, typeSub: `${m.sub} · ${fmtInt(m.len)} bp`, hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: rna, hasTeExon: Boolean(rna), polyTeInfo: '', hasPolyTe: Boolean(rna),
      routesStr: '',
      globalFreq: mAf, afr: m.afr, amr: m.amr, eas: m.eas, eur: m.eur, sas: m.sas,
      tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: isNonref, hasGwas: false, isQuiet: false, isActiveL1: false,
      search: null,
      raw: m, kind: 'mei',
    });
  }, yc, 256);

  // 2. Human miRNAs with RepeatMasker & Polymorphic TE Overlaps (1,918)
  await forEachChunked(mirnas, m => {
    const band = bandOf(m.c, m.s);
    const hasTe = Boolean(m.te_sub);
    const hasPoly = Boolean(m.poly_te);
    const mirTeSubSp = spaceCommas(m.te_sub);
    const mirTeClsSp = spaceCommas(m.te_cls);
    const varTier = hasPoly ? 'variable' : 'noncoding';
    const varLabel = hasPoly ? 'Polymorphic TE overlap' : (hasTe ? 'TE-derived miRNA' : 'Reference miRNA');
    const polyTeClean = humanizePolyTeText(m.poly_te);
    const how = hasPoly
      ? `Overlaps polymorphic TE: ${trimText(polyTeClean, 55)}` + (hasTe ? ` · ${m.te_pct}% TE (${mirTeSubSp})` : '')
      : (hasTe ? `${m.te_pct}% TE-derived · ${mirTeClsSp}: ${mirTeSubSp}` : `${m.bp} bp miRNA hairpin · no TE overlap`);
    const ccre = m.ccre || '';
    const tfbs = m.tfbs || '';
    const ntf = effTfCount(m.ntf, tfbs);
    const note = regContextText(ccre, tfbs, ntf, hasTe ? `TE: ${trimText(mirTeSubSp, 34)}` : 'miRBase / UCSC wgRna');

    unified.push({
      uid: `mir:${m.id}`, cat: 'mirna', band,
      name: m.sym, subId: `${m.bp} bp · ${m.c}:${fmtInt(m.s)}`,
      chrom: m.c, start: m.s, end: m.e, strand: m.st || '',
      refGenome: 'GRCh38', chm13: '', uniprot: '', ensg: '', tx: '',
      origin: 'UCSC GRCh38 miRBase / wgRna intersected with RepeatMasker, HPRC/HGSVC3 & ENCODE',
      typeLabel: 'miRNA', typeSub: hasTe ? `TE-overlapping · ${mirTeClsSp}` : 'Canonical miRNA', hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: hasTe ? `${m.te_pct}% TE (${mirTeSubSp})` : '', hasTeExon: hasTe || hasPoly,
      polyTeInfo: polyTeClean, hasPolyTe: hasPoly,
      routesStr: '',
      globalFreq: null, afr: null, amr: null, eas: null, eur: null, sas: null,
      tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: false, isQuiet: false, isActiveL1: false,
      search: null,
      raw: m, kind: 'mirna',
    });
  }, yc, 256);

  // 3. GENCODE v50 lncRNAs with Exact TE-Exon & Polymorphic TE Overlaps
  const lncEnsgSet = new Set();
  await forEachChunked(lncrnas, g => {
    lncEnsgSet.add(g.ensg);
    const band = bandOf(g.c, g.s);
    const hasTe = (g.te_nx || 0) > 0;
    const hasPoly = Boolean(g.poly_te);
    const varTier = hasPoly ? 'variable' : 'noncoding';
    const varLabel = hasPoly ? 'Polymorphic TE exon' : (hasTe ? 'TE-exon lncRNA' : 'Reference lncRNA');
    const exWord = g.nx === 1 ? 'exon overlaps' : 'exons overlap';
    const teSubSp = spaceCommas(g.te_sub);
    const teClsSp = spaceCommas(g.te_cls);
    const tePctLbl = fmtTePct(g.te_pct, g.te_bp);
    const lncPolyClean = humanizePolyTeText(g.poly_te);
    const how = hasPoly
      ? `Poly TE in exon: ${trimText(lncPolyClean, 46)}` + (hasTe ? ` · ${g.te_nx}/${g.nx} exon${g.nx === 1 ? '' : 's'} TE · ${tePctLbl}` : '')
      : (hasTe ? `${g.te_nx}/${g.nx} ${exWord} TEs · ${tePctLbl} exonic bp · ${trimText(teSubSp, 34)}` : `${g.nx} exon${g.nx === 1 ? '' : 's'} · ${(g.exbp / 1000).toFixed(1)} kb spliced · no TE exons`);
    const ccre = g.ccre || '';
    const tfbs = g.tfbs || '';
    const ntf = effTfCount(g.ntf, tfbs);
    const tumorTxt = g.top ? `Tumor: ${cleanCancerText(g.top.split(';')[0])}` : '';
    const note = regContextText(ccre, tfbs, ntf, tumorTxt || (hasTe ? g.te_cls : 'GENCODE v50'));
    const quiet = g.gtex != null && g.gtex <= 0.5;

    unified.push({
      uid: `lnc:${g.ensg}`, cat: 'lncrna', band,
      name: g.sym, subId: `${g.ensg} · ${g.nx} exon${g.nx === 1 ? '' : 's'}`,
      chrom: g.c, start: g.s, end: g.e, strand: g.st || '',
      refGenome: 'GRCh38', chm13: '', uniprot: '', ensg: g.ensg, tx: '',
      origin: 'GENCODE v50 lncRNA exons intersected with RepeatMasker 4.2.4, HPRC/HGSVC3 & ENCODE',
      typeLabel: 'lncRNA', typeSub: hasTe ? `${tePctLbl} exonic TE · ${trimText(teClsSp, 22)}` : 'Non-TE lncRNA', hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: hasTe ? `${g.te_nx}/${g.nx} exon${g.nx === 1 ? '' : 's'} (${tePctLbl}): ${teSubSp}` : '', hasTeExon: hasTe || hasPoly,
      polyTeInfo: lncPolyClean, hasPolyTe: hasPoly,
      routesStr: '',
      globalFreq: null, afr: null, amr: null, eas: null, eur: null, sas: null,
      tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: false, isQuiet: quiet, isActiveL1: false,
      search: null,
      raw: g, kind: 'lncrna',
    });
  }, yc, 256);

  // 3b. GENCODE v50 Transcribed & TE-Exon Pseudogenes (processed, unprocessed, unitary)
  const pgEnsgSet = new Set();
  await forEachChunked(pseudos || [], g => {
    pgEnsgSet.add(g.ensg);
    const band = bandOf(g.c, g.s);
    const hasTe = (g.te_nx || 0) > 0;
    const hasPoly = Boolean(g.poly_te);
    const varTier = hasPoly ? 'variable' : 'noncoding';
    const varLabel = hasPoly ? 'Polymorphic TE exon' : (g.tr ? 'Transcribed pseudogene' : (hasTe ? 'TE-exon pseudogene' : 'Pseudogene'));
    const btClean = cleanClassLabel(g.bt);
    const pgExWord = g.nx === 1 ? 'exon overlaps' : 'exons overlap';
    const pgTeSubSp = spaceCommas(g.te_sub);
    const pgTeClsSp = spaceCommas(g.te_cls);
    const pgTePctLbl = fmtTePct(g.te_pct, g.te_bp);
    const pgPolyClean = humanizePolyTeText(g.poly_te);
    const how = hasPoly
      ? `Poly TE in exon: ${trimText(pgPolyClean, 44)}` + (hasTe ? ` · ${g.te_nx}/${g.nx} exon${g.nx === 1 ? '' : 's'} TE · ${pgTePctLbl}` : '')
      : (hasTe ? `${g.te_nx}/${g.nx} ${pgExWord} TEs · ${pgTePctLbl} exonic bp · ${trimText(pgTeSubSp, 32)}` : `${g.nx} exon${g.nx === 1 ? '' : 's'} · ${(g.exbp / 1000).toFixed(1)} kb · ${btClean.toLowerCase()}`);
    const ccre = g.ccre || '';
    const tfbs = g.tfbs || '';
    const ntf = effTfCount(g.ntf, tfbs);
    const tumorTxt = g.top ? `Tumor: ${cleanCancerText(g.top.split(';')[0])}` : '';
    const note = regContextText(ccre, tfbs, ntf, tumorTxt || (hasTe ? g.te_cls : btClean));
    const quiet = g.gtex != null && g.gtex <= 0.5;

    unified.push({
      uid: `pg:${g.ensg}`, cat: 'pseudogene', band,
      name: g.sym, subId: `${g.ensg} · ${g.nx} exon${g.nx === 1 ? '' : 's'}`,
      chrom: g.c, start: g.s, end: g.e, strand: g.st || '',
      refGenome: 'GRCh38', chm13: '', uniprot: '', ensg: g.ensg, tx: '',
      origin: `GENCODE v50 ${btClean.toLowerCase()} intersected with RepeatMasker 4.2.4, HPRC/HGSVC3 & ENCODE`,
      typeLabel: btClean, typeSub: hasTe ? `${pgTePctLbl} exonic TE · ${trimText(pgTeClsSp, 22)}` : (g.tr ? 'Transcribed' : 'Reference'), hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: hasTe ? `${g.te_nx}/${g.nx} exon${g.nx === 1 ? '' : 's'} (${pgTePctLbl}): ${pgTeSubSp}` : '', hasTeExon: hasTe || hasPoly,
      polyTeInfo: pgPolyClean, hasPolyTe: hasPoly,
      routesStr: '',
      globalFreq: null, afr: null, amr: null, eas: null, eur: null, sas: null,
      tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: false, isQuiet: quiet, isActiveL1: false,
      search: null,
      raw: g, kind: 'pseudogene',
    });
  }, yc, 256);

  // 4. Non-canonical & Non-reference ORFs (7,391 records; 7,380 distinct IDs across tracks)
  const seenOrfIds = new Set();
  await forEachChunked(ncorfs, (x, orfIdx) => {
    const isDupOrfId = seenOrfIds.has(x.id);
    seenOrfIds.add(x.id);
    const trackSlug = String(x.track || orfIdx).replace(/[^A-Za-z0-9]+/g, '_').replace(/^_|_$/g, '').slice(0, 24);
    const orfUid = isDupOrfId ? `orf:${x.id}__${trackSlug}` : `orf:${x.id}`;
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
      const lof = humanizeNcorfEdits((x.edits || '').split('|')[0].replace(/^LoF:\s*/, '').trim());
      how = `Intact in ${fmtPctSmart(intact)}% of haplotypes` + (pDelta ? ` · ${pDelta}` : '') + (lof && lof !== 'none' ? ` · ${lof}` : '');
    }

    const quiet = x.gtex !== null && x.gtex <= 0.5;
    const ccre = x.ccre || '';
    const tfbs = x.tfbs || '';
    const ntf = effTfCount(x.ntf, tfbs);
    const fallbackNote = cleanCancerText(x.cancer) || (quiet ? 'Quiet in healthy organs' : (x.tis ? `GTEx max: ${x.tis}` : 'GENCODE Ribo-seq'));
    const note = regContextText(ccre, tfbs, ntf, fallbackNote);
    const cLbl = cleanClassLabel(x.cls);
    const typeLabel = cLbl.toLowerCase().includes('orf') ? cLbl : `${cLbl} ORF`;

    unified.push({
      uid: orfUid, cat: 'ncorf',
      name: x.sym, subId: x.id, chrom: x.c, start: x.s || 0, end: x.e || 0, strand: x.st || '',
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
      search: null,
      raw: x, kind: 'ncorf',
    });
  }, yc, 256);

  // 5. Other Non-coding Dark Transcripts not already in GENCODE v50 lncRNAs or pseudogenes
  await forEachChunked(noncoding, x => {
    const eid = (x.ensg || '').split('.')[0];
    if (lncEnsgSet.has(eid) || pgEnsgSet.has(eid)) return;
    const quiet = (x.gtex ?? 99) <= 0.5;
    unified.push({
      uid: `ncg:${x.ensg}`, cat: 'noncoding',
      name: x.sym, subId: eid, chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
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
      search: null,
      raw: x, kind: 'noncoding',
    });
  }, yc, 256);

  // 6. Master TE & Retroelement Structural Loci (9,359 pre-dedup)
  await forEachChunked(loci, x => {
    if (hml2Ids.has(x.id)) return;
    const tr = topTraitByLoc[x.id];
    const isHerv = x.cls === 'HERV_Retroviridae';
    const isL1 = x.cls === 'NonLTR_Retrotransposon_LINE1';
    const l1 = isL1 ? l1ByLoc[x.id] : null;
    const gList = gwasByLoc[x.id] || [];
    const band = bandOf(x.c, x.s);
    const l1OrfsIdx = l1 ? ((typeof orfsByLoc !== 'undefined' ? orfsByLoc[x.id] : DB.orfsByLocus?.[x.id]) || []) : [];
    const l1E1 = l1 ? getEffectiveL1Orf(l1, x, 'orf1', l1OrfsIdx, getChromMaxHaps377(x.c)) : null;
    const l1E2 = l1 ? getEffectiveL1Orf(l1, x, 'orf2', l1OrfsIdx, getChromMaxHaps377(x.c)) : null;
    const isActiveL1 = Boolean(l1 && l1.tier === 'FULL_DUAL_INTACT_RC' && l1E1?.isFull && l1E2?.isFull);
    const isDualTruncL1 = Boolean(l1 && l1.tier === 'FULL_DUAL_INTACT_RC' && !isActiveL1);
    const cat = isHerv ? 'herv' : (isL1 ? 'line1' : 'other_te');
    const pfFrac = exactFreq(x.np, x.nh, x.pf);
    const pf = pfFrac != null ? pfFrac * 100 : null;
    const hp2 = Array.isArray(x.hp2) ? x.hp2 : null;
    const hasHp2Sv = Boolean(hp2 && hp2[0] > 0 && (((hp2[3] || 0) + (hp2[4] || 0) + (hp2[5] || 0)) / hp2[0] >= 0.01));
    const hasPolySv = Array.isArray(x.polyltr_sv) && x.polyltr_sv[1] > 0 && x.polyltr_sv[0] > 0;
    const isPoly = x.nt > 0 || (pf != null && pf < 98) || Boolean(l1 && l1.af != null && l1.af < 0.95) || hasPolySv || hasHp2Sv;
    const fst = x.fst ?? (tr ? tr.fst : (l1 ? l1.fst : null));
    const isNonrefLoc = x.rs === 'ABSENT' || x.rs === 'empty_site';
    const varTier = isNonrefLoc ? 'nonref'
      : ((fst != null && fst >= 0.15) ? 'divergent' : (isPoly ? 'variable' : 'conserved'));
    const varLabel = isNonrefLoc ? 'Absent from GRCh38'
      : ((fst != null && fst >= 0.15) ? 'Ancestry-divergent' : (isPoly ? 'Polymorphic' : 'Fixed / conserved'));

    const pDelta = tr
      ? popDeltaText(tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false)
      : (l1 ? popDeltaText(l1.afr, l1.amr, l1.eas, l1.eur, l1.sas, false)
        : (x.sl ? popDeltaText(x.sl.afr, x.sl.amr, x.sl.eas, x.sl.eur, x.sl.sas, false) : ''));
    let how = '';
    const locBp = (x.s > 0 && x.e > x.s) ? (x.e - x.s) : 0;
    const rmStructLbl = x.rm424_struct
      ? ({ provirus_2ltr: '2-LTR provirus', provirus_1ltr: '1-LTR provirus', internal_only: 'internal fragment', ltr_bearing_remnant: 'LTR remnant', solo_ltr: 'solo-LTR', ltr_fragment: 'LTR fragment' }[x.rm424_struct] || x.rm424_struct)
      : '';
    const isShortHervFrag = isHerv && (x.rs === 'internal_fragment' || x.rs === 'ltr_fragment' || (x.rs === 'provirus' && locBp > 50 && locBp < 5000 && !x.ltr));
    const maxExpHaps = x.c === 'chrX' ? 561 : (x.c === 'chrY' ? 190 : 754);
    const lowCallNote = (x.nh > 0 && x.nh < Math.round(0.75 * maxExpHaps))
      ? (x.sd ? ` · ${x.nh}/${maxExpHaps} (${fmtRatioPct(x.nh, maxExpHaps)}) callable (${x.sd[0]}% segdup)` : ` · ${x.nh}/${maxExpHaps} (${fmtRatioPct(x.nh, maxExpHaps)}) callable`)
      : '';
    if (isActiveL1 || isDualTruncL1) {
      const s1 = getL1OrfStat(l1, x, 'orf1', l1OrfsIdx);
      const s2 = getL1OrfStat(l1, x, 'orf2', l1OrfsIdx);
      const fmtHowL1 = (ev, st) => (ev?.oProf?.isMixedFull && ev.oProf.nFull > 0 && (ev.nh || st.nh))
        ? `${ev.oProf.nFull}/${ev.nh || st.nh} (${fmtRatioPct(ev.oProf.nFull, ev.nh || st.nh)})`
        : `${st.text}${st.nh ? ` (${fmtRatioPct(st.cnt, st.nh)})` : ''}`;
      const l1Lead = isActiveL1 ? 'Dual-intact active L1' : formatEffectiveL1Tier(l1, l1E1, l1E2);
      how = `${l1Lead} · ORF1 ${fmtHowL1(l1E1, s1)} · ORF2 ${fmtHowL1(l1E2, s2)}` + (pDelta ? ` · ${pDelta}` : '');
    } else if (hp2 && (hp2[3] > 0 || hp2[4] > 0 || hp2[5] > 0) && isHerv && x.rs === 'provirus') {
      const svBits = [];
      if (hp2[3] > 0) svBits.push(`${hp2[3]} (${fmtRatioPct(hp2[3], hp2[0])}) solo-LTR/large del`);
      if (hp2[4] > 0) svBits.push(`${hp2[4]} (${fmtRatioPct(hp2[4], hp2[0])}) internal del`);
      if (hp2[5] > 0) svBits.push(`${hp2[5]} (${fmtRatioPct(hp2[5], hp2[0])}) ins`);
      how = `Full-span HPRC Rel. 2 (${hp2[0]} haps): ${svBits.join(', ')} · ${hp2[6]} common SNV${hp2[6] === 1 ? '' : 's'}` + (lowCallNote || '');
    } else if (!x.nh && x.rs !== 'empty_site' && x.rs !== 'ABSENT') {
      if (hasPolySv) {
        const [ac, an, minDl, maxDl] = x.polyltr_sv;
        const dl = minDl === maxDl ? `${minDl > 0 ? '+' : ''}${minDl} bp` : `${minDl > 0 ? '+' : ''}${minDl}..${maxDl > 0 ? '+' : ''}${maxDl} bp`;
        how = `HPRC Rel. 2 wave VCF: ${ac}/${an} (${((ac / an) * 100).toFixed(1)}%) carry ${dl} SV`;
      } else {
        const isSoloLoc = x.rs === 'solo_ltr' || x.rm424_struct === 'solo_ltr';
        if (hp2 && (hp2[3] > 0 || hp2[4] > 0 || hp2[5] > 0)) {
          const svBits = [];
          if (hp2[3] > 0) svBits.push(`${hp2[3]} (${fmtRatioPct(hp2[3], hp2[0])}) ${isSoloLoc ? 'large del' : 'solo-LTR/large del'}`);
          if (hp2[4] > 0) svBits.push(`${hp2[4]} (${fmtRatioPct(hp2[4], hp2[0])}) internal del`);
          if (hp2[5] > 0) svBits.push(`${hp2[5]} (${fmtRatioPct(hp2[5], hp2[0])}) ins`);
          how = `HPRC Rel. 2 (${hp2[0]} haps): ${svBits.join(', ')} · ${hp2[6]} common SNV${hp2[6] === 1 ? '' : 's'}${x.sd ? ' · ' + x.sd[0] + '% segdup' : ''}`;
        } else {
          how = hp2
            ? `HPRC Rel. 2 (${hp2[0]} haps): ${hp2[6]} common SNV${hp2[6] === 1 ? '' : 's'}${x.sd ? ' · ' + x.sd[0] + '% segdup' : ''}`
            : `Present in GRCh38${locBp > 50 ? ' (' + fmtInt(locBp) + ' bp)' : ''} · not callable in unique-flank screen` + (x.sd ? ` (${x.sd[0]}% segdup)` : '');
        }
      }
    } else if (x.prv > 0 && x.sltr > 0) {
      how = `${x.prv} provirus vs. ${x.sltr} solo-LTR haplotypes` + (pDelta ? ` · ${pDelta}` : '') + lowCallNote;
    } else if (pf != null && pf < 98) {
      const insTag = (isNonrefLoc && x.ins_bp > 0) ? `+${x.ins_bp >= 1000 ? (x.ins_bp / 1000).toFixed(1) + ' kb' : x.ins_bp + ' bp'} ` : '';
      const pfLbl = fmtPctSmart(pf);
      how = `Non-ref ${insTag}insertion present in ${pfLbl}% of haplotypes` + (pDelta ? ` · ${pDelta}` : '') + lowCallNote;
      if (!isNonrefLoc) how = `Insertion present in ${pfLbl}% of haplotypes` + (pDelta ? ` · ${pDelta}` : '') + lowCallNote;
    } else if (tr) {
      how = `${cleanClassLabel(tr.cat)} · ${fmtPctSmart((exactTraitAf(tr) ?? 0) * 100)}% global` + (pDelta ? ` · ${pDelta}` : '') + lowCallNote;
    } else if (hasPolySv) {
      const [ac, an, minDl, maxDl] = x.polyltr_sv;
      const dl = minDl === maxDl ? `${minDl > 0 ? '+' : ''}${minDl} bp` : `${minDl > 0 ? '+' : ''}${minDl}..${maxDl > 0 ? '+' : ''}${maxDl} bp`;
      how = `HPRC Rel. 2 wave VCF: ${ac}/${an} (${((ac / an) * 100).toFixed(1)}%) carry ${dl} SV · ${x.np}/${x.nh} (${x.nh ? ((x.np / x.nh) * 100).toFixed(1) : '0.0'}%) flanks present`;
    } else if (hasHp2Sv) {
      const isSoloLoc = x.rs === 'solo_ltr' || x.rm424_struct === 'solo_ltr';
      const svBits = [];
      if (hp2[3] > 0) svBits.push(`${hp2[3]} (${fmtRatioPct(hp2[3], hp2[0])}) ${isSoloLoc ? 'large del' : 'solo-LTR/large del'}`);
      if (hp2[4] > 0) svBits.push(`${hp2[4]} (${fmtRatioPct(hp2[4], hp2[0])}) internal del`);
      if (hp2[5] > 0) svBits.push(`${hp2[5]} (${fmtRatioPct(hp2[5], hp2[0])}) ins`);
      how = `Full-span HPRC Rel. 2 (${hp2[0]} haps): ${svBits.join(', ')} · ${hp2[6]} common SNV${hp2[6] === 1 ? '' : 's'}` + (lowCallNote || '');
    } else {
      const fixedKind = isNonrefLoc
        ? 'non-ref insertion'
        : (x.ltr ? x.ltr + ' provirus' : (isShortHervFrag ? 'fragment' : 'locus'));
      how = `Fixed ${fixedKind}${pf != null ? ' · ' + fmtPctSmart(pf) + '%' : ''}` + (hp2 ? ` · ${hp2[6]} SNV${hp2[6] === 1 ? '' : 's'} (${hp2[0]} HPRC R2 haps)` : (x.nf ? ` · ${x.nf} Pfam domain hit${x.nf > 1 ? 's' : ''}` : '')) + lowCallNote;
    }

    const untagged = tr ? tr.ttier === 'UNTAGGED' : (l1 && l1.r2 != null ? l1.r2 < 0.5 : (x.sl ? (x.sl.r2 == null || x.sl.r2 < 0.5) : false));
    const hasGwas = Boolean(x.gw || x.qtl || x.gwas || gList.length);
    const r2Val = tr?.r2 ?? l1?.r2 ?? x.sl?.r2 ?? null;
    const ccre = x.ccre || '';
    const tfbs = x.tfbs || '';
    const ntf = effTfCount(x.ntf, tfbs);
    const rna = x.rna || '';
    let fallbackNote = untagged ? 'Long-read only' : (r2Val != null ? `Tag SNP r²=${r2Val.toFixed(2)}` : 'Fixed reference');
    if (tr && tr.tgw) fallbackNote = `GWAS: ${trimText(tr.tgw, 42)}`;
    else if (gList[0]) fallbackNote = `${cleanClassLabel(gList[0].type)}: ${trimText(gList[0].target, 40)}`;
    else if (tr && tr.tqtl) fallbackNote = `eQTL/sQTL: ${trimText(tr.tqtl, 40)}`;
    else if (rna) fallbackNote = `Overlaps ${trimText(rna, 40)}`;
    else if (x.sl && x.sl.mc5 != null) fallbackNote = `Flanking 5mC Δ ${x.sl.mc5}`;
    const note = regContextText(ccre, tfbs, ntf, fallbackNote);

    const rawLocName = x.disp || (/^CURATED_/i.test(x.id) ? x.id.replace(/^CURATED_/i, '') : (/^(POLYLTR|LINE1)_([^_]+)_chr/i.test(x.id) ? `${x.id.match(/^(POLYLTR|LINE1)_([^_]+)_chr/i)[2]} ${x.rm424_band || band || x.c}` : x.id));
    const cleanLocName = cleanSubLabel(rawLocName);
    const cleanSub = cleanSubLabel(x.rm424_sub || x.sub);
    unified.push({
      uid: `loc:${x.id}`, cat, band: x.rm424_band || band,
      name: cleanLocName, subId: `${cleanSub}${cleanLocName !== x.id ? ' · ' + x.id : ''}${x.gn ? ' · near ' + x.gn : ''}`,
      chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
      refGenome: isNonrefLoc ? 'Absent from GRCh38' : 'GRCh38',
      chm13: '', uniprot: isL1 && isActiveL1 ? 'Q9UN81 LORF1_HUMAN; O00370 LORF2_HUMAN' : '', ensg: '', tx: '',
      origin: 'HPRC Release 2+3 long-read retroelement pangenome',
      typeLabel: cleanClassLabel(x.cls), typeSub: isActiveL1 ? `${cleanSub} · Dual-intact RC` : (isDualTruncL1 ? `${cleanSub} · ${l1E1?.isFull ? 'Dual-ORF (trunc. ORF2p)' : (l1E2?.isFull ? 'Dual-ORF (partial ORF1p)' : 'Dual-ORF (partial)')}` : (x.ltr ? `${cleanSub} · ${x.ltr} (${(locBp / 1000).toFixed(1)} kb)` : (rmStructLbl ? `${cleanSub} · ${rmStructLbl}` : (isShortHervFrag ? `${cleanSub} · fragment (${fmtInt(locBp)} bp)` : (x.rs === 'solo_ltr' ? `${cleanSub} · solo-LTR` : cleanSub))))), hml2Type: '', accOrf: '',
      varTier, varLabel, how, note,
      ccre, tfbs, ntf, hasCcre: Boolean(ccre), hasTfbs: ntf > 0,
      teExonInfo: rna, hasTeExon: Boolean(rna), polyTeInfo: '', hasPolyTe: Boolean(rna && isPoly),
      routesStr: '',
      globalFreq: exactTraitAf(tr) ?? l1?.af ?? x.sl?.af ?? pfFrac,
      afr: tr?.afr ?? l1?.afr ?? x.sl?.afr ?? null, amr: tr?.amr ?? l1?.amr ?? x.sl?.amr ?? null,
      eas: tr?.eas ?? l1?.eas ?? x.sl?.eas ?? null, eur: tr?.eur ?? l1?.eur ?? x.sl?.eur ?? null, sas: tr?.sas ?? l1?.sas ?? x.sl?.sas ?? null,
      tagSnp: tr?.tag || gList[0]?.rsid || '', tagR2: r2Val, hasCnv: false, isArray: false, cnv: null,
      untagged, hasGwas, isQuiet: false, isActiveL1,
      search: null,
      raw: x, trait: tr, l1, kind: 'locus',
    });
  }, yc, 128);

  // 7. Polymorphic Non-Coding Solo-LTRs are now folded directly into hml2_322.json and te_loci.json.gz (as `x.sl`) to prevent duplicate catalog rows.

  // 8. Epigenome, Methylation, Chromatin & Long-Read RNA (76)
  const cleanSeedDisplay = (rawId, sub, chrom, pos) => {
    const id0 = String(rawId || '');
    if (/^HML-2_/i.test(id0)) return 'HML-2 ' + formatHml2CanonicalShort(id0);
    if (/^CURATED_/i.test(id0)) return cleanSubLabel(id0.replace(/^CURATED_/i, ''));
    if (/^HML2_SCAN_/i.test(id0)) {
      const b = bandOf(chrom, pos);
      const subClean = cleanSubLabel(sub || 'LTR5_Hs');
      const posTxt = b || (pos ? `${chrom} (${(pos / 1e6).toFixed(2)} Mb)` : chrom);
      return posTxt ? `HML-2 ${subClean} · ${posTxt}` : `HML-2 ${subClean}`;
    }
    if (!/^(GEVE|DISCOV|POLYLTR|LINE1|KCON_NOVEL)_/i.test(id0)) return cleanSubLabel(id0);
    const b = bandOf(chrom, pos);
    const subClean = cleanSubLabel(sub || id0.replace(/^(GEVE|DISCOV|POLYLTR|LINE1|KCON_NOVEL)_/i, '').split('_chr')[0]).replace(/_/g, ' ');
    return b ? `${subClean} ${b}` : (pos ? `${subClean} ${chrom} (${(pos / 1e6).toFixed(2)} Mb)` : subClean);
  };
  await forEachChunked(epigenome, x => {
    const rawLid = x.tid.split('::')[0];
    const dispName = cleanSeedDisplay(rawLid, x.sub, x.c, x.pos);
    unified.push({
      uid: `epi:${x.mod}:${x.tid}`, cat: 'epigenome',
      name: dispName, subId: `${rawLid !== dispName ? rawLid + ' · ' : ''}${x.sub} · ${cleanClassLabel(x.mod)}`,
      chrom: x.c, start: x.pos, end: x.pos + 500, strand: '',
      refGenome: 'GRCh38', chm13: '', uniprot: '', ensg: '', tx: '',
      origin: `HPRC multi-omic epigenome screen · ${cleanClassLabel(x.mod)}`,
      typeLabel: cleanClassLabel(x.mod), typeSub: x.fam, hml2Type: '', accOrf: '',
      varTier: 'variable', varLabel: 'Regulatory variant',
      how: `AF ${fmtPctSmart((x.af ?? 0) * 100)}% · alters ${cleanClassLabel(x.mod)}${x.eff != null ? ` · effect ${x.eff}` : ` · FDR q = ${x.q}`}`,
      note: trimText(formatEpiNotesPlain(x.notes), 56),
      ccre: '', tfbs: '', ntf: 0, hasCcre: false, hasTfbs: false,
      teExonInfo: '', hasTeExon: false, polyTeInfo: '', hasPolyTe: false, routesStr: '',
      globalFreq: x.af, afr: null, amr: null, eas: null, eur: null, sas: null, tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: true, isQuiet: false, isActiveL1: false,
      search: null,
      raw: x, kind: 'epigenome',
    });
  }, yc, 128);

  // 9. All 15,052 Pfam-verified TE ORFs
  await forEachChunked(teorfs, x => {
    const rescued = x.n_res > 0;
    const pDelta = popDeltaText(x.afr, x.amr, x.eas, x.eur, x.sas, false);
    const oProf = getOrfLengthProfile(x);
    const isStubOrf = oProf.isFragment;
    const varTier = (rescued && !isStubOrf) ? 'nonref' : ((x.fst ?? 0) >= 0.15 ? 'divergent' : (x.poly ? 'variable' : 'conserved'));
    const isNonRefOrf = Boolean(x.s > 0 && (x.e || x.s) - x.s <= 5 && x.ref_aa === 0);
    const varLabel = isStubOrf
      ? (x.poly ? 'Polymorphic domain stub' : 'Domain stub (not intact)')
      : (rescued ? (isNonRefOrf ? 'Non-ref carrier ORF' : 'Rescued vs. GRCh38') : ((x.fst ?? 0) >= 0.15 ? 'Ancestry-divergent' : (x.poly ? 'Polymorphic ORF' : 'Conserved ORF')));
    const fl = formatOrfLabel(x, x.pt);
    const vNh = getOrfVerifiedNh(x);
    const vFreq = getOrfVerifiedFreq(x);
    const pctStr = vFreq != null ? `${fmtPctSmart(vFreq * 100)}%` : `${x.n_int} intact (rate withheld)`;
    const resHapW = x.n_res === 1 ? 'hap' : 'haps';
    const how = rescued
      ? (isStubOrf
        ? `${fl.title} ${x.ref_aa > 0 ? 'extended ' : ''}domain stub (not intact, 377-donor survey): ${x.n_res}/${vNh || '—'}${vNh ? ` (${fmtRatioPct(x.n_res, vNh)})` : ''} ${resHapW} (max ${x.max_aa || x.mod_aa} vs. ref ${x.ref_aa} aa)`
        : (isNonRefOrf
          ? `${fl.title} non-ref carrier ORF (377-donor survey): ${x.n_res}/${vNh || '—'}${vNh ? ` (${fmtRatioPct(x.n_res, vNh)})` : ''} scored ${resHapW} (${x.mod_aa || x.max_aa} aa; absent from GRCh38)`
          : `${fl.title} restoration call (377-donor survey): ${x.n_res}/${vNh || '—'}${vNh ? ` (${fmtRatioPct(x.n_res, vNh)})` : ''} scored ${resHapW} (max ${x.max_aa || x.mod_aa} vs. ref ${x.ref_aa} aa)`))
      : (x.env_cls ? `${x.env_cls} · ${x.mod_aa} aa · ${pctStr}`
        : (vFreq != null
          ? `${x.mod_aa} aa ${fl.title} Pfam ${isStubOrf ? 'stub' : 'ORF'} in ${fmtPctSmart(vFreq * 100)}% of haps`
          : `${x.mod_aa} aa ${fl.title} Pfam ORF (${x.n_int} intact; rate withheld)`) + (pDelta ? ` · ${pDelta}` : ''));
    const durableUid = x.uid || `teorf:${x.lid}:${x.ft}:${x.c || ''}:${x.s || 0}-${x.e || 0}:${x.st || '.'}`;
    const orfDisp = cleanSeedDisplay(x.lid, x.sub, x.c, x.s);
    unified.push({
      uid: durableUid, legacyUid: `teorf:${x.lid}:${x.ft}`, cat: 'teorf',
      name: orfDisp, subId: `${orfDisp !== x.lid ? x.lid + ' · ' : ''}${cleanSubLabel(x.sub)} · ${fl.title}`,
      chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
      refGenome: (rescued && !isStubOrf) ? (isNonRefOrf ? 'Absent from GRCh38' : 'Disrupted in GRCh38') : 'GRCh38',
      chm13: '', uniprot: '', ensg: '', tx: '',
      origin: 'HPRC Release 2+3 Pfam-verified TE ORF catalog',
      typeLabel: `${cleanClassLabel(x.cls)} ORF`, typeSub: fl.title, hml2Type: x.pt || '', accOrf: '',
      varTier, varLabel, how,
      note: x.gn ? `Near ${x.gn}` : (vNh != null ? `${x.n_int} / ${vNh} ≥100 aa Pfam ORF` : `${x.n_int} intact (rate withheld)`),
      ccre: '', tfbs: '', ntf: 0, hasCcre: false, hasTfbs: false,
      teExonInfo: '', hasTeExon: false, polyTeInfo: '', hasPolyTe: false, routesStr: '',
      globalFreq: vFreq, afr: x.afr, amr: x.amr, eas: x.eas, eur: x.eur, sas: x.sas, tagSnp: '', tagR2: null, hasCnv: false, isArray: false, cnv: null,
      untagged: false, hasGwas: false, isQuiet: false, isActiveL1: false,
      search: null,
      raw: x, kind: 'teorf',
    });
  }, yc, 256);

  const byUid = {};
  const legacyTeorfByUid = {};
  const hervByChr = {};

  const HML2_PROV_ET = new Set(['provirus', 'HML2_PROVIRUS', 'tandem_array', 'array_bucket']);
  const mapOrfKey = (ft, isL1Rec) => {
    if (ft === 'gag' || ft === 'capsid') return 'gag';
    if (ft === 'pro') return 'pro';
    if (ft === 'pol') return isL1Rec ? 'orf2p' : 'pol';
    if (ft === 'env') return 'env';
    if (ft === 'rec') return 'rec';
    if (ft === 'np9') return 'np9';
    if (ft === 'orf1p') return 'orf1p';
    if (ft === 'orf2p' || ft === 'orf2p_en') return 'orf2p';
    return '';
  };

  await forEachChunked(unified, r => {
    if (!r.band && r.chrom && r.start > 0) {
      r.band = bandOf(r.chrom, r.start);
    }
    if (r.kind === 'ncorf') r.divScore = (r.raw.gap || 0) / 100;
    else if (r.trait && r.trait.fst != null) r.divScore = r.trait.fst;
    else if (r.l1 && r.l1.fst != null) r.divScore = r.l1.fst;
    else if (r.raw && r.raw.fst != null) r.divScore = r.raw.fst;
    else if (r.cnv && r.cnv.mc > 0) r.divScore = Math.min(0.99, r.cnv.mc / Math.max(1, r.cnv.el || 584));
    else if (r.hasPolyTe) r.divScore = 0.5;
    else if (r.ntf > 0) r.divScore = Math.min(0.45, r.ntf / 500);
    else r.divScore = 0;

    // Classify coding / ORF intactness & provirus status for effortless filtering & sorting
    let codingTier = 'noncoding';
    let codingScore = -1;
    let partialScore = -1;
    let isProvirus = false;

    if (r.kind === 'hml2') {
      const x = r.raw;
      const rt = x.routes || x.routes_all_prv || x.frag_routes || null;
      const isProvEt = HML2_PROV_ET.has(x.et);
      if (rt || isProvEt) {
        isProvirus = true;
        if (rt && rt.n > 0) {
          const n = rt.n;
          const pG = (rt.gag || 0) / n;
          const pPr = (rt.gag_pro || 0) / n;
          const pPo = (rt.gag_pro_pol || 0) / n;
          const pE = x.pt === 'Type 1' ? (rt.t1_env || 0) / n : (rt.env || 0) / n;
          const pA = x.pt === 'Type 1' ? (rt.np9 || 0) / n : (x.pt === 'Type 2' ? (rt.rec || 0) / n : Math.max(rt.rec || 0, rt.np9 || 0) / n);
          const vals = [pG, pPr, pPo, pE, pA];
          const nOpen = vals.filter(v => v >= 0.01).length;
          const nFull = vals.filter(v => v >= 0.95).length;
          const hasPolyOrf = vals.some(v => v >= 0.01 && v < 0.95);
          codingScore = pG + pPr + pPo + pE + pA;
          if (nOpen === 0) {
            codingTier = 'disrupted';
            partialScore = 0;
          } else if (nFull >= 4 && !hasPolyOrf) {
            codingTier = 'full';
            partialScore = 10 + codingScore;
          } else {
            codingTier = 'partial';
            // Highest partialScore for polymorphic proviruses & multi-ORF partial intactness
            const polyBonus = vals.reduce((acc, v) => acc + (v >= 0.01 && v < 0.95 ? 1 - Math.abs(v - 0.5) : 0), 0);
            partialScore = 100 + nOpen * 4 + polyBonus * 10 + codingScore;
          }
        } else {
          const lorfs = orfsByLoc[x.id] || EMPTY_ARR;
          const bestByFt = {};
          lorfs.forEach(o => { bestByFt[o.ft] = Math.max(bestByFt[o.ft] || 0, o.freq || 0); });
          const vals = Object.values(bestByFt);
          codingScore = vals.reduce((a, b) => a + b, 0);
          if (!vals.length || codingScore < 0.01) {
            codingTier = 'disrupted';
            partialScore = 0;
          } else if (vals.length >= 3 && vals.every(v => v >= 0.95)) {
            codingTier = 'full';
            partialScore = 10 + codingScore;
          } else {
            codingTier = 'partial';
            const polyBonus = vals.reduce((acc, v) => acc + (v >= 0.01 && v < 0.95 ? 1 - Math.abs(v - 0.5) : 0), 0);
            partialScore = 90 + vals.length * 4 + polyBonus * 8 + codingScore;
          }
        }
      }
    } else if (r.kind === 'locus') {
      const x = r.raw;
      const lorfsAll = orfsByLoc[x.id] || EMPTY_ARR;
      const isSolo = x.rs === 'solo_ltr' && !lorfsAll.length;
      if (!isSolo) {
        isProvirus = true;
        const l1 = r.l1;
        if (l1) {
          const s1 = getL1OrfStat(l1, x, 'orf1', lorfsAll);
          const s2 = getL1OrfStat(l1, x, 'orf2', lorfsAll);
          const p1 = (s1.nh && s1.nh > 0) ? (s1.cnt / s1.nh) : 0;
          const p2 = (s2.nh && s2.nh > 0) ? (s2.cnt / s2.nh) : 0;
          codingScore = p1 + p2;
          if (p1 < 0.01 && p2 < 0.01) { codingTier = 'disrupted'; partialScore = 0; }
          else if (p1 >= 0.95 && p2 >= 0.95) { codingTier = 'full'; partialScore = 10 + codingScore; }
          else {
            codingTier = 'partial';
            const polyB = (p1 >= 0.01 && p1 < 0.95 ? 1 - Math.abs(p1 - 0.5) : 0) + (p2 >= 0.01 && p2 < 0.95 ? 1 - Math.abs(p2 - 0.5) : 0);
            partialScore = 80 + ((p1 >= 0.01) + (p2 >= 0.01)) * 4 + polyB * 8 + codingScore;
          }
        } else {
          const lorfs = orfsByLoc[x.id] || EMPTY_ARR;
          const bestFull = {};
          let hasShortFrag = false;
          let hasPartialOrf = false;
          lorfs.forEach(o => {
            const prof = getOrfLengthProfile(o);
            if (prof.isFragment) {
              if ((o.freq || 0) >= 0.01) hasShortFrag = true;
            } else if (prof.isPartial) {
              if ((o.freq || 0) >= 0.01) hasPartialOrf = true;
            } else {
              bestFull[o.ft] = Math.max(bestFull[o.ft] || 0, o.freq || 0);
            }
          });
          const vals = Object.values(bestFull);
          codingScore = vals.reduce((a, b) => a + b, 0);
          const expectedMin = x.cls === 'NonLTR_Retrotransposon_LINE1' ? 2 : 3;
          if (!vals.length || codingScore < 0.01) {
            if (hasPartialOrf) { codingTier = 'partial'; partialScore = 15; }
            else if (hasShortFrag) { codingTier = 'fragment'; partialScore = 1; }
            else { codingTier = 'disrupted'; partialScore = 0; }
          } else if (vals.length >= expectedMin && vals.every(v => v >= 0.95)) {
            codingTier = 'full';
            partialScore = 10 + codingScore;
          } else {
            codingTier = 'partial';
            const polyB = vals.reduce((acc, v) => acc + (v >= 0.01 && v < 0.95 ? 1 - Math.abs(v - 0.5) : 0), 0);
            partialScore = 75 + vals.length * 4 + polyB * 8 + codingScore;
          }
        }
      }
    } else if (r.kind === 'ncorf') {
      const p = Math.min(1, Math.max(0, Number(r.globalFreq ?? 1)));
      codingScore = p;
      if (p < 0.01) { codingTier = 'disrupted'; partialScore = 0; }
      else if (p >= 0.95) { codingTier = 'full'; partialScore = 8 + p; }
      else { codingTier = 'partial'; partialScore = 50 + (1 - Math.abs(p - 0.5)) * 10; }
    } else if (r.kind === 'teorf') {
      const p = Math.min(1, Math.max(0, Number(r.globalFreq ?? 0)));
      codingScore = p;
      if (p < 0.01) { codingTier = 'disrupted'; partialScore = 0; }
      else if (p >= 0.95) { codingTier = 'full'; partialScore = 8 + p; }
      else { codingTier = 'partial'; partialScore = 55 + (1 - Math.abs(p - 0.5)) * 10; }
    }

    r.codingTier = codingTier;
    r.codingScore = codingScore;
    r.partialScore = partialScore;
    r.isProvirus = isProvirus;

    // Classify HERV / TE structure tier (`internal` isolates HERVs with any internal region, excluding solo-LTRs)
    let structTier = 'non_te';
    if (r.kind === 'hml2') {
      const et = r.raw?.et || '';
      if (HML2_PROV_ET.has(et) || Boolean(r.raw?.routes || r.raw?.routes_all_prv || r.raw?.frag_routes)) structTier = 'internal';
      else if (et === 'empty_site') structTier = 'empty_site';
      else structTier = 'solo_ltr';
    } else if (r.kind === 'locus') {
      const cls = r.raw?.cls || '';
      const rs = r.raw?.rs || '';
      const isLtrElem = cls === 'HERV_Retroviridae' || cls === 'LTR_Retrotransposon_Metaviridae' || cls === 'Other_LTR_Retroelement';
      if (isLtrElem) {
        const hasOrfs = (orfsByLoc[r.raw.id] || EMPTY_ARR).length > 0;
        if (rs === 'provirus' || rs === 'internal_fragment' || rs === 'host_gene' || hasOrfs) structTier = 'internal';
        else if (rs === 'empty_site' || rs === 'ABSENT') structTier = 'empty_site';
        else structTier = 'solo_ltr';
      } else {
        structTier = 'non_ltr';
      }
    } else if (r.kind === 'sololtr') {
      structTier = 'solo_ltr';
    } else if (r.kind === 'mei') {
      structTier = r.raw?.cls === 'HERV' ? (r.raw?.src === 'NONREF' ? 'empty_site' : 'internal') : 'non_ltr';
    } else if (r.kind === 'teorf') {
      const cls = r.raw?.cls || '';
      structTier = (cls === 'HERV_Retroviridae' || cls === 'LTR_Retrotransposon_Metaviridae') ? 'internal' : 'non_ltr';
    }
    r.structTier = structTier;
    r.hasInternal = structTier === 'internal';

    // Attach precomputed HPRC Release 2 Fiber-seq FIRE chromatin & PacBio 5mC data
    const fObj = fireMap[r.uid] || null;
    r.fire = fObj;
    r.hasFire = Boolean(fObj && ((fObj.nh || 0) > 0 || (fObj.h2 && fObj.h2[7] > 0)));
    r.hasHsca = Boolean(fObj && (fObj.hsca || 0) > 0);
    r.hasMc5 = Boolean((fObj && fObj.mc5) || (r.raw?.sl && r.raw.sl.mc5 != null));
    r.fireScore = fObj
      ? ((fObj.nh || 0) * 100 + (fObj.pa || 0) + (fObj.h2 ? fObj.h2[2] * 2 : 0) + (fObj.hsca || 0) * 40)
      : -1;

    // Track exact canonical full-length intact viral/TE ORFs (>=1% of haplotypes; excludes short gEVE domain fragments!)
    let intactOrfs = EMPTY_ORF_SET;
    if (r.kind === 'hml2') {
      const x = r.raw;
      const rt = x.routes || x.routes_all_prv || x.frag_routes || null;
      if (rt && rt.n > 0) {
        if ((rt.gag || 0) / rt.n >= 0.01) intactOrfs = addOrfKey(intactOrfs, 'gag');
        if ((rt.gag_pro || 0) / rt.n >= 0.01) intactOrfs = addOrfKey(intactOrfs, 'pro');
        if ((rt.gag_pro_pol || 0) / rt.n >= 0.01) intactOrfs = addOrfKey(intactOrfs, 'pol');
        if (((x.pt === 'Type 1' ? rt.t1_env : rt.env) || 0) / rt.n >= 0.01) intactOrfs = addOrfKey(intactOrfs, 'env');
        if ((rt.rec || 0) / rt.n >= 0.01) intactOrfs = addOrfKey(intactOrfs, 'rec');
        if ((rt.np9 || 0) / rt.n >= 0.01) intactOrfs = addOrfKey(intactOrfs, 'np9');
      } else {
        const lorfsH = orfsByLoc[x.id] || EMPTY_ARR;
        for (let oi = 0; oi < lorfsH.length; oi++) {
          const o = lorfsH[oi];
          if ((o.freq || 0) >= 0.01 && !getOrfLengthProfile(o).isFragment) intactOrfs = addOrfKey(intactOrfs, mapOrfKey(o.ft, false));
        }
      }
    } else if (r.kind === 'locus') {
      const x = r.raw;
      const isL1Rec = x.cls === 'NonLTR_Retrotransposon_LINE1';
      const lorfsL = orfsByLoc[x.id] || EMPTY_ARR;
      if (r.l1) {
        const s1 = getL1OrfStat(r.l1, x, 'orf1', lorfsL);
        const s2 = getL1OrfStat(r.l1, x, 'orf2', lorfsL);
        if (s1.nh && s1.nh > 0 && s1.cnt / s1.nh >= 0.01) intactOrfs = addOrfKey(intactOrfs, 'orf1p');
        if (s2.nh && s2.nh > 0 && s2.cnt / s2.nh >= 0.01) intactOrfs = addOrfKey(intactOrfs, 'orf2p');
      }
      for (let oi = 0; oi < lorfsL.length; oi++) {
        const o = lorfsL[oi];
        if ((o.freq || 0) >= 0.01 && !getOrfLengthProfile(o).isFragment) intactOrfs = addOrfKey(intactOrfs, mapOrfKey(o.ft, isL1Rec));
      }
    } else if (r.kind === 'teorf' && (r.raw?.freq || 0) >= 0.01 && !getOrfLengthProfile(r.raw).isFragment) {
      intactOrfs = addOrfKey(intactOrfs, mapOrfKey(r.raw.ft, r.raw.cls === 'NonLTR_Retrotransposon_LINE1'));
    }
    r.intactOrfs = intactOrfs;

    // Exact label of what ancestry percentages measure for sparklines & tooltips
    if (r.kind === 'mei') {
      r.freqWhat = r.raw.src === 'NONREF' ? `Non-ref ${r.raw.sub} insertion` : `GRCh38 ${r.raw.sub} allele retention`;
    } else if (r.kind === 'ncorf') {
      r.freqWhat = r.varTier === 'nonref' ? `Non-ref ${r.raw.aa} aa ORF allele` : `Intact ${r.raw.aa} aa ORF`;
    } else if ((r.kind === 'hml2' || r.kind === 'locus') && r.trait) {
      r.freqWhat = traitEventLabel(r.trait);
    } else if (r.kind === 'locus' && r.l1 && r.l1.afr != null) {
      r.freqWhat = r.l1.tier === 'FULL_DUAL_INTACT_RC' ? 'Dual-intact LINE-1 (ORF1p + ORF2p)' : `LINE-1 (${r.raw.sub}) presence`;
    } else if ((r.kind === 'hml2' || r.kind === 'locus') && r.raw?.sl && (r.raw.sl.afr != null || r.raw.sl.eur != null)) {
      r.freqWhat = `${r.raw.sub || 'LTR'} solo-LTR presence`;
    } else if (r.kind === 'hml2') {
      r.freqWhat = isUnlocalizedBucket(r.cnv, r.raw) ? PAN_UNLOC_MSG : (r.raw.et === 'empty_site' ? 'Non-ref HML-2 insertion presence' : 'HML-2 element presence');
    } else if (r.kind === 'sololtr') {
      r.freqWhat = `${r.raw.sub} solo-LTR presence`;
    } else if (r.kind === 'teorf') {
      r.freqWhat = `${formatOrfLabel(r.raw, r.raw.pt).title} ≥100 aa Pfam ORF (${r.raw.mod_aa} aa)`;
    } else {
      r.freqWhat = '';
    }

    byUid[r.uid] = r;
    if (r.kind === 'teorf' && r.legacyUid) {
      (legacyTeorfByUid[r.legacyUid] ||= []).push(r);
    }
    if (r.kind === 'ncorf' && r.raw?.id && !byUid[`orf:${r.raw.id}`]) {
      byUid[`orf:${r.raw.id}`] = r;
    }
    if (r.raw?.sl && (r.kind === 'locus' || r.kind === 'hml2')) {
      byUid[`sltr:${r.raw.id}`] = r;
      if (r.raw.sl.lid) byUid[`sltr:${r.raw.sl.lid}`] = r;
    }
    if (Array.isArray(r.raw?.leg)) {
      for (let li = 0; li < r.raw.leg.length; li++) {
        const oldId = r.raw.leg[li];
        byUid[`loc:${oldId}`] = r;
        if (r.kind === 'hml2') byUid[`hml2:${oldId}`] = r;
      }
    }
    if (r.cnv && r.cnv.max_cp > 1) {
      r.tandemMaxN = Math.max(r.tandemMaxN || 0, r.cnv.max_cp);
    }
    if ((r.kind === 'hml2' || (r.kind === 'locus' && r.raw?.cls === 'HERV_Retroviridae')) && r.chrom && r.start > 0) {
      (hervByChr[r.chrom] ||= []).push(r);
    }
  }, yc, 256);

  // 9. Attach 754-haplotype resolved tandem HERV arrays & add unmatched true/segdup arrays
  const TANDEM_ARRAY_CLASSES = new Set([
    'SINGLE_TO_TANDEM_POLYMORPHIC',
    'TRUE_DIRECT_TANDEM_POLYMORPHIC',
    'TRUE_DIRECT_TANDEM_FIXED',
    'SEGDUP_ARRAY_POLYMORPHIC',
    'SEGDUP_ARRAY_FIXED',
  ]);
  const TANDEM_CLS_LABEL = {
    SINGLE_TO_TANDEM_POLYMORPHIC: 'Single-to-tandem (poly)',
    TRUE_DIRECT_TANDEM_POLYMORPHIC: 'Direct tandem array (poly)',
    TRUE_DIRECT_TANDEM_FIXED: 'Direct tandem array (fixed)',
    SEGDUP_ARRAY_POLYMORPHIC: 'Segdup array (poly)',
    SEGDUP_ARRAY_FIXED: 'Segdup array (fixed)',
  };
  const isTandemCladeCompatible = (tClade, tSub, r) => {
    if (r.kind === 'hml2') return tClade === 'HML-2';
    const fam = String(r.raw?.fam || '').toUpperCase();
    const sub = String(r.raw?.sub || '').toUpperCase();
    const id = String(r.raw?.id || '').toUpperCase();
    const hay = `${fam} ${sub} ${id}`;
    const tc = String(tClade || '');
    const ts = String(tSub || '').replace(/-int$/i, '').toUpperCase();
    if (tc === 'HML-2') return /HML-?2\b|HERVK-INT|LTR5/.test(hay);
    if (/^HML-\d+$/.test(tc)) {
      const n = tc.split('-')[1];
      if (new RegExp(`HML-?${n}\\b`).test(hay)) return true;
      if (n === '1' && /HERVK14\b/.test(hay)) return true;
      if (n === '3' && /HERVK9\b/.test(hay)) return true;
      if (n === '4' && /HERVK13\b/.test(hay)) return true;
      if (n === '8' && /HERVK11\b/.test(hay)) return true;
      if (n === '9' && /HERVK14C\b/.test(hay)) return true;
      return false;
    }
    if (tc === 'HERV-H') return /HERV-?H|LTR7/.test(hay);
    if (tc === 'HERV-W') return /HERV-?W|HERV17|ERVW/.test(hay);
    if (tc === 'HERV-E') return /HERV-?E|HARLEQUIN|LTR2/.test(hay);
    if (tc === 'HERV-9') return /HERV-?9|LTR12/.test(hay);
    if (tc === 'HERV-I') return /HERV-?I/.test(hay);
    if (tc === 'HERV-R') return /HERV-?R\b|ERV3-1\b/.test(hay);
    if (tc === 'HERV-S71') return /HERV-?S71/.test(hay);
    if (tc === 'ERVL') return /ERVL|HERV-?L|MER68/.test(hay);
    if (tc === 'ERVL-MaLR') return /MALR|THE1|MLT1|MST/.test(hay);
    if (tc === 'PRIMA4') return /PRIMA4/.test(hay);
    if (tc === 'MER4/HERV-4') return /MER4|HERV-?4|LOR1/.test(hay);
    if (tc === 'MER41') return /MER41/.test(hay);
    if (tc === 'HUERS') return /HUERS/.test(hay);
    if (ts && ts.length >= 4 && hay.includes(ts)) return true;
    const tcNorm = tc.replace(/[^A-Z0-9]/gi, '').toUpperCase();
    return Boolean(tcNorm && tc !== 'ERV1-other' && tc !== 'ERVK-other' && fam.replace(/[^A-Z0-9]/gi, '') === tcNorm);
  };
  const tandemLoci = Array.isArray(tandemDoc?.loci) ? tandemDoc.loci : [];
  await forEachChunked(tandemLoci, t => {
    if (!TANDEM_ARRAY_CLASSES.has(t.classification)) return;
    const isPoly = t.classification.endsWith('_POLYMORPHIC');
    const isChm13Only = Boolean(t.ref_build && t.ref_build !== 'GRCh38');
    const cands = isChm13Only ? [] : (hervByChr[t.chrom] || []).filter(r =>
      !r.tandem &&
      Math.max(r.end || r.start, r.start) >= t.start && r.start <= t.end &&
      isTandemCladeCompatible(t.clade, t.subfamily, r)
    );
    cands.sort((a, b) => {
      if (t.clade === 'HML-2') {
        const aH = a.kind === 'hml2' ? 0 : 1;
        const bH = b.kind === 'hml2' ? 0 : 1;
        if (aH !== bH) return aH - bH;
      }
      const aOv = Math.min(a.end || a.start, t.end) - Math.max(a.start, t.start);
      const bOv = Math.min(b.end || b.start, t.end) - Math.max(b.start, t.start);
      return bOv - aOv;
    });
    const best = cands[0] || null;
    const clsLbl = TANDEM_CLS_LABEL[t.classification] || t.classification;
    if (best) {
      best.tandem = t;
      best.hasTandem = true;
      best.hasTandemPoly = isPoly;
      best.hasTandemDirectPoly = isPoly && (t.classification === 'SINGLE_TO_TANDEM_POLYMORPHIC' || t.classification === 'TRUE_DIRECT_TANDEM_POLYMORPHIC');
      best.hasCnv = true;
      best.isArray = true;
      best.tandemMaxN = Math.max(best.tandemMaxN || 0, t.max_n_units || 0);
      best.tandemAf = Math.max(best.tandemAf || 0, tandemAltFrac(t));
      const tTag = `${clsLbl}: n=${t.min_n_units}–${t.max_n_units} copies (GRCh38=${t.grch38_n})`;
      if (!/tandem|segdup/i.test(best.how || '')) best.how = `${tTag} · ${best.how}`;
      best.search = null;
    } else {
      const band = isChm13Only ? '' : bandOf(t.chrom, Math.round(((t.start || 0) + (t.end || 0)) / 2));
      const uid = `tandem:${t.locus_id}`;
      const altAf = tandemAltFrac(t);
      const altPct = (altAf * 100).toFixed(1);
      const verTag = t.raw_read_ver?.status === 'ont_r10_confirmed' ? ' · ONT R10 verified' : '';
      const chmCoord = isChm13Only ? `${t.chrom}:${t.start}-${t.end}` : '';
      const rec = {
        uid, cat: 'herv', band,
        name: `${t.clade || t.subfamily} ${band || (isChm13Only ? `${t.chrom} (CHM13)` : t.chrom)} tandem`,
        subId: `${t.locus_id} · ${t.subfamily || ''}`,
        chrom: t.chrom, start: t.start, end: t.end, strand: t.strand || '',
        refGenome: t.ref_build || 'GRCh38', chm13: chmCoord, uniprot: '', ensg: '', tx: '',
        origin: 'HPRC Release 2–3 754-haplotype tandem HERV array resolution (RM 4.2.4)',
        typeLabel: 'HERV / LTR tandem array',
        typeSub: `${t.clade || t.subfamily} · ${clsLbl}`,
        hml2Type: '', accOrf: '',
        varTier: isPoly ? 'variable' : 'conserved',
        varLabel: isPoly ? 'Tandem array (polymorphic)' : 'Tandem array (fixed)',
        how: `${t.min_n_units === t.max_n_units ? `n=${t.min_n_units}` : `n=${t.min_n_units}–${t.max_n_units}`} cop${t.max_n_units === 1 && t.min_n_units === 1 ? 'y' : 'ies'} (GRCh38=${t.grch38_n >= 0 ? t.grch38_n : 'unplaced'}, CHM13=${t.chm13_n >= 0 ? t.chm13_n : 'not resolved'}) across ${t.n_hprc_ok} haps · alt CN AF ${altPct}%${t.ref_tsd ? ' · TSD ' + t.ref_tsd : ''}${verTag}`,
        note: t.expr_rc3?.overlap_genes?.length ? `Overlaps ${t.expr_rc3.overlap_genes.slice(0, 2).join(', ')}` : (t.expr_rc3?.top_tum_grp ? `Top recount3 TPM: ${t.expr_rc3.max_tum_med_tpm?.toFixed(1)} (${t.expr_rc3.top_tum_grp})` : `Span ${fmtInt(Math.max(0, t.min_span_bp || 0))}–${fmtInt(Math.max(0, t.max_span_bp || 0))} bp`),
        ccre: '', tfbs: '', ntf: 0, hasCcre: false, hasTfbs: false,
        teExonInfo: '', hasTeExon: false, polyTeInfo: '', hasPolyTe: false, routesStr: '',
        globalFreq: altAf, afr: null, amr: null, eas: null, eur: null, sas: null,
        tagSnp: '', tagR2: null, hasCnv: true, isArray: true, cnv: null,
        hasTandem: true, hasTandemPoly: isPoly,
        hasTandemDirectPoly: isPoly && (t.classification === 'SINGLE_TO_TANDEM_POLYMORPHIC' || t.classification === 'TRUE_DIRECT_TANDEM_POLYMORPHIC'),
        tandemMaxN: t.max_n_units || 0, tandemAf: altAf, tandem: t,
        untagged: true, hasGwas: false, isQuiet: false, isActiveL1: false,
        structTier: 'internal', hasInternal: true, isProvirus: true,
        codingTier: (t.max_unit_orf_aa || 0) >= 100 ? 'fragment' : 'noncoding',
        codingScore: 0, partialScore: 0, divScore: altAf,
        search: null,
        raw: t, kind: 'tandem_herv',
      };
      unified.push(rec);
      byUid[uid] = rec;
    }
  }, yc, 64);

  // Preserve exact canonical ordering:
  // 1) DB.unified: stable sort by (varTier rank, divScore desc) preserving insertion order on ties.
  // 2) DB.defaultCatalog: cat !== 'teorf', stable sort by (varTier rank, divScore desc, name.localeCompare).
  const sortedUnified = await bucketSortByVarAsync(unified, (a, b) => (b.divScore || 0) - (a.divScore || 0), yc);
  const nonTeorf = [];
  await forEachChunked(sortedUnified, r => { if (r.cat !== 'teorf') nonTeorf.push(r); }, yc, 512);
  const defaultCatalog = await bucketSortByVarAsync(
    nonTeorf,
    (a, b) => ((b.divScore || 0) - (a.divScore || 0)) || a.name.localeCompare(b.name),
    yc
  );
  const facetTotals = await computeFacetCountsAsync(sortedUnified, yc);

  // Commit atomically so bootstrap clicks / reads never observe a partially built DB
  if (opts && opts.cytoIdx) {
    DB.cytobands = opts.cytoIdx.byChr;
    DB.cytoByName = opts.cytoIdx.byName;
  }
  if (opts && opts.fireMeta !== undefined) DB.fireMeta = opts.fireMeta || {};
  if (opts && opts.fireByUid !== undefined) DB.fireByUid = opts.fireByUid || {};
  DB.traitsByLocus = traitsByLoc;
  DB.orfsByLocus = orfsByLoc;
  DB.gwasByLocus = gwasByLoc;
  DB.gwasAll = gwas;
  DB.epiByLocus = epiByLoc;
  DB.l1ByLocus = l1ByLoc;
  DB.byUid = byUid;
  DB.legacyTeorfByUid = legacyTeorfByUid;
  DB.tandemLoci = tandemLoci;
  DB.unified = sortedUnified;
  DB.defaultCatalog = defaultCatalog;
  CATALOG_FACET_TOTALS = facetTotals;
}

function initPanTip() {
  const tipEl = document.getElementById('pan-tip');
  if (!tipEl || tipEl._bound) return;
  tipEl._bound = true;
  let activeTarget = null;
  let hideTimer = null;
  let lastX = 0, lastY = 0;

  const formatTipHtml = (raw) => {
    const str = String(raw || '').trim();
    if (!str) return '';
    // Split on explicit `||` line breaks, or neatly chunk long ` · ` SVG titles into title + structured lines
    let parts = str.includes('||') ? str.split('||') : str.split(/\s+·\s+/);
    parts = parts.map(s => s.trim()).filter(Boolean);
    if (!parts.length) return '';
    const title = parts[0];
    const rest = parts.slice(1);
    let html = `<div class="pt-title">${esc(title)}</div>`;
    rest.forEach(line => {
      const m = line.match(/^([^:]{2,26}):\s+(.+)$/);
      if (m) {
        html += `<div class="pt-line"><span class="pt-k">${esc(m[1])}:</span> ${esc(m[2])}</div>`;
      } else {
        html += `<div class="pt-line">${esc(line)}</div>`;
      }
    });
    return html;
  };

  const positionTip = (x, y) => {
    const pad = 12;
    const vw = window.innerWidth;
    const vh = window.innerHeight;
    const rect = tipEl.getBoundingClientRect();
    let left = x + 14;
    let top = y + 14;
    if (left + rect.width > vw - pad) left = Math.max(pad, x - rect.width - 12);
    if (top + rect.height > vh - pad) top = Math.max(pad, y - rect.height - 12);
    tipEl.style.left = `${Math.round(left)}px`;
    tipEl.style.top = `${Math.round(top)}px`;
  };

  const getTipForNode = (startNode) => {
    let el = startNode;
    while (el && el !== document.body && el !== document.documentElement) {
      if (el.getAttribute) {
        const dt = el.getAttribute('data-tip');
        if (dt) return { node: el, text: dt };
        const st = el.getAttribute('data-svg-tip');
        if (st) return { node: el, text: st };
        // Intercept SVG <title> children on hover so slow native browser tooltips never collide
        if (el.namespaceURI === 'http://www.w3.org/2000/svg') {
          const tChild = el.querySelector(':scope > title');
          if (tChild && tChild.textContent && tChild.textContent.trim()) {
            const txt = tChild.textContent.trim();
            el.setAttribute('data-svg-tip', txt);
            tChild.remove();
            return { node: el, text: txt };
          }
        }
      }
      el = el.parentNode;
    }
    return null;
  };

  const show = (node, text, x, y) => {
    clearTimeout(hideTimer);
    if (activeTarget !== node) {
      activeTarget = node;
      tipEl.innerHTML = formatTipHtml(text);
    }
    tipEl.classList.add('open');
    tipEl.setAttribute('aria-hidden', 'false');
    positionTip(x, y);
  };

  const hide = (immediate = false) => {
    clearTimeout(hideTimer);
    if (immediate) {
      activeTarget = null;
      tipEl.classList.remove('open');
      tipEl.setAttribute('aria-hidden', 'true');
    } else {
      hideTimer = setTimeout(() => {
        activeTarget = null;
        tipEl.classList.remove('open');
        tipEl.setAttribute('aria-hidden', 'true');
      }, 60);
    }
  };

  document.addEventListener('mouseover', e => {
    lastX = e.clientX; lastY = e.clientY;
    const hit = getTipForNode(e.target);
    if (hit) show(hit.node, hit.text, e.clientX, e.clientY);
    else if (activeTarget) hide(false);
  });
  document.addEventListener('mousemove', e => {
    if (!activeTarget) return;
    lastX = e.clientX; lastY = e.clientY;
    positionTip(e.clientX, e.clientY);
  });
  document.addEventListener('mouseout', e => {
    if (activeTarget && (!e.relatedTarget || !activeTarget.contains(e.relatedTarget))) {
      const next = e.relatedTarget ? getTipForNode(e.relatedTarget) : null;
      if (next) show(next.node, next.text, lastX, lastY);
      else hide(false);
    }
  });
  document.addEventListener('focusin', e => {
    const hit = getTipForNode(e.target);
    if (hit) {
      const r = hit.node.getBoundingClientRect();
      show(hit.node, hit.text, r.left + r.width / 2, r.bottom);
    }
  });
  document.addEventListener('focusout', () => hide(true));
  document.addEventListener('mousedown', () => hide(true));
  document.addEventListener('keydown', e => { if (e.key === 'Escape') hide(true); });
  window.addEventListener('scroll', () => hide(true), true);
}

let catalogReadyResolve = null;
window.panCatalogReady = new Promise(res => { catalogReadyResolve = res; });
let browseReadyResolve = null;
window.panBrowseReady = new Promise(res => { browseReadyResolve = res; });
window.isPanCatalogFull = () => fullCatalogLoaded;
window.isPanCatalogBootstrap = () => catalogBootstrapOnly;
let detailDataLoaded = false;
let detailDataPromise = null;
let exprFirstReadyResolve = null;
window.__panExprFirstReady = new Promise(res => { exprFirstReadyResolve = res; });
window.__panNotifyExprFirstReady = () => {
  if (exprFirstReadyResolve) { const r = exprFirstReadyResolve; exprFirstReadyResolve = null; r(); }
};
let pendingEarlyExprParams = null;
window.__panExprModuleReady = () => {
  if (pendingEarlyExprParams && typeof window.initExprTab === 'function') {
    const p = pendingEarlyExprParams;
    pendingEarlyExprParams = null;
    if (typeof window.setPendingExprParams === 'function') window.setPendingExprParams(p);
    Promise.resolve(window.initExprTab()).finally(() => window.__panNotifyExprFirstReady());
  }
};
window.isPanDetailReady = () => detailDataLoaded;
let _landingWasExpr = false;
let _bootstrapFetchPromise = null;

function setCatalogLoadNote(totalCatalog, nFire, isIndexing) {
  const loadNoteEl = document.getElementById('load-note');
  if (loadNoteEl) {
    loadNoteEl.innerHTML = `Pre-alpha research build (${esc(PAN_RELEASE_ID)}) &middot; <a href="data/manifest.json" target="_blank" rel="noopener">manifest.json</a> &middot; ${fmtInt(totalCatalog)} catalog records &middot; GRCh38 / T2T-CHM13 &middot; HPRC Rel. 2&ndash;3 (377 / 292 / 231 donors) &middot; Fiber-seq FIRE${nFire ? ' (' + fmtInt(nFire) + ' open)' : ''} &middot; HGSVC3${isIndexing ? ' &middot; <span style="color:var(--faint);">indexing full search&hellip;</span>' : ''}`;
  }
  const footRel = document.getElementById('pan-footer-rel');
  if (footRel) footRel.textContent = `build ${PAN_RELEASE_ID}`;
}

function applyBrowseBootstrap(boot) {
  if (!boot || !Array.isArray(boot.rows) || fullCatalogLoaded) return false;
  const rows = boot.rows.map(r => {
    const rec = { ...r, search: null };
    rec.intactOrfs = Array.isArray(r.intactOrfs) && r.intactOrfs.length ? new Set(r.intactOrfs) : EMPTY_ORF_SET;
    return rec;
  });
  const side = boot.side || {};
  DB.fireMeta = boot.fire_meta || {};
  DB.fireByUid = side.fire || {};
  DB.traitsByLocus = side.traits || {};
  DB.orfsByLocus = side.orfs || {};
  DB.epiByLocus = side.epi || {};
  DB.gwasByLocus = side.gwas || {};
  DB.l1ByLocus = side.l1 || {};
  const byUid = {};
  for (let i = 0; i < rows.length; i++) {
    const r = rows[i];
    byUid[r.uid] = r;
    if (r.kind === 'ncorf' && r.raw?.id && !byUid[`orf:${r.raw.id}`]) byUid[`orf:${r.raw.id}`] = r;
    if (r.raw?.sl && (r.kind === 'locus' || r.kind === 'hml2')) {
      byUid[`sltr:${r.raw.id}`] = r;
      if (r.raw.sl.lid) byUid[`sltr:${r.raw.sl.lid}`] = r;
    }
    if (Array.isArray(r.raw?.leg)) {
      for (let li = 0; li < r.raw.leg.length; li++) {
        byUid[`loc:${r.raw.leg[li]}`] = r;
        if (r.kind === 'hml2') byUid[`hml2:${r.raw.leg[li]}`] = r;
      }
    }
  }
  DB.byUid = byUid;
  DB.unified = rows;
  DB.defaultCatalog = rows;
  CATALOG_FACET_TOTALS = boot.facets || null;
  BOOTSTRAP_TOTAL_CATALOG = Number(boot.total_catalog) || rows.length;
  BOOTSTRAP_RENDERED_UIDS = rows.map(r => r.uid);
  catalogBootstrapOnly = true;

  setCatalogLoadNote(BOOTSTRAP_TOTAL_CATALOG, DB.fireMeta.loci_with_fire_peaks || 0, true);
  if (CATALOG_FACET_TOTALS) updateDynamicFacetCounts(rows, false, CATALOG_FACET_TOTALS);
  syncAllMasterCheckboxes();

  browseHits = rows;
  updateSortHeaders('browse');
  const bcEl = document.getElementById('browse-count');
  if (bcEl) bcEl.textContent = `${fmtInt(BOOTSTRAP_TOTAL_CATALOG)} catalog records`;
  updateExportScopeLabel(BOOTSTRAP_TOTAL_CATALOG, false);
  const totalPages = Math.max(1, Math.ceil(BOOTSTRAP_TOTAL_CATALOG / PAGE_SIZE));
  renderRecordRows('browse-tbody', rows);
  renderPager('browse-pager', 1, totalPages, BOOTSTRAP_TOTAL_CATALOG, p => { bPage = p; renderBrowse(); });
  lastAppliedHash = window.location.hash;
  if (browseReadyResolve) { const r = browseReadyResolve; browseReadyResolve = null; r(); }
  return true;
}

function ensureBrowseBootstrapIfEmpty() {
  if (fullCatalogLoaded || catalogBootstrapOnly || DB.unified.length) return Promise.resolve(false);
  if (_bootstrapFetchPromise) return _bootstrapFetchPromise;
  _bootstrapFetchPromise = fetchJsonMaybeGz('data/browse_bootstrap.json.gz?r=c84d9848', { immediate: true })
    .then(boot => {
      if (!fullCatalogLoaded && !DB.unified.length && getActiveTabId() === 'browse' && browseView === 'elements' && !activeLookupMode) {
        return applyBrowseBootstrap(boot);
      }
      return false;
    })
    .catch(() => false);
  return _bootstrapFetchPromise;
}

function ensureDetailData() {
  if (detailDataLoaded) return Promise.resolve();
  if (detailDataPromise) return detailDataPromise;
  detailDataPromise = Promise.all([
    fetchJsonMaybeGz('data/donors_377.json?r=c84d9848'),
    fetchJsonMaybeGz('data/fasta_catalog.json?r=c84d9848'),
    fetchJsonMaybeGz('data/hap_diversity.json.gz?r=c84d9848'),
    fetchJsonMaybeGz('data/hml2_gtex_burn2022.json.gz?r=c84d9848').catch(() => null),
    fetchJsonMaybeGz('data/hml2_depth_cnv.json?r=c84d9848').catch(() => ({})),
    fetchJsonMaybeGz('data/segdup_depth_cnv.json.gz?r=c84d9848').catch(() => ({ _meta: {}, loci: {} })),
    fetchJsonMaybeGz('data/te_cons_profiles.json.gz?r=c84d9848').catch(() => ({ cons: {}, loci: {} })),
  ]).then(([donors, fasta, hapDiv, hml2Gtex, hml2DepthCnv, segdupDepthCnv, consProfiles]) => {
    DB.donors = donors;
    DB.fasta = fasta;
    DB.hapDiv = hapDiv;
    DB.hml2Gtex = hml2Gtex;
    DB.hml2DepthCnv = hml2DepthCnv || {};
    DB.segdupDepthCnv = segdupDepthCnv || { _meta: {}, loci: {} };
    DB.consProfiles = consProfiles || { cons: {}, loci: {} };
    detailDataLoaded = true;
    populateCohortStratControls();
    renderDonorSummary();
    updateFastaPreview();
  }).catch(err => {
    detailDataPromise = null;
    console.error('Detail data load error:', err);
  });
  return detailDataPromise;
}
window.panDetailReady = () => ensureDetailData();

function showCatalogActionError(label, err) {
  const msg = `Cannot complete ${label}: full catalog failed to load (${err?.message || 'network error'}).`;
  const bc = document.getElementById('browse-count');
  if (bc && !activeLookupMode) bc.textContent = msg;
  const ln = document.getElementById('load-note');
  if (ln) ln.textContent = msg;
  const ls = document.getElementById('lookup-summary');
  if (ls && label === 'search') ls.innerHTML = `<span style="color:var(--warn);">${esc(msg)}</span>`;
  if (typeof showViewCopyNotice === 'function') showViewCopyNotice(msg);
  else console.error(msg);
}

function runWhenFullCatalogReady(action, label = 'export') {
  if (fullCatalogLoaded) return action();
  catalogYieldUrgent = true;
  const bc = document.getElementById('browse-count');
  if (bc && !activeLookupMode) bc.textContent = `Finishing full catalog index before ${label}…`;
  return ensureFullCatalog(false).then(ok => {
    if (!ok || !fullCatalogLoaded) {
      showCatalogActionError(label, fullCatalogError);
      return false;
    }
    return action();
  });
}

function ensureFullCatalog(isBackgroundExpr = false) {
  if (fullCatalogLoaded) return Promise.resolve(true);
  if (fullCatalogPromise) {
    if (!isBackgroundExpr) catalogYieldUrgent = true;
    return fullCatalogPromise;
  }
  fullCatalogError = null;
  if (!catalogReadyResolve) window.panCatalogReady = new Promise(res => { catalogReadyResolve = res; });
  if (!isBackgroundExpr) catalogYieldUrgent = true;
  const fOpts = { background: Boolean(isBackgroundExpr) };
  fullCatalogPromise = (async () => {
    try {
      const [cytobands, ncorfs, noncoding, loci, teorfs, traits, epigenome, gwas, hml2, line1, meis, mirnas, lncrnas, pseudos, fiberFire, tandemDoc] = await Promise.all([
        fetchJsonMaybeGz('data/cytobands_hg38.json?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/ncorfs.json.gz?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/noncoding_1992.json.gz?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/te_loci.json.gz?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/te_orfs_16013.json.gz?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/poly_traits.json.gz?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/epigenome_76.json?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/gwas_qtl_441.json?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/hml2_322.json?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/line1_catalog.json.gz?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/mei_alu_sva.json.gz?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/mirnas_1918.json.gz?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/lncrna_te_exons.json.gz?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/pseudogenes_te.json.gz?r=c84d9848', fOpts),
        fetchJsonMaybeGz('data/fiberseq_fire.json.gz?r=c84d9848', fOpts).catch(() => ({ _meta: {}, loci: {} })),
        fetchJsonMaybeGz('data/tandem_754hap_locus_summary.json.gz?r=c84d9848', fOpts).catch(() => ({ loci: [] })),
      ]);
      const cytoIdx = buildCytobandIndex(cytobands);
      const yc = makeYieldCtrl(() => (catalogYieldUrgent ? { budgetMs: 12, delayMs: 0 } : { budgetMs: 8, delayMs: 8 }));
      await buildUnifiedIndex(
        ncorfs, noncoding, loci, teorfs, traits, [], epigenome, gwas, hml2, line1,
        meis, mirnas, lncrnas, pseudos, tandemDoc,
        { yieldCtrl: yc, cytoIdx, fireMeta: fiberFire?._meta || {}, fireByUid: fiberFire?.loci || {} }
      );

      const wasBootstrap = catalogBootstrapOnly;
      const renderedUids = BOOTSTRAP_RENDERED_UIDS;
      catalogBootstrapOnly = false;
      fullCatalogLoaded = true;
      BOOTSTRAP_RENDERED_UIDS = null;

      setCatalogLoadNote(DB.defaultCatalog.length, DB.fireMeta.loci_with_fire_peaks || 0, false);
      populateFacetCounts(CATALOG_FACET_TOTALS);
      syncAllMasterCheckboxes();
      buildFeaturedPicks();
      if (compareMap.size > 0) {
        for (const u of [...compareMap.keys()]) {
          if (DB.byUid[u]) compareMap.set(u, DB.byUid[u]);
        }
      }
      if (catalogReadyResolve) { const r = catalogReadyResolve; catalogReadyResolve = null; r(); }
      if (browseReadyResolve) { const r = browseReadyResolve; browseReadyResolve = null; r(); }

      // Kick off the 7 deferred detail/tab files immediately after core catalog commits
      setTimeout(() => ensureDetailData(), 0);

      const pend = pendingAfterFullCatalog;
      pendingAfterFullCatalog = null;
      if (pend === 'url') {
        applyUrlState();
      } else if (pend === 'lookup') {
        runLookup();
      } else if (pend === 'browse') {
        if (browseView === 'subfam') renderSubfamSummary();
        else if (browseView === 'tf') renderTfSummary();
        else if (browseView === 'shards') { if (window.initShardsView) window.initShardsView(); }
        else renderBrowse();
      } else if (wasBootstrap && getActiveTabId() === 'browse' && browseView === 'elements' && !activeLookupMode) {
        browseHits = DB.defaultCatalog;
        const bcEl = document.getElementById('browse-count');
        if (bcEl) bcEl.textContent = `${fmtInt(browseHits.length)} catalog record${browseHits.length === 1 ? '' : 's'}`;
        updateExportScopeLabel(browseHits.length, false);
        const topSlice = browseHits.slice(0, PAGE_SIZE);
        const sameTop = Array.isArray(renderedUids) && renderedUids.length === topSlice.length && topSlice.every((r, i) => r.uid === renderedUids[i]);
        if (!sameTop) {
          const totalPages = Math.max(1, Math.ceil(browseHits.length / PAGE_SIZE));
          renderRecordRows('browse-tbody', topSlice);
          renderPager('browse-pager', 1, totalPages, browseHits.length, p => { bPage = p; renderBrowse(); });
        }
      } else if (_landingWasExpr && getActiveTabId() === 'expr') {
        // Preserve the already-booted #expr view; only hydrate cmp= / uid= deep links if present
        const curParams = new URLSearchParams((window.location.hash || '').split('?')[1] || '');
        const cmpParam = curParams.get('cmp') || '';
        if (cmpParam) {
          compareMap.clear();
          cmpParam.split(',').map(s => s.trim()).filter(Boolean).slice(0, 6).forEach(u => {
            const hit = DB.byUid[u] || (DB.legacyTeorfByUid[u]?.length === 1 ? DB.legacyTeorfByUid[u][0] : null);
            if (hit) compareMap.set(hit.uid, hit);
          });
          updateCompareBars();
        }
        const uidParam = curParams.get('uid') || '';
        if (uidParam) {
          const direct = DB.byUid[uidParam] || (
            /^(lnc|pg|ncg):ENSG\d+/.test(uidParam)
              ? (['lnc', 'pg', 'ncg'].map(p => DB.byUid[`${p}:${uidParam.slice(uidParam.indexOf(':') + 1)}`]).find(Boolean) || null)
              : null
          );
          const legacyHits = direct ? null : (DB.legacyTeorfByUid[uidParam] || null);
          if (direct) openRecordSheet(direct, false, { fromBack: true });
          else if (legacyHits && legacyHits.length === 1) openRecordSheet(legacyHits[0], false, { fromBack: true });
          else if (legacyHits && legacyHits.length > 1) openTeOrfDisambiguationSheet(uidParam, legacyHits);
          else openMissingRecordSheet(uidParam);
        }
        lastAppliedHash = window.location.hash;
      } else if (window.location.hash && window.location.hash.length > 1) {
        applyUrlState();
      } else {
        renderBrowse();
      }

      // If user is currently typing in search box, populate autosuggest now; otherwise wait for idle
      const sq = document.getElementById('single-q');
      if (sq && document.activeElement === sq && sq.value.trim().length >= 2) {
        updateSuggest();
      } else {
        const schedIdle = typeof requestIdleCallback === 'function'
          ? fn => requestIdleCallback(fn, { timeout: 3000 })
          : fn => setTimeout(fn, 1500);
        schedIdle(() => { if (!suggestIndexBuilt && fullCatalogLoaded) buildSuggestIndex(); });
      }
      return true;
    } catch (err) {
      fullCatalogError = err;
      fullCatalogPromise = null;
      const pend = pendingAfterFullCatalog;
      pendingAfterFullCatalog = null;
      if (catalogReadyResolve) { const r = catalogReadyResolve; catalogReadyResolve = null; r(); }
      if (browseReadyResolve) { const r = browseReadyResolve; browseReadyResolve = null; r(); }
      const ln = document.getElementById('load-note');
      if (ln) ln.textContent = `Could not load catalog: ${err.message}`;
      if (pend === 'browse') {
        const bc = document.getElementById('browse-count');
        if (bc) bc.textContent = `Could not load full catalog: ${err.message}`;
      } else if (pend === 'lookup') {
        const lr = document.getElementById('lookup-results');
        const ls = document.getElementById('lookup-summary');
        if (lr && ls) {
          lr.style.display = 'block';
          ls.innerHTML = `<span style="color:var(--warn);">Could not load full catalog for search: ${esc(err.message)}</span>`;
        }
      }
      return false;
    }
  })();
  return fullCatalogPromise;
}

async function init() {
  initPanTip();
  initDropzone();
  updateSortHeaders('featured');
  updateSortHeaders('lookup');
  updateSortHeaders('browse');
  updateSortHeaders('donors');

  const rawHash0 = (window.location.hash || '').replace(/^#/, '');
  const [rawTab0, queryPart0] = rawHash0.split('?');
  const isExprLanding = rawTab0 === 'expr' && Boolean(document.getElementById('tab-expr'));
  const isPlainBrowseLanding = !isExprLanding && (!rawTab0 || rawTab0 === 'browse') && !queryPart0;
  _landingWasExpr = isExprLanding;

  if (isExprLanding) {
    suppressHashSync = true;
    try { switchTab('expr', false, false); } finally { suppressHashSync = false; }
    pendingEarlyExprParams = new URLSearchParams(queryPart0 || '');
    if (typeof window.initExprTab === 'function') window.__panExprModuleReady();
    // Give the initial expression view full bandwidth & paint time before background catalog build
    await Promise.race([window.__panExprFirstReady, yieldMacro(8000)]);
    await new Promise(r => (typeof requestAnimationFrame === 'function' ? requestAnimationFrame(() => setTimeout(r, 250)) : setTimeout(r, 250)));
    ensureFullCatalog(true);
    return;
  }

  if (isPlainBrowseLanding) {
    try {
      const boot = await fetchJsonMaybeGz('data/browse_bootstrap.json.gz?r=c84d9848', { immediate: true });
      if (applyBrowseBootstrap(boot)) {
        // Yield a frame so Chrome paints the exact first 50 rows and facet totals before starting background load
        await new Promise(r => (typeof requestAnimationFrame === 'function' ? requestAnimationFrame(() => setTimeout(r, 0)) : setTimeout(r, 0)));
      }
    } catch (_e) {
      // Fallback transparently to full catalog load if bootstrap asset is unavailable
    }
  }

  ensureFullCatalog(false);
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

function toggleAncReadout(btn) {
  const exp = btn.getAttribute('aria-expanded') === 'true';
  btn.setAttribute('aria-expanded', exp ? 'false' : 'true');
}

function renderAncSpark(r) {
  const allPops = [['AFR', 'AF', r.afr], ['AMR', 'AM', r.amr], ['EAS', 'EA', r.eas], ['EUR', 'EU', r.eur], ['SAS', 'SA', r.sas]];
  const vals = allPops.filter(([, , v]) => v != null && !Number.isNaN(Number(v)));
  if (vals.length < 3) return '';
  const exact = vals.map(([k, , v]) => `${k} ${Math.round(Number(v) * 100)}%`).join(' · ');
  const fullLabel = r.freqWhat ? `${r.freqWhat}: ${exact}` : exact;
  const fstVal = r.trait?.fst ?? r.raw?.fst ?? null;
  const tipParts = [r.freqWhat || 'Population frequency by ancestry', exact];
  if (fstVal != null && Number(fstVal) > 0) tipParts.push(`Global Fst: ${Number(fstVal).toFixed(3)}`);
  const bars = vals.map(([, , v]) => `<span><i style="height:${Math.max(2, Math.round(Math.min(1, Math.max(0, Number(v))) * 12))}px"></i></span>`).join('');
  const lbls = vals.map(([k]) => `<span>${k[0]}</span>`).join('');
  return `<div>
    <button type="button" class="anc-mini-btn" aria-expanded="false" aria-label="${esc(fullLabel)}" data-tip="${esc(tipParts.join('||'))}" onclick="event.stopPropagation();toggleAncReadout(this)">
      <span class="anc-mini-bars" aria-hidden="true">${bars}</span>
      <span class="anc-mini-lbls" aria-hidden="true">${lbls}</span>
    </button>
    <div class="anc-mini-readout">${r.freqWhat ? `<strong>${esc(r.freqWhat)}:</strong> ` : ''}${esc(exact)}</div>
  </div>`;
}

function renderContextCellHtml(r) {
  const topBits = [];
  const tipLines = [];
  if (r.fire && (r.fire.nh > 0 || (r.fire.h2 && r.fire.h2[2] > 0))) {
    const fPct = r.fire.nh > 0 ? Math.round(r.fire.pa) : r.fire.h2[2].toFixed(0);
    topBits.push(`<span class="ccre-item"><span class="ccre-dot ccre-fire"></span>FIRE ${fPct}%</span>`);
    if (r.fire.nh > 0) {
      const hTot = DB.fireMeta?.total_haps || 78;
      tipLines.push(`HPRC Rel. 2 Fiber-seq FIRE: ${r.fire.pa.toFixed(1)}% pooled · ${r.fire.nh}/${hTot} haps (${r.fire.nd} donors)`);
      if (r.fire.hsca) tipLines.push(`Haplotype-selective (HSCA): ${r.fire.hsca} donors${r.fire.hd > 0 ? ` (max |Δ| ${r.fire.hd.toFixed(1)}%)` : ''}`);
    } else if (r.fire.h2) {
      tipLines.push(`HPRC HML-2 Fiber-seq: ${r.fire.h2[2].toFixed(1)}% pooled (${r.fire.h2[7].toFixed(0)}% haps ≥10% open, ${r.fire.h2[0]} donors)`);
    }
  }
  if (r.fire?.mc5) {
    tipLines.push(`PacBio 5mC flank shift: ${r.fire.mc5[0] > 0 ? '+' : ''}${r.fire.mc5[0].toFixed(2)}% CpG`);
  }
  if (r.ccre) {
    const maxCcre = topBits.length ? 2 : 2;
    parseCcreTokens(r.ccre).slice(0, maxCcre).forEach(tok => {
      topBits.push(`<span class="ccre-item"><span class="ccre-dot ${ccreDotClass(tok)}"></span>${esc(tok)}</span>`);
    });
    tipLines.push(`ENCODE cCRE: ${ccreHuman(r.ccre)}`);
  }
  if (r.ntf > 0) {
    tipLines.push(`Bound TFs (${r.ntf}): ${r.tfbs || 'ENCODE ChIP-seq'}`);
  }
  if ((r.kind === 'lncrna' || r.kind === 'pseudogene') && r.raw.te_nx > 0) {
    tipLines.push(`TE-exon overlap: ${r.raw.te_nx}/${r.raw.nx} exons (${r.raw.te_pct}%) · ${trimText(r.raw.te_sub || r.raw.te_cls || '', 60)}`);
  } else if (r.kind === 'mirna' && r.raw.te_pct > 0) {
    tipLines.push(`TE overlap: ${r.raw.te_pct}% · ${r.raw.te_sub || r.raw.te_cls || ''}`);
  } else if (r.teExonInfo) {
    tipLines.push(`Overlaps RNA: ${trimText(r.teExonInfo, 60)}`);
  }

  // Keep visible subline compact (max 2 short metrics) — full breakdown appears instantly on hover!
  const subBits = [];
  if (r.fire && r.fire.hsca > 0) {
    subBits.push(`HSCA (${r.fire.hsca})`);
  } else if (r.fire && r.fire.nh > 0) {
    subBits.push(`${r.fire.nh}/${DB.fireMeta?.total_haps || 78} haps`);
  }
  if (r.ntf > 0) {
    subBits.push(`${r.ntf} TF${r.ntf === 1 ? '' : 's'}`);
  }
  if ((r.kind === 'lncrna' || r.kind === 'pseudogene') && r.raw.te_nx > 0 && subBits.length < 2) {
    subBits.push(`${r.raw.te_pct}% TE exon`);
  } else if (r.kind === 'mirna' && r.raw.te_pct > 0 && subBits.length < 2) {
    subBits.push(`${r.raw.te_pct}% TE`);
  }

  const tipAttr = tipLines.length ? ` data-tip="${esc(['Regulatory & Chromatin Context', ...tipLines].join('||'))}"` : '';
  if (topBits.length || subBits.length) {
    const line1 = topBits.length ? `<div class="reg-inline">${topBits.join('')}</div>` : '';
    const line2 = subBits.length ? `<span class="sub">${esc(subBits.slice(0, 2).join(' · '))}</span>` : '';
    return `<div${tipAttr}>${line1}${line2}</div>`;
  }
  const shortNote = trimText(r.note, 34);
  const noteTip = r.note && r.note.length > 34 ? ` data-tip="${esc(`Context||${r.note}`)}"` : '';
  return `<span style="color:var(--muted);font-size:12.5px;"${noteTip}>${esc(shortNote)}</span>`;
}

function renderRecordRows(tbodyId, rows) {
  const tb = document.getElementById(tbodyId);
  if (!tb) return;
  tb.innerHTML = '';
  if (!rows.length) {
    tb.innerHTML = `<tr><td colspan="6" style="color:var(--faint);padding:24px 18px;">No matching elements found. Try clearing filters or searching a cytoband, HERV, Alu, SVA, miRNA, lncRNA, pseudogene, TF name, enhancer class, GWAS rsID, or hg38 BED region.</td></tr>`;
    return;
  }
  let shownRelatedDivider = false;
  const frag = document.createDocumentFragment();
  rows.forEach((r, idx) => {
    if (activeLookupMode && !browseSortCustomized && r.matchTier >= 2 && idx > 0 && !shownRelatedDivider && rows.some(x => (x.matchTier ?? 9) < 2)) {
      shownRelatedDivider = true;
      const divTr = document.createElement('tr');
      divTr.className = 'match-divider';
      divTr.innerHTML = `<td colspan="6">Related &amp; overlapping records</td>`;
      frag.appendChild(divTr);
    }
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    const posMain = r.band || r.chrom || '—';
    const isChm13Row = isChm13OnlyRec(r);
    const posSub = isChm13Row
      ? `T2T-CHM13 ${r.chrom}:${(r.start / 1e6).toFixed(2)} Mb`
      : (r.start ? `${r.chrom}:${(r.start / 1e6).toFixed(2)} Mb` : (r.chm13 ? `CHM13 ${r.chm13.split(':')[0]}` : (r.chrom || '')));
    const subTag = r.matchedQuery ? `Query: ${r.matchedQuery} · ${r.subId}` : r.subId;
    const reasonHtml = r.matchReason
      ? `<span class="match-tag ${r.matchTier >= 2 ? 'rel' : ''}">${esc(r.matchReason)}</span>`
      : '';
    const pinned = compareMap.has(r.uid);
    const recHref = `#browse?uid=${encodeURIComponent(r.uid)}`;

    // Build crisp rich hover tooltips for table cells so visible rows stay scannable & uncrowded
    const spanBp = (r.start > 0 && r.end > r.start) ? (r.end - r.start) : 0;
    const nameTip = [
      r.name,
      r.subId && r.subId !== r.name ? `ID: ${r.subId}` : '',
      r.raw?.alias ? `Aliases: ${r.raw.alias}` : '',
      r.origin ? `Source: ${r.origin}` : '',
      'Click row to open full detail sheet',
    ].filter(Boolean).join('||');
    const posTip = isChm13Row
      ? [`T2T-CHM13 ${r.chrom} (${r.kind === 'tandem_herv' && (r.raw?.grch38_n || 0) > 0 ? 'CHM13-anchored; GRCh38 coords not lifted over' : 'CHM13-only; absent from GRCh38'})`, `Coords: ${r.chrom}:${fmtInt(r.start)}–${fmtInt(r.end || r.start)} (${r.strand || '.'})`, spanBp ? `Span: ${fmtInt(spanBp)} bp` : ''].filter(Boolean).join('||')
      : (r.start > 0
        ? [`GRCh38 ${r.band || r.chrom}`, `Coords: ${r.chrom}:${fmtInt(r.start)}–${fmtInt(r.end || r.start)} (${r.strand || '.'})`, spanBp ? `Span: ${fmtInt(spanBp)} bp` : '', r.chm13 ? `T2T-CHM13: ${r.chm13}` : ''].filter(Boolean).join('||')
        : (r.chm13 ? `Not in GRCh38||T2T-CHM13: ${r.chm13}` : ''));
    const typeTip = [
      `${r.typeLabel}${r.typeSub ? ' · ' + r.typeSub : ''}`,
      r.routesStr ? `Routes: ${r.routesStr}` : '',
      r.uniprot ? `UniProt: ${r.uniprot}` : '',
    ].filter(Boolean).join('||');
    const howTipParts = [
      r.varLabel || 'Variation summary',
      r.how,
      (r.trait && isRestoredOrfTrait(r.trait))
        ? 'Broader 377-donor TE domain survey restoration call (ORF ≥ 1.15× ref and ≥ 30 aa longer than ref, or ≥ 100 aa when ref = 0 aa; distinct from canonical full-length ORF calls in the 292-donor series)'
        : '',
      r.tagSnp ? `Short-read tag: ${r.tagSnp}${r.tagR2 != null ? ' (r²=' + Number(r.tagR2).toFixed(2) + ')' : ''}` : (r.untagged ? 'Tagging: Long-read only (untagged in 1KGP)' : ''),
      r.hasCnv && r.cnv
        ? (r.isUnlocalized
          ? `${PAN_UNLOC_MSG} ${r.cnv.mc} haplotypes with multiple records (max ${r.cnv.max_cp}x)`
          : `Copy number: ${r.cnv.mc}/${r.cnv.el || r.cnv.kn} multi-copy (max ${r.cnv.max_cp}x)`)
        : '',
    ].filter(Boolean);

    if (pinned) tr.classList.add('row-selected');
    tr.innerHTML = `
      <td class="col-cmp" onclick="event.stopPropagation()">
        <label class="cmp-lbl"><input type="checkbox" ${pinned ? 'checked' : ''} aria-label="${pinned ? 'Remove ' + esc(r.name) + ' from comparison' : 'Compare ' + esc(r.name)}" onchange="togglePin('${esc(r.uid)}')" /><span class="cmp-txt">${pinned ? 'Selected' : 'Compare'}</span></label>
      </td>
      <td class="col-name" data-tip="${esc(nameTip)}"><a class="cell-link" href="${recHref}" onclick="event.preventDefault();event.stopPropagation();openRecordSheet(DB.byUid['${esc(r.uid)}'])">${esc(r.name)}</a><span class="sub mono">${esc(trimText(subTag, 34))}</span>${reasonHtml}</td>
      <td class="col-pos pos-cell"${posTip ? ` data-tip="${esc(posTip)}"` : ''}><span class="cell-primary mono">${esc(posMain)}</span>${posSub ? `<span class="sub mono">${esc(posSub)}</span>` : ''}</td>
      <td class="col-type"${r.routesStr || r.uniprot ? ` data-tip="${esc(typeTip)}"` : ''}><span class="cell-primary">${esc(r.typeLabel)}</span><span class="sub">${esc(trimText(r.typeSub, 26))}</span></td>
      <td class="col-var" data-tip="${esc(howTipParts.join('||'))}">${statusDot(r.varTier, r.varLabel)}<div class="var-how">${esc(trimText(r.how, 190))}</div>${renderAncSpark(r)}</td>
      <td class="col-reg">${renderContextCellHtml(r)}</td>
    `;
    tr.onclick = (ev) => { if (ev.target.closest('a, button, input, label.cmp-lbl')) return; openRecordSheet(DB.byUid[r.uid] || r); };
    frag.appendChild(tr);
  });
  tb.appendChild(frag);
}

// =====================================================================
// AUTOSUGGEST (GNOMAD-STYLE OMNI-SEARCH) + SIDE-BY-SIDE COMPARE
// =====================================================================
let suggestActiveIdx = -1;

let suggestIndexBuilt = false;
function buildSuggestIndex() {
  suggestIndexBuilt = true;
  if (!summaryViewsBuilt && DB.unified.length) buildSummaryViews();
  const items = [];
  DB.subfamSummary.slice(0, 120).forEach(s => {
    const keyExtra = s.sub === 'HERV-K (HML-2)' ? ' hml-2 hml2' : '';
    items.push({
      label: s.sub,
      meta: `TE Subfamily · ${fmtInt(s.total)} loci · ${s.cls}`,
      key: `${s.sub} ${s.cls}${keyExtra}`.toLowerCase(),
      action: 'subfam', val: s.sub, prio: 0, chromOrd: 0, startPos: 0,
    });
  });
  DB.unified.forEach(r => {
    const cOrd = chromNum(r.chrom);
    const sPos = r.start || 0;
    if (r.kind === 'hml2') {
      const isCanon = Boolean(r.raw?.loc);
      const posMb = sPos > 0 ? `${r.chrom}:${(sPos / 1e6).toFixed(2)} Mb` : (r.chrom || '');
      items.push({
        label: r.name,
        meta: `${isCanon ? (r.hml2Type || 'HML-2 provirus') : 'HML-2 solo-LTR / site'} · ${posMb}`,
        key: `${r.name} ${r.raw.id || ''} ${r.raw.loc || ''} ${r.raw.alias || ''} ${Array.isArray(r.raw.leg) ? r.raw.leg.join(' ') : ''} ${r.band || ''}`.toLowerCase(),
        action: 'uid', val: r.uid, prio: isCanon ? 1 : 2, chromOrd: cOrd, startPos: sPos,
      });
    } else if (r.kind === 'locus') {
      const sub = r.raw?.sub || r.raw?.fam || r.typeLabel;
      const posMb = sPos > 0 ? ` (${(sPos / 1e6).toFixed(2)} Mb)` : '';
      const locLbl = `${sub} · ${r.band || r.chrom}${posMb}`;
      const stTag = r.hasInternal
        ? 'Internal / provirus'
        : (r.structTier === 'solo_ltr' ? 'Solo-LTR' : (r.structTier === 'empty_site' ? 'Pre-integration' : (r.cat === 'line1' ? 'LINE-1' : 'TE locus')));
      const orfList = r.intactOrfs?.size ? [...r.intactOrfs].map(k => k.toUpperCase()).join('/') : '';
      const metaParts = [stTag, orfList, r.name].filter(Boolean);
      const stKey = r.hasInternal ? 'internal provirus has_internal' : (r.structTier === 'solo_ltr' ? 'solo-ltr sololtr' : '');
      items.push({
        label: locLbl,
        meta: metaParts.join(' · '),
        key: `${sub} ${r.raw?.fam || ''} ${r.name} ${Array.isArray(r.raw?.leg) ? r.raw.leg.join(' ') : ''} ${r.band || ''} ${r.chrom || ''} ${r.raw?.gn || ''} ${stKey}`.toLowerCase(),
        action: 'uid',
        val: r.uid,
        prio: r.hasInternal ? 1 : 2,
        chromOrd: cOrd,
        startPos: sPos,
      });
    } else if (r.kind === 'sololtr') {
      const sub = r.raw?.sub || 'Solo-LTR';
      const posMb = sPos > 0 ? ` (${(sPos / 1e6).toFixed(2)} Mb)` : '';
      items.push({
        label: `${sub} · ${r.band || r.chrom}${posMb}`,
        meta: `Polymorphic solo-LTR · ${r.name}`,
        key: `${sub} ${r.raw?.fam || ''} ${r.name} ${r.band || ''} ${r.chrom || ''} solo-ltr sololtr`.toLowerCase(),
        action: 'uid',
        val: r.uid,
        prio: 2,
        chromOrd: cOrd,
        startPos: sPos,
      });
    } else if (r.kind === 'mirna') {
      items.push({ label: r.name, meta: `miRNA · ${r.band || r.chrom}${r.raw.te_sub ? ' · ' + r.raw.te_sub.split(',')[0] : ''}`, key: `${r.name} ${r.name.replace(/^hsa-/, '')}`.toLowerCase(), action: 'uid', val: r.uid, prio: 3, chromOrd: cOrd, startPos: sPos });
    } else if (r.kind === 'lncrna' && !/^(ENSG|AC0|AC1|AL0|AL1|AL3|AL5|AP0)/.test(r.name)) {
      items.push({ label: r.name, meta: `lncRNA · ${r.raw.te_pct || 0}% TE exon · ${r.band || r.chrom}`, key: `${r.name} ${r.ensg}`.toLowerCase(), action: 'uid', val: r.uid, prio: 3, chromOrd: cOrd, startPos: sPos });
    } else if (r.kind === 'pseudogene' && (r.raw.tr || !/^(ENSG|AC0|AC1|AL0|AL1|AL3|AL5|AP0)/.test(r.name))) {
      items.push({ label: r.name, meta: `${r.typeLabel} · ${r.band || r.chrom}`, key: `${r.name} ${r.ensg}`.toLowerCase(), action: 'uid', val: r.uid, prio: 3, chromOrd: cOrd, startPos: sPos });
    } else if (r.kind === 'ncorf' && r.raw.cancer) {
      items.push({ label: r.name, meta: `${r.typeLabel} · ${r.raw.aa} aa · ${r.band || r.chrom}`, key: `${r.name} ${r.ensg || ''}`.toLowerCase(), action: 'uid', val: r.uid, prio: 3, chromOrd: cOrd, startPos: sPos });
    }
  });
  DB.tfSummary.slice(0, 150).forEach(t => {
    items.push({ label: t.tf, meta: `Bound TF · ${fmtInt(t.total)} dark elements`, key: t.tf.toLowerCase(), action: 'tf', val: t.tf, prio: 4, chromOrd: 99, startPos: 0 });
  });
  Object.keys(DB.cytoByName).forEach(b => {
    const cb = DB.cytoByName[b];
    items.push({ label: b, meta: `Cytoband · ${cb[0]}`, key: b, action: 'query', val: b, prio: 5, chromOrd: chromNum(cb[0]), startPos: cb[1] || 0 });
  });
  DB.suggestItems = items;
}

function sortSuggestItems(arr, q) {
  const ql = q.toLowerCase();
  return arr.sort((a, b) => {
    const aEx = a.label.toLowerCase() === ql ? 0 : 1;
    const bEx = b.label.toLowerCase() === ql ? 0 : 1;
    if (aEx !== bEx) return aEx - bEx;
    if (a.prio !== b.prio) return a.prio - b.prio;
    // Genomic chromosome order for HML-2 loci (prio 1 & 2) and cytobands (prio 5); alphabetical for genes & TFs
    if (a.prio === 1 || a.prio === 2 || a.prio === 5) {
      if (a.chromOrd !== b.chromOrd) return a.chromOrd - b.chromOrd;
      if (a.startPos !== b.startPos) return a.startPos - b.startPos;
    }
    return a.label.localeCompare(b.label);
  });
}

function updateSuggest() {
  if (catalogBootstrapOnly || !DB.unified.length) return;
  if (!suggestIndexBuilt) buildSuggestIndex();
  const inp = document.getElementById('single-q');
  const menu = document.getElementById('search-suggest');
  if (!inp || !menu) return;
  const q = inp.value.trim().toLowerCase();
  suggestActiveIdx = -1;
  if (q.length < 2 || /^chr[\dxym]+:\d/.test(q)) { menu.style.display = 'none'; return; }
  const toks = q.split(/\s+/).filter(Boolean);
  const singleTok = toks.length === 1;
  const prefix = [];
  const substr = [];
  const suggestTokMatches = (it, t) => {
    if (CYTO_TOKEN_RE.test(t)) {
      const bRe = new RegExp(`(?:^|[^a-z0-9])${escRegex(t)}(?=$|[^0-9a-z]|\\.[0-9])`, 'i');
      return bRe.test(it.key);
    }
    return it.key.includes(t);
  };
  for (let i = 0; i < DB.suggestItems.length; i++) {
    const it = DB.suggestItems[i];
    if (singleTok) {
      if (!suggestTokMatches(it, q)) continue;
      if (it.label.toLowerCase().startsWith(q) || it.key.startsWith(q)) prefix.push(it);
      else substr.push(it);
    } else if (toks.every(t => suggestTokMatches(it, t))) {
      if (it.label.toLowerCase().startsWith(toks[0]) || it.key.startsWith(toks[0])) prefix.push(it);
      else substr.push(it);
    }
  }
  sortSuggestItems(prefix, q);
  sortSuggestItems(substr, q);

  const allPicks = [];
  const seen = new Set();
  for (const it of prefix.concat(substr)) {
    const k = `${it.action}:${it.val}`;
    if (!seen.has(k)) { seen.add(k); allPicks.push(it); }
  }
  if (!allPicks.length) { menu.style.display = 'none'; return; }

  const MAX_SHOW = 120;
  const picks = allPicks.slice(0, MAX_SHOW);
  const hasGenomic = picks.some(p => p.prio === 1 || p.prio === 2 || p.prio === 5);
  const orderNote = hasGenomic ? 'chromosome order' : 'alphabetical';
  const headHtml = `<div class="suggest-head"><span>Showing ${picks.length} of ${allPicks.length.toLocaleString()} matches (${orderNote})</span><span>Scroll or press Enter for all</span></div>`;
  menu.innerHTML = headHtml + picks.map((it, idx) =>
    `<button type="button" class="suggest-item" data-sidx="${idx}" onmousedown="event.preventDefault();pickSuggest(${idx})"><span class="mono"><strong>${esc(it.label)}</strong></span><span class="suggest-meta">${esc(it.meta)}</span></button>`
  ).join('');
  menu._picks = picks;
  menu.scrollTop = 0;
  menu.style.display = 'block';
}

function handleSearchKeydown(event) {
  const menu = document.getElementById('search-suggest');
  const isOpen = menu && menu.style.display === 'block' && menu._picks && menu._picks.length;
  if (event.key === 'ArrowDown' && isOpen) {
    event.preventDefault();
    suggestActiveIdx = Math.min(menu._picks.length - 1, suggestActiveIdx + 1);
    highlightSuggestItem();
  } else if (event.key === 'ArrowUp' && isOpen) {
    event.preventDefault();
    suggestActiveIdx = Math.max(-1, suggestActiveIdx - 1);
    highlightSuggestItem();
  } else if (event.key === 'Escape') {
    hideSuggest();
  } else if (event.key === 'Enter') {
    if (isOpen && suggestActiveIdx >= 0) {
      event.preventDefault();
      pickSuggest(suggestActiveIdx);
    } else {
      hideSuggest();
      runHeaderSearch();
    }
  }
}

function highlightSuggestItem() {
  const menu = document.getElementById('search-suggest');
  if (!menu) return;
  menu.querySelectorAll('.suggest-item').forEach(btn => {
    const active = Number(btn.dataset.sidx) === suggestActiveIdx;
    btn.classList.toggle('active', active);
    if (active) btn.scrollIntoView({ block: 'nearest' });
  });
}

function hideSuggest() {
  const menu = document.getElementById('search-suggest');
  suggestActiveIdx = -1;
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
  syncUrlState(false);
  if (activeLookupMode) renderLookupPage();
  else if (browseView === 'elements') renderBrowse();
}

function clearCompare() {
  compareMap.clear();
  updateCompareBars();
  syncUrlState(false);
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

function openCompareSheet(navOpts = null) {
  const arr = [...compareMap.values()];
  if (!arr.length) return;
  const sheetEl = document.getElementById('sheet');
  if (sheetEl?.classList.contains('open') && currentSheetEntry && currentSheetEntry.mode !== 'compare' && !navOpts?.fromBack && !navOpts?.resetHistory) {
    sheetHistory.push(currentSheetEntry);
    if (sheetHistory.length > 25) sheetHistory.shift();
  }
  currentSheetEntry = { mode: 'compare', title: 'Comparison' };
  currentSheetUid = '';
  setPanSheetRecordActionsVisible(false, true);
  const f = v => v != null && !Number.isNaN(Number(v)) ? `${(Number(v) * 100).toFixed(1)}%` : '—';
  const fields = [
    ['Position', r => `${r.band || ''} ${r.chrom}:${r.start ? r.start.toLocaleString() : '—'}`],
    ['Type', r => `${r.typeLabel} · ${r.typeSub}`],
    ['Variability', r => r.varLabel],
    ['Global AF', r => r.isUnlocalized ? PAN_UNLOC_MSG : f(r.globalFreq)],
    ['AFR', r => r.isUnlocalized ? '—' : f(r.afr)],
    ['AMR', r => r.isUnlocalized ? '—' : f(r.amr)],
    ['EAS', r => r.isUnlocalized ? '—' : f(r.eas)],
    ['EUR', r => r.isUnlocalized ? '—' : f(r.eur)],
    ['SAS', r => r.isUnlocalized ? '—' : f(r.sas)],
    ['ENCODE cCRE', r => r.ccre ? parseCcreTokens(r.ccre).join(', ') : '—'],
    ['Bound TFs', r => r.ntf ? `${r.ntf} (${r.tfbs.split(',').slice(0, 3).join(', ')})` : '—'],
    ['TE-Exon / RNA', r => r.teExonInfo || r.polyTeInfo || '—'],
    ['CNV / Array', r => r.cnv
      ? (r.isUnlocalized
        ? `${r.cnv.grp_obs ?? r.raw?.np ?? 0} observed haps · ${r.cnv.mc} multi-record · max ${r.cnv.max_cp}x`
        : `${r.cnv.mc}/${r.cnv.el || r.cnv.kn} multi-copy · max ${r.cnv.max_cp}x`)
      : '—'],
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
  if (!ex) return;
  if (!document.getElementById('tab-browse').classList.contains('active')) switchTab('browse');
  if (browseView !== 'elements') setBrowseView('elements', false);
  if (ex.mode === 'tandem_filter') {
    toggleBatchDrawer(false);
    activeLookupMode = false;
    document.getElementById('single-q').value = '';
    document.getElementById('lookup-results').style.display = 'none';
    resetBrowseFilters(false);
    document.getElementById('facet-grp-reg')?.setAttribute('open', '');
    document.querySelectorAll('.b-feat-box').forEach(cb => { cb.checked = cb.value === 'tandem_direct_poly'; });
    syncAllMasterCheckboxes();
    applySortPreset('tandem_max:-1');
    return;
  }
  setLookupMode(ex.mode);
  if (ex.mode === 'batch') document.getElementById('batch-q').value = ex.text;
  else document.getElementById('single-q').value = ex.text;
  runLookup();
}

function normalizeQuery(raw) {
  return raw.trim().replace(/\b(ENSG\d{11})\.\d+\b/gi, '$1');
}

const CYTO_TOKEN_RE = /^(\d{1,2}|[xy])[pq]\d+(?:\.\d+)?$/i;
function escRegex(s) { return s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&'); }

function buildRecordSearchText(r) {
  const x = r.raw || {};
  const band = r.band || '';
  const ccre = r.ccre || '';
  const tfbs = r.tfbs || '';
  let base = '';
  if (r.kind === 'hml2') {
    const gList = DB.gwasByLocus?.[x.id] || [];
    const rsids = gList.length ? gList.map(g => g.rsid).filter(Boolean).join(' ') : '';
    const gwasTargets = gList.length ? gList.map(g => g.target).filter(Boolean).join(' ') : '';
    const ptSearch = x.pt === 'Type 1' ? 'type1 type 1 delta292 d292 np9 gag-pro-pol-env gag-pro-pol gag-pro frameshift' : (x.pt === 'Type 2' ? 'type2 type 2 rec canonical env gag-pro-pol gag-pro frameshift' : 'solo-ltr noncoding');
    const cnvSearch = r.hasCnv ? `cnv copy number multi-copy multicopy duplication ${r.isArray ? 'array tandem acrocentric' : ''}` : '';
    const canonicalShort = formatHml2CanonicalShort(x.loc);
    const teleNames = x.loc ? `${x.loc} ${x.loc.replace('HML-2_', 'HML2_')} ${x.loc.replace('HML-2_', 'HERVK_')} ${canonicalShort}` : '';
    const altIdStr = (Array.isArray(x.alt_ids) ? x.alt_ids.join(' ') : '') + (Array.isArray(x.leg) ? ' ' + x.leg.join(' ') : '');
    const tr = r.trait;
    base = `${x.id} ${altIdStr} ${r.name} ${teleNames} ${band} ${x.alias || ''} ${ptSearch} ${cnvSearch} ${x.frag ? 'fragment truncated' : ''} hml2 hml-2 herv herv-k ${x.et} ${x.c} ${x.ft} ${x.gwas} ${x.up || ''} ${ccreSearchTerms(ccre)} ${tfbs} ${r.teExonInfo || ''} ${rsids} ${gwasTargets} ${tr ? tr.tgw + ' ' + tr.tqtl + ' ' + tr.tag : ''}`;
  } else if (r.kind === 'mei') {
    base = `${x.id} ${r.name} ${band} ${x.cls} ${x.sub} ${x.c} mei transposon retrotransposon ${x.src === 'NONREF' ? 'nonref insertion' : 'reference polymorphic deletion'} ${ccreSearchTerms(ccre)} ${tfbs} ${r.teExonInfo || ''}`;
  } else if (r.kind === 'mirna') {
    const hasTe = Boolean(x.te_sub);
    base = `${x.sym} ${String(x.sym || '').replace(/^hsa-/, '')} mirna microRNA ${band} ${x.c} ${x.te_sub || ''} ${x.te_cls || ''} ${hasTe ? 'te exon te-exon te-derived' : ''} ${x.poly_te || ''} ${ccreSearchTerms(ccre)} ${tfbs}`;
  } else if (r.kind === 'lncrna') {
    const hasTe = (x.te_nx || 0) > 0;
    const cStr = (x.bc || '') + (x.top ? ' ' + x.top : '');
    base = `${x.sym} ${x.ensg} lncrna lincrna ${band} ${x.c} ${x.te_sub || ''} ${x.te_cls || ''} ${hasTe ? 'te exon te-exon' : ''} ${x.poly_te || ''} ${x.top || ''} ${cStr ? expandCancerSearch(cStr) : ''} ${ccreSearchTerms(ccre)} ${tfbs}`;
  } else if (r.kind === 'pseudogene') {
    const hasTe = (x.te_nx || 0) > 0;
    const cStr = (x.bc || '') + (x.top ? ' ' + x.top : '');
    base = `${x.sym} ${x.ensg} ${x.alias || ''} pseudogene ${x.bt} ${r.typeLabel} ${x.tr ? 'transcribed pseudogene' : ''} ${band} ${x.c} ${x.te_sub || ''} ${x.te_cls || ''} ${hasTe ? 'te exon te-exon' : ''} ${x.poly_te || ''} ${x.top || ''} ${cStr ? expandCancerSearch(cStr) : ''} ${ccreSearchTerms(ccre)} ${tfbs}`;
  } else if (r.kind === 'ncorf') {
    base = `${x.sym} ${x.id} ${r.ensg} ${x.tx || ''} ${x.up || ''} ${x.c} ${band} ${x.cls} ${x.cancer} ${x.cancer ? expandCancerSearch(x.cancer) : ''} ${x.edits} ${ccreSearchTerms(ccre)} ${tfbs}`;
  } else if (r.kind === 'noncoding') {
    const cStr = (x.bc || '') + (x.top ? ' ' + x.top : '');
    base = `${x.sym} ${r.ensg} ${x.bt} ${x.c} ${band} ${x.bc || ''} ${x.top} ${cStr ? expandCancerSearch(cStr) : ''}`;
  } else if (r.kind === 'locus') {
    const gList = DB.gwasByLocus?.[x.id] || [];
    const rsids = gList.length ? gList.map(g => g.rsid).filter(Boolean).join(' ') : '';
    const gwasTargets = gList.length ? gList.map(g => g.target).filter(Boolean).join(' ') : '';
    const tr = r.trait;
    base = `${x.disp || ''} ${x.id} ${x.rm424_id || ''} ${x.rm424_clade || ''} ${x.rm424_sub || ''} ${x.rm424_struct || ''} ${Array.isArray(x.leg) ? x.leg.join(' ') : ''} ${x.ltr || ''} ${x.ltr5 || ''} ${x.ltr3 || ''} ${band} ${x.rm424_band || ''} ${x.fam} ${x.sub} ${x.gn} ${x.gc} ${x.c} ${r.typeLabel} ${r.isActiveL1 ? 'active dual-intact l1 retrotransposition' : ''} ${x.sd ? 'segdup segmental duplication' : ''} ${ccreSearchTerms(ccre)} ${tfbs} ${r.teExonInfo || ''} ${rsids} ${gwasTargets} ${tr ? tr.tgw + ' ' + tr.tqtl + ' ' + tr.tag : ''}`;
  } else if (r.kind === 'epigenome') {
    base = `${x.mod} ${x.tid} ${x.fam} ${x.sub} ${x.c} ${band} ${x.notes}`;
  } else if (r.kind === 'teorf') {
    base = `${x.lid} ${x.fam} ${x.sub} ${x.gn} ${x.ft} ${r.typeSub} ${x.pt || ''} ${x.dom} ${x.c} ${band}`;
  } else if (r.kind === 'tandem_herv') {
    base = `${x.clade || ''} ${x.subfamily || ''} ${band} ${x.chrom} ${r.typeSub || ''}`;
  } else {
    base = `${r.name || ''} ${r.subId || ''} ${r.chrom || ''} ${band}`;
  }
  if (r.kind !== 'tandem_herv') {
    if (r.codingTier === 'partial') base += ' partially intact partial orf';
    if (r.isProvirus) base += ' provirus';
    if (r.hasInternal) base += ' internal has_internal internal_region provirus';
    if (r.structTier === 'solo_ltr') base += ' solo_ltr solo-ltr';
    if (r.hasFire) base += ' fire fiberseq fiber-seq open_chromatin chromatin';
    if (r.hasHsca) base += ' hsca haplotype_selective allele_specific';
    if (r.hasMc5) base += ' 5mc methylation';
    if (r.intactOrfs && r.intactOrfs.size) base += ' ' + [...r.intactOrfs].map(k => `intact_${k}`).join(' ');
  }
  if (r.tandem) {
    const t = r.tandem;
    base += ` tandem array repeat copy number cnv ${t.locus_id} ${t.clade || ''} ${t.subfamily || ''} ${t.classification} ${r.hasTandemPoly ? 'polymorphic' : 'fixed'} n=${t.max_n_units} ${t.ref_tsd || ''} ${(t.expr_rc3?.overlap_genes || []).join(' ')}`;
  }
  return base.toLowerCase();
}

function tokenMatchesRecord(r, tok) {
  if (CYTO_TOKEN_RE.test(tok)) {
    const band = (r.band || '').toLowerCase();
    const expectedChr = 'chr' + tok.match(/^(\d{1,2}|[xy])/i)[1].toUpperCase();
    // Strict chromosome & cytoband boundary match so 1q22 NEVER matches chr11 / 11q22.1
    if (band) {
      if (band === tok || band.startsWith(tok + '.')) return true;
    }
    if (r.chrom && r.chrom.startsWith('chr') && r.chrom.toLowerCase() !== expectedChr.toLowerCase()) {
      return false;
    }
    if (r.search == null) r.search = buildRecordSearchText(r);
    const bRe = new RegExp(`(?:^|[^a-z0-9])${escRegex(tok)}(?=$|[^0-9a-z]|\\.[0-9])`, 'i');
    return bRe.test(r.search);
  }
  if (r.search == null) r.search = buildRecordSearchText(r);
  return r.search.includes(tok);
}

function matchTokens(r, rawQuery) {
  const clean = normalizeQuery(rawQuery).toLowerCase().replace(/[.,;:!?]+$/g, '');
  const toks = clean.replace(/[_/]+/g, ' ').split(/\s+/).map(t => t.replace(/[.,;:!?]+$/g, '')).filter(Boolean);
  if (!toks.length) return false;
  return toks.every(tok => tokenMatchesRecord(r, tok));
}

function scoreAndExplainMatch(r, rawQuery) {
  const ql = normalizeQuery(rawQuery).toLowerCase().replace(/[.,;:!?]+$/g, '');
  const qNorm = ql.replace(/[_\s-]+/g, ' ').trim();
  const toks = ql.replace(/[_/]+/g, ' ').split(/\s+/).filter(Boolean);
  const nameNorm = (r.name || '').toLowerCase().replace(/[_\s-]+/g, ' ').trim();
  const locNorm = (r.raw?.loc || '').toLowerCase().replace(/[_\s-]+/g, ' ').trim();
  const aliases = (r.raw?.alias || '').toLowerCase().split(/[,;]+/).map(s => s.trim()).filter(Boolean);
  const band = (r.band || '').toLowerCase();

  if (
    r.name.toLowerCase() === ql ||
    nameNorm === qNorm ||
    locNorm === qNorm ||
    (r.raw?.id || '').toLowerCase() === ql ||
    (r.ensg || '').toLowerCase() === ql ||
    aliases.includes(ql) ||
    (locNorm && (locNorm.replace(/^hml 2 /, '') === qNorm.replace(/^hml 2 /, '') && r.kind === 'hml2'))
  ) {
    return { tier: 0, reason: 'Exact locus match' };
  }
  const cytoTok = toks.find(t => CYTO_TOKEN_RE.test(t));
  if (cytoTok && band && (band === cytoTok || band.startsWith(cytoTok + '.'))) {
    if (r.kind === 'hml2' && toks.some(t => /^hml[-_]?2$/.test(t))) {
      return { tier: 0, reason: `Exact HML-2 at ${r.band} (${r.chrom})` };
    }
    return { tier: 1, reason: `Band ${r.band} (${r.chrom})` };
  }
  if (toks.some(t => /^rs\d+$/i.test(t)) && (r.tagSnp || '').toLowerCase() === ql) {
    return { tier: 0, reason: `Lead GWAS / QTL SNP ${r.tagSnp}` };
  }
  if ((r.teExonInfo || '').toLowerCase().includes(ql) || (r.raw?.rna || '').toLowerCase().includes(ql)) {
    return { tier: 2, reason: 'Overlapping / host transcript match' };
  }
  return { tier: 2, reason: 'Related annotation match' };
}

function setLookupSubFilter(f, syncUrl = true) {
  lookupSubFilter = f;
  document.querySelectorAll('#lookup-filter-bar .chip-btn').forEach(b => b.classList.toggle('active', b.dataset.lf === f));
  applyLookupSubFilter();
  if (syncUrl) syncUrlState(false);
}

function applyLookupSubFilter() {
  let arr = lookupHitsAll;
  if (lookupSubFilter === 'internal') arr = arr.filter(x => x.hasInternal);
  else if (lookupSubFilter === 'provirus') arr = arr.filter(x => x.isProvirus);
  else if (lookupSubFilter === 'partial') arr = arr.filter(x => x.codingTier === 'partial');
  else if (lookupSubFilter === 'poly') arr = arr.filter(x => ['variable', 'divergent', 'nonref'].includes(x.varTier));
  else if (lookupSubFilter === 'ccre') arr = arr.filter(x => x.hasCcre);
  else if (lookupSubFilter === 'tfbs') arr = arr.filter(x => x.hasTfbs);
  else if (lookupSubFilter === 'fire') arr = arr.filter(x => x.hasFire);
  else if (lookupSubFilter === 'te_exon') arr = arr.filter(x => x.hasTeExon);
  else if (lookupSubFilter === 'cnv') arr = arr.filter(x => x.hasCnv);
  else if (lookupSubFilter === 'nonref') arr = arr.filter(x => x.varTier === 'nonref');
  else if (lookupSubFilter === 'untagged') arr = arr.filter(x => x.untagged);
  if (browseSortCustomized) {
    lookupHits = sortRecords(arr, SORT_STATE.browse);
  } else {
    lookupHits = [...arr].sort((a, b) =>
      ((a.matchTier ?? 9) - (b.matchTier ?? 9)) ||
      ((b.divScore || 0) - (a.divScore || 0)) ||
      a.name.localeCompare(b.name)
    );
  }
  lookupPage = 1;
  const hasOrfBreakdown = lookupHits.some(r => (DB.orfsByLocus[r.raw?.id] || []).length > 0);
  const orfBtn = document.getElementById('btn-export-orfs');
  if (orfBtn) orfBtn.style.display = hasOrfBreakdown ? 'inline-flex' : 'none';
  updateDynamicFacetCounts(lookupHits, true);
  renderBrowseComposition(lookupHits, true);
  if (browseView === 'subfam') renderSubfamSummary();
  else if (browseView === 'tf') renderTfSummary();
  else renderLookupPage();
}

function runLookup(pushUrl = true, preserveSubFilter = false) {
  if (!preserveSubFilter) browseSortCustomized = false;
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

  if (catalogBootstrapOnly || (!fullCatalogLoaded && !DB.unified.length)) {
    pendingAfterFullCatalog = 'lookup';
    catalogYieldUrgent = true;
    ensureFullCatalog(false);
    const lr = document.getElementById('lookup-results');
    const ls = document.getElementById('lookup-summary');
    if (lr && ls) {
      lr.style.display = 'block';
      ls.innerHTML = '<span>Finishing full catalog index for search&hellip;</span>';
    }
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
      hits = DB.unified
        .filter(r => r.cat !== 'teorf' && !isChm13OnlyRec(r) && r.chrom.toLowerCase() === coord.chrom.toLowerCase() && r.start > 0 && r.end >= qs && r.start <= qe)
        .map(r => ({ ...r, matchTier: 0, matchReason: `Overlaps GRCh38 ${coord.chrom}:${qs.toLocaleString()}–${qe.toLocaleString()}` }));
    } else {
      const ql = normQ.toLowerCase();
      const exactBand = DB.cytoByName[ql];
      if (exactBand) {
        hits = DB.unified
          .filter(r => r.cat !== 'teorf' && !isChm13OnlyRec(r) && r.chrom === exactBand[0] && r.start > 0 && r.end >= exactBand[1] && r.start <= exactBand[2])
          .map(r => ({ ...r, matchTier: 1, matchReason: `Cytoband ${ql} (GRCh38 ${exactBand[0]})` }));
      } else {
        let rawHits = DB.unified.filter(r => r.cat !== 'teorf' && matchTokens(r, normQ));
        if (!rawHits.length) rawHits = DB.unified.filter(r => r.cat === 'teorf' && matchTokens(r, normQ));
        // If searching an HML-2 locus with cytoband (e.g. "HML-2 1q22"), also surface overlapping host genes/elements in that exact locus window as tier 2 related hits
        hits = rawHits.map(r => {
          const sc = scoreAndExplainMatch(r, normQ);
          return { ...r, matchTier: sc.tier, matchReason: sc.reason };
        });
        const exactLoc = hits.find(h => h.matchTier === 0 && h.start > 0 && h.end > h.start);
        if (exactLoc && queries.length === 1) {
          const seenRaw = new Set(hits.map(h => h.uid));
          const exactIsChm13 = isChm13OnlyRec(exactLoc);
          DB.unified.forEach(r => {
            if (seenRaw.has(r.uid) || r.cat === 'teorf') return;
            if (isChm13OnlyRec(r) !== exactIsChm13) return;
            if (r.chrom === exactLoc.chrom && r.start > 0 && r.end >= exactLoc.start && r.start <= exactLoc.end) {
              seenRaw.add(r.uid);
              hits.push({ ...r, matchTier: 2, matchReason: `Overlaps ${exactLoc.name} (${exactLoc.chrom})` });
            }
          });
        }
        hits.sort((a, b) => (a.matchTier - b.matchTier) || ((b.divScore || 0) - (a.divScore || 0)) || a.name.localeCompare(b.name));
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
  if (!preserveSubFilter) lookupSubFilter = 'all';
  activeLookupMode = true;
  document.querySelectorAll('#lookup-filter-bar .chip-btn').forEach(b => b.classList.toggle('active', b.dataset.lf === lookupSubFilter));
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
      const catNames = { hml2: 'HML-2', herv: 'Other HERVs', alu: 'Alu', sva: 'SVA', line1: 'LINE-1', sololtr: 'Solo-LTR', lncrna: 'lncRNA', mirna: 'miRNA', pseudogene: 'Pseudogene', ncorf: 'ncORF', other_te: 'Other TE' };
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
  if (pushUrl) syncUrlState(true);
}

const CHROM_ORDER = {};
for (let i = 1; i <= 22; i++) CHROM_ORDER[`chr${i}`] = i;
CHROM_ORDER.chrX = 23; CHROM_ORDER.chrY = 24; CHROM_ORDER.chrM = 25;

function chromNum(c) { return CHROM_ORDER[c] || 99; }

function syncSortPresetSelect() {
  const sel = document.getElementById('browse-sort-preset');
  if (!sel) return;
  const val = `${SORT_STATE.browse.col}:${SORT_STATE.browse.dir}`;
  if ([...sel.options].some(o => o.value === val)) sel.value = val;
}

function applySortPreset(val) {
  const [col, d] = String(val || 'var:1').split(':');
  SORT_STATE.browse = { col: col || 'var', dir: Number(d) === -1 ? -1 : 1 };
  browseSortCustomized = col !== 'var' || Number(d) !== 1;
  updateSortHeaders('browse');
  if (activeLookupMode) {
    lookupHits = sortRecords(lookupHits, SORT_STATE.browse);
    lookupPage = 1;
    renderLookupPage();
  } else {
    bPage = 1;
    renderBrowse();
  }
  syncUrlState(false);
}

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
    } else if (col === 'tandem_max') {
      cmp = ((a.hasTandem ? 1 : 0) - (b.hasTandem ? 1 : 0)) || ((a.tandemMaxN ?? 0) - (b.tandemMaxN ?? 0)) || ((a.hasTandemPoly ? 1 : 0) - (b.hasTandemPoly ? 1 : 0)) || ((a.tandemAf ?? 0) - (b.tandemAf ?? 0)) || b.name.localeCompare(a.name);
    } else if (col === 'tandem_af') {
      cmp = ((a.hasTandem ? 1 : 0) - (b.hasTandem ? 1 : 0)) || ((a.hasTandemPoly ? 1 : 0) - (b.hasTandemPoly ? 1 : 0)) || ((a.tandemAf ?? -1) - (b.tandemAf ?? -1)) || ((a.tandemMaxN ?? 0) - (b.tandemMaxN ?? 0)) || b.name.localeCompare(a.name);
    } else if (col === 'partial') {
      cmp = ((a.partialScore ?? -1) - (b.partialScore ?? -1)) || ((a.codingScore ?? -1) - (b.codingScore ?? -1)) || b.name.localeCompare(a.name);
    } else if (col === 'intact') {
      cmp = ((a.codingScore ?? -1) - (b.codingScore ?? -1)) || ((a.isProvirus ? 1 : 0) - (b.isProvirus ? 1 : 0)) || b.name.localeCompare(a.name);
    } else if (col === 'fire') {
      cmp = ((a.fireScore ?? -1) - (b.fireScore ?? -1)) || ((a.ntf || 0) - (b.ntf || 0)) || b.name.localeCompare(a.name);
    } else if (col === 'freq') {
      cmp = ((a.globalFreq ?? -1) - (b.globalFreq ?? -1)) || b.name.localeCompare(a.name);
    } else if (col === 'fst') {
      cmp = ((a.divScore ?? -1) - (b.divScore ?? -1)) || b.name.localeCompare(a.name);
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
    const active = th.dataset.sort === st.col && (tableKey !== 'browse' || browseSortCustomized || !activeLookupMode);
    th.classList.toggle('sorted', active);
    th.setAttribute('aria-sort', active ? (st.dir === 1 ? 'ascending' : 'descending') : 'none');
    const ico = th.querySelector('.sort-ico');
    if (ico) ico.innerHTML = active ? (st.dir === 1 ? bi('caret-up-fill', 10) : bi('caret-down-fill', 10)) : bi('chevron-expand', 11);
  });
}

function toggleSort(tableKey, col) {
  const st = SORT_STATE[tableKey];
  if (tableKey === 'browse') browseSortCustomized = true;
  if (st.col === col) st.dir *= -1;
  else { st.col = col; st.dir = ((tableKey === 'donors' && col !== 'id' && col !== 'sp') || ((tableKey === 'subfam' || tableKey === 'tf') && col !== 'sub' && col !== 'cls' && col !== 'tf')) ? -1 : 1; }
  updateSortHeaders(tableKey);
  if (tableKey === 'browse') {
    syncSortPresetSelect();
    if (activeLookupMode) { lookupHits = sortRecords(lookupHits, st); lookupPage = 1; renderLookupPage(); }
    else { bPage = 1; renderBrowse(); }
    syncUrlState(false);
  }
  else if (tableKey === 'subfam') renderSubfamSummary();
  else if (tableKey === 'tf') renderTfSummary();
  else if (tableKey === 'donors') { dPage = 1; renderDonors(); }
}

function updateExportScopeLabel(n, isSubset) {
  const lbl = document.getElementById('export-scope-lbl');
  if (lbl) lbl.textContent = isSubset ? `Export results (${n.toLocaleString()}):` : `Export catalog (${n.toLocaleString()}):`;
  const mCnt = document.getElementById('mobile-browse-count');
  if (mCnt) mCnt.textContent = `${n.toLocaleString()} record${n === 1 ? '' : 's'}`;
}

function renderLookupPage() {
  updateSortHeaders('browse');
  const totalPages = Math.max(1, Math.ceil(lookupHits.length / PAGE_SIZE));
  lookupPage = Math.min(lookupPage, totalPages);
  document.getElementById('browse-count').textContent = `${lookupHits.length.toLocaleString()} matched element${lookupHits.length === 1 ? '' : 's'}`;
  updateExportScopeLabel(lookupHits.length, true);
  renderRecordRows('browse-tbody', lookupHits.slice((lookupPage - 1) * PAGE_SIZE, lookupPage * PAGE_SIZE));
  renderPager('browse-pager', lookupPage, totalPages, lookupHits.length, p => { lookupPage = p; renderLookupPage(); });
}

function clearLookup() {
  activeLookupMode = false;
  browseSortCustomized = false;
  document.getElementById('lookup-results').style.display = 'none';
  document.getElementById('single-q').value = '';
  bPage = 1;
  renderBrowse();
  syncUrlState(true);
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

let summaryViewsBuilt = false;
function buildSummaryViews() {
  summaryViewsBuilt = true;
  const subMap = new Map();
  const tfMap = new Map();
  const teCats = new Set(['hml2', 'herv', 'line1', 'alu', 'sva', 'sololtr', 'other_te']);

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
        else if (r.cat === 'hml2' || r.cat === 'herv' || r.cat === 'sololtr') t.hervLtr++;
        else if (r.cat === 'line1') t.line1++;
        else if (r.cat === 'mirna' || r.cat === 'lncrna' || r.cat === 'pseudogene') t.rna++;
        if (r.hasCcre) t.ccre++;
      });
    }
  });
  DB.subfamSummary = [...subMap.values()].sort((a, b) => b.total - a.total);
  DB.tfSummary = [...tfMap.values()].sort((a, b) => b.total - a.total);
}

function getActiveElementSet() {
  return activeLookupMode ? lookupHits : browseHits;
}

function setBrowseView(v, doRender = true, pushUrl = true) {
  browseView = v;
  document.querySelectorAll('#browse-view-seg .view-tab').forEach(b => b.classList.toggle('active', b.dataset.bview === v));
  document.getElementById('view-browse-elements').style.display = v === 'elements' ? 'block' : 'none';
  document.getElementById('view-browse-subfam').style.display = v === 'subfam' ? 'block' : 'none';
  document.getElementById('view-browse-tf').style.display = v === 'tf' ? 'block' : 'none';
  const shEl = document.getElementById('view-browse-shards');
  if (shEl) shEl.style.display = v === 'shards' ? 'block' : 'none';
  document.getElementById('browse-export-btns').style.display = v === 'elements' ? 'flex' : 'none';
  if (doRender) {
    if (v === 'elements') {
      if (activeLookupMode) renderLookupPage();
      else renderBrowse();
    } else if (v === 'subfam') renderSubfamSummary();
    else if (v === 'shards') { if (window.initShardsView) window.initShardsView(); }
    else renderTfSummary();
  }
  if (pushUrl) syncUrlState(true);
}

function renderSubfamSummary() {
  if (catalogBootstrapOnly || (!fullCatalogLoaded && !DB.unified.length)) {
    pendingAfterFullCatalog = 'browse';
    catalogYieldUrgent = true;
    ensureFullCatalog(false);
    const bc = document.getElementById('browse-count');
    if (bc) bc.textContent = 'Finishing full catalog index…';
    return;
  }
  if (!summaryViewsBuilt && DB.unified.length) buildSummaryViews();
  const pool = getActiveElementSet();
  const teCats = new Set(['hml2', 'herv', 'line1', 'alu', 'sva', 'sololtr', 'other_te']);
  const subMap = new Map();
  let nContrib = 0;
  pool.forEach(r => {
    if (!teCats.has(r.cat)) return;
    const sub = r.kind === 'hml2' ? 'HERV-K (HML-2)' : (r.raw?.sub || r.typeSub || r.typeLabel);
    if (!sub) return;
    nContrib++;
    let s = subMap.get(sub);
    if (!s) { s = { sub, cls: r.typeLabel, total: 0, poly: 0, ccre: 0, tfbs: 0, rna: 0 }; subMap.set(sub, s); }
    s.total++;
    if (['variable', 'divergent', 'nonref'].includes(r.varTier)) s.poly++;
    if (r.hasCcre) s.ccre++;
    if (r.hasTfbs) s.tfbs++;
    if (r.hasTeExon) s.rna++;
  });
  const localQ = (document.getElementById('subfam-filter')?.value || '').trim().toLowerCase();
  let rows = [...subMap.values()].filter(s => !localQ || `${s.sub} ${s.cls}`.toLowerCase().includes(localQ));
  const st = SORT_STATE.subfam;
  rows.sort((a, b) => {
    const c = (st.col === 'sub' || st.col === 'cls') ? a[st.col].localeCompare(b[st.col]) : (a[st.col] - b[st.col]);
    return c * st.dir;
  });
  updateSortHeaders('subfam');
  const noteEl = document.getElementById('subfam-scope-note');
  const nNonTe = pool.length - nContrib;
  if (noteEl) {
    noteEl.textContent = `Grouped from ${nContrib.toLocaleString()} TE element${nContrib === 1 ? '' : 's'} of ${pool.length.toLocaleString()} current results` +
      (nNonTe ? ` (${nNonTe.toLocaleString()} non-TE records such as lncRNAs/pseudogenes/ncORFs excluded from TE subfamilies)` : '');
  }
  document.getElementById('browse-count').textContent = `${rows.length.toLocaleString()} TE subfamil${rows.length === 1 ? 'y' : 'ies'}`;
  const tb = document.getElementById('subfam-tbody');
  if (!rows.length) {
    tb.innerHTML = `<tr><td colspan="7" class="note-line" style="padding:20px 18px;">${nContrib === 0 ? 'None of the current filtered elements are annotated transposable elements (switch back to All Elements to view lncRNAs, pseudogenes, or ncORFs).' : 'No TE subfamilies match the local filter.'}</td></tr>`;
    return;
  }
  tb.innerHTML = rows.slice(0, 150).map(s => `<tr class="row-click" onclick="jumpToSubfamBrowse('${esc(s.sub === 'HERV-K (HML-2)' ? 'HML-2' : s.sub)}')">
    <td class="mono"><a class="cell-link" href="#browse?q=${encodeURIComponent(s.sub === 'HERV-K (HML-2)' ? 'HML-2' : s.sub)}" onclick="event.preventDefault();event.stopPropagation();jumpToSubfamBrowse('${esc(s.sub === 'HERV-K (HML-2)' ? 'HML-2' : s.sub)}')">${esc(s.sub)}</a></td>
    <td>${esc(s.cls)}</td>
    <td class="mono num">${s.total.toLocaleString()}</td>
    <td class="mono num">${s.poly.toLocaleString()}</td>
    <td class="mono num">${s.ccre.toLocaleString()}</td>
    <td class="mono num">${s.tfbs.toLocaleString()}</td>
    <td class="mono num">${s.rna.toLocaleString()}</td>
  </tr>`).join('');
}

function renderTfSummary() {
  if (catalogBootstrapOnly || (!fullCatalogLoaded && !DB.unified.length)) {
    pendingAfterFullCatalog = 'browse';
    catalogYieldUrgent = true;
    ensureFullCatalog(false);
    const bc = document.getElementById('browse-count');
    if (bc) bc.textContent = 'Finishing full catalog index…';
    return;
  }
  if (!summaryViewsBuilt && DB.unified.length) buildSummaryViews();
  const pool = getActiveElementSet();
  const tfMap = new Map();
  let nContrib = 0;
  pool.forEach(r => {
    if (!r.tfbs) return;
    nContrib++;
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
  });
  const localQ = (document.getElementById('tf-filter')?.value || '').trim().toLowerCase();
  let rows = [...tfMap.values()].filter(t => !localQ || t.tf.toLowerCase().includes(localQ));
  const st = SORT_STATE.tf;
  rows.sort((a, b) => {
    const c = st.col === 'tf' ? a.tf.localeCompare(b.tf) : (a[st.col] - b[st.col]);
    return c * st.dir;
  });
  updateSortHeaders('tf');
  const noteEl = document.getElementById('tf-scope-note');
  const nNoTf = pool.length - nContrib;
  if (noteEl) {
    noteEl.textContent = `Aggregated from ${nContrib.toLocaleString()} of ${pool.length.toLocaleString()} current elements with ENCODE ChIP-seq TFBS` +
      (nNoTf ? ` (${nNoTf.toLocaleString()} lack TFBS annotation)` : '');
  }
  document.getElementById('browse-count').textContent = `${rows.length.toLocaleString()} bound TF${rows.length === 1 ? '' : 's'}`;
  const tb = document.getElementById('tf-tbody');
  if (!rows.length) {
    tb.innerHTML = `<tr><td colspan="7" class="note-line" style="padding:20px 18px;">${nContrib === 0 ? 'None of the current filtered elements overlap annotated ENCODE ChIP-seq TF binding clusters.' : 'No transcription factors match the local filter.'}</td></tr>`;
    return;
  }
  tb.innerHTML = rows.slice(0, 200).map(t => `<tr class="row-click" onclick="jumpToTfBrowse('${esc(t.tf)}')">
    <td class="mono"><a class="cell-link" href="#browse?q=${encodeURIComponent(t.tf)}&feat=tfbs" onclick="event.preventDefault();event.stopPropagation();jumpToTfBrowse('${esc(t.tf)}')">${esc(t.tf)}</a></td>
    <td class="mono num">${t.total.toLocaleString()}</td>
    <td class="mono num">${t.aluSva.toLocaleString()}</td>
    <td class="mono num">${t.hervLtr.toLocaleString()}</td>
    <td class="mono num">${t.line1.toLocaleString()}</td>
    <td class="mono num">${t.rna.toLocaleString()}</td>
    <td class="mono num">${t.ccre.toLocaleString()}</td>
  </tr>`).join('');
}

// =====================================================================
// FACET COUNTS + MASTER "ALL" CHECK-ON / CHECK-OFF LOGIC
// =====================================================================
let CATALOG_FACET_TOTALS = null;

function computeFacetCounts(arr) {
  const cats = {};
  const vars = {};
  const structs = { internal: 0, solo_ltr: 0, empty_site: 0, non_ltr: 0, non_te: 0 };
  const codes = { full: 0, partial: 0, fragment: 0, disrupted: 0, noncoding: 0 };
  const orfs = { gag: 0, pro: 0, pol: 0, env: 0, rec: 0, np9: 0, orf1p: 0, orf2p: 0 };
  const feats = { provirus: 0, fire: 0, hsca: 0, ccre: 0, tfbs: 0, te_exon: 0, poly_te: 0, tandem_direct_poly: 0, tandem_poly: 0, tandem_all: 0, cnv: 0, hml2_t1: 0, hml2_t2: 0, l1_active: 0, untagged: 0, gwas: 0 };
  arr.forEach(r => {
    cats[r.cat] = (cats[r.cat] || 0) + 1;
    if (r.cat === 'teorf') return;
    vars[r.varTier] = (vars[r.varTier] || 0) + 1;
    if (r.structTier && structs[r.structTier] != null) structs[r.structTier]++;
    if (r.codingTier && codes[r.codingTier] != null) codes[r.codingTier]++;
    if (r.intactOrfs && r.intactOrfs.size) {
      r.intactOrfs.forEach(k => { if (orfs[k] != null) orfs[k]++; });
    }
    if (r.isProvirus) feats.provirus++;
    if (r.hasFire) feats.fire++;
    if (r.hasHsca) feats.hsca++;
    if (r.hasCcre) feats.ccre++;
    if (r.hasTfbs) feats.tfbs++;
    if (r.hasTeExon) feats.te_exon++;
    if (r.hasPolyTe) feats.poly_te++;
    if (r.hasTandemDirectPoly) feats.tandem_direct_poly++;
    if (r.hasTandemPoly) feats.tandem_poly++;
    if (r.hasTandem) feats.tandem_all++;
    if (r.hasCnv) feats.cnv++;
    if (r.hml2Type === 'Type 1') feats.hml2_t1++;
    if (r.hml2Type === 'Type 2') feats.hml2_t2++;
    if (r.isActiveL1) feats.l1_active++;
    if (r.untagged) feats.untagged++;
    if (r.hasGwas) feats.gwas++;
  });
  return { cats, vars, structs, codes, orfs, feats };
}

async function computeFacetCountsAsync(arr, yc) {
  const cats = {};
  const vars = {};
  const structs = { internal: 0, solo_ltr: 0, empty_site: 0, non_ltr: 0, non_te: 0 };
  const codes = { full: 0, partial: 0, fragment: 0, disrupted: 0, noncoding: 0 };
  const orfs = { gag: 0, pro: 0, pol: 0, env: 0, rec: 0, np9: 0, orf1p: 0, orf2p: 0 };
  const feats = { provirus: 0, fire: 0, hsca: 0, ccre: 0, tfbs: 0, te_exon: 0, poly_te: 0, tandem_direct_poly: 0, tandem_poly: 0, tandem_all: 0, cnv: 0, hml2_t1: 0, hml2_t2: 0, l1_active: 0, untagged: 0, gwas: 0 };
  await forEachChunked(arr, r => {
    cats[r.cat] = (cats[r.cat] || 0) + 1;
    if (r.cat === 'teorf') return;
    vars[r.varTier] = (vars[r.varTier] || 0) + 1;
    if (r.structTier && structs[r.structTier] != null) structs[r.structTier]++;
    if (r.codingTier && codes[r.codingTier] != null) codes[r.codingTier]++;
    if (r.intactOrfs && r.intactOrfs.size) {
      r.intactOrfs.forEach(k => { if (orfs[k] != null) orfs[k]++; });
    }
    if (r.isProvirus) feats.provirus++;
    if (r.hasFire) feats.fire++;
    if (r.hasHsca) feats.hsca++;
    if (r.hasCcre) feats.ccre++;
    if (r.hasTfbs) feats.tfbs++;
    if (r.hasTeExon) feats.te_exon++;
    if (r.hasPolyTe) feats.poly_te++;
    if (r.hasTandemDirectPoly) feats.tandem_direct_poly++;
    if (r.hasTandemPoly) feats.tandem_poly++;
    if (r.hasTandem) feats.tandem_all++;
    if (r.hasCnv) feats.cnv++;
    if (r.hml2Type === 'Type 1') feats.hml2_t1++;
    if (r.hml2Type === 'Type 2') feats.hml2_t2++;
    if (r.isActiveL1) feats.l1_active++;
    if (r.untagged) feats.untagged++;
    if (r.hasGwas) feats.gwas++;
  }, yc, 512);
  return { cats, vars, structs, codes, orfs, feats };
}

let _lastFacetWasDefault = false;
function populateFacetCounts(precomputed = null) {
  CATALOG_FACET_TOTALS = precomputed || computeFacetCounts(DB.unified);
  updateDynamicFacetCounts(DB.unified, false, CATALOG_FACET_TOTALS);
  _lastFacetWasDefault = true;
}

function updateDynamicFacetCounts(pool, isFiltered, precomputedCur = null) {
  _lastFacetWasDefault = !isFiltered;
  const tot = CATALOG_FACET_TOTALS;
  const cur = precomputedCur || (!isFiltered && tot ? tot : computeFacetCounts(pool));
  const useTot = tot || cur;
  const setCnt = (id, curVal, totVal) => {
    const el = document.getElementById(id);
    if (!el) return;
    el.textContent = isFiltered ? `${fmtInt(curVal || 0)} / ${fmtInt(totVal || 0)}` : fmtInt(totVal || 0);
  };
  Object.keys(useTot.cats).forEach(k => setCnt(`cnt-cat-${k}`, cur.cats[k] || 0, useTot.cats[k] || 0));
  Object.keys(useTot.structs).forEach(k => setCnt(`cnt-struct-${k}`, cur.structs[k] || 0, useTot.structs[k] || 0));
  Object.keys(useTot.codes).forEach(k => setCnt(`cnt-code-${k}`, cur.codes[k] || 0, useTot.codes[k] || 0));
  Object.keys(useTot.orfs).forEach(k => setCnt(`cnt-orf-${k}`, cur.orfs[k] || 0, useTot.orfs[k] || 0));
  Object.keys(useTot.feats).forEach(k => setCnt(`cnt-feat-${k}`, cur.feats[k] || 0, useTot.feats[k] || 0));
  Object.keys(useTot.vars).forEach(k => setCnt(`cnt-var-${k}`, cur.vars[k] || 0, useTot.vars[k] || 0));

  const note = document.getElementById('facet-scope-note');
  if (note) {
    note.textContent = isFiltered
      ? `Counts: in results (${fmtInt(pool.length)}) / catalog total`
      : `Catalog totals (${fmtInt(catalogBootstrapOnly ? BOOTSTRAP_TOTAL_CATALOG : (DB.defaultCatalog ? DB.defaultCatalog.length : DB.unified.filter(x => x.cat !== 'teorf').length))} catalog records)`;
  }
  const nOrf = document.querySelectorAll('.b-orf-box:checked').length;
  const orfBadge = document.getElementById('orf-active-cnt');
  if (orfBadge) orfBadge.textContent = nOrf ? `(${nOrf} active)` : '';
  const nFeat = document.querySelectorAll('.b-feat-box:checked').length;
  const regBadge = document.getElementById('reg-active-cnt');
  if (regBadge) regBadge.textContent = nFeat ? `(${nFeat} active)` : '';
  const mLbl = document.getElementById('mobile-filter-lbl');
  if (mLbl) {
    const nCatOff = document.querySelectorAll('.b-cat-box:not([value="teorf"]):not(:checked)').length;
    const nStructOff = document.querySelectorAll('.b-struct-box:not(:checked)').length;
    const nVarOff = document.querySelectorAll('.b-var-box:not(:checked)').length;
    const nCodeOff = document.querySelectorAll('.b-code-box:not(:checked)').length;
    const activeFilters = nFeat + nOrf + nCatOff + nStructOff + nVarOff + nCodeOff;
    mLbl.textContent = activeFilters ? `Filters (${activeFilters})` : 'Filters';
  }
}

function selectOnlyStruct(val) {
  document.querySelectorAll('.b-struct-box').forEach(cb => { cb.checked = cb.value === val; });
  onFacetChange();
}

function clearOrfFilters() {
  document.querySelectorAll('.b-orf-box').forEach(cb => { cb.checked = false; });
  onFacetChange();
}

function toggleOrfFilterChip(orfKey) {
  const cb = document.querySelector(`.b-orf-box[value="${orfKey}"]`);
  if (!cb) return;
  cb.checked = !cb.checked;
  onFacetChange();
}

function renderBrowseComposition(pool, isNarrowed) {
  const host = document.getElementById('browse-composition');
  if (!host) return;
  if (!isNarrowed || !pool.length) {
    host.style.display = 'none';
    host.innerHTML = '';
    return;
  }
  const lociPool = pool.filter(x => x.cat !== 'teorf');
  const N = lociPool.length || pool.length;
  const src = lociPool.length ? lociPool : pool;

  const catNames = {
    hml2: 'HERV-K (HML-2)', herv: 'Other HERVs', line1: 'LINE-1', alu: 'Alu', sva: 'SVA',
    sololtr: 'Solo-LTR', other_te: 'Other TE', mirna: 'miRNA', lncrna: 'lncRNA',
    pseudogene: 'Pseudogene', ncorf: 'ncORF', noncoding: 'Other ncRNA', epigenome: 'Epigenome', teorf: 'TE ORF',
  };
  const catCnt = {};
  const varCnt = { nonref: 0, divergent: 0, variable: 0, conserved: 0, noncoding: 0 };
  const orfCnt = { gag: 0, pro: 0, pol: 0, env: 0, rec: 0, np9: 0, orf1p: 0, orf2p: 0 };
  let t1 = 0, t2 = 0, anyOrfElem = 0;

  src.forEach(r => {
    catCnt[r.cat] = (catCnt[r.cat] || 0) + 1;
    if (varCnt[r.varTier] != null) varCnt[r.varTier]++;
    if (r.intactOrfs && r.intactOrfs.size) {
      anyOrfElem++;
      r.intactOrfs.forEach(k => { if (orfCnt[k] != null) orfCnt[k]++; });
    }
    if (r.hml2Type === 'Type 1') t1++;
    if (r.hml2Type === 'Type 2') t2++;
  });

  const pct = n => `${((n / N) * 100).toFixed(1)}%`;
  const catBits = Object.entries(catCnt).sort((a, b) => b[1] - a[1]).slice(0, 6)
    .map(([k, v]) => `<span class="comp-item"><strong>${esc(catNames[k] || k)}</strong> <span class="mono">${v.toLocaleString()} (${pct(v)})</span></span>`);

  const varLabels = [['nonref', 'Absent / rescued'], ['divergent', 'Ancestry-divergent'], ['variable', 'Polymorphic / CNV'], ['conserved', 'Conserved'], ['noncoding', 'Reference RNA']];
  const varBits = varLabels.filter(([k]) => varCnt[k] > 0)
    .map(([k, lbl]) => `<span class="comp-item">${esc(lbl)} <span class="mono">${varCnt[k].toLocaleString()} (${pct(varCnt[k])})</span></span>`);

  const activeOrfs = new Set([...document.querySelectorAll('.b-orf-box:checked')].map(c => c.value));
  const orfSpecs = [['gag', 'Gag'], ['pro', 'Pro'], ['pol', 'Pol'], ['env', 'Env'], ['rec', 'Rec'], ['np9', 'Np9'], ['orf1p', 'L1 ORF1p'], ['orf2p', 'L1 ORF2p']];
  const orfBits = orfSpecs.filter(([k]) => orfCnt[k] > 0 || activeOrfs.has(k))
    .map(([k, lbl]) => {
      const on = activeOrfs.has(k);
      return `<button type="button" class="comp-btn ${on ? 'is-on' : ''}" onclick="toggleOrfFilterChip('${k}')" title="${on ? 'Remove' : 'Filter for'} intact ${lbl}">${esc(lbl)} <span class="mono">${orfCnt[k].toLocaleString()} (${pct(orfCnt[k])})</span></button>`;
    });

  const nAnnotated = src.filter(r => r.hasCcre || r.hasTfbs || r.hasFire || r.hasTeExon || r.hasPolyTe || r.hasGwas).length;
  const rows = [];
  rows.push(`<div class="comp-mobile-line"><strong>${N.toLocaleString()} record${N === 1 ? '' : 's'}</strong> &middot; ${nAnnotated.toLocaleString()} annotated</div>`);
  rows.push(`<div class="comp-row"><strong class="comp-lbl">Composition (${N.toLocaleString()})</strong>${catBits.join('<span class="sep-dot">&middot;</span>')}${(t1 + t2) > 0 ? `<span class="sep-dot">|</span><span class="comp-item">HML-2 subtype: <span class="mono">Type 1 ${t1} (${((t1 / (t1 + t2)) * 100).toFixed(0)}%) &middot; Type 2 ${t2} (${((t2 / (t1 + t2)) * 100).toFixed(0)}%)</span></span>` : ''}</div>`);
  if (anyOrfElem > 0 || activeOrfs.size > 0) {
    rows.push(`<div class="comp-row"><strong class="comp-lbl">Intact ORFs in set</strong>${orfBits.join('<span class="sep-dot">&middot;</span>')}<span class="note-line" style="font-size:11.5px;">(click any ORF to stack filter)</span></div>`);
  }
  rows.push(`<div class="comp-row"><strong class="comp-lbl">Variability</strong>${varBits.join('<span class="sep-dot">&middot;</span>')}</div>`);

  host.innerHTML = rows.join('');
  host.style.display = 'flex';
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
  syncMasterBox('.b-struct-box', 'b-struct-all');
  syncMasterBox('.b-code-box', 'b-code-all');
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
  document.querySelectorAll('.b-struct-box').forEach(cb => { cb.checked = true; });
  document.querySelectorAll('.b-code-box').forEach(cb => { cb.checked = true; });
  document.querySelectorAll('.b-orf-box').forEach(cb => { cb.checked = false; });
  document.querySelectorAll('.b-feat-box').forEach(cb => { cb.checked = false; });
  document.querySelectorAll('.b-var-box').forEach(cb => { cb.checked = true; });
  syncAllMasterCheckboxes();
  bPage = 1;
  if (doRender) renderBrowse();
}

function renderBrowse() {
  const q = document.getElementById('single-q').value.trim().toLowerCase();

  const catBoxes = [...document.querySelectorAll('.b-cat-box')];
  const structBoxes = [...document.querySelectorAll('.b-struct-box')];
  const codeBoxes = [...document.querySelectorAll('.b-code-box')];
  const orfBoxes = [...document.querySelectorAll('.b-orf-box')];
  const featBoxes = [...document.querySelectorAll('.b-feat-box')];
  const varBoxes = [...document.querySelectorAll('.b-var-box')];

  const catSet = new Set(catBoxes.filter(c => c.checked).map(c => c.value));
  const structSet = new Set(structBoxes.filter(c => c.checked).map(c => c.value));
  const codeSet = new Set(codeBoxes.filter(c => c.checked).map(c => c.value));
  const orfArr = orfBoxes.filter(c => c.checked).map(c => c.value);
  const featSet = new Set(featBoxes.filter(c => c.checked).map(c => c.value));
  const varSet = new Set(varBoxes.filter(c => c.checked).map(c => c.value));

  const defaultCats = catBoxes.filter(c => c.value !== 'teorf').every(c => c.checked) && !catSet.has('teorf');
  const narrowed = Boolean(q || orfArr.length > 0 || featSet.size > 0 || !defaultCats || structSet.size < structBoxes.length || varSet.size < varBoxes.length || codeSet.size < codeBoxes.length);
  const resetBtn = document.getElementById('btn-reset-browse');
  if (resetBtn) resetBtn.style.display = narrowed ? 'inline-flex' : 'none';

  const isDefSort = (SORT_STATE.browse.col || 'var') === 'var' && (SORT_STATE.browse.dir || 1) === 1;
  if (catalogBootstrapOnly) {
    if (narrowed || !isDefSort || bPage > 1 || browseView !== 'elements') {
      pendingAfterFullCatalog = 'browse';
      catalogYieldUrgent = true;
      ensureFullCatalog(false);
      const bc = document.getElementById('browse-count');
      if (bc) bc.textContent = `Finishing full catalog index (${fmtInt(BOOTSTRAP_TOTAL_CATALOG)} records)…`;
      return;
    }
    browseHits = DB.defaultCatalog;
    updateSortHeaders('browse');
    document.getElementById('browse-count').textContent = `${fmtInt(BOOTSTRAP_TOTAL_CATALOG)} catalog records`;
    updateExportScopeLabel(BOOTSTRAP_TOTAL_CATALOG, false);
    const totalPages = Math.max(1, Math.ceil(BOOTSTRAP_TOTAL_CATALOG / PAGE_SIZE));
    renderRecordRows('browse-tbody', browseHits);
    renderPager('browse-pager', 1, totalPages, BOOTSTRAP_TOTAL_CATALOG, p => { bPage = p; renderBrowse(); });
    syncUrlState(false);
    return;
  }
  if (!fullCatalogLoaded && !DB.unified.length) {
    pendingAfterFullCatalog = 'browse';
    catalogYieldUrgent = true;
    ensureFullCatalog(false);
    const bc = document.getElementById('browse-count');
    if (bc) bc.textContent = fullCatalogError ? `Could not load full catalog: ${fullCatalogError.message}` : 'Loading full catalog…';
    return;
  }
  if (!narrowed && DB.defaultCatalog) {
    browseHits = isDefSort ? DB.defaultCatalog : sortRecords(DB.defaultCatalog, SORT_STATE.browse);
  } else {
    browseHits = DB.unified.filter(r => {
      if (!catSet.has(r.cat)) return false;
      if (structBoxes.length && !structSet.has(r.structTier || 'non_te')) return false;
      if (!varSet.has(r.varTier)) return false;
      if (!codeSet.has(r.codingTier || 'noncoding')) return false;
      if (orfArr.length) {
        if (!r.intactOrfs || !orfArr.every(k => r.intactOrfs.has(k))) return false;
      }
      if (featSet.size) {
        let ok = false;
        if (featSet.has('provirus') && r.isProvirus) ok = true;
        if (featSet.has('fire') && r.hasFire) ok = true;
        if (featSet.has('hsca') && r.hasHsca) ok = true;
        if (featSet.has('ccre') && r.hasCcre) ok = true;
        if (featSet.has('tfbs') && r.hasTfbs) ok = true;
        if (featSet.has('te_exon') && r.hasTeExon) ok = true;
        if (featSet.has('poly_te') && r.hasPolyTe) ok = true;
        if (featSet.has('tandem_direct_poly') && r.hasTandemDirectPoly) ok = true;
        if (featSet.has('tandem_poly') && r.hasTandemPoly) ok = true;
        if (featSet.has('tandem_all') && r.hasTandem) ok = true;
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
    if (!isDefSort) browseHits = sortRecords(browseHits, SORT_STATE.browse);
  }
  if (narrowed || !_lastFacetWasDefault) updateDynamicFacetCounts(browseHits, narrowed);
  renderBrowseComposition(browseHits, narrowed);
  if (browseView === 'subfam') { renderSubfamSummary(); syncUrlState(false); return; }
  if (browseView === 'tf') { renderTfSummary(); syncUrlState(false); return; }
  updateSortHeaders('browse');

  document.getElementById('browse-count').textContent = `${browseHits.length.toLocaleString()} catalog record${browseHits.length === 1 ? '' : 's'}`;
  updateExportScopeLabel(browseHits.length, narrowed);
  const totalPages = Math.max(1, Math.ceil(browseHits.length / PAGE_SIZE));
  bPage = Math.min(bPage, totalPages);
  renderRecordRows('browse-tbody', browseHits.slice((bPage - 1) * PAGE_SIZE, bPage * PAGE_SIZE));
  renderPager('browse-pager', bPage, totalPages, browseHits.length, p => { bPage = p; renderBrowse(); });
  syncUrlState(false);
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
    'record_uid', 'release_date', 'release_id', 'manifest_url', 'query_input', 'element_name', 'canonical_id', 'aliases', 'reference_genome',
    'chrom_hg38', 'start_hg38', 'end_hg38', 'strand', 'cytoband', 'chm13_coords',
    'element_type', 'hml2_subtype', 'canonical_frameshift_routes', 'variability_class', 'how_it_varies',
    'global_freq_pct', 'afr_pct', 'amr_pct', 'eas_pct', 'eur_pct', 'sas_pct',
    'highest_ancestry', 'lowest_ancestry', 'max_ancestry_diff_or_fst',
    'encode_ccre', 'encode_tfbs_top', 'encode_tfbs_count', 'fiberseq_pooled_fiber_pct', 'fiberseq_fire_haps', 'fiberseq_fire_donors', 'fiberseq_hsca_donors', 'pacbio_5mc_flank_delta_pct', 'te_exon_overlap', 'polymorphic_te_overlap',
    'series_292_scope', 'series_292_chrom_unit', 'series_292_eligible_haps', 'series_292_called_haps', 'series_292_group_observed_haps', 'series_292_provirus', 'series_292_sololtr', 'series_292_preintegration', 'series_292_deleted_provirus', 'series_292_remnant', 'series_292_internal_fragment', 'series_292_missing_unk', 'series_292_multicopy_haps', 'series_292_max_copies', 'series_292_canon_gag_of_provirus', 'series_292_canon_gag_reason', 'series_292_canon_gag_of_provirus_incl_mc', 'series_292_table_s8_gag_of_proviral_copies', 'series_292_fragment_gag_of_fragments', 'array_cn_distribution',
    'series_377_scored_haps', 'series_377_presence_count', 'series_377_pfam_orfs',
    'series_754_kcon_eligible_haps', 'series_754_kcon_called_haps', 'series_754_kcon_provirus', 'series_754_kcon_total_prv_bearing', 'series_754_kcon_sololtr', 'series_754_kcon_preintegration', 'series_754_kcon_multicopy_haps', 'series_754_kcon_max_copies', 'series_754_kcon_sc_routes',
    'short_read_tag_snp', 'tag_r2', 'ensembl_id', 'transcript_id', 'uniprot_ref',
    'origin_provenance', 'gwas_or_context', 'ucsc_hg38_url',
  ];
  const manifestUrl = 'https://dmworstell.github.io/PanDarkDB/data/manifest.json';
  const rows = arr.map(r => {
    const ext = popExtremes(r.afr, r.amr, r.eas, r.eur, r.sas, false);
    const cnv = r.cnv;
    const x = r.raw || {};
    const isUnloc = isUnlocalizedBucket(cnv, x);
    const isChm13 = isChm13OnlyRec(r);
    const distStr = (cnv && cnv.dist && cnv.dist.length) ? cnv.dist.map(([cp, n]) => `${cp}x:${n}`).join('; ') : '';
    const ucsc = (!isChm13 && r.chrom && r.start > 0) ? `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${r.chrom}:${Math.max(1, r.start - 500)}-${Math.max(r.end, r.start + 500) + 500}` : '';
    const rt = (!isUnloc && x.routes && x.routes.n > 0 && cnv && cnv.prv > 0) ? x.routes : null;
    const gag292 = rt ? `${rt.gag}/${rt.n}` : '';
    let gag292Reason = '';
    if (!gag292) {
      if (isUnloc) gag292Reason = 'unlocalized_group_no_single_locus_denominator';
      else if (cnv) {
        if ((x.routes_mc?.n || 0) > 0) gag292Reason = 'no_single_copy_provirus_see_incl_mc_or_table_s8';
        else if ((x.frag_routes?.n || 0) > 0 || (cnv.delp || 0) + (cnv.rem || 0) + (cnv.ifrag || 0) > 0) gag292Reason = 'no_provirus_fragment_or_remnant_only';
        else gag292Reason = 'no_eligible_provirus';
      } else if (x.routes_non_s5?.n) {
        gag292Reason = 'not_in_table_s5';
      }
    }
    const rtAll = (!isUnloc && x.routes_all_prv && x.routes_all_prv.n > 0) ? `${x.routes_all_prv.gag}/${x.routes_all_prv.n}` : '';
    const rtS8 = (x.routes_s8 && x.routes_s8.n > 0) ? `${x.routes_s8.gag}/${x.routes_s8.n}` : '';
    const rtFrag = (!isUnloc && x.frag_routes && x.frag_routes.n > 0) ? `${x.frag_routes.gag}/${x.frag_routes.n}` : '';
    const orfs377 = (r.kind === 'hml2' || r.kind === 'locus')
      ? (DB.orfsByLocus[x.id] || []).map(o => {
          const vNh = getOrfVerifiedNh(o);
          if (vNh == null) return `${o.ft}:${o.n_int}/withheld(flag=${o.nh_flag || 'missing'},ref753=${o.nh_753 ?? ''},res=${o.n_res || 0},ref=${o.ref_aa}aa)`;
          return `${o.ft}:${o.n_int}/${vNh}(res=${o.n_res || 0},ref=${o.ref_aa}aa)`;
        }).join('; ')
      : '';
    const isHml2S5 = r.kind === 'hml2' && x.src === 'HML2_CURATED_S5';
    const r7 = (r.kind === 'hml2' && x.r754) ? x.r754 : null;
    const r7Sc = (r7 && r7.sc && r7.sc.n > 0)
      ? `Gag ${r7.sc.gag}/${r7.sc.n}; Gag-Pro ${r7.sc.gag_pro}/${r7.sc.n}; Gag-Pro-Pol ${r7.sc.gag_pro_pol}/${r7.sc.n}; Gag-Pro-Pol-Env ${r7.sc.gag_pro_pol_env}/${r7.sc.n}; Pol ${r7.sc.pol}/${r7.sc.n}; Env ${r7.sc.env}/${r7.sc.n}; ${r7.acc === 'rec' ? 'Rec' : 'Np9'} ${r7.sc.acc}/${r7.sc.n}`
      : '';
    return [
      r.uid, PAN_BUILD_DATE, PAN_RELEASE_ID, manifestUrl, r.matchedQuery || '', r.name, r.subId, x.alias || '', r.refGenome || 'GRCh38',
      isChm13 ? '' : (r.chrom || ''), isChm13 ? '' : (r.start || ''), isChm13 ? '' : (r.end || ''), r.strand || '', r.band || '', r.chm13 || '',
      r.typeLabel, r.hml2Type || '', r.routesStr || '', r.varLabel, r.how,
      isUnloc ? '' : fmtPct(r.globalFreq), isUnloc ? '' : fmtPct(r.afr), isUnloc ? '' : fmtPct(r.amr), isUnloc ? '' : fmtPct(r.eas), isUnloc ? '' : fmtPct(r.eur), isUnloc ? '' : fmtPct(r.sas),
      isUnloc ? '' : ext.hi, isUnloc ? '' : ext.lo, (!isUnloc && r.divScore) ? r.divScore.toFixed(3) : '',
      r.ccre || '', r.tfbs || '', r.ntf || '', r.fire?.pa ?? (r.fire?.h2 ? r.fire.h2[2] : ''), r.fire?.nh ?? '', r.fire?.nd ?? '', r.fire?.hsca ?? '', r.fire?.mc5 ? r.fire.mc5[0] : '', r.teExonInfo || '', r.polyTeInfo || '',
      cnv ? (cnv.scope || '') : '',
      cnv ? (isUnloc ? 'unlocalized_group_haplotypes' : (r.chrom === 'chrX' ? 'chrX haplotypes' : (r.chrom === 'chrY' ? 'chrY haplotypes' : (r.chrom && /^chr\d+$/.test(r.chrom) ? 'autosomal haplotypes' : 'haplotypes')))) : '',
      (cnv && !isUnloc) ? (cnv.el ?? '') : '',
      (cnv && !isUnloc) ? (cnv.kn ?? '') : '',
      (cnv && isUnloc) ? (cnv.grp_obs ?? x.np ?? '') : '',
      cnv ? (cnv.prv ?? '') : '', cnv ? (cnv.sltr ?? '') : '', cnv ? (cnv.pre ?? '') : '', cnv ? (cnv.delp ?? '') : '', cnv ? (cnv.rem ?? '') : '', cnv ? (cnv.ifrag ?? 0) : '', cnv ? (cnv.unk ?? 0) : '', cnv ? (cnv.mc ?? '') : '', cnv ? (cnv.max_cp ?? '') : '',
      gag292, gag292Reason, rtAll, rtS8, rtFrag, distStr,
      ((r.kind === 'hml2' || r.kind === 'locus') && !isUnloc && !isHml2S5) ? (x.nh ?? '') : '',
      ((r.kind === 'hml2' || r.kind === 'locus') && !isUnloc && !isHml2S5) ? (x.np ?? '') : '',
      orfs377,
      r7 ? (r7.el ?? '') : '', r7 ? (r7.kn ?? '') : '', r7 ? (r7.prv ?? '') : '', r7 ? ((r7.prv ?? 0) + (r7.mc ?? 0)) : '', r7 ? (r7.sltr ?? '') : '', r7 ? (r7.pre ?? '') : '', r7 ? (r7.mc ?? '') : '', r7 ? (r7.max_cp ?? '') : '', r7Sc,
      r.tagSnp || '', r.tagR2 != null ? Number(r.tagR2).toFixed(2) : '',
      r.ensg || '', r.tx || '', r.uniprot || '', r.origin || '', r.note || '', ucsc,
    ];
  });
  return { hdr, rows };
}

function exportUnifiedBed6(arr, filenameBase) {
  const withCoords = arr.filter(r => !isChm13OnlyRec(r) && r.chrom && r.chrom.startsWith('chr') && r.start > 0);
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
  const withCoords = arr.filter(r => !isChm13OnlyRec(r) && r.chrom && r.chrom.startsWith('chr') && r.start > 0);
  if (!withCoords.length) return;
  const header = `track name="${filenameBase}" description="PanDarkDB dark-genome loci (hg38)" itemRgb="On"`;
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
  if (!fullCatalogLoaded) return runWhenFullCatalogReady(() => exportLookup(fmt), 'search export');
  if (fmt === 'bed') return exportUnifiedBed6(lookupHits, 'PanDarkDB_lookup');
  if (fmt === 'bed9') return exportUnifiedBed9(lookupHits, 'PanDarkDB_lookup');
  const { hdr, rows } = buildUnifiedExportRows(lookupHits);
  exportTable(hdr, rows, 'PanDarkDB_lookup_variation', fmt);
}
function exportLookupFasta() {
  if (!fullCatalogLoaded) return runWhenFullCatalogReady(() => exportLookupFasta(), 'FASTA export');
  exportOrfFaa(lookupHits, 'PanDarkDB_lookup_ORFs');
}
function exportLookupOrfs() {
  if (!fullCatalogLoaded) return runWhenFullCatalogReady(() => exportLookupOrfs(), 'per-ORF export');
  const hdr = ['record_uid', 'release_date', 'release_id', 'manifest_url', 'element_name', 'locus_id', 'chrom_hg38', 'start_hg38', 'end_hg38', 'strand', 'hml2_subtype', 'orf_feature', 'orf_note', 'pfam_domains', 'ref_aa', 'modal_aa', 'max_aa', 'intact_haps', 'total_haps', 'intact_pct', 'denom_source', 'denom_flag', 'nh_753_ref', 'denom_note', 'restored_vs_grch38_haps', 'afr_pct', 'amr_pct', 'eas_pct', 'eur_pct', 'sas_pct'];
  const manifestUrl = 'https://dmworstell.github.io/PanDarkDB/data/manifest.json';
  const rows = [];
  lookupHits.forEach(r => {
    const lid = r.raw?.id;
    (DB.orfsByLocus[lid] || []).forEach(o => {
      const fl = formatOrfLabel(o, r.hml2Type);
      const vNh = getOrfVerifiedNh(o);
      const vFreq = getOrfVerifiedFreq(o);
      const oUid = o.uid || `teorf:${o.lid}:${o.ft}:${o.c || ''}:${o.s || 0}-${o.e || 0}:${o.st || '.'}`;
      rows.push([
        oUid, PAN_BUILD_DATE, PAN_RELEASE_ID, manifestUrl,
        r.name, lid, o.c, o.s, o.e, o.st || '', r.hml2Type || '', fl.title, fl.note, (o.dom || '').replace(/;/g, ', '),
        o.ref_aa, o.mod_aa, o.max_aa, o.n_int, vNh ?? '', vFreq != null ? (vFreq * 100).toFixed(1) : '',
        o.nh_src || '', o.nh_flag || '', o.nh_753 ?? '', o.nh_note || '',
        o.n_res, fmtPct(o.afr), fmtPct(o.amr), fmtPct(o.eas), fmtPct(o.eur), fmtPct(o.sas),
      ]);
    });
  });
  exportTable(hdr, rows, 'PanDarkDB_per_ORF_intactness', 'tsv');
}

function exportActiveTable(fmt) {
  if (!fullCatalogLoaded) return runWhenFullCatalogReady(() => exportActiveTable(fmt), 'export');
  if (activeLookupMode) return exportLookup(fmt);
  return exportBrowse(fmt);
}
function exportActiveFasta() {
  if (!fullCatalogLoaded) return runWhenFullCatalogReady(() => exportActiveFasta(), 'FASTA export');
  if (activeLookupMode) return exportLookupFasta();
  return exportBrowseFasta();
}

function exportBrowse(fmt) {
  if (!fullCatalogLoaded) return runWhenFullCatalogReady(() => exportBrowse(fmt), 'export');
  if (fmt === 'bed') return exportUnifiedBed6(browseHits, 'PanDarkDB_browse');
  if (fmt === 'bed9') return exportUnifiedBed9(browseHits, 'PanDarkDB_browse');
  const { hdr, rows } = buildUnifiedExportRows(browseHits);
  exportTable(hdr, rows, 'PanDarkDB_browse_variation', fmt);
}
function exportBrowseFasta() {
  if (!fullCatalogLoaded) return runWhenFullCatalogReady(() => exportBrowseFasta(), 'FASTA export');
  exportOrfFaa(browseHits, 'PanDarkDB_browse_ORFs');
}

function exportSlice(kind, fmt) {
  if (!fullCatalogLoaded) return runWhenFullCatalogReady(() => exportSlice(kind, fmt), 'export');
  let arr = [];
  const teCats = new Set(['hml2', 'herv', 'line1', 'alu', 'sva', 'sololtr', 'other_te']);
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
  if (!fullCatalogLoaded) return runWhenFullCatalogReady(() => exportGwas(fmt), 'GWAS export');
  if (!DB.gwasAll.length) return;
  const hdr = ['release_date', 'release_id', 'type', 'trait_id', 'class', 'family', 'subfamily', 'chrom_hg38', 'pos_hg38', 'allele_freq_pct', 'fst', 'rsid', 'tag_r2', 'trait_or_gene', 'stat'];
  const rows = DB.gwasAll.map(g => [
    PAN_BUILD_DATE, PAN_RELEASE_ID, cleanClassLabel(g.type), g.tid, g.cls, g.fam, g.sub, g.c, g.pos, fmtPct(g.af), g.fst ?? '', g.rsid || '', g.r2 ?? '', g.target || '', g.stat || '',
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

const COHORT_STRAT = {
  pops: new Set(), // empty = all ancestries
  conds: [],       // array of { id, state: 'carrier'|'hom'|'noncarrier' }
};

function populateCohortStratControls() {
  const sel = document.getElementById('cs-marker');
  const markers = DB.hapDiv?.cohort?.markers || [];
  if (!sel || !markers.length) return;
  sel.innerHTML = `<option value="">Choose an intact ORF or polymorphic locus...</option>` +
    markers.map(m => {
      const den = m.n_assayed || 377;
      return `<option value="${esc(m.id)}">[${esc(m.clade)}] ${esc(m.label)} (${m.n_car}/${den} carriers)</option>`;
    }).join('');
}

function syncCohortPopPills() {
  const host = document.getElementById('cs-pop-pills');
  if (!host) return;
  host.querySelectorAll('.pill-btn').forEach(btn => {
    const p = btn.dataset.pop;
    btn.classList.toggle('active', p === 'ALL' ? COHORT_STRAT.pops.size === 0 : COHORT_STRAT.pops.has(p));
  });
}

function toggleCohortPop(p) {
  if (p === 'ALL') {
    COHORT_STRAT.pops.clear();
  } else {
    if (COHORT_STRAT.pops.has(p)) COHORT_STRAT.pops.delete(p);
    else COHORT_STRAT.pops.add(p);
  }
  syncCohortPopPills();
  renderCohortStrat();
}

function onCohortMarkerSelect() {
  const sel = document.getElementById('cs-marker');
  if (sel && sel.value) addCohortCondition();
}

function addCohortCondition(optId, optState) {
  const sel = document.getElementById('cs-marker');
  const stSel = document.getElementById('cs-state');
  const id = optId || sel?.value || '';
  const state = optState || stSel?.value || 'carrier';
  if (!id) return;
  const existing = COHORT_STRAT.conds.find(c => c.id === id);
  if (existing) existing.state = state;
  else COHORT_STRAT.conds.push({ id, state });
  if (sel && !optId) sel.value = '';
  renderCohortStrat();
}

function removeCohortCondition(id) {
  COHORT_STRAT.conds = COHORT_STRAT.conds.filter(c => c.id !== id);
  renderCohortStrat();
}

function resetCohortStrat() {
  COHORT_STRAT.pops.clear();
  COHORT_STRAT.conds = [];
  syncCohortPopPills();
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
  const chipHost = document.getElementById('cs-active-chips');
  const coh = DB.hapDiv?.cohort;
  if (!host || !coh) return;

  syncCohortPopPills();

  const stateLbl = s => s === 'hom' ? 'Homozygous (2)' : (s === 'noncarrier' ? 'Non-carrier (0)' : 'Carrier (≥1)');
  if (chipHost) {
    const chips = [];
    if (COHORT_STRAT.pops.size > 0) {
      chips.push(`<span class="cond-chip">Ancestry: ${esc([...COHORT_STRAT.pops].join(', '))} <button type="button" aria-label="Clear ancestry filter" onclick="toggleCohortPop('ALL')">&times;</button></span>`);
    }
    COHORT_STRAT.conds.forEach(c => {
      const m = coh.markers.find(x => x.id === c.id);
      const lbl = m ? m.label : c.id;
      chips.push(`<span class="cond-chip">${esc(lbl)} = ${esc(stateLbl(c.state))} <button type="button" aria-label="Remove condition" onclick="removeCohortCondition('${esc(c.id)}')">&times;</button></span>`);
    });
    if (chips.length) {
      chipHost.innerHTML = `<strong style="font-size:12px;color:var(--ink);">Active filters:</strong> ${chips.join('')} <button type="button" class="act-link" style="font-size:12px;" onclick="resetCohortStrat()">Clear all</button>`;
      chipHost.style.display = 'flex';
    } else {
      chipHost.style.display = 'none';
      chipHost.innerHTML = '';
    }
  }

  const allIdx = coh.donors.map((_, i) => i);
  const subIdx = allIdx.filter(i => {
    const d = coh.donors[i];
    if (COHORT_STRAT.pops.size > 0 && !COHORT_STRAT.pops.has(d.sp)) return false;
    for (const c of COHORT_STRAT.conds) {
      const ds = coh.dosages[c.id] || '';
      const ch = ds[i] || '.';
      if (ch === '.') return false; // unassayed at this locus — never count as fake non-carrier
      const dos = Number(ch);
      if (c.state === 'carrier' && dos < 1) return false;
      if (c.state === 'hom' && dos < 2) return false;
      if (c.state === 'noncarrier' && dos !== 0) return false;
    }
    return true;
  });

  // Compute eligible baseline denominator (donors assayed across all active ORF conditions)
  const assayedBaseIdx = COHORT_STRAT.conds.length
    ? allIdx.filter(i => COHORT_STRAT.conds.every(c => (coh.dosages[c.id]?.[i] || '.') !== '.'))
    : allIdx;

  if (!subIdx.length) {
    host.innerHTML = `<p class="note-line">No assayed HPRC donors match this filter combination (${assayedBaseIdx.length} donors assayed across selected loci). Remove a condition or include more ancestries.</p>`;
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
    const allM = med(assayedBaseIdx.map(i => coh.donors[i][key]));
    return `<tr>
      <td>${esc(lbl)}</td>
      <td class="mono"><strong>${subM.toLocaleString()}</strong></td>
      <td class="mono">${allM.toLocaleString()}</td>
      <td class="mono">${fmtDeltaNum(subM, allM)}</td>
    </tr>`;
  }).join('');

  // Ancestry composition of filtered subgroup vs. assayed baseline
  const pops = [['AFR', 'AFR'], ['AMR', 'AMR'], ['EAS', 'EAS'], ['EUR', 'EUR'], ['SAS', 'SAS'], ['UNK', 'NA']];
  const spCounts = Object.fromEntries(pops.map(([p]) => [p, 0]));
  const allSpCounts = Object.fromEntries(pops.map(([p]) => [p, 0]));
  assayedBaseIdx.forEach(i => { const p = coh.donors[i].sp; if (p in allSpCounts) allSpCounts[p]++; else allSpCounts.UNK++; });
  subIdx.forEach(i => { const p = coh.donors[i].sp; if (p in spCounts) spCounts[p]++; else spCounts.UNK++; });
  const spHtml = pops.map(([p, lbl]) => {
    const pct = (spCounts[p] / subIdx.length) * 100;
    const base = assayedBaseIdx.length ? (allSpCounts[p] / assayedBaseIdx.length) * 100 : 0;
    return `<div class="bar-row" style="grid-template-columns:44px 1fr 132px;">
      <span>${lbl}</span>
      <div class="bar-track"><div class="bar-fill" style="width:${pct.toFixed(1)}%"></div></div>
      <span style="text-align:right;">${pct.toFixed(1)}% (${spCounts[p]}) ${fmtDeltaPct(pct, base)}</span>
    </div>`;
  }).join('');

  // Co-variation of all OTHER polymorphic markers (strict assayed denominators — '.' excluded)
  const condIds = new Set(COHORT_STRAT.conds.map(c => c.id));
  const otherMarkers = coh.markers
    .filter(m => !condIds.has(m.id))
    .map(m => {
      const ds = coh.dosages[m.id] || '';
      let subCar = 0, subAssayed = 0, allCar = 0, allAssayed = 0;
      allIdx.forEach(i => {
        const ch = ds[i] || '.';
        if (ch !== '.') { allAssayed++; if (Number(ch) > 0) allCar++; }
      });
      subIdx.forEach(i => {
        const ch = ds[i] || '.';
        if (ch !== '.') { subAssayed++; if (Number(ch) > 0) subCar++; }
      });
      const subPct = subAssayed ? (subCar / subAssayed) * 100 : 0;
      const allPct = allAssayed ? (allCar / allAssayed) * 100 : 0;
      return { m, subCar, subAssayed, allCar, allAssayed, subPct, allPct, diff: subPct - allPct };
    })
    .filter(x => x.subAssayed > 0)
    .sort((a, b) => Math.abs(b.diff) - Math.abs(a.diff))
    .slice(0, 14);

  const markerRows = otherMarkers.map(x => {
    const canOpen = x.m.uid && DB.byUid[x.m.uid];
    const lblHtml = canOpen
      ? `<a class="cell-link" href="#browse?uid=${encodeURIComponent(x.m.uid)}" onclick="event.preventDefault();openRecordSheet(DB.byUid['${esc(x.m.uid)}'])">${esc(x.m.label)}</a>`
      : `<strong>${esc(x.m.label)}</strong>`;
    return `<tr>
      <td>${lblHtml}<span class="sub">${esc(x.m.clade)} &middot; <button type="button" class="act-link" style="font-size:11.5px;" onclick="addCohortCondition('${esc(x.m.id)}','carrier')">+ Carrier</button> &middot; <button type="button" class="act-link" style="font-size:11.5px;" onclick="addCohortCondition('${esc(x.m.id)}','noncarrier')">+ Non-carrier</button></span></td>
      <td class="mono"><strong>${x.subPct.toFixed(1)}%</strong><span class="sub">${x.subCar}/${x.subAssayed}</span></td>
      <td class="mono">${x.allPct.toFixed(1)}%<span class="sub">${x.allCar}/${x.allAssayed}</span></td>
      <td class="mono">${fmtDeltaPct(x.subPct, x.allPct)}</td>
    </tr>`;
  }).join('');

  const baseLbl = assayedBaseIdx.length === allIdx.length
    ? `All ${allIdx.length}`
    : `${assayedBaseIdx.length} assayed`;

  host.innerHTML = `
    <p style="margin:0 0 10px;font-size:13px;"><strong>Selected subgroup:</strong> <span class="mono">${subIdx.length} / ${assayedBaseIdx.length}</span> ${assayedBaseIdx.length < allIdx.length ? 'assayed ' : ''}donors (${((subIdx.length / assayedBaseIdx.length) * 100).toFixed(1)}%)${COHORT_STRAT.pops.size === 0 && COHORT_STRAT.conds.length === 0 ? ' &middot; Full cohort (pick an ancestry pill or add an ORF condition above to stratify)' : ''}</p>
    <div class="two-col" style="margin-top:8px;">
      <div>
        <div class="note-line" style="font-weight:700;color:var(--ink);margin-bottom:6px;">Clade ORF &amp; retroelement burden (median vs. ${esc(baseLbl)})</div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Metric</th><th>Subgroup</th><th>${esc(baseLbl)}</th><th>&Delta;</th></tr></thead>
            <tbody>${burdenRows}</tbody>
          </table>
        </div>
        <div class="note-line" style="font-weight:700;color:var(--ink);margin:14px 0 6px;">Ancestry composition of matched donors (share of selected group vs. ${esc(baseLbl)})</div>
        ${spHtml}
      </div>
      <div>
        <div class="note-line" style="font-weight:700;color:var(--ink);margin-bottom:6px;">How other polymorphic dark-genome ORFs break down (carrier % among assayed donors)</div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Other ORF / Locus</th><th>Subgroup</th><th>Baseline</th><th>&Delta;</th></tr></thead>
            <tbody>${markerRows}</tbody>
          </table>
        </div>
      </div>
    </div>`;
}

function renderDonorSummary() {
  const tb = document.getElementById('donor-summary-tbody');
  if (!tb || !DB.donors.length) return;
  const groups = [
    ['AFR', 'AFR', d => d.sp === 'AFR'],
    ['AMR', 'AMR', d => d.sp === 'AMR'],
    ['EAS', 'EAS', d => d.sp === 'EAS'],
    ['EUR', 'EUR', d => d.sp === 'EUR'],
    ['SAS', 'SAS', d => d.sp === 'SAS'],
    ['Unassigned (NA)', 'NA', d => !['AFR', 'AMR', 'EAS', 'EUR', 'SAS'].includes(d.sp)],
  ];
  const rowsHtml = groups.map(([lbl, , fn]) => {
    const sub = DB.donors.filter(fn);
    if (!sub.length) return '';
    return `<tr>
      <td><strong class="mono">${esc(lbl)}</strong></td>
      <td class="mono num">${sub.length}</td>
      <td class="mono num">${medianAndIqr(sub.map(d => d.herv_orf))}</td>
      <td class="mono num">${medianAndIqr(sub.map(d => d.rest_herv))}</td>
      <td class="mono num">${medianAndIqr(sub.map(d => d.poly_l1rc))}</td>
      <td class="mono num">${medianAndIqr(sub.map(d => d.poly_prov))}</td>
      <td class="mono num">${medianAndIqr(sub.map(d => d.poly_sltr))}</td>
    </tr>`;
  }).join('');
  const all = DB.donors;
  const totalRow = `<tr style="border-top:2px solid var(--line-head);font-weight:700;">
    <td>All HPRC donors (368 assigned + 9 unassigned)</td>
    <td class="mono num">${all.length}</td>
    <td class="mono num">${medianAndIqr(all.map(d => d.herv_orf))}</td>
    <td class="mono num">${medianAndIqr(all.map(d => d.rest_herv))}</td>
    <td class="mono num">${medianAndIqr(all.map(d => d.poly_l1rc))}</td>
    <td class="mono num">${medianAndIqr(all.map(d => d.poly_prov))}</td>
    <td class="mono num">${medianAndIqr(all.map(d => d.poly_sltr))}</td>
  </tr>`;
  tb.innerHTML = rowsHtml + totalRow;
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
  const hdr = ['release_date', 'release_id', 'sample_id', 'superpopulation', 'population', 'karyotype', 'intact_herv_orfs', 'intact_l1_orfs', 'rescued_herv_orfs', 'rescued_l1_orfs', 'poly_proviruses', 'poly_solo_ltrs', 'active_dual_intact_l1s'];
  const rows = arr.map(d => [PAN_BUILD_DATE, PAN_RELEASE_ID, d.id, d.sp, d.pop, d.sex, d.herv_orf, d.l1_orf, d.rest_herv, d.rest_l1, d.poly_prov, d.poly_sltr, d.poly_l1rc]);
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
    } else if (!isChm13OnlyRec(r) && r.chrom && r.chrom.startsWith('chr') && r.start > 0) {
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
      ? `<div class="confound-note" style="margin:6px 0 8px;">GRCh38 reference shown below. Non-ref HPRC ORF edits: <span class="mono">${esc(humanizeNcorfEdits(r.raw.edits))}</span></div>`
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
  if (!r || isChm13OnlyRec(r) || !r.chrom || !r.chrom.startsWith('chr') || !r.start) return;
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
function popBars(afr, amr, eas, eur, sas, isPct100 = true, cohortLabel = 'HPRC', whatLabel = '', denomNote = '') {
  const rows = [['AFR', afr], ['AMR', amr], ['EAS', eas], ['EUR', eur], ['SAS', sas]].filter(([, v]) => v != null);
  if (!rows.length) return '';
  const heading = whatLabel ? `${whatLabel} by ancestry · ${cohortLabel}` : `Allele frequency by ancestry · ${cohortLabel}`;
  const subHtml = denomNote ? `<p class="note-line" style="margin:0 0 8px;">${esc(denomNote)}</p>` : '';
  const allZeroNamed = rows.length === 5 && rows.every(([, v]) => Number(v) === 0);
  const hasNonzeroOverall = /overall\s+(?:[1-9]\d*(?:\.\d+)?|0\.\d*[1-9]\d*)%/i.test(denomNote || '');
  const naCarrierNote = (allZeroNamed && hasNonzeroOverall)
    ? `<p class="note-line" style="margin:6px 0 0;font-size:11px;">All carrier haplotype(s) occur in HPRC Rel. 3 donors without an assigned 1KGP superpopulation label (n = 9 NA-labeled donors in the 377-donor cohort).</p>`
    : '';
  return `<div class="sheet-sec"><h4>${esc(heading)}</h4>${subHtml}${rows.map(([p, v]) => {
    const pct = isPct100 ? Number(v) : Number(v) * 100;
    return `<div class="bar-row"><span>${p}</span><div class="bar-track"><div class="bar-fill" style="width:${Math.min(100, Math.max(0, pct)).toFixed(1)}%"></div></div><span style="text-align:right;">${pct.toFixed(1)}%</span></div>`;
  }).join('')}${naCarrierNote}</div>`;
}

function cnColor(cp) {
  const n = Number(cp);
  if (!Number.isFinite(n) || n <= 0) return '#b8c0c8';
  if (n === 1) return '#2c5f8a';
  if (n === 2) return '#0f766e';
  if (n === 3) return '#8f6324';
  if (n === 4) return '#c45d14';
  return '#8f1d1d';
}

function buildCopyNumberSegs(r, cnv) {
  if (!cnv) return null;
  const rawDist = (Array.isArray(cnv.dist) && cnv.dist.length)
    ? cnv.dist
    : (r?.kind === 'hml2' ? getHml2DepthCnv(r.raw)?.data?.hap_dist : null);
  if (Array.isArray(rawDist) && rawDist.length >= 2) {
    const tot = rawDist.reduce((acc, [, n]) => acc + Number(n || 0), 0);
    if (tot > 0) {
      return {
        denom: `${tot} haplotypes · max ${cnv.max_cp}x/hap`,
        segs: rawDist
          .filter(([, n]) => Number(n) > 0)
          .sort((a, b) => Number(a[0]) - Number(b[0]))
          .map(([cp, n]) => ({
            lbl: `${cp}×`,
            pct: (Number(n) / tot) * 100,
            cnt: `${n}/${tot}`,
            cls: '',
            color: cnColor(cp),
          })),
      };
    }
  }
  const elN = cnv.el || cnv.kn || 0;
  if (elN > 0 && cnv.mc > 0) {
    const mcPct = (cnv.mc / elN) * 100;
    return {
      denom: `max ${cnv.max_cp}x per haplotype (${elN} eligible)`,
      segs: [
        { lbl: '1× (single-copy)', pct: Math.max(0, 100 - mcPct), cnt: `${elN - cnv.mc}/${elN}`, cls: '', color: cnColor(1) },
        { lbl: `${cnv.max_cp > 2 ? `2–${cnv.max_cp}×` : '2×'} (multi-copy)`, pct: mcPct, cnt: `${cnv.mc}/${elN}`, cls: '', color: cnColor(Math.min(cnv.max_cp || 2, 3)) },
      ],
    };
  }
  return null;
}

function arrayDistBars(dist, total) {
  if (!dist || !dist.length) return '';
  const maxN = Math.max(...dist.map(([, n]) => n), 1);
  return `<div class="sheet-sec"><h4>Tandem array copy-number distribution</h4>${dist.map(([cp, n]) => {
    const w = (n / maxN) * 100;
    const pct = total ? ((n / total) * 100).toFixed(1) : '';
    const col = cnColor(cp);
    const tip = `${cp} cop${cp === 1 ? 'y' : 'ies'} per haplotype||${n}${total ? ` of ${total} haplotypes (${pct}%)` : ' haplotypes'}`;
    return `<div class="bar-row" style="grid-template-columns:72px 1fr 96px;" data-tip="${esc(tip)}"><span><i class="prob-swatch" style="background:${col};margin-right:5px;vertical-align:-1px;"></i>${cp} cop${cp === 1 ? 'y' : 'ies'}</span><div class="bar-track"><div class="bar-fill" style="width:${w.toFixed(1)}%;background:${col};"></div></div><span style="text-align:right;">${n} · ${pct}%</span></div>`;
  }).join('')}</div>`;
}

function findOverlappingRnaRecords(r) {
  if (!r || !r.chrom || !(r.start > 0) || !Array.isArray(DB.unified)) return [];
  const rEnd = Math.max(r.end || r.start, r.start);
  const hits = DB.unified.filter(it =>
    it.uid !== r.uid &&
    (it.cat === 'pseudogene' || it.cat === 'lncrna' || it.cat === 'mirna' || it.cat === 'noncoding') &&
    it.chrom === r.chrom && it.start > 0 && Math.max(it.end || it.start, it.start) >= r.start && it.start <= rEnd
  );
  const rnaTxt = String(r.raw?.rna || '').toLowerCase();
  hits.sort((a, b) => {
    const aNamed = rnaTxt && a.name && rnaTxt.includes(a.name.split(' (')[0].toLowerCase()) ? 0 : 1;
    const bNamed = rnaTxt && b.name && rnaTxt.includes(b.name.split(' (')[0].toLowerCase()) ? 0 : 1;
    if (aNamed !== bNamed) return aNamed - bNamed;
    const aPg = a.cat === 'pseudogene' ? 0 : 1;
    const bPg = b.cat === 'pseudogene' ? 0 : 1;
    if (aPg !== bPg) return aPg - bPg;
    return ((a.end || a.start) - a.start) - ((b.end || b.start) - b.start);
  });
  return hits.slice(0, 6);
}

function renderOverlappingRnaHtml(r) {
  const hits = findOverlappingRnaRecords(r);
  const bits = hits.map(it => {
    const strand = it.strand ? ` (${it.strand})` : '';
    const label = it.name || it.subId || it.uid;
    const sub = (it.ensg && it.ensg !== label) ? ` · ${it.ensg}` : '';
    return `<button type="button" class="act-link" onclick="openRecordSheet(DB.byUid['${esc(it.uid)}'])">${esc(label)}</button><span class="note-line"> ${esc(it.typeLabel || it.cat)}${esc(strand)}${esc(sub)}</span>`;
  });
  const rawRna = String(r.raw?.rna || '').trim();
  if (rawRna) {
    const firstTok = rawRna.split(/[;,]/)[0].split(' (')[0].trim().toLowerCase();
    const already = hits.some(it => String(it.name || '').toLowerCase().includes(firstTok));
    if (!already) bits.unshift(`<span>${esc(rawRna)}</span>`);
  }
  return bits.join('<br/>');
}

function renderRegBlock(r) {
  if (!r.hasCcre && !r.hasTfbs && !r.teExonInfo && !r.polyTeInfo) return '';
  const tfList = r.tfbs ? [...new Set(r.tfbs.split(',').map(s => s.trim()).filter(Boolean))] : [];
  const tfTotal = Math.max(r.ntf || 0, tfList.length);
  const extraTf = Math.max(0, tfTotal - tfList.length);
  const tfBtns = tfList.length
    ? tfList.map(tf => `<button class="tf-btn" onclick="jumpToTfBrowse('${esc(tf)}')">${esc(tf)}</button>`).join(', ') +
      (extraTf > 0 ? `<span class="note-line"> (+${extraTf} more TF${extraTf === 1 ? '' : 's'})</span>` : '')
    : '<span class="note-line">No ENCODE ChIP-seq TFBS cluster in window</span>';
  return `<div class="sheet-sec"><h4>Enhancers, TF binding sites &amp; TE-exon overlap</h4>
    <dl class="kv">
      <dt>ENCODE cCRE</dt><dd>${r.ccre ? `<strong>${esc(ccreHuman(r.ccre))}</strong>` : '<span class="note-line">None overlapping</span>'}</dd>
      <dt>Bound TFs (${tfTotal})</dt><dd>${tfBtns}</dd>
      ${r.teExonInfo ? `<dt>${r.kind === 'mirna' || r.kind === 'lncrna' || r.kind === 'pseudogene' ? 'TE-exon overlap' : 'Overlapped RNA'}</dt><dd>${esc(r.teExonInfo)}</dd>` : ''}
      ${r.polyTeInfo ? `<dt>Polymorphic TE</dt><dd>${renderPolyTeLinksHtml(r.polyTeInfo)}</dd>` : ''}
    </dl></div>`;
}

const GTEX_LIVE_CACHE = new Map();
const PAN_GTEX_UI = { sort: 'organ', scale: 'log' };

function classifyPanGtexTissue(name) {
  const s = String(name || '');
  if (/^Brain/i.test(s)) return { grp: 'Brain / CNS', ord: 1, col: '#eab308' };
  if (/^Nerve|^Pituitary/i.test(s)) return { grp: 'Nerve / Pituitary', ord: 2, col: '#ca8a04' };
  if (/^Whole Blood|^Cells - EBV|^Spleen/i.test(s)) return { grp: 'Blood / Immune', ord: 3, col: '#db2777' };
  if (/^Heart|^Artery/i.test(s)) return { grp: 'Heart / Vascular', ord: 4, col: '#dc2626' };
  if (/^Muscle/i.test(s)) return { grp: 'Skeletal Muscle', ord: 5, col: '#9333ea' };
  if (/^Lung/i.test(s)) return { grp: 'Lung', ord: 6, col: '#16a34a' };
  if (/^Liver|^Kidney|^Bladder|^Pancreas/i.test(s)) return { grp: 'Liver / Kidney / Pancreas', ord: 7, col: '#0f766e' };
  if (/^Colon|^Esophagus|^Stomach|^Small Intestine|^Minor Salivary/i.test(s)) return { grp: 'GI / Digestive', ord: 8, col: '#b45309' };
  if (/^Adrenal|^Thyroid/i.test(s)) return { grp: 'Endocrine', ord: 9, col: '#ea580c' };
  if (/^Testis/i.test(s)) return { grp: 'Testis (immune-privileged)', ord: 10, col: '#6d28d9' };
  if (/^Ovary|^Uterus|^Vagina|^Cervix|^Fallopian|^Prostate|^Breast/i.test(s)) return { grp: 'Reproductive / Breast', ord: 11, col: '#7c3aed' };
  return { grp: 'Skin / Adipose / Connective', ord: 12, col: '#2563eb' };
}

function setPanGtexOpt(key, val) {
  PAN_GTEX_UI[key] = val;
  const r = DB.byUid[currentSheetUid];
  if (r) renderPanGtexChartInto(r);
}

function resolveHml2BurnKey(r) {
  if (!r || r.kind !== 'hml2' || !DB.hml2Gtex?.median_tpm) return null;
  const x = r.raw || {};
  // Never conflate non-reference HERV-K113 (absent from GRCh38 & T2T-CHM13) with Burn 2022's distinct hg38 19p12b row
  if (x.id === 'DISCOV_HERV_K_chr19_21658733_21658734' || /K113/i.test(x.alias || '')) return '__K113_ABSENT__';
  if (x.et === 'empty_site') return '__NONREF_ABSENT__';
  // Burn et al. 2022 quantified GRCh38 HML-2 proviruses only; never match solo-LTRs or uncurated fragments by cytoband alone
  const etLow = String(x.et || '').toLowerCase();
  if (etLow === 'solo_ltr' || etLow === 'hml2_solo_ltr') return null;
  const map = DB.hml2Gtex.median_tpm;
  const loc = String(x.loc || '').replace(/^HML-2_/, '').replace(/_hg38$/, '').trim();
  if (!loc) return null;
  if (map[loc]) return loc;
  const burnAliases = { '7p22.1': '7p22.1a', '12p11.21': '12p11.1', '19q12': '19q11', '8q11.21': '8q11.1' };
  if (burnAliases[loc] && map[burnAliases[loc]]) return burnAliases[loc];
  return null;
}

function renderPanGtexBlock(r) {
  if (isChm13OnlyRec(r)) return '';
  const burnKey = resolveHml2BurnKey(r);
  if (burnKey === '__K113_ABSENT__') {
    return `<div class="sheet-sec" id="pan-gtex-sec">
      <h4>Normal human tissue expression</h4>
      <div class="svg-flat" style="font-size:12px;line-height:1.5;color:#334155;">
        <strong>Not quantifiable in standard GRCh38 GTEx atlases.</strong> Polymorphic non-reference HML-2 insertions such as HERV-K113 are absent from GRCh38 (and T2T-CHM13), so Burn et al. 2022 (<em>PLOS Biology</em>) explicitly excluded them from GTEx v8 Telescope quantification. Note that the row labeled <span class="mono">19p12b</span> in Burn et al. 2022 S1 Data corresponds to a distinct hg38-present 19p12 locus, not HERV-K113.
      </div>
    </div>`;
  }
  if (burnKey === '__NONREF_ABSENT__') {
    return `<div class="sheet-sec" id="pan-gtex-sec">
      <h4>Normal human tissue expression</h4>
      <div class="svg-flat" style="font-size:12px;line-height:1.5;color:#334155;">
        <strong>Not quantifiable in standard GRCh38 GTEx atlases.</strong> This polymorphic non-reference HML-2 insertion is absent from GRCh38, so GRCh38-aligned GTEx v8 Telescope atlases (Burn et al. 2022, <em>PLOS Biology</em>) do not quantify it.
      </div>
    </div>`;
  }
  if (burnKey) {
    return `<div class="sheet-sec" id="pan-gtex-sec">
      <h4>Normal human tissue expression</h4>
      <div id="pan-gtex-host"></div>
    </div>`;
  }
  const ensg = (r?.ensg || '').split('.')[0];
  if (!ensg || !ensg.startsWith('ENSG')) return '';
  return `<div class="sheet-sec" id="pan-gtex-sec" style="display:none;">
    <h4>Normal human tissue expression</h4>
    <div id="pan-gtex-host"><span class="note-line">Loading GTEx v8 expression for ${esc(ensg)}...</span></div>
  </div>`;
}

function renderPanGtexChartInto(r) {
  const sec = document.getElementById('pan-gtex-sec');
  const host = document.getElementById('pan-gtex-host');
  if (!sec || !host) return;
  const burnKey = resolveHml2BurnKey(r);
  let rows = null;
  let ensg = '';
  let isBurn = false;
  if (burnKey && burnKey !== '__K113_ABSENT__' && burnKey !== '__NONREF_ABSENT__' && DB.hml2Gtex?.median_tpm?.[burnKey]) {
    const tis = DB.hml2Gtex.gtex_tissues || [];
    const vec = DB.hml2Gtex.median_tpm[burnKey];
    rows = tis.map((nm, i) => ({ tissueSiteDetailId: nm, median: Number(vec[i] ?? 0) }));
    isBurn = true;
  } else {
    ensg = (r?.ensg || '').split('.')[0];
    if (!ensg) return;
    rows = GTEX_LIVE_CACHE.get(ensg);
  }
  if (!rows || !rows.length) { sec.style.display = 'none'; return; }
  sec.style.display = 'block';

  const isLog = PAN_GTEX_UI.scale === 'log';
  const items = rows.map(x => {
    const nm = String(x.tissueSiteDetailId || '').replace(/_/g, ' ');
    const tpm = Number(x.median || 0);
    return { name: nm, tpm, plotV: isLog ? Math.log2(tpm + 1) : tpm, ...classifyPanGtexTissue(nm) };
  });
  if (PAN_GTEX_UI.sort === 'val') items.sort((a, b) => (b.tpm - a.tpm) || a.name.localeCompare(b.name));
  else items.sort((a, b) => (a.ord - b.ord) || a.name.localeCompare(b.name));

  const maxRaw = Math.max(...items.map(x => x.tpm), 0.5);
  const maxV = isLog ? Math.max(1.2, Math.log2(maxRaw + 1) * 1.12) : Math.max(0.5, maxRaw * 1.15);
  const padL = 38, padR = 8, plotW = 540 - padL - padR, topY = 12, plotH = 84, baseY = topY + plotH;
  const step = plotW / Math.max(1, items.length);
  const barW = Math.max(4, step - 1.6);
  const yOf = v => baseY - (Math.max(0, Math.min(maxV, v)) / maxV) * plotH;

  const yTicks = [0, 0.5, 1].map(f => {
    const v = f * maxV, y = yOf(v);
    const rawEq = isLog ? (Math.pow(2, v) - 1) : v;
    const lbl = rawEq >= 10 ? rawEq.toFixed(0) : (rawEq >= 1 ? rawEq.toFixed(1) : rawEq.toFixed(2));
    return `<line x1="${padL}" y1="${y.toFixed(1)}" x2="${540 - padR}" y2="${y.toFixed(1)}" stroke="#e5e9ef" stroke-width="0.8" ${f > 0 ? 'stroke-dasharray="2,2"' : ''}/>
      <text x="${padL - 4}" y="${(y + 3).toFixed(1)}" text-anchor="end" font-size="7" font-family="Menlo,Consolas,monospace" fill="#6b7280">${lbl}</text>`;
  }).join('');

  const bars = items.map((it, idx) => {
    const x = padL + idx * step + (step - barW) / 2;
    const y = yOf(it.plotV);
    const h = Math.max(it.tpm > 0 ? 1.5 : 0.8, baseY - y);
    const tip = `${it.name}||Organ system: ${it.grp}||${isBurn ? 'GTEx v8 Telescope median (' + burnKey + ')' : 'GTEx v8 median'}: ${it.tpm.toFixed(3)} TPM`;
    return `<g data-tip="${esc(tip)}">
      <rect x="${x.toFixed(1)}" y="${topY}" width="${barW.toFixed(1)}" height="${plotH + 4}" fill="transparent"/>
      <rect x="${x.toFixed(1)}" y="${y.toFixed(1)}" width="${barW.toFixed(1)}" height="${h.toFixed(1)}" rx="0.4" fill="${it.col}" opacity="${it.tpm > 0 ? '0.92' : '0.32'}"/>
    </g>`;
  }).join('');

  const top3 = [...items].sort((a, b) => b.tpm - a.tpm).slice(0, 3);
  const topLineHtml = (top3.length && top3[0].tpm > 0)
    ? `Top: ${top3.map(x => `<strong>${esc(x.name)}</strong> (${x.tpm.toFixed(2)} TPM)`).join(' · ')}`
    : `Median <strong>0.00 TPM</strong> across all ${items.length} profiled GTEx v8 tissues`;
  const footHtml = isBurn
    ? `Locus <strong class="mono">${esc(burnKey)}</strong>${burnKey === '7p22.1a' ? ' (primary tandem copy; 7p22.1b median &le;0.28 TPM)' : ''} &middot; Burn et al. 2022 (<a href="https://doi.org/10.1371/journal.pbio.3001826" target="_blank" rel="noopener"><em>PLOS Biol</em></a>, n=13,812 GTEx v8 samples, 53 tissue sites; Kidney - Medulla not profiled)`
    : `Hover any of the ${items.length} GTEx v8 bars for tissue &amp; median TPM &middot; <a href="https://gtexportal.org/home/gene/${esc(ensg)}" target="_blank" rel="noopener">Open in GTEx Portal</a>`;
  host.innerHTML = `<div class="svg-flat">
    <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;flex-wrap:wrap;margin-bottom:4px;font-size:11.5px;">
      <span class="note-line">${topLineHtml}</span>
      <span style="display:inline-flex;gap:4px;">
        <button type="button" class="fst-btn ${PAN_GTEX_UI.sort === 'organ' ? 'is-active' : ''}" onclick="setPanGtexOpt('sort','organ')">UCSC organ</button>
        <button type="button" class="fst-btn ${PAN_GTEX_UI.sort === 'val' ? 'is-active' : ''}" onclick="setPanGtexOpt('sort','val')">Highest first</button>
        <button type="button" class="fst-btn ${isLog ? 'is-active' : ''}" onclick="setPanGtexOpt('scale','log')">Log₂</button>
        <button type="button" class="fst-btn ${!isLog ? 'is-active' : ''}" onclick="setPanGtexOpt('scale','lin')">Linear</button>
      </span>
    </div>
    <svg viewBox="0 0 540 104" width="100%" style="display:block;">${yTicks}${bars}</svg>
    <div class="note-line" style="font-size:11px;margin-top:3px;">${footHtml}</div>
  </div>`;
}

async function fetchLivePanGtex(r) {
  const burnKey = resolveHml2BurnKey(r);
  if (burnKey) {
    if (burnKey !== '__K113_ABSENT__' && burnKey !== '__NONREF_ABSENT__') renderPanGtexChartInto(r);
    return;
  }
  const ensg = (r?.ensg || '').split('.')[0];
  if (!ensg || !ensg.startsWith('ENSG')) return;
  if (GTEX_LIVE_CACHE.has(ensg)) { renderPanGtexChartInto(r); return; }
  try {
    const gr = await fetch(`https://gtexportal.org/api/v2/reference/gene?geneId=${encodeURIComponent(ensg)}`).then(res => res.ok ? res.json() : null).catch(() => null);
    const gid = gr?.data?.[0]?.gencodeId;
    if (!gid) { GTEX_LIVE_CACHE.set(ensg, []); return; }
    const mr = await fetch(`https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=${encodeURIComponent(gid)}&datasetId=gtex_v8&itemsPerPage=100`).then(res => res.ok ? res.json() : null).catch(() => null);
    const rows = Array.isArray(mr?.data) ? mr.data : [];
    if (GTEX_LIVE_CACHE.size > 60) GTEX_LIVE_CACHE.delete(GTEX_LIVE_CACHE.keys().next().value);
    GTEX_LIVE_CACHE.set(ensg, rows);
    if (currentSheetUid === r.uid) renderPanGtexChartInto(r);
  } catch (_) {
    GTEX_LIVE_CACHE.set(ensg, []);
  }
}

function renderFiberSeqBlock(r) {
  if (!r || r.kind === 'epigenome' || isChm13OnlyRec(r)) return '';
  const hasCoords = Boolean(r.chrom && r.chrom.startsWith('chr') && r.start > 0);
  const f = r.fire || null;
  if (!f && !hasCoords) return '';

  const totDon = DB.fireMeta?.total_donors || '';
  const totHap = DB.fireMeta?.total_haps || '';
  const span = Math.max(1, (r.end || r.start) - r.start);
  const isMinus = r.strand === '-';

  const rows = [];
  if (f && f.nh > 0) {
    const fireTip = [
      'HPRC Release 2 Fiber-seq FIRE (LCLs)',
      `Pooled fiber percentage: ${f.pa.toFixed(1)}%`,
      `Median / Max haplotype: ${f.ma.toFixed(1)}% / ${f.xa.toFixed(1)}%`,
      `Called carriers: ${f.nh} of ${totHap || 78} haplotypes (${f.nd} of ${totDon || 39} primary donors)`,
      `Consensus FIRE elements: ${f.npk} (rule: ≥20% open, ≥4 FIRE reads)`,
      'Note: pooled fiber percentage is distinct from haplotype carrier fraction (nh / total haplotypes).',
    ].join('||');
    rows.push(`<dt>HPRC Rel. 2 FIRE</dt><dd class="fiber-lines" data-tip="${esc(fireTip)}">
      <div><strong>${f.pa.toFixed(1)}%</strong> pooled fiber percentage <span class="note-line">(Med ${f.ma.toFixed(1)}% &middot; Max ${f.xa.toFixed(1)}% &middot; ${f.npk} peak${f.npk === 1 ? '' : 's'})</span></div>
      <div class="mono" style="font-size:12px;">${f.nh} of ${totHap || 78} haplotypes</div>
      <div class="mono" style="font-size:12px;">${f.nd} of ${totDon || 39} donors</div>
      <div class="note-line" style="font-size:11px;">Pooled fiber percentage and called haplotype count are distinct measurements (do not equate with ${f.nh}/${totHap || 78} = ${((f.nh / (totHap || 78)) * 100).toFixed(1)}%).</div>
    </dd>`);
  } else {
    rows.push(`<dt>HPRC Rel. 2 FIRE</dt><dd><span class="note-line">0 peaks in HPRC LCLs${totDon ? ' (' + totDon + ' donors)' : ''}</span></dd>`);
  }

  if (f && f.h2) {
    const [nd, nh, pooled, med, q1, q3, mx, pctAct, fcov, tcov] = f.h2;
    const h2Tip = [
      'All-fiber HML-2 primary reanalysis',
      `Pooled actuation: ${pooled.toFixed(1)}% (${fcov.toLocaleString()}/${tcov.toLocaleString()} fibers)`,
      `Cohort: ${nd} HPRC donors (${nh} haplotypes, coverage ≥10)`,
      `Haplotype median: ${med.toFixed(1)}% (IQR ${q1.toFixed(1)}–${q3.toFixed(1)}%, max ${mx.toFixed(1)}%)`,
      `Active haplotypes (≥10% open): ${pctAct.toFixed(1)}%`,
    ].join('||');
    rows.push(`<dt>All-fiber HML-2</dt><dd><span class="hover-hint" data-tip="${esc(h2Tip)}"><strong>${pooled.toFixed(1)}% pooled</strong> &middot; ${pctAct.toFixed(0)}% haps &ge;10% open (${nd} donors)</span></dd>`);
  }

  if (f && f.hsca > 0) {
    const hBits = [];
    if (f.hg) hBits.push(`${f.hg} genetically haplotype-specific`);
    if (f.he) hBits.push(`${f.he} epigenetically selective`);
    const hTip = [
      'Haplotype-Selective Chromatin Accessibility (HSCA)',
      `Donors with Hap1 vs. Hap2 FIRE asymmetry: ${f.hsca}`,
      f.hd > 0 ? `Max |H1 − H2| difference: ${f.hd.toFixed(1)}%` : '',
      hBits.length ? `Mechanism: ${hBits.join(', ')}` : (f.hv ? 'Cis-het variant overlaps peak' : ''),
    ].filter(Boolean).join('||');
    rows.push(`<dt>Haplotype-selective</dt><dd><span class="hover-hint" data-tip="${esc(hTip)}"><strong>${f.hsca} donor${f.hsca === 1 ? '' : 's'}</strong>${f.hd > 0 ? ` &middot; max |&Delta;| ${f.hd.toFixed(1)}%` : ''}${f.hg ? ' (genetic)' : (f.he ? ' (epigenetic)' : '')}</span></dd>`);
  }
  if (f && f.fq != null) {
    const fqNum = Number(f.fq);
    const fqLbl = fqNum < 0.05
      ? `BH q = ${esc(String(f.fq))} <strong style="color:var(--accent);">(sig.)</strong>`
      : (fqNum >= 0.1 ? `Not significant (BH q = ${esc(String(f.fq))})` : `BH q = ${esc(String(f.fq))} (borderline)`);
    rows.push(`<dt>Polymorphic FIRE-QTL</dt><dd class="mono">${fqLbl}</dd>`);
  }
  if (f && f.mc5) {
    const [md, mp] = f.mc5;
    const dir = md < 0 ? 'hypo' : 'hyper';
    rows.push(`<dt>PacBio 5mC (flank)</dt><dd data-tip="${esc(`HPRC PacBio 5mC flanking CpG shift||Delta: ${md > 0 ? '+' : ''}${md.toFixed(2)}% CpG ${dir}methylation in heterozygotes||p-value: ${mp || 'NA'}`)}"><span class="hover-hint"><strong>${md > 0 ? '+' : ''}${md.toFixed(2)}%</strong> (${dir}methylation${mp ? ', p=' + esc(mp) : ''})</span></dd>`);
  }

  let peakHtml = '';
  if (f && Array.isArray(f.pks) && f.pks.length) {
    const pkRows = f.pks.map(([ps, pe, nh, pa, nhsca]) => {
      const mid = (ps + pe) / 2;
      let rel = (mid - r.start) / span;
      if (isMinus) rel = 1 - rel;
      const isLtrKind = r.kind === 'hml2' || r.kind === 'tandem_herv' || r.kind === 'sololtr' || r.cat === 'herv';
      const where = rel <= 0.18 ? (isLtrKind ? "5' end / LTR" : "5' end") : (rel >= 0.82 ? (isLtrKind ? "3' end / LTR" : "3' end") : 'Internal');
      const pkTip = `Consensus FIRE Peak||Coords: ${r.chrom}:${ps.toLocaleString()}–${pe.toLocaleString()} (${(pe - ps).toLocaleString()} bp)||Position: ${where}||Pooled open: ${pa.toFixed(1)}% in ${nh}/${totHap || 78} HPRC haps${nhsca ? '||HSCA donors: ' + nhsca : ''}`;
      return `<tr data-tip="${esc(pkTip)}">
        <td class="mono">${esc(r.chrom)}:${ps.toLocaleString()}&ndash;${pe.toLocaleString()}</td>
        <td>${esc(where)}</td>
        <td class="mono"><strong>${pa.toFixed(1)}%</strong> (${nh}${totHap ? '/' + totHap : ''})</td>
        <td class="mono">${nhsca ? nhsca : '&mdash;'}</td>
      </tr>`;
    }).join('');
    peakHtml = `<div class="table-surface" style="margin-top:8px;"><table>
      <thead><tr><th>Consensus FIRE Peak</th><th>Region</th><th>Open (Haps)</th><th>HSCA</th></tr></thead>
      <tbody>${pkRows}</tbody>
    </table></div>`;
  }

  const lineageBox = hasCoords
    ? `<div style="margin-top:9px;">
        <div class="note-line" style="font-weight:600;color:var(--ink);">Multi-lineage FIRE compendium (15 lineages + HPRC cohort) <span class="info-dot" tabindex="0" data-tip="UCSC Fiber-seq Compendium Hub||Live single-molecule FIRE peaks across all 15 human cell-line lineages (Stem/iPSC, Immune/Blood, GI/Liver, Lung/Breast/Kidney) plus the 39-donor HPRC Rel. 2 cohort. Click any lineage or group preset to toggle it on/off across the Neighborhood and LTR tracks.">?</span></div>
        <div id="fiberseq-lineage-toolbar" class="fiber-lineage-toolbar"></div>
        <div id="fiberseq-lineage-box" class="fiber-lineage-grid"><span class="note-line">Checking 15 lineages...</span></div>
      </div>`
    : '';

  const secTip = 'HPRC Rel. 2 Fiber-seq FIRE||Single-molecule chromatin accessibility called on 39 primary HPRC LCL donors (78 haplotypes; fire_coverage ≥ 4 and ≥20% open fibers) plus 15-lineage Fiber-seq Compendium. Toggle individual lineages to compare chromatin accessibility.';
  return `<div class="sheet-sec"><h4>Fiber-seq single-molecule chromatin (HPRC Rel. 2 FIRE) <span class="info-dot" tabindex="0" data-tip="${esc(secTip)}">?</span></h4>
    <dl class="kv">${rows.join('')}</dl>${peakHtml}${lineageBox}</div>`;
}

function toggleFiberLineage(id) {
  if (FIBER_SELECTED.has(id)) FIBER_SELECTED.delete(id);
  else FIBER_SELECTED.add(id);
  syncFireCompendiumUi();
}

function setFiberLineagePreset(mode) {
  if (mode === 'all') {
    FIBER_SELECTED.clear();
    FIBER_SELECTED.add('HPRC');
    FIBER_LINEAGES.forEach(x => FIBER_SELECTED.add(x[0]));
  } else if (mode === 'none') {
    FIBER_SELECTED.clear();
  } else if (mode === 'open') {
    const r = DB.byUid[currentSheetUid];
    if (r && r.chrom && r.start) {
      const s = Math.max(0, r.start), e = Math.max(s + 200, r.end || s + 200);
      const resMap = FIBER_LINEAGE_CACHE.get(`${r.chrom}:${s}-${e}`);
      FIBER_SELECTED.clear();
      if (r.fire && r.fire.pks && r.fire.pks.length) FIBER_SELECTED.add('HPRC');
      if (resMap) {
        FIBER_LINEAGES.forEach(([id]) => { if ((resMap[id]?.length || 0) > 0) FIBER_SELECTED.add(id); });
      }
    }
  } else if (FIBER_GROUPS[mode]) {
    // Toggle group exclusively (if already exactly this group, restore all; else select this group)
    const grpIds = FIBER_LINEAGES.filter(x => x[4] === mode).map(x => x[0]);
    const onlyThisGrp = FIBER_SELECTED.size === grpIds.length && grpIds.every(id => FIBER_SELECTED.has(id));
    FIBER_SELECTED.clear();
    if (onlyThisGrp) {
      FIBER_SELECTED.add('HPRC');
      FIBER_LINEAGES.forEach(x => FIBER_SELECTED.add(x[0]));
    } else {
      grpIds.forEach(id => FIBER_SELECTED.add(id));
      if (mode === 'immune') FIBER_SELECTED.add('HPRC');
    }
  }
  syncFireCompendiumUi();
}

function toggleFiberOpenOnly(checked) {
  FIBER_OPEN_ONLY = Boolean(checked);
  const r = DB.byUid[currentSheetUid];
  if (r) renderFiberSeqLineageChips(r);
}

function syncFireCompendiumUi() {
  const r = DB.byUid[currentSheetUid];
  if (r) renderFiberSeqLineageChips(r);
  if (LOCUS_VIEW.uid && document.getElementById('locus-track-svg-host')) renderLocalLocusTrackInto();
  if (LAST_LTR_ZOOM && LAST_LTR_ZOOM.uid === currentSheetUid) {
    const host = document.getElementById('ltr-zoom-host');
    if (host && host.style.display !== 'none') renderLtrZoomFromState();
  }
}

function renderFiberSeqLineageChips(r) {
  const target = document.getElementById('fiberseq-lineage-box');
  const tb = document.getElementById('fiberseq-lineage-toolbar');
  if (!target || !r || !r.chrom || !r.start) return;
  const s = Math.max(0, r.start);
  const e = Math.max(s + 200, r.end || s + 200);
  const resMap = FIBER_LINEAGE_CACHE.get(`${r.chrom}:${s}-${e}`);

  if (tb) {
    const selCount = FIBER_LINEAGES.filter(([id]) => FIBER_SELECTED.has(id)).length;
    const isAll = selCount === FIBER_LINEAGES.length && FIBER_SELECTED.has('HPRC');
    const isNone = selCount === 0 && !FIBER_SELECTED.has('HPRC');
    const isGrp = g => {
      const gids = FIBER_LINEAGES.filter(x => x[4] === g).map(x => x[0]);
      const extra = g === 'immune' ? 1 : 0;
      return FIBER_SELECTED.size === gids.length + extra && gids.every(id => FIBER_SELECTED.has(id)) && (g !== 'immune' || FIBER_SELECTED.has('HPRC'));
    };
    tb.innerHTML = `<span style="font-weight:600;color:var(--ink);">Lineages:</span>
      <button type="button" class="flt-btn ${isAll ? 'is-active' : ''}" onclick="setFiberLineagePreset('all')">All (${FIBER_LINEAGES.length})</button>
      <button type="button" class="flt-btn ${isNone ? 'is-active' : ''}" onclick="setFiberLineagePreset('none')">None</button>
      <button type="button" class="flt-btn ${isGrp('stem') ? 'is-active' : ''}" onclick="setFiberLineagePreset('stem')" style="border-left:3px solid ${FIBER_GROUPS.stem.color};">Stem (3)</button>
      <button type="button" class="flt-btn ${isGrp('immune') ? 'is-active' : ''}" onclick="setFiberLineagePreset('immune')" style="border-left:3px solid ${FIBER_GROUPS.immune.color};">Immune (5)</button>
      <button type="button" class="flt-btn ${isGrp('gi') ? 'is-active' : ''}" onclick="setFiberLineagePreset('gi')" style="border-left:3px solid ${FIBER_GROUPS.gi.color};">GI/Liver (4)</button>
      <button type="button" class="flt-btn ${isGrp('solid') ? 'is-active' : ''}" onclick="setFiberLineagePreset('solid')" style="border-left:3px solid ${FIBER_GROUPS.solid.color};">Solid (3)</button>
      <button type="button" class="flt-btn" onclick="setFiberLineagePreset('open')" data-tip="Select only lineages with ≥1 FIRE peak in this locus">Select open</button>
      <label><input type="checkbox" ${FIBER_OPEN_ONLY ? 'checked' : ''} onchange="toggleFiberOpenOnly(this.checked)"/> Open only</label>`;
  }

  if (!resMap) return;
  const hprcPks = r.fire?.pks || [];
  const hprcOn = FIBER_SELECTED.has('HPRC');
  const hprcTip = [
    'HPRC Rel. 2 Cohort (39 LCL donors / 78 haps)',
    hprcPks.length ? `${hprcPks.length} consensus FIRE peak${hprcPks.length === 1 ? '' : 's'} · ${r.fire.pa.toFixed(1)}% pooled open` : '0 consensus FIRE peaks in HPRC LCLs',
    'Click to toggle HPRC cohort track on/off',
  ].join('||');
  const chips = [];
  if (!FIBER_OPEN_ONLY || hprcPks.length > 0) {
    chips.push(`<button type="button" class="fiber-cell ${hprcPks.length ? 'is-open' : ''} ${hprcOn ? '' : 'is-off'}" data-grp="immune" style="--grp-col:${FIBER_GROUPS.cohort.color};" onclick="toggleFiberLineage('HPRC')" data-tip="${esc(hprcTip)}"><span class="fc-chk">&#10003;</span>HPRC (39) <span class="fc-cnt">${hprcPks.length ? hprcPks.length + ' pk' : '0'}</span></button>`);
  }

  let nOpenAll = 0;
  let nOpenSel = 0;
  let nSelLineages = 0;
  FIBER_LINEAGES.forEach(([id, shortLbl, fullLbl, desc, grp]) => {
    const pks = resMap[id] || [];
    const n = pks.length;
    const isOn = FIBER_SELECTED.has(id);
    if (n > 0) nOpenAll++;
    if (isOn) { nSelLineages++; if (n > 0) nOpenSel++; }
    if (FIBER_OPEN_ONLY && n === 0) return;
    const col = FIBER_GROUPS[grp]?.color || '#0f766e';
    const tipParts = [
      `${fullLbl} (${desc} · ${FIBER_GROUPS[grp]?.label || grp})`,
      n ? `${n} Fiber-seq FIRE peak${n === 1 ? '' : 's'} in locus` : '0 called FIRE peaks in locus',
    ];
    if (n) {
      pks.slice(0, 4).forEach((p, idx) => {
        tipParts.push(`Peak ${idx + 1}: ${r.chrom}:${p.chromStart.toLocaleString()}–${p.chromEnd.toLocaleString()} (${(p.chromEnd - p.chromStart).toLocaleString()} bp)`);
      });
      if (n > 4) tipParts.push(`+${n - 4} additional peaks`);
    }
    tipParts.push(isOn ? 'Status: Shown in Neighborhood & LTR tracks (click to hide)' : 'Status: Hidden (click to show in tracks)');
    chips.push(`<button type="button" class="fiber-cell ${n ? 'is-open' : ''} ${isOn ? '' : 'is-off'}" data-grp="${grp}" style="--grp-col:${col};" onclick="toggleFiberLineage('${esc(id)}')" data-tip="${esc(tipParts.join('||'))}"><span class="fc-chk">&#10003;</span>${esc(shortLbl)} <span class="fc-cnt">${n ? n + ' pk' : '0'}</span></button>`);
  });

  if (!chips.length) {
    chips.push(`<span class="note-line">0 lineages have a called FIRE peak inside this locus (uncheck "Open only" to inspect all 15 lineages).</span>`);
  }
  target.innerHTML = chips.join('') + `<div class="note-line" style="width:100%;margin-top:4px;font-size:11.5px;">Showing <strong>${nSelLineages}/${FIBER_LINEAGES.length}</strong> lineages${hprcOn ? ' + HPRC' : ''} &middot; Open in <strong>${nOpenSel}/${nSelLineages}</strong> selected (${nOpenAll}/${FIBER_LINEAGES.length} total) &middot; <a href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${esc(r.chrom)}:${Math.max(1, s - 500)}-${e + 500}&hubUrl=${encodeURIComponent(FIBER_HUB_URL)}" target="_blank" rel="noopener">View fibers in UCSC</a></div>`;
}

async function fetchLiveFiberSeqLineages(r) {
  const box = document.getElementById('fiberseq-lineage-box');
  if (!box || !r || !r.chrom || !r.chrom.startsWith('chr') || !r.start) return;
  const s = Math.max(0, r.start);
  const e = Math.max(s + 200, r.end || s + 200);
  const cacheKey = `${r.chrom}:${s}-${e}`;
  let resMap = FIBER_LINEAGE_CACHE.get(cacheKey);
  if (!resMap) {
    renderFiberSeqLineageChips(r); // draw toolbar immediately
    try {
      const trkList = FIBER_LINEAGES.map(x => x[5]).join(',');
      const url = `https://api.genome.ucsc.edu/getData/track?hubUrl=${encodeURIComponent(FIBER_HUB_URL)};genome=hg38;track=${trkList};chrom=${r.chrom};start=${s};end=${e}`;
      const json = await fetch(url).then(res => res.ok ? res.json() : null).catch(() => null);
      if (json) {
        resMap = {};
        FIBER_LINEAGES.forEach(([id, , , , , trk]) => {
          resMap[id] = Array.isArray(json[trk]) ? json[trk] : [];
        });
        if (FIBER_LINEAGE_CACHE.size > 60) FIBER_LINEAGE_CACHE.delete(FIBER_LINEAGE_CACHE.keys().next().value);
        FIBER_LINEAGE_CACHE.set(cacheKey, resMap);
      }
    } catch (_) {
      resMap = null;
    }
  }
  if (currentSheetUid !== r.uid) return;
  const target = document.getElementById('fiberseq-lineage-box');
  if (!target) return;
  if (!resMap) {
    target.innerHTML = `<span class="note-line">Live UCSC Fiber-seq Hub temporarily unreachable &middot; <a href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${esc(r.chrom)}:${s}-${e}&hubUrl=${encodeURIComponent(FIBER_HUB_URL)}" target="_blank" rel="noopener">Open in UCSC Fiber-seq Hub</a></span>`;
    return;
  }
  renderFiberSeqLineageChips(r);
}

function renderSingleRouteBlock(rt, pt, heading, colLabel, note) {
  if (!rt || !rt.n) return '';
  const n = rt.n;
  const rows = [
    ['Gag', 'AUG start', rt.gag || 0],
    ['Gag-Pro', '−1 frameshift', rt.gag_pro || 0],
    ['Gag-Pro-Pol', '−1/−1 frameshift', rt.gag_pro_pol || 0],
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
  return `<div class="sheet-sec"><h4>${heading}</h4>
    <div class="table-surface"><table>
      <thead><tr><th>Translation Route</th><th>Mechanism</th><th>${esc(colLabel)}</th></tr></thead>
      <tbody>${rows.map(([name, mech, cnt]) => {
        const pct = ((cnt / n) * 100).toFixed(1);
        return `<tr><td class="mono"><strong>${esc(name)}</strong></td><td class="note-line">${esc(mech)}</td><td class="mono"><strong>${cnt}</strong> / ${n} · ${pct}%</td></tr>`;
      }).join('')}</tbody>
    </table></div>
    ${note ? `<p class="note-line" style="margin-top:6px;">${esc(note)}</p>` : ''}</div>`;
}

function renderFrameshiftRoutesTable(rt, pt, x = null) {
  const foot = pt === 'Type 1'
    ? 'Pol has no AUG start codon and requires Gag-Pro-Pol frameshifting. Type 1 Δ292 deletes the canonical Env signal peptide and Rec exon 1, retaining only a theoretical Type 1 Env reading frame.'
    : 'Pol has no AUG start codon and is translated via Gag-Pro-Pol ribosomal frameshifting. Type 2 retains the canonical Env start/signal peptide and Rec exon 1.';
  let html = '';
  if (rt && rt.n) {
    html += renderSingleRouteBlock(
      rt, pt,
      `Canonical translation &amp; frameshift routes &middot; ${rt.n} single-copy provirus haplotype${rt.n === 1 ? '' : 's'}`,
      'Intact single-copy provirus haps',
      `Single-copy provirus haplotypes from the artifact-filtered 292-donor catalog. ${foot}`
    );
  }
  if (x?.routes_all_prv?.n && (!rt || x.routes_all_prv.n !== rt.n)) {
    html += renderSingleRouteBlock(
      x.routes_all_prv, pt,
      `Provirus-bearing haplotypes (single-copy + multi-copy) &middot; ${x.routes_all_prv.n} haplotypes`,
      'Intact provirus-bearing haps',
      `Counts each multi-copy haplotype (${x.routes_mc?.n || 0}) once if any retained proviral copy is intact.`
    );
  }
  if (x?.routes_s8?.n && (!rt || x.routes_s8.n !== rt.n || x.routes_s8.gag !== rt.gag)) {
    html += renderSingleRouteBlock(
      x.routes_s8, pt,
      `Copy-level proviral routes &middot; ${x.routes_s8.n} proviral copies`,
      'Intact proviral copies',
      'Copy-level denominator counting all retained proviral copies, including multiple copies per haplotype.'
    );
  }
  if (x?.frag_routes?.n) {
    html += renderSingleRouteBlock(
      x.frag_routes, pt,
      `Fragment &amp; remnant ORF routes &middot; ${x.frag_routes.n} haplotypes`,
      'Intact fragment/remnant haps',
      'Deletion-bearing provirus, LTR-bearing remnant, and internal-fragment haplotypes in the 292-donor series.'
    );
  }
  if (!html && x?.routes_non_s5?.n) {
    html += renderSingleRouteBlock(
      x.routes_non_s5, pt,
      `Canonical translation routes &middot; ${x.routes_non_s5.n} primary provirus rows`,
      'Intact primary rows',
      'Primary provirus rows outside the 99-locus 292-donor structural spectrum.'
    );
  }
  return html;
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
    Exo_endo_phos: 'Endonuclease (EN)', Exo_endo_phos_2: 'Endonuclease (EN)', Transposase_22: 'ORF1p RNA chaperone',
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

function classifyRetroClade(r, linkedOrfs) {
  const cls = r.raw?.cls || '';
  const rawFam = (r.raw?.fam || '').toUpperCase();
  const rawSub = (r.raw?.sub || '').toUpperCase();
  const rmClade = (r.raw?.rm424_clade || '').toUpperCase();
  const rmSub = (r.raw?.rm424_sub || '').toUpperCase();
  const isDiscovCand = rawFam === 'HERV_ORF_DISCOVERY' || rawSub === 'HERV_HMM_CANDIDATE' || rawFam === 'RT_CODING_RETROELEMENT' || rawSub === 'RVT_CANDIDATE';
  const fam = (isDiscovCand && rmClade) ? rmClade : rawFam;
  const sub = (isDiscovCand && rmSub) ? rmSub : rawSub;
  if (r.kind === 'hml2') return 'hml2';
  if (r.kind === 'locus' && r.raw?.rs === 'host_gene') return 'domesticated_host';
  if (r.kind === 'locus' && r.raw?.rs === 'solo_ltr' && !(linkedOrfs && linkedOrfs.length)) return 'sololtr_locus';
  if (fam === 'HERV_ORF_DISCOVERY' || sub === 'HERV_HMM_CANDIDATE' || fam === 'RT_CODING_RETROELEMENT' || sub === 'RVT_CANDIDATE') return 'other_rt';
  if (cls === 'NonLTR_Retrotransposon_LINE1' || fam === 'LINE-1' || sub.startsWith('L1')) return 'line1';
  if (fam.startsWith('HERV-K') || fam.startsWith('ERVK') || /^HML-?\d/.test(fam) || /^HML-?\d/.test(sub) || sub.startsWith('HERVK')) return 'beta_hervk';
  if (fam === 'HERV-L' || fam.startsWith('ERVL') || fam === 'MALR' || sub.startsWith('HERVL') || sub.startsWith('MLT') || sub.startsWith('THE1') || sub.startsWith('MST')) return 'spuma_hervl';
  if (fam === 'GYPSY' || cls === 'LTR_Retrotransposon_Metaviridae' || cls === 'Other_LTR_Retroelement') return 'metaviridae';
  if (cls === 'HERV_Retroviridae' || fam.startsWith('HERV') || fam.startsWith('ERV') || fam.startsWith('MER') || fam.startsWith('HARLEQUIN') || fam.startsWith('HUERS') || fam.startsWith('PRIMA')) return 'gamma_class1';
  return 'other_rt';
}

function formatBreakMechanism(brk) {
  if (!brk) return '';
  const lbl = String(brk.l || '').trim();
  if (brk.m === 'stop') return `Premature stop (${lbl})`;
  if (brk.m === 'stop_ext') return `Stop readthrough (${lbl})`;
  if (brk.m === 'fs') return `Frameshift (${lbl})`;
  if (brk.m === 'start') {
    const inner = lbl.replace(/^Start\s*\((.+)\)$/i, '$1');
    return `Start gain (${inner})`;
  }
  if (brk.m === 'start_loss') {
    const inner = lbl.replace(/^Start(?:\s+loss)?\s*\((.+)\)$/i, '$1');
    return `Start loss (${inner})`;
  }
  if (brk.m === 'del') return `Deletion (${lbl.replace(/^Del\s+/i, '')})`;
  if (brk.m === 'ins') return `Insertion (${lbl.replace(/^Ins\s+/i, '')})`;
  return lbl;
}

function describeNonHml2OrfBreak(oObj, nh, isNonRef = false) {
  if (!oObj) return { mode: 'none', frac: null, tag: '', tip: '', pctDisplay: 0, brk: null };
  const brk = oObj.brk || null;
  const basePct = Math.round((oObj.freq || 0) * 100);
  const resPct = nh > 0 ? Math.round(((oObj.n_res || 0) / nh) * 100) : 0;
  const isModalRestored = (oObj.n_res || 0) > 0 && (oObj.mod_aa || 0) > (oObj.ref_aa || 0) + 15;
  const pctDisplay = isModalRestored ? resPct : basePct;

  if (brk && brk.p != null && brk.o > 0) {
    const frac = Math.max(0.06, Math.min(0.94, brk.p / Math.max(1, brk.o)));
    const mech = formatBreakMechanism(brk);
    if (brk.d === 'restored') {
      if (isModalRestored) {
        const refPct = Math.max(1, 100 - resPct);
        return {
          mode: 'break', frac, brk, pctDisplay,
          tag: `${brk.l} (${refPct}% ref)`,
          tip: `${oObj.ft.toUpperCase()}: ${mech} in GRCh38 (${brk.v}) at AA ${brk.p} of ${brk.o} aa · reverted in ${oObj.n_res}/${nh} haplotypes (${resPct}%) restoring ${brk.o}-aa ORF (GRCh38 allele retains ${oObj.ref_aa} aa)`,
        };
      }
      return {
        mode: 'break', frac, brk, pctDisplay: basePct,
        tag: `${brk.l} (+${Math.max(1, resPct)}%)`,
        tip: `${oObj.ft.toUpperCase()}: ${mech} (${brk.v}) at AA ${brk.p} of ${brk.o} aa · extends ${oObj.ref_aa} aa → ${brk.o} aa in ${oObj.n_res}/${nh} haplotypes`,
      };
    }
    const lostPct = Math.max(1, Math.round((brk.af != null ? brk.af : Math.max(0, 1 - (oObj.freq || 0))) * 100));
    return {
      mode: 'break', frac, brk, pctDisplay: basePct,
      tag: `${brk.l} (${lostPct}%)`,
      tip: `${oObj.ft.toUpperCase()}: ${mech} (${brk.v}) at AA ${brk.p} of ${brk.o} aa · disrupts GRCh38 ${oObj.ref_aa}-aa ORF in ~${lostPct}% of haplotypes`,
    };
  }

  if (isModalRestored && oObj.ref_aa > 0 && oObj.mod_aa > oObj.ref_aa + 15) {
    const frac = Math.max(0.08, Math.min(0.92, oObj.ref_aa / Math.max(1, oObj.mod_aa)));
    return {
      mode: 'len_break', frac, brk: null, pctDisplay: resPct,
      tag: `Ref ${oObj.ref_aa}→${oObj.mod_aa}aa`,
      tip: `${oObj.ft.toUpperCase()}: GRCh38 retains ${oObj.ref_aa} aa vs. restored ${oObj.mod_aa} aa ORF in ${oObj.n_res}/${nh} haplotypes (${resPct}%)`,
    };
  }
  if ((oObj.n_res || 0) > 0) {
    return {
      mode: 'res_note', frac: null, brk: null, pctDisplay,
      tag: isNonRef && (oObj.ref_aa || 0) === 0 ? `Carrier (${oObj.n_res})` : `Restored (${oObj.n_res})`,
      tip: isNonRef && (oObj.ref_aa || 0) === 0
        ? `${oObj.ft.toUpperCase()}: Non-reference insertion carrying ${oObj.mod_aa || oObj.max_aa} aa ORF in ${oObj.n_res}/${nh} haplotypes`
        : `${oObj.ft.toUpperCase()}: Restored to ${oObj.mod_aa || oObj.max_aa} aa in ${oObj.n_res}/${nh} haplotypes`,
    };
  }
  return { mode: 'solid', frac: null, brk: null, pctDisplay: basePct, tag: '', tip: '' };
}

function getConsProfile(r) {
  if (typeof DB === 'undefined' || !DB?.consProfiles?.loci || !r) return null;
  const loci = DB.consProfiles.loci;
  const x = r.raw || r;
  if (x.rs === 'empty_site' || x.rs === 'ABSENT' || x.et === 'empty_site') return null;
  const cands = [x.id, x.locus_id, x.lid, r.tandem?.locus_id].filter(Boolean);
  for (const k of cands) { if (loci[k]) return loci[k]; }
  return null;
}

function getLocusTsd(r, prof) {
  const isValidTsd = s => s && !/^(\.|NA|NONE|NULL|—|-)$/i.test(String(s).trim());
  const formatRawTsd = (rawStr, mmOverride) => {
    const clean = String(rawStr).trim();
    const parts = clean.split(/[\/|,;\s]+/).filter(Boolean);
    if (parts.length >= 2) {
      if (!isValidTsd(parts[0]) || !isValidTsd(parts[1]) || parts[0].length < 4 || parts[1].length < 4) return null;
      const same = parts[0].toUpperCase() === parts[1].toUpperCase();
      const mm = mmOverride ?? (same ? 0 : 1);
      return {
        s5: parts[0], s3: parts[1], len: parts[0].length, mm,
        text: same ? `${parts[0]} (${parts[0].length} bp exact)` : `${parts[0]} / ${parts[1]} (${parts[0].length} bp${mm != null ? `, ${mm} mm` : ''})`,
      };
    }
    if (!isValidTsd(clean)) return null;
    const isSeq = clean.length >= 4 && /^[ACGTacgt]+$/.test(clean);
    const mm = mmOverride ?? 0;
    return {
      s5: clean, s3: clean, len: clean.length, mm,
      text: `${clean}${isSeq ? ` (${clean.length} bp${mm ? `, ${mm} mm` : ' exact'})` : ''}`,
    };
  };
  if (r?.kind === 'tandem_herv' && isValidTsd(r.raw?.ref_tsd)) {
    return formatRawTsd(r.raw.ref_tsd, r.raw.ref_tsd_mm ?? 0);
  }
  const p = prof || getConsProfile(r);
  if (Array.isArray(p?.tsd) && p.tsd.length >= 4) {
    const [s5, s3, len, mm, status] = p.tsd;
    const same = !mm || s5 === s3;
    return {
      s5, s3, len, mm: mm || 0, status: status || (mm ? `${mm}mm` : 'exact'),
      text: same ? `${s5} (${len} bp exact)` : `${s5} / ${s3} (${len} bp, ${mm} mm)`,
    };
  }
  const x = r?.raw || {};
  const t = r?.tandem || (r?.kind === 'tandem_herv' ? x : null);
  const rawStr = [x.tsd, t?.ref_tsd, x.sl?.tsd, (x.r754 && isValidTsd(x.r754.tsd5) && isValidTsd(x.r754.tsd3)) ? `${x.r754.tsd5}/${x.r754.tsd3}` : ''].find(isValidTsd) || '';
  if (rawStr) {
    const mm = t?.ref_tsd === rawStr ? (t.ref_tsd_mm ?? null) : null;
    return formatRawTsd(rawStr, mm);
  }
  return null;
}

function formatTsdKvRow(r, prof) {
  const tsd = getLocusTsd(r, prof);
  if (!tsd) return `<dt>Target-site dup (TSD)</dt><dd><span class="note-line">Not resolved</span></dd>`;
  return `<dt>Target-site dup (TSD)</dt><dd class="mono">${esc(tsd.text)}</dd>`;
}

function fmtConsBreakShort(b) {
  if (!Array.isArray(b)) return '';
  const [kind, aa, lbl] = b;
  if (kind === 'stop') return String(lbl || `Stop@${aa}`).split(' ')[0];
  if (kind === 'fs') return `FS@${aa}${lbl ? ` (${lbl})` : ''}`;
  if (kind === 'start') return `Start lost${lbl ? ` (${lbl})` : ''}`;
  if (kind === 'del') return `Del@${aa}${lbl ? ` (${lbl})` : ''}`;
  return String(lbl || `${kind}@${aa}`);
}

function fmtConsBreakTiny(b) {
  if (!Array.isArray(b)) return '';
  const [kind, aa, lbl] = b;
  if (kind === 'stop') return String(lbl || `Stop@${aa}`).split(' ')[0];
  if (kind === 'fs') return `FS@${aa}`;
  if (kind === 'start') return 'Start';
  return `${kind}@${aa}`;
}

function formatConsGeneBreaksInline(gbEntry, maxShow = 3, retFrac = null) {
  if (!gbEntry) return '';
  const list = Array.isArray(gbEntry.b) ? gbEntry.b : [];
  if (list.length) {
    const shown = list.slice(0, maxShow).map(fmtConsBreakShort).join(', ');
    return list.length > maxShow ? `${shown} (+${list.length - maxShow} more)` : shown;
  }
  if ((gbEntry.cov || 0) < 10) {
    if (retFrac != null && retFrac >= 0.25) return 'Divergent / unaligned ORF in GRCh38 (0% coding cov; DNA retained)';
    return 'Deleted / absent in GRCh38';
  }
  if ((gbEntry.cov || 0) >= 80 && !gbEntry.ns && !gbEntry.nf && !gbEntry.nst) return '0 stops / 0 FS in GRCh38';
  return '';
}

function renderTeBreaksDetails(p, chrom, cons) {
  if (!p?.gb) return '';
  // If Dfam 4.0 shares a single fused Pro-Pol ORF (identical coords, e.g. HERV17-int), avoid duplicating rows/ticks
  const fusedProPol = Boolean(cons?.genes?.pro && cons?.genes?.pol && cons.genes.pro.s === cons.genes.pol.s && cons.genes.pro.e === cons.genes.pol.e);
  const order = p.kind === 'l1' ? ['orf1p', 'orf2p'] : (fusedProPol ? ['gag', 'pol', 'env'] : ['gag', 'pro', 'pol', 'env']);
  const pretty = { gag: 'Gag', pro: 'Pro', pol: fusedProPol ? 'Pro-Pol' : 'Pol', env: 'Env', orf1p: 'ORF1p', orf2p: 'ORF2p' };
  const clen = Math.max(1, p.clen || cons?.len || 1);
  const gLen = cons?.len || clen;
  const gShift = (p.kind === 'l1' && p.gref === 'L1.3' && clen > gLen) ? (clen - gLen) : 0;
  const gToC = pos => Math.max(0, Math.min(clen, (pos * (p.kind === 'l1' && p.gref === 'L1.3' ? 1 : (clen / gLen))) + gShift));
  const rows = [];
  const summaryBits = [];
  order.forEach(g => {
    const e = p.gb[g];
    if (!e) return;
    const list = Array.isArray(e.b) ? e.b : [];
    const gm = cons?.genes?.[g];
    const gLbl = pretty[g] || g.toUpperCase();
    if (list.length) {
      summaryBits.push(`<strong>${gLbl}</strong> (${list.length}): ${list.slice(0, 4).map(b => esc(fmtConsBreakShort(b))).join(', ')}${list.length > 4 ? ` +${list.length - 4} more` : ''}`);
      list.forEach(b => rows.push({ gLbl, kind: b[0], aa: b[1], lbl: b[2], gpos: b[3], totAa: e.aa || gm?.aa || 0 }));
    } else if ((e.cov || 0) >= 80 && !e.ns && !e.nf && !e.nst) {
      summaryBits.push(`<strong style="color:#065f46;">${gLbl}</strong>: intact vs. consensus (0 stops, 0 FS)`);
    } else if ((e.cov || 0) < 10) {
      let dnaRetFrac = 0;
      if (gm && gm.e > gm.s && Array.isArray(p.cov)) {
        const cs0 = gToC(gm.s), cs1 = gToC(gm.e);
        const retBp = intersectIntervals(p.cov, cs0, cs1).reduce((a, [s, en]) => a + (en - s), 0);
        dnaRetFrac = retBp / Math.max(1, cs1 - cs0);
      }
      if (dnaRetFrac >= 0.25) {
        summaryBits.push(`<span style="color:#475569;"><strong>${gLbl}</strong>: divergent / unaligned ORF (0% coding cov; ${Math.round(dnaRetFrac * 100)}% DNA retained)</span>`);
      } else {
        summaryBits.push(`<span style="color:#7f1d1d;"><strong>${gLbl}</strong>: deleted (${(e.cov || 0).toFixed(0)}% cov)</span>`);
      }
    }
  });
  if (!summaryBits.length && !rows.length) return '';
  const inline = summaryBits.length
    ? `<div class="note-line" style="font-size:11px;margin-top:3px;line-height:1.45;"><strong>GRCh38 breaks vs. ${esc(p.gref || p.cons || 'consensus')}:</strong> ${summaryBits.join(' &middot; ')}</div>`
    : '';
  if (!rows.length) return inline;
  const kindName = { stop: 'Premature stop', fs: 'Frameshift', start: 'Start lost', del: 'Deletion' };
  const tbl = `<details class="depth-details" style="margin-top:5px;"${rows.length <= 5 ? ' open' : ''}>
    <summary>${rows.length === 1 ? '1' : 'All ' + rows.length} GRCh38 consensus-aligned break${rows.length === 1 ? '' : 's'} (AA &amp; GRCh38 coords)</summary>
    <div class="table-surface" style="margin-top:4px;"><table>
      <colgroup><col style="width:11%" /><col style="width:22%" /><col style="width:15%" /><col style="width:24%" /><col style="width:28%" /></colgroup>
      <thead><tr><th>Gene</th><th>Type</th><th>AA pos</th><th>Change vs. ${esc(p.gref || p.cons || 'consensus')}</th><th>GRCh38 pos</th></tr></thead>
      <tbody>${rows.map(rw => `<tr>
        <td class="mono"><strong>${esc(rw.gLbl)}</strong></td>
        <td>${esc(kindName[rw.kind] || rw.kind)}</td>
        <td class="mono">${rw.aa}${rw.totAa ? ` / ${rw.totAa}` : ''}</td>
        <td class="mono">${esc(rw.lbl || rw.kind)}</td>
        <td class="mono" style="white-space:nowrap;">${rw.gpos ? `${esc(chrom || '')}:${Number(rw.gpos).toLocaleString()}` : '—'}</td>
      </tr>`).join('')}</tbody>
    </table></div>
  </details>`;
  return inline + tbl;
}

function intersectIntervals(ivs, a, b) {
  const out = [];
  if (!Array.isArray(ivs) || b <= a) return out;
  for (const [s, e] of ivs) {
    const oa = Math.max(a, s);
    const ob = Math.min(b, e);
    if (ob > oa) out.push([oa, ob]);
  }
  return out;
}

function complementIntervals(ivs, a, b, minGap = 60) {
  const out = [];
  let cur = a;
  for (const [s, e] of intersectIntervals(ivs, a, b).sort((x, y) => x[0] - y[0])) {
    if (s - cur >= minGap) out.push([cur, s]);
    cur = Math.max(cur, e);
  }
  if (b - cur >= minGap) out.push([cur, b]);
  return out;
}

function renderTeConsensusSchematicSvg(r, p, linkedOrfs, l1, opts = {}) {
  if (!p || !Array.isArray(p.cov) || !p.cov.length) return '';
  const consMap = (typeof DB !== 'undefined' && DB?.consProfiles?.cons) || {};
  const cons = consMap[p.cons] || consMap[p.gref] || null;
  const x = r?.raw || {};
  const chrom = opts.chrom || r?.chrom || x.c || '';
  const isChm = Boolean(p.chm13 || opts.isChm);
  const canZoomLtr = Boolean(!isChm && chrom && chrom.startsWith('chr') && (p.ps || r?.start || 0) > 0 && opts.allowZoom !== false);
  const tsd = getLocusTsd(r, p);
  const clen = Math.max(1, p.clen || cons?.len || 1);
  const retainedBp = p.ret || p.cov.reduce((a, [s, e]) => a + Math.max(0, e - s), 0);
  const covBp = p.cov.reduce((a, [s, e]) => a + Math.max(0, e - s), 0);
  const retPct = Math.min(100, (covBp / clen) * 100).toFixed(1);
  const dels = Array.isArray(p.dels) ? p.dels : [];
  const ins = Array.isArray(p.ins) ? p.ins : [];
  const spanBp = (p.ps > 0 && p.pe > p.ps) ? (p.pe - p.ps + 1) : ((r?.end || 0) - (r?.start || 0));

  // Solo-LTR consensus-scaled schematic
  if (p.kind === 'solo_ltr') {
    const plotX = 56, plotW = 428;
    const xC = pos => plotX + (Math.max(0, Math.min(clen, pos)) / clen) * plotW;
    let body = `<rect x="${plotX}" y="26" width="${plotW}" height="24" rx="1" fill="#fff5f5" stroke="#b91c1c" stroke-width="1" stroke-dasharray="3,2"/>`;
    p.cov.forEach(([a, b]) => {
      const sx = xC(a), sw = Math.max(2, xC(b) - sx);
      body += `<rect x="${sx.toFixed(1)}" y="26" width="${sw.toFixed(1)}" height="24" rx="0.8" fill="#334155"/>`;
    });
    const tsdL = tsd ? `<text x="52" y="41" text-anchor="end" font-size="7.4" font-family="Menlo,Consolas,monospace" fill="#1e293b">${esc(tsd.s5.slice(0, 10))}</text><text x="52" y="31" text-anchor="end" font-size="6.4" fill="#64748b">5' TSD</text>` : `<rect x="4" y="29" width="46" height="18" rx="1" fill="#f1f5f9"/><text x="27" y="41" text-anchor="middle" font-size="7.5" fill="#64748b">5' flank</text>`;
    const tsdR = tsd ? `<text x="488" y="41" text-anchor="start" font-size="7.4" font-family="Menlo,Consolas,monospace" fill="#1e293b">${esc(tsd.s3.slice(0, 10))}</text><text x="488" y="31" text-anchor="start" font-size="6.4" fill="#64748b">3' TSD</text>` : `<rect x="490" y="29" width="46" height="18" rx="1" fill="#f1f5f9"/><text x="513" y="41" text-anchor="middle" font-size="7.5" fill="#64748b">3' flank</text>`;
    const freqStr = opts.subtitleExtra ? opts.subtitleExtra : (x.nh > 0 ? `${((exactFreq(x.np, x.nh, x.pf) ?? 0) * 100).toFixed(1)}% (${x.np}/${x.nh} haps)` : 'Present in GRCh38');
    const allowSoloZoom = canZoomLtr && !(opts.isTandemUnit && !opts.catLtr5 && !opts.catLtr3);
    const zoomBtn = allowSoloZoom ? `<div class="link-bar" style="margin-top:6px;"><span class="note-line">Inspect regulatory motifs:</span><button type="button" class="act-link" onclick="zoomLtrTfbs('solo')">Zoom into LTR TFBS &amp; ENCODE cCREs</button></div><div id="ltr-zoom-host" style="display:none;"></div>` : '';
    const soloHeading = opts.heading || `Solo-LTR consensus alignment (${esc(p.sub || x.sub || 'LTR')})`;
    const soloLegend = opts.isTandemUnit ? 'Repeat DNA retained' : 'LTR DNA retained';
    return `<div class="sheet-sec"><h4>${soloHeading}</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 72" width="100%" style="display:block;">
        <text x="2" y="13" font-size="9.5" font-weight="600" fill="#4d4d4d">${esc(p.sub || x.sub || 'LTR')} · ${covBp.toLocaleString()}/${clen.toLocaleString()} bp retained (${retPct}%)${p.div != null ? ` · ${p.div}% div` : ''} · ${esc(freqStr)}</text>
        ${tsdL}
        <g ${allowSoloZoom ? 'style="cursor:pointer" onclick="zoomLtrTfbs(\'solo\')"' : ''}><title>${esc(p.sub)}: ${covBp}/${clen} bp retained (${retPct}%)</title>${body}<text x="${plotX + plotW / 2}" y="41" text-anchor="middle" font-size="8.6" font-weight="600" fill="#ffffff" stroke="#1e293b" stroke-width="2" paint-order="stroke">${esc(p.sub)} · ${covBp}/${clen} bp (${retPct}%)</text></g>
        ${tsdR}
        <text x="${plotX}" y="61" font-size="7" font-family="Menlo,Consolas,monospace" fill="#64748b">1 bp</text>
        <text x="${plotX + plotW}" y="61" text-anchor="end" font-size="7" font-family="Menlo,Consolas,monospace" fill="#64748b">${clen.toLocaleString()} bp</text>
        <text x="270" y="61" text-anchor="middle" font-size="7.3" fill="#64748b"><tspan fill="#334155">&#9632;</tspan> ${soloLegend} &nbsp; <tspan fill="#b91c1c">&#9634;</tspan> deleted / truncated</text>
      </svg>${tsd ? `<div class="note-line" style="font-size:11px;margin-top:3px;"><strong>Flanking TSD:</strong> <span class="mono">${esc(tsd.text)}</span></div>` : ''}${zoomBtn}</div></div>`;
  }

  const isL1 = p.kind === 'l1';
  const ltrW = isL1 ? 0 : 48;
  const polyAW = isL1 ? 30 : 0;
  const padL = 6, padR = 6;
  const intX = padL + ltrW;
  const intW = 540 - padL - padR - (isL1 ? polyAW : 2 * ltrW);
  const xC = pos => intX + (Math.max(0, Math.min(clen, pos)) / clen) * intW;

  // For L1PA3 (6,330 bp) vs L1.3 (6,059 bp), extra 5' UTR length sits at the 5' end; anchor L1.3 genes to the 3' end.
  const gLen = cons?.len || clen;
  const gShift = (isL1 && p.gref === 'L1.3' && clen > gLen) ? (clen - gLen) : 0;
  const gToC = pos => Math.max(0, Math.min(clen, (pos * (isL1 && p.gref === 'L1.3' ? 1 : (clen / gLen))) + gShift));

  const byFt = {};
  (linkedOrfs || []).forEach(o => {
    const k = o.ft;
    if (!byFt[k] || (o.freq || 0) > (byFt[k].freq || 0)) byFt[k] = o;
  });
  const defaultNh = chrom === 'chrX' ? 561 : (chrom === 'chrY' ? 190 : 754);
  const locusNh = getOrfVerifiedNh(linkedOrfs && linkedOrfs[0]) || (x.nh > 0 ? x.nh : defaultNh);
  const fillOfPct = pct => pct >= 75 ? '#0b57a4' : (pct >= 20 ? '#945200' : (pct > 0 ? '#5c6670' : '#cbd5e1'));

  // Non-overlapping 3-lane top label queue for exact break markers
  const pendingLbls = [];
  const queueLbl = (bx, text, isStop, dy = 0) => {
    pendingLbls.push({ bx, text, isStop, dy, estW: Math.max(24, text.length * 4.2 + 5) });
  };
  const renderQueuedLbls = () => {
    pendingLbls.sort((a, b) => a.bx - b.bx);
    const laneRight = [-999, -999, -999];
    const laneY = [27, 17, 7];
    let out = '';
    for (const it of pendingLbls) {
      const lx = Math.max(intX + it.estW / 2, Math.min(intX + intW - it.estW / 2, it.bx));
      const left = lx - it.estW / 2;
      let lane = 0;
      if (left < laneRight[0] + 3) {
        lane = (left >= laneRight[1] + 3) ? 1 : 2;
      }
      laneRight[lane] = lx + it.estW / 2;
      const ly = laneY[lane];
      const ty = 34 + (it.dy || 0);
      if (lane > 0 || (it.dy || 0) > 0) {
        out += `<line x1="${it.bx.toFixed(1)}" y1="${(ly + 1.8).toFixed(1)}" x2="${it.bx.toFixed(1)}" y2="${ty.toFixed(1)}" stroke="#b91c1c" stroke-width="0.65" stroke-dasharray="1.4,1.4" opacity="0.6"/>`;
      }
      out += `<text x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" font-size="7" font-weight="700" fill="${it.isStop ? '#991b1b' : '#b45309'}" stroke="#ffffff" stroke-width="2.4" stroke-linejoin="round" paint-order="stroke">${esc(it.text)}</text>`;
    }
    return out;
  };

  // Single unified track (y=36..58): continuous retained genomic DNA & deletions backbone (shows UTRs/spacers/broken DNA)
  let row1Bg = `<rect x="${intX}" y="41" width="${intW}" height="12" rx="1" fill="#fff5f5" stroke="#fca5a5" stroke-width="0.7" stroke-dasharray="2.5,1.5"/>`;
  p.cov.forEach(([a, b]) => {
    const sx = xC(a), sw = Math.max(1.5, xC(b) - sx);
    const tip = `DNA retained in genome||${esc(p.cons || p.sub)}: ${a.toLocaleString()}–${b.toLocaleString()} bp (${(b - a).toLocaleString()} bp)`;
    row1Bg += `<g data-tip="${tip}"><title>${tip.replace(/\|\|/g, ' · ')}</title><rect x="${sx.toFixed(1)}" y="41" width="${sw.toFixed(1)}" height="12" rx="0.8" fill="#cbd5e1" stroke="#64748b" stroke-width="0.6"/></g>`;
  });
  dels.forEach(([da, db]) => {
    const dx = xC(da), dw = Math.max(2.5, xC(db) - dx);
    const tip = `Deleted from genome||Missing −${(db - da).toLocaleString()} bp (${da.toLocaleString()}–${db.toLocaleString()} bp)`;
    row1Bg += `<g data-tip="${tip}"><title>${tip.replace(/\|\|/g, ' · ')}</title><rect x="${dx.toFixed(1)}" y="41" width="${dw.toFixed(1)}" height="12" rx="0.6" fill="#fff5f5" stroke="#b91c1c" stroke-width="0.85" stroke-dasharray="2.5,1.5"/>${dw >= 7 ? `<line x1="${(dx + 1.5).toFixed(1)}" y1="51.5" x2="${(dx + dw - 1.5).toFixed(1)}" y2="42.5" stroke="#b91c1c" stroke-width="0.75" opacity="0.6"/>` : ''}</g>`;
  });

  // Gene / ORF boxes positioned at exact Dfam 4.0 / L1.3 consensus coordinates
  const fusedProPol = Boolean(cons?.genes?.pro && cons?.genes?.pol && cons.genes.pro.s === cons.genes.pol.s && cons.genes.pro.e === cons.genes.pol.e);
  const geneOrder = isL1 ? ['orf1p', 'orf2p'] : (fusedProPol ? ['gag', 'pol', 'env'] : ['gag', 'pro', 'pol', 'env']);
  const prettyName = { gag: 'Gag', pro: 'Pro', pol: fusedProPol ? 'Pro-Pol' : 'Pol', env: 'Env', orf1p: 'ORF1p', orf2p: 'ORF2p' };
  const activeGenes = geneOrder.filter(g => cons?.genes?.[g] && cons.genes[g].e > cons.genes[g].s);
  let geneBoxSvg = '', geneTxtSvg = '';
  let prevRight = -999;
  let prevDy = 0;

  activeGenes.forEach(g => {
    const gm = cons.genes[g];
    const cs0 = gToC(gm.s), cs1 = gToC(gm.e);
    const gx0 = xC(cs0), gx1 = xC(cs1);
    const gw = Math.max(10, gx1 - gx0);
    const gcx = gx0 + gw / 2;
    let dy = 0;
    if (gx0 < prevRight + 4) {
      dy = prevDy === 0 ? 4 : (prevDy === 4 ? -4 : 0);
    }
    prevRight = gx1;
    prevDy = dy;

    const retSubs = intersectIntervals(p.cov, cs0, cs1);
    const delSubs = complementIntervals(p.cov, cs0, cs1, 60);
    const retLen = retSubs.reduce((a, [s, e]) => a + (e - s), 0);
    const retFrac = retLen / Math.max(1, cs1 - cs0);

    const l1Ev = (isL1 && l1) ? getEffectiveL1Orf(l1, x, g === 'orf1p' ? 'orf1' : 'orf2', linkedOrfs, locusNh) : null;
    const oObj = l1Ev?.oObj || (isL1
      ? (g === 'orf1p' ? byFt.orf1p : (byFt.orf2p || byFt.pol || byFt.orf2p_en))
      : byFt[g]);
    const nh = oObj ? getOrfVerifiedNh(oObj) : null;
    const oInfo = oObj ? describeNonHml2OrfBreak(oObj, nh) : null;
    const oProf = l1Ev ? l1Ev.oProf : (oObj ? getOrfLengthProfile(oObj) : null);
    const gb = p.gb?.[g] || null;
    const brks = Array.isArray(gb?.b) ? gb.b : [];

    let pInt = 0;
    let isRefIntactOnly = false;
    if (oProf?.isMixedFull && oProf.nFull > 0 && (l1Ev?.nh || nh || locusNh) > 0) {
      pInt = Number(fmtPctSmart((oProf.nFull / (l1Ev?.nh || nh || locusNh)) * 100));
    } else if (l1Ev) {
      pInt = Number(fmtPctSmart(l1Ev.pct));
    } else if (oObj && oInfo) {
      pInt = oInfo.pctDisplay;
    } else if (gm.intact && gb && (gb.cov || 0) >= 85 && !gb.ns && !gb.nf && !gb.nst && !isChm) {
      pInt = 100;
      isRefIntactOnly = true;
    }

    let box = '';
    const by = 36, bh = 22;
    // 1) Deleted intervals inside canonical gene span (hollow red-dashed)
    delSubs.forEach(([da, db]) => {
      const dx = xC(da), dw = Math.max(3, xC(db) - dx);
      box += `<rect x="${dx.toFixed(1)}" y="${by}" width="${dw.toFixed(1)}" height="${bh}" rx="0.8" fill="#fff5f5" stroke="#b91c1c" stroke-width="0.9" stroke-dasharray="2.5,1.5"/>`;
      if (dw >= 7) {
        box += `<line x1="${(dx + 1.5).toFixed(1)}" y1="${by + bh - 2}" x2="${(dx + dw - 1.5).toFixed(1)}" y2="${by + 2}" stroke="#b91c1c" stroke-width="0.7" opacity="0.45"/>`;
      }
    });
    // 2) Retained genomic DNA intervals (ALWAYS solid slate #cbd5e1 when broken/non-coding, so it visibly exists in the genome!)
    const isFullCoding = pInt > 0 && !(oProf && (oProf.isFragment || oProf.isPartial));
    const retFill = isFullCoding ? fillOfPct(pInt) : '#cbd5e1';
    const retStroke = isFullCoding ? '#1e3a5f' : '#475569';
    retSubs.forEach(([ra, rb]) => {
      const rx = xC(ra), rw = Math.max(2, xC(rb) - rx);
      box += `<rect x="${rx.toFixed(1)}" y="${by}" width="${rw.toFixed(1)}" height="${bh}" rx="0.8" fill="${retFill}" stroke="${retStroke}" stroke-width="0.75"/>`;
    });
    // 3) Partial ORF overlay only (short internal-ATG domain fragments stay solid slate as broken/non-coding DNA)
    if (oProf && oProf.isPartial && pInt > 0 && retSubs.length) {
      const ovCol = '#d97706';
      const ovStroke = '#92400e';
      const [ra, rb] = retSubs[0];
      const rx = xC(ra);
      const maxRw = Math.max(6, xC(rb) - rx);
      const fracW = Math.max(6, Math.min(maxRw, (oProf.pctCanon / 100) * gw));
      box += `<rect x="${rx.toFixed(1)}" y="${by}" width="${fracW.toFixed(1)}" height="${bh}" rx="0.8" fill="${ovCol}" opacity="0.55"/>`;
      box += `<line x1="${(rx + fracW).toFixed(1)}" y1="${by - 1}" x2="${(rx + fracW).toFixed(1)}" y2="${by + bh + 1}" stroke="${ovStroke}" stroke-width="1.2" stroke-dasharray="2,1.5"/>`;
    }

    // 4) Exact GRCh38 break ticks from p.gb[g].b
    const totAa = gb?.aa || gm.aa || Math.max(1, Math.round((gm.e - gm.s) / 3));
    if (brks.length) {
      brks.forEach((b, idx) => {
        const [kind, aa] = b;
        const bx = gx0 + Math.max(0.03, Math.min(0.97, (aa - 0.5) / totAa)) * gw;
        const col = kind === 'stop' ? '#991b1b' : (kind === 'fs' ? '#b45309' : '#7f1d1d');
        box += `<line x1="${bx.toFixed(1)}" y1="${by - 2}" x2="${bx.toFixed(1)}" y2="${by + bh + 2}" stroke="${col}" stroke-width="${idx === 0 ? 1.6 : 1.15}"/>`;
        if (kind === 'stop') {
          box += `<polygon points="${bx.toFixed(1)},${by - 3.6} ${(bx + 2.1).toFixed(1)},${by - 1.4} ${bx.toFixed(1)},${by + 0.8} ${(bx - 2.1).toFixed(1)},${by - 1.4}" fill="${col}"/>`;
        }
        const maxShow = gw >= 120 ? 2 : (gw >= 55 ? 1 : 0);
        if (idx < maxShow) {
          const suffix = (idx === maxShow - 1 && brks.length > maxShow) ? ` +${brks.length - maxShow}` : '';
          queueLbl(bx, fmtConsBreakTiny(b) + suffix, kind === 'stop', dy);
        }
      });
    } else if (oObj?.brk && oInfo?.frac != null) {
      const bx = gx0 + Math.max(0.04, Math.min(0.96, oInfo.frac)) * gw;
      box += `<line x1="${bx.toFixed(1)}" y1="${by - 2}" x2="${bx.toFixed(1)}" y2="${by + bh + 2}" stroke="#991b1b" stroke-width="1.6"/>`;
      if (gw >= 45) queueLbl(bx, oInfo.tag || 'Break', true, dy);
    } else if (oProf && oProf.isPartial && pInt > 0 && gw >= 48) {
      queueLbl(gcx, `Trunc ${oProf.pctCanon}%`, false, dy);
    }

    // Label text — pick the longest candidate that fits comfortably inside gw without overflowing neighbors
    const nm = prettyName[g] || g.toUpperCase();
    const fSize = gw >= 64 ? 8.0 : (gw >= 42 ? 7.0 : (gw >= 22 ? 6.2 : 5.6));
    const pickFit = (cands) => {
      const charW = fSize * 0.68;
      for (const c of cands) {
        if (c.length * charW <= gw - 4) return c;
      }
      return gw >= 12 ? nm : '';
    };
    const pStr = fmtPctSmart(pInt);
    let txt = nm;
    if (retFrac < 0.08) {
      txt = pickFit([`${nm} del`, nm]);
    } else if (oProf && oProf.isPartial && pInt > 0) {
      txt = pickFit([`${nm} ${oProf.aa}aa (part. ${pStr}%)`, `${nm} part. ${pStr}%`, `${nm} part.`, nm]);
    } else if (oProf && oProf.isFragment) {
      txt = pickFit([`${nm} 0%`, nm]);
    } else if (isRefIntactOnly) {
      txt = pickFit([`${nm} ${totAa}aa (ref OK)`, `${nm} OK`, nm]);
    } else if (pInt > 0) {
      txt = pickFit([`${nm} ${pStr}%`, nm]);
    } else if (gm.intact === false && !brks.length) {
      txt = pickFit([`${nm} (DNA)`, nm]);
    } else if (brks.length) {
      txt = !(x.nh > 0 || (linkedOrfs && linkedOrfs.length) || l1)
        ? pickFit([`${nm} disrupted`, `${nm} disr.`, nm])
        : pickFit([`${nm} 0%`, nm]);
    } else {
      txt = !(x.nh > 0 || (linkedOrfs && linkedOrfs.length) || l1)
        ? pickFit([`${nm} (DNA)`, nm])
        : pickFit([`${nm} 0%`, nm]);
    }
    const tipLines = [
      `${nm} (${Math.round(retFrac * 100)}% DNA retained in genome; consensus ${gm.s.toLocaleString()}–${gm.e.toLocaleString()} bp, ${gm.aa} aa)`,
      l1Ev
        ? (l1Ev.isStub
          ? `No canonical ORF (${l1Ev.aa}/${l1Ev.canon} aa internal-ATG Pfam stub in ${l1Ev.text} haps, ${pInt}%; not intact)`
          : `HPRC LINE-1 ORF: ${l1Ev.text} (${pInt}%, ${l1Ev.aa}/${l1Ev.canon} aa${l1Ev.isPartial ? ' · partial/truncated ORF' : ' · full-length'})`)
        : (oObj
          ? (oProf?.isFragment
            ? `No canonical ORF (${oProf.aa}/${oProf.canon} aa internal-ATG Pfam stub in ${oObj.n_int}/${nh || locusNh} haps, ${pInt}%; not intact)`
            : `HPRC Pfam ORF: ${oObj.n_int}/${nh || locusNh} (${pInt}%)${oProf?.isPartial ? ' · partial/truncated ORF' : ''}`)
          : (isRefIntactOnly ? 'Intact ORF in GRCh38 (0 stops, 0 FS)' : 'No intact coding ORF scored')),
      brks.length ? `GRCh38 breaks (${brks.length}): ${brks.slice(0, 6).map(fmtConsBreakShort).join(', ')}${brks.length > 6 ? ` +${brks.length - 6} more` : ''}` : (gm.intact === false ? `Note: Dfam 4.0 ${p.gref || p.cons} consensus ${nm} itself lacks a continuous ORF` : ''),
      delSubs.length ? `Deleted inside ${nm}: ${delSubs.map(([a, b]) => `${Math.round(a)}–${Math.round(b)} bp`).join(', ')}` : '',
    ].filter(Boolean).join('||');
    const solidDarkBg = isFullCoding && retFrac >= 0.85 && !delSubs.length;
    const txtCol = retFrac < 0.08 ? '#991b1b' : (solidDarkBg ? '#ffffff' : '#0f172a');
    const halo = solidDarkBg
      ? ` stroke="${retFill}" stroke-width="2.6" stroke-linejoin="round" paint-order="stroke"`
      : ' stroke="#ffffff" stroke-width="2.6" stroke-linejoin="round" paint-order="stroke"';
    geneBoxSvg += `<g transform="translate(0,${dy})" data-tip="${esc(tipLines)}"><title>${esc(tipLines.replace(/\|\|/g, ' · '))}</title>${box}</g>`;
    if (txt) {
      const needPill = (brks.length > 0 || delSubs.length > 0) && retFrac >= 0.08;
      if (needPill) {
        const pw = Math.min(gw - 2, Math.max(16, txt.length * fSize * 0.64 + 6));
        const px = gcx - pw / 2;
        const pFill = solidDarkBg ? retFill : (oProf && oProf.isPartial && pInt > 0 ? '#f5e1c2' : '#dfe6ee');
        geneTxtSvg += `<rect x="${px.toFixed(1)}" y="${(by + 5.5 + dy).toFixed(1)}" width="${pw.toFixed(1)}" height="11.5" rx="2" fill="${pFill}" opacity="0.93" pointer-events="none"/>`;
      }
      geneTxtSvg += `<text x="${gcx.toFixed(1)}" y="${(by + 14.5 + dy).toFixed(1)}" text-anchor="middle" font-size="${fSize.toFixed(1)}" font-weight="700" fill="${txtCol}"${halo} pointer-events="none">${esc(txt)}</text>`;
    }
  });

  // LTR boxes (for HERVs) — rendered identically on Row 1 (ORF level) and Row 2 (DNA bar)
  const drawLtrEnd = (lx, lw, info, which) => {
    const is5 = which === '5p';
    const clk = (canZoomLtr && info) ? `style="cursor:pointer" onclick="zoomLtrTfbs('${which}')"` : '';
    if (!info) {
      const catLtr = is5 ? (opts.catLtr5 || x.ltr5 || '') : (opts.catLtr3 || x.ltr3 || '');
      if (isChm && (!opts.isTandemUnit || catLtr)) {
        return {
          r1: `<g data-tip="T2T-CHM13-anchored locus: LTR consensus tip alignment is not stored in GRCh38 profile; see multi-copy array track below for L/I architecture"><rect x="${lx}" y="36" width="${lw - 1.5}" height="22" rx="1" fill="#f1f5f9" stroke="#94a3b8" stroke-width="0.8" stroke-dasharray="2.5,1.5"/><text x="${lx + (lw - 1.5) / 2}" y="50" text-anchor="middle" font-size="6.4" font-weight="600" fill="#475569">${is5 ? "5'" : "3'"} LTR*</text></g>`,
          r2: `<rect x="${lx}" y="68" width="${lw - 1.5}" height="12" rx="0.8" fill="#f1f5f9" stroke="#94a3b8" stroke-width="0.7" stroke-dasharray="2,1.5"/>`,
          summary: `${is5 ? "5'" : "3'"} LTR: <span class="note-line">see CHM13 array track below</span>`,
        };
      }
      if (catLtr) {
        const shortCat = catLtr.length > 8 ? catLtr.slice(0, 7) + '…' : catLtr;
        return {
          r1: `<g data-tip="${is5 ? "5'" : "3'"} LTR (${esc(catLtr)}) present in full-span catalog/array architecture; tip alignment is not stored in this consensus profile"><rect x="${lx}" y="36" width="${lw - 1.5}" height="22" rx="1" fill="#e2e8f0" stroke="#475569" stroke-width="0.85" stroke-dasharray="2.5,1.5"/><text x="${lx + (lw - 1.5) / 2}" y="46.5" text-anchor="middle" font-size="6.4" font-weight="700" fill="#1e293b">${is5 ? "5'" : "3'"} LTR</text><text x="${lx + (lw - 1.5) / 2}" y="54.8" text-anchor="middle" font-size="5.6" fill="#475569">${esc(shortCat)}</text></g>`,
          r2: `<rect x="${lx}" y="68" width="${lw - 1.5}" height="12" rx="0.8" fill="#cbd5e1" stroke="#475569" stroke-width="0.7" stroke-dasharray="2,1.5"/>`,
          summary: `${is5 ? "5'" : "3'"} LTR: <strong>${esc(catLtr)}</strong> <span class="note-line">(in ${opts.isTandemUnit ? 'array' : 'catalog'} span; tip alignment not in profile)</span>`,
        };
      }
      return {
        r1: `<g data-tip="${is5 ? "5'" : "3'"} cognate LTR not detected (absent or deleted)"><rect x="${lx}" y="36" width="${lw - 1.5}" height="22" rx="1" fill="#fff5f5" stroke="#b91c1c" stroke-width="0.9" stroke-dasharray="2.5,1.5"/><text x="${lx + (lw - 1.5) / 2}" y="50" text-anchor="middle" font-size="6.9" font-weight="600" fill="#991b1b">${is5 ? "No 5'" : "No 3'"} LTR</text></g>`,
        r2: `<rect x="${lx}" y="68" width="${lw - 1.5}" height="12" rx="0.8" fill="#fff5f5" stroke="#b91c1c" stroke-width="0.9" stroke-dasharray="2.5,1.5"/>`,
        summary: `${is5 ? "5'" : "3'"} LTR: <span style="color:#7f1d1d;">not detected</span>`,
      };
    }
    const [sub, cs, ce, ll, dv, bp] = info;
    const lenC = Math.max(1, ll || ce || bp || 1);
    const cSpan = Math.max(0, ce - cs + 1);
    const isDualModelMix = p.clen > 1000 && lenC === p.clen && bp > 0 && bp < lenC * 0.45 && /^(MSTA|THE1)/i.test(sub);
    const isInternalLtrDel = !isDualModelMix && bp > 0 && cSpan > bp * 1.35 && (cSpan - bp) >= 100;
    const sFrac = isDualModelMix ? 0 : Math.max(0, Math.min(1, (cs - 1) / lenC));
    const eFrac = isDualModelMix ? 1 : Math.max(sFrac + 0.04, Math.min(1, ce / lenC));
    const isTrunc = !isDualModelMix && (cs > 20 || (lenC - ce) > 20 || isInternalLtrDel);
    const rx = lx + sFrac * (lw - 1.5);
    const rw = Math.max(3, (eFrac - sFrac) * (lw - 1.5));
    const pct = isInternalLtrDel
      ? Math.min(100, Math.round((bp / lenC) * 100))
      : Math.min(100, Math.round((cSpan / lenC) * 100));
    const tip = isDualModelMix
      ? `${is5 ? "5'" : "3'"} LTR: ${sub}||${bp} bp genomic (${dv}% div)${canZoomLtr ? '||Click to zoom into LTR TFBS & ENCODE cCREs' : ''}`
      : (isInternalLtrDel
        ? `${is5 ? "5'" : "3'"} LTR: ${sub}||${bp} bp genomic across ${cs}–${ce} of ${lenC} bp (~${pct}% retained, internally deleted, ${dv}% div)${canZoomLtr ? '||Click to zoom into LTR TFBS & ENCODE cCREs' : ''}`
        : `${is5 ? "5'" : "3'"} LTR: ${sub}||Retained ${cs}–${ce} of ${lenC} bp (${pct}%, ${bp} bp genomic, ${dv}% div)${isTrunc ? ' · truncated' : ' · full-length'}${canZoomLtr ? '||Click to zoom into LTR TFBS & ENCODE cCREs' : ''}`);
    const shortSub = sub.length > 8 ? sub.slice(0, 7) + '…' : sub;
    const r1 = `<g ${clk} data-tip="${esc(tip)}"><title>${esc(tip.replace(/\|\|/g, ' · '))}</title>
      <rect x="${lx}" y="36" width="${lw - 1.5}" height="22" rx="1" fill="${isTrunc ? '#fff5f5' : '#334155'}" stroke="${isTrunc ? '#b91c1c' : '#1e293b'}" stroke-width="0.9"${isTrunc ? ' stroke-dasharray="2.5,1.5"' : ''}/>
      <rect x="${rx.toFixed(1)}" y="36" width="${rw.toFixed(1)}" height="22" rx="0.8" fill="#334155"/>
      <text x="${lx + (lw - 1.5) / 2}" y="46.5" text-anchor="middle" font-size="6.8" font-weight="700" fill="#ffffff" stroke="#0f172a" stroke-width="1.8" paint-order="stroke">${is5 ? "5'" : "3'"} LTR</text>
      <text x="${lx + (lw - 1.5) / 2}" y="54.8" text-anchor="middle" font-size="5.8" fill="#ffffff" stroke="#0f172a" stroke-width="1.6" paint-order="stroke">${esc(shortSub)}</text>
    </g>`;
    const r2 = `<g ${clk} data-tip="${esc(tip)}">
      <rect x="${lx}" y="68" width="${lw - 1.5}" height="12" rx="0.8" fill="${isTrunc ? '#fff5f5' : '#334155'}" stroke="${isTrunc ? '#b91c1c' : '#1e293b'}" stroke-width="0.8"${isTrunc ? ' stroke-dasharray="2,1.5"' : ''}/>
      <rect x="${rx.toFixed(1)}" y="68" width="${rw.toFixed(1)}" height="12" rx="0.8" fill="#334155"/>
    </g>`;
    const truncNote = isInternalLtrDel ? ', internally deleted' : (isTrunc ? ', truncated' : '');
    const summarySpan = isDualModelMix
      ? `${bp} bp genomic (${dv}% div)`
      : (isInternalLtrDel
        ? `${bp} bp genomic (${cs}–${ce}/${lenC} bp span, ~${pct}% retained${truncNote})`
        : `${bp} bp genomic (${cs}–${ce}/${lenC} bp consensus, ${pct}%${truncNote})`);
    return {
      r1, r2,
      summary: `${is5 ? "5'" : "3'"} LTR: <strong>${esc(sub)}</strong> ${summarySpan}`,
    };
  };

  let ltr5 = null, ltr3 = null, row1Ends = '', row2Ends = '';
  if (!isL1) {
    ltr5 = drawLtrEnd(padL, ltrW, p.l5, '5p');
    ltr3 = drawLtrEnd(intX + intW + 1.5, ltrW, p.l3, '3p');
    row1Ends = ltr5.r1 + ltr3.r1;
    row2Ends = ltr5.r2 + ltr3.r2;
  } else {
    row1Ends = `<rect x="${intX + intW + 2}" y="36" width="${polyAW - 2}" height="22" rx="1" fill="#e2e8f0" stroke="#94a3b8" stroke-width="0.7"/><text x="${intX + intW + polyAW / 2 + 1}" y="50" text-anchor="middle" font-size="6.4" font-weight="600" fill="#334155">PolyA</text>`;
    row2Ends = `<rect x="${intX + intW + 2}" y="68" width="${polyAW - 2}" height="12" rx="0.8" fill="#94a3b8"/>`;
  }

  // Nested TE insertions (purple triangles pointing up into bottom edge of the single track; merge colliding labels)
  const hasInsLbl = ins.length > 0 && ins.length <= 3;
  let insSvg = '';
  const insClusters = [];
  [...ins].sort((a, b) => a[0] - b[0]).forEach(entry => {
    const ix = xC(entry[0]);
    const last = insClusters[insClusters.length - 1];
    if (last && Math.abs(ix - last.ix) < 28) {
      last.items.push(entry);
    } else {
      insClusters.push({ ix, items: [entry] });
    }
  });
  let lastInsLblRight = -999;
  insClusters.forEach(cl => {
    const ix = cl.ix;
    const tip = cl.items.map(([cpos, rep, bp, st]) => `Nested TE insertion: ${esc(rep)} (+${Number(bp).toLocaleString()} bp, ${esc(st || '.')}) @ ${Number(cpos).toLocaleString()} bp`).join('||');
    let lblHtml = '';
    if (hasInsLbl) {
      const lblTxt = cl.items.length === 1 ? cl.items[0][1] : `${cl.items[0][1]} (+${cl.items.length - 1})`;
      const estW = lblTxt.length * 4.0 + 4;
      const lx = Math.max(intX + estW / 2, Math.min(intX + intW - estW / 2, ix));
      if (lx - estW / 2 >= lastInsLblRight + 3) {
        lblHtml = `<text x="${lx.toFixed(1)}" y="70.2" text-anchor="middle" font-size="6.0" font-weight="600" fill="#6d28d9">${esc(lblTxt)}</text>`;
        lastInsLblRight = lx + estW / 2;
      }
    }
    insSvg += `<g data-tip="${tip}"><title>${tip.replace(/\|\|/g, ' · ')}</title><polygon points="${(ix - 3.2).toFixed(1)},64 ${(ix + 3.2).toFixed(1)},64 ${ix.toFixed(1)},58.2" fill="#7c3aed"/>${lblHtml}</g>`;
  });

  // Scale ticks along internal consensus
  const tickY = hasInsLbl ? 73 : (ins.length ? 66 : 62);
  const step = clen > 7000 ? 2000 : (clen > 3500 ? 1500 : 1000);
  const ticks = [0];
  for (let v = step; v < clen - step * 0.4; v += step) ticks.push(v);
  ticks.push(clen);
  const tickSvg = ticks.map((v, i) => {
    const tx = xC(v);
    const anc = i === 0 ? 'start' : (i === ticks.length - 1 ? 'end' : 'middle');
    const lbl = v === 0 ? '0' : `${(v / 1000).toFixed(1)} kb`;
    return `<line x1="${tx.toFixed(1)}" y1="${tickY}" x2="${tx.toFixed(1)}" y2="${tickY + 3}" stroke="#94a3b8" stroke-width="0.8"/><text x="${tx.toFixed(1)}" y="${tickY + 10}" text-anchor="${anc}" font-size="6.8" font-family="Menlo,Consolas,monospace" fill="#64748b">${lbl}</text>`;
  }).join('');

  // TSD tags positioned cleanly at outer corners below LTRs (on LINE-1, put on its own row below ticks so it never collides with 0 / 6.2 kb)
  const tsdY = isL1 ? tickY + 19 : tickY + 10;
  const fmtTsdSvg = s => s.length > 16 ? s.slice(0, 15) + '…' : s;
  const tsdTagL = tsd ? `<text x="${padL}" y="${tsdY}" font-size="6.5" font-family="Menlo,Consolas,monospace" fill="#0f172a" data-tip="5' TSD: ${esc(tsd.text)}">TSD ${esc(fmtTsdSvg(tsd.s5))}</text>` : '';
  const tsdTagR = tsd ? `<text x="${540 - padR}" y="${tsdY}" text-anchor="end" font-size="6.5" font-family="Menlo,Consolas,monospace" fill="#0f172a" data-tip="3' TSD: ${esc(tsd.text)}">${esc(fmtTsdSvg(tsd.s3))}</text>` : '';

  const legY = (isL1 && tsd) ? tickY + 32 : tickY + 23;
  const vbH = legY - 4;
  const legendSvg = `<g transform="translate(6,${legY - 7})" font-size="6.9" fill="#475569">
    ${!isL1 ? `<rect x="0" y="0" width="8" height="6.5" rx="0.6" fill="#334155"/><text x="10.5" y="6">LTR present</text>` : ''}
    <rect x="${isL1 ? 0 : 62}" y="0" width="8" height="6.5" rx="0.6" fill="#cbd5e1" stroke="#475569" stroke-width="0.6"/><text x="${isL1 ? 10.5 : 72.5}" y="6">DNA retained (broken/non-coding)</text>
    <rect x="${isL1 ? 132 : 194}" y="0" width="8" height="6.5" rx="0.6" fill="#0b57a4"/><text x="${isL1 ? 142.5 : 204.5}" y="6">Intact ORF</text>
    <rect x="${isL1 ? 188 : 250}" y="0" width="8" height="6.5" rx="0.6" fill="#d97706" opacity="0.7" stroke="#92400e" stroke-width="0.6"/><text x="${isL1 ? 198.5 : 260.5}" y="6">Partial ORF</text>
    <rect x="${isL1 ? 248 : 310}" y="0" width="8" height="6.5" rx="0.6" fill="#fff5f5" stroke="#b91c1c" stroke-width="0.8" stroke-dasharray="1.8,1"/><text x="${isL1 ? 258.5 : 320.5}" y="6">Deleted</text>
    ${ins.length ? `<polygon points="${isL1 ? 298 : 360},0.5 ${isL1 ? 305 : 367},0.5 ${isL1 ? 301.5 : 363.5},6.5" fill="#7c3aed"/><text x="${isL1 ? 308 : 370}" y="6">Nested TE (${ins.length})</text>` : ''}
  </g>`;

  const subLabel = p.sub || x.sub || x.subfamily || p.cons || '';
  const rawConsLabel = p.cons || subLabel;
  const consLabel = (isL1 && rawConsLabel === 'L1.3' && clen > 6100 && subLabel && subLabel !== 'L1.3') ? `${subLabel} consensus` : rawConsLabel;
  const spanLabel = (() => {
    if (!(spanBp > 0)) return '';
    const refName = isChm ? 'T2T-CHM13' : 'GRCh38';
    if (opts.isTandemUnit && opts.tandemRefSpan > 0 && spanBp > opts.tandemRefSpan * 1.02) {
      return `RM 4.2.4 chain ${spanBp.toLocaleString()} bp in ${refName} (tandem call ${opts.tandemRefSpan.toLocaleString()} bp)`;
    }
    return `${spanBp.toLocaleString()} bp in ${refName}`;
  })();
  const metaBits = [
    subLabel && subLabel !== consLabel && consLabel !== `${subLabel} consensus` ? `${esc(subLabel)} vs. ${esc(consLabel)} (${clen.toLocaleString()} bp)` : `${esc(subLabel || consLabel)} (${clen.toLocaleString()} bp consensus)`,
    spanLabel,
    `${covBp.toLocaleString()} bp consensus covered (${retPct}%)`,
    p.div != null ? `${p.div}% div` : '',
    opts.subtitleExtra ? esc(opts.subtitleExtra) : (!opts.isTandemUnit ? ((x.nh > 0 || (linkedOrfs && linkedOrfs.length) || l1) && locusNh ? `${locusNh} HPRC haps` : (isChm ? 'T2T-CHM13 only' : 'GRCh38 only')) : ''),
  ].filter(Boolean).join(' · ');

  const ltrLine = !isL1
    ? `<div class="note-line" style="font-size:11px;margin-top:4px;">${ltr5.summary} &middot; ${ltr3.summary}${tsd ? ` &middot; TSD: <span class="mono">${esc(tsd.text)}</span>` : ''}</div>`
    : (tsd ? `<div class="note-line" style="font-size:11px;margin-top:4px;"><strong>Flanking TSD:</strong> <span class="mono">${esc(tsd.text)}</span></div>` : '');
  const delLine = dels.length
    ? `<div class="note-line" style="font-size:11px;margin-top:2px;color:#7f1d1d;"><strong>Missing / deleted vs. ${esc(consLabel)} (&ge;60 bp):</strong> ${dels.slice(0, 6).map(([a, b]) => `${a.toLocaleString()}–${b.toLocaleString()} bp (−${(b - a).toLocaleString()} bp)`).join(' &middot; ')}${dels.length > 6 ? ` &middot; +${dels.length - 6} more` : ''}</div>`
    : `<div class="note-line" style="font-size:11px;margin-top:2px;color:#065f46;"><strong>Full-length internal alignment:</strong> No deletions &ge;60 bp vs. ${esc(consLabel)}.</div>`;
  const insLine = ins.length
    ? `<div class="note-line" style="font-size:11px;margin-top:2px;color:#5b21b6;"><strong>Nested TE insertions:</strong> ${ins.slice(0, 5).map(([cp, rep, bp, st]) => `${esc(rep)} (+${Number(bp).toLocaleString()} bp, ${esc(st || '.')}) @ ${Number(cp).toLocaleString()} bp`).join(' &middot; ')}${ins.length > 5 ? ` &middot; +${ins.length - 5} more` : ''}</div>`
    : '';
  const brkHtml = renderTeBreaksDetails(p, chrom, cons);
  const ltrBtns = (!isL1 && canZoomLtr && (p.l5 || p.l3))
    ? `<div class="link-bar" style="margin-top:5px;"><span class="note-line">Zoom into LTR TFBS &amp; ENCODE cCREs:</span>${p.l5 ? `<button type="button" class="act-link" onclick="zoomLtrTfbs('5p')">5' LTR (${esc(p.l5[0])})</button>` : ''}${p.l5 && p.l3 ? '<span class="sep-dot">&middot;</span>' : ''}${p.l3 ? `<button type="button" class="act-link" onclick="zoomLtrTfbs('3p')">3' LTR (${esc(p.l3[0])})</button>` : ''}</div><div id="ltr-zoom-host" style="display:none;"></div>`
    : '';

  const title = opts.heading || (isL1 ? `${p.sub || 'LINE-1'} architecture &amp; consensus breaks` : `${p.sub || x.fam || 'HERV'} provirus architecture &amp; coding status`);
  const topNote = activeGenes.length ? '' : `<text x="${intX + intW / 2}" y="31" text-anchor="middle" font-size="7.3" fill="#64748b">No intact canonical ORF coordinates in Dfam 4.0 consensus — showing retained genomic DNA &amp; deletions</text>`;
  const svgHtml = `<div class="svg-flat"><div class="note-line" style="font-size:11px;font-weight:600;color:#475569;margin:0 0 3px;line-height:1.35;">${metaBits}</div><svg viewBox="0 -2 540 ${vbH + 12}" width="100%" style="display:block;">
    ${topNote}
    ${row1Bg}
    ${geneBoxSvg}${geneTxtSvg}
    ${renderQueuedLbls()}
    ${row1Ends}
    ${insSvg}
    ${tickSvg}
    ${tsdTagL}${tsdTagR}
    ${legendSvg}
  </svg>${ltrLine}${delLine}${insLine}${brkHtml}${opts.extraBelow || ''}${ltrBtns}</div>`;
  if (opts.bare) return svgHtml;
  return `<div class="sheet-sec"><h4>${title}</h4>${svgHtml}${opts.tableAfter || ''}</div>`;
}

function renderCladeArchitectureAndRoutes(r, linkedOrfs, l1) {
  const clade = classifyRetroClade(r, linkedOrfs);
  if (clade === 'hml2') return '';
  const consProf = getConsProfile(r);
  const byFt = {};
  (linkedOrfs || []).forEach(o => {
    const k = o.ft;
    if (!byFt[k] || (o.freq || 0) > (byFt[k].freq || 0)) byFt[k] = o;
  });
  const defaultNh = r.chrom === 'chrX' ? 561 : (r.chrom === 'chrY' ? 190 : 754);
  const locusNh = getOrfVerifiedNh(linkedOrfs && linkedOrfs[0]) || (r.raw?.nh > 0 ? r.raw.nh : defaultNh);
  const nhOf = o => o ? getOrfVerifiedNh(o) : null;
  const pctOf = o => {
    const f = getOrfVerifiedFreq(o);
    return f != null ? Math.round(f * 100) : 0;
  };
  const cntOf = o => {
    if (!o) return `0 / ${locusNh}`;
    const nh = nhOf(o);
    if (nh == null) return `${o.n_int} intact (withheld)`;
    const isModRes = (o.n_res || 0) > 0 && (o.mod_aa || 0) > (o.ref_aa || 0) + 15;
    if (isModRes) return `${o.n_res} / ${nh} (${o.mod_aa} aa)`;
    return `${o.n_int} / ${nh}`;
  };
  const dispPctOf = o => {
    if (!o) return 0;
    const nh = nhOf(o);
    if (nh == null) return 0;
    return describeNonHml2OrfBreak(o, nh).pctDisplay;
  };
  const fillOf = p => p >= 75 ? '#0b57a4' : (p >= 20 ? '#945200' : (p > 0 ? '#5c6670' : '#e6e6e6'));
  const mutedFillOf = p => p >= 75 ? '#6e9ac7' : (p >= 20 ? '#c49b6c' : (p > 0 ? '#a1abb5' : '#e6e6e6'));
  const txtOf = p => p > 0 ? '#ffffff' : '#525252';
  const isEmptyRef = r.raw?.rs === 'empty_site' || r.raw?.rs === 'ABSENT' || r.raw?.et === 'empty_site';
  const canZoomLtr = Boolean(!isEmptyRef && r.refGenome !== 'CHM13' && r.chrom && r.chrom.startsWith('chr') && r.start > 0 && (r.end - r.start) > 10);

  if (clade === 'domesticated_host') {
    const x = r.raw;
    const bp = (x.s > 0 && x.e > x.s) ? (x.e - x.s) : 0;
    const orfs = (linkedOrfs && linkedOrfs.length) ? linkedOrfs.slice(0, 4) : [{ ft: x.gn || x.sub || 'CDS', freq: x.pf || 1, mod_aa: 0, dom: '' }];
    const bw = Math.floor((424 - (orfs.length - 1) * 4) / orfs.length);
    const blocks = orfs.map((o, i) => {
      const x0 = 58 + i * (bw + 4);
      const p = Math.round((o.freq || 0) * 100);
      const lbl = `${o.ft.toUpperCase()}${o.mod_aa ? ' (' + o.mod_aa + ' aa)' : ''} · ${p}%`;
      return `<rect x="${x0}" y="23" width="${bw}" height="25" rx="1" fill="${fillOf(p)}"/><text x="${x0 + bw / 2}" y="39" text-anchor="middle" font-size="9" font-weight="600" fill="${txtOf(p)}">${esc(lbl)}</text>`;
    }).join('');
    return `<div class="sheet-sec"><h4>Domesticated retroelement-derived host gene (${esc(x.gn || x.sub)})</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 72" width="100%" style="display:block;">
        <text x="2" y="12" font-size="9.5" font-weight="600" fill="#4d4d4d">${esc(x.gn || x.sub)} · co-opted ${esc(x.fam || 'retroelement')} host gene (${bp ? bp.toLocaleString() + ' bp' : 'GRCh38'}) · ${locusNh} HPRC haps</text>
        <rect x="2" y="23" width="52" height="25" rx="1" fill="#e6e6e6"/><text x="28" y="39" text-anchor="middle" font-size="8.5" fill="#1a1a1a">5' UTR</text>
        ${blocks}
        <rect x="486" y="23" width="52" height="25" rx="1" fill="#e6e6e6"/><text x="512" y="39" text-anchor="middle" font-size="8.5" fill="#1a1a1a">3' UTR</text>
        <text x="270" y="63" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Exapted human protein-coding gene derived from ancestral ${esc(x.fam || 'retrotransposon')} coding sequence</text>
      </svg></div></div>`;
  }

  if (clade === 'sololtr_locus') {
    if (consProf) {
      return renderTeConsensusSchematicSvg(r, consProf, linkedOrfs, l1);
    }
    const x = r.raw;
    const bp = (x.s > 0 && x.e > x.s) ? (x.e - x.s) : 0;
    const isShort = bp > 0 && bp < 350;
    const freqStr = x.nh > 0 ? `${((exactFreq(x.np, x.nh, x.pf) ?? 0) * 100).toFixed(1)}% (${x.np}/${x.nh} haps)` : 'Present in GRCh38';
    return `<div class="sheet-sec"><h4>Solo-LTR regulatory architecture</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 68" width="100%" style="display:block;">
        <text x="2" y="12" font-size="10" font-weight="600" fill="#4d4d4d">${esc(x.sub || x.fam || 'LTR')} · ${bp ? bp.toLocaleString() + ' bp' : 'Solo-LTR'}${isShort ? ' (truncated LTR remnant)' : ' solo-LTR'} · ${esc(freqStr)}</text>
        <rect x="2" y="23" width="54" height="22" rx="1" fill="#e6e6e6"/><text x="29" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">5' flank</text>
        <g ${canZoomLtr ? 'style="cursor:pointer" onclick="zoomLtrTfbs(\'solo\')"' : ''}>
          <title>${canZoomLtr ? 'Click to zoom into LTR TFBS & ENCODE cCREs' : 'Solo-LTR'}</title>
          <rect x="59" y="23" width="212" height="22" rx="1" fill="${isShort ? '#fafafa' : '#0b57a4'}" stroke="${isShort ? '#94a3b8' : 'none'}" stroke-dasharray="${isShort ? '3,2' : ''}"/><text x="165" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="${isShort ? '#525252' : '#ffffff'}">U3 (Enhancer / Promoter${r.ntf ? ` · ${r.ntf} TF${r.ntf === 1 ? '' : 's'}` : ''})</text>
          <rect x="274" y="23" width="94" height="22" rx="1" fill="#2c4c76"/><text x="321" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">R (TSS)</text>
          <rect x="371" y="23" width="110" height="22" rx="1" fill="#525252"/><text x="426" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">U5</text>
        </g>
        <rect x="484" y="23" width="54" height="22" rx="1" fill="#e6e6e6"/><text x="511" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">3' flank</text>
        <text x="270" y="60" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Formed by 5'/3' LTR homologous recombination deleting internal viral genes · non-coding regulatory LTR</text>
      </svg>
      ${canZoomLtr ? `<div class="link-bar" style="margin-top:6px;"><span class="note-line">Inspect regulatory motifs:</span><button type="button" class="act-link" onclick="zoomLtrTfbs('solo')">Zoom into LTR TFBS &amp; ENCODE cCREs</button></div><div id="ltr-zoom-host" style="display:none;"></div>` : ''}
      </div></div>`;
  }

  if (clade === 'line1') {
    const l1Prof = (consProf && consProf.kind === 'l1') ? consProf : null;
    const bp = (l1Prof && l1Prof.ps > 0 && l1Prof.pe > l1Prof.ps)
      ? (l1Prof.pe - l1Prof.ps + 1)
      : ((r.start > 0 && r.end > r.start) ? (r.end - r.start) : 0);
    const subStr = String(l1Prof?.sub || r.raw?.sub || 'LINE-1');
    const isOrf2OnlyName = !l1Prof && (/ORF2_candidate|5prime_truncated|5['’]?-?trunc|ORF2_only/i.test(subStr) || /5['’]?-?truncated.*ORF2/i.test(r.name || '')) && !/ORF1/i.test(subStr);
    const isNonRefL1 = Boolean(r.raw?.rs === 'empty_site' || (r.start > 0 && (r.end - r.start) <= 5));
    const e1 = l1 ? getEffectiveL1Orf(l1, r.raw, 'orf1', linkedOrfs, locusNh) : null;
    const e2 = l1 ? getEffectiveL1Orf(l1, r.raw, 'orf2', linkedOrfs, locusNh) : null;
    const o1Obj = e1?.oObj || byFt.orf1p || null;
    const o2Obj = e2?.oObj || byFt.orf2p || byFt.pol || byFt.orf2p_en || null;
    const o1Info = describeNonHml2OrfBreak(o1Obj, nhOf(o1Obj), isNonRefL1);
    const o2Info = describeNonHml2OrfBreak(o2Obj, nhOf(o2Obj), isNonRefL1);
    const o1Prof = o1Obj ? getOrfLengthProfile(o1Obj) : null;
    const o2Prof = o2Obj ? getOrfLengthProfile(o2Obj) : null;
    const pO1Raw = e1 ? e1.pct : (o1Obj && nhOf(o1Obj) ? ((o1Obj.n_int || 0) / nhOf(o1Obj)) * 100 : o1Info.pctDisplay);
    const pO2Raw = e2 ? e2.pct : (o2Obj && nhOf(o2Obj) ? ((o2Obj.n_int || 0) / nhOf(o2Obj)) * 100 : o2Info.pctDisplay);
    const pO1 = Math.round(pO1Raw);
    const pO2 = Math.round(pO2Raw);
    const pO1Str = fmtPctSmart(pO1Raw);
    const pO2Str = fmtPctSmart(pO2Raw);
    const nO1 = e1 ? `${e1.cnt} / ${e1.nh || locusNh}` : cntOf(o1Obj);
    const nO2 = e2 ? `${e2.cnt} / ${e2.nh || locusNh}` : cntOf(o2Obj);
    const isUnscoredL1 = !l1 && !(r.raw?.nh > 0) && !o1Obj && !o2Obj;
    const refGeneOk = (gKey) => {
      const gb = l1Prof?.gb?.[gKey];
      return Boolean(gb && (gb.cov || 0) >= 80 && !gb.ns && !gb.nf && !gb.nst);
    };
    const fmtL1Cell = (eStat, prof, nStr, pStr, pRaw, gKey, oObjForG) => {
      if (!l1 && !oObjForG && !(r.raw?.nh > 0) && l1Prof) {
        const gb = l1Prof.gb?.[gKey];
        if (refGeneOk(gKey)) return `<span style="color:#0b57a4;"><strong>Intact in GRCh38</strong> <small>(HPRC not scored)</small></span>`;
        if (gb && (gb.cov || 0) < 10) return `<span class="note-line">Deleted in GRCh38 <small>(HPRC not scored)</small></span>`;
        return `<span class="note-line">Disrupted in GRCh38 <small>(HPRC not scored)</small></span>`;
      }
      if (eStat ? eStat.isStub : (prof?.isFragment && pRaw > 0)) {
        const aa = eStat?.aa || prof?.aa || 0;
        const can = eStat?.canon || prof?.canon || 1275;
        return `<span class="note-line">0% intact <small>(${aa}/${can} aa stub in ${nStr}, ${pStr}%)</small></span>`;
      }
      const activeProf = eStat?.oProf || prof;
      if (activeProf?.isMixedFull && activeProf.nFull > 0) {
        const den = eStat?.nh || nhOf(oObjForG) || locusNh;
        const totInt = oObjForG?.n_int || eStat?.cnt || activeProf.nFull;
        const remPart = Math.max(0, totInt - activeProf.nFull);
        const aa = activeProf.fullAa || eStat?.aa || activeProf.aa || 0;
        const fPct = den > 0 ? fmtRatioPct(activeProf.nFull, den) : `${pStr}%`;
        return `<span style="color:#92400e;"><strong>${activeProf.nFull}/${den}</strong> (${fPct} full ${aa.toLocaleString()} aa${remPart > 0 ? ` · +${remPart} partial/frag` : ''})</span>`;
      }
      if (eStat ? eStat.isPartial : (prof?.isPartial && pRaw > 0)) {
        const aa = eStat?.aa || prof?.aa || 0;
        const can = eStat?.canon || prof?.canon || 1275;
        return `<span style="color:#92400e;"><strong>${nStr}</strong> (${pStr}% · partial ${aa}/${can} aa)</span>`;
      }
      return `<strong>${nStr}</strong> (${pStr}%)`;
    };
    const is5Trunc = isOrf2OnlyName || (bp > 50 && bp < 4800 && pO1Raw === 0 && !refGeneOk('orf1p') && (!l1 || l1.tier !== 'FULL_DUAL_INTACT_RC'));
    const dual = is5Trunc
      ? `5'-truncated (${bp > 50 ? bp.toLocaleString() + ' bp vs. ~6,030 bp canonical' : cleanSubLabel(subStr)})`
      : (l1 ? formatEffectiveL1Tier(l1, e1, e2)
        : (isUnscoredL1 && l1Prof
          ? (refGeneOk('orf1p') && refGeneOk('orf2p') ? 'Dual-intact in GRCh38 (HPRC not scored)'
            : (refGeneOk('orf1p') ? 'ORF1p intact in GRCh38 (HPRC not scored)'
              : (refGeneOk('orf2p') ? 'ORF2p intact in GRCh38 (HPRC not scored)' : 'Disrupted in GRCh38 (HPRC not scored)')))
          : (pO1Raw > 0 && pO2Raw > 0 ? 'Both ORFs detected' : (pO1Raw > 0 || pO2Raw > 0 ? 'Single ORF only' : 'Disrupted (0 intact ORFs)'))));
    const l1ConsObj = l1Prof ? DB?.consProfiles?.cons?.[l1Prof.gref || l1Prof.cons] : null;
    const l1RetFrac = (gKey) => {
      if (!l1Prof || !Array.isArray(l1Prof.cov) || !l1ConsObj?.genes?.[gKey]) return null;
      const gm = l1ConsObj.genes[gKey];
      const clen = Math.max(1, l1Prof.clen || l1ConsObj.len || 6032);
      const gLen = l1ConsObj.len || clen;
      const gShift = (l1Prof.kind === 'l1' && l1Prof.gref === 'L1.3' && clen > gLen) ? (clen - gLen) : 0;
      const gToC = pos => Math.max(0, Math.min(clen, (pos * (l1Prof.kind === 'l1' && l1Prof.gref === 'L1.3' ? 1 : (clen / gLen))) + gShift));
      const cs0 = gToC(gm.s), cs1 = gToC(gm.e);
      if (cs1 <= cs0) return null;
      const retBp = intersectIntervals(l1Prof.cov, cs0, cs1).reduce((a, [s, en]) => a + (en - s), 0);
      return retBp / Math.max(1, cs1 - cs0);
    };
    const o1BrkTxt = o1Info.brk
      ? `${formatBreakMechanism(o1Info.brk)} (${o1Info.brk.v})`
      : formatConsGeneBreaksInline(l1Prof?.gb?.orf1p, 4, l1RetFrac('orf1p'));
    const consO2Brk = formatConsGeneBreaksInline(l1Prof?.gb?.orf2p, 4, l1RetFrac('orf2p'));
    const o2BrkTxt = (o2Obj?.ft === 'pol' && consO2Brk)
      ? `${consO2Brk}${o2Info.brk?.v ? ` (${o2Info.brk.v})` : ''}`
      : (o2Info.brk ? `${formatBreakMechanism(o2Info.brk)} (${o2Info.brk.v})` : consO2Brk);
    const o1Mech = is5Trunc
      ? 'Missing — 5\'-truncated locus lacks canonical 5\' UTR &amp; ORF1p'
      : (e1?.isStub ? `No canonical ORF (${e1.aa}/${o1Prof?.canon || 338} aa internal-ATG stub, not intact)${o1BrkTxt ? ' · ' + esc(o1BrkTxt) : ''} · 338 aa RNA chaperone`
        : (o1BrkTxt ? `${esc(o1BrkTxt)} · 338 aa RNA chaperone`
          : (pO1Raw === 0 && !refGeneOk('orf1p') ? 'No &ge;100 aa ORF (exact break not called) · 338 aa RNA chaperone' : 'Cap-dependent AUG start · 338 aa RNA-binding chaperone')));
    const o2Mech = e2?.isStub
      ? `No canonical ORF (${e2.aa}/${o2Prof?.canon || 1275} aa internal-ATG stub, not intact)${o2BrkTxt ? ' · ' + esc(o2BrkTxt) : ''} · 1,275 aa EN &amp; RT`
      : (e2?.isPartial
        ? `Truncated/partial ORF (${e2.aa}/${o2Prof?.canon || 1275} aa, ${o2Obj?.ft === 'pol' ? 'RT domain' : 'ORF2p'})${o2BrkTxt ? ' · ' + esc(o2BrkTxt) : ''} · 1,275 aa EN &amp; RT`
        : (o2BrkTxt ? `${esc(o2BrkTxt)} · 1,275 aa EN &amp; RT`
          : (pO2Raw === 0 && !refGeneOk('orf2p') ? 'No &ge;100 aa ORF (exact break not called) · 1,275 aa EN &amp; RT' : 'Bicistronic termination–reinitiation · 1,275 aa endonuclease &amp; RT')));
    const l1Table = `<div class="table-surface"><table>
        <thead><tr><th>Translation Route</th><th>Mechanism / Exact Breaks</th><th>Intact Haplotypes</th></tr></thead>
        <tbody>
          <tr><td class="mono"><strong>ORF1p</strong></td><td class="note-line">${o1Mech}</td><td class="mono">${fmtL1Cell(e1, o1Prof, nO1, pO1Str, pO1Raw, 'orf1p', o1Obj)}</td></tr>
          <tr><td class="mono"><strong>ORF2p (EN + RT)</strong></td><td class="note-line">${o2Mech}</td><td class="mono">${fmtL1Cell(e2, o2Prof, nO2, pO2Str, pO2Raw, 'orf2p', o2Obj)}</td></tr>
          <tr><td class="mono"><strong>Retrotransposition status</strong></td><td class="note-line">Requires cis-acting full-length ORF1p + ORF2p</td><td class="mono">${esc(dual)}</td></tr>
        </tbody>
      </table></div>`;
    if (l1Prof) {
      return renderTeConsensusSchematicSvg(r, l1Prof, linkedOrfs, l1, {
        heading: `LINE-1 architecture &amp; structural status (${esc(subStr)})`,
        tableAfter: l1Table,
      });
    }

    const drawL1Box = (x0, w, p, lbl, info, oObj, eStat) => {
      const cx = x0 + w / 2;
      const prof = eStat?.oProf || (oObj ? getOrfLengthProfile(oObj) : null);
      const mixedDen = eStat?.nh || nhOf(oObj) || locusNh;
      if (prof?.isMixedFull && prof.nFull > 0 && mixedDen > 0) {
        p = (prof.nFull / mixedDen) * 100;
      }
      const isStub = eStat ? eStat.isStub : Boolean(prof && prof.isFragment);
      const isPart = eStat ? eStat.isPartial : Boolean(!isStub && prof && prof.isPartial);
      if (isStub && p > 0) {
        const aa = eStat?.aa || prof?.aa || 0;
        const can = prof?.canon || (lbl.startsWith('ORF1') ? 338 : 1275);
        const cntTxt = eStat ? `${eStat.cnt}/${eStat.nh || locusNh}` : `${oObj?.n_int || 0}/${nhOf(oObj) || locusNh}`;
        const tip = `${lbl}: no canonical ORF (${aa}/${can} aa internal-ATG Pfam stub in ${cntTxt} haplotypes, ${fmtPctSmart(p)}%; not intact)`;
        return `<g data-tip="${esc(tip)}"><title>${esc(tip)}</title><rect x="${x0}" y="24" width="${w}" height="25" rx="1" fill="#cbd5e1" stroke="#475569" stroke-width="0.75"/><text x="${cx}" y="40" text-anchor="middle" font-size="9" font-weight="600" fill="#0f172a">${esc(lbl.split(' ')[0])} 0%</text></g>`;
      }
      if (isPart && p > 0) {
        const aa = eStat?.aa || prof?.aa || 0;
        const can = prof?.canon || (lbl.startsWith('ORF1') ? 338 : 1275);
        const pctCan = prof?.pctCanon || Math.round((aa / Math.max(1, can)) * 100);
        const fracW = Math.max(12, Math.min(w - 6, Math.round((pctCan / 100) * w)));
        const fillC = '#d97706';
        const strokeC = '#92400e';
        const bgC = '#fef3c7';
        const tag = `Trunc. ${aa}/${can}aa${p < 95 ? ` (${fmtPctSmart(100 - p)}% abs)` : ''}`;
        const cntTxt = eStat ? `${eStat.cnt}/${eStat.nh || locusNh}` : `${oObj?.n_int || 0}/${nhOf(oObj) || locusNh}`;
        const tip = `${lbl}: truncated/partial ORF (${aa} aa modal, ${pctCan}% of ${can} aa canonical) in ${cntTxt} haplotypes (${fmtPctSmart(p)}%)`;
        return `<g data-tip="${esc(tip)}"><title>${esc(tip)}</title>
          <text x="${cx}" y="17" text-anchor="middle" font-size="7.3" font-weight="700" fill="${strokeC}">${esc(tag)}</text>
          <rect x="${x0}" y="24" width="${w}" height="25" rx="1" fill="${bgC}" stroke="${strokeC}" stroke-width="0.9" stroke-dasharray="3,2"/>
          <rect x="${x0}" y="24" width="${fracW}" height="25" rx="1" fill="${fillC}" opacity="0.52"/>
          <line x1="${x0 + fracW}" y1="22" x2="${x0 + fracW}" y2="51" stroke="${strokeC}" stroke-width="1.3" stroke-dasharray="2,1.5"/>
          <text x="${cx}" y="40" text-anchor="middle" font-size="8.8" font-weight="700" fill="#1a1a1a" stroke="#ffffff" stroke-width="2.4" paint-order="stroke">${esc(`${lbl.split(' ')[0]} ${aa}aa · ${fmtPctSmart(p)}%`)}</text>
        </g>`;
      }
      if (info.mode === 'break' && info.frac != null) {
        const bx = x0 + info.frac * w;
        const lblX = Math.max(x0 + 26, Math.min(x0 + w - 26, bx));
        const leftW = Math.max(1, bx - x0);
        const rightX = bx;
        const rightW = Math.max(1, (x0 + w) - rightX);
        const colL = fillOf(p);
        const colR = p < 85 ? mutedFillOf(p) : colL;
        const isSplit = colL !== colR;
        const bTxt = isSplit ? '#0f172a' : txtOf(p);
        const bHalo = isSplit ? ' font-weight="700" stroke="#ffffff" stroke-width="2.6" stroke-linejoin="round" paint-order="stroke"' : ' font-weight="600"';
        return `<g><title>${esc(info.tip)}</title>
          <text x="${lblX.toFixed(1)}" y="17" text-anchor="middle" font-size="7.5" font-weight="700" fill="#a61c1c">${esc(info.tag)}</text>
          <rect x="${x0}" y="24" width="${leftW.toFixed(1)}" height="25" rx="1" fill="${colL}"/>
          <rect x="${rightX.toFixed(1)}" y="24" width="${rightW.toFixed(1)}" height="25" rx="1" fill="${colR}"/>
          <line x1="${bx.toFixed(1)}" y1="20" x2="${bx.toFixed(1)}" y2="52" stroke="#a61c1c" stroke-width="1.8"/>
          <text x="${cx}" y="40" text-anchor="middle" font-size="9.5"${bHalo} fill="${bTxt}">${esc(lbl)} ${p}%</text>
        </g>`;
      }
      const top = info.tag ? `<text x="${cx}" y="17" text-anchor="middle" font-size="7.6" font-weight="700" fill="${info.mode === 'res_note' ? '#0b57a4' : '#945200'}">${esc(info.tag)}</text>` : '';
      return `${top}<rect x="${x0}" y="24" width="${w}" height="25" rx="1" fill="${fillOf(p)}"/><text x="${cx}" y="40" text-anchor="middle" font-size="9.5" font-weight="600" fill="${txtOf(p)}">${esc(lbl)} ${fmtPctSmart(p)}%</text>`;
    };

    const utrEl = is5Trunc
      ? `<rect x="2" y="24" width="66" height="25" rx="1" fill="#fafafa" stroke="#a61c1c" stroke-dasharray="3,2"/><text x="35" y="40" text-anchor="middle" font-size="8.5" fill="#a61c1c">5' trunc.</text>`
      : `<rect x="2" y="24" width="66" height="25" rx="1" fill="#e0e0e0"/><text x="35" y="40" text-anchor="middle" font-size="9" font-weight="600" fill="#1a1a1a">5' UTR (Pol II)</text>`;
    const o1IsStubOrPart = Boolean(e1?.isStub || e1?.isPartial || o1Prof?.isFragment || o1Prof?.isPartial);
    const o2IsStub = Boolean(e2?.isStub || o2Prof?.isFragment);
    const o2IsPart = Boolean(!o2IsStub && (e2?.isPartial || o2Prof?.isPartial));
    const o1El = is5Trunc
      ? `<rect x="71" y="24" width="128" height="25" rx="1" fill="#fafafa" stroke="#a61c1c" stroke-dasharray="3,2"/><text x="135" y="40" text-anchor="middle" font-size="8.5" fill="#a61c1c">ORF1p deleted / 5' trunc.</text>`
      : `${drawL1Box(71, 128, pO1Raw, 'ORF1p', o1Info, o1Obj, e1)}${!o1Info.tag && pO1Raw < 95 && !o1IsStubOrPart ? `<text x="135" y="62" text-anchor="middle" font-size="8" fill="#a61c1c">${pO1Raw === 0 ? 'Disrupted' : fmtPctSmart(100 - pO1Raw) + '% disrupted'}</text>` : ''}`;
    const o2Break = is5Trunc ? `<line x1="212" y1="19" x2="218" y2="54" stroke="#a61c1c" stroke-width="1.6"/><text x="215" y="16" text-anchor="middle" font-size="8" font-weight="700" fill="#a61c1c">// 5' break</text>` : `<line x1="199" y1="36" x2="215" y2="36" stroke="#6b6b6b" stroke-width="1.5"/><text x="207" y="20" text-anchor="middle" font-size="8" fill="#6b6b6b">63 bp</text>`;
    const o2Sub = o2Info.brk
      ? `${formatBreakMechanism(o2Info.brk)} · ${o2Info.brk.v}`
      : (o2IsStub
        ? `No canonical ORF2p (${e2?.aa || o2Prof?.aa || 0}/${o2Prof?.canon || 1275} aa internal-ATG stub only)`
        : (o2IsPart
          ? `Truncated ORF2p (${e2?.aa || o2Prof?.aa || 0}/${o2Prof?.canon || 1275} aa partial ORF)`
          : (pO2Raw === 0
            ? (is5Trunc ? `Truncated ORF2 region (${cleanSubLabel(subStr)})` : (o2BrkTxt || 'No ≥100 aa ORF (exact break not called)'))
            : (pO2Raw < 95 ? `${fmtPctSmart(Math.max(0, 100 - pO2Raw))}% disrupted / absent · Unconventional termination–reinitiation` : 'Unconventional termination–reinitiation (~1–5% ORF2p/ORF1p stoichiometry)'))));

    return `<div class="sheet-sec"><h4>LINE-1 architecture &amp; structural status</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 92" width="100%" style="display:block;">
        <text x="2" y="12" font-size="10" font-weight="600" fill="#4d4d4d">${esc(cleanSubLabel(subStr))}${is5Trunc ? ' · 5\'-truncated non-LTR retrotransposon' : ' · non-LTR retrotransposon'} (${bp > 50 ? bp.toLocaleString() + ' bp in GRCh38' : 'non-reference insertion'}) · ${locusNh} HPRC hap${locusNh === 1 ? '' : 's'}</text>
        <g transform="translate(0,14)">
        ${utrEl}
        ${o1El}
        ${o2Break}
        ${drawL1Box(215, 268, pO2Raw, 'ORF2p (EN · RT · Cys)', o2Info, o2Obj, e2)}
        <rect x="486" y="24" width="52" height="25" rx="1" fill="#e0e0e0"/><text x="512" y="40" text-anchor="middle" font-size="9" font-weight="600" fill="#1a1a1a">3' Poly(A)</text>
        <text x="349" y="65" text-anchor="middle" font-size="8.3" fill="${pO2Raw === 0 || o2Info.brk || o2IsStub ? '#a61c1c' : '#6b6b6b'}">${esc(o2Sub)}</text>
        </g>
      </svg></div>
      ${l1Table}</div>`;
  }

  const pGag = dispPctOf(byFt.gag);
  const pPro = dispPctOf(byFt.pro);
  const pPol = dispPctOf(byFt.pol);
  const pEnv = dispPctOf(byFt.env);
  const locBp = (r.start > 0 && r.end > r.start) ? (r.end - r.start) : 0;
  const isGeveEntry = /^GEVE_/i.test(r.raw?.id || '');
  const isFrag = locBp > 50 && locBp < 5000;
  const allShortFrags = linkedOrfs.length > 0 && linkedOrfs.every(o => getOrfLengthProfile(o).isFragment);
    const rmBadgeMap = { provirus_2ltr: '2-LTR provirus', provirus_1ltr: '1-LTR provirus', internal_only: 'internal fragment', ltr_bearing_remnant: 'LTR remnant', solo_ltr: 'solo-LTR', ltr_fragment: 'LTR fragment' };
  const fragBadge = (r.raw?.rm424_struct && isFrag)
    ? ` · RM 4.2.4 ${rmBadgeMap[r.raw.rm424_struct] || r.raw.rm424_struct.replace(/_/g, ' ')} (${locBp.toLocaleString()} bp)`
    : (isFrag ? ` · fragment (${locBp.toLocaleString()} bp)` : '');

  const sibSlices = (isGeveEntry && isFrag) ? findSiblingGeveSlices(r) : [];
  const sibHtml = sibSlices.length
    ? `<div style="margin-top:4px;"><strong>Other gEVE ORF slices of this provirus (&plusmn;15 kb, same strand):</strong> ${sibSlices.map(s => {
        const sBp = (s.end && s.start) ? (s.end - s.start) : 0;
        const sFt = s.raw?.ft ? ` (${s.raw.ft})` : '';
        return `<button type="button" class="act-link mono" onclick="openRecordSheet(DB.byUid['${esc(s.uid)}'])">${esc(s.name)}${esc(sFt)}${sBp ? ' · ' + sBp + ' bp' : ''}</button>`;
      }).join(' <span class="sep-dot">&middot;</span> ')}</div>`
    : '';
  const hasFullParts = Array.isArray(r.raw?.parts) && r.raw.parts.length > 0 && locBp > 0;
  let fullSpanStrip = '';
  if (hasFullParts) {
    const srcLbl = r.raw.psrc === 'retro' ? 'Telescope retro.hg38.v1' : 'UCSC GRCh38 RepeatMasker (strict Dfam pairing)';
    const geveBit = r.raw.geve ? ` &middot; ${r.raw.geve} gEVE ORF segment${r.raw.geve > 1 ? 's' : ''} annotated inside span` : '';
    const cleanLtrSub = (raw) => {
      const s = String(raw || '').trim();
      if (!s || !s.endsWith('_')) return s;
      const cands = [consProf?.l5?.[0], consProf?.l3?.[0]].filter(Boolean);
      const hit = cands.find(c => c.startsWith(s));
      return hit || s.replace(/_+$/, '');
    };
    const ltrBit = [r.raw.ltr5 ? `5' ${cleanLtrSub(r.raw.ltr5)}` : '', r.raw.ltr3 ? `3' ${cleanLtrSub(r.raw.ltr3)}` : ''].filter(Boolean).join(' / ');
    fullSpanStrip = `<div class="note-line" style="font-size:11px;margin-top:5px;"><strong>Exact full-span GRCh38 RepeatMasker architecture:</strong> ${esc(r.raw.ltr || 'provirus')} &middot; ${locBp.toLocaleString()} bp${ltrBit ? ' (' + esc(ltrBit) + ')' : ''} &middot; ${esc(srcLbl)}${geveBit}</div>`;
  }
  const geveExplainBanner = hasFullParts
    ? fullSpanStrip
    : ((isGeveEntry && (isFrag || allShortFrags))
      ? `<div style="margin-top:6px;padding:6px 8px;background:#fffbeb;border:1px solid #f5d08a;border-radius:2px;font-size:11.8px;line-height:1.45;color:#78350f;">
          <strong>Partial element (${locBp ? locBp.toLocaleString() + ' bp' : 'partial'}):</strong> Genotyped across 754 HPRC Rel. 2–3 haplotypes${r.raw?.rm424_struct ? ` (RepeatMasker 4.2.4: <strong>${esc(rmBadgeMap[r.raw.rm424_struct] || r.raw.rm424_struct.replace(/_/g, ' '))}</strong>, ${esc(r.raw.rm424_sub || '')})` : ''}. Any frame below canonical retroviral length (Gag &lt;350 aa, Pro &lt;110 aa, Pol &lt;500 aa, Env &lt;380 aa) is shown as <strong>broken/non-coding DNA</strong>.
          <div id="geve-parent-provirus-note" style="display:none;margin-top:4px;color:#1f2937;"></div>
          ${sibHtml}
        </div>`
      : '');

  const ltr5Click = canZoomLtr ? 'style="cursor:pointer" onclick="zoomLtrTfbs(\'5p\')"' : '';
  const ltr3Click = canZoomLtr ? 'style="cursor:pointer" onclick="zoomLtrTfbs(\'3p\')"' : '';
  const ltrZoomBar = canZoomLtr
    ? `<div class="link-bar" style="margin-top:6px;"><span class="note-line">Zoom into LTR TFBS &amp; ENCODE cCREs:</span><button type="button" class="act-link" onclick="zoomLtrTfbs('5p')">5' LTR</button><span class="sep-dot">&middot;</span><button type="button" class="act-link" onclick="zoomLtrTfbs('3p')">3' LTR</button></div><div id="ltr-zoom-host" style="display:none;"></div>`
    : '';
  const drawLtrBox = (x0, w, which, label) => {
    const cx = x0 + w / 2;
    const clk = which === '5p' ? ltr5Click : ltr3Click;
    return `<g ${clk}><title>${canZoomLtr ? `Click to zoom into ${label} TFBS & ENCODE cCREs` : label}</title>
      <rect x="${x0}" y="23" width="${w}" height="25" rx="1" fill="${isFrag ? '#fafafa' : '#e0e0e0'}" stroke="${canZoomLtr ? '#9aa5b4' : (isFrag ? '#b5b5b5' : 'none')}" stroke-dasharray="${isFrag ? '3,2' : ''}"/>
      <text x="${cx}" y="39" text-anchor="middle" font-size="8.8" font-weight="600" fill="${isFrag ? '#525252' : '#1a1a1a'}">${esc(label)}</text>
    </g>`;
  };

  const segRect = (x0, w, pFallback, lbl, oObj) => {
    const cx = x0 + w / 2;
    const nh = nhOf(oObj);
    const info = describeNonHml2OrfBreak(oObj, nh);
    const p = oObj ? info.pctDisplay : pFallback;
    const prof = oObj ? getOrfLengthProfile(oObj) : null;

    if (oObj && prof && prof.isFragment && p > 0) {
      const fragTip = [
        `${lbl}: no canonical ORF (${prof.aa}/${prof.canon} aa internal-ATG Pfam stub, ${prof.pctCanon}%)`,
        `Chance internal-ATG stub present in ${cntOf(oObj)} HPRC haplotypes (${p}%); NOT an intact ${prof.label} protein`,
        oObj.dom ? `Pfam: ${oObj.dom.replace(/;/g, ', ')}` : '',
        oObj.brk ? `Break: ${formatBreakMechanism(oObj.brk)} (${oObj.brk.v})` : '',
      ].filter(Boolean).join('||');
      return `<g data-tip="${esc(fragTip)}"><title>${esc(fragTip.replace(/\|\|/g, ' · '))}</title><rect x="${x0}" y="23" width="${w}" height="25" rx="1" fill="#cbd5e1" stroke="#475569" stroke-width="0.75"/><text x="${cx}" y="39" text-anchor="middle" font-size="8.4" font-weight="600" fill="#0f172a">${esc(lbl)} 0%</text></g>`;
    }

    if (oObj && prof && prof.isPartial && p > 0) {
      const fracW = Math.max(8, Math.min(w - 5, Math.round((prof.pctCanon / 100) * w)));
      const fillC = '#d97706';
      const strokeC = '#92400e';
      const bgC = '#fef3c7';
      const fragTip = [
        `${lbl} truncated/partial ORF (${prof.aa} aa modal · ${prof.pctCanon}% of ~${prof.canon} aa canonical ${prof.label})`,
        `Present as a ${prof.aa} aa truncated ORF in ${cntOf(oObj)} HPRC haplotypes (${p}%; ${Math.max(0, 100 - p)}% disrupted/absent) — NOT a full-length intact ${prof.label} protein`,
        oObj.max_aa && oObj.max_aa > prof.aa ? `Max observed haplotype ORF: ${oObj.max_aa} aa` : '',
        oObj.dom ? `Pfam: ${oObj.dom.replace(/;/g, ', ')}` : '',
        oObj.brk ? `Break: ${formatBreakMechanism(oObj.brk)} (${oObj.brk.v})` : '',
      ].filter(Boolean).join('||');
      const topTagTxt = w >= 92
        ? `Trunc. ${prof.pctCanon}%${p < 95 ? ` · ${100 - p}% abs` : ''}`
        : `Trunc ${prof.pctCanon}%`;
      const shortLbl = w >= 112
        ? `${lbl} ${prof.aa}aa · ${p}%`
        : (w >= 66 ? `${lbl} ${prof.aa}aa` : `${lbl} ${p}%`);
      const subPct = (w < 112 && w >= 66) ? `<text x="${cx}" y="58" text-anchor="middle" font-size="7.1" fill="${strokeC}">${p}%</text>` : '';
      return `<g data-tip="${esc(fragTip)}"><title>${esc(fragTip)}</title>
        <text x="${cx}" y="17" text-anchor="middle" font-size="7.1" font-weight="700" fill="${strokeC}">${esc(topTagTxt)}</text>
        <rect x="${x0}" y="23" width="${w}" height="25" rx="1" fill="${bgC}" stroke="${strokeC}" stroke-width="0.9" stroke-dasharray="3,2"/>
        <rect x="${x0}" y="23" width="${fracW}" height="25" rx="1" fill="${fillC}" opacity="0.52"/>
        <line x1="${x0 + fracW}" y1="21" x2="${x0 + fracW}" y2="50" stroke="${strokeC}" stroke-width="1.3" stroke-dasharray="2,1.5"/>
        <text x="${cx}" y="39" text-anchor="middle" font-size="8.0" font-weight="700" fill="#1a1a1a" stroke="#ffffff" stroke-width="2.4" paint-order="stroke">${esc(shortLbl)}</text>
        ${subPct}
      </g>`;
    }

    if (info.mode === 'break' && info.frac != null) {
      const bx = x0 + info.frac * w;
      const lblX = Math.max(x0 + 24, Math.min(x0 + w - 24, bx));
      const leftW = Math.max(1, bx - x0);
      const rightX = bx;
      const rightW = Math.max(1, (x0 + w) - rightX);
      const colL = fillOf(p);
      const colR = p < 85 ? mutedFillOf(p) : colL;
      const isSplit = colL !== colR;
      const bTxt = isSplit ? '#0f172a' : txtOf(p);
      const bHalo = isSplit ? ' font-weight="700" stroke="#ffffff" stroke-width="2.6" stroke-linejoin="round" paint-order="stroke"' : ' font-weight="600"';
      return `<g><title>${esc(info.tip)}</title>
        <text x="${lblX.toFixed(1)}" y="17" text-anchor="middle" font-size="7.4" font-weight="700" fill="#a61c1c">${esc(info.tag)}</text>
        <rect x="${x0}" y="23" width="${leftW.toFixed(1)}" height="25" rx="1" fill="${colL}"/>
        <rect x="${rightX.toFixed(1)}" y="23" width="${rightW.toFixed(1)}" height="25" rx="1" fill="${colR}"/>
        <line x1="${bx.toFixed(1)}" y1="19" x2="${bx.toFixed(1)}" y2="51" stroke="#a61c1c" stroke-width="1.8"/>
        <text x="${cx}" y="39" text-anchor="middle" font-size="9"${bHalo} fill="${bTxt}">${esc(lbl)} ${p}%</text>
      </g>`;
    }

    if (info.mode === 'len_break' && info.frac != null) {
      const bx = x0 + info.frac * w;
      const lblX = Math.max(x0 + 24, Math.min(x0 + w - 24, bx));
      return `<g><title>${esc(info.tip)}</title>
        <text x="${lblX.toFixed(1)}" y="17" text-anchor="middle" font-size="7.4" font-weight="700" fill="#0b57a4">${esc(info.tag)}</text>
        <rect x="${x0}" y="23" width="${w}" height="25" rx="1" fill="${fillOf(p)}"/>
        <line x1="${bx.toFixed(1)}" y1="21" x2="${bx.toFixed(1)}" y2="50" stroke="#ffffff" stroke-width="1.4" stroke-dasharray="2.5,2"/>
        <text x="${cx}" y="39" text-anchor="middle" font-size="9" font-weight="600" fill="${txtOf(p)}">${esc(lbl)} ${p}%</text>
      </g>`;
    }

    let topTag = '';
    if (info.mode === 'res_note') {
      topTag = `<text x="${cx}" y="17" text-anchor="middle" font-size="7.5" font-weight="700" fill="#0b57a4">${esc(info.tag)}</text>`;
    } else if (!isFrag && p > 0 && p < 95) {
      topTag = `<text x="${cx}" y="17" text-anchor="middle" font-size="7.5" font-weight="700" fill="#a61c1c">${100 - p}% disrupted</text>`;
    }
    if (isFrag && p === 0) {
      return `${topTag}<rect x="${x0}" y="23" width="${w}" height="25" rx="1" fill="#fafafa" stroke="#b5b5b5" stroke-dasharray="3,2"/><text x="${cx}" y="39" text-anchor="middle" font-size="8.2" fill="#767676">${esc(lbl)} ${isGeveEntry ? 'not in seed' : 'trunc./0%'}</text>`;
    }
    return `${topTag}<rect x="${x0}" y="23" width="${w}" height="25" rx="1" fill="${fillOf(p)}"/><text x="${cx}" y="39" text-anchor="middle" font-size="9" font-weight="600" fill="${txtOf(p)}">${esc(lbl)} ${p}%</text>`;
  };

  const hervProf = (consProf && consProf.kind === 'herv') ? consProf : null;
  const mechNoteFor = (oObj, baseTxt, gKey = '') => {
    const prof = oObj ? getOrfLengthProfile(oObj) : null;
    const fragPref = (prof && prof.isFragment)
      ? `No canonical ORF (${prof.aa}/${prof.canon} aa internal-ATG Pfam stub, ${prof.pctCanon}%, not intact) · `
      : ((prof && prof.isPartial) ? `Truncated/partial ORF: ${prof.aa}/${prof.canon} aa (${prof.pctCanon}%) · ` : '');
    if (oObj?.brk) return `${fragPref}${formatBreakMechanism(oObj.brk)} (${oObj.brk.v}) · ${baseTxt}`;
    let retFrac = null;
    if (gKey && hervProf && Array.isArray(hervProf.cov)) {
      const consMap = (typeof DB !== 'undefined' && DB?.consProfiles?.cons) || {};
      const cons = consMap[hervProf.cons] || consMap[hervProf.gref] || null;
      const gm = cons?.genes?.[gKey];
      if (gm && gm.e > gm.s) {
        const ret = intersectIntervals(hervProf.cov, gm.s, gm.e).reduce((a, [s, e]) => a + (e - s), 0);
        retFrac = ret / (gm.e - gm.s);
      }
    }
    const cBrk = gKey ? formatConsGeneBreaksInline(hervProf?.gb?.[gKey], 3, retFrac) : '';
    if (cBrk) return `${fragPref}${cBrk} · ${baseTxt}`;
    if (retFrac != null && retFrac < 0.08) return `${fragPref}Deleted / absent in GRCh38 · ${baseTxt}`;
    return fragPref + baseTxt;
  };
  const routeIntactCell = (oObj, pVal, gKey = '') => {
    if (!oObj) {
      if (!(r.raw?.nh > 0) && hervProf && gKey) {
        const gb = hervProf.gb?.[gKey];
        if (gb && (gb.cov || 0) >= 80 && !gb.ns && !gb.nf && !gb.nst) return `<span style="color:#0b57a4;"><strong>Intact in GRCh38</strong> <small>(HPRC not scored)</small></span>`;
        if (gb && (gb.cov || 0) < 10) return `<span class="note-line">Deleted in GRCh38 <small>(HPRC not scored)</small></span>`;
        return `<span class="note-line">Disrupted in GRCh38 <small>(HPRC not scored)</small></span>`;
      }
      return isGeveEntry && isFrag ? 'Not in seed window' : `0/${locusNh} (0%)`;
    }
    const prof = getOrfLengthProfile(oObj);
    const oDen = nhOf(oObj) || locusNh;
    const exactPct = oDen > 0 ? fmtRatioPct(oObj.n_int, oDen) : `${pVal}%`;
    if (prof.isFragment && (oObj.n_int > 0 || pVal > 0)) return `<span class="note-line">0% intact <small>(${prof.aa}/${prof.canon} aa internal-ATG stub in ${oObj.n_int}/${oDen}, ${exactPct})</small></span>`;
    if (prof.isMixedFull && prof.nFull > 0) {
      const rem = Math.max(0, (oObj.n_int || 0) - prof.nFull);
      return `<span style="color:#92400e;"><strong>${prof.nFull}/${oDen}</strong> (${fmtRatioPct(prof.nFull, oDen)} full ${prof.fullAa || prof.aa} aa${rem > 0 ? ` · +${rem} partial/frag` : ''})</span>`;
    }
    if (prof.isPartial && (oObj.n_int > 0 || pVal > 0)) return `<span style="color:#92400e;"><strong>${oObj.n_int}/${oDen}</strong> (${exactPct} · partial ${prof.aa}/${prof.canon} aa)</span>`;
    return `<strong>${cntOf(oObj)}</strong> (${exactPct})`;
  };

  const isCandSubRaw = r.raw?.sub === 'HERV_HMM_candidate' || r.raw?.sub === 'RVT_candidate' || r.raw?.fam === 'HERV_ORF_Discovery' || r.raw?.fam === 'RT_Coding_Retroelement';
  const effSubDisp = cleanSubLabel(isCandSubRaw ? (r.raw?.rm424_sub || hervProf?.sub || r.raw?.sub || r.raw?.fam) : (r.raw?.sub || r.raw?.fam || hervProf?.sub));

  if (hervProf) {
    const cladeTitle = clade === 'beta_hervk'
      ? `Class II Betaretrovirus-like (${esc(effSubDisp)}) architecture`
      : (clade === 'spuma_hervl'
        ? `Class III Spumaretrovirus-like (${esc(effSubDisp)}) architecture`
        : (clade === 'metaviridae'
          ? `Metaviridae / Gypsy-like (${esc(effSubDisp)}) architecture`
          : `Class I / HERV (${esc(effSubDisp)}) provirus architecture`));
    const isSpuma = clade === 'spuma_hervl';
    const isBeta = clade === 'beta_hervk';
    const hasSpumaEnv = Boolean(hervProf?.gb?.env || ((typeof DB !== 'undefined' && (DB?.consProfiles?.cons?.[hervProf.cons] || DB?.consProfiles?.cons?.[hervProf.gref])?.genes?.env)));
    const gagReqNote = (pGag === 0 || (byFt.gag && getOrfLengthProfile(byFt.gag).isFragment)) ? ' · no Gag ORF (cannot form Gag-Pro-Pol)' : '';
    const proDomStr = byFt.pro?.dom || '';
    const proHasDut = /dutpase/i.test(proDomStr);
    const proHasPr = /\b(rvp|rvp_2|asp_protease)\b/i.test(proDomStr);
    const proRowLbl = (proHasDut && !proHasPr)
      ? (isSpuma ? 'dUTPase' : 'Pro (dUTPase)')
      : ((proHasDut && proHasPr) ? 'Pro (dUTPase · PR)' : 'Pro (PR)');
    const routeTbl = `<div class="table-surface"><table>
      <thead><tr><th>Canonical Route</th><th>Mechanism / Exact Breaks</th><th>Domain ORF Status</th></tr></thead>
      <tbody>
        <tr><td class="mono"><strong>Gag</strong></td><td class="note-line">${esc(mechNoteFor(byFt.gag, 'AUG start on unspliced full-length transcript', 'gag'))}</td><td class="mono">${routeIntactCell(byFt.gag, pGag, 'gag')}</td></tr>
        <tr><td class="mono"><strong>${proRowLbl}</strong></td><td class="note-line">${esc(mechNoteFor(byFt.pro, isBeta ? 'Gag-Pro via −1 frameshift' : (isSpuma ? (proHasDut && !proHasPr ? '3\' dUTPase domain (HERV-L clade)' : 'Protease domain on spliced Pro-Pol mRNA') : 'In-frame UAG readthrough from Gag' + gagReqNote), 'pro'))}</td><td class="mono">${routeIntactCell(byFt.pro, pPro, 'pro')}</td></tr>
        <tr><td class="mono"><strong>Pol (RT · RH · IN)</strong></td><td class="note-line">${esc(mechNoteFor(byFt.pol, isBeta ? 'Gag-Pro-Pol via second −1 frameshift' : (isSpuma ? 'Independent spliced Pol mRNA' : 'In-frame downstream of Pro' + gagReqNote), 'pol'))}</td><td class="mono">${routeIntactCell(byFt.pol, pPol, 'pol')}</td></tr>
        <tr><td class="mono"><strong>Env</strong></td><td class="note-line">${isSpuma && !hasSpumaEnv ? 'Absent in canonical HERV-L / ERVL clade' : esc(mechNoteFor(byFt.env, isSpuma ? "3' env-like region in subfamily consensus" : 'Spliced subgenomic envelope mRNA', 'env'))}</td><td class="mono">${isSpuma && !hasSpumaEnv && !pEnv ? 'Absent' : routeIntactCell(byFt.env, pEnv, 'env')}</td></tr>
      </tbody>
    </table></div>`;
    return renderTeConsensusSchematicSvg(r, hervProf, linkedOrfs, l1, {
      heading: cladeTitle,
      extraBelow: sibHtml ? `<div class="note-line" style="font-size:11px;margin-top:4px;">${sibHtml}</div>` : '',
      tableAfter: routeTbl,
    });
  }

  if (clade === 'beta_hervk') {
    const fsTip = '−1 nt ribosomal frameshift (no DNA/RNA gap)||Overlapping reading frames: the ribosome shifts −1 nt on a slippery site without any intergenic spacer or deletion.';
    return `<div class="sheet-sec"><h4>Class II Betaretrovirus-like (${esc(effSubDisp)}) architecture &amp; frameshift routes</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 96" width="100%" style="display:block;">
        <text x="2" y="12" font-size="9.5" font-weight="600" fill="#4d4d4d">${esc(effSubDisp || 'HERV-K')} Class II provirus${esc(fragBadge)} · ${locusNh} HPRC haplotypes</text>
        <g transform="translate(0,14)">
        ${drawLtrBox(2, 44, '5p', "5' LTR")}
        <g transform="translate(0,-4)">${segRect(48, 100, pGag, 'Gag', byFt.gag)}</g>
        <g transform="translate(0,0)">${segRect(140, 74, pPro, 'Pro', byFt.pro)}<rect x="140" y="23" width="74" height="25" rx="1" fill="none" stroke="#ffffff" stroke-width="0.9" pointer-events="none"/></g>
        <g transform="translate(0,4)">${segRect(211, 140, pPol, 'Pol', byFt.pol)}<rect x="211" y="23" width="140" height="25" rx="1" fill="none" stroke="#ffffff" stroke-width="0.9" pointer-events="none"/></g>
        <g transform="translate(0,0)">${segRect(349, 143, pEnv, 'Env', byFt.env)}<rect x="349" y="23" width="143" height="25" rx="1" fill="none" stroke="#ffffff" stroke-width="0.9" pointer-events="none"/></g>
        ${drawLtrBox(494, 44, '3p', "3' LTR")}
        <g data-tip="${esc(fsTip)}"><title>${esc(fsTip)}</title><line x1="144" y1="49" x2="144" y2="57" stroke="#64748b" stroke-width="0.9"/><text x="144" y="66" text-anchor="middle" font-size="8.2" fill="#475569">−1 fs</text></g>
        <g data-tip="${esc(fsTip)}"><title>${esc(fsTip)}</title><line x1="212" y1="53" x2="212" y2="57" stroke="#64748b" stroke-width="0.9"/><text x="212" y="66" text-anchor="middle" font-size="8.2" fill="#475569">−1 fs</text></g>
        <text x="421" y="66" text-anchor="middle" font-size="8.2" fill="#6b6b6b">Spliced subgenomic Env</text>
        <text x="270" y="78" text-anchor="middle" font-size="7.4" fill="#64748b">Staggered boxes = overlapping reading frames (no physical DNA/RNA gap)</text>
        </g>
      </svg>${geveExplainBanner}${ltrZoomBar}</div>
      <div class="table-surface"><table>
        <thead><tr><th>Canonical Route</th><th>Betaretrovirus Mechanism / Break</th><th>Domain ORF Status</th></tr></thead>
        <tbody>
          <tr><td class="mono"><strong>Gag</strong></td><td class="note-line">${esc(mechNoteFor(byFt.gag, 'AUG start on unspliced full-length transcript'))}</td><td class="mono">${routeIntactCell(byFt.gag, pGag)}</td></tr>
          <tr><td class="mono"><strong>Pro (PR)</strong></td><td class="note-line">${esc(mechNoteFor(byFt.pro, 'Translated as Gag-Pro via −1 frameshift (requires intact Gag)'))}</td><td class="mono">${routeIntactCell(byFt.pro, pPro)}</td></tr>
          <tr><td class="mono"><strong>Pol (RT · RH · IN)</strong></td><td class="note-line">${esc(mechNoteFor(byFt.pol, 'Translated as Gag-Pro-Pol via second −1 frameshift (requires Gag + Pro)'))}</td><td class="mono">${routeIntactCell(byFt.pol, pPol)}</td></tr>
          <tr><td class="mono"><strong>Env</strong></td><td class="note-line">${esc(mechNoteFor(byFt.env, 'Spliced subgenomic envelope mRNA'))}</td><td class="mono">${routeIntactCell(byFt.env, pEnv)}</td></tr>
        </tbody>
      </table></div></div>`;
  }

  if (clade === 'spuma_hervl') {
    return `<div class="sheet-sec"><h4>Class III Spumaretrovirus-like (${esc(effSubDisp)}) architecture &amp; translation</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 94" width="100%" style="display:block;">
        <text x="2" y="12" font-size="9.5" font-weight="600" fill="#4d4d4d">${esc(effSubDisp || 'HERV-L')} Class III provirus${esc(fragBadge)} · ${locusNh} HPRC haplotypes</text>
        <g transform="translate(0,12)">
        ${drawLtrBox(2, 50, '5p', "5' LTR")}
        ${segRect(55, 118, pGag, 'Gag', byFt.gag)}
        ${segRect(176, 68, pPro, 'Pro', byFt.pro)}
        ${segRect(244, 166, pPol, 'Pol', byFt.pol)}
        <line x1="244" y1="23" x2="244" y2="48" stroke="#ffffff" stroke-width="1" pointer-events="none"/>
        <rect x="413" y="23" width="72" height="25" rx="1" fill="#f5f5f5" stroke="#cccccc" stroke-dasharray="3,2"/><text x="449" y="39" text-anchor="middle" font-size="8.5" fill="#6b6b6b">No Env</text>
        ${drawLtrBox(488, 50, '3p', "3' LTR")}
        <text x="293" y="70" text-anchor="middle" font-size="8.1" fill="#6b6b6b">Spumavirus-like spliced Pro-Pol mRNA (shown separately; dashed outline = canonical full length)</text>
        </g>
      </svg>${geveExplainBanner}${ltrZoomBar}</div>
      <div class="table-surface"><table>
        <thead><tr><th>Canonical Route</th><th>Class III / Spumavirus-Like Mechanism</th><th>Domain ORF Status</th></tr></thead>
        <tbody>
          <tr><td class="mono"><strong>Gag</strong></td><td class="note-line">${esc(mechNoteFor(byFt.gag, 'Unspliced full-length transcript'))}</td><td class="mono">${routeIntactCell(byFt.gag, pGag)}</td></tr>
          <tr><td class="mono"><strong>${/dutpase/i.test(byFt.pro?.dom || '') ? 'dUTPase' : 'Pro (PR)'}</strong></td><td class="note-line">${esc(mechNoteFor(byFt.pro, /dutpase/i.test(byFt.pro?.dom || '') ? '3\' dUTPase domain (HERV-L clade)' : 'Protease domain on spliced Pro-Pol mRNA'))}</td><td class="mono">${routeIntactCell(byFt.pro, pPro)}</td></tr>
          <tr><td class="mono"><strong>Pol (RT · IN · dUTPase)</strong></td><td class="note-line">${esc(mechNoteFor(byFt.pol, 'Independent spliced Pol mRNA (distinct from Gag-Pol fusion)'))}</td><td class="mono">${routeIntactCell(byFt.pol, pPol)}</td></tr>
          <tr><td class="mono"><strong>Env</strong></td><td class="note-line">Absent in canonical HERV-L / ERVL clade</td><td class="mono">${pEnv ? routeIntactCell(byFt.env, pEnv) : 'Absent'}</td></tr>
        </tbody>
      </table></div></div>`;
  }

  if (clade === 'metaviridae') {
    return `<div class="sheet-sec"><h4>Metaviridae / Gypsy-like LTR retrotransposon architecture</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 94" width="100%" style="display:block;">
        <text x="2" y="12" font-size="9.5" font-weight="600" fill="#4d4d4d">${esc(r.raw?.sub || r.raw?.fam || 'Metaviridae')}${esc(fragBadge)} · ${locusNh} HPRC haplotypes</text>
        <g transform="translate(0,12)">
        ${drawLtrBox(2, 50, '5p', "5' LTR")}
        ${segRect(55, 140, Math.max(pGag, dispPctOf(byFt.capsid)), byFt.capsid ? 'Capsid' : 'Gag', byFt.gag || byFt.capsid)}
        ${segRect(198, 70, pPro, 'Pro', byFt.pro)}
        ${segRect(268, 217, pPol, 'Pol', byFt.pol)}
        <line x1="268" y1="23" x2="268" y2="48" stroke="#ffffff" stroke-width="1" pointer-events="none"/>
        ${drawLtrBox(488, 50, '3p', "3' LTR")}
        <text x="270" y="70" text-anchor="middle" font-size="8.1" fill="#6b6b6b">Metaviridae LTR retrotransposon (Ty3/Gypsy) · Pro and Pol shown separately; dashed outline = canonical full length</text>
        </g>
      </svg>${geveExplainBanner}${ltrZoomBar}</div></div>`;
  }

  if (clade === 'other_rt') {
    const orfs = (linkedOrfs && linkedOrfs.length) ? linkedOrfs.slice(0, 4) : [];
    const isNonref = r.raw?.rs === 'empty_site' || r.raw?.rs === 'ABSENT';
    const subClean = cleanSubLabel(r.raw?.sub || r.raw?.fam || 'Retroelement');
    const famClean = cleanSubLabel(r.raw?.fam || 'Retroelement');
    const insBp = Number(r.raw?.ins_bp || 0);
    const insLbl = insBp > 0 ? `+${insBp >= 1000 ? (insBp / 1000).toFixed(1) + ' kb' : insBp + ' bp'}` : '';
    const pfPct = r.raw?.nh > 0 ? fmtRatioPct(r.raw.np, r.raw.nh) : `${((r.raw?.pf || 0) * 100).toFixed(1)}%`;
    const isHmmCand = /HMM_candidate|RVT_candidate/i.test(String(r.raw?.sub || '')) || /HERV_ORF_Discovery|RT_Coding_Retroelement/i.test(String(r.raw?.fam || ''));
    const innerX = 58, innerW = 424;
    let innerSvg = '';
    if (orfs.length) {
      innerSvg += `<rect x="${innerX}" y="20" width="${innerW}" height="32" rx="1.5" fill="#f8fafc" stroke="#64748b" stroke-width="0.9" stroke-dasharray="3,2"/>`;
      const padIn = 6;
      const bw = Math.floor((innerW - padIn * 2 - (orfs.length - 1) * 6) / orfs.length);
      innerSvg += orfs.map((o, idx) => {
        const x0 = innerX + padIn + idx * (bw + 6);
        const oProf = getOrfLengthProfile(o);
        const oNh = nhOf(o) || locusNh;
        const domTxt = humanizePfamDomains(o.dom);
        const ftLbl = formatOrfLabel(o, '').title;
        const kindTag = oProf.isFragment ? 'stub' : (oProf.isPartial ? 'partial' : 'ORF');
        const fillC = oProf.isFragment ? '#cbd5e1' : (oProf.isPartial ? '#d97706' : '#0b57a4');
        const strokeC = oProf.isFragment ? '#475569' : (oProf.isPartial ? '#92400e' : '#1e3a5f');
        const txtC = oProf.isFragment ? '#0f172a' : '#ffffff';
        const oPct = oNh > 0 ? fmtRatioPct(o.n_int, oNh) : '';
        const boxTxt = trimText(`${ftLbl}: ${domTxt} (${o.mod_aa || oProf.aa} aa ${kindTag}${oPct ? ', ' + oPct : ''})`, Math.max(14, Math.floor(bw / 4.8)));
        const tip = `${ftLbl} (${domTxt})||${o.mod_aa || oProf.aa} aa ${kindTag} (${oProf.pctCanon}% of ~${oProf.canon} aa canonical ${oProf.label})||Present in ${o.n_int}/${oNh} HPRC haplotypes${oPct ? ' (' + oPct + ')' : ''}`;
        return `<g data-tip="${esc(tip)}"><title>${esc(tip.replace(/\|\|/g, ' · '))}</title><rect x="${x0}" y="25" width="${bw}" height="22" rx="1" fill="${fillC}" stroke="${strokeC}" stroke-width="0.8"/><text x="${x0 + bw / 2}" y="39" text-anchor="middle" font-size="8.0" font-weight="600" fill="${txtC}">${esc(boxTxt)}</text></g>`;
      }).join('');
    } else {
      const spanWord = isNonref ? (insLbl ? `${insLbl} unclassified non-ref insertion` : 'Unclassified non-ref insertion') : `${locBp > 0 ? locBp.toLocaleString() + ' bp ' : ''}unclassified candidate region`;
      innerSvg = `<rect x="${innerX}" y="22" width="${innerW}" height="28" rx="1.5" fill="#f1f5f9" stroke="#64748b" stroke-width="0.9" stroke-dasharray="3,2"/><text x="${innerX + innerW / 2}" y="39" text-anchor="middle" font-size="8.6" font-weight="600" fill="#334155">${esc(spanWord)} · no &ge;100 aa Pfam ORF scored</text>`;
    }
    const hdrLine = isNonref
      ? `${subClean} · ${insLbl ? insLbl + ' ' : ''}non-reference insertion (${r.raw?.nh > 0 ? `${r.raw.np}/${r.raw.nh} haps, ${pfPct}` : pfPct})`
      : `${subClean} · ${locBp ? locBp.toLocaleString() + ' bp in GRCh38' : 'retroelement locus'} (${r.raw?.nh > 0 ? `${r.raw.np}/${r.raw.nh} haps, ${pfPct}` : `${locusNh} HPRC haps`})`;
    const subCaption = isNonref
      ? `Absent from GRCh38 (empty pre-integration site) · ${orfs.length ? 'detected Pfam-HMM domain ORF(s) shown (not to scale)' : 'no ≥100 aa Pfam ORF retained in filtered scan'}`
      : `${famClean} locus · ${orfs.length ? 'detected Pfam-HMM domain ORF(s) shown (not to scale)' : 'no ≥100 aa Pfam ORF retained in filtered scan'}`;
    const explainNote = isHmmCand
      ? `<div class="note-line" style="font-size:11.2px;margin-top:4px;line-height:1.45;"><strong>Unclassified Pfam-HMM discovery candidate:</strong> ${isNonref ? `This non-reference insertion${insBp ? ' (median ' + insBp.toLocaleString() + ' bp in HPRC assemblies)' : ''} is absent from GRCh38 and was flagged by scanning assembled insertions for retroviral Pfam-HMM domains.` : `This GRCh38 locus (${locBp.toLocaleString()} bp) was flagged by a retroviral Pfam-HMM scan.`} Exact retroelement subfamily and LTR boundaries are not resolved here because a RepeatMasker breakdown of the inserted/candidate sequence is not stored in this catalog.</div>`
      : '';
    return `<div class="sheet-sec"><h4>${isHmmCand ? (isNonref ? 'Unclassified non-reference insertion (Pfam-HMM)' : 'Unclassified retroelement candidate (Pfam-HMM)') : 'Retroelement architecture &amp; coding domains'}</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 80" width="100%" style="display:block;">
        <text x="2" y="12" font-size="9.6" font-weight="600" fill="#4d4d4d">${esc(hdrLine)}</text>
        <g transform="translate(0,8)">
        <rect x="2" y="24" width="52" height="24" rx="1" fill="#e6e6e6"/><text x="28" y="39" text-anchor="middle" font-size="8.4" fill="#1a1a1a">5' flank</text>
        ${innerSvg}
        <rect x="486" y="24" width="52" height="24" rx="1" fill="#e6e6e6"/><text x="512" y="39" text-anchor="middle" font-size="8.4" fill="#1a1a1a">3' flank</text>
        <text x="270" y="65" text-anchor="middle" font-size="8.2" fill="#6b6b6b">${esc(subCaption)}</text>
        </g>
      </svg>${explainNote}</div></div>`;
  }

  // Class I Gammaretrovirus-like (HERV-W, HERV-H, HERV-E, HERV-9, HERV-R, HERV-T, HERV-I, HERV-Fb1, etc.)
  // Draw Pro and Pol flush (same reading frame after UAG readthrough) but separately so partial Pro never hides disrupted Pol.
  const gagReqNote = pGag === 0 ? ' · no Gag ORF (cannot form Gag-Pro-Pol)' : '';
  return `<div class="sheet-sec"><h4>Class I Gammaretrovirus-like (${esc(effSubDisp)}) architecture &amp; translation</h4>
    <div class="svg-flat"><svg viewBox="0 0 540 94" width="100%" style="display:block;">
      <text x="2" y="12" font-size="9.5" font-weight="600" fill="#4d4d4d">${esc(effSubDisp)} Class I provirus${esc(fragBadge)} · ${locusNh} HPRC haplotypes</text>
      <g transform="translate(0,12)">
      ${drawLtrBox(2, 44, '5p', "5' LTR")}
      ${segRect(48, 108, pGag, 'Gag', byFt.gag)}
      ${segRect(156, 68, pPro, 'Pro', byFt.pro)}
      ${segRect(224, 134, pPol, 'Pol', byFt.pol)}
      <line x1="156" y1="22" x2="156" y2="50" stroke="#ffffff" stroke-width="1.2" pointer-events="none"/>
      <line x1="156" y1="22" x2="156" y2="50" stroke="#475569" stroke-width="0.9" stroke-dasharray="2,1.5" pointer-events="none"/>
      <line x1="224" y1="23" x2="224" y2="48" stroke="#ffffff" stroke-width="1.0" pointer-events="none"/>
      ${segRect(358, 134, pEnv, 'Env', byFt.env)}
      <line x1="358" y1="23" x2="358" y2="48" stroke="#ffffff" stroke-width="0.9" pointer-events="none"/>
      ${drawLtrBox(494, 44, '3p', "3' LTR")}
      <text x="156" y="70" text-anchor="middle" font-size="7.8" fill="#6b6b6b" data-tip="In-frame UAG stop-codon suppression (no DNA/RNA gap)">UAG readthrough</text>
      <text x="291" y="70" text-anchor="middle" font-size="7.6" fill="#6b6b6b">Pro &amp; Pol scored separately (dashed = canonical length)</text>
      <text x="425" y="70" text-anchor="middle" font-size="7.8" fill="#6b6b6b">Spliced Env</text>
      </g>
    </svg>${geveExplainBanner}${ltrZoomBar}</div>
    <div class="table-surface"><table>
      <thead><tr><th>Canonical Route</th><th>Gammaretrovirus Mechanism / Break</th><th>Domain ORF Status</th></tr></thead>
      <tbody>
        <tr><td class="mono"><strong>Gag</strong></td><td class="note-line">${esc(mechNoteFor(byFt.gag, 'AUG start on unspliced full-length transcript'))}</td><td class="mono">${routeIntactCell(byFt.gag, pGag)}</td></tr>
        <tr><td class="mono"><strong>Pro (PR)</strong></td><td class="note-line">${esc(mechNoteFor(byFt.pro, 'In-frame UAG readthrough from Gag (lacks own AUG)' + gagReqNote))}</td><td class="mono">${routeIntactCell(byFt.pro, pPro)}</td></tr>
        <tr><td class="mono"><strong>Pol (RT · RH · IN)</strong></td><td class="note-line">${esc(mechNoteFor(byFt.pol, 'In-frame downstream of Pro (Gag-Pro-Pol fusion)' + gagReqNote))}</td><td class="mono">${routeIntactCell(byFt.pol, pPol)}</td></tr>
        <tr><td class="mono"><strong>Env</strong></td><td class="note-line">${esc(mechNoteFor(byFt.env, 'Spliced subgenomic envelope mRNA'))}</td><td class="mono">${routeIntactCell(byFt.env, pEnv)}</td></tr>
      </tbody>
    </table></div></div>`;
}

function renderMeiOrSoloSchematicSvg(r) {
  const x = r.raw;
  if (r.kind === 'mei' && x.cls === 'Alu') {
    const isTrunc = (x.len || 300) < 250;
    return `<div class="sheet-sec"><h4>Alu SINE architecture (LINE-1 trans-mobilized)</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 68" width="100%" style="display:block;">
        <text x="2" y="13" font-size="10" font-weight="600" fill="#4d4d4d">${esc(x.sub)} · ${x.len} bp ${isTrunc ? '5\'-truncated ' : ''}non-autonomous SINE (${x.src === 'NONREF' ? 'non-reference insertion' : 'GRCh38 polymorphic allele'})</text>
        <rect x="2" y="23" width="44" height="22" rx="1" fill="#e6e6e6"/><text x="24" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">5' TSD</text>
        <rect x="49" y="23" width="160" height="22" rx="1" fill="${isTrunc ? '#fafafa' : '#0b57a4'}" stroke="${isTrunc ? '#a61c1c' : 'none'}" stroke-dasharray="${isTrunc ? '3,2' : ''}"/><text x="129" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="${isTrunc ? '#a61c1c' : '#ffffff'}">${isTrunc ? '5\' trunc. Left monomer' : 'Left monomer (A/B box)'}</text>
        <rect x="212" y="23" width="44" height="22" rx="1" fill="#d4d4d4"/><text x="234" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">A-link</text>
        <rect x="259" y="23" width="168" height="22" rx="1" fill="#2c4c76"/><text x="343" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">Right monomer</text>
        <rect x="430" y="23" width="60" height="22" rx="1" fill="#e0e0e0"/><text x="460" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">Poly(A)</text>
        <rect x="493" y="23" width="45" height="22" rx="1" fill="#e6e6e6"/><text x="515" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">3' TSD</text>
        <text x="270" y="60" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Non-coding · Pol III internal promoter · frequently donates splice sites, enhancers, or exonized Alu cassettes</text>
      </svg></div></div>`;
  }
  if (r.kind === 'mei' && x.cls === 'SVA') {
    const isTrunc = (x.len || 1800) < 1200;
    return `<div class="sheet-sec"><h4>SVA composite retroposon architecture (LINE-1 trans-mobilized)</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 68" width="100%" style="display:block;">
        <text x="2" y="13" font-size="10" font-weight="600" fill="#4d4d4d">${esc(x.sub)} · ${x.len.toLocaleString()} bp ${isTrunc ? '5\'-truncated ' : ''}hominid-specific composite retroposon</text>
        <rect x="2" y="23" width="38" height="22" rx="1" fill="#e6e6e6"/><text x="21" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">TSD</text>
        <rect x="43" y="23" width="76" height="22" rx="1" fill="${isTrunc ? '#fafafa' : '#525252'}" stroke="${isTrunc ? '#a61c1c' : 'none'}" stroke-dasharray="${isTrunc ? '3,2' : ''}"/><text x="81" y="37" text-anchor="middle" font-size="8.5" font-weight="600" fill="${isTrunc ? '#a61c1c' : '#ffffff'}">${isTrunc ? '5\' trunc.' : '(CCCTCT)n'}</text>
        <rect x="122" y="23" width="90" height="22" rx="1" fill="${isTrunc ? '#fafafa' : '#2c4c76'}" stroke="${isTrunc ? '#a61c1c' : 'none'}" stroke-dasharray="${isTrunc ? '3,2' : ''}"/><text x="167" y="37" text-anchor="middle" font-size="8.5" font-weight="600" fill="${isTrunc ? '#a61c1c' : '#ffffff'}">Alu-like</text>
        <rect x="215" y="23" width="120" height="22" rx="1" fill="#0b57a4"/><text x="275" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">VNTR (GC-rich)</text>
        <rect x="338" y="23" width="110" height="22" rx="1" fill="#945200"/><text x="393" y="37" text-anchor="middle" font-size="8.5" font-weight="600" fill="#ffffff">SINE-R (HERV-K)</text>
        <rect x="451" y="23" width="46" height="22" rx="1" fill="#e0e0e0"/><text x="474" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">Poly(A)</text>
        <rect x="500" y="23" width="38" height="22" rx="1" fill="#e6e6e6"/><text x="519" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">TSD</text>
        <text x="270" y="60" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Mobilized in trans by LINE-1 ORF1p/ORF2p · VNTR &amp; SINE-R carry potent regulatory / KRAB-ZNF targets</text>
      </svg></div></div>`;
  }
  if (r.kind === 'mei' && x.cls === 'LINE1') {
    const len = x.len || 0;
    const isFull = len >= 5800;
    const frac = Math.min(1, Math.max(0.05, len / 6030));
    const breakX = isFull ? 44 : Math.round(486 - frac * 442);
    const retainsO1 = breakX < 185;
    const pctLen = Math.round(frac * 100);
    const o2Start = !isFull && breakX > 218 ? breakX : 218;
    const o2RetW = Math.max(12, 486 - o2Start);
    const o2MidX = o2Start + o2RetW / 2;
    const o2Lbl = isFull
      ? 'ORF2p (EN · RT · Cys)'
      : (o2RetW >= 165 ? 'ORF2p (3\' retained)' : (o2RetW >= 78 ? '3\' ORF2p' : '3\''));
    return `<div class="sheet-sec"><h4>LINE-1 mobile element architecture (${isFull ? 'full-length' : '5\'-truncated'})</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 88" width="100%" style="display:block;">
        <text x="2" y="12" font-size="9.5" font-weight="600" fill="#4d4d4d">${esc(x.sub || 'L1HS')} · ${len.toLocaleString()} bp (${pctLen}% of ~6,030 bp L1) · ${x.src === 'NONREF' ? 'HGSVC3 non-ref' : 'GRCh38 polymorphic'}</text>
        <g transform="translate(0,14)">
        <rect x="2" y="23" width="39" height="24" rx="1" fill="#e6e6e6"/><text x="21" y="38" text-anchor="middle" font-size="8" fill="#1a1a1a">TSD</text>
        <rect x="44" y="23" width="60" height="24" rx="1" fill="${isFull ? '#e0e0e0' : '#fafafa'}" stroke="${isFull ? 'none' : '#a61c1c'}" stroke-dasharray="${isFull ? '' : '3,2'}"/><text x="74" y="38" text-anchor="middle" font-size="8.5" fill="${isFull ? '#1a1a1a' : '#a61c1c'}">${isFull ? '5\' UTR' : '5\' trunc.'}</text>
        <rect x="107" y="23" width="108" height="24" rx="1" fill="${retainsO1 ? '#2c4c76' : '#fafafa'}" stroke="${retainsO1 ? 'none' : '#a61c1c'}" stroke-dasharray="${retainsO1 ? '' : '3,2'}"/><text x="161" y="38" text-anchor="middle" font-size="8.5" font-weight="600" fill="${retainsO1 ? '#ffffff' : '#a61c1c'}">${retainsO1 ? 'ORF1p' : 'ORF1p lost'}</text>
        ${!isFull && breakX > 218 ? `<rect x="218" y="23" width="${Math.max(4, breakX - 218)}" height="24" rx="1" fill="#fafafa" stroke="#a61c1c" stroke-dasharray="3,2"/>` : ''}
        <rect x="${o2Start}" y="23" width="${o2RetW}" height="24" rx="1" fill="#0b57a4"/>
        <text x="${o2MidX.toFixed(1)}" y="38" text-anchor="middle" font-size="8.8" font-weight="600" fill="#ffffff">${o2Lbl}</text>
        ${!isFull ? `<line x1="${breakX}" y1="17" x2="${breakX}" y2="52" stroke="#a61c1c" stroke-width="1.8"/><text x="${Math.min(440, Math.max(85, breakX))}" y="14" text-anchor="middle" font-size="8" font-weight="700" fill="#a61c1c">// 5' break (${len.toLocaleString()} bp retained)</text>` : ''}
        <rect x="489" y="23" width="49" height="24" rx="1" fill="#e0e0e0"/><text x="513" y="38" text-anchor="middle" font-size="8.5" font-weight="600" fill="#1a1a1a">Poly(A)</text>
        <text x="270" y="62" text-anchor="middle" font-size="8.5" fill="${isFull ? '#0b57a4' : '#6b6b6b'}">${isFull ? 'Full-length L1 insertion retaining 5\' UTR Pol II promoter, ORF1p, and ORF2p' : '5\'-truncated by twin-priming / premature RT termination — cannot autonomously retrotranspose'}</text>
        </g>
      </svg></div></div>`;
  }
  if (r.kind === 'sololtr') {
    const bpDisp = x.bp > 0 ? `${x.bp.toLocaleString()} bp solo-LTR` : `${cleanClassLabel(x.pur || 'polymorphic_ltr')} solo-LTR`;
    const canZoomLtr = Boolean(x.c && x.c.startsWith('chr') && x.s > 0 && x.e > x.s);
    return `<div class="sheet-sec"><h4>Recombined Solo-LTR architecture</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 66" width="100%" style="display:block;">
        <text x="2" y="13" font-size="9.5" font-weight="600" fill="#4d4d4d">${esc(x.sub)} · ${esc(bpDisp)} (5'/3' LTR recombination deleting internal viral genes)</text>
        <rect x="2" y="23" width="54" height="22" rx="1" fill="#e6e6e6"/><text x="29" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">5' TSD</text>
        <g ${canZoomLtr ? 'style="cursor:pointer" onclick="zoomLtrTfbs(\'solo\')"' : ''}>
          <title>${canZoomLtr ? 'Click to zoom into LTR TFBS & ENCODE cCREs' : 'Solo-LTR'}</title>
          <rect x="59" y="23" width="212" height="22" rx="1" fill="#0b57a4"/><text x="165" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">U3 (Enhancer / Promoter · TFBS)</text>
          <rect x="274" y="23" width="94" height="22" rx="1" fill="#2c4c76"/><text x="321" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">R (TSS / PolyA)</text>
          <rect x="371" y="23" width="110" height="22" rx="1" fill="#525252"/><text x="426" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">U5</text>
        </g>
        <rect x="484" y="23" width="54" height="22" rx="1" fill="#e6e6e6"/><text x="511" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">3' TSD</text>
        <text x="270" y="59" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Non-coding regulatory element · retains retroviral U3 transcription-factor binding sites</text>
      </svg>
      ${canZoomLtr ? `<div class="link-bar" style="margin-top:6px;"><span class="note-line">Inspect regulatory motifs:</span><button type="button" class="act-link" onclick="zoomLtrTfbs('solo')">Zoom into LTR TFBS &amp; ENCODE cCREs</button></div><div id="ltr-zoom-host" style="display:none;"></div>` : ''}
      </div></div>`;
  }
  return '';
}

// =====================================================================
// PER-LOCUS INTERACTIVE STRATIFIED / CONDITIONAL DIVERSITY EXPLORER
// (Unified right at the top of the drawer inside "What varies here")
// =====================================================================
let LOCUS_STRAT_STATE = null;

function resolveLocusStratData(r) {
  if (!DB.hapDiv) return null;
  if (r.kind === 'hml2') {
    let entry = DB.hapDiv.hml2[r.raw?.loc] || DB.hapDiv.hml2[r.raw?.id];
    if (typeof entry === 'string') entry = DB.hapDiv.hml2[entry];
    if (entry && entry.rows && entry.rows.length) {
      return {
        mode: 'hml2', pt: entry.pt, n: entry.n, rows: entry.rows, dis: entry.dis || {},
        el: entry.el, kn: entry.kn, unk: entry.unk, na: entry.na || 0, up: entry.up || 0,
        cohort: entry.cohort || '292_donors_table_s5', scope: entry.scope || 'physical_locus',
      };
    }
  }
  const lid = r.raw?.id || r.raw?.lid;
  const pEntry = lid ? DB.hapDiv.poly[lid] : null;
  if (pEntry && pEntry.r && pEntry.r.length) {
    let validIdx = null;
    if (r.kind === 'hml2' && r.raw) {
      validIdx = [];
      pEntry.t.forEach((lbl, idx) => {
        const m = String(lbl || '').match(/^(Gag|Pro|Pol|Env|Rec|Np9)\s+intact/i);
        if (m && isContradictoryHml2OrfTrait({ ft: m[1].toLowerCase(), af: 1 }, r.raw)) return;
        validIdx.push(idx);
      });
    } else if (r.kind === 'teorf' && r.raw?.ft) {
      const ft = String(r.raw.ft).toLowerCase();
      const ftRx = {
        gag: /^gag\b/i,
        capsid: /^(capsid|gag)\b/i,
        pro: /^pro\b/i,
        pol: /^(pol\b|orf2p \(rt domain\))/i,
        env: /^env\b/i,
        rec: /^rec\b/i,
        orf1p: /^orf1p\b/i,
        orf2p: /^orf2p intact\b/i,
        orf2p_en: /^orf2p en\b/i,
      }[ft];
      if (ftRx) {
        validIdx = [];
        pEntry.t.forEach((lbl, idx) => {
          if (ftRx.test(String(lbl || ''))) validIdx.push(idx);
        });
      }
    }
    if (validIdx !== null) {
      if (!validIdx.length) return null;
      if (validIdx.length < pEntry.t.length) {
        const agg = new Map();
        for (const [sp, mask, cnt] of pEntry.r) {
          let nm = 0;
          validIdx.forEach((oldIdx, newIdx) => { if (mask & (1 << oldIdx)) nm |= (1 << newIdx); });
          const key = `${sp}\0${nm}`;
          agg.set(key, (agg.get(key) || 0) + cnt);
        }
        const newRows = [...agg.entries()].map(([k, cnt]) => { const [sp, ms] = k.split('\0'); return [sp, Number(ms), cnt]; });
        return { mode: 'poly', traits: validIdx.map(i => pEntry.t[i]), n: pEntry.n, rows: newRows };
      }
    }
    return { mode: 'poly', traits: pEntry.t, n: pEntry.n, rows: pEntry.r };
  }
  return null;
}

function toggleLocusPop(p) {
  if (!LOCUS_STRAT_STATE) return;
  if (p === 'ALL') LOCUS_STRAT_STATE.pops.clear();
  else if (LOCUS_STRAT_STATE.pops.has(p)) LOCUS_STRAT_STATE.pops.delete(p);
  else LOCUS_STRAT_STATE.pops.add(p);
  updateLocusStratifier();
}

function setLocusStruct(st) {
  if (!LOCUS_STRAT_STATE) return;
  LOCUS_STRAT_STATE.struct = LOCUS_STRAT_STATE.struct === st ? '' : st;
  updateLocusStratifier();
}

function setLocusOrfCond(bitKey, val) {
  if (!LOCUS_STRAT_STATE) return;
  const k = String(bitKey);
  if (val === '' || val == null) delete LOCUS_STRAT_STATE.orfConds[k];
  else LOCUS_STRAT_STATE.orfConds[k] = Number(val);
  updateLocusStratifier();
}

function toggleLocusOrfQuick(bitKey, wantVal) {
  if (!LOCUS_STRAT_STATE) return;
  const k = String(bitKey);
  if (LOCUS_STRAT_STATE.orfConds[k] === wantVal) delete LOCUS_STRAT_STATE.orfConds[k];
  else LOCUS_STRAT_STATE.orfConds[k] = wantVal;
  updateLocusStratifier();
}

function resetLocusStratifier() {
  if (!LOCUS_STRAT_STATE) return;
  LOCUS_STRAT_STATE.pops.clear();
  LOCUS_STRAT_STATE.struct = '';
  LOCUS_STRAT_STATE.orfConds = {};
  updateLocusStratifier();
}

function renderProbRow(title, denomNote, segments, extraRightHtml = '') {
  const cleanSegs = segments.filter(s => s.pct > 0.05);
  if (!cleanSegs.length) return '';
  const bars = cleanSegs.map(s => {
    const segTip = [
      `${title} — ${s.lbl}`,
      `Share: ${s.pct.toFixed(1)}%${s.cnt ? ' (' + s.cnt + ' haplotypes)' : ''}`,
      denomNote ? `Cohort: ${denomNote}` : '',
    ].filter(Boolean).join('||');
    const bg = s.color ? `;background:${s.color}` : '';
    return `<div class="prob-seg ${s.cls || ''}" style="width:${s.pct.toFixed(1)}%${bg}" data-tip="${esc(segTip)}"></div>`;
  }).join('');
  const legend = cleanSegs.map(s =>
    `<span><i class="prob-swatch ${s.cls || ''}"${s.color ? ` style="background:${s.color}"` : ''}></i><strong>${s.pct.toFixed(1)}%</strong> ${esc(s.lbl)}${s.cnt ? ' <span class="mono">(' + esc(s.cnt) + ')</span>' : ''}${s.deltaHtml ? ' ' + s.deltaHtml : ''}</span>`
  ).join('');
  return `<div class="prob-item">
    <div class="prob-head"><strong>${esc(title)}</strong><span style="display:inline-flex;align-items:baseline;gap:8px;flex-wrap:wrap;"><span class="note-line">${esc(denomNote)}</span>${extraRightHtml}</span></div>
    <div class="prob-stack" role="img" aria-label="${esc(title)}: ${cleanSegs.map(s => s.pct.toFixed(1) + '% ' + s.lbl).join(', ')}">${bars}</div>
    <div class="prob-legend">${legend}</div>
  </div>`;
}

const UNCALLED_REASON_LABELS = {
  EMPTY_SITE_POSITIVE_EVIDENCE_MISSING: 'Assembly/graph lacked both an insertion call and a positively confirmed empty-site junction (so marked uncalled, not absent).',
  NO_EXPLICIT_CALLABLE_FLANK_EMPTY_JUNCTION_EVIDENCE: 'Flanking or empty-junction evidence was not callable in this repetitive region.',
  UNRESOLVED_IN_TABLE_S5: 'Unresolved structural state after artifact filtering.',
};

function formatUncalledBadge(r, cnv) {
  if (!cnv) return '';
  const elN = cnv.el ?? cnv.kn ?? 0;
  const knN = cnv.kn ?? 0;
  const unkN = cnv.unk ?? Math.max(0, elN - knN);
  if (!(unkN > 0)) return '';
  const chrUnit = r.chrom === 'chrX' ? 'chrX' : (r.chrom === 'chrY' ? 'chrY' : (r.chrom && /^chr\d+$/.test(r.chrom) ? 'autosomal' : 'HPRC'));
  const locKey = r.raw?.loc || '';
  const codes = DB.hapDiv?.unk_r?.[locKey] || [];
  const reasons = codes.map(c => UNCALLED_REASON_LABELS[c] || c);
  const tip = [
    `${unkN} of ${elN} eligible ${chrUnit} haplotypes uncalled (${knN} called)`,
    'Distinct from confirmed absent/pre-integration sites.',
    ...reasons,
  ].join('||');
  return `<span class="unk-note" data-tip="${esc(tip)}">+ ${unkN} uncalled</span>`;
}

function updateLocusStratifier() {
  const host = document.getElementById('what-varies-interactive');
  if (!host || !LOCUS_STRAT_STATE) return;
  const { r, data, pops: selPops, struct: selStruct, orfConds } = LOCUS_STRAT_STATE;

  const hasFilter = selPops.size > 0 || Boolean(selStruct) || Object.keys(orfConds).length > 0;
  const hasUnk = data.rows.some(row => row[0] === 'UNK');
  const popKeys = hasUnk ? ['AFR', 'AMR', 'EAS', 'EUR', 'SAS', 'UNK'] : ['AFR', 'AMR', 'EAS', 'EUR', 'SAS'];
  const popDisplay = p => p === 'UNK' ? 'NA' : p;

  const popPills = `<button type="button" class="pill-btn ${selPops.size === 0 ? 'active' : ''}" onclick="toggleLocusPop('ALL')">All</button>` +
    popKeys.map(p => `<button type="button" class="pill-btn ${selPops.has(p) ? 'active' : ''}" onclick="toggleLocusPop('${p}')">${popDisplay(p)}</button>`).join('');

  if (data.mode === 'hml2') {
    const isT1 = data.pt === 'Type 1';
    const orfFilterSpecs = [
      [0, 'Gag'],
      [1, 'Gag-Pro'],
      [2, 'Gag-Pro-Pol'],
      [3, isT1 ? 'T1 Env' : 'Env'],
      [5, isT1 ? 'Np9' : 'Rec'],
    ];
    const routes = [
      [0, 'Gag'],
      [1, 'Gag-Pro'],
      [2, 'Gag-Pro-Pol'],
      [3, isT1 ? 'Type 1 Env (theor.)' : 'Env'],
      ...(isT1 ? [[4, 'Gag-Pro-Pol-Env']] : []),
      [5, isT1 ? 'Np9' : 'Rec'],
    ];
    const disSpecs = [
      [0, 'gag', 0, 'Gag ORF'],
      [1, 'pro', 1, 'Pro ORF'],
      [2, 'pol', 2, 'Pol ORF'],
      [3, 'env', 3, isT1 ? 'Type 1 Env frame (Δ292)' : 'Env ORF'],
      [isT1 ? 5 : 4, isT1 ? 'np9' : 'rec', 5, isT1 ? 'Np9 (spliced)' : 'Rec (spliced)'],
    ];

    let totalAll = 0, totalSub = 0, provAll = 0, provSub = 0;
    const allSp = Object.fromEntries(popKeys.map(p => [p, 0]));
    const subSp = Object.fromEntries(popKeys.map(p => [p, 0]));
    const allSt = { P: 0, M: 0, S: 0, D: 0, R: 0, I: 0, F: 0, A: 0 };
    const subSt = { P: 0, M: 0, S: 0, D: 0, R: 0, I: 0, F: 0, A: 0 };
    const allRt = Object.fromEntries(routes.map(([b]) => [b, 0]));
    const subRt = Object.fromEntries(routes.map(([b]) => [b, 0]));
    const mkCodeCnt = () => ({ I: 0, F: 0, S: 0, D: 0, T: 0, N: 0, A: 0, M: 0 });
    const allDis = Object.fromEntries(disSpecs.map(([, k]) => [k, mkCodeCnt()]));
    const subDis = Object.fromEntries(disSpecs.map(([, k]) => [k, mkCodeCnt()]));
    const isOrfBearing = (st, dc, mask) => (st === 'P' || st === 'M' || st === 'D' || st === 'R' || st === 'I' || st === 'F') && (mask > 0 || (dc && /[^-]/.test(dc)));

    const condEntries = Object.entries(orfConds).map(([b, v]) => [Number(b), v]);

    data.rows.forEach(row => {
      const sp = row[0], st = row[1], mask = row[2];
      const dc = row.length === 5 ? row[3] : '------';
      const cnt = row.length === 5 ? row[4] : row[3];

      totalAll += cnt;
      if (sp in allSp) allSp[sp] += cnt;
      allSt[st] = (allSt[st] || 0) + cnt;
      routes.forEach(([b]) => { if ((mask >> b) & 1) allRt[b] += cnt; });
      if (isOrfBearing(st, dc, mask)) {
        provAll += cnt;
        disSpecs.forEach(([ci, gKey]) => {
          const ch = dc[ci] || '-';
          if (ch !== '-' && ch in allDis[gKey]) allDis[gKey][ch] += cnt;
        });
      }

      if (selPops.size > 0 && !selPops.has(sp)) return;
      if (selStruct && st !== selStruct) return;
      for (const [b, want] of condEntries) {
        if (((mask >> b) & 1) !== want) return;
      }

      totalSub += cnt;
      if (sp in subSp) subSp[sp] += cnt;
      subSt[st] = (subSt[st] || 0) + cnt;
      routes.forEach(([b]) => { if ((mask >> b) & 1) subRt[b] += cnt; });
      if (isOrfBearing(st, dc, mask)) {
        provSub += cnt;
        disSpecs.forEach(([ci, gKey]) => {
          const ch = dc[ci] || '-';
          if (ch !== '-' && ch in subDis[gKey]) subDis[gKey][ch] += cnt;
        });
      }
    });

    // Structure pills (only show states actually present at this locus)
    const stNames = [
      ['P', 'Provirus'],
      ['M', 'Multi-copy'],
      ['S', 'Solo-LTR'],
      ['D', 'Deleted provirus'],
      ['R', 'LTR remnant'],
      ['I', 'Internal fragment'],
      ['F', 'Fragment'],
      ['A', 'Pre-integration site'],
    ];
    const presentSt = stNames.filter(([k]) => allSt[k] > 0);
    const structPills = presentSt.length > 1
      ? `<div class="strat-grp"><strong>Structure:</strong><span class="pill-group"><button type="button" class="pill-btn ${!selStruct ? 'active' : ''}" onclick="setLocusStruct('')">Any</button>${presentSt.map(([k, lbl]) => `<button type="button" class="pill-btn ${selStruct === k ? 'active' : ''}" onclick="setLocusStruct('${k}')">${lbl}</button>`).join('')}</span></div>`
      : '';

    const orfSelects = orfFilterSpecs.map(([b, lbl]) => {
      const cur = orfConds[String(b)];
      const curStr = cur === 1 ? '1' : (cur === 0 ? '0' : '');
      return `<label class="orf-sel-item"><span>${esc(lbl)}:</span><select class="${curStr ? 'is-active' : ''}" onchange="setLocusOrfCond(${b}, this.value)">
        <option value="" ${curStr === '' ? 'selected' : ''}>Any</option>
        <option value="1" ${curStr === '1' ? 'selected' : ''}>Intact</option>
        <option value="0" ${curStr === '0' ? 'selected' : ''}>Disrupted / absent</option>
      </select></label>`;
    }).join('');

    // Active filter chips
    const chips = [];
    if (selPops.size > 0) {
      chips.push(`<span class="cond-chip">Ancestry: ${esc([...selPops].map(popDisplay).join(', '))} <button type="button" aria-label="Clear ancestry" onclick="toggleLocusPop('ALL')">&times;</button></span>`);
    }
    if (selStruct) {
      const stLbl = (stNames.find(([k]) => k === selStruct) || [selStruct, selStruct])[1];
      chips.push(`<span class="cond-chip">Structure: ${esc(stLbl)} <button type="button" aria-label="Clear structure" onclick="setLocusStruct('')">&times;</button></span>`);
    }
    orfFilterSpecs.forEach(([b, lbl]) => {
      if (String(b) in orfConds) {
        const vLbl = orfConds[String(b)] === 1 ? 'Intact' : 'Disrupted / absent';
        chips.push(`<span class="cond-chip">${esc(lbl)} = ${vLbl} <button type="button" aria-label="Remove ${esc(lbl)} filter" onclick="setLocusOrfCond(${b}, '')">&times;</button></span>`);
      }
    });

    const controlsHtml = `<div class="cond-bar">
      <div class="strat-grp"><strong>Ancestry:</strong><span class="pill-group">${popPills}</span></div>
      ${structPills}
      ${provAll > 0 ? `<div class="orf-filter-row"><strong>Filter ORFs:</strong> ${orfSelects}</div>` : ''}
      ${chips.length ? `<div class="active-cond-row"><strong style="font-size:12px;color:var(--ink);">Active:</strong> ${chips.join('')} <button type="button" class="act-link" style="font-size:12px;" onclick="resetLocusStratifier()">Reset all</button></div>` : ''}
    </div>`;

    if (!totalSub) {
      host.innerHTML = `${controlsHtml}<p class="note-line" style="margin:6px 0 0;">0 / ${totalAll} haplotypes match this filter combination. Remove a condition or click Reset all.</p>`;
      return;
    }

    const cnv = r.cnv;
    const elN = data.el ?? cnv?.el ?? totalAll;
    const knN = data.kn ?? cnv?.kn ?? totalAll;
    const unkN = data.unk ?? cnv?.unk ?? Math.max(0, elN - knN);
    const naN = data.na ?? cnv?.na ?? 0;
    const upN = data.up ?? cnv?.up ?? 0;
    const chrUnit = r.chrom === 'chrX' ? 'chrX' : (r.chrom === 'chrY' ? 'chrY' : (r.chrom && /^chr\d+$/.test(r.chrom) ? 'autosomal' : 'HPRC'));
    const exclParts = [];
    if (naN > 0) exclParts.push(`${naN} inapplicable sex-chromosome partitions`);
    if (upN > 0) exclParts.push(`${upN} unknown-sex partitions`);
    const cohortHeader = `<div class="cohort-meta-line">
      <strong>Cohort:</strong> Artifact-filtered HML-2 panel (292 HPRC donors).
      <strong>Denominator:</strong> <span class="mono">${knN}</span> called of <span class="mono">${elN}</span> eligible ${esc(chrUnit)} haplotypes (${elN ? ((knN / elN) * 100).toFixed(1) : '0.0'}%)${unkN > 0 ? ` · <span class="mono">${unkN}</span> uncalled (${elN ? ((unkN / elN) * 100).toFixed(1) : '0.0'}%)` : ''}.${exclParts.length ? ` Outside denominator: ${esc(exclParts.join(', '))}.` : ''}${allSt.M > 0 ? ' For multi-copy haplotypes, interactive ORF bars summarize one highest-priority retained copy per haplotype; copy-level table below counts all retained proviral copies.' : ''}
    </div>`;

    const statusLine = hasFilter
      ? `<div class="note-line" style="margin:0 0 8px;color:var(--ink);"><strong>Matched:</strong> <span class="mono">${totalSub}/${totalAll}</span> (${((totalSub / totalAll) * 100).toFixed(1)}%) &middot; showing conditional breakdown &amp; &Delta; vs. baseline</div>`
      : `<div class="note-line" style="margin:0 0 8px;"><span class="mono">${totalAll}</span> called haplotypes &middot; ${provAll > 0 ? 'select filters above or click <strong>Intact</strong>/<strong>Disrupted</strong> on any bar' : 'select ancestry filters above'}</div>`;

    const probRows = [];
    // 1. Structural state bar (live!)
    const stSegs = [];
    const pushSt = (k, lbl, cls, color) => {
      if (subSt[k] > 0) {
        const sPct = (subSt[k] / totalSub) * 100;
        const aPct = (allSt[k] / totalAll) * 100;
        stSegs.push({ lbl, pct: sPct, cnt: `${subSt[k]}/${totalSub}`, cls, color, deltaHtml: hasFilter ? fmtDeltaPct(sPct, aPct) : '' });
      }
    };
    pushSt('P', 'Provirus', 'seg-ok');
    pushSt('M', 'Multi-copy', '', '#6b21a8');
    pushSt('S', 'Solo-LTR', 'seg-alt');
    pushSt('D', 'Deleted provirus', 'seg-fs');
    pushSt('R', 'LTR remnant', '', '#78716c');
    pushSt('I', 'Internal fragment', '', '#b45309');
    pushSt('F', 'Fragment', 'seg-fs');
    pushSt('A', 'Pre-integration site', 'seg-miss');
    const unkBadge = !hasFilter ? formatUncalledBadge(r, cnv) : '';
    probRows.push(renderProbRow('Structural state', `${totalSub} ${hasFilter ? 'matched' : 'called'} of ${elN} eligible ${chrUnit} haplotypes`, stSegs, unkBadge));

    // Copy number bar (locus-level CNV spectrum colored by copy number when multi-copy)
    if (!hasFilter && cnv && cnv.mc > 0 && (cnv.kn || cnv.el)) {
      const cnBar = buildCopyNumberSegs(r, cnv);
      if (cnBar) probRows.push(renderProbRow('Copy number (per haplotype)', cnBar.denom, cnBar.segs));
    }

    // 2. Per-ORF exact disruption bars (live from disCode!)
    if (provSub > 0) {
      disSpecs.forEach(([, gKey, routeBit, lbl]) => {
        const sc = subDis[gKey];
        const ac = allDis[gKey];
        const sTot = sc.I + sc.F + sc.S + sc.D + sc.T + sc.N + sc.A + sc.M;
        const aTot = ac.I + ac.F + ac.S + ac.D + ac.T + ac.N + ac.A + ac.M;
        if (!sTot) return;
        const disMeta = data.dis?.[gKey] || {};
        const pos = disMeta.pos || '';
        const stopLbl = disMeta.stop_lbl || (pos && !pos.startsWith('del') && !pos.startsWith('FS@') ? pos : '');
        const segs = [];
        const okPct = (sc.I / sTot) * 100;
        const baseOkPct = aTot ? (ac.I / aTot) * 100 : 0;
        if (sc.I) segs.push({ lbl: 'Intact', pct: okPct, cnt: `${sc.I}/${sTot}`, cls: 'seg-ok', deltaHtml: hasFilter ? fmtDeltaPct(okPct, baseOkPct) : '' });
        if (sc.F) segs.push({ lbl: `Frameshift${disMeta.fs_aa ? ' (FS@' + disMeta.fs_aa + ')' : (pos && pos.startsWith('FS@') ? ' (' + pos + ')' : '')}`, pct: (sc.F / sTot) * 100, cnt: `${sc.F}/${sTot}`, cls: 'seg-fs' });
        if (sc.S) segs.push({ lbl: `Premature stop${stopLbl ? ' (' + stopLbl + ')' : ''}`, pct: (sc.S / sTot) * 100, cnt: `${sc.S}/${sTot}`, cls: 'seg-stop' });
        if (sc.D) segs.push({ lbl: `Major deletion${pos && pos.startsWith('del') ? ' (' + pos + ')' : ''}`, pct: (sc.D / sTot) * 100, cnt: `${sc.D}/${sTot}`, cls: 'seg-del' });
        if (sc.T) segs.push({ lbl: 'Start lost', pct: (sc.T / sTot) * 100, cnt: `${sc.T}/${sTot}`, cls: 'seg-alt' });
        if (sc.N) segs.push({ lbl: `Disrupting insertion${disMeta.ins_lbl ? ' (' + disMeta.ins_lbl + (disMeta.ins_detail ? ' ' + disMeta.ins_detail : '') + ')' : ''}`, pct: (sc.N / sTot) * 100, cnt: `${sc.N}/${sTot}`, cls: 'seg-alt' });
        if (sc.A) segs.push({ lbl: 'Structurally deleted', pct: (sc.A / sTot) * 100, cnt: `${sc.A}/${sTot}`, cls: 'seg-miss' });
        if (sc.M) segs.push({ lbl: 'Not called / missing', pct: (sc.M / sTot) * 100, cnt: `${sc.M}/${sTot}`, cls: 'seg-miss' });

        const picked = orfConds[String(routeBit)];
        const filterTag = gKey === 'pro' ? 'Filter Gag-Pro:' : (gKey === 'pol' ? 'Filter Gag-Pro-Pol:' : 'Filter:');
        const actHtml = `<span class="prob-act">${filterTag} <button type="button" class="${picked === 1 ? 'is-picked' : ''}" onclick="toggleLocusOrfQuick(${routeBit}, 1)">Intact</button>&middot;<button type="button" class="${picked === 0 ? 'is-picked' : ''}" onclick="toggleLocusOrfQuick(${routeBit}, 0)">Disrupted</button></span>`;
        const nFragSub = subSt.D + subSt.R + subSt.I + subSt.F;
        const unit = (subSt.P > 0 && subSt.M > 0) ? 'provirus + multi-copy'
          : (subSt.M > 0 && subSt.P === 0 && nFragSub > 0) ? 'multi-copy + fragment'
          : (subSt.M > 0 && subSt.P === 0) ? 'multi-copy'
          : (nFragSub > 0 && subSt.P === 0) ? 'fragment/remnant'
          : 'provirus';
        probRows.push(renderProbRow(lbl, `${sTot} ${hasFilter ? 'matched ' : ''}${unit} haps`, segs, actHtml));
      });
    } else {
      probRows.push(`<p class="note-line" style="margin:2px 0;">All ${totalSub} matched haplotypes lack an internal provirus (solo-LTR or absent site), so internal Gag/Pro/Pol/Env reading frames are absent.</p>`);
    }

    // 3. When filtered: also show exact translation-route conditional table + ancestry composition breakdown!
    let extraCondHtml = '';
    if (hasFilter) {
      const rtRows = routes.map(([b, lbl]) => {
        const sPct = (subRt[b] / totalSub) * 100;
        const aPct = (allRt[b] / totalAll) * 100;
        const isCond = String(b) in orfConds;
        return `<tr>
          <td class="mono"><strong>${esc(lbl)}</strong>${isCond ? ' <span class="note-line">(filtered)</span>' : ''}</td>
          <td class="mono"><strong>${sPct.toFixed(1)}%</strong> (${subRt[b]}/${totalSub})</td>
          <td class="mono">${aPct.toFixed(1)}%</td>
          <td class="mono">${fmtDeltaPct(sPct, aPct)}</td>
        </tr>`;
      }).join('');

      const spBars = popKeys.map(p => {
        const pct = (subSp[p] / totalSub) * 100;
        const base = (allSp[p] / totalAll) * 100;
        return `<div class="bar-row" style="grid-template-columns:40px 1fr 132px;">
          <span>${popDisplay(p)}</span>
          <div class="bar-track"><div class="bar-fill" style="width:${pct.toFixed(1)}%"></div></div>
          <span style="text-align:right;">${pct.toFixed(1)}% (${subSp[p]}) ${fmtDeltaPct(pct, base)}</span>
        </div>`;
      }).join('');

      extraCondHtml = `
        <div style="margin-top:12px;">
          <div class="note-line" style="font-weight:700;color:var(--ink);margin-bottom:4px;">Canonical translation routes across matched haplotypes (all ${totalSub} matched vs. all ${totalAll})</div>
          <div class="table-surface" style="margin-bottom:10px;"><table>
            <thead><tr><th>Translation Route</th><th>Filtered Subset</th><th>All Haps</th><th>&Delta;</th></tr></thead>
            <tbody>${rtRows}</tbody>
          </table></div>
          <div class="note-line" style="font-weight:700;color:var(--ink);margin-bottom:4px;">Ancestry composition of matched haplotypes (share of filtered group vs. all ${totalAll})</div>
          ${spBars}
        </div>`;
    }

    host.innerHTML = `${cohortHeader}${controlsHtml}${statusLine}<div class="prob-list">${probRows.join('')}</div>${extraCondHtml}`;
  } else {
    // Pan-clade 754-hap polymorphic locus (2,135 loci)
    const allTr = data.traits.map(() => 0);
    const subTr = data.traits.map(() => 0);
    let totalAll = 0, totalSub = 0;
    const allSp = Object.fromEntries(popKeys.map(p => [p, 0]));
    const subSp = Object.fromEntries(popKeys.map(p => [p, 0]));
    const condEntries = Object.entries(orfConds).map(([b, v]) => [Number(b), v]);

    data.rows.forEach(([sp, mask, cnt]) => {
      totalAll += cnt;
      if (sp in allSp) allSp[sp] += cnt;
      data.traits.forEach((_, b) => { if ((mask >> b) & 1) allTr[b] += cnt; });

      if (selPops.size > 0 && !selPops.has(sp)) return;
      for (const [b, want] of condEntries) {
        if (((mask >> b) & 1) !== want) return;
      }

      totalSub += cnt;
      if (sp in subSp) subSp[sp] += cnt;
      data.traits.forEach((_, b) => { if ((mask >> b) & 1) subTr[b] += cnt; });
    });

    const locIdKey = r.raw?.lid || r.raw?.id;
    const locOrfs = DB.orfsByLocus[locIdKey] || [];
    const locL1 = (r.cat === 'line1' || r.raw?.cls === 'NonLTR_Retrotransposon_LINE1') ? (r.l1 || DB.l1ByLocus?.[locIdKey] || null) : null;
    const locTraits = DB.traitsByLocus?.[locIdKey] || [];
    const describePolyTrait = (rawLbl) => {
      const s = String(rawLbl || '');
      if (/^R3DELTA\s+intact$/i.test(s)) return { lbl: 'Non-reference insertion present (HPRC Rel. 3)', isPres: true, isStub: false, isPartial: false, aa: null, brk: null };
      if (/^HML2SCAN\s+intact$/i.test(s)) return { lbl: 'Non-reference HML-2 insertion present', isPres: true, isStub: false, isPartial: false, aa: null, brk: null };
      const isPres = /present/i.test(s);
      if (isPres) return { lbl: s, isPres: true, isStub: false, isPartial: false, aa: null, brk: null };
      if (/^Dual-intact L1\b/i.test(s)) {
        const trBoth = locTraits.find(t => /L1_BOTH_INTACT|both_intact_L1/i.test(`${t.tid || ''} ${t.def || ''}`)) || null;
        if (trBoth && /ORF2p>=1200aa/i.test(String(trBoth.def || ''))) {
          return { lbl: s, isPres: false, isStub: false, isPartial: false, aa: null, brk: null };
        }
        if (locL1 && (locL1.o2h || 0) > 0 && (locL1.o2aa || 0) >= 1240 && (locL1.o1h || 0) > 0 && (locL1.o1aa || 0) >= 287) {
          return { lbl: s, isPres: false, isStub: false, isPartial: false, aa: locL1.o2aa, brk: null };
        }
        const o2Exact = locOrfs.find(x => x.ft === 'orf2p') || null;
        const p2 = o2Exact ? getOrfLengthProfile(o2Exact) : null;
        if (p2 && (p2.isFragment || p2.isPartial) && (o2Exact.max_aa || 0) < 1240) {
          return {
            lbl: `Dual-ORF L1 (ORF1p + ${p2.isFragment ? 'ORF2p stub' : 'partial ORF2p'}, ${p2.aa}/${p2.canon} aa)`,
            isPres: false, isStub: p2.isFragment, isPartial: p2.isPartial, aa: p2.aa, brk: o2Exact?.brk || null,
          };
        }
        return { lbl: s, isPres: false, isStub: false, isPartial: false, aa: null, brk: null };
      }
      const isRtDom = /orf2p\s*\(rt domain\)/i.test(s);
      const hadRestored = /restored vs\.\s*GRCh38/i.test(s);
      const mFt = s.match(/\b(orf2p[ _]en|orf2p|orf1p|gag|pro|pol|env|capsid|rec)\b/i);
      const ftKey = mFt ? mFt[1].toLowerCase().replace(/\s+/g, '_') : '';
      const trFtMatch = isRtDom ? 'pol' : ftKey;
      const trMatch = trFtMatch
        ? (locTraits.find(t => String(t.ft || '').toLowerCase() === trFtMatch && (!hadRestored || /RESTORED/i.test(`${t.tid || ''} ${t.cat || ''} ${t.def || ''}`))) || null)
        : null;
      const mDefMax = String(trMatch?.def || '').match(/max=(\d+)aa/i);
      const trMaxAa = mDefMax ? Number(mDefMax[1]) : 0;
      let o = null;
      if (isRtDom) o = locOrfs.find(x => x.ft === 'pol') || locOrfs.find(x => x.ft === 'orf2p') || null;
      else if (ftKey === 'orf2p') {
        if (locL1 && (locL1.o2h || 0) > 0 && (locL1.o2aa || 0) >= 1240) {
          const oExact = locOrfs.find(x => x.ft === 'orf2p') || null;
          return { lbl: `${s.replace(/^capsid\b/, 'Capsid')} (${locL1.o2aa} aa)`, isPres: false, isStub: false, isPartial: false, aa: locL1.o2aa, brk: oExact?.brk || null };
        }
        o = locOrfs.find(x => x.ft === 'orf2p') || (trMatch ? null : (locOrfs.find(x => x.ft === 'pol') || null));
      } else if (ftKey === 'orf1p') {
        if (locL1 && (locL1.o1h || 0) > 0 && (locL1.o1aa || 0) >= 287) {
          const oExact = locOrfs.find(x => x.ft === 'orf1p') || null;
          return { lbl: `${s} (${locL1.o1aa} aa)`, isPres: false, isStub: false, isPartial: false, aa: locL1.o1aa, brk: oExact?.brk || null };
        }
        o = locOrfs.find(x => x.ft === 'orf1p') || null;
      } else if (ftKey) o = locOrfs.find(x => x.ft === ftKey) || null;
      const isL1Ctx = Boolean(
        r.cat === 'line1'
        || r.raw?.cls === 'NonLTR_Retrotransposon_LINE1'
        || /^LINE[-_]?1$/i.test(String(r.raw?.fam || ''))
        || /(?:^|_)(L1HS|L1PA\d*|L1P\d*|L1M\w*|LINE_?1)(?:_|$)/i.test(String(locIdKey || ''))
        || Boolean(locL1)
      );
      const prof = o ? getOrfLengthProfile(o) : null;
      const specKey = (isL1Ctx && (ftKey === 'pol' || isRtDom)) ? 'orf2p' : ftKey;
      const spec = CANON_ORF_SPECS[specKey] || { minFull: 250, canon: 500 };
      const canonAa = prof?.canon || spec.canon;
      const fullMin = specKey === 'orf2p' ? 1240 : Math.round(0.85 * canonAa);
      const resAa = hadRestored ? Math.max(trMaxAa, o?.max_aa || 0, prof?.aa || 0) : (prof?.aa || trMaxAa || 0);
      let isStub, isPartial, dispAa;
      if (hadRestored && resAa > 0) {
        isStub = resAa < spec.minFull;
        isPartial = !isStub && resAa < fullMin;
        dispAa = resAa;
      } else {
        isStub = Boolean((prof && prof.isFragment) || (ftKey === 'orf2p_en' && !(prof && !prof.isFragment)));
        isPartial = Boolean(!isStub && prof && prof.isPartial);
        dispAa = prof ? prof.aa : (trMaxAa || null);
      }
      let cleanBase = s.replace(/^capsid\b/i, 'Capsid');
      if (isL1Ctx && /^pol\b/i.test(cleanBase)) {
        cleanBase = cleanBase.replace(/^pol\b/i, 'ORF2p (RT domain)');
      }
      let dispLbl = cleanBase;
      if (isStub) {
        dispLbl = `${cleanBase.replace(/\bintact\b/gi, 'domain stub').replace(/\s*\(restored vs\.\s*GRCh38\)/i, '')} (${dispAa ? `${dispAa}/${canonAa} aa, ` : ''}not intact vs. GRCh38)`;
      } else if (isPartial) {
        dispLbl = `${cleanBase.replace(/\bintact\b/gi, 'partial ORF').replace(/\s*\(restored vs\.\s*GRCh38\)/i, '')} (${dispAa}/${canonAa} aa${hadRestored ? ', extended vs. GRCh38' : ''})`;
      } else if (hadRestored && dispAa > 0) {
        dispLbl = `${cleanBase} (${dispAa.toLocaleString()} aa)`;
      }
      return { lbl: dispLbl, isPres: false, isStub, isPartial, aa: dispAa, brk: o?.brk || null };
    };
    const traitMeta = data.traits.map(describePolyTrait);

    const trSelects = traitMeta.map((tm, b) => {
      const cur = orfConds[String(b)];
      const curStr = cur === 1 ? '1' : (cur === 0 ? '0' : '');
      const opt1 = tm.isPres ? 'Present' : (tm.isStub ? 'Extended stub' : (tm.isPartial ? 'Partial ORF' : 'Present / intact'));
      const opt0 = tm.isPres ? 'Absent' : ((tm.isStub || tm.isPartial) ? 'Shorter / absent' : 'Absent / disrupted');
      return `<label class="orf-sel-item"><span>${esc(tm.lbl)}:</span><select class="${curStr ? 'is-active' : ''}" onchange="setLocusOrfCond(${b}, this.value)">
        <option value="" ${curStr === '' ? 'selected' : ''}>Any</option>
        <option value="1" ${curStr === '1' ? 'selected' : ''}>${opt1}</option>
        <option value="0" ${curStr === '0' ? 'selected' : ''}>${opt0}</option>
      </select></label>`;
    }).join('');

    const chips = [];
    if (selPops.size > 0) {
      chips.push(`<span class="cond-chip">Ancestry: ${esc([...selPops].map(popDisplay).join(', '))} <button type="button" aria-label="Clear ancestry" onclick="toggleLocusPop('ALL')">&times;</button></span>`);
    }
    traitMeta.forEach((tm, b) => {
      if (String(b) in orfConds) {
        const vLbl = orfConds[String(b)] === 1 ? (tm.isStub ? 'Extended stub' : (tm.isPartial ? 'Partial ORF' : 'Present / intact')) : ((tm.isStub || tm.isPartial) ? 'Shorter / absent' : 'Absent / disrupted');
        chips.push(`<span class="cond-chip">${esc(tm.lbl)} = ${vLbl} <button type="button" aria-label="Remove filter" onclick="setLocusOrfCond(${b}, '')">&times;</button></span>`);
      }
    });

    const controlsHtml = `<div class="cond-bar">
      <div class="strat-grp"><strong>Ancestry:</strong><span class="pill-group">${popPills}</span></div>
      <div class="orf-filter-row"><strong>Filter features:</strong> ${trSelects}</div>
      ${chips.length ? `<div class="active-cond-row"><strong style="font-size:12px;color:var(--ink);">Active:</strong> ${chips.join('')} <button type="button" class="act-link" style="font-size:12px;" onclick="resetLocusStratifier()">Reset all</button></div>` : ''}
    </div>`;

    if (!totalSub) {
      host.innerHTML = `${controlsHtml}<p class="note-line" style="margin:6px 0 0;">0 / ${totalAll} HPRC haplotypes match this filter combination. Remove a condition or click Reset all.</p>`;
      return;
    }

    const statusLine = hasFilter
      ? `<div class="note-line" style="margin:0 0 8px;color:var(--ink);"><strong>Matched:</strong> <span class="mono">${totalSub}/${totalAll}</span> (${((totalSub / totalAll) * 100).toFixed(1)}%) &middot; conditional breakdown vs. all ${totalAll}</div>`
      : `<div class="note-line" style="margin:0 0 8px;"><span class="mono">${totalAll}</span> HPRC haplotypes &middot; filter above or click any bar to stratify</div>`;

    const probRows = traitMeta.map((tm, b) => {
      const sPct = (subTr[b] / totalSub) * 100;
      const aPct = (allTr[b] / totalAll) * 100;
      const picked = orfConds[String(b)];
      const isPres = tm.isPres;
      const isStub = tm.isStub;
      const isPartial = tm.isPartial;
      const brk = tm.brk;
      const disLbl = isPres
        ? 'Absent'
        : ((isStub || isPartial) ? 'Shorter / absent' : (brk ? `${formatBreakMechanism(brk)}` : 'Disrupted / absent'));
      const disCls = isPres ? 'seg-miss' : (brk?.m === 'fs' ? 'seg-fs' : (brk?.m === 'del' ? 'seg-del' : 'seg-stop'));
      const subMeta = brk
        ? `${totalSub} ${hasFilter ? 'matched ' : ''}HPRC haplotypes · ${brk.v}`
        : `${totalSub} ${hasFilter ? 'matched ' : ''}HPRC haplotypes`;
      const posBtn = isPres ? 'Present' : (isStub ? 'Stub' : (isPartial ? 'Partial' : 'Intact'));
      const negBtn = isPres ? 'Absent' : ((isStub || isPartial) ? 'Shorter' : 'Disrupted');
      const posLbl = isPres ? 'Present' : (isStub ? 'Extended stub (not intact)' : (isPartial ? `Partial ORF${tm.aa ? ` (${tm.aa} aa)` : ''}` : 'Intact'));
      const posCls = isStub ? 'seg-miss' : (isPartial ? 'seg-alt' : 'seg-ok');
      const actHtml = `<span class="prob-act">Filter: <button type="button" class="${picked === 1 ? 'is-picked' : ''}" onclick="toggleLocusOrfQuick(${b}, 1)">${posBtn}</button>&middot;<button type="button" class="${picked === 0 ? 'is-picked' : ''}" onclick="toggleLocusOrfQuick(${b}, 0)">${negBtn}</button></span>`;
      return renderProbRow(tm.lbl, subMeta, [
        { lbl: posLbl, pct: sPct, cnt: `${subTr[b]}/${totalSub}`, cls: posCls, deltaHtml: hasFilter ? fmtDeltaPct(sPct, aPct) : '' },
        { lbl: disLbl, pct: Math.max(0, 100 - sPct), cnt: `${totalSub - subTr[b]}/${totalSub}`, cls: disCls },
      ], actHtml);
    });

    let spHtml = '';
    if (hasFilter) {
      const spBars = popKeys.map(p => {
        const pct = (subSp[p] / totalSub) * 100;
        const base = (allSp[p] / totalAll) * 100;
        return `<div class="bar-row" style="grid-template-columns:40px 1fr 132px;">
          <span>${popDisplay(p)}</span>
          <div class="bar-track"><div class="bar-fill" style="width:${pct.toFixed(1)}%"></div></div>
          <span style="text-align:right;">${pct.toFixed(1)}% (${subSp[p]}) ${fmtDeltaPct(pct, base)}</span>
        </div>`;
      }).join('');
      spHtml = `<div style="margin-top:12px;">
        <div class="note-line" style="font-weight:700;color:var(--ink);margin-bottom:4px;">Ancestry composition of matched haplotypes (share of filtered group vs. all ${totalAll})</div>
        ${spBars}
      </div>`;
    }

    host.innerHTML = `${controlsHtml}${statusLine}<div class="prob-list">${probRows.join('')}</div>${spHtml}`;
  }
}

function getHml2DisruptMap(x) {
  if (!DB.hapDiv?.hml2) return null;
  let entry = DB.hapDiv.hml2[x.loc] || DB.hapDiv.hml2[x.id];
  if (typeof entry === 'string') entry = DB.hapDiv.hml2[entry];
  return entry?.dis || null;
}

function renderWhatVariesHere(r, linkedOrfs, l1) {
  const stratData = resolveLocusStratData(r);
  if (stratData) {
    LOCUS_STRAT_STATE = { r, data: stratData, pops: new Set(), struct: '', orfConds: {} };
    return `<div class="sheet-sec">
      <div style="display:flex;justify-content:space-between;align-items:baseline;gap:8px;border-bottom:1px solid var(--line);padding-bottom:5px;margin-bottom:8px;">
        <h4 style="margin:0;border:none;padding:0;">What varies here &middot; Interactive haplotype filter</h4>
        <button type="button" class="act-link" onclick="resetLocusStratifier()">Reset</button>
      </div>
      <div id="what-varies-interactive"></div>
    </div>`;
  }
  LOCUS_STRAT_STATE = null;

  const x = r.raw;
  const rows = [];

  if (r.kind === 'hml2') {
    const cnv = r.cnv;
    if (isUnlocalizedBucket(cnv, x)) {
      const obsN = cnv?.grp_obs ?? x.np ?? 0;
      const recN = cnv?.grp_rec ?? 0;
      const bits = [];
      if (cnv?.prv) bits.push(`${cnv.prv} provirus`);
      if (cnv?.sltr) bits.push(`${cnv.sltr} solo-LTR`);
      if (cnv?.delp) bits.push(`${cnv.delp} deleted provirus`);
      if (cnv?.rem) bits.push(`${cnv.rem} LTR remnant`);
      if (cnv?.ifrag) bits.push(`${cnv.ifrag} internal fragment`);
      if (cnv?.mc) bits.push(`${cnv.mc} haplotypes with multiple records (max ${cnv.max_cp}x)`);
      rows.push(`<div class="cohort-meta-line"><strong>${esc(PAN_UNLOC_MSG)}</strong> Observed in <span class="mono">${obsN}</span> haplotypes${recN ? ` (<span class="mono">${recN}</span> retained records)` : ''}${bits.length ? ': ' + esc(bits.join(', ')) : ''}. No single-locus eligible denominator applies.</div>`);
    } else if (cnv && (cnv.kn || cnv.el)) {
      const N = cnv.kn || cnv.el;
      const segs = [];
      if (cnv.prv) segs.push({ lbl: 'Provirus', pct: (cnv.prv / N) * 100, cnt: `${cnv.prv}/${N}`, cls: 'seg-ok' });
      if (cnv.mc) segs.push({ lbl: 'Multi-copy', pct: (cnv.mc / N) * 100, cnt: `${cnv.mc}/${N}`, color: '#6b21a8' });
      if (cnv.sltr) segs.push({ lbl: 'Solo-LTR', pct: (cnv.sltr / N) * 100, cnt: `${cnv.sltr}/${N}`, cls: 'seg-alt' });
      if (cnv.delp) segs.push({ lbl: 'Deleted provirus', pct: (cnv.delp / N) * 100, cnt: `${cnv.delp}/${N}`, cls: 'seg-fs' });
      if (cnv.ifrag) segs.push({ lbl: 'Internal fragment', pct: (cnv.ifrag / N) * 100, cnt: `${cnv.ifrag}/${N}`, color: '#b45309' });
      if (cnv.pre) segs.push({ lbl: 'Pre-integration (absent)', pct: (cnv.pre / N) * 100, cnt: `${cnv.pre}/${N}`, cls: 'seg-miss' });
      if (cnv.rem) segs.push({ lbl: 'Remnant', pct: (cnv.rem / N) * 100, cnt: `${cnv.rem}/${N}`, cls: 'seg-miss' });
      const elN = cnv.el || N;
      const unkN = cnv.unk ?? Math.max(0, elN - N);
      const chrUnitW = r.chrom === 'chrX' ? 'chrX' : (r.chrom === 'chrY' ? 'chrY' : (r.chrom && /^chr\d+$/.test(r.chrom) ? 'autosomal' : 'HPRC'));
      const structSub = `${N} called ${chrUnitW} haplotypes (${elN} eligible)`;
      rows.push(renderProbRow('Structural state', structSub, segs, formatUncalledBadge(r, cnv)));
      if (cnv.mc > 0) {
        const cnBar = buildCopyNumberSegs(r, cnv);
        if (cnBar) rows.push(renderProbRow('Copy number (per haplotype)', cnBar.denom, cnBar.segs));
      }
    } else if (x.nh > 0) {
      const p = (exactFreq(x.np, x.nh, x.pf) ?? 0) * 100;
      const isEmp = x.et === 'empty_site';
      const insLbl = (isEmp && x.ins_bp > 0) ? `Non-ref +${x.ins_bp >= 1000 ? (x.ins_bp / 1000).toFixed(1) + ' kb' : x.ins_bp + ' bp'} insertion presence` : (isEmp ? 'Non-ref insertion presence' : 'Insertion presence');
      rows.push(renderProbRow(insLbl, `${x.nh} HPRC haplotypes`, [
        { lbl: 'Present', pct: p, cnt: `${x.np}/${x.nh}`, cls: 'seg-ok' },
        { lbl: 'Absent / empty site', pct: Math.max(0, 100 - p), cnt: `${x.nh - x.np}/${x.nh}`, cls: 'seg-miss' },
      ]));
    }
  } else if (r.kind === 'locus') {
    if (x.nh > 0) {
      const p = (exactFreq(x.np, x.nh, x.pf) ?? 0) * 100;
      const isNonref = x.rs === 'empty_site' || x.rs === 'ABSENT';
      rows.push(renderProbRow(isNonref ? 'Non-reference insertion presence' : 'Element presence', `${x.nh} HPRC haplotype${x.nh === 1 ? '' : 's'}`, [
        { lbl: 'Present', pct: p, cnt: `${x.np}/${x.nh}`, cls: 'seg-ok' },
        { lbl: isNonref ? 'Empty GRCh38 site (absent)' : 'Absent / deleted', pct: Math.max(0, 100 - p), cnt: `${x.nh - x.np}/${x.nh}`, cls: 'seg-miss' },
      ]));
    }
    const isActualL1 = r.cat === 'line1' || x.cls === 'NonLTR_Retrotransposon_LINE1' || x.fam === 'LINE-1';
    if (l1 && isActualL1) {
      const defNh = getChromMaxHaps377(x.c);
      const e1 = getEffectiveL1Orf(l1, x, 'orf1', linkedOrfs, defNh);
      const e2 = getEffectiveL1Orf(l1, x, 'orf2', linkedOrfs, defNh);
      const pushL1Row = (label, ev, canonDefault) => {
        if (ev.oProf?.isMixedFull && ev.oProf.nFull > 0 && ev.nh > 0) {
          const nFull = ev.oProf.nFull;
          const nOther = Math.max(0, (ev.oObj?.n_int ?? ev.cnt) - nFull);
          const nDis = Math.max(0, ev.nh - nFull - nOther);
          const fAa = ev.oProf.fullAa || ev.aa;
          const segs = [
            { lbl: `Intact ${label} (${fAa} aa)`, pct: (nFull / ev.nh) * 100, cnt: `${nFull}/${ev.nh}`, cls: 'seg-ok' },
            ...(nOther > 0 ? [{ lbl: 'Truncated / stub', pct: (nOther / ev.nh) * 100, cnt: `${nOther}/${ev.nh}`, cls: 'seg-alt' }] : []),
            ...(nDis > 0 ? [{ lbl: 'Disrupted / absent', pct: (nDis / ev.nh) * 100, cnt: `${nDis}/${ev.nh}`, cls: 'seg-stop' }] : []),
          ];
          rows.push(renderProbRow(`LINE-1 ${label} (${fAa} aa)`, `${ev.nh} ${ev.note}`, segs));
          return;
        }
        const okLbl = ev.isStub
          ? `Internal-ATG stub only (${ev.aa}/${ev.oProf?.canon || canonDefault} aa, not intact)`
          : (ev.isPartial ? `Truncated ORF (${ev.aa}/${ev.oProf?.canon || canonDefault} aa)` : `Intact ${label}`);
        const okCls = ev.isStub ? 'seg-miss' : (ev.isPartial ? 'seg-alt' : 'seg-ok');
        rows.push(renderProbRow(`LINE-1 ${label} (${ev.aa} aa)`, ev.nh > 0 ? `${ev.nh} ${ev.note}` : ev.note, ev.nh > 0 ? [
          { lbl: okLbl, pct: ev.pct, cnt: ev.text, cls: okCls },
          { lbl: 'Disrupted / absent', pct: Math.max(0, 100 - ev.pct), cnt: `${Math.max(0, ev.nh - ev.cnt)}/${ev.nh}`, cls: 'seg-stop' },
        ] : [{ lbl: ev.text, pct: 100, cnt: ev.text, cls: 'seg-miss' }]));
      };
      pushL1Row('ORF1p', e1, 338);
      pushL1Row('ORF2p', e2, 1275);
    } else if (linkedOrfs && linkedOrfs.length) {
      linkedOrfs.slice(0, 4).forEach(o => {
        const fl = formatOrfLabel(o, '');
        const nh = getOrfVerifiedNh(o);
        if (nh == null) {
          rows.push(`<div class="prob-item"><div class="prob-head"><strong>${esc(fl.title)} domain scan (${o.mod_aa} aa modal)</strong><span class="note-line">${o.n_int} intact &middot; rate withheld</span></div><p class="note-line" style="margin:2px 0 0;">${esc(getOrfWithheldNote(o))}</p></div>`);
          return;
        }
        const profO = getOrfLengthProfile(o);
        const isModRes = (o.n_res || 0) > 0 && (o.mod_aa || 0) > (o.ref_aa || 0) + 15;
        const nOk = (profO.isMixedFull && profO.nFull > 0) ? profO.nFull : (isModRes ? o.n_res : o.n_int);
        const p = nh > 0 ? (nOk / nh) * 100 : 0;
        const disLbl = o.brk ? formatBreakMechanism(o.brk) : 'Stop / FS / truncated / absent';
        const disCls = o.brk?.m === 'fs' ? 'seg-fs' : (o.brk?.m === 'del' ? 'seg-del' : 'seg-stop');
        const subMeta = o.brk ? `${nh} HPRC haplotypes · ${o.brk.v}` : `${nh} HPRC haplotypes`;
        if (profO.isMixedFull && profO.nFull > 0) {
          const nOther = Math.max(0, (o.n_int || 0) - profO.nFull);
          const nDis = Math.max(0, nh - profO.nFull - nOther);
          const fAa = profO.fullAa || profO.aa;
          rows.push(renderProbRow(`${fl.title} domain scan (${fAa} aa full, ${profO.pctCanon}% canonical)`, subMeta, [
            { lbl: `Full-length Pfam ORF (${fAa} aa)`, pct: p, cnt: `${profO.nFull}/${nh}`, cls: 'seg-ok' },
            ...(nOther > 0 ? [{ lbl: 'Truncated / stub', pct: (nOther / nh) * 100, cnt: `${nOther}/${nh}`, cls: 'seg-alt' }] : []),
            ...(nDis > 0 ? [{ lbl: disLbl, pct: (nDis / nh) * 100, cnt: `${nDis}/${nh}`, cls: disCls }] : []),
          ]));
          return;
        }
        const okLbl = profO.isFragment
          ? `Internal-ATG stub only (${profO.aa}/${profO.canon} aa, not intact)`
          : (profO.isPartial ? `Truncated ORF (${profO.aa}/${profO.canon} aa)` : `Full-length Pfam ORF (${profO.aa} aa)`);
        const okCls = profO.isFragment ? 'seg-miss' : 'seg-ok';
        rows.push(renderProbRow(`${fl.title} domain scan (${profO.aa} aa modal, ${profO.pctCanon}% canonical)`, subMeta, [
          { lbl: okLbl, pct: p, cnt: `${nOk}/${nh}`, cls: okCls },
          { lbl: disLbl, pct: Math.max(0, 100 - p), cnt: `${Math.max(0, nh - nOk)}/${nh}`, cls: disCls },
        ]));
      });
    }
  } else if (r.kind === 'mei') {
    const p = x.nh > 0 ? (x.np / x.nh) * 100 : (x.af ?? 0) * 100;
    const pAbs = x.nh > 0 ? ((x.nh - x.np) / x.nh) * 100 : Math.max(0, 100 - p);
    const lblPres = x.src === 'NONREF' ? 'Insertion present' : 'GRCh38 allele present';
    const lblAbs = (x.src !== 'NONREF' && x.np === 0) ? 'Deleted in HGSVC3 (GRCh38-private)' : 'Empty site / deleted';
    rows.push(renderProbRow(x.src === 'NONREF' ? `Non-ref ${x.sub} insertion` : `Polymorphic ${x.sub} allele`, `${x.nh} HGSVC3 haplotypes`, [
      { lbl: lblPres, pct: p, cnt: `${x.np}/${x.nh}`, cls: 'seg-ok' },
      { lbl: lblAbs, pct: pAbs, cnt: `${x.nh - x.np}/${x.nh}`, cls: 'seg-miss' },
    ]));
  } else if (r.kind === 'sololtr') {
    const p = (x.af ?? 0) * 100;
    rows.push(renderProbRow(`Polymorphic ${x.sub} solo-LTR`, '754 HPRC haplotypes', [
      { lbl: 'Solo-LTR present', pct: p, cls: 'seg-ok' },
      { lbl: 'Absent / empty site', pct: Math.max(0, 100 - p), cls: 'seg-miss' },
    ]));
  } else if (r.kind === 'ncorf' && r.globalFreq != null) {
    const p = Math.min(100, Math.max(0, Number(r.globalFreq) * 100));
    rows.push(renderProbRow(r.varTier === 'nonref' ? `Non-ref ${x.aa} aa ORF vs. GRCh38 (${x.ref_aa} aa)` : `Intact ${x.aa} aa ORF`, 'HPRC pangenome haplotypes', [
      { lbl: 'Intact / carrier haplotype', pct: p, cls: 'seg-ok' },
      { lbl: r.varTier === 'nonref' ? 'GRCh38 reference allele' : 'Disrupted / non-carrier', pct: Math.max(0, 100 - p), cls: 'seg-miss' },
    ]));
  } else if (r.kind === 'teorf') {
    const nh = getOrfVerifiedNh(x);
    if (nh == null) {
      rows.push(`<div class="prob-item"><div class="prob-head"><strong>${esc(formatOrfLabel(x, x.pt).title)} (${x.mod_aa} aa)</strong><span class="note-line">${x.n_int} intact &middot; rate withheld</span></div><p class="note-line" style="margin:2px 0 0;">${esc(getOrfWithheldNote(x))}</p></div>`);
    } else {
      const p = (getOrfVerifiedFreq(x) || 0) * 100;
      const oProf = getOrfLengthProfile(x);
      const disLbl = x.brk ? formatBreakMechanism(x.brk) : (oProf.isPartial ? 'Shorter / disrupted / absent' : 'Disrupted / truncated / absent');
      const disCls = x.brk?.m === 'fs' ? 'seg-fs' : (x.brk?.m === 'del' ? 'seg-del' : 'seg-stop');
      const ftTitle = formatOrfLabel(x, x.pt).title;
      const rowTitle = oProf.isFragment
        ? `${ftTitle} domain stub (${x.mod_aa} aa, not intact)`
        : (oProf.isPartial ? `${ftTitle} truncated ORF (${x.mod_aa} aa)` : `Intact ${ftTitle} (${x.mod_aa} aa)`);
      const okLbl = oProf.isFragment ? 'Domain stub (not intact)' : (oProf.isPartial ? 'Truncated Pfam ORF' : 'Intact ORF');
      const okCls = oProf.isFragment ? 'seg-miss' : (oProf.isPartial ? 'seg-alt' : 'seg-ok');
      rows.push(renderProbRow(rowTitle, `${nh} HPRC haplotypes${x.brk ? ' · ' + x.brk.v : ''}`, [
        { lbl: okLbl, pct: p, cnt: `${x.n_int}/${nh}`, cls: okCls },
        { lbl: disLbl, pct: Math.max(0, 100 - p), cnt: `${Math.max(0, nh - x.n_int)}/${nh}`, cls: disCls },
      ]));
    }
  } else if (r.kind === 'epigenome' && x.af != null) {
    const p = x.af * 100;
    rows.push(renderProbRow(`Variant element allele frequency (${cleanClassLabel(x.mod)})`, 'HPRC epigenome cohort', [
      { lbl: 'Variant allele present', pct: p, cls: 'seg-ok' },
      { lbl: 'Alternative / reference allele', pct: Math.max(0, 100 - p), cls: 'seg-miss' },
    ]));
  }

  if (!rows.length) return '';
  return `<div class="sheet-sec"><h4>What varies here (allele &amp; state probabilities)</h4><div class="prob-list">${rows.join('')}</div></div>`;
}

// =====================================================================
// INTERACTIVE LTR ZOOM VIEWER (U3 / R / U5 + ENCODE cCRE + ChIP-seq + JASPAR)
// =====================================================================
const LTR_ZOOM_CACHE = new Map();

function closeLtrZoom() {
  const host = document.getElementById('ltr-zoom-host');
  if (host) { host.style.display = 'none'; host.innerHTML = ''; }
}

async function zoomLtrTfbs(which) {
  const r = DB.byUid[currentSheetUid];
  const host = document.getElementById('ltr-zoom-host');
  if (!r || !host || isChm13OnlyRec(r)) return;
  const x = r.raw || {};
  const chrom = r.chrom;
  const s = r.start || 0;
  const e = r.end || 0;
  if (!chrom || !chrom.startsWith('chr') || !s || e <= s) return;

  const isMinus = (r.strand === '-');
  const isHml2OrK = r.kind === 'hml2' || (x.fam || '').toUpperCase() === 'HERV-K' || /^HML-?\d/i.test(x.sub || '');
  const spanBp = e - s;
  const fallbackLtrLen = isHml2OrK ? Math.min(970, Math.max(300, Math.round(spanBp * 0.35))) : Math.min(620, Math.max(250, Math.round(spanBp * 0.25)));
  let ls = s, le = e, ltrTitle = 'Solo-LTR';

  // For non-HML-2 HERV proviruses (whose GEVE coords may mark internal sequence), snap 5'/3' LTR to real flanking RepeatMasker LTR when available
  let snappedRmskName = '';
  if (which !== 'solo' && r.kind === 'locus') {
    const padS = Math.max(0, s - 2600);
    const padE = e + 2600;
    let rmskRows = null;
    const cached = getCachedUcscData(chrom, s, e);
    if (cached && cached.rmsk) {
      rmskRows = cached.rmsk.filter(t => t.bucket === 'herv' && !/-int$/i.test(t.name) && t.end >= padS && t.start <= padE);
    } else {
      try {
        const rr = await fetch(`https://api.genome.ucsc.edu/getData/track?genome=hg38;track=rmsk;chrom=${chrom};start=${padS};end=${padE}`).then(res => res.ok ? res.json() : {});
        rmskRows = parseUcscRmsk(rr.rmsk || []).filter(t => t.bucket === 'herv' && !/-int$/i.test(t.name));
      } catch (_) { rmskRows = []; }
    }
    if (rmskRows && rmskRows.length) {
      const wantLeft = (which === '5p' && !isMinus) || (which === '3p' && isMinus);
      const mid = (s + e) / 2;
      const cands = rmskRows.filter(t => wantLeft ? t.start < mid : t.end > mid);
      if (cands.length) {
        cands.sort((a, b) => wantLeft ? Math.abs(a.end - s) - Math.abs(b.end - s) : Math.abs(a.start - e) - Math.abs(b.start - e));
        const best = cands[0];
        ls = best.start;
        le = best.end;
        snappedRmskName = best.name;
      }
    }
  }

  if (which === '5p') {
    ltrTitle = `5' LTR${snappedRmskName ? ' (' + snappedRmskName + ')' : ''} (${isMinus ? 'minus' : 'plus'} strand)`;
    if (!snappedRmskName) {
      if (isMinus) { ls = Math.max(s, e - fallbackLtrLen); le = e; }
      else { ls = s; le = Math.min(e, s + fallbackLtrLen); }
    }
  } else if (which === '3p') {
    ltrTitle = `3' LTR${snappedRmskName ? ' (' + snappedRmskName + ')' : ''} (${isMinus ? 'minus' : 'plus'} strand)`;
    if (!snappedRmskName) {
      if (isMinus) { ls = s; le = Math.min(e, s + fallbackLtrLen); }
      else { ls = Math.max(s, e - fallbackLtrLen); le = e; }
    }
  } else {
    ltrTitle = `${x.sub || 'LTR'} (${(e - s).toLocaleString()} bp)`;
  }

  host.style.display = 'block';
  host.className = 'ltr-zoom-panel';
  host.innerHTML = `<div class="ltr-zoom-head"><strong>${esc(ltrTitle)} &middot; ${esc(chrom)}:${ls.toLocaleString()}–${le.toLocaleString()}</strong><button type="button" class="act-link" onclick="closeLtrZoom()">Close</button></div><div class="note-line">Loading ENCODE v3 cCREs, ChIP-seq TFBS, and JASPAR 2024 motifs from UCSC hg38...</div>`;

  const cacheKey = `${chrom}:${ls}-${le}`;
  let data = LTR_ZOOM_CACHE.get(cacheKey);
  if (!data) {
    try {
      const base = 'https://api.genome.ucsc.edu/getData/track?genome=hg38';
      const q = `;chrom=${chrom};start=${ls};end=${le}`;
      const fireTracks = FIBER_LINEAGES.map(x => x[5]).join(',');
      const [rCcre, rChip, rJasp, rFire] = await Promise.all([
        fetch(`${base};track=encodeCcreCombined${q}`).then(res => res.ok ? res.json() : {}).catch(() => ({})),
        fetch(`${base};track=encRegTfbsClustered${q}`).then(res => res.ok ? res.json() : {}).catch(() => ({})),
        fetch(`${base};track=jaspar2024${q};maxItemsOutput=6000`).then(res => res.ok ? res.json() : {}).catch(() => ({})),
        fetch(`https://api.genome.ucsc.edu/getData/track?hubUrl=${encodeURIComponent(FIBER_HUB_URL)};genome=hg38;track=${fireTracks}${q}`).then(res => res.ok ? res.json() : {}).catch(() => ({})),
      ]);
      const firePeaks = [];
      FIBER_LINEAGES.forEach(([id, shortLbl, , , grp, tk]) => {
        (Array.isArray(rFire[tk]) ? rFire[tk] : []).forEach(p => {
          firePeaks.push({ id, cell: shortLbl, grp, chromStart: p.chromStart, chromEnd: p.chromEnd });
        });
      });
      data = {
        ccres: Array.isArray(rCcre.encodeCcreCombined) ? rCcre.encodeCcreCombined : [],
        chips: Array.isArray(rChip.encRegTfbsClustered) ? rChip.encRegTfbsClustered : [],
        jasp: Array.isArray(rJasp.jaspar2024) ? rJasp.jaspar2024 : [],
        firePeaks,
      };
      LTR_ZOOM_CACHE.set(cacheKey, data);
    } catch (err) {
      host.innerHTML = `<div class="ltr-zoom-head"><strong>${esc(ltrTitle)}</strong><button type="button" class="act-link" onclick="closeLtrZoom()">Close</button></div><div class="note-line" style="color:var(--warn);">Could not load UCSC LTR tracks: ${esc(err.message)}</div>`;
      return;
    }
  }
  LAST_LTR_ZOOM = { uid: r.uid, chrom, ls, le, isMinus, ltrTitle, cacheKey };
  renderLtrZoomFromState();
}

function renderLtrZoomFromState() {
  if (!LAST_LTR_ZOOM) return;
  const { uid, chrom, ls, le, isMinus, ltrTitle, cacheKey } = LAST_LTR_ZOOM;
  const r = DB.byUid[uid];
  const host = document.getElementById('ltr-zoom-host');
  const data = LTR_ZOOM_CACHE.get(cacheKey);
  if (!r || !host || !data) return;

  // Map genomic bp -> LTR 5'->3' x-coordinate (16..524, flipping for minus strand so U3 is always on the left!)
  const span = Math.max(1, le - ls);
  const toLtrRel = (gs, ge) => {
    const a = Math.max(ls, Math.min(le, gs));
    const b = Math.max(ls, Math.min(le, ge));
    if (isMinus) return [(le - b) / span, (le - a) / span];
    return [(a - ls) / span, (b - ls) / span];
  };
  const xOfFrac = f => 16 + Math.max(0, Math.min(1, f)) * 508;

  // Deduplicate top JASPAR 2024 motifs (score >= 450, keep best per TF family/position)
  const jaspTop = [];
  const seenTf = new Set();
  [...data.jasp].filter(m => (m.score || 0) >= 440).sort((a, b) => (b.score || 0) - (a.score || 0)).forEach(m => {
    const nm = String(m.TFName || m.name || '').replace(/\(var\.\d+\)/i, '');
    if (!nm) return;
    const key = `${nm}:${Math.round((m.chromStart - ls) / 25)}`;
    if (seenTf.has(key)) return;
    seenTf.add(key);
    jaspTop.push({ ...m, cleanName: nm });
  });
  const jaspPlot = jaspTop.slice(0, 18);

  const packBars = (items, getRange, getLbl, maxLanes) => {
    const lanes = [];
    const out = [];
    items.forEach(it => {
      const [f1, f2] = getRange(it);
      const x1 = xOfFrac(f1);
      const x2 = Math.max(x1 + 5, xOfFrac(f2));
      const lbl = getLbl(it);
      const occEnd = Math.min(524, Math.max(x2, x1 + lbl.length * 4.8 + 8));
      let li = lanes.findIndex(iv => iv.every(([a, b]) => occEnd + 3 < a || x1 > b + 3));
      if (li === -1) {
        if (lanes.length >= maxLanes) return;
        li = lanes.length;
        lanes.push([]);
      }
      lanes[li].push([x1, occEnd]);
      out.push({ it, li, x1, x2, lbl });
    });
    return { lanes: lanes.length, out };
  };

  // Combine selected live lineage FIRE peaks + selected HPRC Rel. 2 cohort FIRE peaks overlapping [ls, le]
  const ltrFireItems = (data.firePeaks || []).filter(p => FIBER_SELECTED.has(p.id || p.cell));
  if (FIBER_SELECTED.has('HPRC') && r.fire && Array.isArray(r.fire.pks)) {
    r.fire.pks.forEach(([ps, pe, nh, pa]) => {
      if (pe >= ls && ps <= le) {
        ltrFireItems.unshift({ id: 'HPRC', cell: `HPRC ${Math.round(pa)}% (${nh}h)`, grp: 'cohort', chromStart: ps, chromEnd: pe, isCohort: true });
      }
    });
  }
  const ccrePack = packBars(data.ccres, c => toLtrRel(c.chromStart, c.chromEnd), c => `${c.encodeLabel || c.ucscLabel || 'cCRE'} (${c.name || ''})`, 2);
  const firePack = packBars(ltrFireItems, p => toLtrRel(p.chromStart, p.chromEnd), p => p.cell, 5);
  const chipPack = packBars(data.chips, t => toLtrRel(t.chromStart, t.chromEnd), t => t.name || 'TF', 4);
  const jaspPack = packBars(jaspPlot, m => toLtrRel(m.chromStart, m.chromEnd), m => m.cleanName, 4);

  let y = 20;
  let svgParts = [];
  // LTR U3 / R / U5 reference bar (HML-2 LTR5_Hs proportions: U3 ~75%, R ~9%, U5 ~16%)
  const u3W = 508 * 0.75, rW = 508 * 0.09, u5W = 508 * 0.16;
  svgParts.push(`<text x="16" y="13" font-size="9" font-weight="600" fill="#4d4d4d">5' &rarr; 3' LTR orientation (${span.toLocaleString()} bp · ${esc(chrom)}:${ls.toLocaleString()}–${le.toLocaleString()} ${isMinus ? '−' : '+'})</text>`);
  svgParts.push(`<rect x="16" y="${y}" width="${u3W.toFixed(1)}" height="18" rx="1" fill="#0b57a4"/><text x="${(16 + u3W / 2).toFixed(1)}" y="${y + 12}" text-anchor="middle" font-size="8.5" font-weight="600" fill="#ffffff">U3 (Enhancer / Promoter)</text>`);
  svgParts.push(`<rect x="${(16 + u3W + 1).toFixed(1)}" y="${y}" width="${(rW - 2).toFixed(1)}" height="18" rx="1" fill="#2c4c76"/><text x="${(16 + u3W + rW / 2).toFixed(1)}" y="${y + 12}" text-anchor="middle" font-size="8.5" font-weight="600" fill="#ffffff">R</text>`);
  svgParts.push(`<rect x="${(16 + u3W + rW + 1).toFixed(1)}" y="${y}" width="${(u5W - 1).toFixed(1)}" height="18" rx="1" fill="#525252"/><text x="${(16 + u3W + rW + u5W / 2).toFixed(1)}" y="${y + 12}" text-anchor="middle" font-size="8.5" font-weight="600" fill="#ffffff">U5</text>`);
  y += 28;

  // ENCODE cCREs track
  svgParts.push(`<text x="16" y="${y}" font-size="8.5" font-weight="700" fill="#9a3412">ENCODE v3 cCREs (${data.ccres.length})</text>`);
  y += 5;
  if (ccrePack.out.length) {
    ccrePack.out.forEach(({ it, li, x1, x2, lbl }) => {
      const ry = y + li * 16;
      const col = /PLS/i.test(it.encodeLabel) ? '#c92a2a' : (/CTCF/i.test(it.encodeLabel) ? '#0b7285' : '#d97706');
      svgParts.push(`<g><title>${esc(it.name)} · ${esc(it.encodeLabel || it.ucscLabel)} · ${esc(chrom)}:${it.chromStart.toLocaleString()}-${it.chromEnd.toLocaleString()}</title>
        <rect x="${x1.toFixed(1)}" y="${ry}" width="${Math.max(5, x2 - x1).toFixed(1)}" height="10" rx="1" fill="${col}"/>
        <text x="${Math.min(430, x1 + 2).toFixed(1)}" y="${ry + 8.5}" font-size="7.5" font-weight="600" fill="${(x2 - x1) > 70 ? '#ffffff' : '#1a1a1a'}">${esc(trimText(lbl, 22))}</text>
      </g>`);
    });
    y += Math.max(1, ccrePack.lanes) * 16 + 6;
  } else {
    svgParts.push(`<text x="16" y="${y + 10}" font-size="8" fill="#767676">No ENCODE v3 cCRE overlapping this LTR span</text>`);
    y += 18;
  }

  // Fiber-seq FIRE single-molecule open chromatin track (respects active FIRE compendium toggles)
  const nSelFire = FIBER_LINEAGES.filter(([id]) => FIBER_SELECTED.has(id)).length + (FIBER_SELECTED.has('HPRC') ? 1 : 0);
  svgParts.push(`<text x="16" y="${y}" font-size="8.5" font-weight="700" fill="#0f766e">Fiber-seq FIRE single-molecule open chromatin (${ltrFireItems.length} peaks across ${nSelFire} selected tracks)</text>`);
  y += 5;
  if (firePack.out.length) {
    firePack.out.forEach(({ it, li, x1, x2, lbl }) => {
      const ry = y + li * 16;
      const col = FIBER_GROUPS[it.grp]?.color || '#0f766e';
      svgParts.push(`<g><title>Fiber-seq FIRE (${esc(it.cell)}) · ${esc(chrom)}:${it.chromStart.toLocaleString()}-${it.chromEnd.toLocaleString()}</title>
        <rect x="${x1.toFixed(1)}" y="${ry + 1}" width="${Math.max(5, x2 - x1).toFixed(1)}" height="9" rx="1" fill="${col}"/>
        <text x="${Math.min(455, x1).toFixed(1)}" y="${ry + 15}" font-size="7.3" font-family="Menlo,Consolas,monospace" font-weight="${it.isCohort ? '700' : '400'}" fill="${col}">${esc(lbl)}</text>
      </g>`);
    });
    y += Math.max(1, firePack.lanes) * 16 + 7;
  } else {
    svgParts.push(`<text x="16" y="${y + 10}" font-size="8" fill="#767676">0 called Fiber-seq FIRE peaks in the ${nSelFire} currently selected FIRE compendium track(s) across this LTR span</text>`);
    y += 18;
  }

  // ENCODE ChIP-seq TFBS track
  svgParts.push(`<text x="16" y="${y}" font-size="8.5" font-weight="700" fill="#1e3a5f">ENCODE ChIP-seq bound TFs (${data.chips.length})</text>`);
  y += 5;
  if (chipPack.out.length) {
    chipPack.out.forEach(({ it, li, x1, x2, lbl }) => {
      const ry = y + li * 16;
      svgParts.push(`<g><title>${esc(it.name)} (ENCODE ChIP-seq score ${it.score}) · ${esc(chrom)}:${it.chromStart.toLocaleString()}-${it.chromEnd.toLocaleString()}</title>
        <rect x="${x1.toFixed(1)}" y="${ry + 2}" width="${Math.max(4, x2 - x1).toFixed(1)}" height="8" rx="1" fill="#1e3a5f"/>
        <text x="${Math.min(485, x1).toFixed(1)}" y="${ry + 15}" font-size="7.5" font-family="Menlo,Consolas,monospace" fill="#1e3a5f">${esc(lbl)}</text>
      </g>`);
    });
    y += Math.max(1, chipPack.lanes) * 16 + 8;
  } else {
    svgParts.push(`<text x="16" y="${y + 10}" font-size="8" fill="#767676">0 uniquely mapped ENCODE ChIP-seq peaks (young LTR5_Hs copies often multi-map in short-read ChIP-seq)</text>`);
    y += 18;
  }

  // JASPAR 2024 sequence motifs track
  svgParts.push(`<text x="16" y="${y}" font-size="8.5" font-weight="700" fill="#1b7340">JASPAR 2024 high-scoring TF motifs (score &ge; 440; top ${jaspPlot.length} of ${jaspTop.length})</text>`);
  y += 5;
  if (jaspPack.out.length) {
    jaspPack.out.forEach(({ it, li, x1, x2, lbl }) => {
      const ry = y + li * 16;
      svgParts.push(`<g><title>${esc(it.TFName)} (${esc(it.name)}, score ${it.score}, strand ${it.strand}) · ${esc(chrom)}:${it.chromStart.toLocaleString()}-${it.chromEnd.toLocaleString()}</title>
        <rect x="${x1.toFixed(1)}" y="${ry + 2}" width="${Math.max(5, x2 - x1).toFixed(1)}" height="7" rx="1" fill="#1b7340"/>
        <text x="${Math.min(480, x1).toFixed(1)}" y="${ry + 15}" font-size="7.5" font-family="Menlo,Consolas,monospace" fill="#1b5e36">${esc(lbl)}</text>
      </g>`);
    });
    y += Math.max(1, jaspPack.lanes) * 16 + 8;
  } else {
    svgParts.push(`<text x="16" y="${y + 10}" font-size="8" fill="#767676">No JASPAR 2024 motifs above score 440 in this span</text>`);
    y += 18;
  }

  // bp ruler
  svgParts.push(`<line x1="16" y1="${y}" x2="524" y2="${y}" stroke="#9aa5b4" stroke-width="1"/>`);
  [0, 0.25, 0.5, 0.75, 1].forEach(f => {
    const rx = xOfFrac(f);
    const anc = f === 0 ? 'start' : (f === 1 ? 'end' : 'middle');
    svgParts.push(`<text x="${rx.toFixed(1)}" y="${y + 11}" text-anchor="${anc}" font-size="8" font-family="Menlo,Consolas,monospace" fill="#6b6b6b">${Math.round(f * span)} bp</text>`);
  });
  const svgH = y + 18;

  const chipNames = [...new Set(data.chips.map(t => t.name))].slice(0, 14);
  const jaspNames = [...new Set(jaspTop.map(m => m.cleanName))].slice(0, 16);
  const metaBits = [];
  if (data.ccres.length) metaBits.push(`<strong>cCREs:</strong> ${data.ccres.map(c => `${esc(c.encodeLabel || c.ucscLabel)} (${esc(c.name)})`).join(', ')}`);
  if (chipNames.length) metaBits.push(`<strong>ChIP-seq TFs:</strong> ${chipNames.map(esc).join(', ')}`);
  if (jaspNames.length) metaBits.push(`<strong>Top JASPAR motifs:</strong> ${jaspNames.map(esc).join(', ')}`);

  host.innerHTML = `<div class="ltr-zoom-head">
      <strong>${esc(ltrTitle)} &middot; TFBS &amp; ENCODE cCRE zoom</strong>
      <button type="button" class="act-link" onclick="closeLtrZoom()">Close zoom</button>
    </div>
    <svg viewBox="0 0 540 ${svgH}" width="100%" style="display:block;">${svgParts.join('')}</svg>
    ${metaBits.length ? `<div class="note-line" style="margin-top:6px;line-height:1.5;">${metaBits.join(' &middot; ')}</div>` : ''}`;
}

function renderHml2MinimapStrip(x) {
  // Text-only K108a alignment & deletion summary (the structural track is drawn inside the single unified HML-2 SVG)
  if (!Array.isArray(x?.cov) || !x.cov.length) return '';
  const KLEN = 9472;
  const retainedBp = x.cov.reduce((acc, [a, b]) => acc + Math.max(0, b - a), 0);
  const retPct = ((retainedBp / KLEN) * 100).toFixed(1);
  const dels = Array.isArray(x.dels) ? x.dels : [];
  const srcNote = x.et === 'empty_site'
    ? (x.ins_bp ? `modal +${x.ins_bp.toLocaleString()} bp HPRC Rel. 2 allele` : 'modal HPRC Rel. 2 allele')
    : 'GRCh38 sequence';
  const delSummary = dels.length
    ? `<div class="note-line" style="font-size:11px;margin-top:2px;color:#7f1d1d;"><strong>Missing / deleted vs. K108a (&ge;60 bp):</strong> ${dels.map(([da, db, lbl]) => `<strong>${esc(lbl || 'Deletion')}</strong> (K108a ${da.toLocaleString()}–${db.toLocaleString()} bp, −${(db - da).toLocaleString()} bp)`).join(' &middot; ')}</div>`
    : `<div class="note-line" style="font-size:11px;margin-top:2px;color:#065f46;"><strong>Full-length alignment:</strong> No deletions or truncations &ge;60 bp vs. canonical K108a.</div>`;
  return `<div class="note-line" style="font-size:11px;margin-top:4px;"><strong>K108a (9,472 bp) alignment</strong> (${esc(srcNote)}): <strong>${retainedBp.toLocaleString()} bp retained (${retPct}%)</strong>${dels.length ? ` &middot; ${dels.length} gap${dels.length === 1 ? '' : 's'} &ge;60 bp` : ''}.</div>${delSummary}`;
}

function getHml2DepthCnv(x) {
  if (!x || !DB.hml2DepthCnv) return null;
  const cands = [];
  const add = s => {
    if (!s) return;
    const clean = String(s).replace(/^HML-2_/, '').trim();
    if (clean) {
      cands.push(clean, `${clean}_hg38`, clean.replace(/_hg38$/, ''), clean.replace(/_CHM13$/, ''));
    }
  };
  add(x.loc);
  add(x.id);
  if (x.alias) x.alias.split(',').forEach(add);
  for (const k of cands) {
    if (DB.hml2DepthCnv[k]) return { key: k, data: DB.hml2DepthCnv[k] };
  }
  return null;
}

function renderDepthCnvSection(r) {
  const x = r.raw || {};
  const summaryRows = [];
  const detailBlocks = [];

  // A. Curated HML-2 read-depth CNV + Bayesian multi-copy QC (40 HML-2 loci)
  const hit = r.kind === 'hml2' ? getHml2DepthCnv(x) : null;
  if (hit) {
    const d = hit.data;
    const pctFmt = v => v != null ? `${Math.round(v * 100)}%` : '—';
    const c44 = d.c44 || null;
    if (d.n_rows > 0) {
      const clsStr = d.classes
        ? Object.entries(d.classes).map(([k, v]) => `${k}: ${v}`).join(', ')
        : '';
      const tip = [
        'Curated HML-2 read-depth CNV validation',
        `Diploid-scaled 2× (body/flank): median ${d.hc_med.toFixed(2)}, range ${d.hc_min.toFixed(2)}–${d.hc_max.toFixed(2)}`,
        d.body_med != null && d.flank_med != null ? `Median depth: body ${d.body_med.toFixed(1)}× vs. flank ${d.flank_med.toFixed(1)}×${d.het_med != null ? ` · NucFreq het ${d.het_med}%` : ''}` : '',
        clsStr ? `Classes: ${clsStr}` : '',
        c44 ? `Bayesian multi-copy QC (n=${c44.n}): P(CNV) ${pctFmt(c44.p_cnv)} · P(segdup) ${pctFmt(c44.p_sd)} · P(array) ${pctFmt(c44.p_arr)} · P(assembly error) ${pctFmt(c44.p_err)}` : '',
        '~2.0 = 1 copy/haplotype (diploid); ~1.0 = haploid/hemizygous',
      ].filter(Boolean).join('||');
      summaryRows.push(`<dt>HML-2 read depth</dt><dd class="mono" data-tip="${esc(tip)}"><strong>median CN ${d.hc_med.toFixed(2)}</strong> <span class="depth-meta">(${d.hc_min.toFixed(2)}–${d.hc_max.toFixed(2)}; ${d.n_samp} sample${d.n_samp === 1 ? '' : 's'}, ${d.n_rows} region${d.n_rows === 1 ? '' : 's'})</span></dd>`);
    }
    if (c44) {
      detailBlocks.push(`<div class="note-line" style="font-size:11.3px;margin-bottom:6px;">
        <strong>Bayesian multi-copy QC</strong> (${c44.n} evaluated candidate${c44.n === 1 ? '' : 's'}):
        <span class="mono">P(true CNV) ${pctFmt(c44.p_cnv)} &middot; P(segdup) ${pctFmt(c44.p_sd)} &middot; P(array) ${pctFmt(c44.p_arr)} &middot; P(assembly error) ${pctFmt(c44.p_err)}</span>
      </div>`);
    }
    if (Array.isArray(d.hap_dist) && d.hap_dist.length) {
      const hd = d.hap_dist.map(([cn, n]) => `<span class="mono">${esc(cn)}&times; (${n})</span>`).join(', ');
      const hdTip = `Haplotype internal-unit CN: ${d.hap_dist.map(([cn, n]) => `${cn}× (${n})`).join(', ')}`;
      const pdTip = Array.isArray(d.per_dist) && d.per_dist.length
        ? `Person total internal-unit CN: ${d.per_dist.map(([cn, n]) => `${cn}× (${n})`).join(', ')}`
        : '';
      const totHaps = d.hap_dist.reduce((acc, [, n]) => acc + Number(n || 0), 0);
      const cnNums = d.hap_dist.map(([cn]) => Number(cn)).filter(Number.isFinite);
      const minCn = cnNums.length ? Math.min(...cnNums) : 0;
      const maxCn = cnNums.length ? Math.max(...cnNums) : 0;
      const rangeStr = cnNums.length ? (minCn === maxCn ? `${minCn}&times;/hap` : `${minCn}–${maxCn}&times;/hap`) : `${d.hap_dist.length} states`;
      const tip = [hdTip, pdTip].filter(Boolean).join('||');
      summaryRows.push(`<dt>Internal-unit CN</dt><dd class="mono" data-tip="${esc(tip)}">${rangeStr} <span class="depth-meta">(${totHaps} haps; hover or expand for counts)</span></dd>`);
      detailBlocks.push(`<div class="note-line" style="font-size:11.5px;margin-bottom:3px;"><strong>Haplotype internal-unit CN:</strong> ${hd}</div>`);
    }
    if (Array.isArray(d.per_dist) && d.per_dist.length) {
      const pd = d.per_dist.map(([cn, n]) => `<span class="mono">${esc(cn)}&times; (${n})</span>`).join(', ');
      detailBlocks.push(`<div class="note-line" style="font-size:11.5px;margin-bottom:8px;"><strong>Person total internal-unit CN:</strong> ${pd}</div>`);
    }
    if (Array.isArray(d.ex) && d.ex.length) {
      const capNote = d.n_rows > d.ex.length ? `Top ${d.ex.length} of ${d.n_rows} measured regions sorted by depth-estimated CN` : `${d.ex.length} measured region${d.ex.length === 1 ? '' : 's'}`;
      detailBlocks.push(`<div class="note-line" style="font-size:11.2px;font-weight:600;color:var(--ink);margin:6px 0 3px;">Curated HML-2 per-region depth (${esc(capNote)})</div>
      <div class="table-surface"><table>
        <thead><tr><th>Sample</th><th>Region</th><th>Body</th><th>Flank</th><th>Est. CN</th><th>Class</th></tr></thead>
        <tbody>${d.ex.map(([samp, reg, body, flank, hc, cls]) => `<tr>
          <td class="mono">${esc(samp)}</td><td class="mono">${esc(reg)}</td>
          <td class="mono">${body.toFixed(1)}&times;</td><td class="mono">${flank.toFixed(1)}&times;</td>
          <td class="mono"><strong>${hc.toFixed(2)}</strong></td><td>${esc(cls || '—')}</td>
        </tr>`).join('')}</tbody>
      </table></div>`);
    }
  }

  // B. Segdup-wide orthogonal read-depth copy number (HPRC PacBio HiFi + 1KGP 3,202 + HGSVC3 HiFiCNV)
  const sdRec = DB.segdupDepthCnv?.loci?.[x.id];
  const sdMeta = DB.segdupDepthCnv?._meta || {};
  if (sdRec) {
    if (sdRec.hifi && sdRec.hifi.n > 0) {
      const hf = sdRec.hifi;
      const mqPct = hf.mq20_med != null ? `${Math.round(hf.mq20_med * 100)}%` : '—';
      const isEmpBp = (x.et === 'empty_site' || x.rs === 'empty_site' || x.rs === 'ABSENT') && ((x.e || x.s) - x.s) <= 10;
      const tip = [
        `HPRC Winnowmap GRCh38 PacBio HiFi depth (n=${hf.n})`,
        `2× (primary body / 21-window autosomal baseline): median ${hf.cn_med.toFixed(2)}, range ${hf.cn_min.toFixed(2)}–${hf.cn_max.toFixed(2)}`,
        `Primary body ${hf.pri_med.toFixed(1)}× vs. flank ${hf.flank_med.toFixed(1)}× · all-aln median CN ${hf.all_med.toFixed(2)} · MAPQ≥20 ${mqPct}`,
        isEmpBp ? 'Measured across 200 bp GRCh38 empty-site breakpoint (~1.0 in het carriers)' : '',
      ].filter(Boolean).join('||');
      summaryRows.push(`<dt>HPRC HiFi depth</dt><dd class="mono" data-tip="${esc(tip)}"><strong>median CN ${hf.cn_med.toFixed(2)}</strong> <span class="depth-meta">(${hf.cn_min.toFixed(2)}–${hf.cn_max.toFixed(2)}; n=${hf.n}; MAPQ&ge;20 ${mqPct})</span></dd>`);
      if (Array.isArray(hf.ex) && hf.ex.length) {
        const tblLbl = hf.ex.length === hf.n ? `${hf.n} samples` : `${hf.ex.length} of ${hf.n} samples`;
        detailBlocks.push(`<div class="note-line" style="font-size:11.2px;font-weight:600;color:var(--ink);margin:10px 0 3px;">Per-sample HPRC PacBio HiFi depth (${tblLbl}, sorted by divergence from 2.0&times;)</div>
          <div class="table-surface"><table>
            <thead><tr><th>Sample</th><th>Pop</th><th>Primary</th><th>All-aln</th><th>Base</th><th>Est. CN</th><th>MAPQ&ge;20</th></tr></thead>
            <tbody>${hf.ex.map(([samp, pop, pri, allD, base, cn, mq]) => `<tr>
              <td class="mono">${esc(samp)}</td><td>${esc(pop || '—')}</td>
              <td class="mono">${pri.toFixed(1)}&times;</td><td class="mono">${allD.toFixed(1)}&times;</td>
              <td class="mono">${base.toFixed(1)}&times;</td><td class="mono"><strong>${cn.toFixed(2)}</strong></td>
              <td class="mono">${Math.round(mq * 100)}%</td>
            </tr>`).join('')}</tbody>
          </table></div>`);
      }
    }
    if (sdRec.kgp) {
      const k = sdRec.kgp;
      const distTxt = (k.dist || []).map(([cn, cnt]) => `${cn}× (${Number(cnt).toLocaleString()})`).join(', ');
      const popTxt = k.pops && Object.keys(k.pops).length
        ? Object.entries(k.pops).map(([sp, val]) => `${sp} ${Number(val).toFixed(2)}×`).join(' · ')
        : '';
      const spanKb = ((k.e - k.s) / 1000).toFixed(1);
      const tip = [
        `1000 Genomes GATK-SV RD_CN (n=${Number(k.n).toLocaleString()}, 34.5× WGS)`,
        `Median ${k.med}×, mean ${Number(k.mean).toFixed(2)}×, range ${k.min}–${k.max}×`,
        popTxt ? `Superpop means: ${popTxt}` : '',
        `Call: ${k.id} (${k.svt}, ${spanKb} kb${k.n_calls > 1 ? `; ${k.n_calls} overlapping` : ''})`,
      ].filter(Boolean).join('||');
      summaryRows.push(`<dt>1000G RD-CNV</dt><dd class="mono" data-tip="${esc(tip)}"><strong>median ${k.med}&times;</strong>, mean ${Number(k.mean).toFixed(2)}&times; <span class="depth-meta">(${k.min}–${k.max}&times;; n=${Number(k.n).toLocaleString()})</span></dd>`);
      const distHtml = (k.dist || []).map(([cn, cnt]) => `<span class="mono">${esc(cn)}&times; (${Number(cnt).toLocaleString()})</span>`).join(', ');
      const popHtml = k.pops && Object.keys(k.pops).length
        ? Object.entries(k.pops).map(([sp, val]) => `<span class="mono">${esc(sp)} ${Number(val).toFixed(2)}&times;</span>`).join(' &middot; ')
        : '';
      detailBlocks.push(`<div class="note-line" style="font-size:11.3px;margin:8px 0 4px;">
        <strong>1000 Genomes GATK-SV (n=${Number(k.n).toLocaleString()}):</strong> ${distHtml}
        ${popHtml ? `<div style="margin-top:2px;">Mean CN by superpopulation: ${popHtml}</div>` : ''}
        <div style="margin-top:2px;color:var(--faint);font-size:10.8px;">Spanning call: <span class="mono">${esc(k.id)}</span> (${esc(k.svt)}, ${esc(x.c)}:${Number(k.s).toLocaleString()}–${Number(k.e).toLocaleString()}, ${spanKb} kb${k.n_calls > 1 ? `; ${k.n_calls} overlapping` : ''}).</div>
      </div>`);
    } else {
      const nKgp = Number(sdMeta.n_kgp_samples || 3202).toLocaleString();
      summaryRows.push(`<dt>1000G RD-CNV</dt><dd data-tip="${esc(`No variant GATK-SV read-depth CNV call overlaps this locus across ${nKgp} genomes (34.5× Illumina WGS).`)}">No variant call <span class="depth-meta">(n=${nKgp})</span></dd>`);
    }
    if (sdRec.hificnv) {
      const hc = sdRec.hificnv;
      const distTxt = (hc.dist || []).map(([cn, cnt]) => `${cn}× (${cnt})`).join(', ');
      const tip = [
        `HGSVC3 PacBio HiFiCNV (n=${hc.n} genomes)`,
        `${hc.n_var}/${hc.n} variant calls, range ${hc.min}–${hc.max}×`,
        distTxt ? `Counts: ${distTxt}` : '',
      ].filter(Boolean).join('||');
      summaryRows.push(`<dt>HGSVC3 HiFiCNV</dt><dd class="mono" data-tip="${esc(tip)}"><strong>${hc.n_var}/${hc.n} variant</strong> <span class="depth-meta">(range ${hc.min}–${hc.max}&times;)</span></dd>`);
      const distHtml = (hc.dist || []).map(([cn, cnt]) => `<span class="mono">${esc(cn)}&times; (${cnt})</span>`).join(', ');
      const exHtml = (hc.ex || []).slice(0, 10).map(([samp, cn, pass]) => `<span class="mono">${esc(samp)} ${cn}&times;${pass ? '' : '*'}</span>`).join(', ');
      detailBlocks.push(`<div class="note-line" style="font-size:11.3px;margin:6px 0 2px;">
        <strong>HGSVC3 HiFiCNV (n=${hc.n}):</strong> ${distHtml}
        ${exHtml ? `<div style="color:var(--muted);font-size:10.9px;margin-top:2px;">Variant samples: ${exHtml}${hc.ex.some(z => !z[2]) ? ' <span style="color:var(--faint);">(* = TARGET_SIZE filter)</span>' : ''}</div>` : ''}
      </div>`);
    } else {
      const nHc = sdMeta.n_hificnv_samples || 39;
      summaryRows.push(`<dt>HGSVC3 HiFiCNV</dt><dd data-tip="${esc(`0/${nHc} HGSVC3 PacBio HiFi genomes carry a gain/loss call here (reference diploid ploidy).`)}">0/${nHc} variant <span class="depth-meta">(diploid)</span></dd>`);
    }
  }

  if (!summaryRows.length && !detailBlocks.length) return '';
  const hoverBits = ['Sequencing-depth copy number & segdup validation (click to expand)'];
  if (hit && hit.data?.n_rows > 0) {
    hoverBits.push(`HML-2 read depth: median CN ${hit.data.hc_med.toFixed(2)} (${hit.data.hc_min.toFixed(2)}–${hit.data.hc_max.toFixed(2)}; ${hit.data.n_samp} samples)`);
  }
  if (sdRec?.hifi?.n > 0) hoverBits.push(`HPRC HiFi: median CN ${sdRec.hifi.cn_med.toFixed(2)} (n=${sdRec.hifi.n})`);
  if (sdRec?.kgp) hoverBits.push(`1000G RD-CNV: median ${sdRec.kgp.med}× (n=${Number(sdRec.kgp.n).toLocaleString()})`);
  if (sdRec?.hificnv) hoverBits.push(`HGSVC3 HiFiCNV: ${sdRec.hificnv.n_var}/${sdRec.hificnv.n} variant`);
  const summaryHtml = summaryRows.length ? `<dl class="kv depth-kv">${summaryRows.join('')}</dl>` : '';
  return `<details class="depth-details depth-sec-toggle">
    <summary data-tip="${esc(hoverBits.join('||'))}">Sequencing-depth copy number &amp; segdup validation</summary>
    <div class="depth-details-body">${summaryHtml}${detailBlocks.length ? `<div style="margin-top:${summaryHtml ? '8px' : '0'};">${detailBlocks.join('')}</div>` : ''}</div>
  </details>`;
}

function renderHml2SchematicSvg(x, pt, linkedOrfs) {
  const rt = x.routes || x.routes_all_prv || x.routes_s8 || x.frag_routes || null;
  const dis = getHml2DisruptMap(x) || {};
  const byFt = {};
  (linkedOrfs || []).forEach(o => { if (!byFt[o.ft] || (o.freq || 0) > (byFt[o.ft].freq || 0)) byFt[o.ft] = o; });

  const n = rt?.n || x.prv || x.nh || 0;
  const pct = c => {
    if (!n || !c) return 0;
    if (c >= n) return 100;
    const raw = (c / n) * 100;
    if (raw < 0.5) return Math.max(0.1, Number(raw.toFixed(1)));
    if (raw >= 99.5) return Math.min(99.9, Number(raw.toFixed(1)));
    return Math.round(raw);
  };
  const fillOf = p => p >= 75 ? '#0b57a4' : (p >= 20 ? '#945200' : (p > 0 ? '#5c6670' : '#e6e6e6'));
  const txtOf = p => p > 0 ? '#ffffff' : '#525252';
  const mutedFillOf = p => p >= 75 ? '#5b8cc2' : (p >= 20 ? '#b88b52' : '#d8d8d8');

  const pGag = rt ? pct(rt.gag) : Math.round((byFt.gag?.freq || 0) * 100);
  const pPro = rt ? pct(rt.gag_pro) : Math.round((byFt.pro?.freq || 0) * 100);
  const pPol = rt ? pct(rt.gag_pro_pol) : Math.round((byFt.pol?.freq || 0) * 100);
  const pEnv = rt ? (pt === 'Type 1' ? pct(rt.t1_env) : pct(rt.env)) : Math.round((byFt.env?.freq || 0) * 100);
  const pGppe = rt ? pct(rt.gag_pro_pol_env) : 0;
  const pAcc = rt ? (pt === 'Type 1' ? pct(rt.np9) : pct(rt.rec)) : Math.round((byFt.rec?.freq || 0) * 100);

  const isEmptyRef = x.et === 'empty_site';
  const bp = isEmptyRef ? (x.ins_bp || 0) : ((x.s > 0 && x.e > x.s) ? (x.e - x.s) : 0);
  const isFrag = Boolean(x.frag || rt?.frag || (bp > 50 && bp < 5500 && !(x.cnv?.prv > 0)));
  const isArray = Boolean(x.et === 'tandem_array' || x.et === 'array_bucket' || (x.cnv && (x.cnv.max_cp >= 3 || x.cnv.mc >= 5)));
  const canZoomLtr = Boolean(!isEmptyRef && x.c && x.c.startsWith('chr') && x.s > 0 && (x.e - x.s) > 100);
  const CANON_LEN = pt === 'Type 1'
    ? { gag: 666, pro: 334, pol: 874, env: 581, rec: 105, np9: 74 }
    : { gag: 666, pro: 334, pol: 956, env: 699, rec: 105, np9: 74 };
  const K108_WIN = { gag: [1112, 3112], pro: [2938, 3918], pol: [3915, 6749], env: [6451, 8550], rec: [6700, 8450], np9: [6490, 8450] };
  const covFrac = (a, b) => {
    if (!Array.isArray(x.cov) || !x.cov.length || b <= a) return null;
    let ov = 0;
    x.cov.forEach(([ca, cb]) => { ov += Math.max(0, Math.min(b, cb) - Math.max(a, ca)); });
    return ov / (b - a);
  };

  const domainState = (gKey, pVal) => {
    const d = dis[gKey];
    if (d) {
      const tot = (d.ok || 0) + (d.stop || 0) + (d.fs || 0) + (d.del || 0) + (d.abs || 0) + (d.start || 0) + (d.ins || 0) + (d.miss || 0);
      if (tot > 0) {
        const canon = d.canon || CANON_LEN[gKey] || 600;
        const absPct = Math.round(((d.abs || 0) / tot) * 100);
        const delPct = Math.round(((d.del || 0) / tot) * 100);
        const otherBreakdown = excl => {
          const parts = [];
          if (excl !== 'del' && d.del) parts.push(`${d.del} del`);
          if (excl !== 'abs' && d.abs) parts.push(`${d.abs} absent/del`);
          if (excl !== 'fs' && d.fs) parts.push(`${d.fs} FS`);
          if (excl !== 'stop' && d.stop) parts.push(`${d.stop} stop`);
          if (excl !== 'start' && d.start) parts.push(`${d.start} start lost`);
          if (excl !== 'ins' && d.ins) parts.push(`${d.ins} ins`);
          if (excl !== 'miss' && d.miss) parts.push(`${d.miss} other/uncalled`);
          if (d.ok) parts.push(`${d.ok} intact`);
          return parts.join(', ');
        };
        if ((d.abs || 0) / tot >= 0.5 && pVal === 0) {
          const rest = tot - (d.abs || 0);
          return { mode: 'abs', tag: `Deleted (${absPct}%)`, pct: absPct, n: d.abs || 0, tot, canon, rest, otherNote: rest > 0 ? otherBreakdown('abs') : '' };
        }
        if ((d.del || 0) / tot >= 0.5 && pVal === 0) {
          const rest = tot - (d.del || 0);
          return { mode: 'del', tag: `${d.pos || 'Major del'} (${delPct}%)`, pct: delPct, n: d.del || 0, tot, dels: d.dels || null, canon, rest, otherNote: rest > 0 ? otherBreakdown('del') : '' };
        }
        const disN = tot - (d.ok || 0);
        const disPct = Math.round((disN / tot) * 100);
        const fsN = d.fs || 0;
        const stN = d.stop || 0;
        const insN = d.ins || 0;
        const startN = d.start || 0;
        const delN = d.del || 0;
        const isRecurrent = cnt => cnt > 0 && ((cnt / tot) >= 0.04 || cnt >= 10);
        const pctStr = cnt => {
          const p = Math.round((cnt / tot) * 100);
          return p > 0 ? `${p}%` : '<1%';
        };
        const maxPoint = Math.max(fsN, stN, insN, startN);
        if (disPct >= 4 || isRecurrent(fsN) || isRecurrent(stN) || isRecurrent(insN) || isRecurrent(startN)) {
          if (delN >= maxPoint && delN > 0) {
            return { mode: 'del_part', tag: `${d.pos || 'Del'} (${delPct}%)`, pct: delPct, n: delN, tot, dels: d.dels || null, canon };
          }
          const breaks = [];
          const fsAa = d.fs_aa || (/^N-del\(/i.test(d.pos || '') ? 1 : null);
          const want = cnt => cnt > 0 && (isRecurrent(cnt) || (cnt === maxPoint && disPct >= 5));
          if (want(fsN)) {
            const shortLbl = d.fs_aa ? `FS@${d.fs_aa}` : (d.pos || 'FS');
            breaks.push({ kind: 'fs', aa: fsAa, n: fsN, pct: Math.round((fsN / tot) * 100), shortLbl, tag: `${shortLbl} (${pctStr(fsN)})` });
          }
          if (want(stN)) {
            const shortLbl = d.stop_aa ? (d.stop_lbl || `Stop@${d.stop_aa}`) : 'Stop';
            breaks.push({ kind: 'stop', aa: d.stop_aa || null, n: stN, pct: Math.round((stN / tot) * 100), shortLbl, tag: `${shortLbl} (${pctStr(stN)})` });
          }
          if (want(insN)) {
            const shortLbl = d.ins_aa ? (d.ins_lbl || `Ins@${d.ins_aa}`) : 'Ins';
            const detail = d.ins_detail ? ` ${d.ins_detail}` : '';
            breaks.push({ kind: 'ins', aa: d.ins_aa || null, n: insN, pct: Math.round((insN / tot) * 100), shortLbl, detail, tag: `${shortLbl} (${pctStr(insN)})` });
          }
          if (want(startN)) {
            breaks.push({ kind: 'start', aa: 1, n: startN, pct: Math.round((startN / tot) * 100), shortLbl: 'Start lost', tag: `Start lost (${pctStr(startN)})` });
          }
          if (breaks.length) {
            breaks.sort((a, b) => (b.n - a.n) || ((a.aa ?? 9999) - (b.aa ?? 9999)));
            const primary = breaks[0];
            const countBits = [];
            if (stN) countBits.push(`${stN} stop (${pctStr(stN)})`);
            if (fsN) countBits.push(`${fsN} frameshift (${pctStr(fsN)})`);
            if (insN) countBits.push(`${insN} disrupting insertion (${pctStr(insN)})`);
            if (startN) countBits.push(`${startN} start lost (${pctStr(startN)})`);
            const countNote = `${countBits.join(', ')} of ${tot}`;
            if (breaks.some(b => b.aa != null)) {
              return { mode: 'break', kind: primary.kind, shortLbl: primary.shortLbl, tag: primary.tag, breakAa: primary.aa, breaks, canon, countNote };
            }
            return { mode: 'unloc', kind: primary.kind, tag: primary.tag, canon, countNote };
          }
          if ((d.abs || 0) > 0) return { mode: 'unloc', tag: `Del (${disPct}%)`, canon };
        }
        return { mode: 'solid', tag: '', canon };
      }
    }
    if (!rt && !byFt[gKey] && K108_WIN[gKey]) {
      const cf = covFrac(K108_WIN[gKey][0], K108_WIN[gKey][1]);
      if (cf !== null) {
        if (cf < 0.2) return { mode: 'abs', tag: '', canon: CANON_LEN[gKey] || 600 };
        return { mode: 'unscored', tag: `${Math.round(cf * 100)}% seq`, canon: CANON_LEN[gKey] || 600 };
      }
    }
    if (isFrag && pVal === 0) return { mode: 'abs', tag: '', canon: CANON_LEN[gKey] || 600 };
    return { mode: 'solid', tag: '', canon: CANON_LEN[gKey] || 600 };
  };

  // Collect top-of-box labels across all domains so multi-lesion annotations never overlap
  const pendingLabels = [];
  const queueLabel = (bx, text, isStop = false, dy = 0) => {
    const estW = Math.max(20, String(text || '').length * 4.15 + 4);
    pendingLabels.push({ bx, text, estW, isStop, dy });
  };
  const renderPendingLabels = () => {
    const sorted = [...pendingLabels].sort((a, b) => a.bx - b.bx);
    const laneRight = [-999, -999, -999];
    const laneY = [14.0, 3.5, -7.0];
    let out = '';
    sorted.forEach(it => {
      const lx = Math.max(it.estW / 2 + 2, Math.min(538 - it.estW / 2, it.bx));
      const left = lx - it.estW / 2;
      let lane = 0;
      if (left < laneRight[0] + 4) {
        lane = (left >= laneRight[1] + 4) ? 1 : 2;
      }
      laneRight[lane] = lx + it.estW / 2;
      const ly = laneY[lane];
      const targetY = 20.5 + (it.dy || 0);
      if (lane > 0 || (it.dy || 0) > 0) {
        out += `<line x1="${it.bx.toFixed(1)}" y1="${(ly + 2.2).toFixed(1)}" x2="${it.bx.toFixed(1)}" y2="${targetY.toFixed(1)}" stroke="#a61c1c" stroke-width="0.7" stroke-dasharray="1.5,1.5" opacity="0.65"/>`;
      }
      out += `<text x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" font-size="7.3" font-weight="700" fill="#a61c1c" stroke="#ffffff" stroke-width="2.4" stroke-linejoin="round" paint-order="stroke">${esc(it.text)}</text>`;
    });
    return out;
  };

  const isT1 = pt === 'Type 1';
  const hasCovGlobal = Array.isArray(x.cov) && x.cov.length > 0;
  const refDelCohortIntact = [];
  const winFor = gKey => {
    if (gKey === 'env' && isT1) return [6792, 8550];
    if (gKey === 'pol' && isT1) return [3915, 6500];
    return K108_WIN[gKey] || null;
  };
  const drawBox = (gKey, x0, w, pVal, lbl, dy = 0, edgeOutline = false) => {
    const gw = winFor(gKey);
    const refCov = (hasCovGlobal && !isEmptyRef && gw) ? covFrac(gw[0], gw[1]) : null;
    const isRefDelCohortIntact = refCov !== null && refCov < 0.35 && pVal > 0;
    if (isRefDelCohortIntact) refDelCohortIntact.push(`${lbl} (${pVal}%)`);
    const refDelOverlay = isRefDelCohortIntact
      ? `<g data-tip="${esc(`${lbl}: GRCh38 lacks this interval (${Math.round(refCov * 100)}% retained vs K108a), while ${pVal}% of scored cohort haplotypes retain an intact ORF (${n} haps)`)}"><title>${esc(`${lbl}: deleted in GRCh38 (${Math.round(refCov * 100)}% retained), intact in ${pVal}% of scored cohort haplotypes`)}</title><rect x="${x0}" y="25" width="${w}" height="25" rx="1" fill="none" stroke="#b91c1c" stroke-width="1.15" stroke-dasharray="3,2"/><rect x="${(x0 + 0.5).toFixed(1)}" y="46.2" width="${Math.max(1, w - 1).toFixed(1)}" height="3.3" fill="#fff5f5" stroke="#b91c1c" stroke-width="0.6" stroke-dasharray="2,1.5"/></g>`
      : '';
    const wrap = inner => dy || edgeOutline || isRefDelCohortIntact
      ? `<g${dy ? ` transform="translate(0,${dy})"` : ''}>${inner}${edgeOutline && !isRefDelCohortIntact ? `<rect x="${x0}" y="25" width="${w}" height="25" rx="1" fill="none" stroke="#ffffff" stroke-width="0.9" pointer-events="none"/>` : ''}${refDelOverlay}</g>`
      : inner;
    const cx = x0 + w / 2;
    const st = domainState(gKey, pVal);
    if (st.mode === 'abs') {
      const absLbl = st.pct != null && st.pct < 100 ? `${lbl} del (${st.pct}%)` : `${lbl} deleted`;
      const absTip = `${lbl}: ${st.tag || 'Deleted'}${st.tot ? ` (${st.n}/${st.tot} haps)` : ''}${st.otherNote ? `||0% intact · other ${st.rest}/${st.tot}: ${st.otherNote}` : (st.tot ? '||0% intact' : '')}`;
      if (st.otherNote && st.pct < 100) queueLabel(cx, `0% intact · ${st.otherNote}`, false, dy);
      return wrap(`<g data-tip="${esc(absTip)}"><title>${esc(absTip.replace(/\|\|/g, ' · '))}</title><rect x="${x0}" y="25" width="${w}" height="25" rx="1" fill="#fff5f5" stroke="#b91c1c" stroke-dasharray="3,2"/><text x="${cx}" y="41" text-anchor="middle" font-size="8.4" fill="#991b1b">${esc(absLbl)}</text></g>`);
    }
    if (st.mode === 'unscored') {
      const unscTxt = w < 68 ? `${lbl} ${String(st.tag).replace(/\s*seq$/i, '')}` : `${lbl} (${st.tag})`;
      return wrap(`<g data-tip="${esc(lbl)}||${esc(st.tag)} present vs. K108a||ORF-level reading-frame intactness is not yet scored for this non-reference allele"><rect x="${x0}" y="25" width="${w}" height="25" rx="1" fill="#dce8f5" stroke="#5b8cc2"/><text x="${cx}" y="41" text-anchor="middle" font-size="8.2" font-weight="600" fill="#1e3a5f">${esc(unscTxt)}</text></g>`);
    }

    // Exact proportional deletion gaps inside the box (e.g. 1q43 Env, Xq28a Gag/Pol)
    if ((st.mode === 'del' || st.mode === 'del_part') && Array.isArray(st.dels) && st.dels.length) {
      const canon = st.canon || 600;
      const merged = [];
      [...st.dels].sort((a, b) => a[0] - b[0]).forEach(([a, b]) => {
        const sCl = Math.max(0, Math.min(canon, a - 1));
        const eCl = Math.max(sCl, Math.min(canon, b));
        if (merged.length && sCl <= merged[merged.length - 1][1] + 8) {
          merged[merged.length - 1][1] = Math.max(merged[merged.length - 1][1], eCl);
        } else {
          merged.push([sCl, eCl]);
        }
      });
      // Retained complement segments
      const retained = [];
      let cur = 0;
      merged.forEach(([a, b]) => {
        if (a > cur + 4) retained.push([cur, a]);
        cur = Math.max(cur, b);
      });
      if (canon - cur > 4) retained.push([cur, canon]);

      let svg = '';
      // Draw hollow broken gap(s) across the exact deleted AA spans
      let biggestGap = merged[0];
      merged.forEach(g => { if ((g[1] - g[0]) > (biggestGap[1] - biggestGap[0])) biggestGap = g; });
      merged.forEach(([a, b]) => {
        const gx1 = x0 + (a / canon) * w;
        const gw = Math.max(5, ((b - a) / canon) * w);
        svg += `<rect x="${gx1.toFixed(1)}" y="25" width="${gw.toFixed(1)}" height="25" fill="#fff8f8" stroke="#a61c1c" stroke-width="0.9" stroke-dasharray="2.5,2"/>`;
        svg += `<line x1="${gx1.toFixed(1)}" y1="37.5" x2="${(gx1 + gw).toFixed(1)}" y2="37.5" stroke="#a61c1c" stroke-width="0.9" stroke-dasharray="2,2" opacity="0.7"/>`;
      });
      // Draw solid retained segments
      const retCol = st.mode === 'del' ? '#d4d8dd' : fillOf(pVal);
      retained.forEach(([a, b]) => {
        const rx1 = x0 + (a / canon) * w;
        const rw = Math.max(3, ((b - a) / canon) * w);
        svg += `<rect x="${rx1.toFixed(1)}" y="25" width="${rw.toFixed(1)}" height="25" rx="0.5" fill="${retCol}" stroke="#767676" stroke-width="0.6"/>`;
      });
      const gapMidX = Math.max(x0 + 22, Math.min(x0 + w - 22, x0 + (((biggestGap[0] + biggestGap[1]) / 2) / canon) * w));
      const pctBit = st.pct != null ? ` (${st.pct}%)` : '';
      const delDesc = merged.length === 1 ? `del ${merged[0][0] + 1}–${merged[0][1]}aa${pctBit}` : st.tag;
      const topDelTxt = (st.mode === 'del' && st.otherNote && st.pct < 100) ? `${delDesc} · ${st.otherNote}` : delDesc;
      queueLabel(gapMidX, topDelTxt, false, dy);
      svg += `<text x="${cx}" y="41" text-anchor="middle" font-size="8.3" font-weight="700" fill="#1a1a1a" stroke="#ffffff" stroke-width="2.4" paint-order="stroke">${esc(lbl)} ${st.mode === 'del' ? '0%' : pVal + '%'}</text>`;
      const delTip = `${lbl}: ${st.tag} (breaks at AA ${merged.map(([a, b]) => `${a + 1}-${b}`).join(', ')} of ${canon} aa)${st.mode === 'del' ? (st.otherNote ? `||0% intact · other ${st.rest}/${st.tot}: ${st.otherNote}` : '||0% intact') : ''}`;
      return wrap(`<g data-tip="${esc(delTip)}"><title>${esc(delTip.replace(/\|\|/g, ' · '))}</title>${svg}</g>`);
    }

    if (st.mode === 'del') {
      const topDelTxt = (st.otherNote && st.pct < 100) ? `${st.tag} · ${st.otherNote}` : st.tag;
      queueLabel(cx, topDelTxt, false, dy);
      const delTip = `${lbl}: ${st.tag}${st.tot ? ` (${st.n}/${st.tot} haps)` : ''}${st.otherNote ? `||0% intact · other ${st.rest}/${st.tot}: ${st.otherNote}` : '||0% intact'}`;
      return wrap(`<g data-tip="${esc(delTip)}"><title>${esc(delTip.replace(/\|\|/g, ' · '))}</title><rect x="${x0}" y="25" width="${w}" height="25" rx="1" fill="#fff7f7" stroke="#a61c1c" stroke-dasharray="3,2"/><text x="${cx}" y="41" text-anchor="middle" font-size="8.4" font-weight="600" fill="#8b1a1a">${esc(lbl)} 0%</text></g>`);
    }

    // Exact localized frameshift or stop break(s) right through the box at proportional AA coordinate(s)
    if (st.mode === 'break') {
      const allBreaks = Array.isArray(st.breaks) && st.breaks.length
        ? st.breaks
        : (st.breakAa != null ? [{ kind: st.kind || 'fs', aa: st.breakAa, n: 1, pct: 0, shortLbl: st.shortLbl || st.tag, tag: st.tag }] : []);
      const locBreaks = allBreaks.filter(b => b.aa != null);
      if (locBreaks.length) {
        const primary = locBreaks[0];
        const xOfAa = aa => x0 + Math.max(0.05, Math.min(0.95, aa / (st.canon || 600))) * w;
        const pBx = xOfAa(primary.aa);
        const leftW = Math.max(1, pBx - x0);
        const rightX = pBx;
        const rightW = Math.max(1, (x0 + w) - rightX);
        const isFixedBroken = pVal === 0;
        const colL = isFixedBroken ? '#cbd5e1' : fillOf(pVal);
        const colR = isFixedBroken ? '#e2e8f0' : (pVal < 50 ? mutedFillOf(pVal) : colL);
        const rightRect = isFixedBroken
          ? `<rect x="${rightX.toFixed(1)}" y="25" width="${rightW.toFixed(1)}" height="25" rx="1" fill="${colR}" stroke="#94a3b8" stroke-width="0.7"/>`
          : `<rect x="${rightX.toFixed(1)}" y="25" width="${rightW.toFixed(1)}" height="25" rx="1" fill="${colR}"/>`;
        const leftStroke = isFixedBroken ? ' stroke="#64748b" stroke-width="0.7"' : '';
        let markersSvg = '';
        locBreaks.forEach((b, idx) => {
          const bx = xOfAa(b.aa);
          const sw = idx === 0 ? 1.8 : 1.4;
          markersSvg += `<line x1="${bx.toFixed(1)}" y1="21" x2="${bx.toFixed(1)}" y2="53" stroke="#a61c1c" stroke-width="${sw}"/>`;
          if (b.kind === 'stop') {
            markersSvg += `<polygon points="${bx.toFixed(1)},19.5 ${(bx + 2.5).toFixed(1)},22.2 ${bx.toFixed(1)},24.9 ${(bx - 2.5).toFixed(1)},22.2" fill="#a61c1c"/>`;
          } else if (b.kind === 'ins') {
            markersSvg += `<polygon points="${(bx - 2.8).toFixed(1)},19.8 ${(bx + 2.8).toFixed(1)},19.8 ${bx.toFixed(1)},24.8" fill="#a61c1c"/>`;
          } else if (b.kind === 'fs') {
            markersSvg += `<path d="M ${(bx - 2.2).toFixed(1)} 21.5 L ${bx.toFixed(1)} 21.5 L ${bx.toFixed(1)} 23.8 L ${(bx + 2.2).toFixed(1)} 23.8" fill="none" stroke="#a61c1c" stroke-width="1.3"/>`;
          }
          queueLabel(bx, b.tag, b.kind === 'stop', dy);
        });
        const unlocBreaks = allBreaks.filter(b => b.aa == null);
        unlocBreaks.forEach(b => queueLabel(cx, b.tag, b.kind === 'stop', dy));
        const tipParts = [
          `${lbl}: ${allBreaks.map(b => b.tag).join(' · ')}`,
          ...locBreaks.map(b => `${b.shortLbl}${b.detail || ''}: AA ${b.aa} of ${st.canon} aa (${b.n} haps)`),
          'Point site marker (no multi-bp deletion gap; only hatched blocks indicate deleted DNA)',
          st.countNote ? `Total disrupted: ${st.countNote}` : '',
          isFixedBroken ? 'Dashed region downstream of primary fixed break is not translated' : '',
        ].filter(Boolean);
        const isSplit = isFixedBroken || colL !== colR;
        const txtHalo = isSplit
          ? ' stroke="#ffffff" stroke-width="2.8" stroke-linejoin="round" paint-order="stroke"'
          : ` stroke="${colL}" stroke-width="2.8" stroke-linejoin="round" paint-order="stroke"`;
        return wrap(`<g data-tip="${esc(tipParts.join('||'))}"><title>${esc(tipParts.join(' · '))}</title>
          <rect x="${x0}" y="25" width="${leftW.toFixed(1)}" height="25" rx="1" fill="${colL}"${leftStroke}/>
          ${rightRect}
          ${markersSvg}
          <text x="${cx}" y="41" text-anchor="middle" font-size="${w > 122 ? '8.9' : '9'}" font-weight="${isSplit ? '700' : '600'}" fill="${isSplit ? '#0f172a' : txtOf(pVal)}"${txtHalo}>${esc(lbl)} ${pVal}%</text>
        </g>`);
      }
    }

    // Unlocalized stop/disruption (no exact AA index in table): show clean status text above box, NO misleading center notch
    if (st.tag) queueLabel(cx, st.tag, st.kind === 'stop', dy);
    const unlocTip = st.countNote ? ` data-tip="${esc(`${lbl}: ${st.tag}||${st.countNote}`)}"` : '';
    return wrap(`<g${unlocTip}><rect x="${x0}" y="25" width="${w}" height="25" rx="1" fill="${fillOf(pVal)}"/><text x="${cx}" y="41" text-anchor="middle" font-size="${w > 122 ? '8.9' : '9'}" font-weight="600" fill="${txtOf(pVal)}">${esc(lbl)} ${pVal}%</text></g>`);
  };

  const envLbl = isT1 ? 'T1 Env (theor.)' : 'Env';
  const accKey = isT1 ? 'np9' : 'rec';
  const accSt = domainState(accKey, pAcc);
  const accName = isT1 ? 'Np9' : 'Rec';
  const ltr5Cov = covFrac(0, 968);
  const ltr3Cov = covFrac(8505, 9472);
  const ltr5Del = (ltr5Cov !== null && ltr5Cov < 0.35) || (isFrag && bp > 0 && bp < 3500 && domainState('gag', pGag).mode === 'abs');
  const ltr3Del = (ltr3Cov !== null && ltr3Cov < 0.35);
  const accLbl = accSt.mode === 'abs'
    ? `${accName} deleted`
    : (accSt.mode === 'unscored'
      ? `${accName} (${accSt.tag})`
      : (pAcc === 0 && accSt.mode === 'break' && (accSt.tag || accSt.shortLbl)
        ? `${accName} 0% · ${accSt.tag || accSt.shortLbl}`
        : (pAcc === 0 && accSt.mode === 'del' && accSt.tag
          ? `${accName} 0% · ${accSt.tag}`
          : `${accName} ${pAcc}% (spliced)`)));
  const accCol = (pAcc > 0 || accSt.mode === 'unscored') ? '#0b57a4' : '#767676';
  const isUnlocBucket = Boolean(x.unlocalized || x.et === 'array_bucket' || x.cnv?.scope === 'unlocalized_record_bucket');
  const isCopyScopeRt = Boolean(!x.routes && x.routes_all_prv && rt === x.routes_all_prv);
  const headKind = isUnlocBucket
    ? `${pt || 'HML-2'} unlocalized bucket${(x.cnv?.max_cp || 0) >= 2 ? ` (up to ${x.cnv.max_cp}x/hap)` : ''}`
    : (isArray
      ? `${pt || 'HML-2'} tandem array (up to ${x.cnv?.max_cp || '2+'}x/hap)`
      : (isEmptyRef ? `Non-ref ${pt || 'HML-2'} insertion${bp ? ' (+' + bp.toLocaleString() + ' bp)' : ''}` : (isFrag ? `${pt || 'HML-2'} proviral fragment${bp ? ' (' + bp.toLocaleString() + ' bp)' : ''}` : `${pt || 'HML-2'} provirus architecture`)));
  const subN = rt
    ? (isUnlocBucket || isCopyScopeRt
      ? `${n} proviral ${n === 1 ? 'copy' : 'copies'}`
      : `${n} ${isFrag ? 'fragment' : 'provirus'} haplotype${n === 1 ? '' : 's'}`)
    : (isUnlocBucket
      ? `${x.cnv?.grp_obs ?? x.np ?? 0} observed haplotypes`
      : (x.nh
        ? `${x.np}/${x.nh} HPRC haplotype${x.nh === 1 ? '' : 's'}${linkedOrfs?.length ? ' · Pfam ORFs' : ''}`
        : (x.s > 0 ? 'GRCh38 HML-2 locus' : (x.chm13 ? 'T2T-CHM13 / HPRC locus' : 'HML-2 locus'))));

  // Unified K108a (9,472 bp) coordinate projection so retained DNA, deletions (>=60 bp), and overlapping ORF frames share one single track.
  const KLEN = 9472;
  const xK = p => 2 + (Math.max(0, Math.min(KLEN, p)) / KLEN) * 536;
  const hasCov = Array.isArray(x.cov) && x.cov.length > 0;
  let kBackboneSvg = '';
  if (hasCov) {
    const intX0 = xK(968), intX1 = xK(8505);
    kBackboneSvg += `<rect x="${intX0.toFixed(1)}" y="31" width="${(intX1 - intX0).toFixed(1)}" height="13" rx="0.8" fill="#fff5f5" stroke="#fca5a5" stroke-width="0.7" stroke-dasharray="2.5,1.5"/>`;
    x.cov.forEach(([a, b]) => {
      const sa = Math.max(a, 968), sb = Math.min(b, 8505);
      if (sb <= sa) return;
      const sx = xK(sa), sw = Math.max(1.5, xK(sb) - sx);
      const tip = `Internal DNA retained||K108a: ${sa.toLocaleString()}–${sb.toLocaleString()} bp (${(sb - sa).toLocaleString()} bp)`;
      kBackboneSvg += `<g data-tip="${esc(tip)}"><title>${esc(tip.replace(/\|\|/g, ' · '))}</title><rect x="${sx.toFixed(1)}" y="31" width="${sw.toFixed(1)}" height="13" rx="0.6" fill="#cbd5e1" stroke="#64748b" stroke-width="0.6"/></g>`;
    });
    (Array.isArray(x.dels) ? x.dels : []).forEach(([da, db, lbl]) => {
      const sa = Math.max(da, 968), sb = Math.min(db, 8505);
      if (sb <= sa) return;
      const dx = xK(sa), dw = Math.max(2.5, xK(sb) - dx);
      const tip = `${lbl || 'Deletion'}||Missing / deleted: −${(db - da).toLocaleString()} bp||K108a: ${da.toLocaleString()}–${db.toLocaleString()} bp`;
      kBackboneSvg += `<g data-tip="${esc(tip)}"><title>${esc(tip.replace(/\|\|/g, ' · '))}</title><rect x="${dx.toFixed(1)}" y="31" width="${dw.toFixed(1)}" height="13" rx="0.6" fill="#fff5f5" stroke="#b91c1c" stroke-width="0.85" stroke-dasharray="2.5,1.5"/>${dw >= 7 ? `<line x1="${(dx + 1.5).toFixed(1)}" y1="42.5" x2="${(dx + dw - 1.5).toFixed(1)}" y2="32.5" stroke="#b91c1c" stroke-width="0.75" opacity="0.6"/>` : ''}</g>`;
    });
  } else {
    kBackboneSvg = `<rect x="${xK(968).toFixed(1)}" y="34" width="${(xK(8505) - xK(968)).toFixed(1)}" height="7" fill="#e2e8f0"/>`;
  }

  const drawHml2Ltr = (l0, l1, isDel, label, delLabel, clickAttr) => {
    const lx = xK(l0), lw = xK(l1) - lx, lcx = lx + lw / 2;
    const baseTip = canZoomLtr && !isDel ? `Click to zoom into ${label} TFBS & ENCODE cCREs` : (isDel ? `${label} deleted / truncated` : label);
    if (hasCov && !isDel) {
      const segs = [];
      let ret = 0;
      x.cov.forEach(([a, b]) => {
        const sa = Math.max(a, l0), sb = Math.min(b, l1);
        if (sb > sa) { segs.push([sa, sb]); ret += (sb - sa); }
      });
      const lenL = l1 - l0;
      const isPart = ret > 0 && ret < lenL - 25;
      const tip = `${label}||K108a: ${ret}/${lenL} bp retained (${Math.round((ret / lenL) * 100)}%)${isPart ? ' · truncated' : ' · full-length'}${canZoomLtr ? '||Click to zoom into LTR TFBS & ENCODE cCREs' : ''}`;
      const segSvg = segs.map(([sa, sb]) => `<rect x="${xK(sa).toFixed(1)}" y="25" width="${Math.max(2, xK(sb) - xK(sa)).toFixed(1)}" height="25" rx="0.8" fill="#334155"/>`).join('');
      return `<g ${clickAttr} data-tip="${esc(tip)}"><title>${esc(tip.replace(/\|\|/g, ' · '))}</title><rect x="${lx.toFixed(1)}" y="25" width="${lw.toFixed(1)}" height="25" rx="1" fill="${isPart ? '#fff5f5' : '#334155'}" stroke="${isPart ? '#b91c1c' : '#1e293b'}" stroke-width="0.85"${isPart ? ' stroke-dasharray="2.5,1.5"' : ''}/>${segSvg}<text x="${lcx.toFixed(1)}" y="41" text-anchor="middle" font-size="8.6" font-weight="700" fill="#ffffff" stroke="#0f172a" stroke-width="1.6" paint-order="stroke">${esc(label)}</text></g>`;
    }
    return `<g ${clickAttr} data-tip="${esc(baseTip)}"><title>${esc(baseTip)}</title><rect x="${lx.toFixed(1)}" y="25" width="${lw.toFixed(1)}" height="25" rx="1" fill="${isDel ? '#fff5f5' : '#334155'}" stroke="${isDel ? '#b91c1c' : '#1e293b'}" stroke-width="0.85"${isDel ? ' stroke-dasharray="3,2"' : ''}/><text x="${lcx.toFixed(1)}" y="41" text-anchor="middle" font-size="8.6" font-weight="700" fill="${isDel ? '#991b1b' : '#ffffff'}">${esc(isDel ? delLabel : label)}</text></g>`;
  };

  // Type 1 Δ292 at K108a 6500..6792 (flush hatched box at Pol–Env junction; no artificial gap at −1 frameshifts).
  const gagX = xK(1112), gagW = xK(3112) - gagX;
  const proX = xK(2938), proW = xK(3918) - proX;
  const polX = xK(3915), polW = xK(isT1 ? 6500 : 6749) - polX;
  const d292X = xK(6500), d292W = xK(6792) - d292X;
  const envX = xK(isT1 ? 6792 : 6451), envW = xK(8550) - envX;
  const d292Svg = isT1
    ? `<g data-tip="Type 1 Δ292 deletion (K108a 6,500–6,792 bp, −292 bp)||Deletes canonical Env ATG/signal peptide and Rec exon 1"><title>Type 1 Δ292 deletion at Pol–Env junction (deletes canonical Env ATG/signal peptide and Rec exon 1)</title>
        <rect x="${d292X.toFixed(1)}" y="25" width="${d292W.toFixed(1)}" height="25" fill="#fff8f8" stroke="#a61c1c" stroke-width="1" stroke-dasharray="2.5,1.5"/>
        <line x1="${(d292X + 2).toFixed(1)}" y1="48" x2="${(d292X + d292W - 2).toFixed(1)}" y2="27" stroke="#a61c1c" stroke-width="1.1"/>
        <text x="${(d292X + d292W / 2).toFixed(1)}" y="68" text-anchor="middle" font-size="8.0" font-weight="600" fill="#a61c1c">Δ292</text>
      </g>`
    : '';

  const ltr5Click = (canZoomLtr && !ltr5Del) ? 'style="cursor:pointer" onclick="zoomLtrTfbs(\'5p\')"' : '';
  const ltr3Click = (canZoomLtr && !ltr3Del) ? 'style="cursor:pointer" onclick="zoomLtrTfbs(\'3p\')"' : '';
  const ltr5Svg = drawHml2Ltr(0, 968, ltr5Del, "5' LTR", "5' del", ltr5Click);
  const ltr3Svg = drawHml2Ltr(8505, 9472, ltr3Del, "3' LTR", "3' del", ltr3Click);
  const ltrBtns = (canZoomLtr && (!ltr5Del || !ltr3Del))
    ? `<div class="link-bar" style="margin-top:6px;"><span class="note-line">Zoom into LTR TFBS &amp; ENCODE cCREs:</span>${!ltr5Del ? '<button type="button" class="act-link" onclick="zoomLtrTfbs(\'5p\')">5\' LTR</button>' : ''}${(!ltr5Del && !ltr3Del) ? '<span class="sep-dot">&middot;</span>' : ''}${!ltr3Del ? '<button type="button" class="act-link" onclick="zoomLtrTfbs(\'3p\')">3\' LTR</button>' : ''}</div><div id="ltr-zoom-host" style="display:none;"></div>`
    : '';
  const minimapStrip = renderHml2MinimapStrip(x);
  const hp2InsNote = (isEmptyRef && x.hp2_an > 0)
    ? `<div class="note-line" style="font-size:11px;margin-top:4px;">HPRC Rel. 2 graph VCF support at insertion site: <strong>${x.hp2_ac}/${x.hp2_an}</strong> phased haplotypes (${((x.hp2_ac / x.hp2_an) * 100).toFixed(1)}%)${x.ins_bp ? ` · modal +${x.ins_bp.toLocaleString()} bp` : ''}.</div>`
    : '';

  const gagBox = drawBox('gag', gagX, gagW, pGag, 'Gag', -4, false);
  const proBox = drawBox('pro', proX, proW, pPro, 'Pro', 0, true);
  const polBox = drawBox('pol', polX, polW, pPol, 'Gag-Pro-Pol', 4, true);
  const envBox = drawBox('env', envX, envW, pEnv, isT1 ? 'T1 Env' : envLbl, 0, !isT1);
  const topLabelsSvg = renderPendingLabels();
  const fsTipH = '−1 nt ribosomal frameshift (no DNA/RNA gap)||Overlapping reading frames (K108a: gag–pro 175 bp overlap, pro–pol 4 bp overlap). The ribosome shifts −1 nt on a slippery site without any intergenic spacer or deletion.';
  const fs1X = xK(3025), fs2X = xK(3915);
  const scaleTicksSvg = hasCov
    ? `<g transform="translate(0,95)">${[[0, '0'], [2500, '2.5 kb'], [5000, '5.0 kb'], [7500, '7.5 kb'], [9472, '9.47 kb']].map(([p, lbl], i) => {
        const tx = xK(p);
        const anc = i === 0 ? 'start' : (i === 4 ? 'end' : 'middle');
        return `<line x1="${tx.toFixed(1)}" y1="0" x2="${tx.toFixed(1)}" y2="3" stroke="#94a3b8" stroke-width="0.8"/><text x="${tx.toFixed(1)}" y="10.5" text-anchor="${anc}" font-size="6.8" font-family="Menlo,Consolas,monospace" fill="#64748b">${lbl}</text>`;
      }).join('')}</g>`
    : '';
  const legY = hasCov ? 116 : 100;
  const svgH = hasCov ? 158 : 142;

  const isSoloInRef = !isFrag && (x.et === 'solo_ltr' || x.et === 'HML2_SOLO_LTR') && (x.prv > 0 || (x.routes?.n || 0) > 0 || (x.cnv?.prv || 0) > 0);
  const isNoGrch38 = !(x.s > 0);
  const refSeqLbl = isEmptyRef
    ? 'modal HPRC allele'
    : (isSoloInRef
      ? 'HPRC provirus'
      : (isNoGrch38
        ? ((x.chm13 || x.chm13_only) ? 'T2T-CHM13 / HPRC' : (isUnlocBucket ? 'K108a template' : 'HPRC assembly'))
        : 'GRCh38'));
  const refSeqWithUnit = (isUnlocBucket && isNoGrch38) ? refSeqLbl : `${refSeqLbl} DNA`;
  const refSeqLegLbl = isSoloInRef ? 'HPRC provirus (solo-LTR in GRCh38) DNA' : refSeqWithUnit;
  const svgHeadLine = `${headKind} · boxes: ${rt ? 'cohort ORF intact %' : 'ORF call'} (${subN}) · backbone/LTRs: ${refSeqWithUnit}`;
  const svgHeadFs = svgHeadLine.length > 106 ? '7.9' : (svgHeadLine.length > 96 ? '8.2' : '8.6');
  const refDelNote = refDelCohortIntact.length
    ? `<div class="note-line" style="font-size:11px;margin-top:4px;padding:4px 7px;background:#fffbeb;border-left:2.5px solid #b45309;color:#78350f;"><strong>Two sources differ here:</strong> The GRCh38 reference copy lacks the ${esc(refDelCohortIntact.join(', ').replace(/\s*\(\d+%\)/g, ''))} interval (red-dashed outline &amp; strip on ${refDelCohortIntact.length === 1 ? 'that box' : 'those boxes'}), whereas the ${esc(subN)} scored in the HPRC cohort retain ${esc(refDelCohortIntact.join(', '))}. Both observations describe different haplotypes.</div>`
    : '';
  return `<div class="sheet-sec"><h4>${isEmptyRef ? 'Non-reference HML-2 insertion architecture &amp; deletions' : (isFrag ? 'HML-2 proviral fragment architecture &amp; deletions' : 'HML-2 provirus architecture &amp; coding routes')}</h4>
    <div class="svg-flat">
    <svg viewBox="0 -4 540 ${svgH + 4}" width="100%" style="display:block;">
      <text x="2" y="10" font-size="${svgHeadFs}" font-weight="600" fill="#4d4d4d">${esc(svgHeadLine)}</text>
      <g transform="translate(0,26)">
      ${kBackboneSvg}
      ${ltr5Svg}
      ${gagBox}
      ${proBox}
      ${polBox}
      ${d292Svg}
      ${envBox}
      ${topLabelsSvg}
      ${ltr3Svg}
      ${isT1 && pGppe > 0 ? `<text x="265" y="88" text-anchor="middle" font-size="8.5" fill="#4d4d4d">Gag-Pro-Pol-Env route: ${pGppe}%</text>` : ''}
      ${pt ? `<path d="M ${xK(6700).toFixed(1)} 56 Q 434 78 ${xK(8505).toFixed(1)} 56" fill="none" stroke="${accCol}" stroke-width="1.2" stroke-dasharray="3,2"/><text x="434" y="88" text-anchor="middle" font-size="9" font-weight="600" fill="${accCol}">${esc(accLbl)}</text>` : ''}
      <g data-tip="${esc(fsTipH)}"><title>${esc(fsTipH)}</title><line x1="${fs1X.toFixed(1)}" y1="51" x2="${fs1X.toFixed(1)}" y2="59" stroke="#64748b" stroke-width="0.9"/><text x="${fs1X.toFixed(1)}" y="68" text-anchor="middle" font-size="8.0" fill="#475569">−1 fs</text></g>
      <g data-tip="${esc(fsTipH)}"><title>${esc(fsTipH)}</title><line x1="${fs2X.toFixed(1)}" y1="55" x2="${fs2X.toFixed(1)}" y2="59" stroke="#64748b" stroke-width="0.9"/><text x="${fs2X.toFixed(1)}" y="68" text-anchor="middle" font-size="8.0" fill="#475569">−1 fs</text></g>
      ${scaleTicksSvg}
      <text x="270" y="${legY}" text-anchor="middle" font-size="6.9" fill="#64748b">K108a scale · boxes = HPRC cohort ORF intact % · staggered = overlapping reading frames (no physical DNA/RNA gap)</text>
      <text x="270" y="${legY + 9.5}" text-anchor="middle" font-size="6.8" fill="#64748b">backbone &amp; LTRs = ${esc(refSeqLegLbl)} (dark = LTR · slate = retained · red-dashed = deleted vs. K108a)</text>
      </g>
    </svg>${refDelNote}${minimapStrip}${hp2InsNote}${(() => {
      const cp = (typeof DB !== 'undefined' && DB?.consProfiles?.loci?.[x.id]) || null;
      if (!cp?.tsd || cp.tsd.length < 4) return '';
      const [s5, s3, ln, mm] = cp.tsd;
      const txt = (!mm || s5 === s3) ? `${s5} (${ln} bp exact)` : `${s5} / ${s3} (${ln} bp, ${mm} mm)`;
      return `<div class="note-line" style="font-size:11px;margin-top:4px;"><strong>Flanking TSD (GRCh38):</strong> <span class="mono">${esc(txt)}</span></div>`;
    })()}${ltrBtns}</div></div>`;
}

function renderHml2NonProvSchematicSvg(r) {
  const x = r.raw;
  const bp = (x.s > 0 && x.e > x.s) ? (x.e - x.s) : 0;
  const isEmpty = x.et === 'empty_site';
  const pct = isSoloOnlyUnlocBucket(x)
    ? `${x.cnv.grp_obs || x.cnv.sltr} observed unlocalized haplotypes (solo-LTR only)`
    : (x.nh > 0 ? `${((exactFreq(x.np, x.nh, x.pf) ?? 0) * 100).toFixed(1)}% (${x.np}/${x.nh} haps)` : 'Present in GRCh38');
  const subM = `${x.sub || ''} ${x.id || ''} ${x.src || ''}`.match(/(?:^|[^a-z0-9])(LTR5_Hs|LTR5A|LTR5B|LTR5)(?=$|[^a-z0-9])/i)
    || `${x.id || ''}_${x.src || ''}`.match(/(?:^|_)(LTR5_Hs|LTR5A|LTR5B|LTR5)(?=_|$)/i);
  const ltrSub = subM ? (subM[1].toUpperCase() === 'LTR5_HS' ? 'LTR5_Hs' : subM[1].toUpperCase()) : 'LTR5';
  if (isEmpty) {
    const isNonRefSoloSvg = (x.sltr > 0 || x.r754?.sltr > 0 || Boolean(x.sl)) && !(x.prv > 0) && !(x.r754?.prv > 0) && !(x.r754?.mc > 0);
    const bpTag = x.ins_bp > 0 ? `+${x.ins_bp.toLocaleString()} bp · ` : '';
    const insLbl = isNonRefSoloSvg ? `Inserted ${ltrSub} solo-LTR (${bpTag}${pct})` : `Inserted HML-2 (${ltrSub}) allele (${bpTag}${pct})`;
    const hp2Bit = x.hp2_an > 0 ? `<div class="note-line" style="font-size:11px;margin-top:4px;">HPRC Rel. 2 graph VCF: <strong>${x.hp2_ac}/${x.hp2_an}</strong> phased haplotypes (${((x.hp2_ac / x.hp2_an) * 100).toFixed(1)}%)${x.ins_bp ? ` · modal +${x.ins_bp.toLocaleString()} bp` : ''}.</div>` : '';
    return `<div class="sheet-sec"><h4>Polymorphic non-reference HML-2 (${esc(ltrSub)}) insertion architecture</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 82" width="100%" style="display:block;">
        <text x="2" y="12" font-size="9.8" font-weight="600" fill="#4d4d4d">GRCh38 pre-integration site vs. non-reference HML-2 (${esc(ltrSub)}) insertion allele</text>
        <text x="2" y="34" font-size="8.5" font-weight="600" fill="#525252">GRCh38:</text>
        <rect x="64" y="22" width="180" height="16" rx="1" fill="#e6e6e6"/><text x="154" y="33" text-anchor="middle" font-size="8.2" fill="#1a1a1a">5' flank</text>
        <rect x="246" y="22" width="46" height="16" rx="1" fill="#f3f3f3" stroke="#94a3b8" stroke-dasharray="2,2"/><text x="269" y="33" text-anchor="middle" font-size="8" fill="#525252">TSD</text>
        <rect x="294" y="22" width="244" height="16" rx="1" fill="#e6e6e6"/><text x="416" y="33" text-anchor="middle" font-size="8.2" fill="#1a1a1a">3' flank (empty site)</text>
        <text x="2" y="62" font-size="8.5" font-weight="600" fill="#0b57a4">HPRC alt:</text>
        <rect x="64" y="50" width="90" height="18" rx="1" fill="#e6e6e6"/><text x="109" y="62" text-anchor="middle" font-size="8.2" fill="#1a1a1a">5' flank</text>
        <rect x="157" y="50" width="286" height="18" rx="1" fill="#0b57a4"/><text x="300" y="62" text-anchor="middle" font-size="8.5" font-weight="600" fill="#ffffff">${esc(insLbl)}</text>
        <rect x="446" y="50" width="92" height="18" rx="1" fill="#e6e6e6"/><text x="492" y="62" text-anchor="middle" font-size="8.2" fill="#1a1a1a">3' flank</text>
      </svg>${isNonRefSoloSvg ? '' : renderHml2MinimapStrip(x)}${hp2Bit}</div></div>`;
  }
  const canZoomLtr = Boolean(x.c && x.c.startsWith('chr') && x.s > 0 && x.e > x.s);
  const consProf = getConsProfile(r);
  if (consProf && consProf.kind === 'solo_ltr' && Array.isArray(consProf.cov) && consProf.cov.length) {
    const clen = Math.max(1, consProf.clen || 968);
    const covBp = consProf.cov.reduce((a, [s0, e0]) => a + Math.max(0, e0 - s0 + 1), 0);
    if (covBp < 0.5 * clen) {
      return renderTeConsensusSchematicSvg(r, consProf, [], null, {
        heading: `HML-2 LTR fragment consensus alignment (${esc(consProf.sub || ltrSub)})`,
      });
    }
  }
  if (bp > 0 && bp < 250) {
    return `<div class="sheet-sec"><h4>HML-2 LTR fragment (${esc(ltrSub)})</h4>
      <div class="svg-flat"><svg viewBox="0 0 540 60" width="100%" style="display:block;">
        <text x="2" y="13" font-size="9.8" font-weight="600" fill="#4d4d4d">HML-2 ${esc(ltrSub)} LTR fragment · ${bp.toLocaleString()} bp · ${esc(pct)}</text>
        <rect x="2" y="23" width="54" height="20" rx="1" fill="#e6e6e6"/><text x="29" y="36" text-anchor="middle" font-size="8.2" fill="#1a1a1a">5' flank</text>
        <rect x="59" y="23" width="422" height="20" rx="1" fill="#334155"/><text x="270" y="36" text-anchor="middle" font-size="8.8" font-weight="600" fill="#ffffff">${esc(ltrSub)} partial LTR fragment (${bp.toLocaleString()} bp)</text>
        <rect x="484" y="23" width="54" height="20" rx="1" fill="#e6e6e6"/><text x="511" y="36" text-anchor="middle" font-size="8.2" fill="#1a1a1a">3' flank</text>
        <text x="270" y="54" text-anchor="middle" font-size="8.2" fill="#6b6b6b">Truncated HML-2 LTR fragment (&lt;250 bp vs. ~968 bp canonical solo-LTR)</text>
      </svg></div></div>`;
  }
  const cpSoloBp = (consProf && consProf.kind === 'solo_ltr' && consProf.ps > 0 && consProf.pe >= consProf.ps) ? (consProf.pe - consProf.ps + 1) : 0;
  const soloBpLbl = (cpSoloBp > 0 && bp > 0 && bp > cpSoloBp + 500)
    ? `${cpSoloBp.toLocaleString()} bp (${bp.toLocaleString()} bp scan window)`
    : ((cpSoloBp > 0 && bp > 0 && cpSoloBp > bp + 500)
      ? `${cpSoloBp.toLocaleString()} bp RepeatMasker span (${bp.toLocaleString()} bp catalog slice)`
      : (bp ? `${bp.toLocaleString()} bp` : '~968 bp'));
  return `<div class="sheet-sec"><h4>HML-2 Solo-LTR (${esc(ltrSub)}) regulatory architecture</h4>
    <div class="svg-flat"><svg viewBox="0 0 540 66" width="100%" style="display:block;">
      <text x="2" y="13" font-size="9.8" font-weight="600" fill="#4d4d4d">HML-2 ${esc(ltrSub)} Solo-LTR · ${soloBpLbl} · ${esc(pct)}</text>
      <rect x="2" y="23" width="54" height="22" rx="1" fill="#e6e6e6"/><text x="29" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">5' TSD</text>
      <g ${canZoomLtr ? 'style="cursor:pointer" onclick="zoomLtrTfbs(\'solo\')"' : ''}>
        <title>${canZoomLtr ? 'Click to zoom into LTR TFBS & ENCODE cCREs' : 'Solo-LTR'}</title>
        <rect x="59" y="23" width="212" height="22" rx="1" fill="#0b57a4"/><text x="165" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">U3 (Enhancer / Promoter${r.ntf ? ` · ${r.ntf} TF${r.ntf === 1 ? '' : 's'}` : ''})</text>
        <rect x="274" y="23" width="94" height="22" rx="1" fill="#2c4c76"/><text x="321" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">R (TSS / PolyA)</text>
        <rect x="371" y="23" width="110" height="22" rx="1" fill="#525252"/><text x="426" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">U5</text>
      </g>
      <rect x="484" y="23" width="54" height="22" rx="1" fill="#e6e6e6"/><text x="511" y="37" text-anchor="middle" font-size="8.5" fill="#1a1a1a">3' TSD</text>
      <text x="270" y="59" text-anchor="middle" font-size="8.5" fill="#6b6b6b">Recombined solo-LTR lacking internal gag-pro-pol-env · retains ${esc(ltrSub)} U3 regulatory motifs</text>
    </svg>
    ${canZoomLtr ? `<div class="link-bar" style="margin-top:6px;"><span class="note-line">Inspect regulatory motifs:</span><button type="button" class="act-link" onclick="zoomLtrTfbs('solo')">Zoom into LTR TFBS &amp; ENCODE cCREs</button></div><div id="ltr-zoom-host" style="display:none;"></div>` : ''}
    </div></div>`;
}

function renderRnaTeBarSvg(r) {
  const x = r.raw || {};
  const pct = x.te_pct || 0;
  const hasCoords = Boolean(r.chrom && r.chrom.startsWith('chr') && r.start > 0 && r.end > r.start);

  if (r.kind === 'mirna') {
    const bp = x.bp || (x.e && x.s ? x.e - x.s : 85);
    const st = x.st === '-' ? '3\' ← 5\'' : '5\' → 3\'';
    return `<div class="sheet-sec"><h4>pre-miRNA hairpin &amp; TE-origin architecture</h4>
      <div class="svg-flat" id="rna-te-arch-host"><svg viewBox="0 0 540 76" width="100%" style="display:block;">
        <text x="2" y="12" font-size="10" font-weight="600" fill="#4d4d4d">${esc(x.sym || r.name)} · ${bp} bp pre-miRNA hairpin (${st}) · ${pct}% TE-derived</text>
        <rect x="2" y="21" width="60" height="18" rx="1" fill="#e6e6e6"/><text x="32" y="33" text-anchor="middle" font-size="8.2" fill="#1a1a1a">5' flank</text>
        <rect x="65" y="21" width="150" height="18" rx="1" fill="#2c5f8a"/><text x="140" y="33" text-anchor="middle" font-size="8.8" font-weight="600" fill="#ffffff">5p mature arm</text>
        <rect x="218" y="21" width="104" height="18" rx="9" fill="#d9e2ec"/><text x="270" y="33" text-anchor="middle" font-size="8.5" font-weight="600" fill="#1a1a1a">Terminal loop</text>
        <rect x="325" y="21" width="150" height="18" rx="1" fill="#0b57a4"/><text x="400" y="33" text-anchor="middle" font-size="8.8" font-weight="600" fill="#ffffff">3p mature arm</text>
        <rect x="478" y="21" width="60" height="18" rx="1" fill="#e6e6e6"/><text x="508" y="33" text-anchor="middle" font-size="8.2" fill="#1a1a1a">3' flank</text>
        <text x="2" y="54" font-size="8.5" fill="#6b6b6b">${hasCoords ? 'Loading exact RepeatMasker TE spans across hairpin from UCSC hg38...' : esc(x.te_sub || 'No TE overlap')}</text>
      </svg></div></div>`;
  }

  // Multi-exon transcript schematic for lncRNAs and pseudogenes — always oriented 5' -> 3' left-to-right!
  const span = Math.max(1, x.bp || ((x.e || 0) - (x.s || 0)) || 1000);
  const relEx = Array.isArray(x.ex) && x.ex.length ? x.ex : [[0, span]];
  const isMinus = x.st === '-';
  const stLbl = isMinus ? '5\' → 3\' (minus strand, flipped)' : '5\' → 3\' (plus strand)';
  const exBars = relEx.map(([off, elen]) => {
    const f1 = isMinus ? (span - (off + elen)) / span : off / span;
    const x1 = 10 + Math.max(0, Math.min(1, f1)) * 520;
    const w = Math.max(3, (elen / span) * 520);
    return `<rect x="${x1.toFixed(1)}" y="22" width="${Math.min(530 - x1, w).toFixed(1)}" height="14" rx="1" fill="#1e3a5f"/>`;
  }).join('');
  return `<div class="sheet-sec"><h4>Exon–intron transcript &amp; individual TE architecture</h4>
    <div class="svg-flat" id="rna-te-arch-host"><svg viewBox="0 0 540 58" width="100%" style="display:block;">
      <text x="10" y="13" font-size="9.8" font-weight="600" fill="#4d4d4d">${esc(r.name)} · ${x.nx} exon${x.nx === 1 ? '' : 's'} (${(x.exbp || 0).toLocaleString()} spliced bp / ${(span / 1000).toFixed(1)} kb span) · ${stLbl}</text>
      <line x1="10" y1="29" x2="530" y2="29" stroke="#94a3b8" stroke-width="1.5"/>
      ${exBars}
      <text x="10" y="50" font-size="8.6" fill="#6b6b6b">${hasCoords ? 'Loading individual RepeatMasker elements across exons, introns & inter-element spaces from UCSC hg38...' : `${x.te_nx || 0}/${x.nx} exons overlap TEs (${pct}%)`}</text>
    </svg></div></div>`;
}

const TE_BUCKET_STYLE = {
  herv: { label: 'ERV / LTR', color: '#9a5b13' },
  alu:  { label: 'Alu SINE', color: '#6b5b95' },
  line: { label: 'LINE', color: '#2f6d7a' },
  sine: { label: 'MIR / SINE', color: '#8f6088' },
  sva:  { label: 'SVA / DNA', color: '#b5543c' },
};

function mergeBpIntervals(ivs) {
  if (!ivs.length) return 0;
  const s = [...ivs].sort((a, b) => a[0] - b[0]);
  let tot = 0, cs = s[0][0], ce = s[0][1];
  for (let i = 1; i < s.length; i++) {
    if (s[i][0] <= ce) ce = Math.max(ce, s[i][1]);
    else { tot += Math.max(0, ce - cs); cs = s[i][0]; ce = s[i][1]; }
  }
  return tot + Math.max(0, ce - cs);
}

async function loadRnaTeArchitecture(r) {
  const host = document.getElementById('rna-te-arch-host');
  if (!host || !r || isChm13OnlyRec(r) || !r.chrom || !r.chrom.startsWith('chr') || !r.start || r.end <= r.start) return;
  const x = r.raw || {};
  const gStart = r.start;
  const gEnd = r.end;
  const gSpan = Math.max(1, gEnd - gStart);
  const pad = r.kind === 'mirna' ? 120 : 0;
  const qStart = Math.max(0, gStart - pad);
  const qEnd = gEnd + pad;
  const cacheKey = `${r.chrom}:${qStart}-${qEnd}`;

  let rmsk = RNA_TE_RMSK_CACHE.get(cacheKey);
  let rmskFailed = false;
  let rmskTrunc = false;
  if (!rmsk) {
    const neigh = getCachedUcscData(r.chrom, qStart, qEnd);
    if (neigh && neigh.rmsk) {
      rmsk = neigh.rmsk.filter(t => t.end > qStart && t.start < qEnd);
    } else {
      try {
        const url = `https://api.genome.ucsc.edu/getData/track?genome=hg38;track=rmsk;chrom=${r.chrom};start=${qStart};end=${qEnd};maxItemsOutput=1500`;
        const res = await fetch(url, typeof AbortSignal !== 'undefined' && AbortSignal.timeout ? { signal: AbortSignal.timeout(10000) } : undefined);
        if (!res.ok) throw new Error(`HTTP ${res.status}`);
        const json = await res.json();
        if (!json || !Array.isArray(json.rmsk)) throw new Error('empty');
        if (json.rmsk.length >= 1500) rmskTrunc = true;
        rmsk = parseUcscRmsk(json.rmsk);
        if (!rmskTrunc && (rmsk.length > 0 || !(x.te_pct > 0))) {
          if (RNA_TE_RMSK_CACHE.size > 40) RNA_TE_RMSK_CACHE.delete(RNA_TE_RMSK_CACHE.keys().next().value);
          RNA_TE_RMSK_CACHE.set(cacheKey, rmsk);
        }
      } catch (_) {
        rmsk = [];
        rmskFailed = true;
      }
    }
  }
  if (currentSheetUid !== r.uid) return;
  const target = document.getElementById('rna-te-arch-host');
  if (!target) return;

  const teList = rmsk.filter(t => t.end > gStart && t.start < gEnd).sort((a, b) => a.start - b.start);
  const legendItems = Object.entries(TE_BUCKET_STYLE)
    .filter(([k]) => teList.some(t => t.bucket === k))
    .map(([, st]) => `<span style="display:inline-flex;align-items:center;gap:4px;"><span style="width:8px;height:8px;display:inline-block;background:${st.color};border-radius:1px;"></span>${esc(st.label)}</span>`);
  legendItems.push(`<span style="display:inline-flex;align-items:center;gap:4px;"><span style="width:8px;height:8px;display:inline-block;background:#edf0f4;border:1px solid #cbd5e1;border-radius:1px;"></span>Inter-element / non-TE space</span>`);
  const legendHtml = `<div class="note-line" style="display:flex;flex-wrap:wrap;gap:10px;margin-top:6px;font-size:11.5px;">${legendItems.join('')}</div>`;

  // Case A: pre-miRNA hairpin with exact overlapping RepeatMasker element bars + non-TE space (5' -> 3' left-to-right)
  if (r.kind === 'mirna') {
    const bp = x.bp || gSpan;
    const isMinusMir = x.st === '-';
    const st = isMinusMir ? '5\' → 3\' (minus strand, flipped)' : '5\' → 3\' (plus strand)';
    const xOf = pos => {
      const cl = Math.max(gStart, Math.min(gEnd, pos));
      return isMinusMir ? (10 + ((gEnd - cl) / gSpan) * 520) : (10 + ((cl - gStart) / gSpan) * 520);
    };
    const teCovBp = mergeBpIntervals(teList.map(t => [Math.max(gStart, t.start), Math.min(gEnd, t.end)]));
    const nonTeBp = Math.max(0, gSpan - teCovBp);
    const orderedMirTe = isMinusMir ? [...teList].reverse() : teList;
    let lastEnd = -99;
    const teBars = orderedMirTe.map(t => {
      const xa = xOf(t.start), xb = xOf(t.end);
      const x1 = Math.min(xa, xb), x2 = Math.max(x1 + 3, Math.max(xa, xb));
      const col = TE_BUCKET_STYLE[t.bucket]?.color || '#52606d';
      const ovBp = Math.max(0, Math.min(gEnd, t.end) - Math.max(gStart, t.start));
      const lbl = `${t.name} (${ovBp} bp)`;
      const lw = lbl.length * 4.5 + 4;
      const lx = Math.max(10, Math.min(530 - lw, x1));
      const show = lx >= lastEnd + 5;
      if (show) lastEnd = lx + lw;
      return `<g><title>${esc(t.name)} · ${esc(t.cls)}/${esc(t.fam)} · overlaps ${ovBp} bp of hairpin (${t.chrom}:${t.start.toLocaleString()}-${t.end.toLocaleString()} ${t.strand})</title>
        <rect x="${x1.toFixed(1)}" y="54" width="${Math.max(3, x2 - x1).toFixed(1)}" height="13" rx="1" fill="${col}"/>
        ${show ? `<text x="${lx.toFixed(1)}" y="77" font-size="7.5" font-family="Menlo,Consolas,monospace" fill="#374151">${esc(lbl)}</text>` : ''}
      </g>`;
    }).join('');
    target.innerHTML = `<svg viewBox="0 0 540 86" width="100%" style="display:block;">
      <text x="10" y="12" font-size="9.5" font-weight="600" fill="#4d4d4d">${esc(x.sym || r.name)} · ${bp} bp pre-miRNA hairpin (${st}) · ${teList.length} TE${teList.length === 1 ? '' : 's'} (${teCovBp} bp) · ${nonTeBp} bp non-TE</text>
      <rect x="10" y="20" width="190" height="16" rx="1" fill="#2c5f8a"/><text x="105" y="31" text-anchor="middle" font-size="8.4" font-weight="600" fill="#ffffff">5p mature arm</text>
      <rect x="204" y="20" width="132" height="16" rx="8" fill="#d9e2ec"/><text x="270" y="31" text-anchor="middle" font-size="8.2" font-weight="600" fill="#1a1a1a">Terminal loop</text>
      <rect x="340" y="20" width="190" height="16" rx="1" fill="#0b57a4"/><text x="435" y="31" text-anchor="middle" font-size="8.4" font-weight="600" fill="#ffffff">3p mature arm</text>
      <text x="10" y="49" font-size="8.2" font-weight="600" fill="#525252">Exact RepeatMasker elements across hairpin (gray = non-TE space)</text>
      <rect x="10" y="54" width="520" height="13" rx="1" fill="#edf0f4" stroke="#cbd5e1" stroke-width="0.8"/>
      ${teBars || `<text x="270" y="63.5" text-anchor="middle" font-size="8" fill="#6b6b6b">0 RepeatMasker TEs overlapping hairpin</text>`}
    </svg>${legendHtml}`;
    return;
  }

  // Case B: Multi-exon lncRNA / pseudogene / noncoding RNA
  const rEx = getRecordExons(r);
  const rawExons = (Array.isArray(rEx) && rEx.length)
    ? [...rEx].sort((a, b) => a[0] - b[0])
    : [[gStart, gEnd]];
  const isMinus = r.strand === '-';
  // Transcriptional 5'->3' exon numbering
  const exMeta = rawExons.map((iv, gi) => ({
    s: iv[0],
    e: iv[1],
    bp: Math.max(1, iv[1] - iv[0] + 1),
    txIdx: isMinus ? (rawExons.length - gi) : (gi + 1),
  }));
  const txOrderExons = isMinus ? [...exMeta].reverse() : [...exMeta];
  const splicedTotalBp = txOrderExons.reduce((acc, ex) => acc + ex.bp, 0);

  // Classify every TE in genomic span as exon-overlapping vs intronic (ordered 5' -> 3' on transcript strand!)
  const exTeSet = new Set();
  const perExonTe = txOrderExons.map(ex => {
    const exEndExcl = ex.e + 1;
    const hits = [];
    teList.forEach((t, ti) => {
      const os = Math.max(ex.s, t.start);
      const oe = Math.min(exEndExcl, t.end);
      if (oe > os) {
        exTeSet.add(ti);
        hits.push({ t, os, oe, ovBp: oe - os });
      }
    });
    if (isMinus) hits.reverse();
    const teCov = Math.min(ex.bp, mergeBpIntervals(hits.map(h => [h.os, h.oe])));
    return { ex, hits, teCov, nonTe: Math.max(0, ex.bp - teCov) };
  });

  const genTeCovBp = mergeBpIntervals(teList.map(t => [Math.max(gStart, t.start), Math.min(gEnd, t.end)]));
  const genInterBp = Math.max(0, gSpan - genTeCovBp);
  const splicedTeBp = perExonTe.reduce((acc, row) => acc + row.teCov, 0);
  const splicedNonTeBp = Math.max(0, splicedTotalBp - splicedTeBp);

  // Panel 1: Genomic exon-intron + individual RepeatMasker TEs, oriented 5' -> 3' left-to-right (flipping minus strand so Ex1 is always on the left, matching Panel 2!)
  const gxOf = pos => {
    const cl = Math.max(gStart, Math.min(gEnd, pos));
    return isMinus ? (10 + ((gEnd - cl) / gSpan) * 520) : (10 + ((cl - gStart) / gSpan) * 520);
  };
  const stLbl = isMinus ? '5\' → 3\' · minus strand' : '5\' → 3\' · plus strand';
  let lastExLblEnd = -99;
  const exSvg = txOrderExons.map(ex => {
    const xa = gxOf(ex.s), xb = gxOf(ex.e);
    const x1 = Math.min(xa, xb);
    const x2 = Math.max(x1 + 3, Math.max(xa, xb));
    const w = Math.min(530 - x1, x2 - x1);
    const lbl = `Ex${ex.txIdx}`;
    const lw = lbl.length * 4.8 + 4;
    const lx = Math.max(10, Math.min(530 - lw, x1 + w / 2 - lw / 2));
    const showLbl = txOrderExons.length <= 16 && lx >= lastExLblEnd + 4;
    if (showLbl) lastExLblEnd = lx + lw;
    return `<g><title>Exon ${ex.txIdx}/${txOrderExons.length} (5'→3')||GRCh38: ${esc(r.chrom)}:${ex.s.toLocaleString()}–${ex.e.toLocaleString()} (${r.strand || '+'})||Length: ${ex.bp.toLocaleString()} bp</title>
      <rect x="${x1.toFixed(1)}" y="24" width="${w.toFixed(1)}" height="12" rx="1" fill="#1e3a5f"/>
      ${showLbl ? `<text x="${(lx + lw / 2).toFixed(1)}" y="21.5" text-anchor="middle" font-size="7.2" font-weight="600" fill="#1e3a5f">${lbl}</text>` : ''}
    </g>`;
  }).join('');

  // Subtle 5' -> 3' directional chevrons along the intron line
  let intronArrows = '';
  for (let ax = 48; ax < 505; ax += 54) {
    intronArrows += `<polyline points="${(ax - 3).toFixed(1)},27.5 ${ax.toFixed(1)},30 ${(ax - 3).toFixed(1)},32.5" fill="none" stroke="#94a3b8" stroke-width="1"/>`;
  }

  // Individual genomic TE bars aligned 5' -> 3' (exon-overlapping TEs highlighted + labeled first on collisions)
  const genTeRects = teList.map((t, ti) => {
    const xa = gxOf(t.start), xb = gxOf(t.end);
    const x1 = Math.min(xa, xb);
    const x2 = Math.max(x1 + 1.6, Math.max(xa, xb));
    const w = Math.min(530 - x1, x2 - x1);
    const col = TE_BUCKET_STYLE[t.bucket]?.color || '#52606d';
    const isEx = exTeSet.has(ti);
    const bpLen = Math.max(1, t.end - t.start);
    return { t, ti, x1, x2, w, col, isEx, bpLen };
  });
  let genBarsSvg = '';
  let lastGenLblEnd = -99;
  // Place labels cleanly without horizontal collisions (prioritizing exon-overlapping TEs if crowded)
  const labelPicked = new Set();
  const occupied = [];
  const tryPlaceGenLbl = (item) => {
    const lblTxt = trimText(item.t.name, 11);
    const lw = lblTxt.length * 4.5 + 4;
    const lx = Math.max(10, Math.min(530 - lw, item.x1));
    if (occupied.some(([a, b]) => !(lx + lw + 5 < a || lx > b + 5))) return null;
    occupied.push([lx, lx + lw]);
    labelPicked.add(item.ti);
    return { lx, lblTxt };
  };
  const genLblMap = new Map();
  genTeRects.filter(it => it.isEx).forEach(it => { const r0 = tryPlaceGenLbl(it); if (r0) genLblMap.set(it.ti, r0); });
  genTeRects.filter(it => !it.isEx && it.w >= 8).sort((a, b) => b.w - a.w).forEach(it => { const r0 = tryPlaceGenLbl(it); if (r0) genLblMap.set(it.ti, r0); });

  genTeRects.forEach(it => {
    const lp = genLblMap.get(it.ti);
    const whereTag = it.isEx ? 'Overlaps exon' : 'Intronic';
    genBarsSvg += `<g><title>${esc(it.t.name)} (${esc(it.t.cls)}/${esc(it.t.fam)}) · ${whereTag} · ${esc(it.t.chrom)}:${it.t.start.toLocaleString()}-${it.t.end.toLocaleString()} (${it.t.strand}) · ${it.bpLen.toLocaleString()} bp</title>
      ${it.isEx ? `<line x1="${(it.x1 + it.w / 2).toFixed(1)}" y1="36" x2="${(it.x1 + it.w / 2).toFixed(1)}" y2="43" stroke="${it.col}" stroke-width="0.9" opacity="0.7"/>` : ''}
      <rect x="${it.x1.toFixed(1)}" y="43" width="${it.w.toFixed(1)}" height="10" rx="0.5" fill="${it.col}" opacity="${it.isEx ? '1' : '0.78'}"/>
      ${lp ? `<text x="${lp.lx.toFixed(1)}" y="62.5" font-size="7" font-family="Menlo,Consolas,monospace" font-weight="${it.isEx ? '700' : '400'}" fill="${it.isEx ? '#1a1a1a' : '#52606d'}">${esc(lp.lblTxt)}</text>` : ''}
    </g>`;
  });

  // Panel 2: Spliced mature transcript (5' -> 3' concatenated exons) showing exact individual TEs + inter-element non-TE spaces!
  const sxOf = bpPos => 10 + (Math.max(0, Math.min(splicedTotalBp, bpPos)) / Math.max(1, splicedTotalBp)) * 520;
  let splicedExSvg = '';
  let splicedTeSvg = '';
  let splicedLblSvg = '';
  let curBp = 0;
  const splOccupied = [];
  const exGapDivs = [];

  // Project every individual TE inside each exon onto spliced 5'->3' coordinates
  const splicedCandidates = [];
  let lastSplExLblEnd = -99;
  perExonTe.forEach(({ ex, hits }) => {
    const exStartBp = curBp;
    const exEndBp = curBp + ex.bp;
    const exX1 = sxOf(exStartBp);
    const exX2 = sxOf(exEndBp);
    const exW = Math.max(2, exX2 - exX1);
    if (exStartBp > 0) exGapDivs.push(exX1);
    const exMid = (exX1 + exX2) / 2;
    const longLbl = `Ex${ex.txIdx} (${ex.bp.toLocaleString()} bp)`;
    const shortLbl = `E${ex.txIdx}`;
    const longW = longLbl.length * 4.2 + 4;
    const shortW = shortLbl.length * 4.2 + 4;
    if (exW >= longW && exMid - longW / 2 >= lastSplExLblEnd + 3 && exMid + longW / 2 <= 530) {
      lastSplExLblEnd = exMid + longW / 2;
      splicedExSvg += `<text x="${exMid.toFixed(1)}" y="104" text-anchor="middle" font-size="7.4" font-weight="600" fill="#1e3a5f">${longLbl}</text>`;
    } else if (exW >= 10 && exMid - shortW / 2 >= lastSplExLblEnd + 3 && exMid + shortW / 2 <= 530) {
      lastSplExLblEnd = exMid + shortW / 2;
      splicedExSvg += `<text x="${exMid.toFixed(1)}" y="104" text-anchor="middle" font-size="7" font-weight="600" fill="#1e3a5f">${shortLbl}</text>`;
    }

    hits.forEach(({ t, os, oe, ovBp }) => {
      const relS = isMinus ? (ex.e - oe) : (os - ex.s);
      const relE = isMinus ? (ex.e - os) : (oe - ex.s);
      const tx1 = sxOf(exStartBp + relS);
      const tx2 = Math.max(tx1 + 2.2, sxOf(exStartBp + relE));
      const tw = Math.min(530 - tx1, tx2 - tx1);
      const col = TE_BUCKET_STYLE[t.bucket]?.color || '#52606d';
      splicedTeSvg += `<g><title>Exon ${ex.txIdx}: ${esc(t.name)} (${esc(t.cls)}/${esc(t.fam)}) · ${ovBp.toLocaleString()} bp (${((ovBp / ex.bp) * 100).toFixed(0)}% of Exon ${ex.txIdx}) · ${esc(t.chrom)}:${os.toLocaleString()}-${oe.toLocaleString()}</title>
        <rect x="${tx1.toFixed(1)}" y="108" width="${tw.toFixed(1)}" height="15" rx="0.5" fill="${col}"/>
      </g>`;
      splicedCandidates.push({ t, ovBp, tx1, tw });
    });
    curBp = exEndBp;
  });

  // Label widest spliced TE segments first so major cassettes (e.g. 284 bp AluSx, 296 bp AluY) aren't displaced by tiny edge slivers
  splicedCandidates.sort((a, b) => b.tw - a.tw).forEach(({ t, ovBp, tx1, tw }) => {
    const lblTxt = tw >= 68 ? `${trimText(t.name, 11)} (${ovBp}bp)` : trimText(t.name, 11);
    const lw = lblTxt.length * 4.5 + 4;
    const lx = Math.max(10, Math.min(530 - lw, tx1 + Math.max(0, (tw - lw) / 2)));
    if (!splOccupied.some(([a, b]) => !(lx + lw + 5 < a || lx > b + 5))) {
      splOccupied.push([lx, lx + lw]);
      splicedLblSvg += `<text x="${lx.toFixed(1)}" y="133" font-size="7.2" font-family="Menlo,Consolas,monospace" font-weight="600" fill="#1a1a1a">${esc(lblTxt)}</text>`;
    }
  });

  const divLinesSvg = exGapDivs.map(dx =>
    `<line x1="${dx.toFixed(1)}" y1="106" x2="${dx.toFixed(1)}" y2="125" stroke="#1e3a5f" stroke-width="1.2" stroke-dasharray="2,1"/>`
  ).join('');

  // Compact per-exon & intron breakdown table (crisp color-coded TE chips — full class, bp, % & hg38 coords on instant hover!)
  const tblRows = perExonTe.slice(0, 12).map(({ ex, hits, teCov, nonTe }) => {
    const teDesc = hits.length
      ? `<div class="te-chip-wrap">${hits.map(({ t, os, oe, ovBp }) => {
          const st = TE_BUCKET_STYLE[t.bucket] || { label: t.fam || t.cls, color: '#52606d' };
          const pctEx = ((ovBp / ex.bp) * 100).toFixed(1);
          const chipTip = [
            `${t.name} (${st.label})`,
            `Class / Family: ${t.cls} / ${t.fam}`,
            `Exon ${ex.txIdx} overlap: ${ovBp.toLocaleString()} bp (${pctEx}% of exon)`,
            `RepeatMasker coords: ${t.chrom}:${t.start.toLocaleString()}–${t.end.toLocaleString()} (${t.strand})`,
            `Overlap span: ${t.chrom}:${os.toLocaleString()}–${oe.toLocaleString()}`,
          ].join('||');
          return `<span class="te-chip" data-tip="${esc(chipTip)}"><i style="background:${st.color};"></i>${esc(t.name)}</span>`;
        }).join('')}</div>`
      : '<span class="note-line">None (unique sequence)</span>';
    return `<tr>
      <td class="mono" data-tip="${esc(`Exon ${ex.txIdx} (${ex.bp.toLocaleString()} bp)||GRCh38: ${r.chrom}:${ex.s.toLocaleString()}–${ex.e.toLocaleString()} (${r.strand || '+'})||TE overlap: ${teCov.toLocaleString()} bp · Non-TE: ${nonTe.toLocaleString()} bp`)}"><strong>Exon ${ex.txIdx}</strong><span class="sub">${ex.bp.toLocaleString()} bp</span></td>
      <td>${teDesc}</td>
      <td class="mono">${nonTe.toLocaleString()} bp<span class="sub">${((nonTe / ex.bp) * 100).toFixed(0)}%</span></td>
    </tr>`;
  }).join('');

  // Intronic TE class summary
  const intronicTes = teList.filter((_, ti) => !exTeSet.has(ti));
  const intronBpTot = Math.max(0, gSpan - splicedTotalBp);
  const intronTeCovBp = Math.max(0, genTeCovBp - splicedTeBp);
  const intronInterBp = Math.max(0, intronBpTot - intronTeCovBp);
  const intrByClass = {};
  intronicTes.forEach(t => {
    const lbl = TE_BUCKET_STYLE[t.bucket]?.label || t.cls;
    intrByClass[lbl] = (intrByClass[lbl] || 0) + 1;
  });
  const intrTopNames = intronicTes.slice(0, 8).map(t => t.name).join(', ') + (intronicTes.length > 8 ? ` (+${intronicTes.length - 8} more)` : '');
  const intrTip = `Intronic RepeatMasker composition||Total intron span: ${(intronBpTot / 1000).toFixed(1)} kb||TE elements: ${intronicTes.length} (${(intronTeCovBp / 1000).toFixed(1)} kb)||Inter-element non-TE space: ${(intronInterBp / 1000).toFixed(1)} kb (${intronBpTot ? ((intronInterBp / intronBpTot) * 100).toFixed(1) : 0}%)${intrTopNames ? '||Examples: ' + intrTopNames : ''}`;
  const intrSummary = intronBpTot > 0
    ? `<div class="note-line" style="margin-top:6px;font-size:12px;" data-tip="${esc(intrTip)}"><span class="hover-hint"><strong>Introns (${(intronBpTot / 1000).toFixed(1)} kb):</strong> ${intronicTes.length ? Object.entries(intrByClass).sort((a, b) => b[1] - a[1]).map(([k, v]) => `${v} ${k}`).join(' · ') : '0 TEs'} &middot; <strong>${(intronInterBp / 1000).toFixed(1)} kb</strong> inter-element space (${intronBpTot ? ((intronInterBp / intronBpTot) * 100).toFixed(0) : 0}%)</span></div>`
    : '';

  const teTrackUnavail = rmskFailed || (teList.length === 0 && (x.te_pct || 0) > 0);
  const splicedPctTeLbl = splicedTotalBp ? fmtTePct(Math.round((splicedTeBp / splicedTotalBp) * 100), splicedTeBp) : '0%';
  const catTePctLbl = x.te_pct != null ? fmtTePct(x.te_pct, x.te_bp) : '';
  const fiveCoord = (isMinus ? gEnd : gStart).toLocaleString();
  const threeCoord = (isMinus ? gStart : gEnd).toLocaleString();
  const genTeHdr = teTrackUnavail
    ? `per-element UCSC track unavailable${catTePctLbl ? ` · catalog ${catTePctLbl} exonic TE` : ''}`
    : `${teList.length}${rmskTrunc ? '+' : ''} TE${teList.length === 1 && !rmskTrunc ? '' : 's'} · ${(genInterBp / 1000).toFixed(1)} kb non-TE`;
  const splTeHdr = teTrackUnavail
    ? (catTePctLbl ? `${catTePctLbl} TE (catalog; per-exon UCSC track unavailable)` : 'per-exon TE track unavailable')
    : `${splicedPctTeLbl} TE · ${splicedNonTeBp.toLocaleString()} bp non-TE`;
  const emptyGenMsg = teTrackUnavail ? 'Per-element RepeatMasker track unavailable (UCSC API)' : 'No RepeatMasker TEs in genomic span';
  const emptySplMsg = teTrackUnavail
    ? (catTePctLbl ? `Catalog TE-exon overlap: ${catTePctLbl} (${x.te_nx ?? '?'}/${x.nx ?? exMeta.length} exons)` : 'Per-exon TE track unavailable')
    : '0% exonic RepeatMasker TE overlap (100% unique sequence)';
  const safeTblHtml = (exMeta.length && !teTrackUnavail) ? `<div class="table-surface" style="margin-top:8px;"><table>
    <colgroup><col style="width:18%" /><col style="width:64%" /><col style="width:18%" /></colgroup>
    <thead><tr><th>Exon</th><th>RepeatMasker Elements (hover for bp &amp; coords)</th><th>Non-TE</th></tr></thead>
    <tbody>${tblRows}</tbody>
  </table></div>${exMeta.length > 12 ? `<div class="note-line" style="margin-top:4px;">Showing first 12 of ${exMeta.length} exons</div>` : ''}` : (teTrackUnavail && x.te_sub ? `<div class="note-line" style="margin-top:6px;font-size:12px;">Per-element UCSC RepeatMasker track could not be loaded. Catalog GENCODE v50 / RepeatMasker 4.2.4 summary: <strong>${x.te_nx}/${x.nx} exons (${catTePctLbl} of spliced length)</strong> — ${esc(x.te_cls)} (${esc(x.te_sub)}).</div>` : '');
  const safeIntrSummary = teTrackUnavail ? '' : (rmskTrunc ? `<div class="note-line" style="margin-top:4px;font-size:11.5px;">Note: UCSC API returned the 1,500-item display cap across this ${(gSpan / 1000).toFixed(0)} kb span; counts above may be truncated.</div>${intrSummary}` : intrSummary);
  target.innerHTML = `<svg viewBox="0 0 540 140" width="100%" style="display:block;">
    <text x="10" y="12" font-size="9.2" font-weight="600" fill="#4d4d4d">Genomic span · ${(gSpan / 1000).toFixed(1)} kb · ${exMeta.length} exon${exMeta.length === 1 ? '' : 's'} (${stLbl}) · ${esc(genTeHdr)}</text>
    <line x1="10" y1="30" x2="530" y2="30" stroke="#94a3b8" stroke-width="1.4"/>
    ${intronArrows}
    ${exSvg}
    <rect x="10" y="43" width="520" height="10" rx="0.5" fill="#edf0f4" stroke="#d6dce4" stroke-width="0.7"/>
    ${genBarsSvg || `<text x="270" y="51" text-anchor="middle" font-size="7.5" fill="#6b6b6b">${esc(emptyGenMsg)}</text>`}
    <text x="10" y="75.5" font-size="6.6" font-family="Menlo,Consolas,monospace" fill="#94a3b8">5' ${esc(r.chrom)}:${fiveCoord}</text>
    <text x="530" y="75.5" text-anchor="end" font-size="6.6" font-family="Menlo,Consolas,monospace" fill="#94a3b8">3' ${esc(r.chrom)}:${threeCoord}</text>
    <line x1="10" y1="81" x2="530" y2="81" stroke="#e5e9ef" stroke-width="0.9"/>
    <text x="10" y="93" font-size="9.2" font-weight="600" fill="#4d4d4d">Spliced RNA · ${splicedTotalBp.toLocaleString()} bp (5'&rarr;3') · ${esc(splTeHdr)}</text>
    ${splicedExSvg}
    <rect x="10" y="108" width="520" height="15" rx="1" fill="#edf0f4" stroke="#cbd5e1" stroke-width="0.8"/>
    ${splicedTeSvg}
    ${divLinesSvg}
    ${!splicedTeSvg ? `<rect x="118" y="110.5" width="304" height="10" rx="2" fill="#edf0f4" opacity="0.92"/><text x="270" y="118.2" text-anchor="middle" font-size="7.6" fill="#475569">${esc(emptySplMsg)}</text>` : ''}
    ${splicedLblSvg}
  </svg>${legendHtml}${safeTblHtml}${safeIntrSummary}`;
}

function renderNcOrfSchematicSvg(r) {
  const x = r.raw || {};
  const aa = x.aa || 0;
  const refAa = x.ref_aa || 0;
  const maxAa = Math.max(1, aa, refAa);
  const intactNum = Number(x.intact ?? 100);
  const intactTxt = (intactNum > 99 && intactNum < 100) || (intactNum > 0 && intactNum < 1)
    ? intactNum.toFixed(1)
    : String(Math.round(intactNum));
  const isRescued = aa > refAa && refAa > 0;
  const isNovel = refAa === 0 && aa > 0;
  const isTrunc = aa < refAa && aa > 0;
  const exons = Array.isArray(x.exons) && x.exons.length > 1 ? x.exons : null;

  let exTrack = '';
  let yOff = 0;
  if (exons && x.s > 0 && x.e > x.s) {
    const gSpan = Math.max(1, x.e - x.s);
    const exSvg = exons.map(ex => {
      const s1 = Array.isArray(ex) ? ex[0] : (ex.s || ex.start);
      const e1 = Array.isArray(ex) ? ex[1] : (ex.e || ex.end);
      const x1 = 10 + ((s1 - x.s) / gSpan) * 520;
      const w = Math.max(4, ((e1 - s1) / gSpan) * 520);
      return `<rect x="${x1.toFixed(1)}" y="21" width="${Math.min(530 - x1, w).toFixed(1)}" height="11" rx="1" fill="#3d4f63"/>`;
    }).join('');
    exTrack = `<text x="10" y="13" font-size="9.2" font-weight="600" fill="#4d4d4d">Spliced CDS structure (${exons.length} exons · ${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} ${esc(x.st || '')})</text>
      <line x1="10" y1="26.5" x2="530" y2="26.5" stroke="#94a3b8" stroke-width="1.3"/>${exSvg}`;
    yOff = 36;
  }

  const bx0 = 36;
  const wFull = 468;
  const wAa = Math.max(18, (aa / maxAa) * wFull);
  const wRef = (refAa / maxAa) * wFull;
  const barCol = intactNum >= 75 ? '#0b57a4' : (intactNum >= 20 ? '#945200' : '#5c6670');
  let cdsSvg = '';
  if (isRescued) {
    cdsSvg = `<rect x="${bx0}" y="${22 + yOff}" width="${wRef.toFixed(1)}" height="22" rx="1" fill="#64748b"/>
      <rect x="${(bx0 + wRef).toFixed(1)}" y="${22 + yOff}" width="${Math.max(8, wAa - wRef).toFixed(1)}" height="22" rx="1" fill="#0b57a4"/>
      <line x1="${(bx0 + wRef).toFixed(1)}" y1="${17 + yOff}" x2="${(bx0 + wRef).toFixed(1)}" y2="${49 + yOff}" stroke="#a61c1c" stroke-width="1.6" stroke-dasharray="2,1"/>
      <text x="${Math.min(450, Math.max(96, bx0 + wRef)).toFixed(1)}" y="${14 + yOff}" text-anchor="middle" font-size="8" font-weight="700" fill="#a61c1c">GRCh38 stop @ ${refAa} aa</text>
      <text x="${(bx0 + wAa / 2).toFixed(1)}" y="${36 + yOff}" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">HPRC rescued ORF: ${aa} aa (${intactTxt}% intact)</text>`;
  } else if (isNovel) {
    cdsSvg = `<rect x="${bx0}" y="${22 + yOff}" width="${wAa.toFixed(1)}" height="22" rx="1" fill="#0b57a4"/>
      <text x="${(bx0 + wAa / 2).toFixed(1)}" y="${36 + yOff}" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">Non-ref ORF: ${aa} aa (absent in GRCh38 · ${intactTxt}% haps)</text>`;
  } else if (isTrunc) {
    cdsSvg = `<rect x="${bx0}" y="${22 + yOff}" width="${wFull}" height="22" rx="1" fill="#fafafa" stroke="#a61c1c" stroke-dasharray="3,2"/>
      <rect x="${bx0}" y="${22 + yOff}" width="${wAa.toFixed(1)}" height="22" rx="1" fill="${barCol}"/>
      <text x="${(bx0 + wFull / 2).toFixed(1)}" y="${36 + yOff}" text-anchor="middle" font-size="9" font-weight="600" fill="#1a1a1a">${aa} aa modal vs. ${refAa} aa GRCh38 (${intactTxt}% intact)</text>`;
  } else {
    cdsSvg = `<rect x="${bx0}" y="${22 + yOff}" width="${wFull}" height="22" rx="1" fill="${barCol}"/>
      <text x="270" y="${36 + yOff}" text-anchor="middle" font-size="9.2" font-weight="600" fill="#ffffff">${esc(x.sc || 'ATG')} &rarr; ${aa} aa ${esc(r.typeLabel)} (${intactTxt}% intact in HPRC)</text>`;
  }
  const h = 68 + yOff;
  return `<div class="sheet-sec"><h4>Non-canonical ORF architecture</h4>
    <div class="svg-flat"><svg viewBox="0 0 540 ${h}" width="100%" style="display:block;">
      ${exTrack}
      ${!exTrack ? `<text x="10" y="13" font-size="9.8" font-weight="600" fill="#4d4d4d">${esc(x.sym)} · ${aa} aa${refAa && refAa !== aa ? ` (GRCh38 ${refAa} aa)` : ''} · start codon ${esc(x.sc || 'ATG')}</text>` : ''}
      <text x="31" y="${36 + yOff}" text-anchor="end" font-size="8.5" font-weight="600" fill="#1a1a1a">${esc(x.sc || 'ATG')}</text>
      ${cdsSvg}
      <text x="509" y="${36 + yOff}" text-anchor="start" font-size="8.5" font-weight="600" fill="#525252">Stop</text>
      <text x="270" y="${60 + yOff}" text-anchor="middle" font-size="8.4" fill="#6b6b6b">${x.edits && x.edits !== 'none' ? 'Variants: ' + esc(trimText(humanizeNcorfEdits(x.edits), 86)) : 'Conserved reading frame across phased HPRC haplotypes'}</text>
    </svg></div></div>`;
}

function renderNoncodingSchematicSvg(r) {
  const x = r.raw || {};
  const kb = ((x.bp || 0) / 1000).toFixed(1);
  const st = x.st === '-' ? '3\' ← 5\'' : '5\' → 3\'';
  const cancerPct = Math.min(100, Math.max(0, Number(x.bpct || 0)));
  return `<div class="sheet-sec"><h4>Transcript locus &amp; expression architecture</h4>
    <div class="svg-flat"><svg viewBox="0 0 540 72" width="100%" style="display:block;">
      <text x="10" y="13" font-size="9.8" font-weight="600" fill="#4d4d4d">${esc(x.sym)} · ${kb} kb ${esc(cleanClassLabel(x.bt))} (${st}) · ${x.ribo ? 'Ribo-seq translated smORF' : 'non-coding RNA'}</text>
      <rect x="10" y="22" width="520" height="16" rx="1" fill="${x.ribo ? '#2c5f8a' : '#52606d'}"/>
      <text x="270" y="33.5" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">${esc(x.ensg || x.sym)} · ${esc(x.c)}:${(x.s || 0).toLocaleString()}–${(x.e || 0).toLocaleString()}</text>
      <text x="10" y="54" font-size="8.8" fill="#525252">Top tumor RNA (${esc(x.bc || 'TCGA')}: ${cancerPct}%) · Healthy GTEx ceiling: ${x.gtex != null && x.gtex > 0 ? x.gtex + ' TPM (' + esc(x.gtis || 'max') + ')' : (x.gtex === 0 ? '0 TPM' : 'not detected')}</text>
      <rect x="10" y="59" width="520" height="8" rx="1" fill="#e8e8e8"/>
      <rect x="10" y="59" width="${(cancerPct * 5.2).toFixed(1)}" height="8" rx="1" fill="#3d4f63"/>
    </svg></div></div>`;
}

function renderTeOrfSchematicSvg(r) {
  const x = r.raw || {};
  const maxAa = Math.max(1, x.max_aa || x.mod_aa || x.ref_aa || 100);
  const modAa = x.mod_aa || 0;
  const refAa = x.ref_aa || 0;
  const pct = Math.round((x.freq || 0) * 100);
  const rescued = (x.n_res || 0) > 0 && modAa > refAa;
  const wFull = 480;
  const wMod = Math.max(14, (modAa / maxAa) * wFull);
  const wRef = Math.max(0, (refAa / maxAa) * wFull);
  const doms = humanizePfamDomains(x.dom).split(', ').filter(Boolean).slice(0, 4);
  const domW = doms.length ? Math.floor((wMod - (doms.length - 1) * 3) / doms.length) : wMod;
  const maxChars = Math.max(12, Math.floor(domW / 5.4));
  const domSvg = doms.map((d, i) => {
    const x0 = 30 + i * (domW + 3);
    return `<rect x="${x0.toFixed(1)}" y="46" width="${Math.max(16, domW).toFixed(1)}" height="16" rx="1" fill="#e6edf5" stroke="#9ab4d0"/><text x="${(x0 + Math.max(16, domW) / 2).toFixed(1)}" y="57" text-anchor="middle" font-size="7.8" font-weight="600" fill="#1a365d">${esc(trimText(d, maxChars))}</text>`;
  }).join('');
  const nh = getOrfVerifiedNh(x);
  const vFreq = getOrfVerifiedFreq(x);
  const oProf = getOrfLengthProfile(x);
  const hdrKind = oProf.isFragment ? 'carry stub' : (oProf.isPartial ? 'truncated ≥100 aa' : 'intact');
  const hdrPctTxt = vFreq != null
    ? (oProf.isMixedFull && oProf.nFull > 0 && nh != null
      ? `${fmtRatioPct(oProf.nFull, nh)} full · ${fmtPctSmart(vFreq * 100)}% ≥100 aa`
      : `${fmtPctSmart(vFreq * 100)}% ${hdrKind}`)
    : 'rate withheld';
  const barCntTxt = nh != null
    ? (oProf.isMixedFull && oProf.nFull > 0 ? `${oProf.nFull}/${nh} full · ${x.n_int}/${nh} ≥100 aa` : `${x.n_int}/${nh} haps`)
    : `${x.n_int} intact; denom withheld`;
  const isNonRefTeOrf = Boolean(x.s > 0 && (x.e || x.s) - x.s <= 5 && refAa === 0);
  const brkX = x.brk && x.brk.p > 0 ? (30 + (Math.min(maxAa, x.brk.p) / maxAa) * wFull) : null;
  const brkSvg = brkX != null
    ? `<line x1="${brkX.toFixed(1)}" y1="17" x2="${brkX.toFixed(1)}" y2="45" stroke="#a61c1c" stroke-width="1.8"/><text x="${Math.min(440, Math.max(105, brkX)).toFixed(1)}" y="13" text-anchor="middle" font-size="7.8" font-weight="700" fill="#a61c1c">${esc(formatBreakMechanism(x.brk))} · ${esc(x.brk.v)}</text>`
    : (rescued ? `<line x1="${(30 + wRef).toFixed(1)}" y1="18" x2="${(30 + wRef).toFixed(1)}" y2="44" stroke="#a61c1c" stroke-width="1.6" stroke-dasharray="2,1"/><text x="${Math.min(450, Math.max(105, 30 + wRef)).toFixed(1)}" y="14" text-anchor="middle" font-size="7.8" font-weight="700" fill="#a61c1c">${isNonRefTeOrf ? `GRCh38 absent (${x.n_res} non-ref carrier${x.n_res === 1 ? '' : 's'})` : `GRCh38 ${refAa} aa (${x.n_res} ${oProf.isFragment ? 'carrier' : 'restored'})`}</text>` : '');
  return `<div class="sheet-sec"><h4>Protein reading-frame &amp; Pfam domain architecture</h4>
    <div class="svg-flat"><svg viewBox="0 0 540 98" width="100%" style="display:block;">
      <text x="10" y="12" font-size="9.5" font-weight="600" fill="#4d4d4d">${esc(formatOrfLabel(x, x.pt).title)} (${esc(cleanSubLabel(x.sub))}) · GRCh38 ${refAa} aa &rarr; modal ${modAa} aa (${esc(hdrPctTxt)})</text>
      <g transform="translate(0,15)">
      <text x="10" y="34" font-size="8.2" fill="#525252">1 aa</text>
      <rect x="30" y="21" width="${wFull}" height="20" rx="1" fill="#f3f3f3" stroke="#d4d4d4"/>
      <rect x="30" y="21" width="${wMod.toFixed(1)}" height="20" rx="1" fill="${oProf.isFragment ? '#64748b' : (oProf.isPartial ? '#d97706' : (pct >= 75 ? '#0b57a4' : (pct >= 20 ? '#945200' : '#5c6670')))}"/>
      ${brkSvg}
      <text x="${(30 + wMod / 2).toFixed(1)}" y="34" text-anchor="middle" font-size="8.8" font-weight="600" fill="#ffffff">${modAa} aa (${esc(barCntTxt)})</text>
      <text x="515" y="34" font-size="8.2" fill="#525252">${maxAa}</text>
      ${domSvg}
      <text x="270" y="76" text-anchor="middle" font-size="8.2" fill="#6b6b6b">Pfam domains: ${esc(humanizePfamDomains(x.dom))}</text>
      </g>
    </svg></div></div>`;
}

function renderEpigenomeSchematicSvg(r) {
  const x = r.raw || {};
  const mod = cleanClassLabel(x.mod);
  const hasEff = x.eff != null && !Number.isNaN(parseFloat(x.eff));
  const effNum = hasEff ? parseFloat(x.eff) : null;
  const isNeg = hasEff && effNum < 0;
  const effCol = !hasEff ? '#475569' : (isNeg ? '#0b57a4' : '#945200');
  const assayDesc = /5mC/i.test(x.mod)
    ? (!hasEff ? 'Flanking CpG methylation shift associated with solo-LTR insertion' : (isNeg ? 'Hypomethylation in flanking CpGs (active chromatin)' : 'Hypermethylation spreading into flanking CpGs'))
    : (/TAD/i.test(x.mod) ? 'Shifts 3D Hi-C TAD boundary insulation' : (/FIRE/i.test(x.mod) ? 'Alters Fiber-seq chromatin accessibility (FIRE)' : 'Drives isoform / long-read RNA expression shift'));
  const hdrStat = hasEff ? `effect ${esc(x.eff)} (FDR q = ${esc(x.q)})` : `FDR q = ${esc(x.q)}`;
  return `<div class="sheet-sec"><h4>Chromatin &amp; epigenomic effect schematic</h4>
    <div class="svg-flat"><svg viewBox="0 0 540 72" width="100%" style="display:block;">
      <text x="10" y="13" font-size="9.8" font-weight="600" fill="#4d4d4d">${esc(mod)} · ${esc(x.sub || x.fam)} at ${esc(x.c)}:${(x.pos || 0).toLocaleString()} · ${hdrStat}</text>
      <rect x="10" y="24" width="150" height="20" rx="1" fill="#edf2f7" stroke="${effCol}" stroke-dasharray="3,2"/><text x="85" y="37" text-anchor="middle" font-size="8.5" font-weight="600" fill="${effCol}">5' flanking signal</text>
      <rect x="166" y="24" width="208" height="20" rx="1" fill="#2c5f8a"/><text x="270" y="37" text-anchor="middle" font-size="9" font-weight="600" fill="#ffffff">${esc(x.sub || 'Polymorphic TE')} (AF ${x.af != null ? fmtPctSmart(x.af * 100) + '%' : '—'})</text>
      <rect x="380" y="24" width="150" height="20" rx="1" fill="#edf2f7" stroke="${effCol}" stroke-dasharray="3,2"/><text x="455" y="37" text-anchor="middle" font-size="8.5" font-weight="600" fill="${effCol}">3' flanking signal</text>
      <text x="270" y="61" text-anchor="middle" font-size="8.5" fill="#6b6b6b">${esc(assayDesc)}</text>
    </svg></div></div>`;
}

// Interactive zoomable & pannable local genomic neighborhood track
// with live UCSC hg38 GENCODE genes (5'/3' UTR + CDS) & RepeatMasker TE layers
let LOCUS_VIEW = { uid: '', chrom: '', origCenter: 0, center: 0, half: 50000 };
const LOCUS_TRACKS = {
  genes: true,
  fire: true,
  pandark: true,
  herv: true,
  line: true,
  alu: true,
  sine: true,
  sva: true,
};
const UCSC_NEIGH_CACHE = new Map();
let ucscNeighTimer = null;

function toggleLocusTrackLayer(key, checked) {
  LOCUS_TRACKS[key] = Boolean(checked);
  renderLocalLocusTrackInto();
  if (checked && key !== 'pandark') scheduleUcscNeighborhoodFetch();
}

function fmtWindowBp(half) {
  if (half >= 1000000) return `±${(half / 1000000).toFixed(1)} Mb`;
  return `±${Math.round(half / 1000)} kb`;
}

function zoomLocusTrack(factor) {
  if (!LOCUS_VIEW.uid) return;
  LOCUS_VIEW.half = Math.max(2000, Math.min(1000000, Math.round(LOCUS_VIEW.half * factor)));
  renderLocalLocusTrackInto();
  scheduleUcscNeighborhoodFetch();
}

function resetLocusTrack() {
  if (!LOCUS_VIEW.uid) return;
  LOCUS_VIEW.center = LOCUS_VIEW.origCenter;
  LOCUS_VIEW.half = LOCUS_VIEW.origHalf || 50000;
  renderLocalLocusTrackInto();
  scheduleUcscNeighborhoodFetch();
}

function parseUcscKnownGenes(rows) {
  if (!Array.isArray(rows) || !rows.length) return [];
  const byGene = new Map();
  rows.forEach(g => {
    const sym = String(g.geneName || '').trim();
    if (!sym || /^ENSG\d+/.test(sym)) return;
    const tag = String(g.tag || '');
    const isProt = g.geneType === 'protein_coding';
    const prio = (tag.includes('MANE_Select') ? 40 : 0)
      + (tag.includes('Ensembl_canonical') ? 25 : 0)
      + (tag.includes('GENCODE_Primary') ? 15 : 0)
      + (isProt ? 10 : 0)
      + Math.min(9, (g.blockCount || 1) / 5);
    const prev = byGene.get(sym);
    const span = (g.chromEnd || 0) - (g.chromStart || 0);
    if (!prev || prio > prev.prio || (prio === prev.prio && span > prev.span)) {
      const starts = String(g.chromStarts || '').split(',').filter(Boolean).map(Number);
      const sizes = String(g.blockSizes || '').split(',').filter(Boolean).map(Number);
      const exons = [];
      for (let i = 0; i < Math.min(starts.length, sizes.length); i++) {
        const es = g.chromStart + starts[i];
        exons.push([es, es + sizes[i]]);
      }
      byGene.set(sym, {
        sym,
        txId: String(g.name || '').split('.')[0],
        geneType: g.geneType || 'gene',
        chrom: g.chrom,
        start: g.chromStart,
        end: g.chromEnd,
        cdsStart: g.thickStart || g.chromStart,
        cdsEnd: g.thickEnd || g.chromStart,
        strand: g.strand || '+',
        exons: exons.length ? exons : [[g.chromStart, g.chromEnd]],
        prio,
        span,
      });
    }
  });
  return [...byGene.values()].sort((a, b) => a.start - b.start);
}

function classifyGeneOverlap(g, curS, curE) {
  if (!curS || !curE || g.end < curS || g.start > curE) return '';
  const hasCds = g.cdsEnd > g.cdsStart;
  const hits = new Set();
  for (const [es, ee] of g.exons) {
    if (ee < curS || es > curE) continue;
    const os = Math.max(es, curS);
    const oe = Math.min(ee, curE);
    if (!hasCds) {
      hits.add('Exon');
    } else {
      if (os < g.cdsStart) hits.add(g.strand === '-' ? "3' UTR" : "5' UTR");
      if (oe > g.cdsEnd) hits.add(g.strand === '-' ? "5' UTR" : "3' UTR");
      if (oe >= g.cdsStart && os <= g.cdsEnd) hits.add('CDS');
    }
  }
  if (!hits.size) return 'Intron';
  return [...hits].join(' / ');
}

function parseUcscRmsk(rows) {
  if (!Array.isArray(rows) || !rows.length) return [];
  const out = [];
  rows.forEach(x => {
    const cls = x.repClass || '';
    const fam = x.repFamily || '';
    let bucket = '';
    if (cls === 'LTR') bucket = 'herv';
    else if (cls === 'LINE') bucket = 'line';
    else if (cls === 'SINE' && fam === 'Alu') bucket = 'alu';
    else if (cls === 'SINE') bucket = 'sine';
    else if (cls === 'Retroposon' || cls === 'DNA') bucket = 'sva';
    else return;
    out.push({
      bucket,
      name: x.repName || fam || cls,
      cls,
      fam,
      chrom: x.genoName,
      start: x.genoStart,
      end: x.genoEnd,
      strand: x.strand || '.',
    });
  });
  return out;
}

function getCachedUcscData(chrom, winStart, winEnd) {
  for (const [, entry] of UCSC_NEIGH_CACHE.entries()) {
    if (entry.chrom === chrom && entry.start <= winStart && entry.end >= winEnd) return entry;
  }
  return null;
}

function scheduleUcscNeighborhoodFetch(immediate = false) {
  if (ucscNeighTimer) { clearTimeout(ucscNeighTimer); ucscNeighTimer = null; }
  const run = () => fetchUcscNeighborhoodTracks();
  if (immediate) run();
  else ucscNeighTimer = setTimeout(run, 220);
}

async function fetchUcscNeighborhoodTracks() {
  const { uid, chrom, center, half } = LOCUS_VIEW;
  if (!uid || !chrom || !chrom.startsWith('chr') || isChm13OnlyRec(DB.byUid[uid])) return;
  const needUcsc = LOCUS_TRACKS.genes || LOCUS_TRACKS.fire || LOCUS_TRACKS.herv || LOCUS_TRACKS.line || LOCUS_TRACKS.alu || LOCUS_TRACKS.sine || LOCUS_TRACKS.sva;
  if (!needUcsc || half > 150000) return;

  const winStart = Math.max(0, center - half);
  const winEnd = center + half;
  if (getCachedUcscData(chrom, winStart, winEnd)) {
    renderLocalLocusTrackInto();
    return;
  }

  // Fetch with a slight pad so small pans/zooms stay instant from cache
  const pad = Math.min(40000, Math.round(half * 0.5));
  const fs = Math.max(0, winStart - pad);
  const fe = winEnd + pad;
  const cacheKey = `${chrom}:${fs}-${fe}`;
  if (UCSC_NEIGH_CACHE.has(cacheKey)) return;

  const statusEl = document.getElementById('locus-ucsc-status');
  if (statusEl) statusEl.textContent = 'Loading GENCODE genes & RepeatMasker TEs...';

  try {
    const base = 'https://api.genome.ucsc.edu/getData/track?genome=hg38';
    const q = `;chrom=${chrom};start=${fs};end=${fe}`;
    const fireTrks = FIBER_LINEAGES.map(x => x[5]).join(',');
    const [rGenes, rRmsk, rFire] = await Promise.all([
      fetch(`${base};track=knownGene${q}`).then(res => res.ok ? res.json() : {}).catch(() => ({})),
      fetch(`${base};track=rmsk${q};maxItemsOutput=800`).then(res => res.ok ? res.json() : {}).catch(() => ({})),
      fetch(`https://api.genome.ucsc.edu/getData/track?hubUrl=${encodeURIComponent(FIBER_HUB_URL)};genome=hg38;track=${fireTrks}${q}`).then(res => res.ok ? res.json() : {}).catch(() => ({})),
    ]);
    const firePeaks = [];
    FIBER_LINEAGES.forEach(([id, shortLbl, , , grp, tk]) => {
      (Array.isArray(rFire[tk]) ? rFire[tk] : []).forEach(p => {
        firePeaks.push({ id, cell: shortLbl, grp, start: p.chromStart, end: p.chromEnd });
      });
    });
    const entry = {
      chrom,
      start: fs,
      end: fe,
      genes: parseUcscKnownGenes(rGenes.knownGene || []),
      rmsk: parseUcscRmsk(rRmsk.rmsk || []),
      fire: firePeaks,
    };
    if (UCSC_NEIGH_CACHE.size > 24) UCSC_NEIGH_CACHE.delete(UCSC_NEIGH_CACHE.keys().next().value);
    UCSC_NEIGH_CACHE.set(cacheKey, entry);
    if (LOCUS_VIEW.uid === uid) renderLocalLocusTrackInto();
  } catch (_) {
    if (statusEl) statusEl.textContent = '';
  }
}

function drawGencodeGeneSvg(g, yMid, xOf, winStart, winEnd, color) {
  const s = Math.max(winStart, g.start);
  const e = Math.min(winEnd, g.end);
  const x1 = Math.max(20, Math.min(520, xOf(s)));
  const x2 = Math.max(x1 + 2, Math.min(520, xOf(e)));
  let out = `<line x1="${x1.toFixed(1)}" y1="${yMid}" x2="${x2.toFixed(1)}" y2="${yMid}" stroke="${color}" stroke-width="1.2"/>`;
  if ((x2 - x1) > 40 && (g.strand === '+' || g.strand === '-')) {
    const dir = g.strand === '+' ? 1 : -1;
    for (let tx = x1 + 18; tx < x2 - 12; tx += 32) {
      out += `<polyline points="${(tx - dir * 2.4).toFixed(1)},${(yMid - 2.2).toFixed(1)} ${tx.toFixed(1)},${yMid} ${(tx - dir * 2.4).toFixed(1)},${(yMid + 2.2).toFixed(1)}" fill="none" stroke="${color}" stroke-width="0.85" opacity="0.72"/>`;
    }
  }
  const hasCds = g.cdsEnd > g.cdsStart;
  g.exons.forEach(([es, ee]) => {
    if (ee < winStart || es > winEnd) return;
    const cs = Math.max(winStart, es);
    const ce = Math.min(winEnd, ee);
    if (!hasCds) {
      const ex1 = Math.max(20, Math.min(519, xOf(cs)));
      const ex2 = Math.max(20, Math.min(520, xOf(ce)));
      out += `<rect x="${ex1.toFixed(1)}" y="${(yMid - 2.8).toFixed(1)}" width="${Math.max(2, ex2 - ex1).toFixed(1)}" height="5.6" rx="0.4" fill="${color}"/>`;
      return;
    }
    // Thin 5'/3' UTR segments + thick CDS segment (UCSC Genome Browser style)
    if (cs < g.cdsStart) {
      const us = cs, ue = Math.min(ce, g.cdsStart);
      const ux1 = Math.max(20, Math.min(519, xOf(us))), ux2 = Math.max(20, Math.min(520, xOf(ue)));
      out += `<rect x="${ux1.toFixed(1)}" y="${(yMid - 2.2).toFixed(1)}" width="${Math.max(1.8, ux2 - ux1).toFixed(1)}" height="4.4" rx="0.4" fill="${color}" opacity="0.72"/>`;
    }
    if (ce > g.cdsEnd) {
      const us = Math.max(cs, g.cdsEnd), ue = ce;
      const ux1 = Math.max(20, Math.min(519, xOf(us))), ux2 = Math.max(20, Math.min(520, xOf(ue)));
      out += `<rect x="${ux1.toFixed(1)}" y="${(yMid - 2.2).toFixed(1)}" width="${Math.max(1.8, ux2 - ux1).toFixed(1)}" height="4.4" rx="0.4" fill="${color}" opacity="0.72"/>`;
    }
    const ds = Math.max(cs, g.cdsStart), de = Math.min(ce, g.cdsEnd);
    if (de > ds) {
      const dx1 = Math.max(20, Math.min(519, xOf(ds))), dx2 = Math.max(20, Math.min(520, xOf(de)));
      out += `<rect x="${dx1.toFixed(1)}" y="${(yMid - 4.4).toFixed(1)}" width="${Math.max(2.2, dx2 - dx1).toFixed(1)}" height="8.8" rx="0.5" fill="${color}"/>`;
    }
  });
  return out;
}

function drawGeneModelSvg(item, yMid, xOf, winStart, winEnd, color, exonH, isCurrent) {
  const s = Math.max(winStart, item.start);
  const e = Math.min(winEnd, Math.max(item.end || item.start + 1, item.start + 1));
  const x1 = Math.max(20, Math.min(520, xOf(s)));
  const x2 = Math.max(20, Math.min(520, xOf(e)));
  const spanW = Math.max(isCurrent ? 6 : 4, x2 - x1);
  const halfH = exonH / 2;

  const itemSpanBp = (item.end || item.start) - item.start;
  const isOrfKind = item.kind === 'ncorf' || item.kind === 'teorf';
  const isNonrefPoint = (item.varTier === 'nonref' || item.raw?.et === 'empty_site' || item.raw?.rs === 'empty_site' || item.raw?.rs === 'ABSENT') && itemSpanBp <= (isOrfKind ? 10 : 100);
  if (isNonrefPoint) {
    const cx = Math.max(22, Math.min(518, xOf(item.start)));
    if (isCurrent) {
      return `<polygon points="${(cx - 5).toFixed(1)},${(yMid - 6).toFixed(1)} ${(cx + 5).toFixed(1)},${(yMid - 6).toFixed(1)} ${cx.toFixed(1)},${(yMid + 4).toFixed(1)}" fill="${color}"/>
        <line x1="${cx.toFixed(1)}" y1="${(yMid + 4).toFixed(1)}" x2="${cx.toFixed(1)}" y2="340" stroke="${color}" stroke-width="1.2" stroke-dasharray="3,2" opacity="0.5"/>`;
    }
    return `<polygon points="${(cx - 3.5).toFixed(1)},${(yMid - 4).toFixed(1)} ${(cx + 3.5).toFixed(1)},${(yMid - 4).toFixed(1)} ${cx.toFixed(1)},${(yMid + 3).toFixed(1)}" fill="${color}"/>`;
  }

  const itemExons = item.exons !== undefined ? item.exons : (item.raw ? getRecordExons(item) : null);
  if (Array.isArray(itemExons) && itemExons.length > 1) {
    let out = `<line x1="${x1.toFixed(1)}" y1="${yMid}" x2="${Math.max(x1 + 2, x2).toFixed(1)}" y2="${yMid}" stroke="${color}" stroke-width="${isCurrent ? '1.6' : '1.2'}"/>`;
    if (spanW > 46 && (item.strand === '+' || item.strand === '-')) {
      const dir = item.strand === '+' ? 1 : -1;
      for (let tx = x1 + 20; tx < x2 - 14; tx += 34) {
        out += `<polyline points="${(tx - dir * 2.5).toFixed(1)},${(yMid - 2.3).toFixed(1)} ${tx.toFixed(1)},${yMid} ${(tx - dir * 2.5).toFixed(1)},${(yMid + 2.3).toFixed(1)}" fill="none" stroke="${color}" stroke-width="0.9" opacity="0.7"/>`;
      }
    }
    itemExons.forEach((ex, i) => {
      const es = ex[0], ee = ex[1];
      if (ee < winStart || es > winEnd) return;
      const ex1 = Math.max(20, Math.min(519, xOf(Math.max(winStart, es))));
      const ex2 = Math.max(20, Math.min(520, xOf(Math.min(winEnd, ee))));
      const ew = Math.max(isCurrent ? 2.6 : 2.2, ex2 - ex1);
      const ebp = Math.max(1, ee - es + 1);
      out += `<rect x="${ex1.toFixed(1)}" y="${(yMid - halfH).toFixed(1)}" width="${ew.toFixed(1)}" height="${exonH}" rx="0.5" fill="${color}"><title>${esc(item.name)} · Exon ${i + 1}/${itemExons.length} · ${esc(item.chrom)}:${es.toLocaleString()}-${ee.toLocaleString()} (${ebp.toLocaleString()} bp)</title></rect>`;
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
  const statusEl = document.getElementById('locus-ucsc-status');
  if (!r || !host || isChm13OnlyRec(r)) return;

  const { center, half } = LOCUS_VIEW;
  const winStart = Math.max(0, center - half);
  const winEnd = center + half;
  const trackChrom = LOCUS_VIEW.chrom || r.chrom;
  const curItem = (r.start > 0) ? r : { ...r, chrom: trackChrom, start: LOCUS_VIEW.origCenter, end: LOCUS_VIEW.origCenter };
  const curSpanBp = (curItem.end || curItem.start) - curItem.start;
  const curIsOrfKind = curItem.kind === 'ncorf' || curItem.kind === 'teorf';
  const isNonrefPoint = (curItem.varTier === 'nonref' || curItem.raw?.et === 'empty_site' || curItem.raw?.rs === 'empty_site' || curItem.raw?.rs === 'ABSENT') && curSpanBp <= (curIsOrfKind ? 10 : 100);
  const emptySiteBp = Math.max(1, curSpanBp);
  const insBp = isNonrefPoint ? getCarrierInsBp(r) : 0;
  const insPos = curItem.start;
  const activeShift = (isNonrefPoint && insBp > 50 && LOCUS_CARRIER_MODE && insPos >= winStart && insPos <= winEnd) ? insBp : 0;
  const dispSpan = Math.max(1, (winEnd - winStart) + activeShift);
  const xOfDisp = d => 20 + (d / dispSpan) * 500;
  const xOf = pos => xOfDisp((activeShift > 0 && pos > insPos) ? (pos - winStart + activeShift) : (pos - winStart));
  const xInsL = activeShift > 0 ? xOfDisp(insPos - winStart) : 0;
  const xInsR = activeShift > 0 ? Math.max(xInsL + 4, xOfDisp(insPos - winStart + activeShift)) : 0;
  const insBpFmt = insBp >= 1000 ? `${(insBp / 1000).toFixed(1)} kb` : `${insBp.toLocaleString()} bp`;

  const carrierBarEl = document.getElementById('locus-carrier-bar');
  if (carrierBarEl) {
    if (isNonrefPoint && insBp > 50) {
      carrierBarEl.style.display = 'flex';
      const isExact = Boolean(r.raw?.ins_bp > 0 || (r.kind === 'mei' && r.raw?.len > 0));
      carrierBarEl.innerHTML = `<strong style="color:#0b57a4;">Allele view:</strong>
        <button type="button" class="fst-btn ${LOCUS_CARRIER_MODE ? 'is-active' : ''}" onclick="setLocusCarrierMode(true)">Carrier allele (+${esc(insBpFmt)} inserted)</button>
        <button type="button" class="fst-btn ${!LOCUS_CARRIER_MODE ? 'is-active' : ''}" onclick="setLocusCarrierMode(false)">GRCh38 empty site (${emptySiteBp} bp)</button>
        <span class="note-line" style="margin-left:auto;font-size:11px;">${LOCUS_CARRIER_MODE ? (r.start > 0 ? `${isExact ? 'Exact' : 'Canonical'} +${insBp.toLocaleString()} bp spliced into GRCh38 flanks at ${esc(trackChrom)}:${insPos.toLocaleString()}` : `Approximate ${esc(r.band || trackChrom)} cytoband context (exact GRCh38 insertion coordinate unresolved)`) : `Showing ${emptySiteBp} bp GRCh38 pre-integration ${emptySiteBp > 1 ? 'interval' : 'breakpoint'}`}</span>`;
    } else {
      carrierBarEl.style.display = 'none';
      carrierBarEl.innerHTML = '';
    }
  }

  const nearPan = LOCUS_TRACKS.pandark
    ? DB.unified
      .filter(x => x.uid !== r.uid && x.cat !== 'teorf' && x.chrom === trackChrom && x.start > 0 && x.end >= winStart && x.start <= winEnd)
      .sort((a, b) => {
        const aOv = (a.end >= curItem.start && a.start <= curItem.end) ? 0 : 1;
        const bOv = (b.end >= curItem.start && b.start <= curItem.end) ? 0 : 1;
        if (aOv !== bOv) return aOv - bOv;
        const isRnaCat = c => (c === 'pseudogene' || c === 'lncrna' || c === 'mirna' || c === 'noncoding') ? 0 : 1;
        if (aOv === 0 && isRnaCat(a.cat) !== isRnaCat(b.cat)) return isRnaCat(a.cat) - isRnaCat(b.cat);
        return Math.abs((a.start + (a.end || a.start)) / 2 - center) - Math.abs((b.start + (b.end || b.start)) / 2 - center);
      })
    : [];

  const cached = getCachedUcscData(trackChrom, winStart, winEnd);
  const ucscGenes = (cached && LOCUS_TRACKS.genes)
    ? cached.genes.filter(g => g.end >= winStart && g.start <= winEnd)
    : [];
  const ucscRmskAll = cached
    ? cached.rmsk.filter(t => t.end >= winStart && t.start <= winEnd)
    : [];
  const ucscRmskVis = ucscRmskAll.filter(t => LOCUS_TRACKS[t.bucket]);

  const ucscFireAllInWin = (cached && Array.isArray(cached.fire))
    ? cached.fire.filter(p => p.end >= winStart && p.start <= winEnd)
    : [];
  const ucscFireVis = LOCUS_TRACKS.fire
    ? ucscFireAllInWin.filter(p => FIBER_SELECTED.has(p.id || p.cell))
    : [];
  // Also collect precomputed HPRC Rel. 2 cohort FIRE peaks inside current locus & nearby PanDarkDB loci
  const cohortFireAllInWin = [];
  [r, ...nearPan.slice(0, 14)].forEach(it => {
    if (it?.fire?.pks) {
      it.fire.pks.forEach(([ps, pe, nh, pa]) => {
        if (pe >= winStart && ps <= winEnd) {
          cohortFireAllInWin.push({ id: 'HPRC', cell: `HPRC`, grp: 'cohort', start: ps, end: pe, isCohort: true, nh, pa });
        }
      });
    }
  });
  const cohortFireVis = (LOCUS_TRACKS.fire && FIBER_SELECTED.has('HPRC')) ? cohortFireAllInWin : [];
  const allFireVis = cohortFireVis.concat(ucscFireVis).sort((a, b) => a.start - b.start);

  // If current locus is a short gEVE domain-ORF slice, show exact parent RepeatMasker provirus span automatically once rmsk resolves
  if (cached && cached.rmsk && document.getElementById('geve-parent-provirus-note')) {
    updateParentProvirusBanner(r, cached.rmsk);
  }

  // Render ultra-compact 1-line FIRE preset bar in Local genomic neighborhood (individual 15-lineage toggles live cleanly in the Fiber-seq section above!)
  const fireSubEl = document.getElementById('locus-fire-subbar');
  if (fireSubEl) {
    if (!LOCUS_TRACKS.fire) {
      fireSubEl.style.display = 'none';
      fireSubEl.innerHTML = '';
    } else {
      fireSubEl.style.display = 'flex';
      const nSel = FIBER_LINEAGES.filter(([id]) => FIBER_SELECTED.has(id)).length + (FIBER_SELECTED.has('HPRC') ? 1 : 0);
      const isAll = nSel === FIBER_LINEAGES.length + 1;
      const isNone = nSel === 0;
      const isGrp = g => {
        const gids = FIBER_LINEAGES.filter(x => x[4] === g).map(x => x[0]);
        const extra = g === 'immune' ? 1 : 0;
        return FIBER_SELECTED.size === gids.length + extra && gids.every(id => FIBER_SELECTED.has(id)) && (g !== 'immune' || FIBER_SELECTED.has('HPRC'));
      };
      fireSubEl.innerHTML = `<strong style="color:#0f766e;">FIRE:</strong>
        <button type="button" class="fst-btn ${isAll ? 'is-active' : ''}" onclick="setFiberLineagePreset('all')">All</button>
        <button type="button" class="fst-btn ${isNone ? 'is-active' : ''}" onclick="setFiberLineagePreset('none')">None</button>
        <button type="button" class="fst-btn ${isGrp('stem') ? 'is-active' : ''}" onclick="setFiberLineagePreset('stem')" style="border-left:2px solid ${FIBER_GROUPS.stem.color};">Stem</button>
        <button type="button" class="fst-btn ${isGrp('immune') ? 'is-active' : ''}" onclick="setFiberLineagePreset('immune')" style="border-left:2px solid ${FIBER_GROUPS.immune.color};">Immune</button>
        <button type="button" class="fst-btn ${isGrp('gi') ? 'is-active' : ''}" onclick="setFiberLineagePreset('gi')" style="border-left:2px solid ${FIBER_GROUPS.gi.color};">GI</button>
        <button type="button" class="fst-btn ${isGrp('solid') ? 'is-active' : ''}" onclick="setFiberLineagePreset('solid')" style="border-left:2px solid ${FIBER_GROUPS.solid.color};">Solid</button>
        <span style="margin-left:6px;display:inline-flex;gap:3px;border-left:1px solid #d1d5db;padding-left:6px;">
          <button type="button" class="fst-btn ${!LOCUS_FIRE_EXPANDED ? 'is-active' : ''}" onclick="setLocusFireView(false)">Condensed</button>
          <button type="button" class="fst-btn ${LOCUS_FIRE_EXPANDED ? 'is-active' : ''}" onclick="setLocusFireView(true)">By lineage</button>
        </span>
        <span class="note-line" style="margin-left:auto;font-size:11px;">${nSel}/${FIBER_LINEAGES.length + 1} active &middot; <button type="button" class="act-link" style="font-size:11px;" onclick="document.getElementById('fiberseq-lineage-toolbar')?.scrollIntoView({behavior:'smooth',block:'center'})">Pick lineages &uarr;</button></span>`;
    }
  }

  if (statusEl) {
    if (half > 150000) statusEl.textContent = 'Zoom in (≤±150 kb) to load full GENCODE genes, Fiber-seq FIRE & RepeatMasker TEs';
    else if (!cached) statusEl.textContent = 'Loading GENCODE genes, Fiber-seq FIRE & RepeatMasker TEs...';
    else statusEl.textContent = '';
  }

  const totalVis = nearPan.length + ucscGenes.length + ucscRmskVis.length + allFireVis.length;
  if (lbl) lbl.textContent = `${fmtWindowBp(half)} · ${totalVis} feature${totalVis === 1 ? '' : 's'}`;

  let curY = 24;
  const topY = 24;
  let bodySvg = '';

  // 1. Current focused locus
  const curExons = getRecordExons(curItem);
  const curSuffix = isNonrefPoint
    ? (activeShift > 0 ? ` · +${insBpFmt} carrier insertion` : ' · non-ref insertion (GRCh38)')
    : (curItem.varTier === 'nonref' ? (curIsOrfKind ? ' · non-ref ORF (GRCh38 locus)' : ' · non-ref insertion (GRCh38)') : '') + (curExons && curExons.length > 1 ? ` · ${curExons.length} exons` : '');
  const curLabel = `${trimText(curItem.name, 26)}${curSuffix}`;
  const rawX = activeShift > 0 ? xInsL : xOf(Math.max(winStart, curItem.start));
  const curX = Math.max(20, Math.min(520 - curLabel.length * 5.1, rawX));
  let curModel = '';
  if (activeShift > 0) {
    const bw = xInsR - xInsL;
    let insBlocks = `<rect x="${xInsL.toFixed(1)}" y="${(topY - 5).toFixed(1)}" width="${bw.toFixed(1)}" height="10" rx="1" fill="#0b57a4"/>`;
    if (curItem.kind === 'hml2' && Array.isArray(curItem.raw?.cov) && curItem.raw.cov.length && bw >= 12) {
      const totRet = curItem.raw.cov.reduce((a, [s0, e0]) => a + Math.max(0, e0 - s0), 0) || 1;
      const pieces = [];
      curItem.raw.cov.forEach(([s0, e0]) => {
        [[Math.max(s0, 0), Math.min(e0, 968), '#334155'],
         [Math.max(s0, 968), Math.min(e0, 8505), '#0b57a4'],
         [Math.max(s0, 8505), Math.min(e0, 9472), '#334155']].forEach(([pa, pb, col]) => {
          if (pb > pa) pieces.push([pb - pa, col]);
        });
      });
      // Reverse visual order on minus strand so 5' LTR sits on the right in genomic coordinates
      if (curItem.strand === '-') pieces.reverse();
      let acc = 0;
      insBlocks = pieces.map(([plen, col]) => {
        const px = xInsL + (acc / totRet) * bw;
        const pw = Math.max(1.2, (plen / totRet) * bw);
        acc += plen;
        return `<rect x="${px.toFixed(1)}" y="${(topY - 5).toFixed(1)}" width="${pw.toFixed(1)}" height="10" rx="0.6" fill="${col}"/>`;
      }).join('');
    }
    const innerLbl = bw >= 48 ? `<text x="${(xInsL + bw / 2).toFixed(1)}" y="${(topY + 2.8).toFixed(1)}" text-anchor="middle" font-size="7.2" font-weight="700" font-family="Menlo,Consolas,monospace" fill="#ffffff">+${esc(insBpFmt)}</text>` : '';
    curModel = `${insBlocks}${innerLbl}`;
  } else {
    curModel = drawGeneModelSvg(curItem, topY, xOf, winStart, winEnd, '#0b57a4', 10, true);
  }
  const curTip = activeShift > 0
    ? `${curItem.name} · Carrier allele (+${insBp.toLocaleString()} bp inserted at ${trackChrom}:${insPos.toLocaleString()}) · ${curItem.strand || '.'}`
    : `${curItem.name} · ${trackChrom}:${curItem.start.toLocaleString()}-${(curItem.end || curItem.start).toLocaleString()} (current locus)`;
  bodySvg += `<g>
    <title>${esc(curTip)}</title>
    <text x="${curX.toFixed(1)}" y="14" font-size="8.5" font-weight="700" font-family="Menlo,Consolas,monospace" fill="#0b57a4">${esc(curLabel)}</text>
    ${curModel}
  </g>`;
  curY = 44;

  // 2. GENCODE / RefSeq normal genes track (common symbol, thin 5'/3' UTR, thick CDS, ENST on hover, Ensembl on click)
  if (LOCUS_TRACKS.genes && ucscGenes.length) {
    bodySvg += `<line x1="20" y1="${curY - 4}" x2="520" y2="${curY - 4}" stroke="#e5e9ef" stroke-width="0.9"/>`;
    bodySvg += `<text x="20" y="${curY + 5}" font-size="7.6" font-weight="700" fill="#1e3a5f">GENCODE Genes (thin = 5'/3' UTR, thick = CDS)</text>`;
    curY += 12;
    const gLanes = [];
    ucscGenes.slice(0, 14).forEach(g => {
      const sx = Math.max(20, Math.min(514, xOf(Math.max(winStart, g.start))));
      const ex = Math.max(sx + 6, Math.min(520, xOf(Math.min(winEnd, g.end))));
      const ovTag = classifyGeneOverlap(g, curItem.start, curItem.end || curItem.start);
      const lblTxt = ovTag ? `${g.sym} (${ovTag})` : g.sym;
      const occEnd = Math.max(ex + 6, Math.min(520, sx + lblTxt.length * 5.0 + 10));
      let li = gLanes.findIndex(iv => iv.every(([a, b]) => occEnd < a || sx > b));
      if (li === -1) { if (gLanes.length >= 4) return; li = gLanes.length; gLanes.push([]); }
      gLanes[li].push([sx, occEnd]);
      const yMid = curY + li * 21 + 9;
      const col = g.geneType === 'protein_coding' ? '#1e3a5f' : '#2f6f4e';
      const lx = Math.max(20, Math.min(440, sx));
      const ensUrl = `https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t=${encodeURIComponent(g.txId)}`;
      const tip = `${g.sym} (${g.txId}) · ${g.geneType} · ${g.chrom}:${g.start.toLocaleString()}-${g.end.toLocaleString()} (${g.strand})${ovTag ? ' · Current locus overlaps ' + ovTag : ''} · Click for Ensembl`;
      bodySvg += `<g style="cursor:pointer" onclick="window.open('${esc(ensUrl)}','_blank','noopener')">
        <title>${esc(tip)}</title>
        <text x="${lx.toFixed(1)}" y="${(yMid - 5.5).toFixed(1)}" font-size="8" font-weight="600" font-family="Menlo,Consolas,monospace" fill="${col}">${esc(lblTxt)}</text>
        ${drawGencodeGeneSvg(g, yMid, xOf, winStart, winEnd, col)}
      </g>`;
    });
    curY += Math.max(1, gLanes.length) * 21 + 4;
  }

  // 2b. Fiber-seq FIRE open chromatin peaks — color-coded per-lineage mini-lanes synchronized with FIRE compendium toggles!
  if (LOCUS_TRACKS.fire) {
    const selTrackCount = FIBER_LINEAGES.filter(([id]) => FIBER_SELECTED.has(id)).length + (FIBER_SELECTED.has('HPRC') ? 1 : 0);
    const byLineageRows = [];
    if (cohortFireVis.length) {
      byLineageRows.push({ id: 'HPRC', label: 'HPRC', grp: 'cohort', color: FIBER_GROUPS.cohort.color, peaks: cohortFireVis });
    }
    FIBER_LINEAGES.forEach(([id, shortLbl, , , grp]) => {
      if (!FIBER_SELECTED.has(id)) return;
      const pks = ucscFireVis.filter(p => (p.id || p.cell) === id);
      if (pks.length) byLineageRows.push({ id, label: shortLbl, grp, color: FIBER_GROUPS[grp]?.color || '#0f766e', peaks: pks });
    });
    if (byLineageRows.length) {
      bodySvg += `<line x1="20" y1="${curY - 4}" x2="520" y2="${curY - 4}" stroke="#e5e9ef" stroke-width="0.9"/>`;
      if (!LOCUS_FIRE_EXPANDED) {
        // Default condensed view: merge overlapping peaks from all active lineages into one compact lane
        const merged = [];
        allFireVis.forEach(p => {
          const lbl = p.isCohort ? 'HPRC' : (FIBER_LINEAGE_BY_ID[p.id || p.cell]?.short || p.cell || p.id);
          const col = p.isCohort ? FIBER_GROUPS.cohort.color : (FIBER_LINEAGE_BY_ID[p.id || p.cell]?.color || '#0f766e');
          const last = merged[merged.length - 1];
          if (last && p.start <= last.end + 40) {
            if (p.end > last.end) last.end = p.end;
            last.tracks.add(lbl);
            last.colors.add(col);
            if (p.isCohort && (p.pa || 0) > last.hprcPa) { last.hprcPa = p.pa; last.hprcNh = p.nh; }
          } else {
            merged.push({
              start: p.start, end: p.end,
              tracks: new Set([lbl]), colors: new Set([col]),
              hprcPa: p.isCohort ? (p.pa || 0) : -1, hprcNh: p.isCohort ? (p.nh || 0) : 0,
            });
          }
        });
        bodySvg += `<text x="20" y="${curY + 5}" font-size="7.5" font-weight="700" fill="#0f766e">Fiber-seq FIRE Open Chromatin (condensed · ${merged.length} site${merged.length === 1 ? '' : 's'} across ${byLineageRows.length}/${selTrackCount} selected tracks — hover for lineages)</text>`;
        curY += 10;
        bodySvg += `<line x1="20" y1="${(curY + 6).toFixed(1)}" x2="520" y2="${(curY + 6).toFixed(1)}" stroke="#f1f5f9" stroke-width="1.2"/>`;
        merged.forEach(m => {
          const x1 = Math.max(20, Math.min(517.5, xOf(Math.max(winStart, m.start))));
          const x2 = Math.max(x1 + 2.8, Math.min(520, xOf(Math.min(winEnd, m.end))));
          const tList = [...m.tracks];
          const nTr = tList.length;
          const fill = (nTr === 1) ? [...m.colors][0] : (nTr >= 5 ? '#0f766e' : '#0284c7');
          const op = Math.min(0.98, 0.55 + nTr * 0.08).toFixed(2);
          const h = Math.min(11, 5 + nTr * 0.6).toFixed(1);
          const y = (curY + 6 - Number(h) / 2).toFixed(1);
          const bpLen = Math.max(1, m.end - m.start);
          const tip = [
            `Fiber-seq FIRE Open Site (${nTr}/${selTrackCount} selected track${selTrackCount === 1 ? '' : 's'})`,
            `Active in: ${tList.join(', ')}`,
            m.hprcPa >= 0 ? `HPRC Rel. 2 cohort: ${m.hprcPa.toFixed(1)}% pooled open (${m.hprcNh} haps)` : '',
            `GRCh38: ${trackChrom}:${m.start.toLocaleString()}–${m.end.toLocaleString()} (${bpLen.toLocaleString()} bp)`,
          ].filter(Boolean).join('||');
          bodySvg += `<g><title>${esc(tip)}</title><rect x="${x1.toFixed(1)}" y="${y}" width="${(x2 - x1).toFixed(1)}" height="${h}" rx="0.8" fill="${fill}" opacity="${op}"/></g>`;
        });
        curY += 17;
      } else {
        bodySvg += `<text x="20" y="${curY + 5}" font-size="7.5" font-weight="700" fill="#0f766e">Fiber-seq FIRE Open Chromatin (${allFireVis.length} peak${allFireVis.length === 1 ? '' : 's'} across ${byLineageRows.length}/${selTrackCount} selected tracks)</text>`;
        curY += 10;
        const rowStep = 13.5;
        byLineageRows.forEach((row, idx) => {
          const ry = curY + idx * rowStep;
          bodySvg += `<line x1="20" y1="${(ry + 5.5).toFixed(1)}" x2="520" y2="${(ry + 5.5).toFixed(1)}" stroke="#f1f5f9" stroke-width="1"/>`;
          row.peaks.forEach(p => {
            const x1 = Math.max(20, Math.min(518, xOf(Math.max(winStart, p.start))));
            const x2 = Math.max(x1 + 2.4, Math.min(520, xOf(Math.min(winEnd, p.end))));
            const bpLen = Math.max(1, p.end - p.start);
            const tip = p.isCohort
              ? `HPRC Rel. 2 FIRE Cohort Peak||Pooled open: ${p.pa.toFixed(1)}% (${p.nh} haps)||GRCh38: ${trackChrom}:${p.start.toLocaleString()}–${p.end.toLocaleString()} (${bpLen.toLocaleString()} bp)`
              : `Fiber-seq FIRE (${row.label})||Lineage: ${FIBER_LINEAGE_BY_ID[row.id]?.full || row.label} (${FIBER_LINEAGE_BY_ID[row.id]?.desc || ''})||GRCh38: ${trackChrom}:${p.start.toLocaleString()}–${p.end.toLocaleString()} (${bpLen.toLocaleString()} bp)`;
            bodySvg += `<g><title>${esc(tip)}</title><rect x="${x1.toFixed(1)}" y="${(ry + 1.5).toFixed(1)}" width="${(x2 - x1).toFixed(1)}" height="7.5" rx="0.6" fill="${row.color}" opacity="${p.isCohort ? '0.96' : '0.86'}"/></g>`;
          });
          bodySvg += `<text x="21" y="${(ry + 8).toFixed(1)}" font-size="6.8" font-family="Menlo,Consolas,monospace" font-weight="700" fill="${row.color}" stroke="#ffffff" stroke-width="2.6" paint-order="stroke">${esc(row.label)}</text>`;
        });
        curY += byLineageRows.length * rowStep + 5;
      }
    } else if (cached) {
      bodySvg += `<line x1="20" y1="${curY - 4}" x2="520" y2="${curY - 4}" stroke="#e5e9ef" stroke-width="0.9"/>`;
      bodySvg += `<text x="20" y="${curY + 6}" font-size="7.3" fill="#6b7280">Fiber-seq FIRE: 0 peaks in ${selTrackCount} selected track${selTrackCount === 1 ? '' : 's'} (toggle additional lineages above)</text>`;
      curY += 15;
    }
  }

  // 3. PanDarkDB catalog neighbors (polymorphic TEs, lncRNAs, pseudogenes, miRNAs, ncORFs)
  if (LOCUS_TRACKS.pandark && nearPan.length) {
    bodySvg += `<line x1="20" y1="${curY - 4}" x2="520" y2="${curY - 4}" stroke="#e5e9ef" stroke-width="0.9"/>`;
    bodySvg += `<text x="20" y="${curY + 5}" font-size="7.6" font-weight="700" fill="#4b5563">PanDarkDB Catalog Loci (${nearPan.length})</text>`;
    curY += 12;
    const pLanes = [];
    nearPan.slice(0, 14).forEach(n => {
      const sx = Math.max(20, Math.min(516, xOf(Math.max(winStart, n.start))));
      const ex = Math.max(sx + 6, Math.min(520, xOf(Math.min(winEnd, Math.max(n.end || n.start + 1, n.start + 1)))));
      const isRna = n.cat === 'lncrna' || n.cat === 'mirna' || n.cat === 'pseudogene' || n.cat === 'noncoding';
      const nExons = getRecordExons(n);
      const shortLbl = trimText(String(n.name || '').replace(/^GEVE_/, ''), isRna ? 34 : 18) + (nExons && nExons.length > 1 ? ` (${nExons.length} ex)` : '');
      const lblEstW = shortLbl.length * 5.0 + 10;
      const lx = Math.max(20, Math.min(518 - Math.min(220, lblEstW), sx));
      const occStart = Math.min(sx, lx) - 2;
      const occEnd = Math.max(ex + 4, lx + Math.min(220, lblEstW) + 4);
      let li = pLanes.findIndex(iv => iv.every(([a, b]) => occEnd < a || occStart > b));
      if (li === -1) { if (pLanes.length >= 6) return; li = pLanes.length; pLanes.push([]); }
      pLanes[li].push([occStart, occEnd]);
      const yMid = curY + li * 21 + 9;
      const color = isRna ? '#1b7340' : (n.hasCcre ? '#dc6803' : '#52606d');
      const nTip = `${n.name}||${n.typeLabel}${nExons && nExons.length > 1 ? ` (${nExons.length} exons)` : ''}${n.strand ? ` · ${n.strand} strand` : ''}||${n.varLabel}||Click to open record`;
      bodySvg += `<g style="cursor:pointer" data-tip="${esc(nTip)}" onclick="openRecordSheet(DB.byUid['${esc(n.uid)}'])">
        <title>${esc(n.name)} · ${esc(n.typeLabel)}${nExons && nExons.length > 1 ? ` (${nExons.length} exons)` : ''} · ${esc(n.varLabel)}</title>
        <text x="${lx.toFixed(1)}" y="${(yMid - 5.5).toFixed(1)}" font-size="8" font-family="Menlo,Consolas,monospace" fill="#374151">${esc(shortLbl)}</text>
        ${drawGeneModelSvg(n, yMid, xOf, winStart, winEnd, color, isRna ? 8 : 7, false)}
      </g>`;
    });
    curY += Math.max(1, pLanes.length) * 21 + 4;
  }

  // 4. RepeatMasker GRCh38 Transposable Elements (compact grouped lanes by class)
  const rmskTrackDefs = [
    ['herv', 'HERVs & LTRs', '#9a5b13'],
    ['line', 'LINEs (L1/L2)', '#2f6d7a'],
    ['alu',  'Alu SINEs',     '#6b5b95'],
    ['sine', 'MIR / SINEs',   '#8f6088'],
    ['sva',  'SVA & DNA TEs', '#b5543c'],
  ];
  const activeRmskTracks = rmskTrackDefs.filter(([k]) => LOCUS_TRACKS[k] && ucscRmskVis.some(t => t.bucket === k));
  if (activeRmskTracks.length) {
    bodySvg += `<line x1="20" y1="${curY - 4}" x2="520" y2="${curY - 4}" stroke="#e5e9ef" stroke-width="0.9"/>`;
    activeRmskTracks.forEach(([key, title, col]) => {
      const items = ucscRmskVis.filter(t => t.bucket === key).sort((a, b) => a.start - b.start);
      bodySvg += `<text x="20" y="${curY + 6}" font-size="7.5" font-weight="700" fill="${col}">${esc(title)} (${items.length})</text>`;
      const barY = curY + 9;
      let lastLblEnd = -99;
      items.forEach(t => {
        const bpLen = Math.max(1, t.end - t.start);
        const lblTxt = trimText(t.name, 11);
        const lblW = lblTxt.length * 5.2 + 5;
        // Split a flanking RepeatMasker TE visually if the carrier insertion lands strictly inside it
        const segs = (activeShift > 0 && t.start < insPos - 2 && t.end > insPos + 2)
          ? [[t.start, insPos], [insPos + 1, t.end]]
          : [[t.start, t.end]];
        segs.forEach(([ss, se], si) => {
          const x1 = Math.max(20, Math.min(519, xOf(Math.max(winStart, ss))));
          const x2 = Math.max(x1 + 1.8, Math.min(520, xOf(Math.min(winEnd, se))));
          const bw = x2 - x1;
          const lx = Math.max(20, Math.min(520 - lblW, x1));
          const showLbl = si === 0 && (bw >= 10 || items.length <= 18) && lx >= lastLblEnd + 8;
          if (showLbl) lastLblEnd = lx + lblW;
          bodySvg += `<g>
            <title>${esc(t.name)} · ${esc(t.cls)}/${esc(t.fam)} · ${esc(t.chrom)}:${t.start.toLocaleString()}-${t.end.toLocaleString()} (${t.strand}) · ${bpLen.toLocaleString()} bp${segs.length > 1 ? ' · split by non-ref insertion' : ''}</title>
            <rect x="${x1.toFixed(1)}" y="${barY}" width="${bw.toFixed(1)}" height="8" rx="0.5" fill="${col}" opacity="0.86"/>
            ${showLbl ? `<text x="${lx.toFixed(1)}" y="${barY + 16}" font-size="7" font-family="Menlo,Consolas,monospace" fill="#4b5563">${esc(lblTxt)}</text>` : ''}
          </g>`;
        });
      });
      curY += 31;
    });
  }

  const axisY = curY + 6;
  const svgH = axisY + 20;
  let ticks = '';
  let carrierBandSvg = '';
  if (activeShift > 0) {
    carrierBandSvg = `<rect x="${xInsL.toFixed(1)}" y="16" width="${(xInsR - xInsL).toFixed(1)}" height="${(axisY - 16).toFixed(1)}" fill="#0b57a4" opacity="0.06"/>
      <line x1="${xInsL.toFixed(1)}" y1="16" x2="${xInsL.toFixed(1)}" y2="${axisY}" stroke="#0b57a4" stroke-width="0.9" stroke-dasharray="3,2" opacity="0.55"/>
      <line x1="${xInsR.toFixed(1)}" y1="16" x2="${xInsR.toFixed(1)}" y2="${axisY}" stroke="#0b57a4" stroke-width="0.9" stroke-dasharray="3,2" opacity="0.55"/>`;
    const fmtBp = bp => half < 15000 ? `${(bp / 1e6).toFixed(4)} Mb` : `${(bp / 1e6).toFixed(2)} Mb`;
    const midInsX = (xInsL + xInsR) / 2;
    const candTicks = [
      { x: 20, lbl: fmtBp(winStart), anc: 'start', col: '#6b6b6b', prio: 1 },
      { x: xOfDisp((insPos - winStart) * 0.5), lbl: fmtBp((winStart + insPos) * 0.5), anc: 'middle', col: '#6b6b6b', prio: 3 },
      { x: midInsX, lbl: `+${insBpFmt} ins`, anc: 'middle', col: '#0b57a4', prio: 0, bold: true },
      { x: xOfDisp((insPos - winStart) + activeShift + (winEnd - insPos) * 0.5), lbl: fmtBp((insPos + winEnd) * 0.5), anc: 'middle', col: '#6b6b6b', prio: 3 },
      { x: 520, lbl: fmtBp(winEnd), anc: 'end', col: '#6b6b6b', prio: 1 },
    ].sort((a, b) => a.prio - b.prio);
    const kept = [];
    candTicks.forEach(tk => {
      if (tk.x < 19 || tk.x > 521) return;
      if (kept.every(k => Math.abs(k.x - tk.x) >= 62)) kept.push(tk);
    });
    ticks = kept.map(tk => `${!tk.bold ? `<line x1="${tk.x.toFixed(1)}" y1="12" x2="${tk.x.toFixed(1)}" y2="${axisY}" stroke="#ebebeb" stroke-width="1"/>` : ''}
      <line x1="${tk.x.toFixed(1)}" y1="${axisY}" x2="${tk.x.toFixed(1)}" y2="${axisY + 4}" stroke="${tk.col}" stroke-width="1"/>
      <text x="${tk.x.toFixed(1)}" y="${axisY + 14}" text-anchor="${tk.anc}" font-size="8.2" ${tk.bold ? 'font-weight="700" ' : ''}font-family="Menlo,Consolas,monospace" fill="${tk.col}">${esc(tk.lbl)}</text>`).join('');
  } else {
    ticks = [0, 0.25, 0.5, 0.75, 1].map(f => {
      const x = 20 + f * 500;
      const bp = winStart + f * (winEnd - winStart);
      const tStr = half < 15000 ? `${(bp / 1e6).toFixed(4)} Mb` : `${(bp / 1e6).toFixed(2)} Mb`;
      const anc = f === 0 ? 'start' : (f === 1 ? 'end' : 'middle');
      return `<line x1="${x.toFixed(1)}" y1="12" x2="${x.toFixed(1)}" y2="${axisY}" stroke="#ebebeb" stroke-width="1"/>
        <line x1="${x.toFixed(1)}" y1="${axisY}" x2="${x.toFixed(1)}" y2="${axisY + 4}" stroke="#888888" stroke-width="1"/>
        <text x="${x.toFixed(1)}" y="${axisY + 14}" text-anchor="${anc}" font-size="8.5" font-family="Menlo,Consolas,monospace" fill="#6b6b6b">${tStr}</text>`;
    }).join('');
  }

  host.innerHTML = `<svg id="locus-track-svg" viewBox="0 0 540 ${svgH}" width="100%" style="display:block;cursor:grab;user-select:none;">
    ${ticks}
    ${carrierBandSvg}
    ${bodySvg}
    <line x1="20" y1="${axisY}" x2="520" y2="${axisY}" stroke="#9aa5b4" stroke-width="1"/>
  </svg>`;

  if (listEl) {
    const listRows = [];
    // Show GENCODE normal genes (highlighting 5'/3' UTR, CDS, or intron overlaps!)
    ucscGenes.slice(0, 6).forEach(g => {
      const ov = classifyGeneOverlap(g, curItem.start, curItem.end || curItem.start);
      const kb = Math.round((g.start - curItem.start) / 1000);
      const distLbl = ov ? `overlaps ${ov}` : `${kb > 0 ? '+' : ''}${kb} kb`;
      const ensUrl = `https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t=${encodeURIComponent(g.txId)}`;
      listRows.push(`<a class="near-item" href="${esc(ensUrl)}" target="_blank" rel="noopener" style="text-decoration:none;color:inherit;">
        <span><strong class="mono">${esc(g.sym)}</strong> <span class="note-line">· ${esc(g.geneType.replace(/_/g, ' '))} · ${esc(g.txId)} (${g.strand}) · ${g.exons.length} ex</span></span>
        <span class="mono note-line" style="white-space:nowrap;${ov ? 'color:var(--accent);font-weight:700;' : ''}">${esc(distLbl)}</span>
      </a>`);
    });
    nearPan.slice(0, 6).forEach(n => {
      const kb = Math.round((n.start - curItem.start) / 1000);
      const ov = n.end >= curItem.start && n.start <= (curItem.end || curItem.start);
      const distLbl = ov ? 'overlaps' : `${kb > 0 ? '+' : ''}${kb} kb`;
      const nEx2 = getRecordExons(n);
      const exTag = nEx2 && nEx2.length > 1 ? ` · ${nEx2.length} exons` : '';
      listRows.push(`<button class="near-item" onclick="openRecordSheet(DB.byUid['${esc(n.uid)}'])">
        <span><strong class="mono">${esc(n.name)}</strong> <span class="note-line">· ${esc(n.typeLabel)}${exTag} · ${esc(n.varLabel)}</span></span>
        <span class="mono note-line" style="white-space:nowrap;">${distLbl}</span>
      </button>`);
    });
    if (ucscRmskAll.length) {
      const cnts = { herv: 0, line: 0, alu: 0, sine: 0, sva: 0 };
      ucscRmskAll.forEach(t => { cnts[t.bucket]++; });
      const sumParts = rmskTrackDefs.filter(([k]) => cnts[k] > 0).map(([k, title]) => `${cnts[k]} ${title}`);
      if (sumParts.length) {
        listRows.push(`<div class="note-line" style="padding:6px 4px 0;font-size:12px;"><strong>RepeatMasker in window:</strong> ${esc(sumParts.join(' · '))}</div>`);
      }
    }
    listEl.innerHTML = listRows.length
      ? listRows.join('')
      : `<div class="note-line">No features in ${fmtWindowBp(half)}. Toggle tracks above or scroll out to widen the window.</div>`;
  }
}

let locusDragState = { active: false, startX: 0, startCenter: 0, card: null };
window.addEventListener('mousemove', e => {
  if (!locusDragState.active || !locusDragState.card) return;
  const rect = locusDragState.card.getBoundingClientRect();
  const dxFrac = (e.clientX - locusDragState.startX) / Math.max(200, rect.width);
  LOCUS_VIEW.center = Math.max(0, Math.round(locusDragState.startCenter - dxFrac * (2 * LOCUS_VIEW.half)));
  renderLocalLocusTrackInto();
});
window.addEventListener('mouseup', () => {
  if (locusDragState.active) {
    locusDragState.active = false;
    locusDragState.card = null;
    scheduleUcscNeighborhoodFetch();
  }
});

function initLocusTrackControls() {
  const card = document.getElementById('locus-track-card');
  if (!card || card._bound) return;
  card._bound = true;
  card.addEventListener('wheel', e => {
    e.preventDefault();
    const factor = e.deltaY < 0 ? 0.72 : 1.38;
    zoomLocusTrack(factor);
  }, { passive: false });

  card.addEventListener('mousedown', e => {
    if (e.target.closest('button, g, input, label, a')) return;
    locusDragState = { active: true, startX: e.clientX, startCenter: LOCUS_VIEW.center, card };
  });
  scheduleUcscNeighborhoodFetch(true);
}

function renderNearbyHtml(r) {
  if (isChm13OnlyRec(r)) {
    const hasG38 = r.kind === 'tandem_herv' && (r.raw?.grch38_n || 0) > 0;
    const lead = hasG38
      ? `T2T-CHM13-anchored locus (${esc(r.chm13 || `${r.chrom}:${r.start}-${r.end}`)}; GRCh38 carries ${r.raw.grch38_n} cop${r.raw.grch38_n === 1 ? 'y' : 'ies'} without lifted-over coordinates)`
      : `T2T-CHM13-only locus (${esc(r.chm13 || `${r.chrom}:${r.start}-${r.end}`)})`;
    return `<div class="sheet-sec"><h4>Nearby catalog elements</h4><p class="note-line">${lead}; GRCh38 neighborhood lookup and UCSC hg38 context tracks are omitted to avoid cross-assembly coordinate mismatch.</p></div>`;
  }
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
  const initHalf = Math.max(20000, Math.min(100000, Math.round(span * 2.2)));
  const center = Math.round((start + end) / 2);
  LOCUS_VIEW = { uid: r.uid, chrom, origCenter: center, center, half: initHalf, origHalf: initHalf };
  const toggleSpecs = [
    ['genes',   'Genes (GENCODE)', '#1e3a5f'],
    ['fire',    'Fiber-seq FIRE',  '#0f766e'],
    ['pandark', 'PanDarkDB',       '#1b7340'],
    ['herv',    'HERVs / LTRs',    '#9a5b13'],
    ['line',    'LINEs',           '#2f6d7a'],
    ['alu',     'Alu',             '#6b5b95'],
    ['sine',    'MIR / SINE',      '#8f6088'],
    ['sva',     'SVA / DNA',       '#b5543c'],
  ];
  const togglesHtml = toggleSpecs.map(([k, lbl, col]) =>
    `<label><input type="checkbox" ${LOCUS_TRACKS[k] ? 'checked' : ''} onchange="toggleLocusTrackLayer('${k}', this.checked)" /><span class="track-swatch" style="background:${col};"></span>${esc(lbl)}</label>`
  ).join('');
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
    <div class="track-toggles" aria-label="Neighborhood tracks"><strong>Tracks:</strong> ${togglesHtml}</div>
    <div id="locus-carrier-bar" class="fire-sub-toggles" aria-label="Carrier allele view toggle" style="display:none;"></div>
    <div id="locus-fire-subbar" class="fire-sub-toggles" aria-label="FIRE compendium lineages" style="display:none;"></div>
    <div id="locus-track-card" class="svg-flat" title="Scroll wheel to zoom · drag to pan">
      <div id="locus-track-svg-host"></div>
      <div style="display:flex;justify-content:space-between;align-items:baseline;gap:8px;margin-top:4px;flex-wrap:wrap;">
        <span class="note-line">Hover features for details · Click genes for Ensembl · Scroll to zoom, drag to pan</span>
        <span id="locus-ucsc-status" class="note-line" style="color:var(--accent);"></span>
      </div>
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
  if (r.fire || (r.chrom && r.chrom.startsWith('chr') && r.start > 0)) {
    add('Vollger, Stergachis et al. (HPRC Rel. 2 Fiber-seq FIRE chromatin atlas)', 'https://fiberseq.github.io/UCSC-Fiber-seq-hub/hub.txt');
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
  return `<div class="sheet-sec"><h4>Data sources &amp; references</h4>
    <ul class="ref-list">${refs.map(it =>
      `<li><a href="${esc(it.url)}" target="_blank" rel="noopener">${esc(it.label)} ${bi('box-arrow-up-right', 11)}</a></li>`
    ).join('')}</ul></div>`;
}

function renderCohortSummaryTable(r, linkedOrfs) {
  const x = r.raw || {};
  const cnv = r.cnv || null;
  const rawR7 = (r.kind === 'hml2' && x.r754) ? x.r754 : null;
  const r7ContradictsEmpty = Boolean(
    rawR7 && x.et === 'empty_site' &&
    !(rawR7.prv || rawR7.sltr || rawR7.mc || rawR7.delp || rawR7.rem || rawR7.frag) &&
    (x.np || 0) > 0
  );
  const r7 = r7ContradictsEmpty ? null : rawR7;
  if (!cnv?.el && !cnv?.kn && !r7) return '';
  const fmtR7Caller = (c) => {
    const s = String(c || '');
    if (/orf_analysis_rec8467\.py/i.test(s)) return 'KCON MSA ORF & structure refinement';
    if (/kcon_rec8467_dna_refined/i.test(s)) return 'KCON MSA DNA-refined caller';
    return s ? s.replace(/\.py\b/gi, '').replace(/_/g, ' ') : 'KCON MSA ORF caller';
  };
  const r7Block = r7 ? (() => {
    const sc = r7.sc || {};
    const accLbl = r7.acc === 'rec' ? 'Rec' : (r7.acc === 'np9' ? 'Np9' : 'Acc');
    const scN = sc.n || 0;
    const fmtFracPct = (num, den) => `${num ?? 0}/${den} (${den ? (((num ?? 0) / den) * 100).toFixed(1) : '0.0'}%)`;
    const fmtRt = (k, lbl) => `${lbl} <strong>${fmtFracPct(sc[k], scN)}</strong>`;
    const mcRt = r7.mc_rt && r7.mc_rt.n > 0 ? ` · Multi-copy haplotypes (any intact copy, n=${r7.mc_rt.n}): Gag ${fmtFracPct(r7.mc_rt.gag, r7.mc_rt.n)}, Pol ${fmtFracPct(r7.mc_rt.pol, r7.mc_rt.n)}, Env ${fmtFracPct(r7.mc_rt.env, r7.mc_rt.n)}` : '';
    const cpRt = r7.copy && r7.copy.n > 0 ? ` · Copy-level (n=${r7.copy.n} proviral copies): Gag ${fmtFracPct(r7.copy.gag, r7.copy.n)}, Pol ${fmtFracPct(r7.copy.pol, r7.copy.n)}, Env ${fmtFracPct(r7.copy.env, r7.copy.n)}` : '';
    const routesLine = (scN > 0 || mcRt || cpRt)
      ? `<p class="note-line" style="font-size:11.2px;margin:0;">${scN > 0 ? `Single-copy canonical coding routes (n=${scN} proviral haps): ${[fmtRt('gag', 'Gag'), fmtRt('gag_pro', 'Gag-Pro'), fmtRt('gag_pro_pol', 'Gag-Pro-Pol'), fmtRt('gag_pro_pol_env', 'Gag-Pro-Pol-Env'), fmtRt('pol', 'Pol'), fmtRt('env', 'Env'), fmtRt('acc', accLbl)].join(' &middot; ')}${(mcRt || cpRt) ? '' : '.'}` : ''}${scN > 0 ? mcRt + cpRt : (mcRt + cpRt).replace(/^ · /, '')}</p>`
      : '';
    return `<div style="margin-bottom:10px;padding:8px 10px;border:1px solid var(--line-soft);border-radius:6px;background:var(--bg-soft);">
      <div style="font-weight:600;font-size:12px;margin-bottom:4px;">754-haplotype HML-2 KCON caller (377 HPRC Rel. 2&ndash;3 donors &middot; ${esc(fmtR7Caller(r7.caller))})</div>
      <div class="table-surface" style="margin-bottom:6px;"><table>
        <thead><tr><th>Pre-integ</th><th>Solo-LTR</th><th title="Single-copy provirus haplotypes (excluding multi-copy)">Single-copy prv</th><th>Del-prov</th><th>Remnant</th><th>Frag</th><th>Multi-copy</th></tr></thead>
        <tbody><tr>
          <td class="mono">${r7.pre ?? 0}</td><td class="mono">${r7.sltr ?? 0}</td><td class="mono">${r7.prv ?? 0}</td>
          <td class="mono">${r7.delp ?? 0}</td><td class="mono">${r7.rem ?? 0}</td><td class="mono">${r7.frag ?? 0}</td>
          <td class="mono"><strong>${r7.mc ?? 0}</strong></td>
        </tr></tbody>
      </table></div>
      <div class="table-surface" style="margin-bottom:6px;"><table>
        <thead><tr><th title="Single-copy prv + multi-copy">Total prv-bearing</th><th>Called</th><th>Ambig</th><th>Err</th><th>Eligible</th><th>Max cp</th></tr></thead>
        <tbody><tr>
          <td class="mono"><strong>${(r7.prv ?? 0) + (r7.mc ?? 0)}</strong></td><td class="mono"><strong>${r7.kn ?? 0}</strong></td>
          <td class="mono">${r7.ambig ?? 0}</td><td class="mono">${r7.err ?? 0}</td>
          <td class="mono">${r7.el ?? 0}</td><td class="mono"><strong>${r7.max_cp ?? 0}</strong></td>
        </tr></tbody>
      </table></div>
      <p class="note-line" style="font-size:11.2px;margin:0 0 3px;">Single-copy prv excludes multi-copy haplotypes; total prv-bearing = single-copy prv + multi-copy.${x.prv != null && x.prv !== ((r7.prv ?? 0) + (r7.mc ?? 0)) ? ` Summary field lists ${x.prv} proviruses (754-hap KCON classifies ${r7.rem ?? 0} as remnant).` : ''}</p>
      ${routesLine}
    </div>`;
  })() : '';
  if (!cnv || !(cnv.el || cnv.kn)) {
    return `<details class="depth-details cohort-details" id="sec-cohort-counts" open>
      <summary>754-haplotype HML-2 KCON counts (377 donors)</summary>
      <div class="depth-details-body">${r7Block}</div>
    </details>`;
  }
  const rt = (r.kind === 'hml2' && x.routes) ? x.routes : null;
  const orfs = Array.isArray(linkedOrfs) ? linkedOrfs : [];

  const calledN = cnv.kn ?? 0;
  const eligibleN = cnv.el ?? calledN;
  const unkN = cnv.unk ?? Math.max(0, eligibleN - calledN);
  const chrUnit = r.chrom === 'chrX'
    ? 'chrX haplotypes'
    : (r.chrom === 'chrY'
      ? 'chrY haplotypes'
      : (r.chrom && /^chr\d+$/.test(r.chrom) ? 'autosomal haplotypes' : 'haplotypes'));
  const scopeNote = cnv.scope && cnv.scope !== 'physical_locus'
    ? ' Unlocalized record bucket.'
    : '';

  const orfRows = orfs.slice(0, 4).map(o => {
    const nh = getOrfVerifiedNh(o);
    const fl = formatOrfLabel(o, x.pt || '');
    const ftName = fl.title || o.ft;
    const resCell = nh != null
      ? `<strong>${o.n_int} of ${nh}</strong>`
      : `<span data-tip="${esc(getOrfWithheldNote(o))}"><strong>${o.n_int} intact</strong> <span class="note-line">(rate withheld)</span></span>`;
    let out = `<tr><th scope="row">${esc(ftName)} domain-survey call</th><td class="mono">${resCell}</td><td>Strict-ATG &ge;100 aa + Pfam-A (not necessarily canonical full length)</td></tr>`;
    if (o.n_res > 0) {
      const refAa = Number(o.ref_aa || 0);
      const ruleTxt = refAa > 0
        ? `Subset of preceding calls; &ge;1.15&times; ref and &ge;30 aa longer (${refAa} &rarr; &ge;${Math.max(refAa + 30, Math.ceil(refAa * 1.15))} aa)`
        : `Subset of preceding calls; GRCh38 ref = 0 aa (restored &ge;100 aa)`;
      out += `<tr><th scope="row">${esc(ftName)} restoration call</th><td class="mono"><strong>${o.n_res} of ${o.n_int}</strong></td><td>${ruleTxt}</td></tr>`;
    }
    return out;
  }).join('');

  const locHeading = (r.kind === 'hml2' && x.loc)
    ? formatHml2CanonicalShort(x.loc)
    : 'Locus';
  const s8Note = (x.routes_s8 && x.routes_s8.n && (!rt || x.routes_s8.n !== rt.n))
    ? ` Copy-level gag: <strong>${x.routes_s8.gag ?? 0}/${x.routes_s8.n} (${((x.routes_s8.gag ?? 0) / x.routes_s8.n * 100).toFixed(1)}%)</strong> proviral copies.`
    : '';
  const fragNote = (x.frag_routes && x.frag_routes.n && !rt)
    ? ` Fragment/remnant gag: <strong>${x.frag_routes.gag ?? 0}/${x.frag_routes.n} (${((x.frag_routes.gag ?? 0) / x.frag_routes.n * 100).toFixed(1)}%)</strong> fragment haplotypes.`
    : '';

  return `<details class="depth-details cohort-details" id="sec-cohort-counts"${r7 ? ' open' : ''}>
    <summary>Exact structural counts &amp; cohort comparison (${r7 ? '754-hap KCON vs. ' : ''}292- vs. 377-donor)</summary>
    <div class="depth-details-body">
      ${r7Block}
      <div style="font-weight:600;font-size:11.8px;margin-bottom:4px;">292-donor HML-2 structural series</div>
      <div class="table-surface" style="margin-bottom:6px;"><table>
        <thead><tr><th>Pre-integ</th><th>Solo-LTR</th><th>Provirus</th><th>Del-prov</th><th>Remnant</th><th>Int-frag</th><th>Multi-copy</th></tr></thead>
        <tbody><tr>
          <td class="mono">${cnv.pre}</td><td class="mono">${cnv.sltr}</td><td class="mono">${cnv.prv}</td>
          <td class="mono">${cnv.delp}</td><td class="mono">${cnv.rem}</td><td class="mono">${cnv.ifrag ?? 0}</td><td class="mono"><strong>${cnv.mc}</strong></td>
        </tr></tbody>
      </table></div>
      <div class="table-surface" style="margin-bottom:8px;"><table>
        <thead><tr><th>Called</th><th>Uncalled</th><th>Eligible</th><th>Max cp</th></tr></thead>
        <tbody><tr>
          <td class="mono"><strong>${calledN}</strong></td><td class="mono">${unkN}</td><td class="mono">${eligibleN}</td><td class="mono"><strong>${cnv.max_cp}</strong></td>
        </tr></tbody>
      </table></div>
      <p class="note-line" style="font-size:11.2px;margin:0 0 8px;">292 HPRC donors: Called ${calledN} + Uncalled ${unkN} = Eligible ${eligibleN} ${esc(chrUnit)}.${rt && rt.n ? ` Canonical gag ORF (single-copy provirus): <strong>${rt.gag ?? 0}/${rt.n} (${(((rt.gag ?? 0) / rt.n) * 100).toFixed(1)}%)</strong>.` : ''}${s8Note}${fragNote}${esc(scopeNote)}</p>
      ${orfRows ? `<table class="cohort-tbl">
        <colgroup><col style="width:32%" /><col style="width:20%" /><col style="width:48%" /></colgroup>
        <thead><tr><th>${esc(locHeading)} (377-donor scan)</th><th>Result</th><th>Calling rule</th></tr></thead>
        <tbody>${orfRows}</tbody>
      </table>
      <p class="note-line" style="font-size:11px;margin:4px 0 0;">Automated pan-TE <strong>Pfam domain-hit</strong> scan across 377 HPRC Rel. 2&ndash;3 donors (strict-ATG &ge;100 aa + Pfam-A; not canonical full-length frameshift routes).</p>` : ''}
    </div>
  </details>`;
}

function setPanSheetRecordActionsVisible(isRecord, allowDownload = false) {
  const cp = document.getElementById('sheet-copy-btn');
  const dlBtn = document.getElementById('sheet-export-btn');
  const ct = document.getElementById('sheet-cite-btn');
  if (cp) cp.style.display = isRecord ? 'inline-flex' : 'none';
  if (dlBtn) dlBtn.style.display = (isRecord || allowDownload) ? 'inline-flex' : 'none';
  if (ct) ct.style.display = isRecord ? 'inline-flex' : 'none';
  document.querySelectorAll('.pan-rec-sep').forEach(el => {
    el.style.display = isRecord ? 'inline' : 'none';
  });
}

async function copyPanCiteText(btn) {
  const pre = document.getElementById('pan-cite-pre');
  if (!pre) return;
  const ok = await copyTextSafe(pre.textContent || '');
  if (btn) {
    btn.textContent = ok ? 'Copied citation' : 'Copy failed — select text above';
    setTimeout(() => { btn.textContent = 'Copy citation'; }, 2200);
  }
}

function togglePanCiteBox() {
  const box = document.getElementById('sheet-cite-box');
  const r = DB.byUid[currentSheetUid];
  if (!box || !r) return;
  if (box.style.display !== 'none') { box.style.display = 'none'; return; }
  const url = `${window.location.origin}${window.location.pathname}#browse?uid=${encodeURIComponent(r.uid)}`;
  const manifestUrl = `${window.location.origin}${window.location.pathname.replace(/[^/]*$/, '')}data/manifest.json`;
  const coord = r.chrom && r.start ? `${r.chrom}:${r.start}-${r.end || r.start} (${r.strand || '.'})` : (r.chrom || 'unplaced');
  const asmLbl = isChm13OnlyRec(r) ? 'T2T-CHM13' : 'GRCh38';
  const txt = `PanDarkDB (build ${PAN_BUILD_DATE}, release ${PAN_RELEASE_ID}), record ${r.uid} (${r.name}, ${asmLbl} ${coord}). Source: ${r.origin || 'PanDarkDB catalog'}. URL: ${url}. Manifest: ${manifestUrl}. Worstell D., Coffin Lab, Tufts University.`;
  box.innerHTML = `<strong>Cite this record (build ${esc(PAN_RELEASE_ID)})</strong>
    <pre id="pan-cite-pre">${esc(txt)}</pre>
    <div class="link-bar">
      <button type="button" class="act-link" onclick="copyPanCiteText(this)">Copy citation</button>
      <span class="sep-dot">&middot;</span>
      <a class="act-link" href="data/manifest.json" target="_blank" rel="noopener">View manifest.json</a>
    </div>`;
  box.style.display = 'block';
}

function toggleDiagramZoom(btn) {
  const sec = btn?.closest('.sheet-sec');
  const wrap = sec?.querySelector('.svg-flat');
  if (!wrap) return;
  const on = wrap.classList.toggle('svg-zoomed');
  btn.textContent = on ? 'Fit diagram to width' : 'Full-size diagram (scroll)';
  btn.setAttribute('aria-pressed', on ? 'true' : 'false');
}

function buildDiagramTextEquivalent(r) {
  const x = r.raw || {};
  const parts = [`${r.name} (${r.typeLabel}${r.typeSub ? ', ' + r.typeSub : ''}).`];
  if (r.chrom && r.start > 0) parts.push(`${isChm13OnlyRec(r) ? 'T2T-CHM13' : 'GRCh38'} ${r.chrom}:${r.start.toLocaleString()}-${(r.end || r.start).toLocaleString()} (${r.strand || '.'}).`);
  const cnv = r.cnv;
  if (isUnlocalizedBucket(cnv, x)) {
    parts.push(`${PAN_UNLOC_MSG} Observed in ${cnv?.grp_obs ?? x.np ?? 0} haplotypes (${cnv?.mc ?? 0} with multiple records).`);
  } else if (cnv && (cnv.kn || cnv.el)) {
    parts.push(`292-donor structural counts: ${cnv.prv || 0} provirus, ${cnv.mc || 0} multi-copy, ${cnv.sltr || 0} solo-LTR, ${cnv.delp || 0} deleted provirus, ${cnv.rem || 0} remnant, ${cnv.ifrag || 0} internal fragment, ${cnv.pre || 0} pre-integration (${cnv.kn} called of ${cnv.el} eligible; ${cnv.unk || 0} uncalled).`);
  }
  const rt = x.routes || x.routes_all_prv || x.frag_routes || null;
  if (rt && rt.n) {
    const unit = x.routes ? 'single-copy provirus haps' : (x.routes_all_prv ? 'provirus-bearing haps' : 'fragment/remnant haps');
    parts.push(`Coding routes (${rt.n} ${unit}): Gag ${rt.gag || 0}/${rt.n}, Gag-Pro ${rt.gag_pro || 0}/${rt.n}, Gag-Pro-Pol ${rt.gag_pro_pol || 0}/${rt.n}, ${x.pt === 'Type 1' ? `T1 Env ${rt.t1_env || 0}/${rt.n}, Np9 ${rt.np9 || 0}/${rt.n}` : `Env ${rt.env || 0}/${rt.n}, Rec ${rt.rec || 0}/${rt.n}`}.`);
  } else if (r.how) {
    parts.push(r.how);
  }
  return parts.join(' ');
}

function wrapTopSchematicAccessible(html, r) {
  if (!html || !r) return html;
  const desc = buildDiagramTextEquivalent(r);
  const injected = html.replace(/<svg\b/, `<svg role="img" aria-label="${esc(desc)}"`);
  const controls = `<div class="diag-toolbar">
    <button type="button" class="act-link" aria-pressed="false" onclick="toggleDiagramZoom(this)">Full-size diagram (scroll)</button>
  </div>
  <details class="diag-text-equiv"><summary>Diagram text summary</summary><p>${esc(desc)}</p></details>`;
  const idx = injected.lastIndexOf('</div></div>');
  if (idx > 0) return injected.slice(0, idx) + '</div>' + controls + '</div>' + injected.slice(idx + 12);
  return injected + controls;
}

function openTeOrfDisambiguationSheet(legacyUid, hits) {
  currentSheetUid = '';
  setPanSheetRecordActionsVisible(false, false);
  const rows = hits.map(h => {
    const x = h.raw || {};
    const rate = fmtOrfPctText(x);
    const cnt = fmtOrfCount(x);
    return `<tr>
      <td class="mono">${esc(x.c)}:${(x.s || 0).toLocaleString()}&ndash;${(x.e || 0).toLocaleString()} (${esc(x.st || '.')})</td>
      <td class="mono">${esc(x.mod_aa)} aa (ref ${esc(x.ref_aa)} aa)</td>
      <td class="mono">${esc(rate)} <span class="sub">${esc(cnt)}</span></td>
      <td><button type="button" class="btn btn-sm" onclick="openRecordSheet(DB.byUid['${esc(h.uid)}'])">Open record</button></td>
    </tr>`;
  }).join('');
  const body = `<div class="sheet-sec">
    <p style="margin:0 0 10px;">The legacy identifier <code class="mono">${esc(legacyUid)}</code> matches <strong>${hits.length}</strong> distinct TE ORF records in this release. Choose the specific genomic interval below (each uses a unique durable identifier that includes coordinates and strand).</p>
    <div class="table-surface"><table>
      <thead><tr><th>GRCh38 interval</th><th>Length</th><th>Pfam ORF rate</th><th></th></tr></thead>
      <tbody>${rows}</tbody>
    </table></div>
  </div>`;
  openSheet('Select matching TE ORF record', `${hits.length} records share ${legacyUid}`, body);
}

function openMissingRecordSheet(uidParam) {
  currentSheetUid = '';
  setPanSheetRecordActionsVisible(false, false);
  const suffix = String(uidParam || '').includes(':') ? String(uidParam).split(':').slice(1).join(':') : String(uidParam || '');
  const alts = suffix ? Object.values(DB.byUid).filter(r => r.uid !== uidParam && (r.uid.endsWith(':' + suffix) || r.ensg === suffix || r.raw?.id === suffix || r.raw?.ensg === suffix)).slice(0, 5) : [];
  const altHtml = alts.length
    ? `<p style="margin:10px 0 6px;"><strong>Possible matching record${alts.length > 1 ? 's' : ''} under another prefix:</strong></p><ul class="ref-list">${alts.map(a => `<li><button type="button" class="act-link" onclick="openRecordSheet(DB.byUid['${esc(a.uid)}'])">${esc(a.name)} (<span class="mono">${esc(a.uid)}</span>)</button></li>`).join('')}</ul>`
    : '';
  const body = `<div class="sheet-sec">
    <h4>Record not found</h4>
    <p style="margin:0 0 8px;">No record in PanDarkDB (release <span class="mono">${esc(PAN_RELEASE_ID)}</span>) matches the requested identifier <code class="mono">${esc(uidParam)}</code>. The link may refer to a retired, deduplicated, or mistyped identifier.</p>
    ${altHtml}
    ${suffix ? `<div style="margin-top:12px;"><button type="button" class="btn btn-sm" onclick="closeSheet(false);document.getElementById('single-q').value='${esc(suffix)}';runHeaderSearch()">Search catalog for ${esc(suffix)}</button></div>` : ''}
  </div>`;
  openSheet('Record not found', uidParam, body);
}

function renderPolyTeLinksHtml(rawStr) {
  const s = String(rawStr || '').trim();
  if (!s) return '';
  return s.split(/;\s*/).filter(Boolean).map(part => {
    const m = part.match(/^(.+?)\s*\(([^()]+)\)\s*$/);
    if (m) {
      const idTok = m[2].trim();
      const rec = DB.byUid[`hml2:${idTok}`] || DB.byUid[`loc:${idTok}`] || DB.unified.find(u => (u.raw?.loc === idTok || u.raw?.id === idTok) && (u.kind === 'hml2' || u.kind === 'locus'));
      if (rec) {
        return `<button type="button" class="act-link" onclick="openRecordSheet(DB.byUid['${esc(rec.uid)}'])">${esc(rec.name)}</button> <span class="note-line">(${esc(idTok)})</span>`;
      }
    }
    return `<strong>${esc(humanizePolyTeText(part))}</strong>`;
  }).join('<span class="sep-dot"> &middot; </span>');
}

function renderTxFusionSection(r) {
  const tf = r?.raw?.tx_fusion;
  if (!tf) return '';
  const partner = tf.partner_uid ? DB.byUid[tf.partner_uid] : null;
  const partnerBtn = partner
    ? `<button type="button" class="act-link" onclick="openRecordSheet(DB.byUid['${esc(partner.uid)}'])">Open ${esc(tf.partner_label || partner.name)} &rarr;</button>`
    : (tf.partner_label ? `<span class="mono">${esc(tf.partner_label)}</span>` : '');
  const jRows = Array.isArray(tf.junctions) ? tf.junctions.map(j => `<tr>
    <td><strong>${esc(j.route)}</strong><div class="note-line mono" style="font-size:11px;">${esc(j.intron)}</div></td>
    <td class="mono" style="font-size:11px;">${esc(j.tx || '—')}</td>
    <td style="font-size:11.5px;">${esc(j.tcga_ge3 || '—')}</td>
    <td style="font-size:11.5px;">${esc(j.gtex_ge3 || '—')}</td>
    <td style="font-size:11.5px;">${esc(j.kidney_12 || '—')}</td>
  </tr>`).join('') : '';
  const citeHtml = tf.doi
    ? `<a class="act-link" href="https://doi.org/${encodeURIComponent(tf.doi)}" target="_blank" rel="noopener">${esc(tf.citation || tf.doi)} ${bi('box-arrow-up-right', 10)}</a>`
    : (tf.citation ? esc(tf.citation) : '');
  return `<div class="sheet-sec"><h4>Chimeric / host-driven splicing</h4>
    <div class="tx-fusion-box">
      <p style="margin:0 0 6px;">${esc(String(tf.summary || '').replace(/\bprotein_coding\b/g, 'protein-coding'))}</p>
      <div class="link-bar" style="font-size:12px;">
        ${partnerBtn}${partnerBtn && citeHtml ? '<span class="sep-dot">&middot;</span>' : ''}${citeHtml}
      </div>
    </div>
    ${jRows ? `<div class="table-surface"><table>
      <thead><tr><th>Splice route &amp; intron (GRCh38)</th><th>GENCODE v50 transcript</th><th>TCGA (&ge;3 reads)</th><th>GTEx v8 (&ge;3 reads)</th><th>Kidney 12-sample</th></tr></thead>
      <tbody>${jRows}</tbody>
    </table></div>
    <p class="note-line" style="font-size:11px;margin-top:4px;">Junction counts from recount3 (28,858 GTEx v8 + TCGA samples) and STAR 2.7.11b on 12 public normal kidney RNA-seq runs.</p>` : ''}
  </div>`;
}

function formatTandemClass(cls) {
  return ({
    SINGLE_TO_TANDEM_POLYMORPHIC: 'Single-to-tandem (poly)',
    TRUE_DIRECT_TANDEM_POLYMORPHIC: 'Direct tandem array (poly)',
    TRUE_DIRECT_TANDEM_FIXED: 'Direct tandem array (fixed)',
    SEGDUP_ARRAY_POLYMORPHIC: 'Segdup array (poly)',
    SEGDUP_ARRAY_FIXED: 'Segdup array (fixed)',
  })[cls] || String(cls || '').replace(/_/g, ' ');
}

function renderTandemArrayTracksSvg(t, prof) {
  if (!t) return '';
  const isChm = t.ref_build === 'CHM13';
  const refLabel = isChm ? 'T2T-CHM13' : 'GRCh38';
  const refArchStr = (isChm ? t.chm13_arch : t.grch38_arch) || t.grch38_arch || t.chm13_arch || '';
  const refN = isChm ? (t.chm13_n || 0) : (t.grch38_n || 0);
  const archEntries = String(t.arch_dist || '').split(',').filter(Boolean).map(tok => {
    const idx = tok.lastIndexOf(':');
    const a = idx > 0 ? tok.slice(0, idx) : tok;
    const cnt = idx > 0 ? (parseInt(tok.slice(idx + 1), 10) || 0) : 0;
    const nI = a === 'EMPTY' ? 0 : a.split('-').filter(x => x === 'I').length;
    return { a, cnt, nI };
  });
  const countMap = {};
  String(t.copy_num_dist || '').split(',').filter(Boolean).forEach(tok => {
    const [k, v] = tok.split(':');
    countMap[k.replace(/^n/, '')] = parseInt(v, 10) || 0;
  });
  const pickArchForN = (n) => {
    if (n <= 0) {
      const hitZero = archEntries.find(e => e.nI === 0 && e.a && /^L(-L)*$/.test(e.a));
      if (hitZero) return { a: hitZero.a, exact: true };
      const hasNoTgt = archEntries.some(e => e.nI === 0 && e.a === 'NO_TARGET_HERV');
      return { a: 'EMPTY', exact: true, noTarget: hasNoTgt };
    }
    const hit = archEntries.find(e => e.nI === n);
    if (hit) return { a: hit.a, exact: true };
    if (refArchStr.startsWith('L-I-L')) return { a: 'L' + '-I-L'.repeat(n), exact: false };
    return { a: Array(n).fill('I').join('-'), exact: false };
  };

  const p = prof || ((typeof DB !== 'undefined' && DB?.consProfiles?.loci?.[t.locus_id]) || null);
  const taMinLtrBp = p?.ta?.min?.ltr_bp || 0;
  const copWord = n => `${n} cop${n === 1 ? 'y' : 'ies'}`;
  const tracks = [];
  if (refArchStr) {
    tracks.push({ lbl: `${refLabel} (${copWord(refN)})`, sub: `${(t.ref_span_bp || 0).toLocaleString()} bp`, arch: refArchStr, n: refN, span: t.ref_span_bp || 0 });
  }
  const altRefArch = isChm ? t.grch38_arch : t.chm13_arch;
  const altRefN = isChm ? t.grch38_n : t.chm13_n;
  if (altRefArch && altRefN >= 0 && altRefArch !== refArchStr) {
    tracks.push({ lbl: `${isChm ? 'GRCh38' : 'T2T-CHM13'} (${copWord(altRefN)})`, sub: '', arch: altRefArch, n: altRefN, span: 0 });
  }
  const hapTot = t.n_hprc_ok || 0;
  const fmtHapCnt = c => c ? `${c} hap${c === 1 ? '' : 's'}${hapTot ? ` (${((c / hapTot) * 100).toFixed(1)}%)` : ''} · ` : '';
  if ((t.max_n_units || 0) > refN) {
    const mx = pickArchForN(t.max_n_units);
    const c = countMap[String(t.max_n_units)];
    tracks.push({ lbl: `Longest HPRC allele (${copWord(t.max_n_units)})`, sub: `${fmtHapCnt(c)}${t.max_span_bp ? t.max_span_bp.toLocaleString() + ' bp' : ''}${mx.exact ? '' : ' · inferred chain'}`, arch: mx.a, n: t.max_n_units, span: t.max_span_bp || 0 });
  }
  if ((t.min_n_units ?? refN) < refN) {
    const mn = pickArchForN(t.min_n_units);
    const c = countMap[String(t.min_n_units)];
    const isMinSolo = t.min_n_units === 0 && /^L(-L)*$/.test(mn.a);
    const mnLbl = isMinSolo ? 'solo-LTR' : (t.min_n_units === 0 && mn.a === 'EMPTY' ? (mn.noTarget ? 'no target HERV' : 'empty / del') : copWord(t.min_n_units));
    const minSpanSafe = Math.max(0, t.min_span_bp || 0);
    const minSpanStr = t.min_span_bp != null
      ? (isMinSolo && taMinLtrBp >= 200 && minSpanSafe < taMinLtrBp * 0.5 ? `${taMinLtrBp.toLocaleString()} bp LTR` : `${minSpanSafe.toLocaleString()} bp`)
      : '';
    tracks.push({ lbl: `Shortest HPRC allele (${mnLbl})`, sub: `${fmtHapCnt(c)}${minSpanStr}`, arch: mn.a, n: t.min_n_units, span: minSpanSafe, noTarget: Boolean(mn.noTarget) });
  }
  if (!tracks.length) return '';

  const taRef = p?.ta?.ref || p?.ta?.chm || null;
  const isSegdup = /SEGDUP/i.test(t.classification || '') || (taRef && taRef.other_bp >= 4000 && (taRef.n || refN) >= 2 && !/L-I-L-I-L/.test(refArchStr));
  // Compute per-step delta in non-HERV/other DNA for segdup composite monomers strictly from validated alleles
  const taMaxRaw = p?.ta?.max || null;
  const taMax = (taMaxRaw
    && taMaxRaw.n <= (t.max_n_units || 0)
    && (!t.max_span_bp || (taMaxRaw.span || 0) <= t.max_span_bp * 1.15)
    && ((countMap[String(taMaxRaw.n)] || 0) > 0 || (taMaxRaw.haps || 0) > 0))
    ? taMaxRaw
    : null;
  let spacerBp = 0;
  let stepBp = 0;
  if (isSegdup && taRef && taMax && taMax.n > taRef.n) {
    const dn = taMax.n - taRef.n;
    spacerBp = Math.max(0, Math.round(((taMax.other_bp || 0) - (taRef.other_bp || 0)) / dn));
    stepBp = Math.max(0, Math.round(((taMax.span || 0) - (taRef.span || 0)) / dn));
  } else if (isSegdup && taRef && (taRef.n || refN) >= 2) {
    spacerBp = Math.max(0, Math.round((taRef.other_bp || 0) / Math.max(1, (taRef.n || refN) - 1)));
  }
  const refSpacerBp = (isSegdup && taRef && (taRef.n || refN) >= 2)
    ? Math.max(0, Math.round((taRef.other_bp || 0) / Math.max(1, (taRef.n || refN) - 1)))
    : spacerBp;
  const fmtSpacerLbl = bpVal => bpVal >= 1000 ? `~${(bpVal / 1000).toFixed(bpVal >= 10000 ? 0 : 1)}kb` : (bpVal >= 100 ? `~${bpVal}bp` : '');
  const spacerLbl = fmtSpacerLbl(spacerBp);
  const ltrName = p?.l5?.[0] || p?.l3?.[0] || 'LTR';
  const copyName = `${String(t.subfamily || t.clade || 'HERV').replace(/-int$/i, '')} ${isSegdup ? 'region' : 'provirus'}`;
  const hasLtr = tracks.some(tr => tr.arch.includes('L'));

  const weightOf = tr => {
    if (tr.arch === 'EMPTY') return 2;
    const toks = tr.arch.split('-').filter(Boolean);
    const base = toks.reduce((s, tok) => s + (tok === 'I' ? 3 : 1), 0);
    return base + (isSegdup ? Math.max(0, (tr.n || 1) - 1) * 1.6 : 0);
  };
  const maxW = Math.max(...tracks.map(weightOf), 5);
  const plotX = 148, plotW = 384, rowH = 30, topY = 6;
  const svgH = topY + tracks.length * rowH + 4;

  const rowSvg = tracks.map((tr, ti) => {
    const y = topY + ti * rowH;
    let body = '';
    if (tr.arch === 'EMPTY') {
      const ew = tr.noTarget ? 88 : 78;
      body = `<rect x="${plotX}" y="${y + 2}" width="${ew}" height="16" rx="1" fill="#fff5f5" stroke="#b91c1c" stroke-dasharray="3,2"/><text x="${plotX + ew / 2}" y="${y + 13}" text-anchor="middle" font-size="7.4" fill="#991b1b">${tr.noTarget ? 'No target HERV' : 'Empty / deleted'}</text>`;
    } else {
      const toks = tr.arch.split('-').filter(Boolean);
      const scale = plotW / maxW;
      let cx = plotX;
      let iSeen = 0;
      const pieces = [];
      toks.forEach((tok, idx) => {
        // For segdup arrays, insert an explicit dashed genomic/other-TE spacer between EVERY repeat copy (including after a 3' LTR remnant in L-I-L-I-L monomers like TH_002)
        const needSegSpacer = isSegdup && tok === 'I' && iSeen > 0;
        if (needSegSpacer) {
          const gw = Math.max(6, 1.6 * scale);
          const trSpacerBp = (tr.span > 0 && tr.n >= 2 && spacerBp > tr.span / Math.max(1, tr.n - 1))
            ? refSpacerBp
            : spacerBp;
          const trSpacerLbl = fmtSpacerLbl(trSpacerBp);
          pieces.push(`<line x1="${cx.toFixed(1)}" y1="${y + 10}" x2="${(cx + gw).toFixed(1)}" y2="${y + 10}" stroke="#64748b" stroke-width="1.2" stroke-dasharray="2.5,2"/>`);
          if (trSpacerLbl && gw >= 16) {
            pieces.push(`<text x="${(cx + gw / 2).toFixed(1)}" y="${y + 7.5}" text-anchor="middle" font-size="5.4" fill="#475569">${trSpacerLbl}</text>`);
          }
          cx += gw;
        }
        const bw = Math.max(2, (tok === 'I' ? 3 : 1) * scale);
        // All homologous repeat copies share the exact same color (no artificial "expanded copy" color)
        const fill = tok === 'I' ? '#2b5b84' : '#334155';
        if (tok === 'I') iSeen++;
        pieces.push(`<rect x="${cx.toFixed(1)}" y="${y + 2}" width="${Math.max(1.5, bw - 0.6).toFixed(1)}" height="16" rx="0.8" fill="${fill}"/>`);
        if (tok === 'I' && bw >= 16) {
          pieces.push(`<text x="${(cx + bw / 2).toFixed(1)}" y="${y + 13}" text-anchor="middle" font-size="7.1" font-weight="600" fill="#ffffff">${iSeen}</text>`);
        } else if (tok === 'L' && bw >= 11) {
          pieces.push(`<text x="${(cx + bw / 2).toFixed(1)}" y="${y + 12.8}" text-anchor="middle" font-size="6.1" fill="#ffffff">LTR</text>`);
        }
        cx += bw;
      });
      body = pieces.join('');
    }
    return `<g>
      <text x="2" y="${y + 11}" font-size="7.9" font-weight="700" fill="#1a1a1a">${esc(tr.lbl)}</text>
      ${tr.sub ? `<text x="2" y="${y + 20}" font-size="6.6" fill="#5c5c5c">${esc(tr.sub)}</text>` : ''}
      ${body}
    </g>`;
  }).join('');

  const hasSharedLtr = tracks.some(tr => /I-L-I/.test(tr.arch || ''));
  const hasAdjLtr = /L-L/.test(refArchStr || '') || tracks.some(tr => /L-L/.test(tr.arch || ''));
  const kindWord = isSegdup
    ? 'composite segmental-duplication repeat (not a shared-LTR provirus)'
    : (hasAdjLtr
      ? 'adjacent-LTR tandem repeat array (2-LTR units)'
      : (hasSharedLtr ? 'shared-LTR tandem repeat array' : 'direct tandem repeat array'));
  const copyRangeTxt = t.min_n_units === t.max_n_units ? `${t.min_n_units} cop${t.min_n_units === 1 ? 'y' : 'ies'}` : `${t.min_n_units}–${t.max_n_units} copies`;
  const hdrSub = `${esc(copyName)} · ${kindWord} · ${copyRangeTxt}${isSegdup && stepBp ? ` (+${(stepBp / 1000).toFixed(2)} kb/copy` + (spacerLbl ? `, incl. ${spacerLbl} flanking/other-TE DNA)` : ')') : (isSegdup && spacerLbl ? ` · ${spacerLbl} intervening DNA` : '')}`;
  const legHtml = `<div class="note-line" style="display:flex;flex-wrap:wrap;gap:6px 14px;align-items:center;font-size:10.8px;color:#475569;margin-top:4px;">
    ${hasLtr ? `<span><span style="display:inline-block;width:10px;height:8px;background:#334155;border-radius:1px;vertical-align:-1px;margin-right:4px;"></span>${esc(ltrName)}</span>` : ''}
    <span><span style="display:inline-block;width:13px;height:8px;background:#2b5b84;border-radius:1px;vertical-align:-1px;margin-right:4px;"></span>${esc(copyName)} (numbered ${t.strand === '-' ? "3'&rarr;5' genomic" : "5'&rarr;3'"}; all copies homologous)</span>
    ${isSegdup ? `<span><span style="display:inline-block;width:18px;border-top:2px dashed #64748b;vertical-align:3px;margin-right:4px;"></span>Intervening genomic DNA</span>` : ''}
    ${t.raw_read_ver?.status === 'ont_r10_confirmed' ? `<span style="color:#1b6b3a;font-weight:700;">&#10003; ONT R10 verified</span>` : ''}
  </div>`;
  return `<div class="sheet-sec"><h4>Multi-copy repeat alleles across ${t.n_hprc_ok} HPRC haplotypes (${esc(t.clade || t.subfamily)})</h4>
    <div class="svg-flat"><div class="note-line" style="font-size:11px;font-weight:600;color:#475569;margin:0 0 3px;line-height:1.35;">${hdrSub}</div><svg viewBox="0 0 540 ${svgH}" width="100%" style="display:block;">
      ${rowSvg}
    </svg>${legHtml}</div></div>`;
}

function renderTandemSchematicSvg(r) {
  const t = r?.raw;
  if (!t) return '';
  const prof = (typeof DB !== 'undefined' && DB?.consProfiles?.loci?.[t.locus_id]) || null;
  const isChm = t.ref_build === 'CHM13';
  const copyName = `${String(t.subfamily || t.clade || 'HERV').replace(/-int$/i, '')} provirus`;
  const refArch = (isChm ? t.chm13_arch : t.grch38_arch) || t.grch38_arch || t.chm13_arch || '';
  const copyRangeHyphen = t.min_n_units === t.max_n_units ? `${t.min_n_units}-copy` : `${t.min_n_units}–${t.max_n_units}-copy`;
  const isMinusT = t.strand === '-';
  const hasLeftL = /(?:^|-)L-I(?:-|$)/.test(refArch) || /^L(?:-|$)/.test(refArch);
  const hasRightL = /(?:^|-)I-L(?:-|$)/.test(refArch) || /(?:^|-)L$/.test(refArch);
  const refSpanBp = Number(t.ref_span_bp) || 0;
  const refCopyN = Number(isChm ? t.chm13_n : t.grch38_n) || Number(t.grch38_n) || 0;
  const profSpanBp = (prof && prof.ps > 0 && prof.pe > prof.ps) ? (prof.pe - prof.ps + 1) : 0;
  const profSpansArray = Boolean(refCopyN >= 2 && refSpanBp > 0 && profSpanBp >= refSpanBp * 0.9);
  const panelA = (prof && Array.isArray(prof.cov) && prof.cov.length)
    ? renderTeConsensusSchematicSvg(r, prof, [], null, {
        isTandemUnit: true,
        isChm,
        chrom: t.chrom,
        allowZoom: !isChm,
        tandemRefSpan: refSpanBp,
        tandemRefN: refCopyN,
        catLtr5: (isMinusT ? hasRightL : hasLeftL) ? 'LTR' : '',
        catLtr3: (isMinusT ? hasLeftL : hasRightL) ? 'LTR' : '',
        heading: profSpansArray
          ? `Consensus projection across repeat locus (${esc(copyName)})`
          : `Single repeat copy architecture (${esc(copyName)})`,
        subtitleExtra: profSpansArray
          ? `consensus projection of ${copyRangeHyphen} array`
          : `1 representative copy of ${copyRangeHyphen} array`,
      })
    : '';
  const panelB = renderTandemArrayTracksSvg(t, prof);
  return panelA + panelB;
}

function renderTandem754Section(t) {
  if (!t) return '';
  const distPairs = String(t.copy_num_dist || '').split(',').filter(Boolean).map(tok => {
    const [k, v] = tok.split(':');
    return [k.replace(/^n/, ''), Number(v) || 0];
  });
  const tot = distPairs.reduce((a, [, v]) => a + v, 0) || t.n_hprc_ok || 1;
  const maxV = Math.max(...distPairs.map(([, v]) => v), 1);
  const bars = distPairs.map(([cp, cnt]) => {
    const pct = ((cnt / tot) * 100).toFixed(1);
    const w = Math.max(1.5, (cnt / maxV) * 100);
    const isRef = String(cp) === String(t.grch38_n);
    const col = isRef ? '#475569' : '#0b57a4';
    return `<div class="bar-row" style="grid-template-columns:68px 1fr 96px;"><span><i class="prob-swatch" style="background:${col};margin-right:5px;vertical-align:-1px;"></i>${esc(cp)} cop${cp === '1' ? 'y' : 'ies'}${isRef ? ' *' : ''}</span><div class="bar-track"><div class="bar-fill" style="width:${w.toFixed(1)}%;background:${col};"></div></div><span style="text-align:right;">${cnt} · ${pct}%</span></div>`;
  }).join('');
  const ver = t.raw_read_ver;
  const verHtml = ver
    ? `<div class="tandem-ver-badge ${ver.status === 'ont_r10_confirmed' ? 'is-ok' : 'is-pending'}">${ver.status === 'ont_r10_confirmed' ? '&#10003; Raw ONT R10 spanning reads verified' : 'QUAAK flank CN=1 (awaiting R3 QC BAM)'}</div><p class="note-line" style="font-size:11.8px;margin:0 0 8px;">${esc(ver.note)}</p>`
    : '';
  const ex = t.expr_rc3;
  const tandemTierMap = {
    CANCER_SPECIFIC_STRICT: 'Cancer-specific',
    CANCER_ENRICHED: 'Cancer-enriched',
    CANCER_TESTIS_OR_PIT: 'Cancer-testis / pituitary',
    TESTIS_SPECIFIC: 'Testis-specific',
    TISSUE_ENRICHED: 'Tissue-enriched',
    BROAD_SOMATIC: 'Broad somatic',
    LOW: 'Low / silent',
  };
  const fmtPopRatioList = s => String(s || '').split(',').map(tok => tok.trim()).filter(Boolean).map(tok => {
    const m = tok.match(/^([A-Za-z]+):(\d+)\/(\d+)$/);
    if (!m) return tok;
    return `${m[1]}: ${m[2]}/${m[3]} (${fmtRatioPct(m[2], m[3])})`;
  }).join(' · ');
  const cnRangeStr = t.min_n_units === t.max_n_units ? `n = ${t.min_n_units}` : `n = ${t.min_n_units}–${t.max_n_units}`;
  const nExp = t.n_expanded_haps || 0, nCon = t.n_contracted_haps || 0, nOkT = t.n_hprc_ok || 0;
  const grchNStr = t.grch38_n >= 0 ? t.grch38_n : 'unplaced';
  const chmNStr = t.chm13_n >= 0 ? t.chm13_n : 'not resolved';
  const exTumTpm = ex ? Number(ex.max_tum_med_tpm || 0) : 0;
  const exTierLbl = ex?.best_tier ? (tandemTierMap[ex.best_tier] || String(ex.best_tier).replace(/_/g, ' ')) : '';
  return `<div class="sheet-sec"><h4>754-haplotype tandem array resolution (RM 4.2.4)</h4>
    ${verHtml}
    <dl class="kv" style="margin-bottom:10px;">
      <dt>Tandem locus ID</dt><dd><span class="mono">${esc(t.locus_id)}</span> · ${esc(formatTandemClass(t.classification))}</dd>
      <dt>Copy-number range</dt><dd><strong>${cnRangeStr}</strong> (GRCh38 = ${grchNStr}, CHM13 = ${chmNStr}) across ${nOkT} callable HPRC haplotypes</dd>
      <dt>Allele span</dt><dd class="mono">${(() => {
        const minSp = Math.max(0, t.min_span_bp || 0);
        const maxSp = Math.max(0, t.max_span_bp || 0);
        const taMin = (typeof DB !== 'undefined' && DB?.consProfiles?.loci?.[t.locus_id]?.ta?.min) || null;
        const note = (t.min_n_units === 0 && taMin && /^L(-L)*$/.test(taMin.arch || '') && (taMin.ltr_bp || 0) >= 200 && minSp < taMin.ltr_bp * 0.5)
          ? ` (anchor span; ${taMin.ltr_bp.toLocaleString()} bp solo-LTR extends into flank margin)`
          : '';
        return `${minSp.toLocaleString()}–${maxSp.toLocaleString()} bp${note}`;
      })()}</dd>
      <dt>Alt CN frequency</dt><dd><strong>${(tandemAltFrac(t) * 100).toFixed(2)}%</strong> (${nExp} expanded${nOkT && nExp ? ` [${fmtRatioPct(nExp, nOkT)}]` : ''}, ${nCon} contracted${nOkT && nCon ? ` [${fmtRatioPct(nCon, nOkT)}]` : ''})</dd>
      ${t.exp_by_pop ? `<dt>Expanded by pop</dt><dd class="mono" style="font-size:12px;">${esc(fmtPopRatioList(t.exp_by_pop))}</dd>` : ''}
      ${t.con_by_pop ? `<dt>Contracted by pop</dt><dd class="mono" style="font-size:12px;">${esc(fmtPopRatioList(t.con_by_pop))}</dd>` : ''}
      ${t.ref_tsd ? `<dt>Outer TSD &amp; LTR div</dt><dd class="mono">${esc(t.ref_tsd)} (${(t.ref_tsd_mm ?? 0) === 0 ? 'exact, 0 mismatches' : `${t.ref_tsd_mm} mismatch${t.ref_tsd_mm === 1 ? '' : 'es'}`})${t.ref_outer_ltr_div != null ? ` · outer LTR div ${t.ref_outer_ltr_div}%` : ''}</dd>` : ''}
      ${t.max_unit_orf_aa ? `<dt>Max unit ORF</dt><dd>${t.max_unit_orf_aa} aa</dd>` : ''}
      ${ex ? `<dt>recount3 TPM</dt><dd>${exTierLbl ? `<strong>${esc(exTierLbl)}</strong> · ` : ''}top tumor median <strong>${exTumTpm.toFixed(2)} TPM</strong>${exTumTpm >= 0.005 && ex.top_tum_grp ? ` (${esc(ex.top_tum_grp)})` : ''} · somatic max ${Number(ex.max_som_med_tpm || 0).toFixed(2)} TPM${ex.overlap_genes?.length ? ` · overlaps ${linkifyPanBio(ex.overlap_genes.join(', '))}` : ''}<span class="sub">STAR coverage TPM.</span></dd>` : ''}
    </dl>
    ${bars}
    <p class="note-line" style="font-size:11px;margin-top:4px;">* GRCh38 reference copy count.</p>
  </div>`;
}

function openRecordSheet(r, pushUrl = true, navOpts = null) {
  if (!r) return;
  const needsDetail = r.kind === 'hml2' || r.kind === 'locus' || r.kind === 'tandem_herv' || r.kind === 'sololtr' || r.kind === 'teorf';
  if (needsDetail && !detailDataLoaded && !navOpts?._skipDetailWait) {
    return ensureDetailData().then(() => openRecordSheet(DB.byUid[r.uid] || r, pushUrl, { ...(navOpts || {}), _skipDetailWait: true }));
  }
  const openedOnBootstrap = catalogBootstrapOnly;
  getRecordExons(r);
  const sheetEl = document.getElementById('sheet');
  const nextTitle = (r.kind === 'hml2' && r.raw?.loc)
    ? `HML-2 ${formatHml2CanonicalShort(r.raw.loc)}${r.raw.alias ? ' (' + r.raw.alias + ')' : ''}`
    : r.name;
  if (sheetEl?.classList.contains('open') && currentSheetEntry && !navOpts?.fromBack && !navOpts?.resetHistory) {
    const isSame = currentSheetEntry.mode === 'record' && currentSheetEntry.uid === r.uid;
    if (!isSame) {
      sheetHistory.push(currentSheetEntry);
      if (sheetHistory.length > 25) sheetHistory.shift();
    }
  } else if (navOpts?.resetHistory) {
    sheetHistory = [];
  }
  currentSheetEntry = { mode: 'record', uid: r.uid, title: nextTitle };
  currentSheetUid = r.uid;
  setPanSheetRecordActionsVisible(true, true);
  const copyBtn = document.getElementById('sheet-copy-btn');
  if (copyBtn) copyBtn.textContent = 'Copy link';

  const x = r.raw;
  const topLinkedOrfs = (r.kind === 'hml2' || r.kind === 'locus') ? (DB.orfsByLocus[x.id] || []) : [];
  const topL1 = (r.kind === 'locus' && (r.cat === 'line1' || x.cls === 'NonLTR_Retrotransposon_LINE1')) ? (r.l1 || DB.l1ByLocus[x.id]) : null;
  let topSchematic = '';
  let body = renderWhatVariesHere(r, topLinkedOrfs, topL1);
  const cohortToggle = renderCohortSummaryTable(r, topLinkedOrfs);
  if (cohortToggle) body += cohortToggle;
  body += `<div class="sheet-sec"><h4>Summary &amp; Provenance</h4><p style="margin:0 0 12px;font-size:13.5px;">${statusDot(r.varTier, r.varLabel)} — ${esc(r.how)}</p>`;

  const fmtSt = (s) => (s && s !== '.') ? ` ${esc(s)}` : '';
  const fmtCoord = (c, s, e) => `${esc(c)}:${Number(s || 0).toLocaleString()}${e && Number(e) !== Number(s) ? `–${Number(e).toLocaleString()}` : ''}`;

  if (r.kind === 'mei') {
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${fmtCoord(x.c, x.s, x.e)}${fmtSt(x.st)}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Element &amp; length</dt><dd><strong>${esc(x.sub)}</strong> · ${esc(x.cls === 'LINE1' ? 'LINE-1' : x.cls)} · ${x.len.toLocaleString()} bp</dd>
      <dt>Reference status</dt><dd>${x.src === 'NONREF' ? 'Non-reference insertion absent from GRCh38' : 'Present in GRCh38, polymorphically absent in humans'}</dd>
      <dt>Allele frequency</dt><dd>${((exactFreq(x.np, x.nh, x.af) ?? 0) * 100).toFixed(1)}% · ${x.np}/${x.nh} haplotypes · Fst ${x.fst ?? 0}</dd>
      ${formatTsdKvRow(r)}
      ${x.tail ? `<dt>Poly-A/T tail</dt><dd>${esc(String(x.tail)
        .replace(/^No Tail Type$/i, 'No poly-A/T tail detected')
        .replace(/^A-Tail\* and T-Tail$/i, 'A-tail (strand-matched) and T-tail')
        .replace(/^A-Tail and T-Tail\*$/i, 'A-tail and T-tail (strand-matched)')
        .replace(/^A-Tail$/i, 'A-tail')
        .replace(/^T-Tail$/i, 'T-tail'))}</dd>` : ''}
    </dl></div>`;
    topSchematic = renderMeiOrSoloSchematicSvg(r);
    body += popBars(
      x.afr, x.amr, x.eas, x.eur, x.sas, false, 'HGSVC3',
      x.src === 'NONREF' ? `Non-ref ${x.sub} insertion presence` : `GRCh38 ${x.sub} allele retention`,
      `% of ${x.nh} phased HGSVC3 haplotypes per superpopulation ${x.src === 'NONREF' ? 'carrying this insertion' : 'retaining the GRCh38 allele'} · overall ${((exactFreq(x.np, x.nh, x.af) ?? 0) * 100).toFixed(1)}% (${x.np}/${x.nh})`
    );
    body += renderRegBlock({ ...r, teExonInfo: (r.kind === 'hml2' || r.kind === 'locus') ? '' : r.teExonInfo });
    body += `<div class="sheet-sec"><h4>Genomic DNA &amp; PCR genotyping flanks</h4>
      <div class="link-bar">
        <button class="act-link" onclick="fetchSheetDna('hg38')">Fetch ${x.src === 'NONREF' ? 'GRCh38 insertion site ±250 bp' : 'GRCh38 element DNA'} (.fna)</button><span class="sep-dot">&middot;</span>
        <button class="act-link" onclick="fetchGenotypingFlanks()">Genotyping flanks ±400 bp (Primer3)</button>
      </div>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
  } else if (r.kind === 'mirna') {
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${fmtCoord(x.c, x.s, x.e)}${fmtSt(x.st)} · ${x.bp} bp${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>RepeatMasker TE</dt><dd>${x.te_sub ? `<strong>${x.te_pct}% TE-derived</strong> · ${esc(spaceCommas(x.te_cls))}: ${esc(spaceCommas(x.te_sub))}` : 'No RepeatMasker TE overlap'}</dd>
      ${x.poly_te ? `<dt>Polymorphic TE</dt><dd>${renderPolyTeLinksHtml(x.poly_te)}</dd>` : ''}
    </dl></div>`;
    topSchematic = renderRnaTeBarSvg(r);
    body += renderRegBlock({ ...r, teExonInfo: (r.kind === 'hml2' || r.kind === 'locus') ? '' : r.teExonInfo, polyTeInfo: '' });
    body += `<div class="sheet-sec"><h4>Hairpin DNA sequence</h4>
      <button class="btn btn-sm" onclick="fetchSheetDna('hg38')">Fetch GRCh38 hairpin DNA (.fna)</button>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
  } else if (r.kind === 'lncrna' || r.kind === 'pseudogene') {
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>Biotype</dt><dd>${esc(r.typeLabel)}</dd>
      <dt>Ensembl ID</dt><dd class="mono">${linkifyPanBio(x.ensg)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${fmtCoord(x.c, x.s, x.e)}${fmtSt(x.st)}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Exon structure</dt><dd>${x.nx} merged exon${x.nx === 1 ? '' : 's'} · ${x.exbp.toLocaleString()} exonic bp</dd>
      <dt>TE-exon overlap</dt><dd>${x.te_nx > 0 ? `<strong>${x.te_nx}/${x.nx} ${x.nx === 1 ? 'exon overlaps' : 'exons overlap'} TEs</strong> · ${x.te_bp.toLocaleString()} bp · ${fmtTePct(x.te_pct, x.te_bp)} of spliced length<br/><span class="note-line">${esc(spaceCommas(x.te_cls))} — ${esc(spaceCommas(x.te_sub))}</span>` : 'No TE-overlapping exons'}</dd>
      ${x.poly_te ? `<dt>Polymorphic TE</dt><dd>${renderPolyTeLinksHtml(x.poly_te)}</dd>` : ''}
      ${x.gtex != null ? `<dt>Healthy GTEx max</dt><dd>${x.gtex} TPM · ${esc(x.gtis || '')}</dd>` : ''}
      ${x.top ? `<dt>Cancer RNA</dt><dd>${esc(cleanCancerText(x.top))}</dd>` : ''}
    </dl></div>`;
    topSchematic = renderRnaTeBarSvg(r);
    body += renderRegBlock({ ...r, teExonInfo: (r.kind === 'hml2' || r.kind === 'locus') ? '' : r.teExonInfo, polyTeInfo: '' });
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
      <dt>GRCh38 coords</dt><dd class="mono">${x.s ? `${fmtCoord(x.c, x.s, x.e)}${fmtSt(x.st)}` : `${esc(x.c)}${fmtSt(x.st)}`}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      ${x.exons && x.exons.length ? `<dt>CDS exons</dt><dd class="mono" style="font-size:12px;">${esc(exonStr)}</dd>` : ''}
      <dt>Host gene UniProtKB</dt><dd>${uniprotLinksHtml(r.uniprot)}</dd>
      <dt>Length / Start</dt><dd>${x.aa} aa${x.ref_aa && x.ref_aa !== x.aa ? ` · GRCh38 ${x.ref_aa} aa` : ''} · start ${esc(x.sc)}</dd>
      <dt>Healthy ceiling</dt><dd>${x.gtex !== null ? `${Number(x.gtex).toFixed(Number(x.gtex) >= 10 ? 1 : (Number(x.gtex) >= 1 ? 2 : 3))} TPM${Number(x.gtex) > 0 && x.tis ? ' · ' + esc(x.tis) : ''}` : 'Not in GTEx v8'}</dd>
      <dt>Coding variants</dt><dd>${esc(humanizeNcorfEdits(x.edits) || 'No coding variants')}</dd>
    </dl></div>`;
    topSchematic = renderNcOrfSchematicSvg(r);
    body += popBars(
      x.afr, x.amr, x.eas, x.eur, x.sas, true, 'HPRC',
      r.varTier === 'nonref' ? `Non-ref ${x.aa} aa ORF allele frequency` : `Intact ${x.aa} aa ORF frequency`,
      r.varTier === 'nonref'
        ? `% of HPRC phased haplotypes per superpopulation carrying the non-reference ${x.aa} aa reading frame (vs. GRCh38 ${x.ref_aa} aa)`
        : `% of HPRC phased haplotypes per superpopulation carrying an intact ${x.aa} aa reading frame`
    );
    body += renderRegBlock({ ...r, teExonInfo: (r.kind === 'hml2' || r.kind === 'locus') ? '' : r.teExonInfo });

    body += `<div class="sheet-sec"><h4>Amino acid &amp; genetic sequences</h4>`;
    if (x.seq) {
      const faaHdr = `>${x.id}|${x.sym}|${x.c}:${x.s}-${x.e}(${x.st})|${r.refGenome}`;
      body += `<div class="code-block" style="max-height:170px;">${esc(faaHdr)}\n${esc(x.seq)}</div>
        <div class="link-bar" style="margin-top:8px;">
          <button type="button" class="act-link" onclick="navigator.clipboard?.writeText('${esc(x.seq)}')">Copy AA</button><span class="sep-dot">&middot;</span>
          <button type="button" class="act-link" onclick="dl('${esc(x.sym)}_${esc(x.id)}.faa','${esc(faaHdr)}\\n${esc(x.seq)}\\n','text/plain')">Download AA (.faa)</button>
          ${x.s > 0 ? `<span class="sep-dot">&middot;</span><button type="button" class="act-link" onclick="fetchSheetDna('hg38')">Fetch ${x.exons && x.exons.length ? 'spliced CDS DNA' : 'GRCh38 DNA'}</button>` : ''}
          <span class="sep-dot">&middot;</span><a class="act-link" href="https://dmworstell.github.io/DarkEpi/#screen?seq=${encodeURIComponent(x.seq)}&name=${encodeURIComponent(x.sym)}" target="_blank" rel="noopener">Screen epitopes in DarkEpi ${bi('box-arrow-up-right', 11)}</a>
        </div>`;
    } else if (x.s > 0) {
      body += `<button type="button" class="act-link" onclick="fetchSheetDna('hg38')">Fetch GRCh38 DNA sequence (.fna)</button>`;
    }
    body += `<div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
  } else if (r.kind === 'hml2' || r.kind === 'locus') {
    const locId = x.id;
    const allTraits = (DB.traitsByLocus[locId] || (r.trait ? [r.trait] : []))
      .filter(t => !(r.kind === 'hml2' && isContradictoryHml2OrfTrait(t, x)));
    const tr = (r.trait && !(r.kind === 'hml2' && isContradictoryHml2OrfTrait(r.trait, x))) ? r.trait : (allTraits[0] || null);
    const linkedOrfs = DB.orfsByLocus[locId] || [];
    const linkedEpi = DB.epiByLocus[locId] || [];
    const linkedGwas = DB.gwasByLocus[locId] || [];
    const l1 = (r.kind === 'locus' && (r.cat === 'line1' || x.cls === 'NonLTR_Retrotransposon_LINE1')) ? (r.l1 || DB.l1ByLocus[locId]) : null;
    const cnv = r.cnv;
    const isPureSolo = r.kind === 'hml2' && isPureSoloHml2(x, cnv);
    const hml2Pt = (r.kind === 'hml2' && !isPureSolo) ? (x.pt || '') : '';
    const hml2TypeLine = hml2Pt === 'Type 1'
      ? 'Type 1 · Δ292 · Np9'
      : (hml2Pt === 'Type 2' ? 'Type 2 · Canonical Env · Rec' : '');

    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      ${(() => {
        const isEmptySite = x.et === 'empty_site' || x.rs === 'empty_site' || x.rs === 'ABSENT';
        if (x.s > 0 && isEmptySite && ((x.e || x.s) - x.s) <= 100) {
          const insTxt = x.ins_bp > 0 ? ` · Carrier allele: +${x.ins_bp.toLocaleString()} bp insertion (absent from GRCh38)` : ' · Absent from GRCh38';
          const stParen = (x.st && x.st !== '.') ? ` (${esc(x.st)})` : '';
          return `<dt>GRCh38 insertion site</dt><dd class="mono">${fmtCoord(x.c, x.s, x.e)}${stParen}${r.band ? ' · ' + esc(r.band) : ''}${insTxt}</dd>`;
        }
        const stTxt = (x.st && x.st !== '.') ? ` ${esc(x.st)}` : '';
        if (x.s > 0) {
          return `<dt>GRCh38 coords</dt><dd class="mono">${fmtCoord(x.c, x.s, x.e)}${stTxt}${r.band ? ' · ' + esc(r.band) : ''}</dd>`;
        }
        return `<dt>GRCh38 coords</dt><dd class="mono">${x.chm13_only || r.chm13 ? 'Absent / unresolved in GRCh38 (see T2T-CHM13 coords below)' : `Not placed in GRCh38 · ${esc(x.c)}`}</dd>`;
      })()}
      ${r.chm13 ? `<dt>T2T-CHM13 coords</dt><dd class="mono">${esc(r.chm13)}</dd>` : ''}
      <dt>Element</dt><dd>${(() => {
        const joinFamSub = (a, b) => {
          const ca = cleanSubLabel(a), cb = cleanSubLabel(b);
          if (!ca) return cb;
          if (!cb || ca.toLowerCase() === cb.toLowerCase()) return ca;
          return `${ca} / ${cb}`;
        };
        if (r.kind === 'hml2') {
          return `HERV-K HML-2 · ${esc(isSoloOnlyUnlocBucket(x) ? 'Unlocalized solo-LTR group' : (x.frag ? 'Proviral fragment' : (x.et === 'empty_site' ? ((x.sltr > 0 && !x.prv) || x.sl ? 'Non-reference solo-LTR (absent from GRCh38)' : 'Non-reference insertion (absent from GRCh38)') : (((x.et === 'solo_ltr' || x.et === 'HML2_SOLO_LTR') && (x.prv > 0 || x.routes?.n > 0 || x.cnv?.prv > 0)) ? 'Polymorphic provirus / solo-LTR (solo-LTR in GRCh38)' : cleanClassLabel(x.et)))))}${x.alias ? ' · ' + esc(x.alias) : ''}`;
        }
        if ((x.fam === 'HERV_ORF_Discovery' || x.sub === 'HERV_HMM_candidate' || x.fam === 'RT_Coding_Retroelement' || x.sub === 'RVT_candidate') && (x.rm424_clade || x.rm424_sub)) {
          return `${esc(joinFamSub(x.rm424_clade || x.fam, x.rm424_sub || x.sub))} (HMM discovery)`;
        }
        return esc(joinFamSub(x.fam, x.sub));
      })()}</dd>
      ${hml2TypeLine ? `<dt>HML-2 subtype</dt><dd><strong>${esc(hml2TypeLine)}</strong></dd>` : ''}
      ${r.kind === 'hml2' && !isPureSolo && x.acc ? `<dt>Accessory ORF</dt><dd><strong>${esc(x.acc)}</strong>${x.acc_st ? ' — ' + esc(String(x.acc_st).replace(/\((\d+)\/(\d+)([^)]*)\)/g, (_, a, b, rest) => `(${a}/${b}${rest}, ${Number(b) ? ((Number(a) / Number(b)) * 100).toFixed(1) : '0.0'}%)`)) : ''}</dd>` : ''}
      ${r.uniprot ? `<dt>UniProtKB</dt><dd>${uniprotLinksHtml(r.uniprot)}</dd>` : ''}
      ${r.kind === 'hml2' && Array.isArray(x.leg) && x.leg.length ? `<dt>Merged IDs</dt><dd class="mono">${esc(x.leg.join(', '))}</dd>` : ''}
      ${(() => {
        const maxExp = x.c === 'chrX' ? 561 : (x.c === 'chrY' ? 190 : 754);
        const isLowCall = x.nh > 0 && x.nh < Math.round(0.75 * maxExp);
        const sd = Array.isArray(x.sd) ? x.sd : null;
        let callSub = '';
        const hasDepth = Boolean(DB.segdupDepthCnv?.loci?.[x.id] || (r.kind === 'hml2' && getHml2DepthCnv(x)));
        const sdDepthNote = hasDepth ? ' See orthogonal sequencing-depth copy number (HPRC PacBio HiFi, HGSVC3 HiFiCNV, and 1KGP n=3,202) below.' : '';
        if (isLowCall && sd) {
          callSub = `<span class="sub" style="color:#92400e;"><strong>Why ${x.nh} of ${maxExp} callable?</strong> Overlaps a ${sd[0]}% identical GRCh38 segmental duplication (${esc(sd[1])}, ${sd[2]} paralog${sd[2] > 1 ? 's' : ''}); unique flanking anchors cannot place unambiguously in multi-copy haplotypes.${sdDepthNote}</span>`;
        } else if (isLowCall) {
          callSub = `<span class="sub" style="color:#92400e;"><strong>Why ${x.nh} of ${maxExp} callable?</strong> Reduced unique flanking-anchor placement in a repeat-rich or structurally complex assembly region (${x.c === 'chrX' ? 'chrX max 561' : (x.c === 'chrY' ? 'chrY max 190' : 'autosome max 754')} HPRC haplotypes).</span>`;
        } else if (!x.nh && sd) {
          callSub = `<span class="sub" style="color:#92400e;">Overlaps a ${sd[0]}% identical GRCh38 segmental duplication (${esc(sd[1])}); unique flanking anchors failed across assemblies.${sdDepthNote}</span>`;
        } else if (sd && r.kind === 'locus') {
          callSub = `<span class="sub" style="color:#92400e;">Overlaps a ${sd[0]}% identical GRCh38 segmental duplication (${esc(sd[1])}).${sdDepthNote}</span>`;
        } else if ((x.c === 'chrX' || x.c === 'chrY') && !x.nh_note) {
          callSub = isChrXPar(x.c, x.s)
            ? `<span class="sub">chrX pseudoautosomal region (${x.s <= 2781479 ? 'PAR1' : 'PAR2'}): diploid in males and females (up to 754 haplotypes in diploid scans; chrX unique-flank scan caps at 561).</span>`
            : `<span class="sub">${x.c} cohort denominator: max ${maxExp} haplotypes across 377 donors.</span>`;
        }
        if (isUnlocalizedBucket(cnv, x)) {
          return `<dt>Element presence</dt><dd><strong>${esc(PAN_UNLOC_MSG)}</strong> (${cnv?.grp_obs ?? x.np ?? 0} observed haplotypes in unlocalized group)</dd>`;
        }
        let svSub = '';
        if (Array.isArray(x.polyltr_sv) && x.polyltr_sv.length >= 4 && x.polyltr_sv[1] > 0) {
          const [ac, an, minDl, maxDl, nAl, pcls] = x.polyltr_sv;
          const afPct = ((ac / an) * 100).toFixed(1);
          const refN = Math.max(0, an - ac);
          const dlTxt = minDl === maxDl ? `${minDl > 0 ? '+' : ''}${minDl} bp` : `${minDl > 0 ? '+' : ''}${minDl} to ${maxDl > 0 ? '+' : ''}${maxDl} bp`;
          const isDel = maxDl < 0;
          const POLY_SV_CLS = {
            bi_allelic_empty_solo_ltr: 'biallelic empty / solo-LTR',
            bi_allelic_solo_provirus: 'biallelic solo-LTR / provirus',
            solo_ltr_internal_sv_nonuniform: 'solo-LTR / internal SV (non-uniform)',
            tri_allelic_empty_solo_provirus: 'triallelic empty / solo-LTR / provirus',
          };
          const pNote = pcls ? ` · ${POLY_SV_CLS[pcls] || String(pcls).replace(/_/g, ' ').replace(/\bbi allelic\b/gi, 'biallelic').replace(/\btri allelic\b/gi, 'triallelic').replace(/\bsolo ltr\b/gi, 'solo-LTR').replace(/\bsv\b/gi, 'SV')}` : '';
          svSub = `<span class="sub"><strong>HPRC Rel. 2 wave VCF:</strong> ${ac}/${an} (${afPct}%) carry ${esc(dlTxt)} SV (${refN}/${an}, ${((refN / an) * 100).toFixed(1)}% ${isDel ? 'retain GRCh38 allele' : 'ref-like'}${pNote}).</span>`;
        }
        const nhNoteSub = x.nh_note ? `<span class="sub">${esc(x.nh_note)}</span>` : '';
        const basePres = x.nh
          ? `<strong>${((exactFreq(x.np, x.nh, x.pf) ?? 0) * 100).toFixed(1)}%</strong> (${x.np}/${x.nh} unique-flank callable HPRC Rel. 2–3 haplotypes)`
          : (cnv ? 'See structural spectrum below' : (svSub ? 'Not scored by unique-flank extractor (see HPRC Rel. 2 wave VCF below)' : 'Present in GRCh38 · not callable in unique-flank screen'));
        return `<dt>Element presence</dt><dd>${basePres}${svSub}${nhNoteSub}${callSub}</dd>`;
      })()}
      ${x.disp ? `<dt>Catalog ID</dt><dd class="mono note-line">${esc(x.id)}</dd>` : ''}
      ${x.rm424_id ? (() => {
        const catLen = (x.s && x.e && x.e >= x.s) ? (x.e - x.s + 1) : 0;
        const rmLen = (x.rm424_s && x.rm424_e && x.rm424_e >= x.rm424_s) ? (x.rm424_e - x.rm424_s + 1) : 0;
        const fragNote = (catLen > 0 && rmLen > 0 && catLen <= 0.5 * rmLen)
          ? `<span class="sub">Component fragment (${catLen.toLocaleString()} bp) of full RepeatMasker 4.2.4 locus (${rmLen.toLocaleString()} bp).</span>`
          : '';
        const rmStLbl = ({ provirus_2ltr: '2-LTR provirus', provirus_1ltr: '1-LTR provirus', internal_only: 'Internal fragment', ltr_bearing_remnant: 'LTR remnant', solo_ltr: 'Solo-LTR', ltr_fragment: 'LTR fragment' }[x.rm424_struct] || (x.rm424_struct || '').replace(/_/g, ' '));
        return `<dt>RepeatMasker 4.2.4</dt><dd><strong>${esc(rmStLbl)}</strong> · ${esc(x.rm424_clade || '')} (${esc(x.rm424_sub || '')}) · <span class="mono">${esc(x.c)}:${(x.rm424_s || 0).toLocaleString()}–${(x.rm424_e || 0).toLocaleString()}</span>${fragNote}${x.rm424_nested_opp ? `<span class="sub">Nested opposite-strand overlap: ${esc(x.rm424_nested_opp)}.</span>` : ''}</dd>`;
      })() : ''}
      ${(() => {
        const cp = getConsProfile(r);
        if (cp?.twin_primed) {
          return `<dt>Strand architecture</dt><dd><strong>5&prime;-inverted (twin-primed) LINE-1</strong><span class="sub">Both + and &minus; arms share the same RepeatMasker 4.2.4 ID (catalog seed strand ${esc(r.strand || '.')}, 3&prime;-end/ORF2 consensus strand ${esc(cp.st || '.')}).</span></dd>`;
        }
        if (cp?.strand_mismatch_note) {
          return `<dt>Strand architecture</dt><dd><span class="note-line">${esc(cp.strand_mismatch_note)}</span></dd>`;
        }
        return '';
      })()}
      ${x.ltr ? (() => {
        const cp = getConsProfile(r);
        const cpSpan = (cp && cp.ps > 0 && cp.pe > cp.ps) ? (cp.pe - cp.ps + 1) : 0;
        const extNote = (cp && cp.l5 && cp.l3 && x.ltr !== '2-LTR')
          ? `<span class="sub">RepeatMasker 4.2.4 full-locus profile spans ${cpSpan.toLocaleString()} bp with both LTRs (5' ${esc(cp.l5[0])} / 3' ${esc(cp.l3[0])}).</span>`
          : '';
        const cleanLtr = (raw) => {
          const s = String(raw || '').trim();
          if (!s || !s.endsWith('_')) return s;
          const cands = [cp?.l5?.[0], cp?.l3?.[0]].filter(Boolean);
          return cands.find(c => c.startsWith(s)) || s.replace(/_+$/, '');
        };
        const ltr5Disp = cp?.l5?.[0] || cleanLtr(x.ltr5);
        const ltr3Disp = cp?.l3?.[0] || cleanLtr(x.ltr3);
        const hasActiveOrfs = (DB.orfsByLocus[x.id] || []).length > 0;
        return `<dt>Provirus structure</dt><dd><strong>${esc(x.ltr)} full-span provirus</strong> &middot; ${((x.e || 0) - (x.s || 0)).toLocaleString()} bp${ltr5Disp || ltr3Disp ? ` (${[ltr5Disp ? "5' " + ltr5Disp : '', ltr3Disp ? "3' " + ltr3Disp : ''].filter(Boolean).map(esc).join(' / ')})` : ''}${extNote}${x.geve && hasActiveOrfs ? `<span class="sub">Contains ${x.geve} curated ORF annotation${x.geve > 1 ? 's' : ''}${Array.isArray(x.leg) && x.leg.length ? ` · merged ID${x.leg.length === 1 ? '' : 's'}: <span class="mono">` + esc(x.leg.slice(0, 4).join(', ')) + '</span>' + (x.leg.length > 4 ? ' +' + (x.leg.length - 4) + ' more' : '') : ''}</span>` : (Array.isArray(x.leg) && x.leg.length ? `<span class="sub">Merged catalog ID${x.leg.length === 1 ? '' : 's'}: <span class="mono">${esc(x.leg.slice(0, 4).join(', '))}</span>${x.leg.length > 4 ? ' +' + (x.leg.length - 4) + ' more' : ''}</span>` : '')}</dd>`;
      })() : ''}
      ${(() => {
        if (cnv) {
          if (isUnlocalizedBucket(cnv, x)) return `<dt>Copy number / Array</dt><dd><strong>${cnv.grp_obs ?? x.np ?? 0} observed haplotypes · ${cnv.mc} with multiple records · max ${cnv.max_cp}x</strong> · ${esc(PAN_UNLOC_MSG)}</dd>`;
          if (cnv.mc > 0 || cnv.max_cp > 1) return `<dt>Copy number / Array</dt><dd><strong>${cnv.mc}/${cnv.el} (${cnv.el ? ((cnv.mc / cnv.el) * 100).toFixed(1) : '0.0'}%) multi-copy haplotypes · max ${cnv.max_cp}x/hap</strong></dd>`;
          return `<dt>Copy number / Array</dt><dd>Single-copy across ${cnv.el} eligible artifact-filtered haplotypes</dd>`;
        }
        if (r.tandem) {
          return `<dt>Copy number / Array</dt><dd><strong>${esc(formatTandemClass(r.tandem.classification) || 'Repeat array')}</strong>: ${r.tandem.min_n_units}–${r.tandem.max_n_units} copies (GRCh38 = ${r.tandem.grch38_n}, alt CN AF ${(tandemAltFrac(r.tandem) * 100).toFixed(1)}%)</dd>`;
        }
        if (r.kind !== 'hml2' && r.cat !== 'herv') return '';
        const nP = Number(x.prv || 0), nS = Number(x.sltr || 0);
        if (nP === 0 && nS === 0) return '';
        // Unique-flank pipeline stores ALL present calls in x.prv even for solo-LTRs, fragments, and unclassified HMM candidates
        const isNonProvStruct = x.et === 'HML2_SOLO_LTR' || x.et === 'solo_ltr' || x.rs === 'solo_ltr' || x.rm424_struct === 'solo_ltr' || x.rm424_struct === 'ltr_fragment' || x.fam === 'HERV_ORF_Discovery' || ((x.rs === 'ltr_fragment' || x.rs === 'empty_site' || x.rs === 'internal_fragment') && nS === 0);
        if (isNonProvStruct && nP === 0) return '';
        if (r.kind !== 'hml2' && isNonProvStruct) return '';
        if (nP === 0 && nS > 0) return '';
        const totPS = nP + nS;
        return `<dt>Copy number / Array</dt><dd>${nP} provirus (${((nP / totPS) * 100).toFixed(1)}%) · ${nS} solo-LTR (${((nS / totPS) * 100).toFixed(1)}%)</dd>`;
      })()}
      ${l1 && (r.cat === 'line1' || x.cls === 'NonLTR_Retrotransposon_LINE1' || x.fam === 'LINE-1') ? (() => {
        const defNh = getChromMaxHaps377(x.c);
        const e1 = getEffectiveL1Orf(l1, x, 'orf1', linkedOrfs, defNh);
        const e2 = getEffectiveL1Orf(l1, x, 'orf2', linkedOrfs, defNh);
        const fmtPart = (ev) => (ev.oProf?.isMixedFull && ev.oProf.nFull > 0 && ev.nh > 0)
          ? `${ev.oProf.nFull}/${ev.nh} (${fmtRatioPct(ev.oProf.nFull, ev.nh)} full ${ev.oProf.fullAa || ev.aa} aa; ${ev.text} ≥100 aa)`
          : `${ev.text} (${fmtPctSmart(ev.pct)}%, ${ev.aa} aa${ev.isStub ? ' stub' : (ev.isPartial ? ' partial' : '')})`;
        return `<dt>LINE-1 activity</dt><dd><strong>${esc(formatEffectiveL1Tier(l1, e1, e2))}</strong> · ORF1 ${esc(fmtPart(e1))} · ORF2 ${esc(fmtPart(e2))}<span class="sub">${esc(e1.note === e2.note ? e1.note : `ORF1: ${e1.note}; ORF2: ${e2.note}`)}</span></dd>`;
      })() : ''}
      ${formatTsdKvRow(r)}
      ${x.gn || x.gc ? `<dt>Nearest gene</dt><dd>${linkifyPanBio(String(x.gn || x.gc).replace(/;/g, ' · '))}</dd>` : ''}
      ${(() => {
        const ovHtml = renderOverlappingRnaHtml(r);
        return ovHtml ? `<dt>Overlapping RNA</dt><dd>${ovHtml}</dd>` : '';
      })()}
      ${tr ? `<dt>Polymorphic event</dt><dd><strong>${esc(humanTraitHeadline(tr, x.routes || null))}</strong><span class="sub">377-donor broader TE domain survey: ${tr.nh || getChromMaxHaps377(x.c)} scored HPRC haplotypes &middot; Fst ${tr.fst != null ? Number(tr.fst).toFixed(3) : '—'}</span></dd>` : ''}
      ${x.sl ? `<dt>Solo-LTR annotation</dt><dd>${[
        x.sl.pur ? cleanClassLabel(x.sl.pur) : '',
        x.sl.bp ? `modal ${x.sl.bp.toLocaleString()} bp` : '',
        x.sl.mc5 != null ? `flanking 5mC Δ ${x.sl.mc5}${x.sl.mc5p ? ` (p=${x.sl.mc5p})` : ''}` : '',
        x.sl.tsd ? `TSD ${x.sl.tsd}` : '',
      ].filter(Boolean).map(esc).join(' · ') || 'Folded polymorphic solo-LTR record'}${x.sl.lid ? `<span class="sub">Folded from solo-LTR record <span class="mono">${esc(x.sl.lid)}</span></span>` : ''}</dd>` : ''}
      ${tr || l1 || x.sl?.r2 != null ? `<dt>Short-read tag</dt><dd>${tr?.tag ? `${linkifyPanBio(tr.tag)} · r² = ${tr.r2?.toFixed(2) ?? '—'}` : (l1?.r2 != null ? `Best 1KGP SNP r² = ${l1.r2.toFixed(2)}` : (x.sl?.r2 != null ? `Best 1KGP SNP r² = ${Number(x.sl.r2).toFixed(2)}` : 'Long-read only'))}</dd>` : ''}
    </dl></div>`;

    if (r.kind === 'hml2') {
      const hasAnyRoute = Boolean(x.routes || x.routes_all_prv || x.routes_s8 || x.frag_routes || x.routes_non_s5);
      const isHml2NonRefSolo = x.et === 'empty_site' && !hasAnyRoute && !(x.prv > 0) && !(x.r754?.prv > 0) && !(x.r754?.mc > 0) && (x.sltr > 0 || x.r754?.sltr > 0 || Boolean(x.sl));
      const isHml2Prov = !isHml2NonRefSolo && !isSoloOnlyUnlocBucket(x) && Boolean(hasAnyRoute || x.et === 'provirus' || x.et === 'HML2_PROVIRUS' || x.et === 'tandem_array' || x.et === 'array_bucket' || (x.et === 'empty_site' && (x.ins_bp >= 1500 || (Array.isArray(x.cov) && x.cov.length) || x.prv > 0)));
      if (isHml2Prov) {
        const hasKconRoutes = Boolean(x.routes || x.routes_all_prv || x.routes_s8 || x.frag_routes);
        const cpHml2 = (!hasKconRoutes && !(Array.isArray(x.cov) && x.cov.length)) ? getConsProfile(r) : null;
        if (cpHml2) {
          topSchematic = renderTeConsensusSchematicSvg(r, cpHml2, linkedOrfs, null);
        } else {
          topSchematic = renderHml2SchematicSvg(x, hml2Pt, linkedOrfs);
        }
        if (hasAnyRoute) body += renderFrameshiftRoutesTable(x.routes, hml2Pt, x);
      } else {
        topSchematic = renderHml2NonProvSchematicSvg(r);
      }
    } else {
      topSchematic = renderCladeArchitectureAndRoutes(r, linkedOrfs, l1);
    }
    if (Array.isArray(x.hp2) && x.hp2.length >= 7) {
      const [medNh, maxNh, nFull, nSltrDel, nPartDel, nIns, nSnv, topSvs] = x.hp2;
      const isSoloHp2 = x.rs === 'solo_ltr' || x.rm424_struct === 'solo_ltr' || x.et === 'solo_ltr' || x.et === 'HML2_SOLO_LTR';
      const hp2SpanNoun = isSoloHp2 ? 'solo-LTR' : ((x.ltr || x.rs === 'provirus') ? 'provirus' : 'element');
      const svListHtml = Array.isArray(topSvs) && topSvs.length
        ? `<div class="note-line" style="margin-top:6px;font-size:11.4px;"><strong>Top structural alleles (&ge;50 bp):</strong> ${topSvs.map(([kind, dl, ac, nc, relPos]) => {
            const sign = dl > 0 ? '+' : '';
            const pct = nc > 0 ? ((ac / nc) * 100).toFixed(1) : '0.0';
            return `<span class="mono">${sign}${dl.toLocaleString()} bp ${kind}</span> (${ac}/${nc} haps, ${pct}%, @ +${relPos.toLocaleString()} bp)`;
          }).join(' &middot; ')}</div>`
        : `<div class="note-line" style="margin-top:6px;font-size:11.4px;">No structural variants &ge;50 bp detected across the full ${hp2SpanNoun} span in ${medNh} phased HPRC Rel. 2 haplotypes.</div>`;
      const maxGraphHaps = x.c === 'chrX' ? 350 : (x.c === 'chrY' ? 112 : 463);
      const fmtHpCell = n => (n > 0 && medNh > 0) ? `${n} (${((n / medNh) * 100).toFixed(1)}%)` : String(n);
      body += `<div class="sheet-sec"><h4>Full-span HPRC Rel. 2 pangenome variation (${medNh}/${maxGraphHaps}, ${((medNh / maxGraphHaps) * 100).toFixed(1)}% phased haps)</h4>
        <div class="table-surface"><table>
          <thead><tr><th>Called haps</th><th>Full-span ref-like</th><th>${isSoloHp2 ? 'Large del (&ge;50%)' : 'Solo-LTR / large del'}</th><th>Internal del &ge;50 bp</th><th>Insertion &ge;50 bp</th><th>Common SNVs (&ge;1%)</th></tr></thead>
          <tbody><tr>
            <td class="mono"><strong>${medNh}</strong></td>
            <td class="mono">${nFull} (${medNh ? ((nFull / medNh) * 100).toFixed(1) : '0.0'}%)</td>
            <td class="mono"><strong>${fmtHpCell(nSltrDel)}</strong></td>
            <td class="mono">${fmtHpCell(nPartDel)}</td>
            <td class="mono">${fmtHpCell(nIns)}</td>
            <td class="mono">${nSnv}</td>
          </tr></tbody>
        </table></div>
        ${svListHtml}
        <p class="note-line" style="margin-top:4px;font-size:11px;">Evaluated directly across the entire GRCh38 span (${esc(x.c)}:${(x.s || 0).toLocaleString()}–${(x.e || 0).toLocaleString()}) in the HPRC Rel. 2 minigraph-cactus wave VCF (CHM13 + 231 diploid assemblies, up to ${maxGraphHaps} ${x.c === 'chrX' ? 'chrX ' : (x.c === 'chrY' ? 'chrY ' : '')}phased haplotypes).</p>
      </div>`;
    }
    if (cnv && cnv.dist && cnv.dist.length) {
      body += arrayDistBars(cnv.dist, cnv.kn || cnv.el);
    }
    body += renderDepthCnvSection(r);

    if (tr) {
      const evLbl = traitEventLabel(tr);
      body += popBars(
        tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false, 'HPRC', evLbl,
        `% of ${tr.nh || getChromMaxHaps377(x.c)} scored HPRC haplotypes per superpopulation positive for "${evLbl}" · overall ${((exactTraitAf(tr) ?? 0) * 100).toFixed(1)}%`
      );
    } else if (l1 && l1.afr != null) {
      const isDual = l1.tier === 'FULL_DUAL_INTACT_RC';
      const l1MaxH = getChromMaxHaps377(x.c);
      body += popBars(
        l1.afr, l1.amr, l1.eas, l1.eur, l1.sas, false, 'HPRC',
        isDual ? 'Dual-intact LINE-1 (ORF1p + ORF2p) frequency' : `LINE-1 (${x.sub}) element frequency`,
        isDual ? `% of ${l1MaxH} phased HPRC haplotypes per superpopulation carrying both intact ORF1p and ORF2p` : `% of ${l1MaxH} phased HPRC haplotypes per superpopulation carrying ${x.sub}`
      );
    } else if (x.sl && (x.sl.afr != null || x.sl.eur != null)) {
      body += popBars(
        x.sl.afr, x.sl.amr, x.sl.eas, x.sl.eur, x.sl.sas, false, 'HPRC',
        `${x.sub || 'LTR'} solo-LTR presence`,
        `% of callable HPRC haplotypes per superpopulation carrying this polymorphic ${x.sub || 'LTR'} allele · overall ${((x.sl.af ?? 0) * 100).toFixed(1)}%`
      );
    } else if (r.kind === 'hml2' && !isUnlocalizedBucket(cnv, x)) {
      const isEmpty = x.et === 'empty_site';
      body += popBars(
        x.afr, null, x.eas, x.eur, null, false, 'HPRC',
        isEmpty ? 'Non-ref HML-2 insertion presence' : 'HML-2 element presence',
        `% of callable HPRC haplotypes per superpopulation carrying this HML-2 element (AFR, EAS, EUR reported${x.nh ? '; overall ' + ((exactFreq(x.np, x.nh, x.pf) ?? 0) * 100).toFixed(1) + '%, ' + x.np + '/' + x.nh : ''})`
      );
    }

    body += renderRegBlock({ ...r, teExonInfo: (r.kind === 'hml2' || r.kind === 'locus') ? '' : r.teExonInfo });

    const hasCuratedHml2Routes = r.kind === 'hml2' && x.routes && x.routes.n > 0;
    const allDisplayOrfs = hasCuratedHml2Routes ? [...linkedOrfs] : [...linkedOrfs, ...(r.kind === 'hml2' ? buildHml2ExtraOrfRows(x, linkedOrfs) : [])];
    if (allDisplayOrfs.length) {
      const firstVerifiedNh = allDisplayOrfs.map(o => o.isCuratedRoute ? o.nh : getOrfVerifiedNh(o)).find(v => v != null) || null;
      const orfHdrNote = firstVerifiedNh != null ? `${firstVerifiedNh} HPRC haps` : '377-donor scan';
      const orfSecTip = `Automated Pfam-A domain scan||Share of scored HPRC haplotypes carrying any strict-ATG ≥100 aa ORF with a Pfam-A domain (377-donor, 754-haplotype pan-TE scan). Includes truncated ORFs below canonical full-length protein size.`;
      const rtMap = hasCuratedHml2Routes ? { gag: ['gag', 'canonical Gag'], pro: ['gag_pro', 'Gag-Pro'], pol: ['gag_pro_pol', 'Gag-Pro-Pol'], env: [hml2Pt === 'Type 1' ? 't1_env' : 'env', hml2Pt === 'Type 1' ? 'T1 Env (theor.)' : 'canonical Env'] } : {};
      const orfTableHtml = `<div class="table-surface"><table>
          <colgroup><col style="width:44%" /><col style="width:28%" /><col style="width:28%" /></colgroup>
          <thead><tr><th>Reading Frame &amp; Domains</th><th>Length (ref &rarr; modal)</th><th>&ge;100 aa Pfam ORF</th></tr></thead>
          <tbody>${allDisplayOrfs.map(o => {
            const fl = o.isCuratedRoute ? { title: o.title, note: o.dom } : formatOrfLabel(o, hml2Pt);
            const nh = o.isCuratedRoute ? o.nh : getOrfVerifiedNh(o);
            const vFreq = o.isCuratedRoute ? o.freq : getOrfVerifiedFreq(o);
            const prof = o.isCuratedRoute ? { isFragment: false, isPartial: false, aa: o.mod_aa, canon: o.mod_aa, pctCanon: 100 } : getOrfLengthProfile(o);
            const modalShort = !o.isCuratedRoute && prof.isPartial;
            const brkNote = o.brk
              ? `<span class="sub" style="color:var(--warn);font-weight:600;">${esc(formatBreakMechanism(o.brk))}</span>`
              : '';
            const fragTag = prof.isFragment
              ? `<span class="sub" style="color:var(--muted);">Internal-ATG stub (~${prof.pctCanon}% of ~${prof.canon} aa ${prof.label}, not intact)</span>`
              : (prof.isMixedFull && prof.nFull > 0 && nh
                ? `<span class="sub" style="color:#92400e;font-weight:600;">Mixed full-length &amp; truncated alleles (${prof.nFull}/${nh} full ${prof.fullAa || prof.aa} aa, ${fmtRatioPct(prof.nFull, nh)}; ${Math.max(0, (o.n_int || 0) - prof.nFull)} partial/frag)</span>`
                : (modalShort ? `<span class="sub" style="color:#92400e;font-weight:600;">Includes truncated ORF (modal ${o.mod_aa} vs. ~${prof.canon} aa)</span>` : ''));
            const lenText = o.isCuratedRoute ? `${o.mod_aa} aa canonical` : formatOrfRefToModal(o);
            const rtInfo = !o.isCuratedRoute ? rtMap[String(o.ft || '').toLowerCase()] : null;
            const canonSub = (rtInfo && x.routes[rtInfo[0]] != null)
              ? `<span class="sub">${esc(rtInfo[1])}: ${x.routes[rtInfo[0]]}/${x.routes.n} (${((x.routes[rtInfo[0]] / x.routes.n) * 100).toFixed(1)}%)</span>`
              : '';
            const rateLine = nh == null
              ? getOrfWithheldNote(o)
              : (prof.isFragment
                ? `Short domain fragment (~${prof.pctCanon}% of canonical ${prof.canon} aa ${prof.label}) in ${o.n_int}/${nh} haps, NOT a full-length viral protein`
                : `≥100 aa Pfam-A ATG-ORF: ${o.n_int}/${nh} haps (${((vFreq ?? 0) * 100).toFixed(1)}%)${modalShort ? ' — includes truncated alleles; NOT full-length canonical intactness' : ''}${o.n_res ? ' · ' + o.n_res + ' restoration calls (≥1.15× & ≥30 aa longer than ref)' : ''}`);
            const rowTip = [
              `${fl.title} (${lenText}${o.max_aa && !o.isCuratedRoute ? ', max ' + o.max_aa + ' aa' : ''})`,
              rateLine,
              (rtInfo && x.routes[rtInfo[0]] != null) ? `Curated 292-donor ${rtInfo[1]}: ${x.routes[rtInfo[0]]}/${x.routes.n} (${((x.routes[rtInfo[0]] / x.routes.n) * 100).toFixed(1)}%)` : '',
              o.brk ? `Causal break: ${formatBreakMechanism(o.brk)} at AA ${o.brk.p}/${o.brk.o} (${o.brk.v})` : '',
              `Domains / Route: ${(o.dom || '—').replace(/;/g, ', ')}`,
            ].filter(Boolean).join('||');
            const rateCellHtml = nh == null
              ? `<span style="color:#92400e;">Withheld</span><span class="sub">${o.n_int} intact (no 754-hap denom)</span>${canonSub}`
              : (prof.isFragment
                ? `<span class="note-line">0% intact</span><span class="sub">${o.n_int}/${nh} (${fmtRatioPct(o.n_int, nh)}) carry ${prof.aa} aa stub</span>${canonSub}`
                : (prof.isMixedFull && prof.nFull > 0
                  ? `<strong>${fmtRatioPct(prof.nFull, nh)}</strong> full<span class="sub">${prof.nFull}/${nh} full · ${o.n_int}/${nh} (${((vFreq ?? 0) * 100).toFixed(1)}%) &ge;100 aa</span>${canonSub}`
                  : `${((vFreq ?? 0) * 100).toFixed(1)}%<span class="sub">${o.n_int}/${nh}</span>${canonSub}`));
            const isEmptyLocus = x.rs === 'empty_site' || x.rs === 'ABSENT' || x.et === 'empty_site';
            const resSub = (o.n_res && !prof.isFragment && !isEmptyLocus)
              ? `<span class="sub">${o.n_res} ${modalShort ? `extended-ORF hap${o.n_res === 1 ? '' : 's'}` : `restoration call${o.n_res === 1 ? '' : 's'}`}</span>`
              : ((o.n_res && isEmptyLocus) ? `<span class="sub">${o.n_res} non-ref carrier hap${o.n_res === 1 ? '' : 's'}${prof.isFragment ? ' (stub)' : ''}</span>` : '');
            return `<tr data-tip="${esc(rowTip)}">
              <td><strong class="mono">${esc(fl.title)}</strong>${fragTag}${brkNote}<span class="sub">${esc(trimText(o.isCuratedRoute ? o.dom : humanizePfamDomains(o.dom), 44))}</span></td>
              <td class="mono">${esc(lenText)}${resSub}</td>
              <td class="mono">${rateCellHtml}</td>
            </tr>`;
          }).join('')}</tbody>
        </table></div>`;
      if (hasCuratedHml2Routes) {
        body += `<details class="depth-details depth-sec-toggle">
          <summary data-tip="${esc(orfSecTip)}">Automated Pfam-A domain scan (&ge;100 aa ATG-ORFs; includes truncated alleles)</summary>
          <div class="depth-details-body">${orfTableHtml}</div>
        </details>`;
      } else {
        body += `<div class="sheet-sec"><h4>Pfam-A domain ORFs (&ge;100 aa; ${esc(orfHdrNote)}) <span class="info-dot" tabindex="0" data-tip="${esc(orfSecTip)}">?</span></h4>${orfTableHtml}</div>`;
      }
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
            <td>${esc(g.target)}<span class="sub">${formatGwasStatHtml(g.stat)}</span></td>
          </tr>`).join('')}</tbody>
        </table></div></div>`;
    }

    if (linkedEpi.length) {
      body += `<div class="sheet-sec"><h4>Epigenome &amp; long-read RNA</h4>
        <dl class="kv">${linkedEpi.map(e => {
          const bits = [];
          if (e.eff != null) bits.push(`Effect ${esc(e.eff)}`);
          if (e.q != null && e.q !== '') bits.push(`q = ${esc(e.q)}`);
          const nHtml = formatEpiNotesHtml(e.notes);
          if (nHtml && nHtml !== '&mdash;') bits.push(nHtml);
          return `<dt>${esc(cleanClassLabel(e.mod))}</dt><dd>${bits.join(' &middot; ')}</dd>`;
        }).join('')}</dl></div>`;
    }
  } else if (r.kind === 'noncoding') {
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>Ensembl ID</dt><dd class="mono">${linkifyPanBio(x.ensg)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${fmtCoord(x.c, x.s, x.e)}${fmtSt(x.st)} · ${x.bp.toLocaleString()} bp${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Healthy somatic</dt><dd>${x.gtex != null && x.gtex >= 0 ? x.gtex + ' TPM' : '—'}${x.gtex > 0 && x.gtis ? ' · ' + esc(x.gtis) : ''}</dd>
      <dt>Cancer RNA</dt><dd>${esc(cleanCancerText(x.top) || `${x.bc} ${x.bpct}%`)}</dd>
    </dl></div>`;
    topSchematic = renderNoncodingSchematicSvg(r);
    body += `<div class="sheet-sec"><h4>Genomic DNA sequence</h4>
      <button class="btn btn-sm" onclick="fetchSheetDna('hg38')">Fetch GRCh38 DNA (.fna)</button>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div>
    </div>`;
  } else if (r.kind === 'sololtr') {
    const linkedGwas = DB.gwasByLocus[x.lid] || [];
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${fmtCoord(x.c, x.s, x.e)}${x.bp > 0 ? ' · ' + x.bp.toLocaleString() + ' bp' : ''}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Subfamily</dt><dd>${esc(x.fam)} / ${esc(x.sub)}</dd>
      <dt>Allele frequency</dt><dd>${((x.af ?? 0) * 100).toFixed(1)}% · Fst ${x.fst ?? '—'}</dd>
      <dt>Flanking 5mC &Delta;</dt><dd>${x.mc5 ?? '—'}</dd>
      ${formatTsdKvRow(r)}
      ${x.gwas ? `<dt>GWAS</dt><dd>${esc(x.gwas)}</dd>` : ''}
    </dl></div>`;
    topSchematic = renderMeiOrSoloSchematicSvg(r);
    body += popBars(
      x.afr, x.amr, x.eas, x.eur, x.sas, false, 'HPRC',
      `${x.sub} solo-LTR presence`,
      `% of 754 phased HPRC haplotypes per superpopulation carrying this ${x.sub} solo-LTR · overall ${((x.af ?? 0) * 100).toFixed(1)}%`
    );
    body += renderRegBlock({ ...r, teExonInfo: (r.kind === 'hml2' || r.kind === 'locus') ? '' : r.teExonInfo });
    body += `<div class="sheet-sec"><h4>Genomic DNA &amp; PCR genotyping flanks</h4>
      <div class="link-bar">
        <button class="act-link" onclick="fetchSheetDna('hg38')">Fetch GRCh38 DNA (.fna)</button><span class="sep-dot">&middot;</span>
        <button class="act-link" onclick="fetchGenotypingFlanks()">Genotyping flanks ±400 bp</button>
      </div>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
    if (linkedGwas.length) {
      body += `<div class="sheet-sec"><h4>Linked GWAS &amp; QTL hits</h4>
        <dl class="kv">${linkedGwas.slice(0, 6).map(g => `<dt>${esc(cleanClassLabel(g.type))}</dt><dd>${esc(g.target)} · ${g.rsid ? linkifyPanBio(g.rsid) : '—'} · r²=${g.r2?.toFixed(2) ?? '—'}${g.stat ? ' · ' + formatGwasStatHtml(g.stat) : ''}</dd>`).join('')}</dl></div>`;
    }
  } else if (r.kind === 'epigenome') {
    const tidParts = String(x.tid || '').split('::');
    const tidSuffix = tidParts.slice(1).join('::');
    const EPI_ALLELE_MAP = {
      'HML2SCAN::HML2_SOLO_LTR': 'HML-2 solo-LTR presence',
      'L1_BOTH_INTACT': 'Dual-intact LINE-1 (ORF1p + ORF2p)',
      'SOLOLTR::PRESENT': 'Solo-LTR presence',
      'STRUCT::PRESENT': 'Element presence',
      'capsid::LONG_ISOFORM': 'Capsid long isoform',
      'env::INTACT_VS_LOST': 'Env ORF (intact vs. lost)',
      'env::RESTORED_ORF': 'Env restored ORF',
      'gag::INTACT_VS_LOST': 'Gag ORF (intact vs. lost)',
      'gag::RESTORED_ORF': 'Gag restored ORF',
      'orf1p::L1_RESTORED_ORF': 'LINE-1 ORF1p restored ORF',
      'orf2p_en::L1_RESTORED_ORF': 'LINE-1 ORF2p endonuclease restored ORF',
      'pol::INTACT_VS_LOST': 'Pol ORF (intact vs. lost)',
      'pol::L1_RESTORED_ORF': 'LINE-1 ORF2p (RT domain) restored ORF',
      'pol::RESTORED_ORF': 'Pol restored ORF',
      'pro::RESTORED_ORF': 'Pro restored ORF',
    };
    const testedAllele = EPI_ALLELE_MAP[tidSuffix] || (tidParts.length >= 3
      ? `${tidParts[1].replace(/^[a-z]/, c => c.toUpperCase())} ${tidParts[2].replace(/_/g, ' ').toLowerCase()}`
          .replace(/\bSOLOLTR\b/gi, 'Solo-LTR').replace(/\borf\b/gi, 'ORF').replace(/\bltr\b/gi, 'LTR').replace(/\btsd\b/gi, 'TSD').replace(/\bsv\b/gi, 'SV')
      : '');
    const epiNotesHtml = formatEpiNotesHtml(x.notes);
    body += `<dl class="kv">
      <dt>Assay</dt><dd>${esc(cleanClassLabel(x.mod))}</dd>
      ${testedAllele ? `<dt>Tested allele</dt><dd>${esc(testedAllele)}</dd>` : ''}
      <dt>Trait ID</dt><dd class="mono">${esc(tidParts[0] || x.tid)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${esc(x.c)}:${x.pos.toLocaleString()}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>${x.eff != null ? 'Effect / FDR q' : 'FDR q'}</dt><dd>${x.eff != null ? `${esc(x.eff)} &middot; ` : ''}q = ${esc(x.q)}</dd>
      <dt>Notes</dt><dd>${epiNotesHtml}</dd>
    </dl></div>`;
    topSchematic = renderEpigenomeSchematicSvg(r);
  } else if (r.kind === 'teorf') {
    const fl = formatOrfLabel(x, x.pt);
    const nh = getOrfVerifiedNh(x);
    const vFreq = getOrfVerifiedFreq(x);
    const nhSrcLbl = x.nh_src === 'singleframe_754_sexgated' ? '754-haplotype sex-gated frame' : (x.nh_src || 'catalog').replace(/_/g, ' ');
    const teProf = getOrfLengthProfile(x);
    const mixedLine = (nh != null && teProf.isMixedFull && teProf.nFull > 0)
      ? `<span class="sub" style="color:#92400e;font-weight:600;">Full-length ${teProf.fullAa || teProf.aa} aa: ${teProf.nFull} / ${nh} (${fmtRatioPct(teProf.nFull, nh)}) &middot; ${Math.max(0, (x.n_int || 0) - teProf.nFull)} partial/frag</span>`
      : '';
    const rateDd = nh != null
      ? `${x.n_int} / ${nh} &middot; ${((vFreq ?? 0) * 100).toFixed(1)}%${mixedLine}<span class="sub">Automated 377-donor strict-ATG &ge;100 aa Pfam-A scan (${esc(nhSrcLbl)}; includes truncated alleles).</span>`
      : `<strong>${x.n_int} intact &middot; rate withheld</strong><span class="sub">${esc(getOrfWithheldNote(x))}</span>`;
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>Record UID</dt><dd class="mono">${esc(r.uid)}</dd>
      <dt>GRCh38 coords</dt><dd class="mono">${fmtCoord(x.c, x.s, x.e)}${fmtSt(x.st)}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Reading frame</dt><dd><strong>${esc(fl.title)}</strong>${fl.note ? ' — ' + esc(fl.note) : ''}<br/><span class="note-line">${esc(humanizePfamDomains(x.dom))}</span></dd>
      <dt>GRCh38 &rarr; Modal</dt><dd>${x.ref_aa} aa &rarr; ${x.mod_aa} aa · max ${x.max_aa} aa</dd>
      ${x.brk ? `<dt>Causal break</dt><dd><strong style="color:var(--warn);">${esc(formatBreakMechanism(x.brk))}</strong> · <span class="mono">${esc(x.brk.v)}</span> (AA ${x.brk.p}/${x.brk.o})</dd>` : ''}
      <dt>&ge;100 aa Pfam ORF</dt><dd>${rateDd}</dd>
      ${(() => {
        const isFragTe = getOrfLengthProfile(x).isFragment;
        const isNonRefTe = Boolean(x.s > 0 && (x.e || x.s) - x.s <= 5 && x.ref_aa === 0);
        const nMiss = nh != null ? Math.max(0, nh - (x.n_int || 0)) : 0;
        const hasUnexplainedMiss = Boolean(x.ref_aa >= 100 && nh && nMiss > (x.n_lost || 0));
        const isShortenedNotAbsent = Boolean(nh && ((x.n_lost > 0 && ((x.n_int || 0) + x.n_lost > nh)) || hasUnexplainedMiss));
        const lostWord = isShortenedNotAbsent ? 'shortened vs. GRCh38' : 'lost';
        const dtLbl = isFragTe
          ? (isShortenedNotAbsent ? 'Extended / Shortened' : 'Extended / Lost')
          : (isNonRefTe ? 'Non-ref / Lost' : (isShortenedNotAbsent ? 'Restored / Shortened' : 'Restored / Lost'));
        const unitLbl = isFragTe
          ? `extended stub hap${x.n_res === 1 ? '' : 's'}`
          : (isNonRefTe ? `non-ref carrier hap${x.n_res === 1 ? '' : 's'}` : `restoration call${x.n_res === 1 ? '' : 's'}`);
        const missBit = (x.ref_aa >= 100 && nMiss > 0 && isShortenedNotAbsent)
          ? ` &middot; ${nMiss} disrupted/absent (${((nMiss / nh) * 100).toFixed(1)}%)`
          : '';
        return `<dt>${dtLbl}</dt><dd>${x.n_res} ${unitLbl}${nh ? ` (${((x.n_res / nh) * 100).toFixed(1)}%)` : ''} &middot; ${x.n_lost} ${lostWord}${nh ? ` (${((x.n_lost / nh) * 100).toFixed(1)}%)` : ''}${missBit}</dd>`;
      })()}
    </dl></div>`;
    topSchematic = renderTeOrfSchematicSvg(r);
    if (nh != null) {
      body += popBars(
        x.afr, x.amr, x.eas, x.eur, x.sas, false, 'HPRC',
        `${fl.title} ≥100 aa Pfam ORF (${x.mod_aa} aa modal)`,
        `% of ${nh} scored HPRC haplotypes per superpopulation carrying a ≥100 aa Pfam-A ATG-ORF (includes truncated alleles) · overall ${((vFreq ?? 0) * 100).toFixed(1)}% (${x.n_int}/${nh})`
      );
    }
    body += `<div class="sheet-sec"><h4>Genomic DNA &amp; PCR genotyping flanks</h4>
      <div class="link-bar">
        <button type="button" class="act-link" onclick="fetchSheetDna('hg38')">Fetch GRCh38 DNA (.fna)</button><span class="sep-dot">&middot;</span>
        <button type="button" class="act-link" onclick="fetchGenotypingFlanks()">Genotyping flanks ±400 bp</button>
      </div>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
  } else if (r.kind === 'tandem_herv') {
    const isChm13 = x.ref_build === 'CHM13';
    topSchematic = renderTandemSchematicSvg(r);
    body += `<dl class="kv">
      <dt>Origin / Source</dt><dd>${esc(r.origin)}</dd>
      <dt>${isChm13 ? 'T2T-CHM13 coords' : 'GRCh38 coords'}</dt><dd class="mono">${fmtCoord(x.chrom, x.start, x.end)}${fmtSt(x.strand)}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Clade / Subfamily</dt><dd><strong>${esc(x.clade || '—')}</strong> · ${esc(x.subfamily || '—')}</dd>
      <dt>GRCh38 architecture</dt><dd class="mono">${esc(x.grch38_arch || '—')}${!isChm13 && x.ref_span_bp ? ` (${x.ref_span_bp.toLocaleString()} bp)` : ''}</dd>
      <dt>CHM13 architecture</dt><dd class="mono">${esc(x.chm13_arch || '—')}${isChm13 && x.ref_span_bp ? ` (${x.ref_span_bp.toLocaleString()} bp)` : ''}</dd>
      ${formatTsdKvRow(r)}
    </dl></div>`;
    body += renderTandem754Section(x);
    body += `<div class="sheet-sec"><h4>Genomic DNA &amp; PCR genotyping flanks</h4>
      <button type="button" class="btn btn-sm" onclick="fetchSheetDna('${isChm13 ? 'hs1' : 'hg38'}')">Fetch ${isChm13 ? 'T2T-CHM13' : 'GRCh38'} DNA (.fna)</button>
      <div id="dna-fetch-box" style="display:none;margin-top:10px;"></div></div>`;
  }

  if (r.kind !== 'tandem_herv' && r.tandem) body += renderTandemArrayTracksSvg(r.tandem) + renderTandem754Section(r.tandem);
  if (r.raw?.tx_fusion) body += renderTxFusionSection(r);
  if (topSchematic) topSchematic = wrapTopSchematicAccessible(topSchematic, r);
  if (topSchematic) body = topSchematic + body;
  body += renderPanGtexBlock(r);
  if (window.renderRc3SheetBlock) body += window.renderRc3SheetBlock(r);
  body += renderFiberSeqBlock(r);
  body += renderNearbyHtml(r);
  body += renderPanRefsHtml(r);

  const linkRow = [];
  const isPinned = compareMap.has(r.uid);
  linkRow.push(`<button class="act-link ${isPinned ? 'active' : ''}" onclick="togglePin('${esc(r.uid)}');openRecordSheet(DB.byUid['${esc(r.uid)}'])">${isPinned ? '✓ Pinned to compare' : '+ Pin to compare'}</button>`);
  if (r.chrom && r.chrom.startsWith('chr') && r.start > 0 && r.refGenome !== 'CHM13') {
    const posStr = `${r.chrom}:${Math.max(1, r.start - 500)}-${Math.max(r.end, r.start + 500) + 500}`;
    linkRow.push(`<a class="act-link" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${posStr}" target="_blank" rel="noopener">UCSC hg38 ${bi('box-arrow-up-right', 11)}</a>`);
    linkRow.push(`<a class="act-link" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${posStr}&hubUrl=${encodeURIComponent(FIBER_HUB_URL)}" target="_blank" rel="noopener">UCSC + Fiber-seq Hub ${bi('box-arrow-up-right', 11)}</a>`);
  }
  if (r.chm13) {
    linkRow.push(`<a class="act-link" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hs1&position=${encodeURIComponent(r.chm13.replace(/,/g, ''))}" target="_blank" rel="noopener">UCSC T2T-CHM13 ${bi('box-arrow-up-right', 11)}</a>`);
  }
  const rawEpSearch = r.kind === 'hml2'
    ? (r.raw.alias ? (r.raw.alias.split(',').find(a => /ERVK/i.test(a)) || r.raw.alias.split(',')[0]).trim() : 'HML-2')
    : (/^(Non-ref|L1)$/i.test(r.name.split(' ')[0]) ? cleanSubLabel(r.raw?.sub || r.raw?.fam || r.name).split(' ')[0] : r.name.split(' ')[0]);
  const epSearch = /^(RT|HERV-HMM)$/i.test(rawEpSearch)
    ? (r.cat === 'herv' ? 'HERV' : 'Retroelement')
    : (/^L1$/i.test(rawEpSearch) ? 'LINE-1' : rawEpSearch);
  linkRow.push(`<a class="act-link" href="https://dmworstell.github.io/DarkEpi/#find?q=${encodeURIComponent(epSearch)}&from=pandark" target="_blank" rel="noopener">Search DarkEpi for ${esc(epSearch)} ${bi('box-arrow-up-right', 11)}</a>`);
  body += `<div class="link-bar" style="padding-top:10px;border-top:1px solid var(--line-soft);">${linkRow.join('<span class="sep-dot">&middot;</span>')}</div>`;

  const strandWord = r.strand === '+' ? 'Plus strand' : (r.strand === '-' ? 'Minus strand' : '');
  const isCleanHml2 = r.kind === 'hml2' && x.loc;
  const headerTitle = isCleanHml2
    ? `HML-2 ${formatHml2CanonicalShort(x.loc)}${x.alias ? ' (' + x.alias + ')' : ''}`
    : r.name;
  const subParts = [];
  if (isCleanHml2) {
    subParts.push(r.refGenome || 'GRCh38');
    if (strandWord) subParts.push(strandWord);
    if (r.chrom && r.start > 0) subParts.push(fmtCoord(r.chrom, r.start, r.end));
    else if (r.chm13) subParts.push(r.chm13);
  } else {
    const subSeen = new Set();
    [r.typeLabel, ...(r.typeSub ? String(r.typeSub).split(' · ') : []), ...(r.subId ? String(r.subId).split(' · ') : [])].forEach(tok => {
      const t = String(tok || '').trim();
      if (!t) return;
      if (/^(?:GEVE|DISCOV|POLYLTR|KCON_NOVEL|LINE1|HML2_SCAN|CURATED)_/i.test(t) && r.name && r.name !== t) return;
      const k = t.toLowerCase();
      if (subSeen.has(k)) return;
      subSeen.add(k);
      subParts.push(t);
    });
  }
  openSheet(headerTitle, subParts.join(' · '), body);
  if (pushUrl) syncUrlState(true);
  if (LOCUS_STRAT_STATE) updateLocusStratifier();
  if (document.getElementById('pan-gtex-sec')) fetchLivePanGtex(r);
  if (document.getElementById('rc3-sheet-sec') && window.loadRc3SheetBlock) window.loadRc3SheetBlock(r);
  if (document.getElementById('fiberseq-lineage-box')) fetchLiveFiberSeqLineages(r);
  if (document.getElementById('rna-te-arch-host')) loadRnaTeArchitecture(r);
  if (LOCUS_VIEW.uid === r.uid && document.getElementById('locus-track-svg-host')) {
    renderLocalLocusTrackInto();
    initLocusTrackControls();
  }
  if (openedOnBootstrap && window.panCatalogReady && !navOpts?._skipBootstrapRefresh) {
    const targetUid = r.uid;
    window.panCatalogReady.then(() => {
      const sh = document.getElementById('sheet');
      const fullRec = DB.byUid[targetUid];
      if (fullCatalogLoaded && fullRec && currentSheetUid === targetUid && sh && sh.classList.contains('open')) {
        openRecordSheet(fullRec, false, { fromBack: true, _skipDetailWait: true, _skipBootstrapRefresh: true });
      }
    }).catch(() => {});
  }
}

function exportCurrentSheetRecord() {
  if (!currentSheetUid && compareMap.size) return exportCompare('tsv');
  const r = DB.byUid[currentSheetUid];
  if (!r) return;
  const { hdr, rows } = buildUnifiedExportRows([r]);
  exportTable(hdr, rows, `PanDarkDB_${r.name.replace(/[^A-Za-z0-9._-]+/g, '_')}`, 'tsv');
}

async function copyCurrentSheetLink() {
  if (!currentSheetUid) return;
  const url = `${window.location.origin}${window.location.pathname}#browse?uid=${encodeURIComponent(currentSheetUid)}`;
  const ok = await copyTextSafe(url);
  const btn = document.getElementById('sheet-copy-btn');
  if (btn) {
    btn.textContent = ok ? 'Copied link' : 'Copy failed';
    setTimeout(() => { btn.textContent = 'Copy link'; }, 2000);
  }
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
  dl(`PanDarkDB_HPRC_${filteredFasta.length}seqs.tsv`, ['release_date\trelease_id\tid\tlen_aa\tdesc\tseq'].concat(filteredFasta.map(r => `${PAN_BUILD_DATE}\t${PAN_RELEASE_ID}\t${r.id}\t${r.seq.length}\t${r.desc}\t${r.seq}`)).join('\n'), 'text/tab-separated-values');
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

function setBackgroundInert(isInert) {
  document.querySelectorAll('header.site-header, main, footer.site-footer').forEach(el => {
    el.inert = Boolean(isInert);
    if (isInert) el.setAttribute('aria-hidden', 'true');
    else el.removeAttribute('aria-hidden');
  });
}

function getFocusableElements(container) {
  if (!container) return [];
  const sel = 'a[href], button:not([disabled]), input:not([disabled]):not([type="hidden"]), select:not([disabled]), textarea:not([disabled]), [tabindex]:not([tabindex="-1"]), summary';
  return [...container.querySelectorAll(sel)].filter(el => el.offsetParent !== null && !el.closest('[inert], [hidden], [aria-hidden="true"]'));
}

function openSheet(title, sub, html) {
  const sheet = document.getElementById('sheet');
  if (!sheet.classList.contains('open')) {
    savedScrollY = window.scrollY;
    lastFocusedEl = document.activeElement;
  }
  const citeBox = document.getElementById('sheet-cite-box');
  if (citeBox) citeBox.style.display = 'none';
  const titleEl = document.getElementById('sheet-title');
  titleEl.textContent = title;
  document.getElementById('sheet-sub').textContent = sub;
  const bodyEl = document.getElementById('sheet-body');
  bodyEl.innerHTML = html;
  bodyEl.scrollTop = 0;

  // Build accessible in-drawer section jump links (desktop) and single select (mobile)
  const jumpEl = document.getElementById('sheet-jump');
  if (jumpEl) {
    const secs = [...bodyEl.querySelectorAll('.sheet-sec')];
    const items = [];
    secs.forEach((sec, idx) => {
      if (sec.style.display === 'none' || sec.hidden) return;
      const h4 = sec.querySelector('h4');
      if (!h4) return;
      const id = sec.id || `sheet-sec-${idx}`;
      sec.id = id;
      const rawTxt = h4.textContent.replace(/·.*$/, '').replace(/\([^)]*\)/g, '').replace(/\s*\?\s*$/, '').replace(/\s{2,}/g, ' ').trim();
      const shortTxt = trimText(rawTxt, 26);
      items.push({ id, shortTxt });
    });
    if (items.length >= 3) {
      const links = items.map(it => `<button type="button" class="act-link" style="font-size:12px;" onclick="document.getElementById('${it.id}')?.scrollIntoView({behavior:'smooth',block:'start'})">${esc(it.shortTxt)}</button>`);
      const opts = items.map(it => `<option value="${esc(it.id)}">${esc(it.shortTxt)}</option>`).join('');
      jumpEl.innerHTML = `<div class="sheet-jump-links"><span>Jump to:</span> ${links.join('<span class="sep-dot">&middot;</span>')}</div>
        <label class="sheet-jump-select-wrap"><span class="sr-only">Jump to section</span><select class="sheet-jump-select" aria-label="Jump to section" onchange="if(this.value){document.getElementById(this.value)?.scrollIntoView({behavior:'smooth',block:'start'});this.selectedIndex=0;}"><option value="">Jump to section…</option>${opts}</select></label>`;
      jumpEl.style.display = 'flex';
    } else {
      jumpEl.innerHTML = '';
      jumpEl.style.display = 'none';
    }
  }

  document.getElementById('backdrop').classList.add('open');
  sheet.inert = false;
  sheet.setAttribute('aria-hidden', 'false');
  sheet.classList.add('open');
  setBackgroundInert(true);
  updateSheetBackButton();
  requestAnimationFrame(() => titleEl.focus({ preventScroll: true }));
}

function updateSheetBackButton() {
  const btn = document.getElementById('sheet-back-btn');
  const lbl = document.getElementById('sheet-back-label');
  if (!btn || !lbl) return;
  if (sheetHistory.length > 0) {
    const prev = sheetHistory[sheetHistory.length - 1];
    const txt = `Back to ${trimText(prev.title || 'previous', 28)}`;
    lbl.textContent = txt;
    btn.title = `Back to ${prev.title || 'previous view'}`;
    btn.setAttribute('aria-label', btn.title);
  } else {
    const tab = getActiveTabId();
    const target = tab === 'browse' ? (activeLookupMode ? 'results' : 'catalog')
      : (tab === 'expr' ? 'expression' : (tab === 'donors' ? 'donors' : (tab === 'gwas' ? 'GWAS' : (tab === 'downloads' || tab === 'data' ? 'downloads' : 'catalog'))));
    const txt = `Back to ${target}`;
    lbl.textContent = txt;
    btn.title = txt;
    btn.setAttribute('aria-label', txt);
  }
}

window.panRegisterExprSheet = function (entry, navOpts = null) {
  const sheet = document.getElementById('sheet');
  if (sheet && sheet.classList.contains('open') && !navOpts?.fromBack && currentSheetEntry) {
    sheetHistory.push(currentSheetEntry);
    if (sheetHistory.length > 25) sheetHistory.shift();
  }
  currentSheetUid = '';
  currentSheetEntry = entry;
  setPanSheetRecordActionsVisible(false, false);
  syncUrlState(false);
};

function goSheetBack() {
  if (sheetHistory.length > 0) {
    const prev = sheetHistory.pop();
    if (prev.mode === 'compare') {
      openCompareSheet({ fromBack: true });
      return;
    }
    if (prev.mode === 'expr') {
      if (typeof prev.restore === 'function') {
        prev.restore();
      } else {
        currentSheetUid = '';
        currentSheetEntry = prev;
        setPanSheetRecordActionsVisible(false, false);
        openSheet(prev.title || 'Expression', prev.sub || '', prev.html || '');
        syncUrlState(false);
      }
      return;
    }
    const rec = prev.uid ? DB.byUid[prev.uid] : null;
    if (rec) {
      openRecordSheet(rec, true, { fromBack: true });
      return;
    }
  }
  closeSheet(true);
}

function closeSheet(pushUrl = true) {
  const sheet = document.getElementById('sheet');
  const wasOpen = sheet.classList.contains('open');
  sheetHistory = [];
  currentSheetEntry = null;
  document.getElementById('backdrop').classList.remove('open');
  sheet.classList.remove('open');
  sheet.inert = true;
  sheet.setAttribute('aria-hidden', 'true');
  setBackgroundInert(false);
  const citeBox = document.getElementById('sheet-cite-box');
  if (citeBox) citeBox.style.display = 'none';
  currentSheetUid = '';
  if (wasOpen && pushUrl) syncUrlState(false);
  if (wasOpen) {
    window.scrollTo({ top: savedScrollY, behavior: 'instant' });
    if (lastFocusedEl && typeof lastFocusedEl.focus === 'function' && document.contains(lastFocusedEl)) {
      const target = lastFocusedEl;
      lastFocusedEl = null;
      requestAnimationFrame(() => target.focus({ preventScroll: true }));
    } else {
      lastFocusedEl = null;
    }
  } else {
    lastFocusedEl = null;
  }
}
document.addEventListener('keydown', e => {
  const sheet = document.getElementById('sheet');
  if (e.key === 'Escape') {
    if (document.getElementById('facet-rail')?.classList.contains('mobile-open')) toggleMobileFilters(false);
    else if (sheet?.classList.contains('open')) closeSheet(true);
  } else if (e.key === 'Tab' && sheet?.classList.contains('open')) {
    const focusables = getFocusableElements(sheet);
    if (!focusables.length) { e.preventDefault(); return; }
    const first = focusables[0];
    const last = focusables[focusables.length - 1];
    if (e.shiftKey) {
      if (document.activeElement === first || !sheet.contains(document.activeElement) || document.activeElement === document.getElementById('sheet-title')) {
        e.preventDefault();
        last.focus();
      }
    } else if (document.activeElement === last || !sheet.contains(document.activeElement)) {
      e.preventDefault();
      first.focus();
    }
  }
});

function dl(name, data, mime) {
  const blob = (typeof Blob === 'function' && data instanceof Blob)
    ? data
    : new Blob(Array.isArray(data) ? data : [data], { type: mime });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 10000);
}

init();
