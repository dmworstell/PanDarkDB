// PanDarkDB — Human Pangenome Variation of Dark-Genome & Transposon Elements
const DB = {
  unified: [], fasta: [], donors: [], gwasAll: [],
  cytobands: [], cytoByName: {},
  traitsByLocus: {}, orfsByLocus: {}, epiByLocus: {}, gwasByLocus: {}, l1ByLocus: {},
  byUid: {},
};

const PAGE_SIZE = 50;
let lookupMode = 'single';
let lookupHitsAll = [];
let lookupHits = [];
let lookupSubFilter = 'all';
let lookupPage = 1;
let browseHits = [];
let bPage = 1;
let donorHits = [];
let dPage = 1;
let featuredPicks = [];
let filteredFasta = [];
let currentSheetUid = '';

const SORT_STATE = {
  featured: { col: 'var', dir: 1 },
  lookup:   { col: 'var', dir: 1 },
  browse:   { col: 'var', dir: 1 },
  donors:   { col: 'herv_orf', dir: -1 },
};

const DIAMOND_BOTH = '<svg width="8" height="11" viewBox="0 0 8 11" style="vertical-align:-1px"><path d="M4 0L7.5 4.2H0.5Z" fill="currentColor" opacity="0.45"/><path d="M4 11L0.5 6.8H7.5Z" fill="currentColor" opacity="0.45"/></svg>';
const DIAMOND_ASC  = '<svg width="8" height="11" viewBox="0 0 8 11" style="vertical-align:-1px"><path d="M4 0L7.5 4.2H0.5Z" fill="currentColor"/><path d="M4 11L0.5 6.8H7.5Z" fill="currentColor" opacity="0.22"/></svg>';
const DIAMOND_DESC = '<svg width="8" height="11" viewBox="0 0 8 11" style="vertical-align:-1px"><path d="M4 0L7.5 4.2H0.5Z" fill="currentColor" opacity="0.22"/><path d="M4 11L0.5 6.8H7.5Z" fill="currentColor"/></svg>';

const EXAMPLE_SETS = {
  hml2_1q22: { mode: 'single', text: 'HML-2 1q22' },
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
    text: 'rs12030596\nrs1952527\nrs10903129\nrs11191548',
  },
  cancer: {
    mode: 'batch',
    text: 'ERVV-2\nRP4-718J7.4\nRP4-566L20.1\nLINC01531\nLINC00520\nRP11-297P16.4',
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

function switchTab(id) {
  document.querySelectorAll('.nav-btn').forEach(b => b.classList.toggle('active', b.dataset.tab === id));
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.toggle('active', p.id === `tab-${id}`));
  if (!window.location.hash.startsWith(`#${id}?`)) window.location.hash = id;
  if (id === 'browse') renderBrowse();
  if (id === 'donors') renderDonors();
}
document.querySelectorAll('.nav-btn').forEach(b => b.addEventListener('click', () => switchTab(b.dataset.tab)));

function setLookupMode(mode) {
  lookupMode = mode;
  document.getElementById('mode-single-btn').classList.toggle('active', mode === 'single');
  document.getElementById('mode-batch-btn').classList.toggle('active', mode === 'batch');
  document.getElementById('lookup-single-box').style.display = mode === 'single' ? 'block' : 'none';
  document.getElementById('lookup-batch-box').style.display = mode === 'batch' ? 'block' : 'none';
}

async function fetchJsonMaybeGz(path) {
  const sep = path.includes('?') ? '&' : '?';
  const res = await fetch(`${path}${sep}v=3.0`);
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

function popDeltaText(afr, amr, eas, eur, sas, isPct100 = true) {
  const vals = [['AFR', afr], ['AMR', amr], ['EAS', eas], ['EUR', eur], ['SAS', sas]]
    .filter(([, v]) => v != null && !Number.isNaN(Number(v)))
    .map(([k, v]) => [k, isPct100 ? Number(v) : Number(v) * 100]);
  if (vals.length < 2) return '';
  vals.sort((a, b) => b[1] - a[1]);
  const hi = vals[0], lo = vals[vals.length - 1];
  if (hi[1] - lo[1] < 8) return '';
  return `${hi[0]} ${Math.round(hi[1])}% vs. ${lo[0]} ${Math.round(lo[1])}%`;
}

function statusDot(tier, label) {
  const cls = tier === 'nonref' ? 'dot-accent' : (tier === 'divergent' || tier === 'variable' ? 'dot-warn' : (tier === 'conserved' ? 'dot-ok' : 'dot-muted'));
  return `<span class="status"><span class="dot ${cls}"></span>${esc(label)}</span>`;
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
    LINE1_ACTIVE_RC: 'Active LINE-1 (ORF1+ORF2)',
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
    transcribed_processed_pseudogene: 'Transcribed pseudogene',
    lincRNA: 'lncRNA',
    antisense: 'Antisense RNA',
    sense_intronic: 'Intronic ncRNA',
    TEC: 'Uncharacterized RNA',
    PacBio_5mC_Screen: '5mC methylation',
    PacBio_5mC_127SoloLTR: 'Solo-LTR 5mC',
    Kinnex_LongRead_RNA: 'Long-read RNA',
    HiC_TAD_Insulation: '3D chromatin (Hi-C)',
    FiberSeq_FIRE: 'Chromatin accessibility (FIRE)',
    hml2_nonref_scan: 'Non-ref HPRC insertion',
    provirus: 'Provirus',
    HML2_PROVIRUS: 'Provirus',
    solo_ltr: 'Solo-LTR',
    HML2_SOLO_LTR: 'Solo-LTR',
    empty_site: 'Polymorphic (empty in GRCh38)',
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
  COAD: 'Colorectal', READ: 'Rectal', STAD: 'Stomach', LUAD: 'Lung (adeno)', LUSC: 'Lung (squamous)',
  UVM: 'Uveal melanoma', LIHC: 'Liver (HCC)', CHOL: 'Bile duct', OV: 'Ovarian', BRCA: 'Breast',
  THYM: 'Thymoma', DLBC: 'Lymphoma', UCS: 'Uterine', UCEC: 'Endometrial', CESC: 'Cervical',
  GBM: 'Glioblastoma', LGG: 'Glioma', BLCA: 'Bladder', PAAD: 'Pancreatic', PRAD: 'Prostate',
  KIRC: 'Kidney (clear cell)', KIRP: 'Kidney (papillary)', KICH: 'Kidney (chromophobe)',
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
  return s.replace(/\(p90=[^)]+\)/g, '').replace(/\b([A-Z]{2,4}):(\d+(?:\.\d+)?)%/g, (_, c, p) => `${TCGA_NAME[c] || c} (${Math.round(Number(p))}%)`).replace(/;\s*/g, ', ').trim();
}

function buildUnifiedIndex(ncorfs, noncoding, loci, teorfs, traits, sololtr, epigenome, gwas, hml2, line1) {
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

  // 0. HML-2 Reference & Polymorphic Elements (322 — with Type 1 Δ292/Np9 vs. Type 2 Rec distinction!)
  hml2.forEach(x => {
    hml2Ids.add(x.id);
    const band = findBand(x.c, x.s);
    const tr = topTraitByLoc[x.id];
    const gList = gwasByLoc[x.id] || [];
    const pf = (x.pf ?? 0) * 100;
    const isEmptyRef = x.et === 'empty_site' || x.src === 'HPRC_R3_netnew' || x.src === 'NOVEL_NONREF_LTR5_HS_SOLO_LTR';
    const isPoly = (pf > 0.5 && pf < 98.5) || (x.prv > 0 && x.sltr > 0) || Boolean(tr);
    const fst = tr ? (tr.fst ?? x.fst ?? 0) : (x.fst ?? 0);
    const varTier = isEmptyRef ? 'nonref' : (fst >= 0.14 ? 'divergent' : (isPoly ? 'variable' : 'conserved'));
    const varLabel = isEmptyRef ? 'Absent from GRCh38' : (fst >= 0.14 ? 'Ancestry-divergent' : (isPoly ? 'Polymorphic' : 'Fixed / conserved'));

    const pDelta = tr
      ? popDeltaText(tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false)
      : popDeltaText(x.afr, null, x.eas, x.eur, null, false);

    let how = '';
    if (isEmptyRef) {
      how = `Non-ref insertion present in ${pf.toFixed(1)}% of haplotypes (${x.np}/${x.nh})` + (pDelta ? ` · ${pDelta}` : '');
    } else if (x.prv > 0 && x.sltr > 0) {
      how = `Structurally variable: ${x.prv} provirus vs. ${x.sltr} solo-LTR haplotypes` + (pDelta ? ` (${pDelta})` : '');
    } else if (tr) {
      how = `${cleanClassLabel(tr.cat)} (${Math.round((tr.af ?? 0) * 100)}% global)` + (pDelta ? ` · ${pDelta}` : '');
    } else {
      how = `Present in ${Math.round(pf)}% of haplotypes (${cleanClassLabel(x.et).toLowerCase()})` + (pDelta ? ` · ${pDelta}` : '');
    }

    const ftClean = (x.ft && x.ft !== 'none' && x.ft !== 'nonref_scan') ? x.ft : '';
    const gwasTxt = x.gwas || (tr && tr.tgw) || (gList[0] ? `${gList[0].target} (${gList[0].rsid})` : '');
    let note = gwasTxt ? `GWAS: ${trimText(gwasTxt, 48)}` : (ftClean ? `ORFs: ${ftClean}` : (x.et === 'hml2_nonref_scan' ? 'Non-ref HPRC insertion' : 'Non-coding / solo-LTR'));
    if (tr && tr.ttier === 'UNTAGGED') note = 'Long-read only (missed by SNPs)';
    else if (tr && tr.r2 != null && !note.startsWith('GWAS')) note = `SNP-tagged (r² = ${tr.r2.toFixed(2)}) · ${note}`;

    const canonicalShort = x.loc ? x.loc.replace(/^HML-2_/, '') : '';
    const firstAlias = x.alias ? x.alias.split(',')[0].trim() : '';
    let displayName = x.id;
    if (x.loc && firstAlias) displayName = `HML-2 ${canonicalShort} (${firstAlias})`;
    else if (x.loc) displayName = `HML-2 ${canonicalShort}`;

    // Explicit Type 1 vs Type 2 sub-label right in the table!
    let typeSub = cleanClassLabel(x.et);
    if (x.pt === 'Type 1') typeSub = 'Type 1 (Δ292 · Np9)';
    else if (x.pt === 'Type 2') typeSub = 'Type 2 (Rec · Env)';

    const rsids = gList.map(g => g.rsid).filter(Boolean).join(' ');
    const gwasTargets = gList.map(g => g.target).filter(Boolean).join(' ');
    const ptSearch = x.pt === 'Type 1' ? 'type1 type 1 delta292 d292 np9 pol-env' : (x.pt === 'Type 2' ? 'type2 type 2 rec canonical env' : 'solo-ltr noncoding');
    const teleNames = x.loc ? `${x.loc} ${x.loc.replace('HML-2_', 'HML2_')} ${x.loc.replace('HML-2_', 'HERVK_')} ${canonicalShort}` : '';

    unified.push({
      uid: `hml2:${x.id}`, cat: 'herv', band,
      name: displayName, subId: displayName !== x.id ? x.id : (x.alias || cleanClassLabel(x.et)),
      chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
      typeLabel: 'HERV-K (HML-2)', typeSub, hml2Type: x.pt || '',
      varTier, varLabel, how, note,
      globalFreq: tr ? tr.af : x.pf,
      afr: tr ? tr.afr : x.afr, amr: tr ? tr.amr : null, eas: tr ? tr.eas : x.eas, eur: tr ? tr.eur : x.eur, sas: tr ? tr.sas : null,
      tagSnp: tr?.tag || gList[0]?.rsid || '', tagR2: tr?.r2 ?? gList[0]?.r2 ?? null,
      untagged: tr ? tr.ttier === 'UNTAGGED' : false,
      hasGwas: Boolean(x.gwas || gList.length || (tr && (tr.ngw || tr.nqtl))),
      isQuiet: false, isActiveL1: false,
      search: `${x.id} ${displayName} ${teleNames} ${band} ${x.alias || ''} ${ptSearch} hml2 hml-2 herv herv-k ${x.et} ${x.c} ${x.ft} ${x.gwas} ${rsids} ${gwasTargets} ${tr ? tr.tgw + ' ' + tr.tqtl + ' ' + tr.tag : ''}`.toLowerCase(),
      raw: x, trait: tr, kind: 'hml2',
    });
  });

  // 1. Non-canonical & Non-reference ORFs (7,391)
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
      how = `${x.aa} aa non-ref ORF (${x.ref_aa} aa in GRCh38)` + (pDelta ? ` · ${pDelta}` : ` · ${Math.round(intact)}% global`);
    } else if (intact >= 99.5 && gap < 5) {
      how = `Intact ${x.aa} aa ORF across human ancestries (${intact.toFixed(1)}%)`;
    } else {
      const lof = (x.edits || '').split('|')[0].replace(/^LoF:\s*/, '').trim();
      how = `Intact in ${Math.round(intact)}% of haplotypes` + (pDelta ? ` (${pDelta})` : '') + (lof && lof !== 'none' ? ` · ${lof}` : '');
    }

    const quiet = x.gtex !== null && x.gtex <= 0.5;
    const note = cleanCancerText(x.cancer) || (quiet ? 'Quiet in healthy organs' : (x.tis ? `Expressed in ${x.tis}` : 'GENCODE Ribo-seq'));
    const cLbl = cleanClassLabel(x.cls);
    const typeLabel = cLbl.toLowerCase().includes('orf') ? cLbl : `${cLbl} ORF`;

    unified.push({
      uid: `orf:${x.id}`, cat: 'ncorf',
      name: x.sym, subId: x.id, chrom: x.c, start: x.s || 0, end: x.e || 0, strand: x.st || '',
      typeLabel, typeSub: `${x.aa} aa`, hml2Type: '',
      varTier, varLabel, how, note,
      globalFreq: intact / 100,
      afr: x.afr != null ? x.afr / 100 : null, amr: x.amr != null ? x.amr / 100 : null,
      eas: x.eas != null ? x.eas / 100 : null, eur: x.eur != null ? x.eur / 100 : null, sas: x.sas != null ? x.sas / 100 : null,
      tagSnp: '', tagR2: null,
      untagged: isNonref, hasGwas: false, isQuiet: quiet, isActiveL1: false,
      search: `${x.sym} ${x.id} ${(x.ensg || '').split('.')[0]} ${x.c} ${x.cls} ${x.cancer} ${expandCancerSearch(x.cancer)} ${x.edits}`.toLowerCase(),
      raw: x, kind: 'ncorf',
    });
  });

  // 2. Non-coding Dark Transcripts (1,992)
  noncoding.forEach(x => {
    const quiet = (x.gtex ?? 99) <= 0.5;
    unified.push({
      uid: `ncg:${x.ensg}`, cat: 'noncoding',
      name: x.sym, subId: x.ensg, chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
      typeLabel: cleanClassLabel(x.bt), typeSub: x.ribo ? 'Overlaps Ribo-seq' : 'Non-coding RNA', hml2Type: '',
      varTier: 'noncoding', varLabel: 'Non-coding locus',
      how: `${(x.bp / 1000).toFixed(1)} kb transcript (${x.ribo ? 'with translated smORF' : 'no known coding ORF'})`,
      note: x.top ? `Tumor RNA: ${cleanCancerText(x.top.split(';')[0])}` : (quiet ? 'Quiet in healthy organs' : `Max GTEx: ${x.gtis}`),
      globalFreq: null, afr: null, amr: null, eas: null, eur: null, sas: null, tagSnp: '', tagR2: null,
      untagged: false, hasGwas: false, isQuiet: quiet, isActiveL1: false,
      search: `${x.sym} ${(x.ensg || '').split('.')[0]} ${x.bt} ${x.c} ${x.bc || ''} ${x.top} ${expandCancerSearch((x.bc || '') + ' ' + (x.top || ''))}`.toLowerCase(),
      raw: x, kind: 'noncoding',
    });
  });

  // 3. Master TE & Retroelement Structural Loci (9,988 — enriched with LINE-1 active dual-intact ORF1+ORF2 catalog!)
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
      how = `Dual-intact active L1 (ORF1 ${l1.o1h}/754 · ORF2 ${l1.o2h}/754)` + (pDelta ? ` · ${pDelta}` : '');
    } else if (x.prv > 0 && x.sltr > 0) {
      how = `Structurally variable: ${x.prv} provirus vs. ${x.sltr} solo-LTR haplotypes` + (pDelta ? ` (${pDelta})` : '');
    } else if (pf < 98) {
      how = `Insertion present in ${Math.round(pf)}% of haplotypes` + (pDelta ? ` (${pDelta})` : '');
    } else if (tr) {
      how = `${cleanClassLabel(tr.cat)} (${Math.round((tr.af ?? 0) * 100)}% allele freq)` + (pDelta ? ` · ${pDelta}` : '');
    } else {
      how = `Fixed locus (${Math.round(pf)}% present)` + (x.nf ? ` · ${x.nf} intact Pfam ORF${x.nf > 1 ? 's' : ''}` : ' · non-coding');
    }

    const untagged = tr ? tr.ttier === 'UNTAGGED' : (l1 && l1.r2 != null ? l1.r2 < 0.5 : false);
    const hasGwas = Boolean(x.gw || x.qtl || gList.length);
    const r2Val = tr?.r2 ?? l1?.r2 ?? null;
    let note = untagged ? 'Long-read only (missed by SNPs)' : (r2Val != null ? `SNP-tagged (r² = ${r2Val.toFixed(2)})` : 'Fixed reference locus');
    if (tr && tr.tgw) note = `GWAS: ${trimText(tr.tgw, 46)}`;
    else if (gList[0]) note = `${cleanClassLabel(gList[0].type)}: ${trimText(gList[0].target, 44)}`;
    else if (tr && tr.tqtl) note = `eQTL/sQTL: ${trimText(tr.tqtl, 44)}`;

    const rsids = gList.map(g => g.rsid).filter(Boolean).join(' ');
    const gwasTargets = gList.map(g => g.target).filter(Boolean).join(' ');

    unified.push({
      uid: `loc:${x.id}`, cat, band,
      name: x.id, subId: `${x.sub}${x.gn ? ' · near ' + x.gn : ''}`,
      chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
      typeLabel: cleanClassLabel(x.cls), typeSub: isActiveL1 ? `${x.sub} · Dual-intact RC` : x.sub, hml2Type: '',
      varTier, varLabel, how, note,
      globalFreq: tr?.af ?? l1?.af ?? x.pf,
      afr: tr?.afr ?? l1?.afr ?? null, amr: tr?.amr ?? l1?.amr ?? null,
      eas: tr?.eas ?? l1?.eas ?? null, eur: tr?.eur ?? l1?.eur ?? null, sas: tr?.sas ?? l1?.sas ?? null,
      tagSnp: tr?.tag || gList[0]?.rsid || '', tagR2: r2Val,
      untagged, hasGwas, isQuiet: false, isActiveL1,
      search: `${x.id} ${band} ${x.fam} ${x.sub} ${x.gn} ${x.gc} ${x.c} ${cleanClassLabel(x.cls)} ${isActiveL1 ? 'active dual-intact l1 retrotransposition' : ''} ${rsids} ${gwasTargets} ${tr ? tr.tgw + ' ' + tr.tqtl + ' ' + tr.tag : ''}`.toLowerCase(),
      raw: x, trait: tr, l1, kind: 'locus',
    });
  });

  // 4. Polymorphic Non-Coding Solo-LTRs (217)
  sololtr.forEach(x => {
    const gList = gwasByLoc[x.lid] || [];
    const pDelta = popDeltaText(x.afr, x.amr, x.eas, x.eur, x.sas, false);
    const fst = x.fst ?? 0;
    const rsids = gList.map(g => g.rsid).filter(Boolean).join(' ');
    unified.push({
      uid: `sltr:${x.lid}`, cat: 'sololtr',
      name: x.lid, subId: `${x.sub} · ${x.bp} bp solo-LTR`,
      chrom: x.c, start: x.s, end: x.e, strand: '',
      typeLabel: 'Solo-LTR (non-coding)', typeSub: x.fam, hml2Type: '',
      varTier: fst >= 0.15 ? 'divergent' : 'variable',
      varLabel: fst >= 0.15 ? 'Ancestry-divergent' : 'Polymorphic',
      how: `Non-coding LTR present at ${Math.round((x.af ?? 0) * 100)}%` + (pDelta ? ` (${pDelta})` : ''),
      note: x.gwas ? `GWAS: ${trimText(x.gwas, 46)}` : (x.ccre ? `ENCODE regulatory element (${x.ccre})` : (x.mc5 != null ? `Flanking 5mC shift (${x.mc5})` : 'Polymorphic regulatory LTR')),
      globalFreq: x.af, afr: x.afr, amr: x.amr, eas: x.eas, eur: x.eur, sas: x.sas,
      tagSnp: gList[0]?.rsid || '', tagR2: x.r2 ?? null,
      untagged: x.r2 == null || x.r2 < 0.5, hasGwas: Boolean(x.gwas || gList.length), isQuiet: false, isActiveL1: false,
      search: `${x.lid} ${x.tid} ${x.fam} ${x.sub} ${x.c} ${x.gwas} ${x.ccre} ${rsids}`.toLowerCase(),
      raw: x, kind: 'sololtr',
    });
  });

  // 5. Epigenome, Methylation, Chromatin & Long-Read RNA (76)
  epigenome.forEach(x => {
    unified.push({
      uid: `epi:${x.mod}:${x.tid}`, cat: 'epigenome',
      name: x.tid.split('::')[0], subId: `${x.sub} · ${cleanClassLabel(x.mod)}`,
      chrom: x.c, start: x.pos, end: x.pos + 500, strand: '',
      typeLabel: cleanClassLabel(x.mod), typeSub: x.fam, hml2Type: '',
      varTier: 'variable', varLabel: 'Regulatory variant',
      how: `Allele freq ${Math.round((x.af ?? 0) * 100)}% · alters ${cleanClassLabel(x.mod).toLowerCase()} (effect ${x.eff})`,
      note: trimText(x.notes.replace(/;priority=NA/g, ''), 52),
      globalFreq: x.af, afr: null, amr: null, eas: null, eur: null, sas: null, tagSnp: '', tagR2: null,
      untagged: false, hasGwas: true, isQuiet: false, isActiveL1: false,
      search: `${x.mod} ${x.tid} ${x.fam} ${x.sub} ${x.c} ${x.notes}`.toLowerCase(),
      raw: x, kind: 'epigenome',
    });
  });

  // 6. All 16,013 Pfam-verified TE ORFs (accessible via Browse -> All TE ORFs or exact lookup)
  teorfs.forEach(x => {
    const rescued = x.n_res > 0;
    const pDelta = popDeltaText(x.afr, x.amr, x.eas, x.eur, x.sas, false);
    const varTier = rescued ? 'nonref' : ((x.fst ?? 0) >= 0.15 ? 'divergent' : (x.poly ? 'variable' : 'conserved'));
    const varLabel = rescued ? 'Rescued vs. GRCh38' : ((x.fst ?? 0) >= 0.15 ? 'Ancestry-divergent' : (x.poly ? 'Polymorphic ORF' : 'Conserved ORF'));
    const ftLbl = (x.ft === 'env' && x.pt === 'Type 1')
      ? ((x.env_cls || '').includes('fusion') ? 'pol–env (Type 1 Δ292)' : 'env (Type 1 Δ292)')
      : (x.ft === 'env' && x.pt === 'Type 2' ? 'env (Type 2)' : x.ft);
    const how = rescued
      ? `Disrupted in GRCh38 (${x.ref_aa} aa) → intact ${x.mod_aa} aa in ${x.n_res} haplotypes`
      : (x.env_cls ? `${x.env_cls} · ${x.mod_aa} aa (${Math.round((x.freq ?? 0) * 100)}%)`
        : `Intact ${x.mod_aa} aa ${ftLbl} in ${Math.round((x.freq ?? 0) * 100)}% of haplotypes` + (pDelta ? ` (${pDelta})` : ''));
    unified.push({
      uid: `teorf:${x.lid}:${x.ft}`, cat: 'teorf',
      name: `${x.lid}`, subId: `${x.sub} · ${ftLbl}`,
      chrom: x.c, start: x.s, end: x.e, strand: x.st || '',
      typeLabel: `${cleanClassLabel(x.cls)} ORF`, typeSub: ftLbl, hml2Type: x.pt || '',
      varTier, varLabel, how,
      note: x.gn ? `Near ${x.gn}` : `${x.n_int} / 754 intact haplotypes`,
      globalFreq: x.freq, afr: x.afr, amr: x.amr, eas: x.eas, eur: x.eur, sas: x.sas, tagSnp: '', tagR2: null,
      untagged: false, hasGwas: false, isQuiet: false, isActiveL1: false,
      search: `${x.lid} ${x.fam} ${x.sub} ${x.gn} ${x.ft} ${ftLbl} ${x.pt || ''} ${x.dom} ${x.c}`.toLowerCase(),
      raw: x, kind: 'teorf',
    });
  });

  // Attach exact hg38 cytoband + numeric divergence score + uid map
  unified.forEach(r => {
    if (!r.band && r.chrom && r.start > 0) {
      r.band = findBand(r.chrom, r.start);
      if (r.band) r.search += ' ' + r.band.toLowerCase();
    }
    if (r.kind === 'ncorf') r.divScore = (r.raw.gap || 0) / 100;
    else if (r.trait && r.trait.fst != null) r.divScore = r.trait.fst;
    else if (r.l1 && r.l1.fst != null) r.divScore = r.l1.fst;
    else if (r.raw && r.raw.fst != null) r.divScore = r.raw.fst;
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
    const [cytobands, ncorfs, noncoding, loci, teorfs, traits, sololtr, epigenome, gwas, hml2, line1, donors, fasta] = await Promise.all([
      fetchJsonMaybeGz('data/cytobands_hg38.json'),
      fetchJsonMaybeGz('data/ncorfs.json.gz'),
      fetchJsonMaybeGz('data/noncoding_1992.json.gz'),
      fetchJsonMaybeGz('data/te_loci.json.gz'),
      fetchJsonMaybeGz('data/te_orfs_16013.json.gz'),
      fetchJsonMaybeGz('data/poly_traits.json.gz'),
      fetchJsonMaybeGz('data/sololtr_217.json'),
      fetchJsonMaybeGz('data/epigenome_76.json'),
      fetchJsonMaybeGz('data/gwas_qtl_441.json'),
      fetchJsonMaybeGz('data/hml2_322.json'),
      fetchJsonMaybeGz('data/line1_catalog.json.gz'),
      fetchJsonMaybeGz('data/donors_377.json'),
      fetchJsonMaybeGz('data/fasta_catalog.json'),
    ]);
    DB.fasta = fasta;
    DB.donors = donors;
    indexCytobands(cytobands);
    buildUnifiedIndex(ncorfs, noncoding, loci, teorfs, traits, sololtr, epigenome, gwas, hml2, line1);

    document.getElementById('load-note').textContent = 'Ready · 754 HPRC haplotypes (hg38)';
    buildFeaturedPicks();
    renderFeatured();
    renderDonorSummary();
    updateFastaPreview();

    // Handle deep-links: #lookup?q=ERVV-2 or #lookup?uid=hml2:GEVE_HML-2_chr1_155627590
    const rawHash = window.location.hash.replace(/^#/, '');
    const [tabPart, queryPart] = rawHash.split('?');
    if (tabPart && document.getElementById(`tab-${tabPart}`)) switchTab(tabPart);
    if (queryPart) {
      const params = new URLSearchParams(queryPart);
      const qParam = params.get('q');
      const uidParam = params.get('uid');
      if (qParam) {
        setLookupMode('single');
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
    DB.unified.find(x => x.kind === 'hml2' && x.raw.id === 'GEVE_HML-2_chr1_155627590'),
    DB.unified.find(x => x.kind === 'hml2' && x.raw.id === 'GEVE_HML-2_chr7_4591854'),
    DB.unified.find(x => x.kind === 'hml2' && x.raw.id === 'DISCOV_HERV_K_chr19_21658733_21658734'),
    DB.unified.find(x => x.kind === 'locus' && x.name === 'LINE1_L1HS_chr5_119684785'),
    DB.unified.find(x => x.kind === 'ncorf' && x.name === 'RP4-718J7.4' && x.raw.aa === 120),
    DB.unified.find(x => x.kind === 'ncorf' && x.name === 'RP4-566L20.1' && x.raw.aa === 102),
    DB.unified.find(x => x.kind === 'ncorf' && x.name === 'ERVV-2' && x.raw.aa === 535),
  ].filter(Boolean);
}

function renderFeatured() {
  const sorted = sortRecords(featuredPicks, SORT_STATE.featured);
  updateSortHeaders('featured');
  renderRecordRows('featured-tbody', sorted);
}

function renderRecordRows(tbodyId, rows) {
  const tb = document.getElementById(tbodyId);
  tb.innerHTML = '';
  if (!rows.length) {
    tb.innerHTML = `<tr><td colspan="6" style="color:var(--faint);padding:24px 14px;">No matching elements found. Try a cytoband (1q22), HERV/TE name (HML-2 1q22, K113, K108, L1HS), gene, GWAS rsID, or hg38 BED region.</td></tr>`;
    return;
  }
  rows.forEach(r => {
    const tr = document.createElement('tr');
    tr.className = 'row-click';
    const posMain = r.band || r.chrom || '—';
    const posSub = r.start ? `${r.chrom}:${(r.start / 1e6).toFixed(2)} Mb` : (r.chrom || '');
    const subTag = r.matchedQuery ? `Query: ${r.matchedQuery} · ${r.subId}` : r.subId;
    tr.innerHTML = `
      <td><span class="cell-primary mono">${esc(r.name)}</span><span class="sub">${esc(subTag)}</span></td>
      <td class="pos-cell"><span class="cell-primary mono">${esc(posMain)}</span>${posSub ? `<span class="sub mono">${esc(posSub)}</span>` : ''}</td>
      <td><span class="cell-primary">${esc(r.typeLabel)}</span><span class="sub">${esc(r.typeSub)}</span></td>
      <td>${statusDot(r.varTier, r.varLabel)}</td>
      <td>${esc(r.how)}</td>
      <td style="color:var(--muted);font-size:13px;">${esc(r.note)}</td>
    `;
    tr.onclick = () => openRecordSheet(r);
    tb.appendChild(tr);
  });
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
    const extra = parsed.length > 1500 ? ` (first 1,500 of ${parsed.length} loaded)` : '';
    document.getElementById('batch-note').textContent = `Loaded ${Math.min(1500, parsed.length)} items from ${file.name}${extra}`;
    runLookup();
  };
  reader.readAsText(file);
}

// =====================================================================
// TAB 1: SINGLE & BATCH LOOKUP (BED, VCF, CYTOBANDS, HERVs, GENES, rsIDs)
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
  // Single-point SNP coordinate: chr1:155681842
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
  setLookupMode(ex.mode);
  if (ex.mode === 'batch') document.getElementById('batch-q').value = ex.text;
  else document.getElementById('single-q').value = ex.text;
  runLookup();
}

function normalizeQuery(raw) {
  let s = raw.trim();
  // Strip Ensembl version suffix (ENSG00000228794.8 -> ENSG00000228794)
  s = s.replace(/\b(ENSG\d{11})\.\d+\b/gi, '$1');
  return s;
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
  else if (lookupSubFilter === 'nonref') arr = arr.filter(x => x.varTier === 'nonref');
  else if (lookupSubFilter === 'untagged') arr = arr.filter(x => x.untagged);
  else if (lookupSubFilter === 'gwas') arr = arr.filter(x => x.hasGwas);
  lookupHits = sortRecords(arr, SORT_STATE.lookup);
  lookupPage = 1;
  document.getElementById('lookup-res-title').textContent = `${lookupHits.length.toLocaleString()} matching element${lookupHits.length === 1 ? '' : 's'}`;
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
        const primary = DB.unified.filter(r => r.cat !== 'teorf' && (r.name.toLowerCase() === ql || r.subId.toLowerCase() === ql || (r.raw.loc && r.raw.loc.toLowerCase() === ql)));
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
  lookupSubFilter = 'all';
  document.querySelectorAll('#lookup-filter-bar .chip-btn').forEach(b => b.classList.toggle('active', b.dataset.lf === 'all'));
  document.getElementById('featured-section').style.display = 'none';
  document.getElementById('lookup-results').style.display = 'block';
  document.getElementById('lookup-filter-bar').style.display = matched.length > 1 ? 'flex' : 'none';

  const nPoly = matched.filter(x => ['variable', 'divergent', 'nonref'].includes(x.varTier)).length;
  const nDiv = matched.filter(x => x.varTier === 'divergent').length;
  const nNonref = matched.filter(x => x.varTier === 'nonref').length;
  const nUntag = matched.filter(x => x.untagged).length;
  const parts = [
    `<span><strong>${queries.length - unmatched.length}</strong> of ${queries.length} queried matched</span>`,
    `<span><strong>${nPoly}</strong> polymorphic / divergent</span>`,
  ];
  if (nNonref) parts.push(`<span><strong>${nNonref}</strong> absent or rescued vs. GRCh38</span>`);
  if (nUntag) parts.push(`<span><strong>${nUntag}</strong> long-read only</span>`);
  if (unmatched.length) parts.push(`<span style="color:var(--warn);">No match: ${esc(unmatched.slice(0, 4).join(', '))}${unmatched.length > 4 ? ` (+${unmatched.length - 4})` : ''}</span>`);
  document.getElementById('lookup-summary').innerHTML = parts.join(' · ');

  const alertEl = document.getElementById('lookup-alert');
  if (queries.length > 1 && (nPoly > 0 || nNonref > 0)) {
    alertEl.style.display = 'block';
    alertEl.textContent = `Population-variation note: ${nPoly} of ${matched.length} matched elements are polymorphic in HPRC (${nDiv} ancestry-divergent, ${nNonref} absent/rescued vs. GRCh38, ${nUntag} missed by short-read SNPs). Account for donor carrier genotype before attributing cohort expression or chromatin differences to regulation.`;
  } else {
    alertEl.style.display = 'none';
  }

  if (lookupMode === 'batch') document.getElementById('batch-note').textContent = `${queries.length} queried · ${queries.length - unmatched.length} matched`;
  updateSortHeaders('lookup');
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
      cmp = (a.note || '').localeCompare(b.note || '') || a.name.localeCompare(b.name);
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
    const ico = th.querySelector('.sort-ico');
    const active = th.dataset.sort === st.col;
    th.classList.toggle('sorted', active);
    if (ico) ico.innerHTML = active ? (st.dir === 1 ? DIAMOND_ASC : DIAMOND_DESC) : DIAMOND_BOTH;
  });
}

function toggleSort(tableKey, col) {
  const st = SORT_STATE[tableKey];
  if (st.col === col) st.dir *= -1;
  else { st.col = col; st.dir = (tableKey === 'donors' && col !== 'id' && col !== 'sp') ? -1 : 1; }
  updateSortHeaders(tableKey);
  if (tableKey === 'featured') {
    renderFeatured();
  } else if (tableKey === 'lookup') {
    lookupHits = sortRecords(lookupHits, st);
    lookupPage = 1;
    renderLookupPage();
  } else if (tableKey === 'browse') {
    bPage = 1;
    renderBrowse();
  } else if (tableKey === 'donors') {
    dPage = 1;
    renderDonors();
  }
}

function renderLookupPage() {
  const totalPages = Math.max(1, Math.ceil(lookupHits.length / PAGE_SIZE));
  lookupPage = Math.min(lookupPage, totalPages);
  renderRecordRows('lookup-tbody', lookupHits.slice((lookupPage - 1) * PAGE_SIZE, lookupPage * PAGE_SIZE));
  renderPager('lookup-pager', lookupPage, totalPages, lookupHits.length, p => { lookupPage = p; renderLookupPage(); });
}

function clearLookup() {
  document.getElementById('lookup-results').style.display = 'none';
  document.getElementById('featured-section').style.display = 'block';
  document.getElementById('single-q').value = '';
}
document.getElementById('single-q').addEventListener('keydown', e => { if (e.key === 'Enter') runLookup(); });

function exportLookupTsv() { exportUnifiedTsv(lookupHits, 'PanDarkDB_lookup_results.tsv'); }
function exportLookupBed() { exportUnifiedBed(lookupHits, 'PanDarkDB_lookup_hg38.bed'); }

// =====================================================================
// TAB 2: UNIFIED BROWSE CATALOG
// =====================================================================
function renderBrowse() {
  const q = document.getElementById('b-q').value.trim().toLowerCase();
  const cat = document.getElementById('b-cat').value;
  const vF = document.getElementById('b-var').value;
  const fF = document.getElementById('b-feat').value;

  browseHits = DB.unified.filter(r => {
    if (cat === 'all' && r.cat === 'teorf') return false;
    if (cat !== 'all' && r.cat !== cat) return false;
    if (vF === 'variable' && !['variable', 'divergent', 'nonref'].includes(r.varTier)) return false;
    if (vF === 'divergent' && r.varTier !== 'divergent') return false;
    if (vF === 'nonref' && r.varTier !== 'nonref') return false;
    if (vF === 'conserved' && r.varTier !== 'conserved') return false;
    if (fF === 'hml2_t1' && r.hml2Type !== 'Type 1') return false;
    if (fF === 'hml2_t2' && r.hml2Type !== 'Type 2') return false;
    if (fF === 'l1_active' && !r.isActiveL1) return false;
    if (fF === 'untagged' && !r.untagged) return false;
    if (fF === 'gwas' && !r.hasGwas) return false;
    if (fF === 'quiet' && !r.isQuiet) return false;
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

function exportBrowseTsv() { exportUnifiedTsv(browseHits, 'PanDarkDB_browse_export.tsv'); }
function exportBrowseBed() { exportUnifiedBed(browseHits, 'PanDarkDB_browse_hg38.bed'); }

function fmtNum(v, d = 3) { return (v != null && !Number.isNaN(Number(v))) ? Number(v).toFixed(d) : ''; }

function exportUnifiedTsv(arr, filename) {
  if (!arr.length) return;
  const hdr = [
    'query_input', 'name', 'canonical_id', 'cytoband', 'chrom', 'start', 'end', 'strand',
    'type', 'hml2_subtype', 'variability', 'global_freq', 'afr', 'amr', 'eas', 'eur', 'sas',
    'fst_or_gap', 'tag_snp', 'tag_r2', 'how_it_varies', 'context',
  ];
  const lines = [hdr.join('\t')].concat(arr.map(r => [
    r.matchedQuery || '', r.name, r.subId, r.band || '', r.chrom, r.start, r.end, r.strand || '',
    r.typeLabel, r.hml2Type || '', r.varLabel, fmtNum(r.globalFreq),
    fmtNum(r.afr), fmtNum(r.amr), fmtNum(r.eas), fmtNum(r.eur), fmtNum(r.sas),
    fmtNum(r.divScore), r.tagSnp || '', fmtNum(r.tagR2, 2), r.how, r.note,
  ].join('\t')));
  dl(filename, lines.join('\n') + '\n', 'text/tab-separated-values');
}

function exportUnifiedBed(arr, filename) {
  const withCoords = arr.filter(r => r.chrom && r.start > 0);
  if (!withCoords.length) return;
  const lines = withCoords.map(r => {
    const s0 = Math.max(0, r.start - 1);
    const e0 = Math.max(r.start, r.end || r.start + 1);
    const nm = `${r.name.replace(/\s+/g, '_')}|${r.varLabel.replace(/\s+/g, '_')}`;
    return `${r.chrom}\t${s0}\t${e0}\t${nm}`;
  });
  dl(filename, lines.join('\n') + '\n', 'text/plain');
}

function exportSlice(kind, fmt) {
  let arr = [];
  if (kind === 'herv') arr = DB.unified.filter(x => x.kind === 'hml2');
  else if (kind === 'l1_active') arr = DB.unified.filter(x => x.isActiveL1);
  else if (kind === 'sololtr') arr = DB.unified.filter(x => x.kind === 'sololtr');
  else if (kind === 'ncorf') arr = DB.unified.filter(x => x.kind === 'ncorf');
  else if (kind === 'noncoding') arr = DB.unified.filter(x => x.kind === 'noncoding');
  if (fmt === 'bed') exportUnifiedBed(arr, `PanDarkDB_${kind}_hg38.bed`);
  else exportUnifiedTsv(arr, `PanDarkDB_${kind}.tsv`);
}

function exportGwasTsv() {
  if (!DB.gwasAll.length) return;
  const hdr = ['type', 'trait_id', 'class', 'family', 'subfamily', 'chrom', 'pos', 'af', 'fst', 'rsid', 'r2', 'target', 'stat'];
  const lines = [hdr.join('\t')].concat(DB.gwasAll.map(g => [
    g.type, g.tid, g.cls, g.fam, g.sub, g.c, g.pos, g.af ?? '', g.fst ?? '', g.rsid || '', g.r2 ?? '', g.target || '', g.stat || ''
  ].join('\t')));
  dl('PanDarkDB_gwas_qtl_441.tsv', lines.join('\n') + '\n', 'text/tab-separated-values');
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

function exportDonorsTsv() {
  const arr = donorHits.length ? donorHits : DB.donors;
  if (!arr.length) return;
  const hdr = ['sample_id', 'superpop', 'pop', 'sex', 'intact_herv_orfs', 'intact_l1_orfs', 'rescued_herv_orfs', 'rescued_l1_orfs', 'poly_proviruses', 'poly_solo_ltrs', 'active_dual_intact_l1s'];
  const lines = [hdr.join('\t')].concat(arr.map(d => [d.id, d.sp, d.pop, d.sex, d.herv_orf, d.l1_orf, d.rest_herv, d.rest_l1, d.poly_prov, d.poly_sltr, d.poly_l1rc].join('\t')));
  dl('PanDarkDB_HPRC_377_donors.tsv', lines.join('\n') + '\n', 'text/tab-separated-values');
}

// =====================================================================
// SLIDE-OVER DETAIL SHEET (TYPE 1/2 HML-2, PER-ORF, GWAS, NEARBY, LINK)
// =====================================================================
function popBars(afr, amr, eas, eur, sas, isPct100 = true) {
  const rows = [['AFR', afr], ['AMR', amr], ['EAS', eas], ['EUR', eur], ['SAS', sas]].filter(([, v]) => v != null);
  if (!rows.length) return '';
  return `<div class="sheet-sec"><h4>Frequency by ancestry (HPRC)</h4>${rows.map(([p, v]) => {
    const pct = isPct100 ? Number(v) : Number(v) * 100;
    return `<div class="bar-row"><span>${p}</span><div class="bar-track"><div class="bar-fill" style="width:${Math.min(100, Math.max(0, pct)).toFixed(1)}%"></div></div><span style="text-align:right;">${pct.toFixed(1)}%</span></div>`;
  }).join('')}</div>`;
}

function formatOrfLabel(o, parentPt) {
  const pt = o.pt || parentPt || '';
  if (o.ft === 'env' && pt === 'Type 1') {
    const isFus = (o.env_cls || '').includes('fusion') || /(RVT_1|RNase_H|Integrase|IN_DBD_C)/.test(o.dom || '');
    return {
      title: isFus ? 'pol–env (Type 1 Δ292)' : 'env (Type 1 Δ292)',
      note: 'Lacks canonical Env signal peptide / Rec (Δ292 boundary)',
    };
  }
  if (o.ft === 'env' && pt === 'Type 2') {
    return { title: 'env (Type 2)', note: 'Canonical Env (includes signal peptide / Rec exon 1)' };
  }
  return { title: o.ft, note: '' };
}

function renderNearbyHtml(r) {
  if (!r.chrom || !r.start) return '';
  const win = 100000;
  const near = DB.unified
    .filter(x => x.uid !== r.uid && x.cat !== 'teorf' && x.chrom === r.chrom && x.start > 0 && Math.abs(x.start - r.start) <= win)
    .sort((a, b) => Math.abs(a.start - r.start) - Math.abs(b.start - r.start))
    .slice(0, 6);
  if (!near.length) return '';
  return `<div class="sheet-sec"><h4>Nearby dark-genome elements (&plusmn;100 kb)</h4>
    <div class="near-list">${near.map(n => {
      const kb = Math.round((n.start - r.start) / 1000);
      const distLbl = kb === 0 ? 'overlapping' : `${kb > 0 ? '+' : ''}${kb} kb`;
      return `<button class="near-item" onclick="openRecordSheet(DB.byUid['${esc(n.uid)}'])">
        <span><strong class="mono">${esc(n.name)}</strong> <span class="note-line">· ${esc(n.typeLabel)} · ${esc(n.varLabel)}</span></span>
        <span class="mono note-line" style="white-space:nowrap;">${distLbl}</span>
      </button>`;
    }).join('')}</div></div>`;
}

function openRecordSheet(r) {
  if (!r) return;
  currentSheetUid = r.uid;
  const copyBtn = document.getElementById('sheet-copy-btn');
  if (copyBtn) copyBtn.textContent = 'Copy link';

  const x = r.raw;
  let body = `<div class="sheet-sec"><h4>Summary</h4><p style="margin:0 0 12px;font-size:14px;">${statusDot(r.varTier, r.varLabel)} — ${esc(r.how)}</p>`;

  if (r.kind === 'ncorf') {
    body += `<dl class="kv">
      <dt>ORF ID</dt><dd class="mono">${esc(x.id)}</dd>
      <dt>Coordinates</dt><dd class="mono">${x.s ? `${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${esc(x.st)})` : `${esc(x.c)} ${esc(x.st)}`}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Length</dt><dd>${x.aa} aa (GRCh38: ${x.ref_aa} aa · start ${esc(x.sc)})</dd>
      <dt>Healthy ceiling</dt><dd>${x.gtex !== null ? `${x.gtex} TPM (${esc(x.tis || 'GTEx max')})` : 'Not in GTEx v8'}</dd>
      <dt>Coding variants</dt><dd>${esc(x.edits || 'No coding variants')}</dd>
    </dl></div>`;
    body += popBars(x.afr, x.amr, x.eas, x.eur, x.sas, true);
    if (x.seq) {
      body += `<div class="sheet-sec"><h4>Translated sequence (${x.seq.length} aa)</h4>
        <div class="code-block">&gt;${esc(x.id)} ${esc(x.sym)}\n${esc(x.seq)}</div>
        <div style="margin-top:10px;display:flex;gap:8px;flex-wrap:wrap;">
          <button class="btn btn-sm" onclick="navigator.clipboard.writeText('${esc(x.seq)}')">Copy sequence</button>
          <a class="btn btn-primary btn-sm" href="https://dmworstell.github.io/DarkEpi/#screen?seq=${encodeURIComponent(x.seq)}&name=${encodeURIComponent(x.sym)}" target="_blank" rel="noopener">Screen epitopes in DarkEpi &nearr;</a>
        </div></div>`;
    }
  } else if (r.kind === 'hml2' || r.kind === 'locus') {
    const locId = x.id;
    const allTraits = DB.traitsByLocus[locId] || (r.trait ? [r.trait] : []);
    const tr = allTraits[0] || r.trait;
    const linkedOrfs = DB.orfsByLocus[locId] || [];
    const linkedEpi = DB.epiByLocus[locId] || [];
    const linkedGwas = DB.gwasByLocus[locId] || [];
    const l1 = r.l1 || DB.l1ByLocus[locId];
    const hml2Pt = r.kind === 'hml2' ? (x.pt || '') : '';
    const hml2TypeLine = hml2Pt === 'Type 1'
      ? 'Type 1 (Δ292 pol–env deletion · Np9-type; lacks canonical Env signal peptide)'
      : (hml2Pt === 'Type 2' ? 'Type 2 (intact 292 bp region · Rec-type; canonical Env)' : '');

    body += `<dl class="kv">
      <dt>Coordinates</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${esc(x.st)})${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Element</dt><dd>${r.kind === 'hml2' ? `HERV-K (HML-2) · ${esc(cleanClassLabel(x.et))}${x.alias ? ' (' + esc(x.alias) + ')' : ''}` : `${esc(x.fam)} / ${esc(x.sub)}`}</dd>
      ${hml2TypeLine ? `<dt>HML-2 subtype</dt><dd><strong>${esc(hml2TypeLine)}</strong></dd>` : ''}
      ${r.kind === 'hml2' && x.acc ? `<dt>Accessory ORF</dt><dd><strong>${esc(x.acc)}</strong>${x.acc_st ? ' — ' + esc(x.acc_st) : ''}</dd>` : ''}
      <dt>Presence (754 haps)</dt><dd>${((x.pf ?? 0) * 100).toFixed(1)}% (${x.np}/${x.nh} haplotypes)</dd>
      <dt>Structure</dt><dd>${x.prv} provirus · ${x.sltr} solo-LTR${x.mc ? ` · ${x.mc} multi-copy` : ''}</dd>
      ${l1 ? `<dt>LINE-1 activity</dt><dd><strong>${esc(cleanClassLabel(l1.tier))}</strong> · ORF1 intact in ${l1.o1h}/754 (${l1.o1aa} aa) · ORF2 intact in ${l1.o2h}/754 (${l1.o2aa} aa)</dd>` : ''}
      ${x.gn || x.gc ? `<dt>Nearest gene</dt><dd>${esc(x.gn || x.gc)}</dd>` : ''}
      ${tr ? `<dt>Polymorphic trait</dt><dd>${esc(cleanClassLabel(tr.cat))} — ${esc(tr.def || '')}</dd>` : ''}
      ${tr || l1 ? `<dt>Short-read tag</dt><dd>${tr?.tag ? `${esc(tr.tag)} (r² = ${tr.r2?.toFixed(2) ?? '—'})` : (l1?.r2 != null ? `1KGP best SNP r² = ${l1.r2.toFixed(2)}` : 'Long-read only (untagged)')}</dd>` : ''}
      ${(tr && tr.tgw && !linkedGwas.length) || (x.gwas && !linkedGwas.length) ? `<dt>GWAS</dt><dd>${esc((tr && tr.tgw) || x.gwas)}</dd>` : ''}
      ${tr && tr.tqtl && !linkedGwas.length ? `<dt>MAGE eQTL / sQTL</dt><dd>${esc(tr.tqtl)}</dd>` : ''}
    </dl></div>`;

    if (tr) body += popBars(tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false);
    else if (l1 && l1.afr != null) body += popBars(l1.afr, l1.amr, l1.eas, l1.eur, l1.sas, false);
    else if (r.kind === 'hml2') body += popBars(x.afr, null, x.eas, x.eur, null, false);

    if (linkedOrfs.length) {
      body += `<div class="sheet-sec"><h4>Per-ORF intactness across 754 haplotypes</h4>
        <div class="table-surface"><table>
          <colgroup><col style="width:45%" /><col style="width:31%" /><col style="width:24%" /></colgroup>
          <thead><tr><th>ORF &amp; Domains</th><th>Ref &rarr; Modal (Max)</th><th>Intact</th></tr></thead>
          <tbody>${linkedOrfs.map(o => {
            const fl = formatOrfLabel(o, hml2Pt);
            return `<tr>
              <td class="mono"><strong>${esc(fl.title)}</strong>${fl.note ? `<span class="sub" style="font-family:var(--font);color:var(--warn);">${esc(fl.note)}</span>` : ''}<span class="sub">${esc((o.dom || '').replace(/;/g, ', '))}</span></td>
              <td class="mono">${o.ref_aa} &rarr; ${o.mod_aa} (${o.max_aa}) aa${o.n_res ? `<span class="sub">${o.n_res} restored haps</span>` : ''}</td>
              <td class="mono">${((o.freq ?? 0) * 100).toFixed(1)}%<span class="sub">${o.n_int}/754</span></td>
            </tr>`;
          }).join('')}</tbody>
        </table></div></div>`;
    }

    if (linkedGwas.length) {
      body += `<div class="sheet-sec"><h4>Linked GWAS &amp; MAGE eQTL/sQTL hits (${linkedGwas.length})</h4>
        <div class="table-surface"><table>
          <colgroup><col style="width:22%" /><col style="width:28%" /><col style="width:50%" /></colgroup>
          <thead><tr><th>Type</th><th>Tag SNP</th><th>Trait / Gene</th></tr></thead>
          <tbody>${linkedGwas.slice(0, 8).map(g => `<tr>
            <td>${esc(cleanClassLabel(g.type))}</td>
            <td class="mono">${esc(g.rsid || '—')}<span class="sub">r² = ${g.r2 != null ? g.r2.toFixed(2) : '—'}</span></td>
            <td>${esc(g.target)}<span class="sub">${esc(g.stat)}</span></td>
          </tr>`).join('')}</tbody>
        </table></div></div>`;
    }

    if (linkedEpi.length) {
      body += `<div class="sheet-sec"><h4>Epigenome &amp; long-read RNA</h4>
        <dl class="kv">${linkedEpi.map(e => `<dt>${esc(cleanClassLabel(e.mod))}</dt><dd>Effect ${e.eff} (q=${esc(e.q)}) · ${esc(e.notes)}</dd>`).join('')}</dl></div>`;
    }
  } else if (r.kind === 'noncoding') {
    body += `<dl class="kv">
      <dt>Ensembl ID</dt><dd class="mono">${esc(x.ensg)}</dd>
      <dt>Biotype</dt><dd>${esc(cleanClassLabel(x.bt))}</dd>
      <dt>Coordinates</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${esc(x.st)}, ${x.bp.toLocaleString()} bp)${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Healthy somatic</dt><dd>${x.gtex != null && x.gtex >= 0 ? x.gtex + ' TPM' : '—'} (max tissue: ${esc(x.gtis || '—')})</dd>
      <dt>Cancer RNA</dt><dd>${esc(cleanCancerText(x.top) || `${x.bc} (${x.bpct}%)`)}</dd>
    </dl></div>`;
  } else if (r.kind === 'sololtr') {
    const linkedGwas = DB.gwasByLocus[x.lid] || [];
    body += `<dl class="kv">
      <dt>Coordinates</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${x.bp} bp)${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Subfamily</dt><dd>${esc(x.fam)} / ${esc(x.sub)}</dd>
      <dt>Allele frequency</dt><dd>${((x.af ?? 0) * 100).toFixed(1)}% (Fst = ${x.fst ?? '—'})</dd>
      <dt>Flanking 5mC &Delta;</dt><dd>${x.mc5 ?? '—'}</dd>
      <dt>ENCODE cCRE</dt><dd>${esc(x.ccre || 'None')}</dd>
      ${x.gwas ? `<dt>GWAS</dt><dd>${esc(x.gwas)}</dd>` : ''}
    </dl></div>`;
    body += popBars(x.afr, x.amr, x.eas, x.eur, x.sas, false);
    if (linkedGwas.length) {
      body += `<div class="sheet-sec"><h4>Linked GWAS &amp; QTL hits (${linkedGwas.length})</h4>
        <dl class="kv">${linkedGwas.slice(0, 6).map(g => `<dt>${esc(cleanClassLabel(g.type))}</dt><dd>${esc(g.target)} (${esc(g.rsid || '—')}, r²=${g.r2?.toFixed(2) ?? '—'})</dd>`).join('')}</dl></div>`;
    }
  } else if (r.kind === 'epigenome') {
    body += `<dl class="kv">
      <dt>Assay</dt><dd>${esc(cleanClassLabel(x.mod))}</dd>
      <dt>Trait ID</dt><dd class="mono">${esc(x.tid)}</dd>
      <dt>Coordinates</dt><dd class="mono">${esc(x.c)}:${x.pos.toLocaleString()}${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Effect / FDR q</dt><dd>${x.eff} (q = ${esc(x.q)})</dd>
      <dt>Notes</dt><dd>${esc(x.notes)}</dd>
    </dl></div>`;
  } else if (r.kind === 'teorf') {
    const fl = formatOrfLabel(x, x.pt);
    body += `<dl class="kv">
      <dt>Coordinates</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${esc(x.st)})${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Feature / Domain</dt><dd><strong>${esc(fl.title)}</strong>${fl.note ? ' — ' + esc(fl.note) : ''}<br/><span class="note-line mono">${esc((x.dom || '—').replace(/;/g, ', '))}</span></dd>
      <dt>GRCh38 &rarr; Modal</dt><dd>${x.ref_aa} aa &rarr; ${x.mod_aa} aa (max ${x.max_aa} aa)</dd>
      <dt>Intact haplotypes</dt><dd>${x.n_int} / 754 (${((x.freq ?? 0) * 100).toFixed(1)}%)</dd>
      <dt>Restored / Lost</dt><dd>${x.n_res} restored · ${x.n_lost} lost</dd>
    </dl></div>`;
    body += popBars(x.afr, x.amr, x.eas, x.eur, x.sas, false);
  }

  body += renderNearbyHtml(r);

  const linkRow = [];
  if (r.chrom && r.start > 0) {
    linkRow.push(`<a class="btn btn-sm" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${r.chrom}:${Math.max(1, r.start - 500)}-${Math.max(r.end, r.start + 500) + 500}" target="_blank" rel="noopener">UCSC Genome Browser (hg38) &nearr;</a>`);
  }
  const epSearch = r.kind === 'hml2' && r.raw.alias ? r.raw.alias.split(',')[0].trim() : r.name.split(' ')[0];
  linkRow.push(`<a class="btn btn-sm" href="https://dmworstell.github.io/DarkEpi/#find?q=${encodeURIComponent(epSearch)}" target="_blank" rel="noopener">Check epitopes in DarkEpi &nearr;</a>`);
  body += `<div style="display:flex;gap:8px;flex-wrap:wrap;">${linkRow.join('')}</div>`;

  openSheet(r.name, `${r.typeLabel}${r.typeSub ? ' · ' + r.typeSub : ''} · ${r.subId}`, body);
}

function copyCurrentSheetLink() {
  if (!currentSheetUid) return;
  const url = `${window.location.origin}${window.location.pathname}#lookup?uid=${encodeURIComponent(currentSheetUid)}`;
  navigator.clipboard?.writeText(url).catch(() => {});
  const btn = document.getElementById('sheet-copy-btn');
  if (btn) { btn.textContent = 'Copied!'; setTimeout(() => { btn.textContent = 'Copy link'; }, 1500); }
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
