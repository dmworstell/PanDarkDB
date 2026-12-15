// PanDarkDB — User-Oriented Lookup, BED/List Upload & Unified Dark-Genome Variation Browser
const DATA_V = '2.3';
const DB = {
  ready: false,
  unified: [],       // Unified plain-English searchable records (non-coding + coding + TEs + epigenome)
  fasta: [],
  cytobands: [],     // [chrom, start, end, bandName]
  cytoByChrom: {},
  cytoByName: {},
  traitsByLocus: {}, // locus_id -> [traits...]
  orfsByLocus: {},   // locus_id -> [teorfs...]
  gwasByTrait: {},
  epiByLocus: {},
};

let lookupMode = 'single';
let lookupHits = [];
let lookupPage = 1;
let browseHits = [];
let bPage = 1;
let filteredFasta = [];
const PAGE_SIZE = 25;

// Interactive column sort state for Lookup and Browse tables
const SORT_STATE = {
  lookup: { col: 'var', dir: 1 },
  browse: { col: 'var', dir: 1 },
};

const DIAMOND_BOTH = '<svg width="8" height="11" viewBox="0 0 8 11" style="vertical-align:-1px"><path d="M4 0L7.5 4.2H0.5Z" fill="currentColor" opacity="0.45"/><path d="M4 11L0.5 6.8H7.5Z" fill="currentColor" opacity="0.45"/></svg>';
const DIAMOND_ASC  = '<svg width="8" height="11" viewBox="0 0 8 11" style="vertical-align:-1px"><path d="M4 0L7.5 4.2H0.5Z" fill="currentColor"/><path d="M4 11L0.5 6.8H7.5Z" fill="currentColor" opacity="0.22"/></svg>';
const DIAMOND_DESC = '<svg width="8" height="11" viewBox="0 0 8 11" style="vertical-align:-1px"><path d="M4 0L7.5 4.2H0.5Z" fill="currentColor" opacity="0.22"/><path d="M4 11L0.5 6.8H7.5Z" fill="currentColor"/></svg>';

const EXAMPLE_SETS = {
  hml2_1q22: { mode: 'single', text: 'HML-2 1q22' },
  hervs: { mode: 'batch', text: 'HML-2 1q22\nHML2_SCAN_00010\nERVV-2\nERVH-3\nLINE1_L1HS_chr5_119684785' },
  bed: { mode: 'batch', text: 'chr1\t155625000\t155636000\tHML2_1q22_region\nchr15\t63080000\t63085000\tHML2_15q22_sQTL\nchr5\t119680000\t119695000\tL1HS_5q23' },
  cancer: { mode: 'batch', text: 'RP4-718J7.4\nRP4-566L20.1\nXXbac-BPG254F23.7\nRP11-297P16.4\nLINC01531\nLINC00973' },
};

// Common retrovirology aliases for well-known HML-2 / HERV-K proviruses by cytoband
const HML2_BAND_ALIASES = {
  '1q22': 'K102 ERVK-7 HERV-K102',
  '1q23.3': 'K18 K110 ERVK-18 HERV-K18',
  '3q12.3': 'K106 HERV-K106',
  '3q27.2': 'K50B ERVK-11',
  '5p13.3': 'K104 HERV-K104',
  '5q33.3': 'K107 ERVK-10 HERV-K107',
  '6q14.1': 'K109 ERVK-9 HERV-K109',
  '7p22.1': 'K108 ERVK-6 HERV-K108',
  '8p23.1': 'K115 HERV-K115',
  '10p14': 'K103 HERV-K103',
  '11q22.1': 'K118 ERVK-25 HERV-K118',
  '12q14.1': 'K119 ERVK-21 HERV-K119',
  '19p12': 'K113 HERV-K113',
  '19q11': 'K19 ERVK-19 HERV-K19',
  '22q11.21': 'K101 ERVK-24 HERV-K101',
};

function findBand(chrom, pos) {
  if (!chrom || !pos) return '';
  const arr = DB.cytoByChrom[chrom];
  if (!arr) return '';
  let lo = 0, hi = arr.length - 1;
  while (lo <= hi) {
    const mid = (lo + hi) >> 1;
    const b = arr[mid];
    if (pos < b[1]) hi = mid - 1;
    else if (pos >= b[2]) lo = mid + 1;
    else return b[3];
  }
  return '';
}

function esc(s) {
  return String(s ?? '').replace(/[&<>"']/g, m => ({ '&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;' }[m]));
}

async function fetchJsonMaybeGz(path) {
  const res = await fetch(`${path}?v=${DATA_V}`);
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
  if (id === 'browse' && DB.ready) renderBrowse();
  if (id === 'data' && DB.ready) updateFastaPreview();
}
document.querySelectorAll('.nav-btn').forEach(b => b.addEventListener('click', () => switchTab(b.dataset.tab)));

function setLookupMode(mode) {
  lookupMode = mode;
  document.getElementById('mode-single-btn').classList.toggle('active', mode === 'single');
  document.getElementById('mode-batch-btn').classList.toggle('active', mode === 'batch');
  document.getElementById('lookup-single-box').style.display = mode === 'single' ? 'block' : 'none';
  document.getElementById('lookup-batch-box').style.display = mode === 'batch' ? 'block' : 'none';
}

function popDeltaText(afr, amr, eas, eur, sas, isPct100 = true) {
  const arr = [['AFR', afr], ['AMR', amr], ['EAS', eas], ['EUR', eur], ['SAS', sas]]
    .filter(([, v]) => v != null && !Number.isNaN(Number(v)))
    .map(([p, v]) => [p, isPct100 ? Number(v) : Number(v) * 100]);
  if (arr.length < 2) return '';
  const hi = arr.reduce((a, b) => b[1] > a[1] ? b : a);
  const lo = arr.reduce((a, b) => b[1] < a[1] ? b : a);
  if (hi[1] - lo[1] < 10) return '';
  return `${hi[0]} ${Math.round(hi[1])}% vs. ${lo[0]} ${Math.round(lo[1])}%`;
}

function statusDot(varTier, label) {
  const cls = varTier === 'conserved' ? 'dot-ok'
    : (varTier === 'divergent' ? 'dot-warn'
      : (varTier === 'nonref' ? 'dot-accent'
        : (varTier === 'variable' ? 'dot-warn' : 'dot-muted')));
  return `<span class="status"><span class="dot ${cls}"></span>${esc(label)}</span>`;
}

function cleanClassLabel(cls) {
  const map = {
    NonLTR_Retrotransposon_LINE1: 'LINE-1',
    HERV_Retroviridae: 'HERV',
    Other_Retrotransposon: 'Retrotransposon',
    LTR_Retrotransposon_Metaviridae: 'Metaviridae',
    Other_LTR_Retroelement: 'LTR element',
    LINE1_INTACT_POLY: 'Intact LINE-1 polymorphism',
    LINE1_ORF_RESTORED: 'Restored LINE-1 ORF',
    HERV_PROVIRUS_STRUCTURAL: 'Provirus / solo-LTR polymorphism',
    HERV_ORF_RESTORED: 'Restored HERV ORF',
    HERV_ORF_POLYMORPHIC_LOSS: 'Polymorphic HERV ORF loss',
    POLYMORPHIC_SOLO_LTR: 'Polymorphic solo-LTR',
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
    hml2_nonref_scan: 'Non-reference insertion',
    provirus: 'Provirus',
    solo_ltr: 'Solo-LTR',
  };
  return map[cls] || String(cls || 'Dark locus').replace(/_/g, ' ');
}

function trimText(s, max = 52) {
  const str = String(s || '').trim();
  if (str.length <= max) return str;
  const cut = str.slice(0, max);
  const sp = cut.lastIndexOf(' ');
  return (sp > max * 0.55 ? cut.slice(0, sp) : cut).replace(/[.,;:\s]+$/, '') + '…';
}

const TCGA_NAME = {
  SKCM: 'Melanoma', LAML: 'AML', HNSC: 'Head & Neck', ESCA: 'Esophageal',
  COAD: 'Colon', STAD: 'Stomach', LUAD: 'Lung (adeno)', LUSC: 'Lung (squamous)',
  UVM: 'Uveal melanoma', LIHC: 'Liver', OV: 'Ovarian', BRCA: 'Breast',
  THYM: 'Thymoma', DLBC: 'Lymphoma', UCS: 'Uterine', UCEC: 'Endometrial',
  GBM: 'Glioblastoma', LGG: 'Glioma', BLCA: 'Bladder', PAAD: 'Pancreatic',
};
function cleanCancerText(s) {
  if (!s) return '';
  return s.replace(/\(p90=[^)]+\)/g, '').replace(/\b([A-Z]{2,4}):(\d+(?:\.\d+)?)%/g, (_, c, p) => `${TCGA_NAME[c] || c} (${Math.round(Number(p))}%)`).replace(/;\s*/g, ', ').trim();
}

function buildUnifiedIndex(ncorfs, noncoding, loci, teorfs, traits, sololtr, epigenome, gwas, hml2) {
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

  const gwasByTrait = {};
  gwas.forEach(g => { (gwasByTrait[g.tid] ||= []).push(g); });
  DB.gwasByTrait = gwasByTrait;

  const epiByLoc = {};
  epigenome.forEach(e => { (epiByLoc[e.tid.split('::')[0]] ||= []).push(e); });
  DB.epiByLocus = epiByLoc;

  const unified = [];
  const hml2Ids = new Set();

  // 0. HML-2 Reference Elements (322 — proviruses + non-coding solo-LTRs, enriched with cytoband, aliases & coding traits!)
  hml2.forEach(x => {
    hml2Ids.add(x.id);
    const band = findBand(x.c, x.s);
    const alias = HML2_BAND_ALIASES[band] || '';
    const tr = topTraitByLoc[x.id];
    const pf = (x.pf ?? 0) * 100;
    const isPoly = (pf > 0.5 && pf < 98.5) || (x.prv > 0 && x.sltr > 0) || Boolean(tr);
    const fst = tr ? (tr.fst ?? x.fst ?? 0) : (x.fst ?? 0);
    const varTier = x.src === 'NON_REFERENCE' ? 'nonref' : (fst >= 0.14 ? 'divergent' : (isPoly ? 'variable' : 'conserved'));
    const varLabel = x.src === 'NON_REFERENCE' ? 'Absent from GRCh38' : (fst >= 0.14 ? 'Ancestry-divergent' : (isPoly ? 'Polymorphic' : 'Fixed / conserved'));
    const pDelta = tr
      ? popDeltaText(tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false)
      : popDeltaText(x.afr, null, x.eas, x.eur, null, false);
    let how = '';
    if (x.prv > 0 && x.sltr > 0) {
      how = `Structurally variable: ${x.prv} provirus vs. ${x.sltr} solo-LTR haplotypes` + (pDelta ? ` (${pDelta})` : '');
    } else if (tr) {
      how = `${cleanClassLabel(tr.cat)} (${Math.round((tr.af ?? 0) * 100)}% global)` + (pDelta ? ` · ${pDelta}` : '');
    } else {
      how = `Present in ${Math.round(pf)}% of haplotypes (${cleanClassLabel(x.et).toLowerCase()})` + (pDelta ? ` · ${pDelta}` : '');
    }
    const ftClean = (x.ft && x.ft !== 'none' && x.ft !== 'nonref_scan') ? x.ft : '';
    let note = x.gwas ? `GWAS: ${trimText(x.gwas, 48)}` : (tr && tr.tgw ? `GWAS: ${trimText(tr.tgw, 48)}` : (ftClean ? `Intact ORFs: ${ftClean}` : (x.et === 'hml2_nonref_scan' ? 'Non-reference HPRC locus' : 'Non-coding / solo-LTR')));
    if (tr && tr.ttier === 'UNTAGGED') note = 'Long-read only (missed by SNPs)';
    else if (tr && tr.r2 != null && !note.startsWith('GWAS')) note = `SNP-tagged (r² = ${tr.r2.toFixed(2)}) · ${note}`;

    const displayName = (band && x.et === 'provirus' && alias) ? `HML-2 ${band} (${alias.split(' ')[0]})` : (band ? `${x.id}` : x.id);
    unified.push({
      uid: `hml2:${x.id}`, cat: 'herv', band,
      name: displayName, subId: displayName !== x.id ? x.id : (alias ? alias.split(' ')[0] : cleanClassLabel(x.et)),
      chrom: x.c, start: x.s, end: x.e,
      typeLabel: 'HERV-K (HML-2)', typeSub: cleanClassLabel(x.et),
      varTier, varLabel, how, note,
      untagged: tr ? tr.ttier === 'UNTAGGED' : false, hasGwas: Boolean(x.gwas || (tr && (tr.ngw || tr.nqtl))), isQuiet: false,
      search: `${x.id} ${displayName} ${band} ${alias} hml2 hml-2 herv herv-k ${x.et} ${x.c} ${x.ft} ${x.gwas} ${tr ? tr.tgw + ' ' + tr.tqtl + ' ' + tr.tag : ''}`.toLowerCase(),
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
      name: x.sym, subId: x.id, chrom: x.c, start: x.s || 0, end: x.e || 0,
      typeLabel, typeSub: `${x.aa} aa`,
      varTier, varLabel, how, note,
      untagged: isNonref, hasGwas: false, isQuiet: quiet,
      search: `${x.sym} ${x.id} ${x.ensg} ${x.c} ${x.cls} ${x.cancer} ${x.edits}`.toLowerCase(),
      raw: x, kind: 'ncorf',
    });
  });

  // 2. Non-coding Dark Transcripts (1,992)
  noncoding.forEach(x => {
    const quiet = (x.gtex ?? 99) <= 0.5;
    unified.push({
      uid: `ncg:${x.ensg}`, cat: 'noncoding',
      name: x.sym, subId: x.ensg, chrom: x.c, start: x.s, end: x.e,
      typeLabel: cleanClassLabel(x.bt), typeSub: x.ribo ? 'Overlaps Ribo-seq' : 'Non-coding RNA',
      varTier: 'noncoding', varLabel: 'Non-coding locus',
      how: `${(x.bp / 1000).toFixed(1)} kb transcript (${x.ribo ? 'with translated smORF' : 'no known coding ORF'})`,
      note: x.top ? `Tumor RNA: ${x.top.split(';')[0]}` : (quiet ? 'Quiet in healthy organs' : `Max GTEx: ${x.gtis}`),
      untagged: false, hasGwas: false, isQuiet: quiet,
      search: `${x.sym} ${x.ensg} ${x.bt} ${x.c} ${x.top}`.toLowerCase(),
      raw: x, kind: 'noncoding',
    });
  });

  // 3. Master TE & Retroelement Structural Loci (9,988)
  loci.forEach(x => {
    if (hml2Ids.has(x.id)) return; // already represented in enriched HML-2 block above
    const tr = topTraitByLoc[x.id];
    const band = findBand(x.c, x.s);
    const isHerv = x.cls === 'HERV_Retroviridae';
    const isL1 = x.cls === 'NonLTR_Retrotransposon_LINE1';
    const cat = isHerv ? 'herv' : (isL1 ? 'line1' : 'other_te');
    const pf = (x.pf ?? 0) * 100;
    const isPoly = x.nt > 0 || (pf > 1 && pf < 98);
    const fst = x.fst ?? (tr ? tr.fst : null);
    const varTier = x.rs === 'ABSENT' ? 'nonref'
      : ((fst != null && fst >= 0.15) ? 'divergent' : (isPoly ? 'variable' : 'conserved'));
    const varLabel = x.rs === 'ABSENT' ? 'Absent from GRCh38'
      : ((fst != null && fst >= 0.15) ? 'Ancestry-divergent' : (isPoly ? 'Polymorphic' : 'Fixed / conserved'));

    const pDelta = tr ? popDeltaText(tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false) : '';
    let how = '';
    if (x.prv > 0 && x.sltr > 0) {
      how = `Structurally variable: ${x.prv} provirus vs. ${x.sltr} solo-LTR haplotypes` + (pDelta ? ` (${pDelta})` : '');
    } else if (pf < 98) {
      how = `Insertion present in ${Math.round(pf)}% of haplotypes` + (pDelta ? ` (${pDelta})` : '');
    } else if (tr) {
      how = `${cleanClassLabel(tr.cat)} (${Math.round((tr.af ?? 0) * 100)}% allele freq)` + (pDelta ? ` · ${pDelta}` : '');
    } else {
      how = `Fixed locus (${Math.round(pf)}% present)` + (x.nf ? ` · ${x.nf} intact Pfam ORF${x.nf > 1 ? 's' : ''}` : ' · non-coding');
    }

    const untagged = tr ? tr.ttier === 'UNTAGGED' : false;
    const hasGwas = Boolean(x.gw || x.qtl);
    let note = untagged ? 'Long-read only (missed by SNPs)' : (tr && tr.r2 != null ? `SNP-tagged (r² = ${tr.r2.toFixed(2)})` : 'Fixed reference locus');
    if (tr && tr.tgw) note = `GWAS: ${trimText(tr.tgw, 46)}`;
    else if (tr && tr.tqtl) note = `eQTL/sQTL: ${trimText(tr.tqtl, 44)}`;

    unified.push({
      uid: `loc:${x.id}`, cat, band,
      name: x.id, subId: `${x.sub}${x.gn ? ' · near ' + x.gn : ''}`,
      chrom: x.c, start: x.s, end: x.e,
      typeLabel: cleanClassLabel(x.cls), typeSub: x.sub,
      varTier, varLabel, how, note,
      untagged, hasGwas, isQuiet: false,
      search: `${x.id} ${band} ${x.fam} ${x.sub} ${x.gn} ${x.gc} ${x.c} ${cleanClassLabel(x.cls)} ${tr ? tr.tgw + ' ' + tr.tqtl + ' ' + tr.tag : ''}`.toLowerCase(),
      raw: x, trait: tr, kind: 'locus',
    });
  });

  // 4. Polymorphic Non-Coding Solo-LTRs (217)
  sololtr.forEach(x => {
    const pDelta = popDeltaText(x.afr, x.amr, x.eas, x.eur, x.sas, false);
    const fst = x.fst ?? 0;
    unified.push({
      uid: `sltr:${x.lid}`, cat: 'sololtr',
      name: x.lid, subId: `${x.sub} · ${x.bp} bp solo-LTR`,
      chrom: x.c, start: x.s, end: x.e,
      typeLabel: 'Solo-LTR (non-coding)', typeSub: x.fam,
      varTier: fst >= 0.15 ? 'divergent' : 'variable',
      varLabel: fst >= 0.15 ? 'Ancestry-divergent' : 'Polymorphic',
      how: `Non-coding LTR present at ${Math.round((x.af ?? 0) * 100)}%` + (pDelta ? ` (${pDelta})` : ''),
      note: x.gwas ? `GWAS: ${trimText(x.gwas, 46)}` : (x.ccre ? `ENCODE regulatory element (${x.ccre})` : (x.mc5 != null ? `Flanking 5mC shift (${x.mc5})` : 'Polymorphic regulatory LTR')),
      untagged: x.r2 == null || x.r2 < 0.5, hasGwas: Boolean(x.gwas), isQuiet: false,
      search: `${x.lid} ${x.tid} ${x.fam} ${x.sub} ${x.c} ${x.gwas} ${x.ccre}`.toLowerCase(),
      raw: x, kind: 'sololtr',
    });
  });

  // 5. Epigenome, Methylation, Chromatin & Long-Read RNA (76)
  epigenome.forEach(x => {
    unified.push({
      uid: `epi:${x.mod}:${x.tid}`, cat: 'epigenome',
      name: x.tid.split('::')[0], subId: `${x.sub} · ${x.c}:${(x.pos/1e6).toFixed(2)} Mb`,
      chrom: x.c, start: x.pos, end: x.pos + 500,
      typeLabel: cleanClassLabel(x.mod), typeSub: x.fam,
      varTier: 'variable', varLabel: 'Regulatory variant',
      how: `Allele freq ${Math.round((x.af ?? 0) * 100)}% · alters ${cleanClassLabel(x.mod).toLowerCase()} (effect ${x.eff})`,
      note: trimText(x.notes.replace(/;priority=NA/g, ''), 52),
      untagged: false, hasGwas: true, isQuiet: false,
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
    const how = rescued
      ? `Disrupted in GRCh38 (${x.ref_aa} aa) → intact ${x.mod_aa} aa in ${x.n_res} haplotypes`
      : `Intact ${x.mod_aa} aa ${x.ft} in ${Math.round((x.freq ?? 0) * 100)}% of haplotypes` + (pDelta ? ` (${pDelta})` : '');
    unified.push({
      uid: `teorf:${x.lid}:${x.ft}`, cat: 'teorf',
      name: `${x.lid}`, subId: `${x.sub} · ${x.ft} (${x.dom || 'Pfam'})`,
      chrom: x.c, start: x.s, end: x.e,
      typeLabel: `${cleanClassLabel(x.cls)} ORF`, typeSub: x.ft,
      varTier, varLabel, how,
      note: x.gn ? `Near ${x.gn}` : `${x.n_int} / 754 intact haplotypes`,
      untagged: false, hasGwas: false, isQuiet: false,
      search: `${x.lid} ${x.fam} ${x.sub} ${x.gn} ${x.ft} ${x.dom} ${x.c}`.toLowerCase(),
      raw: x, kind: 'teorf',
    });
  });

  // Attach exact hg38 cytoband + numeric divergence score to every record
  unified.forEach(r => {
    if (!r.band && r.chrom && r.start > 0) {
      r.band = findBand(r.chrom, r.start);
      if (r.band) r.search += ' ' + r.band.toLowerCase();
    }
    if (r.kind === 'ncorf') r.divScore = (r.raw.gap || 0) / 100;
    else if (r.trait && r.trait.fst != null) r.divScore = r.trait.fst;
    else if (r.raw && r.raw.fst != null) r.divScore = r.raw.fst;
    else r.divScore = 0;
  });
  const rankMap = { nonref: 0, divergent: 1, variable: 2, noncoding: 3, conserved: 4 };
  unified.sort((a, b) => (rankMap[a.varTier] ?? 5) - (rankMap[b.varTier] ?? 5) || (b.divScore || 0) - (a.divScore || 0));
  DB.unified = unified;
}

async function init() {
  try {
    const [cytobands, ncorfs, noncoding, loci, teorfs, traits, sololtr, epigenome, gwas, hml2, fasta] = await Promise.all([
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
      fetchJsonMaybeGz('data/fasta_catalog.json'),
    ]);
    DB.cytobands = cytobands;
    cytobands.forEach(b => {
      (DB.cytoByChrom[b[0]] ||= []).push(b);
      DB.cytoByName[b[3].toLowerCase()] = b;
    });
    DB.fasta = fasta;
    buildUnifiedIndex(ncorfs, noncoding, loci, teorfs, traits, sololtr, epigenome, gwas, hml2);
    DB.ready = true;
    document.getElementById('load-note').textContent = '';
    initDropzone();
    updateSortHeaders('lookup');
    updateSortHeaders('browse');
    renderFeatured();
    updateFastaPreview();

    const hash = window.location.hash.replace('#', '');
    if (hash && document.getElementById(`tab-${hash}`)) switchTab(hash);
  } catch (err) {
    document.getElementById('load-note').textContent = `Could not load catalog: ${err.message}`;
  }
}

function renderFeatured() {
  const picks = [
    DB.unified.find(x => x.kind === 'hml2' && x.raw.id === 'GEVE_HML-2_chr1_155627590'),
    DB.unified.find(x => x.kind === 'hml2' && x.raw.id === 'HML2_SCAN_00010'),
    DB.unified.find(x => x.kind === 'locus' && x.name === 'LINE1_L1HS_chr5_119684785'),
    DB.unified.find(x => x.kind === 'ncorf' && x.name === 'RP4-718J7.4' && x.raw.aa === 120),
    DB.unified.find(x => x.kind === 'ncorf' && x.name === 'RP4-566L20.1' && x.raw.aa === 102),
    DB.unified.find(x => x.kind === 'ncorf' && x.name === 'ERVV-2' && x.raw.aa === 535),
  ].filter(Boolean);
  renderRecordRows('featured-tbody', picks);
}

function renderRecordRows(tbodyId, rows) {
  const tb = document.getElementById(tbodyId);
  tb.innerHTML = '';
  if (!rows.length) {
    tb.innerHTML = `<tr><td colspan="6" style="color:var(--faint);padding:24px 14px;">No matching elements found. Try a cytoband (1q22), HERV/TE name (HML-2 1q22, K102, L1HS), gene, or hg38 BED region.</td></tr>`;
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
// FILE UPLOAD (.BED / .TXT / .TSV / .CSV) + DRAG & DROP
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
    const lines = raw.split(/\r?\n/).map(l => l.trim()).filter(l => l && !l.startsWith('#') && !l.startsWith('track ') && !l.startsWith('browser '));
    const parsed = [];
    for (let i = 0; i < lines.length; i++) {
      const l = lines[i];
      const cols = l.split(/[\t,]+/).map(c => c.trim());
      // Skip common TSV/CSV header row
      if (i === 0 && /^(chrom|chr|gene|symbol|locus|id|name|orf|element)/i.test(cols[0]) && !/^chr[\dXYM]+$/i.test(cols[0])) continue;
      // Standard BED (chrom, start, end[, label])
      if (cols.length >= 3 && /^(chr)?(\d{1,2}|X|Y|M)$/i.test(cols[0]) && /^\d+$/.test(cols[1]) && /^\d+$/.test(cols[2])) {
        const chr = cols[0].toLowerCase().startsWith('chr') ? 'chr' + cols[0].slice(3).toUpperCase() : 'chr' + cols[0].toUpperCase();
        parsed.push(cols[3] ? `${chr}\t${cols[1]}\t${cols[2]}\t${cols[3]}` : `${chr}\t${cols[1]}\t${cols[2]}`);
      } else {
        parsed.push(cols[0]);
      }
    }
    setLookupMode('batch');
    document.getElementById('batch-q').value = parsed.slice(0, 1000).join('\n');
    document.getElementById('batch-note').textContent = `Loaded ${parsed.length} items from ${file.name}`;
    runLookup();
  };
  reader.readAsText(file);
}

// =====================================================================
// TAB 1: SINGLE & BATCH LOOKUP (BED, CYTOBANDS, HERVs, TEs, GENES)
// =====================================================================
function parseCoordQuery(token) {
  // Supports "chr1\t155625000\t155636000\tlabel" or "chr15:63000000-63200000"
  const bedCols = token.split(/\t+/);
  if (bedCols.length >= 3 && /^(chr)?(\d{1,2}|X|Y|M)$/i.test(bedCols[0]) && /^\d+$/.test(bedCols[1]) && /^\d+$/.test(bedCols[2])) {
    const c = bedCols[0].toLowerCase().startsWith('chr') ? 'chr' + bedCols[0].slice(3).toUpperCase() : 'chr' + bedCols[0].toUpperCase();
    return { chrom: c, s: parseInt(bedCols[1], 10), e: parseInt(bedCols[2], 10), label: bedCols[3] || `${c}:${bedCols[1]}-${bedCols[2]}` };
  }
  const m = token.match(/^(chr[\dXYM]+)\s*[: ]\s*([\d,]+)\s*[- ]\s*([\d,]+)/i);
  if (!m) return null;
  const c = 'chr' + m[1].slice(3).toUpperCase();
  return { chrom: c, s: parseInt(m[2].replace(/,/g, ''), 10), e: parseInt(m[3].replace(/,/g, ''), 10), label: token };
}

function loadExampleSet(key) {
  const ex = EXAMPLE_SETS[key];
  setLookupMode(ex.mode);
  if (ex.mode === 'batch') document.getElementById('batch-q').value = ex.text;
  else document.getElementById('single-q').value = ex.text;
  runLookup();
}

function matchTokens(r, rawQuery) {
  const toks = rawQuery.toLowerCase().trim().split(/\s+/).filter(Boolean);
  if (!toks.length) return false;
  return toks.every(tok => {
    // Cytoband token (e.g. 1q22, 7p22.1, 19q13.41, 6p21)
    if (/^(\d{1,2}|x|y)[pq]\d+(\.\d+)?$/.test(tok)) {
      const exactBand = DB.cytoByName[tok];
      if (exactBand && r.chrom === exactBand[0] && r.start > 0 && r.end >= exactBand[1] && r.start <= exactBand[2]) return true;
      if (r.band && r.band.toLowerCase().startsWith(tok)) return true;
      return false;
    }
    const norm = tok.replace(/^hml2$/, 'hml-2');
    return r.search.includes(tok) || (norm !== tok && r.search.includes(norm));
  });
}

function runLookup() {
  if (!DB.ready) return;
  const raw = lookupMode === 'batch'
    ? document.getElementById('batch-q').value
    : document.getElementById('single-q').value;
  const queries = raw.split(/\r?\n/).map(s => s.trim()).filter(Boolean);
  if (!queries.length) return;

  const matched = [];
  const seen = new Set();
  const unmatched = [];

  for (const qLine of queries) {
    const coord = parseCoordQuery(qLine);
    let hits = [];
    if (coord) {
      hits = DB.unified.filter(r => r.cat !== 'teorf' && r.chrom.toLowerCase() === coord.chrom.toLowerCase() && r.start > 0 && r.end >= coord.s && r.start <= coord.e);
    } else {
      const ql = qLine.toLowerCase();
      const exactBand = DB.cytoByName[ql];
      if (exactBand) {
        hits = DB.unified.filter(r => r.cat !== 'teorf' && r.chrom === exactBand[0] && r.start > 0 && r.end >= exactBand[1] && r.start <= exactBand[2]);
      } else {
        const primary = DB.unified.filter(r => r.cat !== 'teorf' && (r.name.toLowerCase() === ql || r.subId.toLowerCase().startsWith(ql + ' ')));
        if (primary.length) hits = primary;
        else {
          hits = DB.unified.filter(r => r.cat !== 'teorf' && matchTokens(r, qLine));
          if (!hits.length) hits = DB.unified.filter(r => r.cat === 'teorf' && matchTokens(r, qLine));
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

  lookupHits = sortRecords(matched, SORT_STATE.lookup);
  lookupPage = 1;
  document.getElementById('featured-section').style.display = 'none';
  document.getElementById('lookup-results').style.display = 'block';
  document.getElementById('lookup-res-title').textContent = `${matched.length.toLocaleString()} matching element${matched.length === 1 ? '' : 's'}`;
  const nPoly = matched.filter(x => ['variable', 'divergent', 'nonref'].includes(x.varTier)).length;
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
  if (lookupMode === 'batch') document.getElementById('batch-note').textContent = `${queries.length} queried · ${queries.length - unmatched.length} matched`;
  updateSortHeaders('lookup');
  renderLookupPage();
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
      cmp = a.typeLabel.localeCompare(b.typeLabel) || a.name.localeCompare(b.name);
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
  else { st.col = col; st.dir = 1; }
  updateSortHeaders(tableKey);
  if (tableKey === 'lookup') {
    lookupHits = sortRecords(lookupHits, st);
    lookupPage = 1;
    renderLookupPage();
  } else {
    bPage = 1;
    renderBrowse();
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

function exportUnifiedTsv(arr, filename) {
  if (!arr.length) return;
  const hdr = ['query_input', 'name', 'id_or_sub', 'cytoband', 'chrom', 'start', 'end', 'type', 'variability', 'how_it_varies', 'context'];
  const lines = [hdr.join('\t')].concat(arr.map(r => [r.matchedQuery || '', r.name, r.subId, r.band || '', r.chrom, r.start, r.end, r.typeLabel, r.varLabel, r.how, r.note].join('\t')));
  dl(filename, lines.join('\n'), 'text/tab-separated-values');
}

function exportUnifiedBed(arr, filename) {
  const withCoords = arr.filter(r => r.chrom && r.start > 0);
  if (!withCoords.length) return;
  const lines = withCoords.map(r => {
    const s0 = Math.max(0, r.start - 1);
    const e0 = Math.max(r.start, r.end || r.start + 1);
    const nm = `${r.name}|${r.varLabel.replace(/\s+/g, '_')}`;
    return `${r.chrom}\t${s0}\t${e0}\t${nm}`;
  });
  dl(filename, lines.join('\n') + '\n', 'text/plain');
}

// =====================================================================
// SLIDE-OVER DETAIL SHEET (ANCESTRY BARS + EXACT METRICS TUCKED HERE)
// =====================================================================
function popBars(afr, amr, eas, eur, sas, isPct100 = true) {
  const rows = [['AFR', afr], ['AMR', amr], ['EAS', eas], ['EUR', eur], ['SAS', sas]].filter(([, v]) => v != null);
  if (!rows.length) return '';
  return `<div class="sheet-sec"><h4>Frequency by ancestry (HPRC)</h4>${rows.map(([p, v]) => {
    const pct = isPct100 ? Number(v) : Number(v) * 100;
    return `<div class="bar-row"><span>${p}</span><div class="bar-track"><div class="bar-fill" style="width:${Math.min(100, Math.max(0, pct)).toFixed(1)}%"></div></div><span style="text-align:right;">${pct.toFixed(1)}%</span></div>`;
  }).join('')}</div>`;
}

function openRecordSheet(r) {
  const x = r.raw;
  let body = `<div class="sheet-sec"><h4>Summary</h4><p style="margin:0 0 12px;font-size:14px;">${statusDot(r.varTier, r.varLabel)} — ${esc(r.how)}</p>`;

  if (r.kind === 'ncorf') {
    body += `<dl class="kv">
      <dt>ORF ID</dt><dd class="mono">${esc(x.id)}</dd>
      <dt>Coordinates</dt><dd class="mono">${x.s ? `${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${esc(x.st)})` : `${esc(x.c)} ${esc(x.st)}`}</dd>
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
    const locId = r.kind === 'hml2' ? x.id : x.id;
    const allTraits = DB.traitsByLocus[locId] || (r.trait ? [r.trait] : []);
    const tr = allTraits[0] || r.trait;
    const linkedOrfs = DB.orfsByLocus[locId] || [];
    const linkedEpi = DB.epiByLocus[locId] || [];
    body += `<dl class="kv">
      <dt>Coordinates</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${esc(x.st)})${r.band ? ' · ' + esc(r.band) : ''}</dd>
      <dt>Element</dt><dd>${r.kind === 'hml2' ? `HERV-K (HML-2) · ${esc(cleanClassLabel(x.et))}` : `${esc(x.fam)} / ${esc(x.sub)}`}</dd>
      <dt>Presence (754 haps)</dt><dd>${((x.pf ?? 0) * 100).toFixed(1)}% (${x.np}/${x.nh} haplotypes)</dd>
      <dt>Structure</dt><dd>${x.prv} provirus · ${x.sltr} solo-LTR${x.mc ? ` · ${x.mc} multi-copy` : ''}</dd>
      <dt>Intact Pfam ORFs</dt><dd>${esc(x.ft || 'None (non-coding)')}</dd>
      ${x.gn || x.gc ? `<dt>Nearest gene</dt><dd>${esc(x.gn || x.gc)}</dd>` : ''}
      ${tr ? `<dt>Polymorphic trait</dt><dd>${esc(cleanClassLabel(tr.cat))} — ${esc(tr.def || '')}</dd>` : ''}
      ${tr ? `<dt>Short-read tag</dt><dd>${tr.tag ? `${esc(tr.tag)} (r² = ${tr.r2?.toFixed(2) ?? '—'})` : 'Long-read only (untagged)'}</dd>` : ''}
      ${(tr && tr.tgw) || x.gwas ? `<dt>GWAS</dt><dd>${esc((tr && tr.tgw) || x.gwas)}</dd>` : ''}
      ${tr && tr.tqtl ? `<dt>MAGE eQTL / sQTL</dt><dd>${esc(tr.tqtl)}</dd>` : ''}
    </dl></div>`;

    if (tr) body += popBars(tr.afr, tr.amr, tr.eas, tr.eur, tr.sas, false);
    else if (r.kind === 'hml2') body += popBars(x.afr, null, x.eas, x.eur, null, false);

    if (linkedOrfs.length) {
      body += `<div class="sheet-sec"><h4>Per-ORF intactness across 754 haplotypes</h4>
        <div class="table-surface"><table>
          <colgroup><col style="width:42%" /><col style="width:32%" /><col style="width:26%" /></colgroup>
          <thead><tr><th>ORF</th><th>Ref → Modal (Max)</th><th>Intact</th></tr></thead>
          <tbody>${linkedOrfs.map(o => `<tr>
            <td class="mono"><strong>${esc(o.ft)}</strong><span class="sub">${esc((o.dom || '').replace(/;/g, ', '))}</span></td>
            <td class="mono">${o.ref_aa} → ${o.mod_aa} (${o.max_aa}) aa${o.n_res ? `<span class="sub">${o.n_res} restored haps</span>` : ''}</td>
            <td class="mono">${((o.freq ?? 0) * 100).toFixed(1)}%<span class="sub">${o.n_int}/754</span></td>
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
    body += `<dl class="kv">
      <dt>Coordinates</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${x.bp} bp)</dd>
      <dt>Subfamily</dt><dd>${esc(x.fam)} / ${esc(x.sub)}</dd>
      <dt>Allele frequency</dt><dd>${((x.af ?? 0) * 100).toFixed(1)}% (Fst = ${x.fst ?? '—'})</dd>
      <dt>Flanking 5mC Δ</dt><dd>${x.mc5 ?? '—'}</dd>
      <dt>ENCODE cCRE</dt><dd>${esc(x.ccre || 'None')}</dd>
      ${x.gwas ? `<dt>GWAS</dt><dd>${esc(x.gwas)}</dd>` : ''}
    </dl></div>`;
    body += popBars(x.afr, x.amr, x.eas, x.eur, x.sas, false);
  } else if (r.kind === 'epigenome') {
    body += `<dl class="kv">
      <dt>Assay</dt><dd>${esc(cleanClassLabel(x.mod))}</dd>
      <dt>Trait ID</dt><dd class="mono">${esc(x.tid)}</dd>
      <dt>Coordinates</dt><dd class="mono">${esc(x.c)}:${x.pos.toLocaleString()}</dd>
      <dt>Effect / FDR q</dt><dd>${x.eff} (q = ${esc(x.q)})</dd>
      <dt>Notes</dt><dd>${esc(x.notes)}</dd>
    </dl></div>`;
  } else if (r.kind === 'teorf') {
    body += `<dl class="kv">
      <dt>Coordinates</dt><dd class="mono">${esc(x.c)}:${x.s.toLocaleString()}–${x.e.toLocaleString()} (${esc(x.st)})</dd>
      <dt>Feature / Domain</dt><dd>${esc(x.ft)} · ${esc(x.dom || '—')}</dd>
      <dt>GRCh38 → Modal</dt><dd>${x.ref_aa} aa → ${x.mod_aa} aa (max ${x.max_aa} aa)</dd>
      <dt>Intact haplotypes</dt><dd>${x.n_int} / 754 (${((x.freq ?? 0) * 100).toFixed(1)}%)</dd>
      <dt>Restored / Lost</dt><dd>${x.n_res} restored · ${x.n_lost} lost</dd>
    </dl></div>`;
    body += popBars(x.afr, x.amr, x.eas, x.eur, x.sas, false);
  }

  if (r.chrom && r.start > 0) {
    body += `<div><a class="btn btn-sm" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${r.chrom}:${Math.max(1, r.start - 500)}-${Math.max(r.end, r.start + 500) + 500}" target="_blank" rel="noopener">View on UCSC Genome Browser (hg38) &nearr;</a></div>`;
  }
  openSheet(r.name, `${r.typeLabel} · ${r.subId}`, body);
}

// =====================================================================
// TAB 3: FASTA BUILDER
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
