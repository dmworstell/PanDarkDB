/* PanDarkDB — Expression, Exonization, Cancer Splicing, Kidney Dual-EM & RM 4.2.4 Shards
 * 100% static client-side lazy-loading module (GitHub Pages compatible, zero initial load cost).
 * Relies on global helpers from app.js: fetchJsonMaybeGz, esc, trimText, bi, dl, openSheet,
 * openRecordSheet, setPanSheetRecordActionsVisible, renderPager, DB, PAGE_SIZE.
 */
(function () {
  'use strict';

  const EXPR_REL_STAMP = '?r=c84d9848';
  const EXPR_PAGE_SIZE = typeof PAGE_SIZE === 'number' ? PAGE_SIZE : 50;
  const GROUP_BIN_LRU_MAX = 24;

  const FEATURE_SHARD_FILES = {
    genes: ['features_genes.json.gz'],
    ltr: ['features_ltr_0.json.gz', 'features_ltr_1.json.gz', 'features_ltr_2.json.gz'],
    line: ['features_line_0.json.gz', 'features_line_1.json.gz', 'features_line_2.json.gz', 'features_line_3.json.gz'],
    sine: ['features_sine_0.json.gz', 'features_sine_1.json.gz', 'features_sine_2.json.gz', 'features_sine_3.json.gz', 'features_sine_4.json.gz'],
    sva_ple: ['features_sva_ple.json.gz'],
  };

  const EXON_LINK_FILES = [
    'exonized_tx_links_0.json.gz',
    'exonized_tx_links_1.json.gz',
    'exonized_tx_links_2.json.gz',
    'exonized_tx_links_3.json.gz',
    'exonized_tx_links_4.json.gz',
  ];

  const SHARD_CHROMS = [
    'chr1', 'chr2', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9', 'chr10',
    'chr11', 'chr12', 'chr13', 'chr14', 'chr15', 'chr16', 'chr17', 'chr18', 'chr19',
    'chr20', 'chr21', 'chr22', 'chrX', 'chrY', 'chrM', 'alt_fix_unplaced',
  ];

  const HERV_CLADES_ORDER = [
    'HML-1', 'HML-2', 'HML-3', 'HML-4', 'HML-5', 'HML-6', 'HML-7', 'HML-8', 'HML-9', 'HML-10', 'ERVK-other',
    'HERV-1', 'HERV-9', 'HERV-15', 'HERV-E', 'HERV-H', 'HERV-I', 'HERV-R', 'HERV-S71', 'HERV-W',
    'HUERS', 'MER4/HERV-4', 'MER41', 'PRIMA4', 'ERV1-other',
    'ERVL', 'ERVL-MaLR', 'Gypsy', 'DIRS', 'LTR',
  ];

  const OVERLAP_META = {
    ANNOTATED_TE_TRANSCRIPT: { label: 'Annotated TE tx', cls: 'ex-tag-warn', note: 'GENCODE transcript is itself the HERV/TE transcript (e.g. 3q12.3, PCAT14). Use primary HERV-only EM total TPM; do not subtract.' },
    TE_TSS_INITIATED: { label: 'TE TSS-initiated', cls: 'ex-tag-warn', note: 'TE provides an annotated sense-strand transcript start site. Use primary HERV-only EM total TPM; do not treat the gene as driving the TE.' },
    EXONIZED_5P_NON_TSS: { label: 'Exonized (5\')', cls: 'ex-tag-info', note: 'TE lies within a 5\' exon downstream of a non-TE TSS.' },
    EXONIZED_INTERNAL_OR_3P: { label: 'Exonized (int/3\')', cls: 'ex-tag-info', note: 'TE is exonized inside an internal or 3\' exon of an overlapping transcript. Primary total TPM preserves full transcription; secondary residual reports non-GENCODE-attributed reads.' },
    UNANNOTATED_NONEXONIC: { label: 'Non-exonic', cls: 'ex-tag-muted', note: 'Does not overlap an annotated GENCODE v50 exon.' },
  };

  const NON_HERV_LTR_CLADES = new Set(['ERVL-MaLR', 'Gypsy', 'DIRS', 'LTR']);

  function isNonHervLtr(fam, clade) {
    return NON_HERV_LTR_CLADES.has(clade) || fam === 'LTR/ERVL-MaLR' || fam === 'LTR/Gypsy' || fam === 'LTR/DIRS';
  }

  function formatStructLabel(struct, fam = '', clade = '') {
    const s = String(struct || '');
    const isMalr = fam === 'LTR/ERVL-MaLR' || clade === 'ERVL-MaLR';
    const isNonHerv = isNonHervLtr(fam, clade);
    if (s === 'provirus_2ltr') return isMalr ? '2-LTR + internal (MaLR)' : (isNonHerv ? '2-LTR + internal' : 'Provirus (2 LTRs)');
    if (s === 'provirus_1ltr') return isMalr ? '1-LTR + internal (MaLR)' : (isNonHerv ? '1-LTR + internal' : 'Provirus (1 LTR)');
    if (s === 'ltr_bearing_remnant') return 'LTR-bearing remnant';
    if (s === 'internal_only') return 'Internal only';
    if (s === 'solo_ltr') return 'Solo-LTR';
    if (s === 'ltr_fragment') return 'LTR fragment';
    if (s === 'te_elem') return 'TE copy';
    return s;
  }

  const CODING_ROLE_LABELS = {
    CDS: 'CDS (coding)',
    FIVE_PRIME_UTR: "5' UTR",
    THREE_PRIME_UTR: "3' UTR",
    PC_GENE_OTHER_EXON: 'Noncoding tx in coding gene',
    NONCODING: 'Noncoding',
  };

  function formatCodingRole(cr) {
    return CODING_ROLE_LABELS[cr] || cr || '';
  }

  const EXON_ROLE_LABELS = {
    FIRST_TSS: 'First exon (TSS)',
    FIRST: 'First exon',
    INTERNAL: 'Internal',
    LAST: 'Last exon',
    SINGLE: 'Single exon',
    SINGLE_TSS: 'Single exon (TSS)',
  };
  function formatExonRole(er) {
    if (!er) return '';
    return String(er).split(',').map(s => EXON_ROLE_LABELS[s.trim()] || s.trim().replace(/_/g, ' ')).join(' / ');
  }
  function formatGeneType(gt) {
    if (!gt) return '';
    const s = String(gt);
    if (s === 'protein_coding') return 'protein-coding';
    return s.replace(/_/g, ' ');
  }
  const SPLICE_EVENT_LABELS = {
    TE_DONOR_TO_EXON: 'TE donor → exon',
    EXON_TO_TE_ACCEPTOR: 'Exon → TE acceptor',
    NOVEL_TO_TE_ACCEPTOR: 'Novel → TE acceptor',
    TE_DONOR_TO_NOVEL: 'TE donor → novel',
    TE_INTERNAL: 'Internal TE splice',
    TE_TO_TE: 'TE → TE',
    EXON_SKIP: 'Exon skip',
    ALT_DONOR: 'Alt donor',
    ALT_ACCEPTOR: 'Alt acceptor',
    NOVEL_DONOR: 'Novel donor',
    NOVEL_ACCEPTOR: 'Novel acceptor',
    NOVEL_PAIR: 'Novel pair',
    NOVEL_COMBINATION: 'Novel combination',
    ANNOTATED: 'Annotated',
  };
  function formatSpliceEvent(ev) {
    if (!ev) return '';
    return SPLICE_EVENT_LABELS[ev] || String(ev).toLowerCase().replace(/_/g, ' ').replace(/\bte\b/g, 'TE').replace(/^./, c => c.toUpperCase());
  }
  const TIER_LABELS = {
    CANCER_SPECIFIC_STRICT: 'Cancer-specific (strict)',
    CANCER_SPECIFIC: 'Cancer-specific',
    CANCER_ENRICHED: 'Cancer-enriched',
    CANCER_TESTIS_OR_PITUITARY: 'Cancer-testis / pituitary',
    TISSUE_ENRICHED: 'Tissue-enriched',
    BROAD_SOMATIC: 'Broad somatic',
    LOW_OR_ABSENT: 'Low / absent',
  };
  function formatTierLabel(t) {
    return TIER_LABELS[t] || String(t || '').replace(/_/g, ' ').toLowerCase().replace(/^./, c => c.toUpperCase());
  }
  function findTopSomaticAndNormal(gm, medArr) {
    if (!gm || !medArr) return { somName: '', normName: '' };
    let bestSom = -1, somName = '', bestNorm = -1, normName = '';
    for (let i = 0; i < gm.groups.length; i++) {
      const g = gm.groups[i];
      const val = medArr[g.id];
      if (val == null || Number.isNaN(val)) continue;
      if (g.source === 'gtex' && g.category === 'somatic') {
        if (val > bestSom) { bestSom = val; somName = g.label; }
      } else if (g.source === 'tcga_normal') {
        if (val > bestNorm) { bestNorm = val; normName = g.project; }
      }
    }
    return { somName: bestSom > 0 ? somName : '', normName: bestNorm > 0 ? normName : '' };
  }

  const CACHE = {
    groupsMeta: null,
    vocab: null,
    hml2Full: null,
    hml2Rows: null,
    hml2ByChr: null,
    hml2ByFid: null,
    featureShards: new Map(), // part -> rows[]
    featureByChr: new Map(),  // part -> Map(chrom -> rows[])
    groupBins: new Map(),     // gid -> Uint8Array (LRU)
    fullVecByFid: new Map(),  // f_id -> { med: Float32Array, pct1: Float32Array, partial: bool, loadedSet: Set }
    exonLinks: null,
    exonByTeFid: null,
    exonTeMeta: null,         // Map(f_id -> [f_id, id, cls_i, clade_i, sub_i, chrom_i, start, end, strand_b, tier_i])
    txVocab: null,
    txShards: new Map(),      // chrom -> { tx, gc }
    rmArchVocab: null,
    rmArchShards: new Map(),  // chrom -> { te_id: [arch[], links[]] }
    splicing: new Map(),      // 'retro'|'nonte'|'cassette' -> { cols, rows }
    kidney: null,
    kidneyById: null,
    kidneyByChr: null,
    teVocab: null,
    hervShards: new Map(),
    teShards: new Map(),
    rm424Hml2: null,
    nonref473: null,
  };
  const INFLIGHT = new Map();

  const STATE = {
    exprInited: false,
    exprSub: 'features',
    feat: { cls: 'hml2', page: 1, filtered: [], loading: false, sort: 'max_tum:-1', activeGid: null, activeBin: null, activeBinGid: null, reqSeq: 0 },
    exon: { page: 1, filtered: [], sort: 'frac:-1', loaded: false },
    spl: { ds: 'retro', page: 1, filtered: [], sort: 'tum_n3:-1' },
    kid: { mode: 'herv', page: 1, filtered: [], sort: 'med_tot:-1' },
    shardsInited: false,
    shards: { ds: 'herv', chrom: 'chr22', page: 1, filtered: [], sort: 'pos:1', loadedKey: '' },
    drawerOpt: { scale: 'log', sort: 'val', expandAll: false },
  };

  // --- Utilities ---
  function exprUrl(rel) {
    return rel + EXPR_REL_STAMP;
  }

  function decodeU16Tpm(u) {
    if (u <= 0) return 0;
    if (u <= 10000) return u / 100;
    if (u <= 55000) return 100 + (u - 10000) / 10;
    return 4600 + (u - 55000);
  }

  function fmtTpm(v) {
    if (v == null || Number.isNaN(Number(v))) return '—';
    const n = Number(v);
    if (n === 0) return '0';
    if (n >= 1000) return Math.round(n).toLocaleString();
    if (n >= 100) return n.toFixed(1);
    if (n >= 1) return n.toFixed(2);
    if (n >= 0.01) return n.toFixed(3);
    return '<0.01';
  }

  function fmtBp(n) {
    const v = Number(n || 0);
    return v ? `${v.toLocaleString()} bp` : '—';
  }

  function parseCoordQuery(q) {
    const m = String(q || '').trim().replace(/,/g, '').match(/^(chr[0-9A-Za-z_]+):(\d+)(?:-(\d+))?$/i);
    if (!m) return null;
    const cRaw = m[1];
    let chrom = cRaw.toLowerCase().startsWith('chr') ? ('chr' + cRaw.slice(3)) : cRaw;
    chrom = chrom.replace(/^chr(x|y|mt|m)$/i, (_, k) => 'chr' + (k.toUpperCase() === 'MT' ? 'M' : k.toUpperCase()));
    const s = parseInt(m[2], 10);
    const e = m[3] ? parseInt(m[3], 10) : s;
    return { chrom, start: Math.min(s, e), end: Math.max(s, e) };
  }

  function ucscLink(chrom, start, end, pad = 250) {
    if (!chrom || !String(chrom).startsWith('chr') || !start) return '';
    const s = Math.max(1, Number(start) - pad);
    const e = Math.max(Number(end || start), Number(start)) + pad;
    return `https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=${encodeURIComponent(`${chrom}:${s}-${e}`)}`;
  }

  function dedupLoad(key, fn) {
    if (INFLIGHT.has(key)) return INFLIGHT.get(key);
    const p = Promise.resolve().then(fn).finally(() => INFLIGHT.delete(key));
    INFLIGHT.set(key, p);
    return p;
  }

  async function fetchBytesMaybeGz(path) {
    const res = await fetch(path);
    if (!res.ok) throw new Error(`HTTP ${res.status} loading ${path}`);
    const buf = await res.arrayBuffer();
    const u8 = new Uint8Array(buf);
    if (u8.length >= 2 && u8[0] === 0x1f && u8[1] === 0x8b) {
      const ds = new DecompressionStream('gzip');
      const out = await new Response(new Blob([u8]).stream().pipeThrough(ds)).arrayBuffer();
      return new Uint8Array(out);
    }
    return u8;
  }

  function setStatus(elId, msg, isErr = false) {
    const el = document.getElementById(elId);
    if (!el) return;
    if (!msg) { el.style.display = 'none'; el.textContent = ''; return; }
    el.style.display = 'block';
    el.style.color = isErr ? 'var(--danger)' : 'var(--muted)';
    el.textContent = msg;
  }

  function tierTagHtml(tier) {
    const t = String(tier || 'LOW');
    const map = {
      CANCER_SPECIFIC_STRICT: ['Cancer-specific', 'ex-tag-danger'],
      CANCER_TESTIS_OR_PIT: ['Cancer-testis / pit', 'ex-tag-warn'],
      CANCER_TESTIS_OR_PITUITARY: ['Cancer-testis / pit', 'ex-tag-warn'],
      CANCER_ENRICHED: ['Cancer-enriched', 'ex-tag-accent'],
      TESTIS_SPECIFIC: ['Testis-specific', 'ex-tag-info'],
      TISSUE_ENRICHED: ['Tissue-enriched', 'ex-tag-ok'],
      BROAD_SOMATIC: ['Broad somatic', 'ex-tag-muted'],
      LOW: ['Low', 'ex-tag-muted'],
    };
    const [lbl, cls] = map[t] || [t, 'ex-tag-muted'];
    return `<span class="ex-tag ${cls}" title="${esc(t)}">${esc(lbl)}</span>`;
  }

  function overlapTagHtml(oc) {
    const info = OVERLAP_META[oc] || { label: oc || '—', cls: 'ex-tag-muted', note: '' };
    return `<span class="ex-tag ${info.cls}" title="${esc(info.note || oc || '')}">${esc(info.label)}</span>`;
  }

  function identTagHtml(id) {
    const s = String(id || '');
    const cls = (s === 'UNIQUE_DOMINANT' || s === 'ANCHORED' || s === 'SNP_ANCHORED')
      ? 'ex-tag-ok'
      : (s === 'WEAKLY_ANCHORED' ? 'ex-tag-warn' : 'ex-tag-muted');
    return `<span class="ex-tag ${cls}" title="${esc(s)}">${esc(s.replace(/_/g, ' ').toLowerCase())}</span>`;
  }

  function exportTsv(filename, header, rows, totalRows = null, meta = null) {
    const CHUNK_ROWS = 4096;
    const ESC_RE = /[\t\r\n]/;
    const ESC_ALL_RE = /[\t\r\n]+/g;
    const escCell = v => {
      if (v == null) return '';
      const t = typeof v;
      if (t === 'number' || t === 'boolean') return String(v);
      const s = t === 'string' ? v : String(v);
      return ESC_RE.test(s) ? s.replace(ESC_ALL_RE, ' ') : s;
    };
    const mapRow = (meta && typeof meta.mapRow === 'function') ? meta.mapRow : null;
    const nRows = rows ? rows.length : 0;
    const total = (totalRows != null && Number.isFinite(Number(totalRows))) ? Number(totalRows) : nRows;
    const rel = (meta && meta.release) || (typeof PAN_RELEASE_ID !== 'undefined' ? PAN_RELEASE_ID : 'unknown');
    const asm = (meta && meta.assembly) || 'GRCh38.p14';
    const filt = (meta && meta.filters) ? String(meta.filters).replace(ESC_ALL_RE, ' ') : 'none (default)';
    const parts = [
      `# source: PanDarkDB\n` +
      `# release: ${rel}\n` +
      `# assembly: ${asm}\n` +
      `# exported_rows: ${nRows} / total_matching_rows: ${total}\n` +
      `# filters: ${filt}\n` +
      `# format: TSV (lines starting with '#' are metadata comments; skip with comment='#' in pandas/R)\n` +
      header.map(escCell).join('\t') + '\n',
    ];
    let buf = [];
    for (let i = 0; i < nRows; i++) {
      const cols = mapRow ? mapRow(rows[i], i) : rows[i];
      const nCols = cols.length;
      if (nCols === 0) {
        buf.push('');
      } else {
        let line = escCell(cols[0]);
        for (let j = 1; j < nCols; j++) line += '\t' + escCell(cols[j]);
        buf.push(line);
      }
      if (buf.length >= CHUNK_ROWS) {
        parts.push(buf.join('\n') + '\n');
        buf = [];
      }
    }
    if (buf.length) {
      parts.push(buf.join('\n') + '\n');
      buf = [];
    }
    const mime = 'text/tab-separated-values;charset=utf-8';
    const payload = typeof Blob === 'function' ? new Blob(parts, { type: mime }) : parts.join('');
    dl(filename, payload, mime);
    return { filename, exportedRows: nRows, totalRows: total, chunks: parts.length };
  }

  function findCatalogRecord(chrom, start, end, locusId, ensg, refBuild = 'GRCh38', strand = '') {
    const m = findCatalogMatch(chrom, start, end, locusId, ensg, refBuild, strand);
    return (m && (m.kind === 'exact_id' || m.kind === 'same_locus')) ? m.rec : null;
  }

  function normStrandStr(s) {
    if (s === '+' || s === '-') return s;
    if (s === 1 || s === '1' || s === true) return '+';
    if (s === 0 || s === '0') return '-';
    return '';
  }

  function extractTeFamilyKey(text) {
    const u = String(text || '').toUpperCase();
    if (!u) return '';
    if (/(?:^|[^A-Z0-9])(HML-?2|KCON|LTR5_HS|LTR5A|LTR5B)(?=$|[^A-Z0-9_]|__|_CHR)/.test(u)) return 'HML2';
    if (/(?:^|[^A-Z0-9])LTR5(?=$|__|[^A-Z0-9])/.test(u)) return 'HML2';
    if (/(?:^|[^A-Z0-9])HERV-?K(?:-INT)?(?=$|__|[^A-Z0-9_]|_CHR)/.test(u)) return 'HML2';
    if (/(?:^|[^A-Z0-9])HERV_K(?=$|__|_CHR)/.test(u)) return 'HML2';
    const hk = u.match(/(?:^|[^A-Z0-9])HERV-?K(\d+|C\d+)/);
    if (hk) return `HERVK${hk[1]}`;
    if (/(?:^|[^A-Z0-9])(HERV-?H|ERVH|LTR7(?![0-9]))/.test(u)) return 'HERVH';
    if (/(?:^|[^A-Z0-9])(HERV-?W|ERVW|HERV17|LTR17)/.test(u)) return 'HERVW';
    if (/(?:^|[^A-Z0-9])(HERV-?E|ERVE|LTR2(?![0-9]))/.test(u)) return 'HERVE';
    if (/(?:^|[^A-Z0-9])(HERV-?9|ERV9|LTR12)/.test(u)) return 'HERV9';
    if (/(?:^|[^A-Z0-9])(HERV-?3|ERV3|LTR4(?![0-9]))/.test(u)) return 'HERV3';
    if (/(?:^|[^A-Z0-9])(HERV-?L|ERVL|MLT2)(?![A-Z])/.test(u)) return 'HERVL';
    if (/(?:^|[^A-Z0-9])(HERVS71|LTR6(?![0-9]))/.test(u)) return 'HERVS71';
    if (/(?:^|[^A-Z0-9])(HERVP71|LTR71)/.test(u)) return 'HERVP71';
    if (/(?:^|[^A-Z0-9])(HERVIP10|LTR10)/.test(u)) return 'HERVIP10';
    if (/(?:^|[^A-Z0-9])HERVF[HC]/.test(u)) return 'HERVF';
    if (/(?:^|[^A-Z0-9])PABL/.test(u)) return 'PABL';
    if (/(?:^|[^A-Z0-9])THE1/.test(u)) return 'THE1';
    if (/(?:^|[^A-Z0-9])MLT1/.test(u)) return 'MLT1';
    if (/(?:^|[^A-Z0-9])MST[A-D]/.test(u)) return 'MST';
    if (/(?:^|[^A-Z0-9])HARLEQUIN/.test(u)) return 'HARLEQUIN';
    if (/(?:^|[^A-Z0-9])HUERS/.test(u)) return 'HUERS';
    if (/(?:^|[^A-Z0-9])PRIMA4/.test(u)) return 'PRIMA4';
    if (/(?:^|[^A-Z0-9])MER41/.test(u)) return 'MER41';
    if (/(?:^|[^A-Z0-9])(MER4(?![0-9])|HERV-?4|LOR1)/.test(u)) return 'MER4';
    const mm = u.match(/(?:^|[^A-Z0-9])(MER|LTR)(\d+)/);
    if (mm) return `${mm[1]}${mm[2]}`;
    if (/(?:^|[^A-Z0-9])(L1(?:HS|PA|PB|M|P|MC|MD|ME|PREC)?(?=$|__|[^A-Z0-9])|LINE-?1|HAL1)/.test(u)) return 'L1';
    if (/(?:^|[^A-Z0-9])L2(?=$|__|[^A-Z0-9])/.test(u)) return 'L2';
    if (/(?:^|[^A-Z0-9])SVA/.test(u)) return 'SVA';
    if (/(?:^|[^A-Z0-9])ALU/.test(u)) return 'ALU';
    return '';
  }

  function recordTeFamilyKey(r) {
    if (!r) return '';
    if (r.kind === 'hml2') return 'HML2';
    const parts = [r.raw?.sub, r.raw?.fam, r.raw?.clade, r.raw?.subfamily, r.name, r.uid].filter(Boolean);
    for (const p of parts) {
      const k = extractTeFamilyKey(p);
      if (k) return k;
    }
    return '';
  }

  function findCatalogMatch(chrom, start, end, locusId, ensg, refBuild = 'GRCh38', strand = '') {
    if (typeof DB === 'undefined') return null;
    const wantChm13 = refBuild === 'CHM13';
    if (ensg) {
      const base = String(ensg).split('.')[0];
      const byId = DB.byUid[`lnc:${base}`] || DB.byUid[`pg:${base}`] || DB.byUid[`ncg:${base}`];
      if (!byId) return null;
      if (chrom && byId.chrom && byId.chrom !== chrom) {
        return { rec: byId, kind: 'par_copy', note: `PAR alternate copy on ${byId.chrom}` };
      }
      return { rec: byId, kind: 'exact_id', note: 'exact ENSG match' };
    }
    if (locusId) {
      const direct = DB.byUid[`hml2:${locusId}`] || DB.byUid[`loc:${locusId}`] || DB.byUid[`tandem:${locusId}`] || DB.byUid[locusId];
      if (direct && (direct.refGenome === 'CHM13') === wantChm13 && (!chrom || !direct.chrom || direct.chrom === chrom)) {
        return { rec: direct, kind: 'exact_id', note: 'exact catalog ID' };
      }
      if (Array.isArray(DB.unified)) {
        const byRm = DB.unified.find(r => r.raw?.rm424_id === locusId && (r.refGenome === 'CHM13') === wantChm13 && (!chrom || !r.chrom || r.chrom === chrom));
        if (byRm) {
          const pref = (byRm.kind === 'locus' && byRm.raw?.id && DB.byUid[`hml2:${byRm.raw.id}`]) || byRm;
          return { rec: pref, kind: 'exact_id', note: 'exact RM 4.2.4 ID' };
        }
      }
    }
    if (!chrom || !start || !Array.isArray(DB.unified)) return null;
    const s = Number(start), e = Number(end || start);
    const qLen = Math.max(1, e - s + 1);
    const qSt = normStrandStr(strand);
    const lidU = String(locusId || '').toUpperCase();
    const wantHerv = !lidU || /^(HERV|LTR|ERV|MER|MLT|THE|MST|PRIMA|HARLEQUIN|HUERS|PABLA|PABLB|HML|DISCOV_HERV|GEVE_H|POLYLTR_)/.test(lidU);
    const wantLine = /^(L1|L2|L3|LINE|CR1|HAL1|GEVE_L1|DISCOV_LINE)/.test(lidU);
    const qFam = extractTeFamilyKey(lidU);
    let bestSame = null, bestSameScore = -1, bestSamePri = 99;
    let bestCtx = null, bestCtxScore = -1, bestCtxNote = '';
    const priOf = k => (k === 'hml2' ? 0 : k === 'locus' ? 1 : k === 'tandem_herv' ? 2 : 99);
    for (let i = 0; i < DB.unified.length; i++) {
      const r = DB.unified[i];
      if ((r.refGenome === 'CHM13') !== wantChm13) continue;
      if (r.chrom !== chrom || r.end < s || r.start > e) continue;
      const pri = priOf(r.kind);
      if (pri > 2) continue;
      if (lidU) {
        const rIsHerv = r.kind === 'hml2' || r.kind === 'tandem_herv' || r.raw?.cls === 'HERV_Retroviridae';
        const rIsLine = r.kind === 'locus' && /LINE/i.test(String(r.raw?.cls || r.typeLabel || ''));
        if (wantLine && !rIsLine) continue;
        if (wantHerv && !wantLine && !rIsHerv) continue;
        if (!wantHerv && !wantLine) continue;
      }
      const ovl = Math.min(r.end, e) - Math.max(r.start, s) + 1;
      const rLen = Math.max(1, r.end - r.start + 1);
      const fracQ = ovl / qLen;
      const fracR = ovl / rLen;
      const fracMin = ovl / Math.min(qLen, rLen);
      const fracUnion = ovl / (qLen + rLen - ovl);
      if (fracMin < 0.25 && fracUnion < 0.25) continue;
      const rSt = normStrandStr(r.strand || r.raw?.st || r.raw?.strand || '');
      const strandOk = !qSt || !rSt || qSt === rSt;
      const rFam = recordTeFamilyKey(r);
      const famOk = (qFam === 'HML2')
        ? (r.kind === 'hml2' || rFam === 'HML2')
        : (!qFam || !rFam || qFam === rFam || (r.kind === 'tandem_herv' && (r.raw?.clade || '').toUpperCase().includes(qFam.slice(0, 4))));
      const spanOk = fracQ >= 0.5 && (fracR >= 0.5 || r.kind === 'hml2' || r.kind === 'tandem_herv' || fracUnion >= 0.5);
      const score = fracUnion * 2 + fracMin + (strandOk ? 0.5 : 0) + (famOk ? 0.5 : 0);
      if (strandOk && famOk && spanOk) {
        if (pri < bestSamePri || (pri === bestSamePri && score > bestSameScore)) {
          bestSame = r; bestSameScore = score; bestSamePri = pri;
        }
      } else if (fracQ >= 0.5 || fracR >= 0.5 || fracUnion >= 0.25) {
        const reasons = [];
        if (!strandOk) reasons.push(`opposite strand ${rSt}`);
        if (!famOk) reasons.push(`different family: ${rFam || r.raw?.sub || r.kind}`);
        if (!spanOk) reasons.push(`nested/partial overlap: ${Math.round(fracQ * 100)}% of query, ${Math.round(fracR * 100)}% of catalog`);
        if (score > bestCtxScore) {
          bestCtx = r; bestCtxScore = score; bestCtxNote = reasons.join(', ');
        }
      }
    }
    if (bestSame) return { rec: bestSame, kind: 'same_locus', note: 'coordinate/strand/family verified' };
    if (bestCtx) return { rec: bestCtx, kind: 'contextual', note: bestCtxNote };
    return null;
  }

  function renderCatalogLinkBtn(catMatch) {
    if (!catMatch || !catMatch.rec) return '';
    if (catMatch.kind === 'exact_id' || catMatch.kind === 'same_locus') {
      return `<button type="button" class="btn btn-sm btn-primary" onclick="openRecordSheet(DB.byUid['${esc(catMatch.rec.uid)}'])">Open in Catalog &rarr;</button>`;
    }
    return `<button type="button" class="btn btn-sm" onclick="openRecordSheet(DB.byUid['${esc(catMatch.rec.uid)}'])" title="${esc(catMatch.note || '')}">Related (${esc(catMatch.note || 'overlapping')}): ${esc(catMatch.rec.name || catMatch.rec.uid)} &rarr;</button>`;
  }

  window.findCatalogMatch = findCatalogMatch;
  window.findCatalogRecord = findCatalogRecord;

  function renderBarList(items, maxVal, opts = {}) {
    if (!items.length) return '<p class="note-line">No groups to display.</p>';
    const isLog = Boolean(opts.log);
    const scaleMax = isLog ? Math.max(1.2, Math.log2(maxVal + 1)) : Math.max(0.1, maxVal);
    return `<div class="ex-bar-list">${items.map(it => {
      const v = Number(it.val || 0);
      const pv = isLog ? Math.log2(v + 1) : v;
      const w = v > 0 ? Math.max(1.2, (pv / scaleMax) * 100) : 0;
      const col = it.color || 'var(--bar-fill)';
      const tag = it.badge ? ` <span class="ex-mini-badge"${it.badgeTip ? ` title="${esc(it.badgeTip)}"` : ''}>${esc(it.badge)}</span>` : '';
      const right = it.right != null ? it.right : `${fmtTpm(v)} TPM`;
      return `<div class="bar-row ex-bar-row${it.highlight ? ' is-hi' : ''}" title="${esc(it.tip || `${it.label}: ${fmtTpm(v)} TPM`)}">
        <span class="ex-bar-lbl">${esc(it.label)}${tag}</span>
        <div class="bar-track"><div class="bar-fill" style="width:${w.toFixed(1)}%;background:${col};"></div></div>
        <span class="ex-bar-val mono">${esc(right)}</span>
      </div>`;
    }).join('')}</div>`;
  }

  function readGroupBin(bin, K, fId) {
    const dv = new DataView(bin.buffer, bin.byteOffset, bin.byteLength);
    const u16 = dv.getUint16(fId * 2, true);
    const pct = bin[2 * K + fId] / 2;
    return [decodeU16Tpm(u16), pct];
  }

  function putGroupBinLru(gid, u8) {
    if (CACHE.groupBins.has(gid)) CACHE.groupBins.delete(gid);
    CACHE.groupBins.set(gid, u8);
    if (CACHE.groupBins.size > GROUP_BIN_LRU_MAX) {
      const oldest = CACHE.groupBins.keys().next().value;
      if (oldest !== STATE.feat.activeGid) CACHE.groupBins.delete(oldest);
      else {
        for (const k of CACHE.groupBins.keys()) {
          if (k !== STATE.feat.activeGid) { CACHE.groupBins.delete(k); break; }
        }
      }
    }
  }

  // --- Data Loaders ---
  async function loadGroupsAndVocab() {
    if (CACHE.groupsMeta && CACHE.vocab) return { gm: CACHE.groupsMeta, vocab: CACHE.vocab };
    return dedupLoad('gm_vocab', async () => {
      const [gm, vocab] = await Promise.all([
        fetchJsonMaybeGz(exprUrl('data/expr/groups_111.json')),
        fetchJsonMaybeGz(exprUrl('data/expr/vocab.json')),
      ]);
      CACHE.groupsMeta = gm;
      CACHE.vocab = vocab;
      return { gm, vocab };
    });
  }

  async function loadHml2Full() {
    if (CACHE.hml2Full && CACHE.hml2Rows) return CACHE.hml2Full;
    return dedupLoad('hml2_full', async () => {
      const [{ gm }, data] = await Promise.all([
        loadGroupsAndVocab(),
        fetchJsonMaybeGz(exprUrl('data/expr/hml2_1259_full_111grp.json.gz')),
      ]);
      const groups = gm.groups;
      const tumIds = groups.filter(g => g.source === 'tcga_tumor' && !g.exclude_from_default_cs_tier).map(g => g.id);
      const somIds = groups.filter(g => g.source === 'gtex' && g.category === 'somatic').map(g => g.id);
      const normIds = groups.filter(g => g.source === 'tcga_normal').map(g => g.id);
      const testisG = groups.find(g => g.code === 'GTEX::Testis');
      const pitG = groups.find(g => g.code === 'GTEX::Pituitary');
      const medG = groups.find(g => g.code === 'GTEX::Kidney - Medulla');
      const corG = groups.find(g => g.code === 'GTEX::Kidney - Cortex');
      const testisId = testisG ? testisG.id : -1;
      const pitId = pitG ? pitG.id : -1;
      const medId = medG ? medG.id : -1;
      const corId = corG ? corG.id : -1;

      const byChr = new Map();
      const byFid = new Map();
      const rows = data.loci.map(loc => {
        let topTumG = -1, maxTum = 0, topPct1 = 0;
        for (let i = 0; i < tumIds.length; i++) {
          const gid = tumIds[i];
          const v = loc.med[gid] || 0;
          if (v > maxTum || topTumG === -1) { maxTum = v; topTumG = gid; topPct1 = loc.pct1[gid] || 0; }
        }
        let maxSom = 0;
        for (let i = 0; i < somIds.length; i++) { const v = loc.med[somIds[i]] || 0; if (v > maxSom) maxSom = v; }
        let maxNorm = 0;
        for (let i = 0; i < normIds.length; i++) { const v = loc.med[normIds[i]] || 0; if (v > maxNorm) maxNorm = v; }
        const testis = testisId >= 0 ? (loc.med[testisId] || 0) : 0;
        const pit = pitId >= 0 ? (loc.med[pitId] || 0) : 0;
        const medulla = medId >= 0 ? (loc.med[medId] || 0) : 0;
        const cortex = corId >= 0 ? (loc.med[corId] || 0) : 0;
        const { vocab } = CACHE;
        let tier = loc.tier || (loc.tier_i != null && vocab?.tier?.[loc.tier_i]) || 'LOW';
        if (loc.top_tum_grp != null && loc.top_tum_grp >= 0) {
          topTumG = loc.top_tum_grp;
          maxTum = loc.med[topTumG] || 0;
          topPct1 = loc.pct1[topTumG] || 0;
        }
        const entry = {
          isHml2: true, loc, f_id: loc.f_id, id: loc.id, chrom: loc.chrom, start: loc.start, end: loc.end,
          strand: loc.strand, bp: loc.bp, sub: loc.sub, struct: loc.struct, clade: 'HML-2',
          exonic: Boolean(loc.exonic), topTumG, maxTum, topPct1, maxSom, maxNorm, testis, pit, medulla, cortex, tier,
        };
        if (!byChr.has(loc.chrom)) byChr.set(loc.chrom, []);
        byChr.get(loc.chrom).push(entry);
        byFid.set(loc.f_id, entry);
        return entry;
      });
      CACHE.hml2Full = data;
      CACHE.hml2Rows = rows;
      CACHE.hml2ByChr = byChr;
      CACHE.hml2ByFid = byFid;
      return data;
    });
  }

  async function loadFeaturePart(part, onProgress) {
    if (CACHE.featureShards.has(part)) return CACHE.featureShards.get(part);
    const files = FEATURE_SHARD_FILES[part];
    if (!files) throw new Error(`Unknown feature shard: ${part}`);
    return dedupLoad(`feat_${part}`, async () => {
      const { vocab } = await loadGroupsAndVocab();
      const all = [];
      let done = 0;
      const parts = await Promise.all(files.map(async fn => {
        const arr = await fetchJsonMaybeGz(exprUrl(`data/expr/${fn}`));
        done++;
        if (onProgress) onProgress(done, files.length, fn);
        return arr;
      }));
      for (const arr of parts) {
        for (let i = 0; i < arr.length; i++) all.push(arr[i]);
      }
      const byChr = new Map();
      const chroms = vocab.chrom;
      for (let i = 0; i < all.length; i++) {
        const r = all[i];
        const c = chroms[r[3]];
        let list = byChr.get(c);
        if (!list) { list = []; byChr.set(c, list); }
        list.push(r);
      }
      CACHE.featureShards.set(part, all);
      CACHE.featureByChr.set(part, byChr);
      return all;
    });
  }

  async function loadGroupBin(gid) {
    if (CACHE.groupBins.has(gid)) {
      const hit = CACHE.groupBins.get(gid);
      CACHE.groupBins.delete(gid);
      CACHE.groupBins.set(gid, hit);
      return hit;
    }
    const pad = String(gid).padStart(3, '0');
    return dedupLoad(`gbin_${pad}`, async () => {
      const u8 = await fetchBytesMaybeGz(exprUrl(`data/expr/g/${pad}.bin.gz`));
      putGroupBinLru(gid, u8);
      return u8;
    });
  }

  async function loadExonLinks(onProgress) {
    if (CACHE.exonLinks) return CACHE.exonLinks;
    return dedupLoad('exon_links', async () => {
      await loadGroupsAndVocab();
      let done = 0;
      const [chunks, teMetaDoc] = await Promise.all([
        Promise.all(EXON_LINK_FILES.map(async fn => {
          const arr = await fetchJsonMaybeGz(exprUrl(`data/expr/${fn}`));
          done++;
          if (onProgress) onProgress(done, EXON_LINK_FILES.length + 1);
          return arr;
        })),
        fetchJsonMaybeGz(exprUrl('data/expr/exonized_te_meta.json.gz')).then(doc => {
          done++;
          if (onProgress) onProgress(done, EXON_LINK_FILES.length + 1);
          return doc;
        }),
      ]);
      const all = [];
      const byTe = new Map();
      for (const arr of chunks) {
        for (let i = 0; i < arr.length; i++) {
          const r = arr[i];
          all.push(r);
          let list = byTe.get(r[0]);
          if (!list) { list = []; byTe.set(r[0], list); }
          list.push(r);
        }
      }
      const metaMap = new Map();
      if (teMetaDoc && Array.isArray(teMetaDoc.rows)) {
        for (let i = 0; i < teMetaDoc.rows.length; i++) {
          const m = teMetaDoc.rows[i];
          metaMap.set(m[0], m);
        }
      }
      CACHE.exonLinks = all;
      CACHE.exonByTeFid = byTe;
      CACHE.exonTeMeta = metaMap;
      return all;
    });
  }

  async function loadSplicing(ds) {
    if (CACHE.splicing.has(ds)) return CACHE.splicing.get(ds);
    const fnMap = {
      retro: 'cancer_junctions_retro.json.gz',
      nonte: 'cancer_junctions_nonte_ge5.json.gz',
      cassette: 'cancer_cassette_exons_retro.json.gz',
    };
    return dedupLoad(`spl_${ds}`, async () => {
      const data = await fetchJsonMaybeGz(exprUrl(`data/expr/${fnMap[ds]}`));
      CACHE.splicing.set(ds, data);
      return data;
    });
  }

  async function loadKidney() {
    if (CACHE.kidney) return CACHE.kidney;
    return dedupLoad('kidney', async () => {
      const data = await fetchJsonMaybeGz(exprUrl('data/public_kidney_medulla_herv_tpm.json.gz'));
      const ci = Object.fromEntries(data.herv_cols.map((c, i) => [c, i]));
      data._ci = ci;
      const byId = new Map();
      const byChr = new Map();
      for (let i = 0; i < data.herv_rows.length; i++) {
        const r = data.herv_rows[i];
        byId.set(r[ci.id], r);
        const c = r[ci.chrom];
        let list = byChr.get(c);
        if (!list) { list = []; byChr.set(c, list); }
        list.push(r);
      }
      CACHE.kidney = data;
      CACHE.kidneyById = byId;
      CACHE.kidneyByChr = byChr;
      return data;
    });
  }

  async function loadTeVocab() {
    if (CACHE.teVocab) return CACHE.teVocab;
    return dedupLoad('te_vocab', async () => {
      CACHE.teVocab = await fetchJsonMaybeGz(exprUrl('data/shards/te_vocab.json'));
      return CACHE.teVocab;
    });
  }

  async function loadHervShard(chrom) {
    if (CACHE.hervShards.has(chrom)) return CACHE.hervShards.get(chrom);
    return dedupLoad(`sh_herv_${chrom}`, async () => {
      const rows = await fetchJsonMaybeGz(exprUrl(`data/shards/herv/${chrom}.herv.json.gz`));
      CACHE.hervShards.set(chrom, rows);
      return rows;
    });
  }

  async function loadTeShard(chrom) {
    if (CACHE.teShards.has(chrom)) return CACHE.teShards.get(chrom);
    return dedupLoad(`sh_te_${chrom}`, async () => {
      await loadTeVocab();
      const rows = await fetchJsonMaybeGz(exprUrl(`data/shards/te_json/${chrom}.te.json.gz`));
      CACHE.teShards.set(chrom, rows);
      return rows;
    });
  }

  async function loadRm424Hml2() {
    if (CACHE.rm424Hml2) return CACHE.rm424Hml2;
    return dedupLoad('rm424_hml2', async () => {
      CACHE.rm424Hml2 = await fetchJsonMaybeGz(exprUrl('data/rm424_all_hml2_1259.json.gz'));
      return CACHE.rm424Hml2;
    });
  }

  async function loadTxModelShard(chrom) {
    if (!chrom || !/^chr(\d{1,2}|X|Y)$/.test(chrom)) return null;
    if (CACHE.txShards.has(chrom) && CACHE.txVocab) return { vocab: CACHE.txVocab, data: CACHE.txShards.get(chrom) };
    return dedupLoad(`tx_mod_${chrom}`, async () => {
      const [vocab, data] = await Promise.all([
        CACHE.txVocab ? Promise.resolve(CACHE.txVocab) : fetchJsonMaybeGz(exprUrl('data/expr/tx_models/vocab.json')),
        fetchJsonMaybeGz(exprUrl(`data/expr/tx_models/${chrom}.tx.json.gz`)),
      ]);
      CACHE.txVocab = vocab;
      CACHE.txShards.set(chrom, data);
      return { vocab, data };
    });
  }

  async function loadRmArchShard(chrom) {
    if (!chrom || !/^chr(\d{1,2}|X|Y)$/.test(chrom)) return null;
    if (CACHE.rmArchShards.has(chrom) && CACHE.rmArchVocab) return { vocab: CACHE.rmArchVocab, data: CACHE.rmArchShards.get(chrom) };
    return dedupLoad(`rm_arch_${chrom}`, async () => {
      const [vocab, data] = await Promise.all([
        CACHE.rmArchVocab ? Promise.resolve(CACHE.rmArchVocab) : fetchJsonMaybeGz(exprUrl('data/expr/rm_arch/vocab.json')),
        fetchJsonMaybeGz(exprUrl(`data/expr/rm_arch/${chrom}.rm.json.gz`)),
      ]);
      CACHE.rmArchVocab = vocab;
      CACHE.rmArchShards.set(chrom, data);
      return { vocab, data };
    });
  }

  async function loadNonref473() {
    if (CACHE.nonref473) return CACHE.nonref473;
    return dedupLoad('nonref_473', async () => {
      CACHE.nonref473 = await fetchJsonMaybeGz(exprUrl('data/nonref_herv_473.json.gz'));
      return CACHE.nonref473;
    });
  }

  async function loadNonhervRepeats() {
    if (CACHE.nonhervRep) return CACHE.nonhervRep;
    return dedupLoad('nonherv_rep', async () => {
      CACHE.nonhervRep = await fetchJsonMaybeGz(exprUrl('data/nonherv_te_repeats.json.gz'));
      return CACHE.nonhervRep;
    });
  }

  // --- Drawer helper ---
  function openExprDrawer(title, sub, html, restoreFn = null, navOpts = null) {
    const entry = { mode: 'expr', title, sub, html, restore: restoreFn };
    if (typeof window.panRegisterExprSheet === 'function') {
      window.panRegisterExprSheet(entry, navOpts);
    } else {
      try {
        const sheet = document.getElementById('sheet');
        if (sheet && sheet.classList.contains('open') && !navOpts?.fromBack && typeof sheetHistory !== 'undefined' && typeof currentSheetEntry !== 'undefined' && currentSheetEntry) {
          sheetHistory.push(currentSheetEntry);
          if (sheetHistory.length > 25) sheetHistory.shift();
        }
        if (typeof currentSheetUid !== 'undefined') currentSheetUid = '';
        if (typeof currentSheetEntry !== 'undefined') currentSheetEntry = entry;
        if (typeof setPanSheetRecordActionsVisible === 'function') setPanSheetRecordActionsVisible(false, false);
      } catch (_) { /* app.js let/const isolation fallback */ }
    }
    openSheet(title, sub, html);
  }

  function partForTopClassIdx(clsIdx) {
    const name = CACHE.vocab?.top_class?.[clsIdx] || '';
    if (name === 'GENE') return 'genes';
    if (name === 'LTR') return 'ltr';
    if (name === 'LINE') return 'line';
    if (name === 'SINE') return 'sine';
    if (name === 'Retroposon' || name === 'PLE') return 'sva_ple';
    return null;
  }

  async function openExonTeDrawer(fId) {
    if (CACHE.hml2ByFid?.has(fId)) {
      openHml2ExprDrawer(CACHE.hml2ByFid.get(fId));
      return;
    }
    const meta = CACHE.exonTeMeta?.get(fId);
    if (!meta) return;
    const part = partForTopClassIdx(meta[2]);
    if (!part) return;
    const teId = meta[1];
    let showedPlaceholder = false;
    if (!CACHE.featureShards.has(part)) {
      showedPlaceholder = true;
      openExprDrawer(teId, `Loading ${part.toUpperCase()} expression shard...`, `<div class="sheet-sec"><p class="note-line">Loading ${esc(part.toUpperCase())} feature shard to inspect <strong>${esc(teId)}</strong> (f_id ${fId})...</p></div>`);
      try { await loadFeaturePart(part); }
      catch (err) { openExprDrawer(teId, 'Load error', `<div class="sheet-sec"><p class="note-line" style="color:var(--danger);">${esc(err.message)}</p></div>`, null, { fromBack: true }); return; }
    }
    const rows = CACHE.featureShards.get(part) || [];
    const hit = rows.find(r => r[0] === fId);
    if (hit) openIndexedFeatureDrawer(hit, showedPlaceholder ? { fromBack: true } : null);
    else openExprDrawer(teId, 'Not found', `<div class="sheet-sec"><p class="note-line">Feature f_id ${fId} (${esc(teId)}) was not found in shard ${esc(part)}.</p></div>`);
  }

  function render111ProfileHtml(opts) {
    const { gm, medArr, pctArr, p90Arr, expandAll, scale, sort, prefix } = opts;
    const isLog = scale === 'log';
    const isVal = sort === 'val';
    const groups = gm.groups;
    const buildGroupItems = (srcFilter, limit) => {
      let arr = groups.filter(srcFilter).map(g => {
        const v = medArr[g.id];
        const p = pctArr ? pctArr[g.id] : null;
        const p90 = p90Arr ? p90Arr[g.id] : null;
        const isLaml = g.code === 'TCGA_TUM::LAML';
        const is75 = g.qc_flag === 'higher_depth_75bp_library';
        const badge = isLaml ? 'QC 2.83×' : (is75 ? '75bp' : '');
        const badgeTip = isLaml
          ? '2.83x non-exonic retroelement-to-gene coverage ratio (no bone-marrow normal in GTEx v8); excluded from default cancer-specificity tiers'
          : (is75 ? '75 bp RNA-seq reads (vs. ~48-50 bp in most other TCGA cohorts; slightly higher repeat mappability; coverage-TPM normalizes read length)' : '');
        const label = g.source === 'tcga_tumor' ? `${g.project}`
          : (g.source === 'tcga_normal' ? `${g.project} norm` : g.label);
        const col = g.source === 'tcga_tumor' ? (isLaml ? '#9a3412' : '#0b57a4')
          : (g.source === 'tcga_normal' ? '#2c6e49'
            : (g.category === 'germ' || g.category === 'pituitary' ? '#7c3aed' : '#475569'));
        const rightParts = [`${fmtTpm(v)}`];
        if (p != null) rightParts.push(`${Number(p).toFixed(0)}%>1`);
        const qcTxt = is75
          ? '75 bp RNA-seq reads (vs. ~48-50 bp in most TCGA cohorts)'
          : (isLaml ? '2.83x non-exonic retro/gene ratio; excl. default tiers' : (g.qc_flag || ''));
        return {
          id: g.id, label, val: v == null ? 0 : Number(v), badge, badgeTip, col, color: col,
          highlight: false,
          right: rightParts.join(' · '),
          tip: `${g.code} (n=${g.n_ok}): median ${fmtTpm(v)} TPM${p != null ? `, ${Number(p).toFixed(1)}% >1 TPM` : ''}${p90 != null ? `, p90 ${fmtTpm(p90)} TPM` : ''}${qcTxt ? ` · ${qcTxt}` : ''}`,
        };
      });
      arr = arr.filter(x => medArr[x.id] != null && !Number.isNaN(medArr[x.id]));
      if (isVal) arr.sort((a, b) => (b.val - a.val) || a.label.localeCompare(b.label));
      else arr.sort((a, b) => a.label.localeCompare(b.label));
      const maxV = Math.max(...arr.map(x => x.val), 0.1);
      return { total: arr.length, shown: limit ? arr.slice(0, limit) : arr, maxV };
    };
    const tum = buildGroupItems(g => g.source === 'tcga_tumor', expandAll ? 0 : (opts.tumLimit || 12));
    const norm = buildGroupItems(g => g.source === 'tcga_normal', expandAll ? 0 : (opts.normLimit || 6));
    const gtex = buildGroupItems(g => g.source === 'gtex', expandAll ? 0 : (opts.gtexLimit || 10));
    const globalMax = Math.max(tum.maxV, norm.maxV, gtex.maxV, 0.25);

    const ctrl = `<div class="ex-ctrl-row">
      <span class="note-line">Metric: STAR coverage TPM (recount3, median TPM &middot; % samples &gt;1 TPM)</span>
      <span style="display:inline-flex;gap:4px;flex-wrap:wrap;">
        <button type="button" class="fst-btn ${isVal ? 'is-active' : ''}" data-ex-act="${prefix}:sort:val">Highest</button>
        <button type="button" class="fst-btn ${!isVal ? 'is-active' : ''}" data-ex-act="${prefix}:sort:alpha">A–Z</button>
        <button type="button" class="fst-btn ${isLog ? 'is-active' : ''}" data-ex-act="${prefix}:scale:log">Log₂</button>
        <button type="button" class="fst-btn ${!isLog ? 'is-active' : ''}" data-ex-act="${prefix}:scale:lin">Linear</button>
        <button type="button" class="fst-btn ${expandAll ? 'is-active' : ''}" data-ex-act="${prefix}:expand:${expandAll ? '0' : '1'}">${expandAll ? 'Compact' : `Show all ${tum.total + norm.total + gtex.total}`}</button>
      </span>
    </div>`;

    return `${ctrl}
      <div class="ex-prof-grid">
        ${tum.total ? `<div><h5>TCGA Tumors (${tum.shown.length}/${tum.total})</h5>${renderBarList(tum.shown, globalMax, { log: isLog })}</div>` : ''}
        ${norm.total ? `<div><h5>TCGA Matched Normals (${norm.shown.length}/${norm.total})</h5>${renderBarList(norm.shown, globalMax, { log: isLog })}</div>` : ''}
        ${gtex.total ? `<div><h5>GTEx v8 Tissues (${gtex.shown.length}/${gtex.total})</h5>${renderBarList(gtex.shown, globalMax, { log: isLog })}</div>` : ''}
      </div>
      <p class="note-line" style="font-size:11px;margin-top:5px;">STAR coverage TPM (not EM). <code>LAML</code> excluded from default tiers; <code>ESCA</code>/<code>OV</code>/<code>STAD</code> use 75-bp reads (vs. ~48&ndash;50 bp in most other TCGA cohorts).</p>`;
  }

  function renderCatSchematicForExpr(catRec) {
    if (!catRec || typeof DB === 'undefined') return '';
    try {
      const x = catRec.raw || {};
      let html = '';
      if (catRec.kind === 'hml2') {
        const orfs = DB.orfsByLocus?.[x.id] || [];
        const hasAnyRoute = Boolean(x.routes || x.routes_all_prv || x.routes_s8 || x.frag_routes || x.routes_non_s5);
        const isProv = Boolean(hasAnyRoute || x.et === 'provirus' || x.et === 'HML2_PROVIRUS' || x.et === 'tandem_array' || x.et === 'array_bucket' || (x.et === 'empty_site' && (x.ins_bp >= 1500 || (Array.isArray(x.cov) && x.cov.length) || x.prv > 0)));
        if (isProv) {
          const hasKconRoutes = Boolean(x.routes || x.routes_all_prv || x.routes_s8 || x.frag_routes);
          const cpHml2 = (!hasKconRoutes && !(Array.isArray(x.cov) && x.cov.length) && typeof window.getConsProfile === 'function') ? window.getConsProfile(catRec) : null;
          if (cpHml2 && typeof window.renderTeConsensusSchematicSvg === 'function') {
            html = window.renderTeConsensusSchematicSvg(catRec, cpHml2, orfs, null, { allowZoom: false });
          } else if (typeof window.renderHml2SchematicSvg === 'function') {
            html = window.renderHml2SchematicSvg(x, x.pt || '', orfs);
          }
        } else if (typeof window.renderHml2NonProvSchematicSvg === 'function') {
          html = window.renderHml2NonProvSchematicSvg(catRec);
        }
      } else if (catRec.kind === 'tandem_herv' && typeof window.renderTandemSchematicSvg === 'function') {
        html = window.renderTandemSchematicSvg(catRec);
      } else if (catRec.kind === 'locus') {
        const orfs = DB.orfsByLocus?.[x.id] || [];
        const l1 = catRec.l1 || DB.l1ByLocus?.[x.id] || null;
        if (typeof window.renderTeConsensusSchematicSvg === 'function' && typeof window.getConsProfile === 'function') {
          const cp = window.getConsProfile(catRec);
          if (cp) html = window.renderTeConsensusSchematicSvg(catRec, cp, orfs, l1, { allowZoom: false });
        }
        if (!html && typeof window.renderCladeArchitectureAndRoutes === 'function') {
          html = window.renderCladeArchitectureAndRoutes(catRec, orfs, l1);
        }
      } else if ((catRec.kind === 'mei' || catRec.kind === 'sololtr') && typeof window.renderMeiOrSoloSchematicSvg === 'function') {
        html = window.renderMeiOrSoloSchematicSvg(catRec);
      }
      if (!html) return '';
      // Remove inline LTR-zoom buttons inside expression drawers (use "Open in Catalog" for full interactive zoom)
      return html.replace(/<div class="link-bar"[^>]*>[\s\S]*?zoomLtrTfbs[\s\S]*?<\/div>\s*<div id="ltr-zoom-host"[^>]*><\/div>/g, '')
        .replace(/onclick="zoomLtrTfbs\([^"]*\)"/g, '');
    } catch (_e) {
      return '';
    }
  }

  let _exCatSlotSeq = 0;
  function hydrateExprCatalogSlot(tok, chrom, start, end, locusId, ensg, strand) {
    const needCat = typeof DB === 'undefined' || !Array.isArray(DB.unified) || !DB.unified.length
      || (typeof window.isPanCatalogFull === 'function' && !window.isPanCatalogFull());
    const needDet = typeof window.isPanDetailReady === 'function' && !window.isPanDetailReady();
    if (!needCat && !needDet) return;
    const waitP = needCat && window.panCatalogReady
      ? window.panCatalogReady.then(() => (typeof window.panDetailReady === 'function' ? window.panDetailReady() : null))
      : (typeof window.panDetailReady === 'function' ? window.panDetailReady() : null);
    if (!waitP) return;
    waitP.then(() => {
      const btnEl = document.querySelector(`[data-ex-cb="${tok}"]`);
      const schEl = document.querySelector(`[data-ex-cs="${tok}"]`);
      if (!btnEl && !schEl) return;
      const m = findCatalogMatch(chrom, start, end, locusId, ensg, 'GRCh38', strand);
      const rec = (m && (m.kind === 'exact_id' || m.kind === 'same_locus')) ? m.rec : null;
      if (btnEl) btnEl.innerHTML = renderCatalogLinkBtn(m);
      if (schEl) {
        const sHtml = rec ? renderCatSchematicForExpr(rec) : '';
        schEl.innerHTML = sHtml;
        const rmEl = document.querySelector(`[data-ex-rm="${tok}"]`);
        if (rmEl && sHtml) rmEl.style.display = 'none';
      }
    }).catch(() => {});
  }

  // --- RepeatMasker 4.2.4 Element Architecture & GENCODE v50 Transcript/CDS Schematics ---
  function decodeTxEntry(enstKey, raw, btVocab) {
    if (!raw || !Array.isArray(raw)) return null;
    const [tname, btI, fl, gid, s0, csRel, ceRel, aaLen, exArr] = raw;
    const exons = [];
    let prev = s0;
    for (let i = 0; i < exArr.length; i += 2) {
      const a0 = prev + exArr[i];
      const b0 = a0 + exArr[i + 1];
      exons.push([a0 + 1, b0]); // 1-based inclusive
      prev = b0;
    }
    const dot = String(enstKey).indexOf('.');
    const num = dot >= 0 ? String(enstKey).slice(0, dot) : String(enstKey);
    const ver = dot >= 0 ? String(enstKey).slice(dot) : '';
    const fullId = /^\d+$/.test(num) ? `ENST${num.padStart(11, '0')}${ver}` : String(enstKey);
    return {
      key: String(enstKey), id: fullId, name: tname,
      biotype: (btVocab && btVocab[btI]) || 'unknown',
      isMane: Boolean(fl & 1), isCanon: Boolean(fl & 2),
      cdsStartNf: Boolean(fl & 4), cdsEndNf: Boolean(fl & 8),
      strand: (fl & 16) ? '+' : '-',
      gid, exons,
      cdsStart: csRel >= 0 ? (s0 + csRel + 1) : -1,
      cdsEnd: ceRel >= 0 ? (s0 + ceRel) : -1,
      aaLen: aaLen || 0,
    };
  }

  function mergeIntervals(blocks) {
    if (!blocks || blocks.length <= 1) return blocks || [];
    const sorted = blocks.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    const merged = [[sorted[0][0], sorted[0][1]]];
    for (let i = 1; i < sorted.length; i++) {
      const prev = merged[merged.length - 1];
      const cur = sorted[i];
      if (cur[0] <= prev[1] + 1) {
        if (cur[1] > prev[1]) prev[1] = cur[1];
      } else {
        merged.push([cur[0], cur[1]]);
      }
    }
    return merged;
  }

  function ivOverlapBp(blocks, s1, e1) {
    if (e1 < s1 || !blocks || !blocks.length) return 0;
    const ivs = blocks.length > 1 ? mergeIntervals(blocks) : blocks;
    let tot = 0;
    for (let i = 0; i < ivs.length; i++) {
      const b = ivs[i];
      if (b[1] >= s1 && b[0] <= e1) tot += Math.min(b[1], e1) - Math.max(b[0], s1) + 1;
    }
    return tot;
  }

  function labelLtrSide(seg, intMin, intMax, teStrand) {
    if (seg.role === 1) return 'Internal';
    if (seg.role === 2) return seg.rep || 'TE';
    if (seg.role === 3) return 'Nested';
    if (seg.role === 4) return 'Flank';
    if (intMin != null && intMax != null) {
      const mid = (seg.s + seg.e) / 2;
      if (mid < intMin) return teStrand === '-' ? "3' LTR" : "5' LTR";
      if (mid > intMax) return teStrand === '-' ? "5' LTR" : "3' LTR";
    }
    return 'LTR';
  }

  function computeTxTeImpact(tx, selfSegs, teStrand, intMin, intMax) {
    const isMinus = tx.strand === '-';
    const nEx = tx.exons.length;
    const hasCds = tx.cdsStart > 0 && tx.cdsEnd >= tx.cdsStart;
    // Traverse in 5' -> 3' transcriptional order to accumulate CDS bp before each exon
    let cdsBefore = 0;
    const hits = [];
    const selfBlocks = mergeIntervals(selfSegs.map(sg => [sg.s, sg.e]));
    for (let k = 0; k < nEx; k++) {
      const ei = isMinus ? (nEx - 1 - k) : k;
      const [es, ee] = tx.exons[ei];
      const exBp = ee - es + 1;
      const exCdsS = hasCds ? Math.max(es, tx.cdsStart) : 0;
      const exCdsE = hasCds ? Math.min(ee, tx.cdsEnd) : -1;
      const exCdsBp = exCdsE >= exCdsS ? (exCdsE - exCdsS + 1) : 0;
      const teBp = ivOverlapBp(selfBlocks, es, ee);
      if (teBp > 0) {
        let teCdsBp = 0, teUtr5Bp = 0, teUtr3Bp = 0, teNonCdsBp = 0;
        let firstCdsOff = null, lastCdsOff = null;
        if (hasCds) {
          teCdsBp = exCdsBp > 0 ? ivOverlapBp(selfBlocks, exCdsS, exCdsE) : 0;
          const leftS = es, leftE = Math.min(ee, tx.cdsStart - 1);
          const rightS = Math.max(es, tx.cdsEnd + 1), rightE = ee;
          const leftBp = leftE >= leftS ? ivOverlapBp(selfBlocks, leftS, leftE) : 0;
          const rightBp = rightE >= rightS ? ivOverlapBp(selfBlocks, rightS, rightE) : 0;
          if (isMinus) { teUtr3Bp = leftBp; teUtr5Bp = rightBp; }
          else { teUtr5Bp = leftBp; teUtr3Bp = rightBp; }
          if (teCdsBp > 0) {
            for (let i = 0; i < selfBlocks.length; i++) {
              const a = Math.max(selfBlocks[i][0], exCdsS);
              const b = Math.min(selfBlocks[i][1], exCdsE);
              if (b >= a) {
                const offA = isMinus ? (cdsBefore + (exCdsE - b)) : (cdsBefore + (a - exCdsS));
                const offB = isMinus ? (cdsBefore + (exCdsE - a)) : (cdsBefore + (b - exCdsS));
                if (firstCdsOff === null || offA < firstCdsOff) firstCdsOff = offA;
                if (lastCdsOff === null || offB > lastCdsOff) lastCdsOff = offB;
              }
            }
          }
        } else {
          teNonCdsBp = teBp;
        }
        const atgPos = hasCds && !tx.cdsStartNf ? (isMinus ? tx.cdsEnd : tx.cdsStart) : -1;
        const stopPos = hasCds && !tx.cdsEndNf ? (isMinus ? tx.cdsStart : tx.cdsEnd) : -1;
        const hasAtgInTe = atgPos > 0 && atgPos >= es && atgPos <= ee && ivOverlapBp(selfBlocks, atgPos, atgPos) > 0;
        const hasStopInTe = stopPos > 0 && stopPos >= es && stopPos <= ee && ivOverlapBp(selfBlocks, stopPos, stopPos) > 0;
        const partSet = new Set();
        for (let i = 0; i < selfSegs.length; i++) {
          const sg = selfSegs[i];
          if (sg.e >= es && sg.s <= ee) partSet.add(labelLtrSide(sg, intMin, intMax, teStrand));
        }
        const rawAaStart = firstCdsOff !== null ? Math.floor(firstCdsOff / 3) + 1 : 0;
        const rawAaEnd = lastCdsOff !== null ? Math.ceil((lastCdsOff + 1) / 3) : 0;
        const stopOnlyInTe = Boolean(tx.aaLen > 0 && rawAaStart > tx.aaLen && hasStopInTe);
        const aaEnd = rawAaEnd > 0 ? (tx.aaLen > 0 ? Math.min(rawAaEnd, tx.aaLen) : rawAaEnd) : 0;
        const aaStart = rawAaStart > 0 ? Math.min(rawAaStart, aaEnd || rawAaStart) : 0;
        const tssPos = isMinus ? ee : es;
        const isTss = k === 0 && ivOverlapBp(selfBlocks, tssPos, tssPos) > 0;
        const nextEi = isMinus ? ei - 1 : ei + 1;
        const prevEi = isMinus ? ei + 1 : ei - 1;
        const nextEx = (nextEi >= 0 && nextEi < nEx) ? tx.exons[nextEi] : null;
        const prevEx = (prevEi >= 0 && prevEi < nEx) ? tx.exons[prevEi] : null;
        hits.push({
          exonIdx: ei, exonNum: k + 1, totalExons: nEx, es, ee, exBp, teBp,
          teCdsBp, teUtr5Bp, teUtr3Bp, teNonCdsBp,
          aaStart, aaEnd, stopOnlyInTe, hasAtgInTe, hasStopInTe, isTss,
          parts: [...partSet], nextEx, prevEx,
        });
      }
      cdsBefore += exCdsBp;
    }
    const totTeCds = hits.reduce((a, h) => a + h.teCdsBp, 0);
    const totTeBp = hits.reduce((a, h) => a + h.teBp, 0);
    return { tx, hits, totTeCds, totTeBp };
  }

  function niceBpDist(bp) {
    const a = Math.abs(bp);
    if (a >= 1e6) return `${(a / 1e6).toFixed(2)} Mb`;
    if (a >= 1e3) return `${(a / 1e3).toFixed(a >= 10000 ? 0 : 1)} kb`;
    return `${a} bp`;
  }

  function renderInstantFeatureBarSvg(feat) {
    const span = Math.max(1, feat.end - feat.start + 1);
    const gap = Math.max(0, span - (feat.bp || span));
    const stLbl = formatStructLabel(feat.struct, feat.fam, feat.clade);
    const isLtr = feat.cls === 'LTR';
    const col = isLtr ? (feat.struct === 'solo_ltr' || feat.struct === 'ltr_fragment' ? '#0b57a4' : '#0f766e') : '#1e3a5f';
    return `<div class="svg-flat"><svg viewBox="0 0 640 58" width="100%" style="display:block;">
      <text x="16" y="13" font-size="9.5" font-weight="600" fill="#1e293b">${esc(feat.sub || feat.id)} (${esc(feat.clade || feat.cls)}) · ${esc(stLbl)} · ${esc(feat.chrom)}:${feat.start.toLocaleString()}–${feat.end.toLocaleString()} (${esc(feat.strand)})</text>
      <text x="624" y="13" text-anchor="end" font-size="8.5" fill="#64748b">${(feat.bp || span).toLocaleString()} bp element${gap > 20 ? ` · ${gap.toLocaleString()} bp internal gap/nested` : ''}</text>
      <line x1="16" y1="31" x2="624" y2="31" stroke="#cbd5e1" stroke-width="1.5"/>
      <rect x="48" y="21" width="544" height="20" rx="2" fill="${col}" opacity="0.9"/>
      <text x="320" y="34" text-anchor="middle" font-size="8.8" font-weight="600" fill="#ffffff">${esc(feat.sub || feat.cls)} (${esc(feat.strand)}) · ${fmtBp(feat.bp || span)}</text>
      <text x="48" y="52" font-size="7.5" font-family="Menlo,Consolas,monospace" fill="#64748b">${feat.start.toLocaleString()}</text>
      <text x="592" y="52" text-anchor="end" font-size="7.5" font-family="Menlo,Consolas,monospace" fill="#64748b">${feat.end.toLocaleString()}</text>
    </svg></div>`;
  }

  function renderRmArchAndExonSvg(feat, segs, txImpacts, selfSegs, intMin, intMax) {
    const L = 16, R = 624, W = R - L;
    const span = Math.max(1, feat.end - feat.start + 1);
    const pad = Math.max(200, Math.min(450, Math.round(span * 0.16)));
    let w0 = Math.max(1, feat.start - pad);
    let w1 = feat.end + pad;
    const xOf = pos => L + ((Math.max(w0, Math.min(w1, pos)) - w0) / Math.max(1, w1 - w0)) * W;
    const gap = Math.max(0, span - (feat.bp || span));
    const stLbl = formatStructLabel(feat.struct, feat.fam, feat.clade);
    const isMalr = feat.fam === 'LTR/ERVL-MaLR' || feat.clade === 'ERVL-MaLR';

    const rolesSeen = new Set();
    const parts = [];
    // Header
    parts.push(`<text x="${L}" y="13" font-size="9.5" font-weight="700" fill="#0f172a">${esc(feat.sub || feat.id)} (${esc(feat.clade || feat.cls)}${isMalr ? ', non-autonomous' : ''}) · ${esc(stLbl)}</text>`);
    parts.push(`<text x="${R}" y="13" text-anchor="end" font-size="8.3" fill="#475569">${esc(feat.chrom)}:${feat.start.toLocaleString()}–${feat.end.toLocaleString()} (${esc(feat.strand)}) · ${(feat.bp || span).toLocaleString()} bp${gap > 20 ? ` (+${gap.toLocaleString()} bp nested/gap)` : ''}</text>`);

    // Exonized vertical tint behind TE track
    const exSpans = [];
    const dispImpacts = (txImpacts || []).filter(ti => ti.hits.length).slice(0, 6);
    dispImpacts.forEach(ti => ti.hits.forEach(h => exSpans.push([Math.max(w0, h.es), Math.min(w1, h.ee), h.teCdsBp > 0])));
    const exTrackTop = 62;
    const exRowH = 17;
    const exTrackBottom = dispImpacts.length ? (exTrackTop + dispImpacts.length * exRowH + 6) : 58;
    if (exSpans.length) {
      let minEx = Infinity, maxEx = -Infinity, anyCds = false;
      exSpans.forEach(([a, b, c]) => { if (a < minEx) minEx = a; if (b > maxEx) maxEx = b; if (c) anyCds = true; });
      const bx1 = xOf(minEx), bx2 = Math.max(bx1 + 3, xOf(maxEx));
      parts.push(`<rect x="${bx1.toFixed(1)}" y="24" width="${(bx2 - bx1).toFixed(1)}" height="${(exTrackBottom - 24).toFixed(1)}" fill="${anyCds ? '#fee2e2' : '#fef3c7'}" opacity="0.65"/>`);
    }

    // Baseline & TE span bracket
    const teY = 38;
    parts.push(`<line x1="${L}" y1="${teY}" x2="${R}" y2="${teY}" stroke="#cbd5e1" stroke-width="1.2"/>`);
    const tsX = xOf(feat.start), teX = xOf(feat.end);
    parts.push(`<line x1="${tsX.toFixed(1)}" y1="${teY}" x2="${teX.toFixed(1)}" y2="${teY}" stroke="#334155" stroke-width="2.2" stroke-dasharray="3,2"/>`);

    // Render RM segments: flanks first, then self, then nested on top
    const ordered = [...segs].sort((a, b) => (a.role === 4 ? 0 : a.role <= 2 ? 1 : 2) - (b.role === 4 ? 0 : b.role <= 2 ? 1 : 2) || a.s - b.s);
    const nestedTopPlaced = [];
    ordered.forEach(sg => {
      if (sg.e < w0 || sg.s > w1) return;
      rolesSeen.add(sg.role);
      const x1 = xOf(sg.s), x2 = xOf(sg.e), bw = Math.max(2, x2 - x1);
      const sideLbl = labelLtrSide(sg, intMin, intMax, feat.strand);
      const consTxt = sg.clen > 0 ? ` · cons ${sg.cs.toLocaleString()}–${sg.ce.toLocaleString()}/${sg.clen.toLocaleString()} bp (${Math.round((Math.abs(sg.ce - sg.cs) + 1) / sg.clen * 100)}%)` : '';
      const tip = `${sg.rep} (${sideLbl}, ${sg.st})||${sg.fam} · ${feat.chrom}:${sg.s.toLocaleString()}–${sg.e.toLocaleString()} (${sg.len.toLocaleString()} bp)${consTxt} · div ${sg.div.toFixed(1)}%`;
      let fill = '#1e3a5f', stroke = 'none', sd = '', y = 28, h = 20, txtCol = '#ffffff', lbl = sg.rep;
      if (sg.role === 0) { fill = '#0b57a4'; lbl = sideLbl; }
      else if (sg.role === 1) { fill = '#0f766e'; lbl = bw > 140 ? `${sg.rep} internal · ${sg.len.toLocaleString()} bp` : (bw > 70 ? 'Internal' : 'Int'); }
      else if (sg.role === 2) { fill = '#1e3a5f'; lbl = bw > 130 ? `${sg.rep} (${sg.st}) · ${sg.len.toLocaleString()} bp` : sg.rep; }
      else if (sg.role === 3) { fill = '#f59e0b'; stroke = '#78350f'; sd = ' stroke-dasharray="2.5,1.5" stroke-width="1"'; y = 26; h = 24; txtCol = '#0f172a'; lbl = bw >= 42 ? `${sg.rep} (${sg.st})` : sg.rep; }
      else { fill = '#e2e8f0'; stroke = '#94a3b8'; sd = ' stroke-width="0.7"'; y = 31; h = 14; txtCol = '#475569'; lbl = sg.rep; }
      parts.push(`<g data-tip="${esc(tip)}"><title>${esc(tip.replace(/\|\|/g, ' · '))}</title><rect x="${x1.toFixed(1)}" y="${y}" width="${bw.toFixed(1)}" height="${h}" rx="1.5" fill="${fill}" stroke="${stroke}"${sd}/>`);
      if (bw >= 24) {
        const fs = sg.role === 4 ? 6.8 : (bw >= 44 ? 7.8 : 6.7);
        const maxCh = Math.max(3, Math.floor((bw - 4) / (fs * 0.56)));
        parts.push(`<text x="${(x1 + bw / 2).toFixed(1)}" y="${(y + h / 2 + fs * 0.35).toFixed(1)}" text-anchor="middle" font-size="${fs}" font-weight="${sg.role <= 3 ? '600' : '400'}" fill="${txtCol}">${esc(trimText(lbl, maxCh))}</text>`);
      } else if (sg.role === 3) {
        const shortRep = trimText(sg.rep, 14);
        const estW = shortRep.length * 4.0 + 4;
        const cx = x1 + bw / 2;
        let tx = Math.max(L + estW / 2, Math.min(R - estW / 2, cx));
        const hitsPlaced = xMid => nestedTopPlaced.some(([a, b]) => (xMid - estW / 2) < b + 4 && (xMid + estW / 2) > a - 4);
        if (hitsPlaced(tx)) {
          const rightBound = nestedTopPlaced.reduce((m, [, b]) => Math.max(m, b), L);
          const shifted = rightBound + 4 + estW / 2;
          if (shifted + estW / 2 <= R && Math.abs(shifted - cx) <= 24 && !hitsPlaced(shifted)) tx = shifted;
          else tx = null;
        }
        if (tx != null) {
          nestedTopPlaced.push([tx - estW / 2, tx + estW / 2]);
          if (Math.abs(tx - cx) > 6) {
            parts.push(`<line x1="${cx.toFixed(1)}" y1="26" x2="${tx.toFixed(1)}" y2="23.5" stroke="#b45309" stroke-width="0.6" opacity="0.7"/>`);
          }
          parts.push(`<text x="${tx.toFixed(1)}" y="22.8" text-anchor="middle" font-size="6.4" font-weight="600" fill="#92400e">${esc(shortRep)}</text>`);
        }
      }
      parts.push('</g>');
    });

    // Coordinate ticks along the axis
    let yCur = 58;
    const nTicks = 4;
    for (let i = 0; i <= nTicks; i++) {
      const pos = Math.round(w0 + ((w1 - w0) * i) / nTicks);
      const tx = xOf(pos);
      const anch = i === 0 ? 'start' : (i === nTicks ? 'end' : 'middle');
      parts.push(`<text x="${tx.toFixed(1)}" y="57" text-anchor="${anch}" font-size="7" font-family="Menlo,Consolas,monospace" fill="#64748b">${pos.toLocaleString()}</text>`);
    }

    // Track 2: Aligned overlapping exons/CDS on same coordinate scale
    if (dispImpacts.length) {
      yCur = 72;
      parts.push(`<text x="${L}" y="${yCur}" font-size="7.8" font-weight="700" fill="#334155">Overlapping GENCODE v50 exon(s) &amp; CDS (aligned to TE above)</text>`);
      yCur += 6;
      dispImpacts.forEach(ti => {
        const tx = ti.tx;
        const cy = yCur + 7;
        parts.push(`<line x1="${L}" y1="${cy}" x2="${R}" y2="${cy}" stroke="#f1f5f9" stroke-width="1"/>`);
        let labelX = R;
        ti.hits.forEach(h => {
          const x1 = xOf(h.es), x2 = xOf(h.ee), bw = Math.max(3, x2 - x1);
          if (x1 < labelX) labelX = x1;
          const isC = tx.cdsStart > 0 && tx.cdsEnd >= tx.cdsStart;
          const tip = `${tx.name} (${tx.biotype}) · Exon ${h.exonNum}/${h.totalExons}||${feat.chrom}:${h.es.toLocaleString()}–${h.ee.toLocaleString()} (${h.exBp} bp) · TE ${h.teBp} bp${h.teCdsBp ? ` (CDS ${h.teCdsBp} bp, aa ${h.aaStart}–${h.aaEnd})` : ''}${h.teUtr5Bp ? ` · 5' UTR ${h.teUtr5Bp} bp` : ''}${h.teUtr3Bp ? ` · 3' UTR ${h.teUtr3Bp} bp` : ''}`;
          parts.push(`<g data-tip="${esc(tip)}"><title>${esc(tip.replace(/\|\|/g, ' · '))}</title>`);
          parts.push(`<rect x="${x1.toFixed(1)}" y="${cy - 3}" width="${bw.toFixed(1)}" height="6" rx="1" fill="${isC ? '#d97706' : '#64748b'}"/>`);
          if (isC) {
            const cs = Math.max(h.es, tx.cdsStart), ce = Math.min(h.ee, tx.cdsEnd);
            if (ce >= cs) {
              const cx1 = xOf(cs), cx2 = xOf(ce), cw = Math.max(2.5, cx2 - cx1);
              parts.push(`<rect x="${cx1.toFixed(1)}" y="${cy - 5.5}" width="${cw.toFixed(1)}" height="11" rx="1" fill="#b91c1c"/>`);
            }
          }
          // Splice indicator leaving TE
          if (h.nextEx && h.nextEx[0] > w1) {
            parts.push(`<line x1="${x2.toFixed(1)}" y1="${cy}" x2="${Math.min(R, x2 + 26).toFixed(1)}" y2="${cy}" stroke="#94a3b8" stroke-width="1" stroke-dasharray="2,2"/>`);
          } else if (h.nextEx && h.nextEx[1] < w0) {
            parts.push(`<line x1="${x1.toFixed(1)}" y1="${cy}" x2="${Math.max(L, x1 - 26).toFixed(1)}" y2="${cy}" stroke="#94a3b8" stroke-width="1" stroke-dasharray="2,2"/>`);
          }
          parts.push('</g>');
        });
        const tag = ti.totTeCds > 0 ? `${tx.name} (CDS ${ti.totTeCds} bp)` : `${tx.name} (${tx.biotype === 'protein_coding' ? 'UTR' : formatGeneType(tx.biotype)})`;
        const maxRightX = Math.max(...ti.hits.map(h => xOf(h.ee)));
        const rightSpace = R - maxRightX;
        const leftSpace = labelX - L;
        const estW = tag.length * 4.3 + 12;
        const hasRightSplice = ti.hits.some(h => h.nextEx && h.nextEx[0] > w1);
        let lx, anch, fillC = ti.totTeCds > 0 ? '#991b1b' : '#475569', halo = '';
        if (rightSpace >= estW + (hasRightSplice ? 26 : 6)) {
          lx = maxRightX + (hasRightSplice ? 28 : 6); anch = 'start';
        } else if (leftSpace >= estW + 6) {
          lx = labelX - 6; anch = 'end';
        } else if (maxRightX - labelX >= estW) {
          lx = (labelX + maxRightX) / 2; anch = 'middle';
          fillC = '#0f172a'; halo = ' stroke="#ffffff" stroke-width="2.6" stroke-linejoin="round" paint-order="stroke"';
        } else {
          lx = Math.max(L + 4, R - 4); anch = 'end';
          fillC = '#0f172a'; halo = ' stroke="#ffffff" stroke-width="2.6" stroke-linejoin="round" paint-order="stroke"';
        }
        parts.push(`<text x="${lx.toFixed(1)}" y="${cy + 3}" text-anchor="${anch}" font-size="7.4" fill="${fillC}" font-weight="${ti.totTeCds > 0 ? '600' : '400'}"${halo}>${esc(tag)}</text>`);
        yCur += exRowH;
      });
      if ((txImpacts || []).filter(ti => ti.hits.length).length > dispImpacts.length) {
        parts.push(`<text x="${L}" y="${yCur + 3}" font-size="7" fill="#64748b">+${txImpacts.length - dispImpacts.length} more overlapping transcript(s) listed below</text>`);
        yCur += 10;
      }

      // Automatic zoomed inset when exonized cluster is narrow (<120 px) in the full-TE view
      const allHits = dispImpacts.flatMap(ti => ti.hits);
      const minE = Math.min(...allHits.map(h => h.es));
      const maxE = Math.max(...allHits.map(h => h.ee));
      const exPx = xOf(maxE) - xOf(minE);
      if (exPx < 120 && maxE - minE < (w1 - w0) * 0.45) {
        const zPad = Math.max(25, Math.min(180, Math.round((maxE - minE + 1) * 0.75)));
        const z0 = Math.max(1, minE - zPad), z1 = maxE + zPad;
        const zL = 132, zR = 620, zW = zR - zL;
        const zx = pos => zL + ((Math.max(z0, Math.min(z1, pos)) - z0) / Math.max(1, z1 - z0)) * zW;
        yCur += 10;
        const zTop = yCur;
        const zRowH = 22;
        const zBoxH = 44 + dispImpacts.length * zRowH;
        parts.push(`<rect x="${L}" y="${zTop}" width="${W}" height="${zBoxH}" rx="3" fill="#f8fafc" stroke="#cbd5e1" stroke-width="0.9"/>`);
        parts.push(`<text x="${L + 8}" y="${zTop + 12}" font-size="7.8" font-weight="700" fill="#0f172a">Zoom: exonized region (${feat.chrom}:${z0.toLocaleString()}–${z1.toLocaleString()}, ${(z1 - z0 + 1).toLocaleString()} bp)</text>`);
        // TE background band inside zoom
        selfSegs.forEach(sg => {
          if (sg.e < z0 || sg.s > z1) return;
          const sx1 = zx(sg.s), sx2 = zx(sg.e);
          const sw = Math.max(2, sx2 - sx1);
          parts.push(`<rect x="${sx1.toFixed(1)}" y="${zTop + 18}" width="${sw.toFixed(1)}" height="${zBoxH - 22}" fill="${sg.role === 0 ? '#dbeafe' : '#ccfbf1'}" opacity="0.55"/>`);
          if (sw >= 52) {
            parts.push(`<text x="${(sx1 + sw / 2).toFixed(1)}" y="${zTop + zBoxH - 6}" text-anchor="middle" font-size="6.4" fill="#1e40af">${esc(labelLtrSide(sg, intMin, intMax, feat.strand))} (${sg.rep})</text>`);
          }
        });
        // Deduplicated vertical guide lines for shared ATG / STOP positions (prevents stacked text collisions)
        const atgDrawn = new Set();
        const stopDrawn = new Set();
        dispImpacts.forEach(ti => {
          const tx = ti.tx;
          const isM = tx.strand === '-';
          ti.hits.forEach(h => {
            if (h.ee < z0 || h.es > z1) return;
            if (h.hasAtgInTe) {
              const ap = isM ? tx.cdsEnd : tx.cdsStart;
              const ax = zx(ap);
              const ak = Math.round(ax / 2);
              if (!atgDrawn.has(ak)) {
                atgDrawn.add(ak);
                const atgLbl = `ATG${atgDrawn.size === 1 ? ' (' + ap.toLocaleString() + ')' : ''}`;
                const atgHalf = Math.max(10, atgLbl.length * 2.2);
                const atgTxtX = ax + atgHalf > zR ? zR : (ax - atgHalf < zL ? zL : ax);
                const atgAnc = ax + atgHalf > zR ? 'end' : (ax - atgHalf < zL ? 'start' : 'middle');
                parts.push(`<line x1="${ax.toFixed(1)}" y1="${zTop + 23}" x2="${ax.toFixed(1)}" y2="${zTop + zBoxH - 12}" stroke="#15803d" stroke-width="0.9" stroke-dasharray="2,1.5" opacity="0.75"/>`);
                parts.push(`<text x="${atgTxtX.toFixed(1)}" y="${zTop + 21}" text-anchor="${atgAnc}" font-size="6.3" font-weight="700" fill="#15803d">${atgLbl}</text>`);
              }
            }
            if (h.hasStopInTe) {
              const sp = isM ? tx.cdsStart : tx.cdsEnd;
              const sx = zx(sp);
              const sk = Math.round(sx / 2);
              if (!stopDrawn.has(sk)) {
                stopDrawn.add(sk);
                const stHalf = 11;
                const stTxtX = sx + stHalf > zR ? zR : (sx - stHalf < zL ? zL : sx);
                const stAnc = sx + stHalf > zR ? 'end' : (sx - stHalf < zL ? 'start' : 'middle');
                parts.push(`<line x1="${sx.toFixed(1)}" y1="${zTop + 23}" x2="${sx.toFixed(1)}" y2="${zTop + zBoxH - 12}" stroke="#0f172a" stroke-width="0.9" stroke-dasharray="2,1.5" opacity="0.7"/>`);
                parts.push(`<text x="${stTxtX.toFixed(1)}" y="${zTop + 21}" text-anchor="${stAnc}" font-size="6.1" font-weight="700" fill="#0f172a">STOP</text>`);
              }
            }
          });
        });
        let zy = zTop + 38;
        dispImpacts.forEach(ti => {
          const tx = ti.tx;
          const isC = tx.cdsStart > 0 && tx.cdsEnd >= tx.cdsStart;
          const isM = tx.strand === '-';
          parts.push(`<text x="${zL - 6}" y="${zy + 3}" text-anchor="end" font-size="7.4" font-weight="${ti.totTeCds > 0 ? '600' : '400'}" fill="${ti.totTeCds > 0 ? '#991b1b' : '#475569'}">${esc(tx.name)}</text>`);
          ti.hits.forEach(h => {
            if (h.ee < z0 || h.es > z1) return;
            const x1 = zx(h.es), x2 = zx(h.ee), bw = Math.max(2, x2 - x1);
            parts.push(`<rect x="${x1.toFixed(1)}" y="${zy - 3}" width="${bw.toFixed(1)}" height="6" rx="1" fill="${isC ? '#d97706' : '#64748b'}"/>`);
            // TSS arrow
            if (h.isTss) {
              const tssX = zx(isM ? h.ee : h.es);
              const dir = isM ? -1 : 1;
              parts.push(`<path d="M${tssX.toFixed(1)},${zy} L${tssX.toFixed(1)},${zy - 7} L${(tssX + dir * 7).toFixed(1)},${zy - 7}" fill="none" stroke="#0f172a" stroke-width="1"/>`);
            }
            let drewCdsInside = false;
            if (isC) {
              const cs = Math.max(h.es, tx.cdsStart), ce = Math.min(h.ee, tx.cdsEnd);
              if (ce >= cs) {
                const cx1 = zx(cs), cx2 = zx(ce), cw = Math.max(2, cx2 - cx1);
                parts.push(`<rect x="${cx1.toFixed(1)}" y="${zy - 5.5}" width="${cw.toFixed(1)}" height="11" rx="1" fill="#b91c1c"/>`);
                if (cw >= 32) {
                  drewCdsInside = true;
                  parts.push(`<text x="${(cx1 + cw / 2).toFixed(1)}" y="${zy + 2.5}" text-anchor="middle" font-size="6.4" font-weight="600" fill="#ffffff">CDS ${h.teCdsBp} bp</text>`);
                }
              }
              if (h.hasAtgInTe) {
                const ax = zx(isM ? tx.cdsEnd : tx.cdsStart);
                parts.push(`<rect x="${(ax - 1.1).toFixed(1)}" y="${zy - 6.2}" width="2.2" height="12.4" fill="#15803d"/>`);
              }
              if (h.hasStopInTe) {
                const sx = zx(isM ? tx.cdsStart : tx.cdsEnd);
                parts.push(`<rect x="${(sx - 1.1).toFixed(1)}" y="${zy - 6.2}" width="2.2" height="12.4" fill="#0f172a"/>`);
              }
            }
            if (!drewCdsInside && !h.isTss && !h.hasAtgInTe && !h.hasStopInTe && bw >= 26) {
              const exLbl = bw >= 54 ? `ex ${h.exonNum}/${h.totalExons} (${h.exBp} bp)` : `ex ${h.exonNum}/${h.totalExons}`;
              const exMid = Math.max(zL + 24, Math.min(zR - 24, (x1 + x2) / 2));
              parts.push(`<text x="${exMid.toFixed(1)}" y="${zy - 5.2}" text-anchor="middle" font-size="6.0" font-weight="600" fill="#334155">${esc(exLbl)}</text>`);
            }
            if (h.nextEx && ((isM && h.nextEx[1] < z0) || (!isM && h.nextEx[0] > z1))) {
              const exEdge = isM ? x1 : x2;
              const dir = isM ? -1 : 1;
              const dist = isM ? (h.es - h.nextEx[1]) : (h.nextEx[0] - h.ee);
              const splLbl = isM ? `\u2190 to ex ${h.exonNum + 1} (${niceBpDist(dist)})` : `to ex ${h.exonNum + 1} (${niceBpDist(dist)}) \u2192`;
              const splW = splLbl.length * 3.7;
              const canDrawLine = isM ? (exEdge - 14 >= zL + 2) : (exEdge + 14 <= zR - 2);
              if (canDrawLine) {
                const lineLen = isM ? Math.min(18, exEdge - zL - 2) : Math.min(18, zR - exEdge - 2);
                parts.push(`<line x1="${exEdge.toFixed(1)}" y1="${zy}" x2="${(exEdge + dir * lineLen).toFixed(1)}" y2="${zy}" stroke="#64748b" stroke-width="1" stroke-dasharray="2,1.5"/>`);
                const lblX = exEdge + dir * (lineLen + 3);
                const fits = isM ? (lblX - splW >= zL + 2) : (lblX + splW <= zR - 2);
                if (fits) {
                  parts.push(`<text x="${lblX.toFixed(1)}" y="${zy + 2.5}" text-anchor="${isM ? 'end' : 'start'}" font-size="6.1" fill="#475569">${esc(splLbl)}</text>`);
                }
              }
            }
          });
          zy += zRowH;
        });
        yCur = zTop + zBoxH + 2;
      }
    }

    // Compact legend
    yCur += 10;
    const legItems = [];
    if (rolesSeen.has(0)) legItems.push(['#0b57a4', 'LTR (5\'/3\')']);
    if (rolesSeen.has(1)) legItems.push(['#0f766e', 'Internal region']);
    if (rolesSeen.has(2)) legItems.push(['#1e3a5f', feat.cls || 'TE']);
    if (rolesSeen.has(3)) legItems.push(['#f59e0b', 'Nested TE insertion']);
    if (rolesSeen.has(4)) legItems.push(['#cbd5e1', 'Flanking TE']);
    if (dispImpacts.length) {
      legItems.push(['#b91c1c', 'CDS (thick)']);
      legItems.push(['#d97706', 'UTR (thin)']);
      legItems.push(['#64748b', 'Noncoding exon']);
    }
    let lx = L;
    legItems.forEach(([col, lbl]) => {
      parts.push(`<rect x="${lx}" y="${yCur - 6}" width="8" height="7" rx="1" fill="${col}"/>`);
      parts.push(`<text x="${lx + 11}" y="${yCur}" font-size="7" fill="#475569">${esc(lbl)}</text>`);
      lx += 11 + lbl.length * 4.3 + 10;
      if (lx > R - 60) { lx = L; yCur += 11; }
    });
    const H = yCur + 8;
    return `<div class="svg-flat"><svg viewBox="0 0 640 ${H}" width="100%" style="display:block;">${parts.join('')}</svg></div>`;
  }

  function findCanonIntronNote(canonTx, teStart, teEnd) {
    if (!canonTx || !canonTx.exons.length) return '';
    const ex = canonTx.exons;
    const isM = canonTx.strand === '-';
    const n = ex.length;
    for (let i = 0; i < n; i++) {
      if (teEnd >= ex[i][0] && teStart <= ex[i][1]) {
        const num = isM ? (n - i) : (i + 1);
        return `Overlaps exon ${num} of ${n} of canonical ${canonTx.name}.`;
      }
      if (i < n - 1 && teStart > ex[i][1] && teEnd < ex[i + 1][0]) {
        const intrNum = isM ? (n - 1 - i) : (i + 1);
        return `Sits in intron ${intrNum} of ${n - 1} of canonical ${canonTx.name} (${canonTx.aaLen ? canonTx.aaLen.toLocaleString() + ' aa, ' : ''}${canonTx.isMane ? 'MANE Select' : 'Ensembl canonical'}).`;
      }
    }
    const mid = (teStart + teEnd) / 2;
    if (mid < ex[0][0]) return `${isM ? 'Downstream' : 'Upstream'} of canonical ${canonTx.name} (${niceBpDist(ex[0][0] - teEnd)}).`;
    return `${isM ? 'Upstream' : 'Downstream'} of canonical ${canonTx.name} (${niceBpDist(teStart - ex[n - 1][1])}).`;
  }

  function renderHostTranscriptContextSvg(feat, canonTx, txImpacts, selfBlocks, mode = 'compressed') {
    const L = 134, R = 624, W = R - L;
    const rows = [];
    const seenKeys = new Set();
    const showImpacts = txImpacts.slice(0, 8);
    if (canonTx) {
      const matchImp = showImpacts.find(ti => ti.tx.key === canonTx.key);
      if (!matchImp) {
        rows.push({ tx: canonTx, imp: null, isRef: true });
        seenKeys.add(canonTx.key);
      }
    }
    showImpacts.forEach(ti => {
      if (!seenKeys.has(ti.tx.key)) {
        rows.push({ tx: ti.tx, imp: ti, isRef: false });
        seenKeys.add(ti.tx.key);
      }
    });
    if (!rows.length) return '';

    const gMin = Math.min(feat.start, ...rows.map(r => r.tx.exons[0][0]));
    const gMax = Math.max(feat.end, ...rows.map(r => r.tx.exons[r.tx.exons.length - 1][1]));

    let mapX;
    if (mode === 'genomic') {
      mapX = pos => L + ((Math.max(gMin, Math.min(gMax, pos)) - gMin) / Math.max(1, gMax - gMin)) * W;
    } else {
      // Exon-focused: merge all exons + TE span into clusters and compress introns proportionally
      const allIv = [[feat.start, feat.end, true]];
      rows.forEach(r => r.tx.exons.forEach(([a, b]) => allIv.push([a, b, false])));
      allIv.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
      const clusters = [];
      allIv.forEach(([a, b, isTe]) => {
        if (!clusters.length || a > clusters[clusters.length - 1].e + 20) {
          clusters.push({ s: a, e: b, isTe });
        } else {
          if (b > clusters[clusters.length - 1].e) clusters[clusters.length - 1].e = b;
          if (isTe) clusters[clusters.length - 1].isTe = true;
        }
      });
      const segs = [];
      let rawTot = 0;
      clusters.forEach((cl, idx) => {
        if (idx > 0) {
          const gap = Math.max(1, cl.s - clusters[idx - 1].e);
          const gw = Math.max(3, Math.min(16, Math.log10(gap + 10) * 3.2));
          segs.push({ s: clusters[idx - 1].e, e: cl.s, x0: rawTot, x1: rawTot + gw });
          rawTot += gw;
        }
        const len = Math.max(1, cl.e - cl.s + 1);
        const cw = cl.isTe
          ? Math.max(14, Math.min(34, Math.log2(len + 16) * 2.6))
          : Math.max(3.5, Math.min(20, Math.log2(len + 16) * 1.6));
        segs.push({ s: cl.s, e: cl.e, x0: rawTot, x1: rawTot + cw });
        rawTot += cw;
      });
      const scale = W / Math.max(1, rawTot);
      mapX = pos => {
        if (pos <= segs[0].s) return L;
        const last = segs[segs.length - 1];
        if (pos >= last.e) return R;
        for (let i = 0; i < segs.length; i++) {
          const sg = segs[i];
          if (pos <= sg.e) {
            const frac = (pos - sg.s) / Math.max(1, sg.e - sg.s);
            return L + (sg.x0 + frac * (sg.x1 - sg.x0)) * scale;
          }
        }
        return R;
      };
    }

    const rowH = 22;
    const topY = 18;
    const H = topY + rows.length * rowH + 22;
    const parts = [];
    // Vertical TE locus marker band
    const teX1 = mapX(feat.start), teX2 = Math.max(teX1 + 3, mapX(feat.end));
    parts.push(`<rect x="${teX1.toFixed(1)}" y="${topY - 4}" width="${(teX2 - teX1).toFixed(1)}" height="${(rows.length * rowH + 4).toFixed(1)}" fill="#fef3c7" stroke="#f59e0b" stroke-width="0.7" stroke-dasharray="2,2"/>`);
    const teLbl = feat.sub || 'TE';
    const teMid = (teX1 + teX2) / 2;
    const teHalfW = Math.max(12, teLbl.length * 2.5 + 2);
    let teTxtX = teMid, teTxtAnc = 'middle';
    if (teMid + teHalfW > R) {
      teTxtX = R;
      teTxtAnc = 'end';
    } else if (teMid - teHalfW < L) {
      teTxtX = L;
      teTxtAnc = 'start';
    }
    parts.push(`<text x="${teTxtX.toFixed(1)}" y="${topY - 7}" text-anchor="${teTxtAnc}" font-size="6.8" font-weight="700" fill="#92400e">${esc(teLbl)}</text>`);

    rows.forEach(({ tx, imp, isRef }, idx) => {
      const cy = topY + idx * rowH + 11;
      const isM = tx.strand === '-';
      const hasCds = tx.cdsStart > 0 && tx.cdsEnd >= tx.cdsStart;
      const nEx = tx.exons.length;
      const txX1 = mapX(tx.exons[0][0]), txX2 = mapX(tx.exons[nEx - 1][1]);
      // Label
      const tag = isRef
        ? `${tx.isMane ? 'MANE' : 'canon'} · ${tx.aaLen ? tx.aaLen.toLocaleString() + ' aa' : formatGeneType(tx.biotype)}`
        : (imp && imp.totTeCds > 0 ? `CDS · ${tx.aaLen} aa` : (tx.biotype === 'protein_coding' ? `UTR · ${tx.aaLen} aa` : formatGeneType(tx.biotype)));
      parts.push(`<text x="${L - 6}" y="${cy - 0.5}" text-anchor="end" font-size="7.7" font-weight="${isRef || (imp && imp.totTeCds > 0) ? '700' : '500'}" fill="${isRef ? '#475569' : (imp && imp.totTeCds > 0 ? '#991b1b' : '#1e293b')}">${esc(tx.name)}</text>`);
      parts.push(`<text x="${L - 6}" y="${cy + 7.5}" text-anchor="end" font-size="6.3" fill="#64748b">${esc(trimText(tag, 26))}</text>`);
      // Intron backbone
      parts.push(`<line x1="${txX1.toFixed(1)}" y1="${cy}" x2="${txX2.toFixed(1)}" y2="${cy}" stroke="${isRef ? '#94a3b8' : '#64748b'}" stroke-width="1"/>`);
      // Exons
      for (let i = 0; i < nEx; i++) {
        const [es, ee] = tx.exons[i];
        const exNum = isM ? (nEx - i) : (i + 1);
        const teOvl = ivOverlapBp(selfBlocks, es, ee) > 0;
        const x1 = mapX(es), x2 = mapX(ee), bw = Math.max(teOvl ? 2.6 : 1.8, x2 - x1);
        const tip = `${tx.name} exon ${exNum}/${nEx} (${tx.strand})||${feat.chrom}:${es.toLocaleString()}–${ee.toLocaleString()} (${(ee - es + 1).toLocaleString()} bp)${teOvl ? ' · overlaps TE' : ''}`;
        const utrFill = teOvl ? '#d97706' : (isRef ? '#94a3b8' : '#64748b');
        const cdsFill = teOvl ? '#dc2626' : (isRef ? '#475569' : '#1e293b');
        parts.push(`<g data-tip="${esc(tip)}"><title>${esc(tip.replace(/\|\|/g, ' · '))}</title>`);
        parts.push(`<rect x="${x1.toFixed(1)}" y="${cy - 2.5}" width="${bw.toFixed(1)}" height="5" fill="${utrFill}"/>`);
        if (hasCds) {
          const cs = Math.max(es, tx.cdsStart), ce = Math.min(ee, tx.cdsEnd);
          if (ce >= cs) {
            const cx1 = mapX(cs), cx2 = mapX(ce), cw = Math.max(teOvl ? 2.6 : 1.8, cx2 - cx1);
            parts.push(`<rect x="${cx1.toFixed(1)}" y="${cy - 5.5}" width="${cw.toFixed(1)}" height="11" fill="${cdsFill}"/>`);
          }
        }
        parts.push('</g>');
      }
      // Subtle separator below canonical reference row
      if (isRef && rows.length > 1) {
        parts.push(`<line x1="${L}" y1="${cy + 11}" x2="${R}" y2="${cy + 11}" stroke="#e2e8f0" stroke-width="0.8"/>`);
      }
    });

    // Bottom axis
    const ay = topY + rows.length * rowH + 11;
    parts.push(`<text x="${L}" y="${ay}" font-size="6.8" font-family="Menlo,Consolas,monospace" fill="#64748b">${esc(feat.chrom)}:${gMin.toLocaleString()} (${rows[0].tx.strand === '-' ? '3\' ← 5\'' : '5\' → 3\''})</text>`);
    parts.push(`<text x="${R}" y="${ay}" text-anchor="end" font-size="6.8" font-family="Menlo,Consolas,monospace" fill="#64748b">${gMax.toLocaleString()} (${niceBpDist(gMax - gMin + 1)} span${mode === 'compressed' ? ', introns compressed' : ''})</text>`);
    return `<svg viewBox="0 0 640 ${H}" width="100%" style="display:block;">${parts.join('')}</svg>`;
  }

  async function hydrateFeatureArchAndExons(opts) {
    const { tok, feat, hasExon, isHml2, showRmInTop } = opts;
    const rmHost = document.querySelector(`[data-ex-rm="${tok}"]`);
    const exHost = document.getElementById('ex-dr-exons');
    const exDiagHost = document.getElementById('ex-dr-ex-diag');
    const chrom = feat.chrom;
    const isPrimary = /^chr(\d{1,2}|X|Y)$/.test(chrom || '');

    if (!isPrimary) return;
    try {
      if (hasExon) {
        if (exHost) exHost.innerHTML = '<span class="note-line">Loading GENCODE v50 transcript &amp; CDS models and RepeatMasker 4.2.4 segments...</span>';
        const [rmRes, txRes] = await Promise.all([loadRmArchShard(chrom), loadTxModelShard(chrom)]);
        // Verify drawer is still open on this feature
        if (!document.querySelector(`[data-ex-rm="${tok}"]`)) return;
        const entry = rmRes?.data?.[feat.id];
        if (!entry) {
          if (exHost) exHost.innerHTML = '<button type="button" class="btn btn-sm" id="ex-dr-exons-btn">Load exonized ENST links (~9.0 MB once, cached)</button>';
          const b = document.getElementById('ex-dr-exons-btn');
          if (b && feat.fId != null) b.onclick = () => populateExonLinksBox('ex-dr-exons', feat.fId);
          return;
        }
        const [archRaw, links] = entry;
        const rv = rmRes.vocab;
        const segs = archRaw.map(a => ({
          s: feat.start + a[0], e: feat.start + a[0] + a[1] - 1, len: a[1],
          st: a[2] ? '+' : '-', rep: rv.rep[a[3]] || '', fam: rv.fam[a[4]] || '',
          div: (a[5] || 0) / 10, cs: a[6] || 0, ce: a[7] || 0, clen: a[8] || 0, role: a[9],
        }));
        const selfSegs = segs.filter(s => s.role <= 2);
        const effSelf = selfSegs.length ? selfSegs : [{ s: feat.start, e: feat.end, role: 2, rep: feat.sub || '' }];
        const selfBlocks = effSelf.map(s => [s.s, s.e]);
        const intSegs = effSelf.filter(s => s.role === 1);
        const intMin = intSegs.length ? Math.min(...intSegs.map(s => s.s)) : null;
        const intMax = intSegs.length ? Math.max(...intSegs.map(s => s.e)) : null;

        // Group links by gene & decode transcripts
        const btVocab = txRes?.vocab?.biotype || [];
        const txMap = txRes?.data?.tx || {};
        const gcMap = txRes?.data?.gc || {};
        const byGene = new Map();
        const allTxImpacts = [];
        const seenTx = new Set();
        (links || []).forEach(lk => {
          const [gn, gid, es, ee, crI, erI, orient, frac10, tssB, nTxTot, enstKeys] = lk;
          if (!byGene.has(gid)) byGene.set(gid, { gn, gid, links: [], impacts: [], nTxTot: 0 });
          const gObj = byGene.get(gid);
          gObj.links.push(lk);
          gObj.nTxTot = Math.max(gObj.nTxTot, nTxTot || 0);
          (enstKeys || []).forEach(ek => {
            if (seenTx.has(ek)) return;
            const rawTx = txMap[ek];
            if (!rawTx) return;
            seenTx.add(ek);
            const tx = decodeTxEntry(ek, rawTx, btVocab);
            if (!tx) return;
            const imp = computeTxTeImpact(tx, effSelf, feat.strand, intMin, intMax);
            if (imp.hits.length) {
              imp.orient = orient ? 'sense' : 'antisense';
              gObj.impacts.push(imp);
              allTxImpacts.push(imp);
            }
          });
        });
        const impSort = (a, b) => (b.totTeCds - a.totTeCds)
          || ((b.tx.biotype === 'protein_coding' ? 1 : 0) - (a.tx.biotype === 'protein_coding' ? 1 : 0))
          || ((b.tx.isMane ? 1 : 0) - (a.tx.isMane ? 1 : 0))
          || (b.tx.aaLen - a.tx.aaLen)
          || a.tx.name.localeCompare(b.tx.name);
        allTxImpacts.sort(impSort);
        byGene.forEach(g => g.impacts.sort(impSort));

        // Panel 1: Element architecture + aligned exon/CDS overlay
        if (showRmInTop && rmHost && rmHost.style.display !== 'none') {
          rmHost.innerHTML = renderRmArchAndExonSvg(feat, segs, allTxImpacts, effSelf, intMin, intMax);
        } else if (exDiagHost) {
          exDiagHost.innerHTML = renderRmArchAndExonSvg(feat, segs, allTxImpacts, effSelf, intMin, intMax);
        }

        // Panel 2: Full host transcript & CDS context per gene + exact per-transcript breakdown table
        if (exHost) {
          if (!byGene.size) {
            exHost.innerHTML = '<span class="note-line">No annotated GENCODE v50 exon overlaps recorded for this feature.</span>';
            return;
          }
          const genesSorted = [...byGene.values()].sort((a, b) => (b.impacts.reduce((s, x) => s + x.totTeCds, 0) - a.impacts.reduce((s, x) => s + x.totTeCds, 0)) || b.impacts.length - a.impacts.length);
          const blocksHtml = genesSorted.slice(0, 3).map((gObj, gi) => {
            const gc = gcMap[gObj.gid];
            const canonTx = gc && txMap[gc[0]] ? decodeTxEntry(gc[0], txMap[gc[0]], btVocab) : null;
            const intrNote = findCanonIntronNote(canonTx, feat.start, feat.end);
            const nCdsTx = gObj.impacts.filter(i => i.totTeCds > 0).length;
            const svgId = `ex-tx-svg-${tok}-${gi}`;
            const rowsHtml = gObj.impacts.map(imp => {
              const tx = imp.tx;
              return imp.hits.map(h => {
                const pct = ((h.teBp / Math.max(1, h.exBp)) * 100).toFixed(1);
                const subBits = [];
                if (h.teUtr5Bp) subBits.push(`5' UTR ${h.teUtr5Bp.toLocaleString()} bp`);
                if (h.teCdsBp) subBits.push(`<strong>CDS ${h.teCdsBp.toLocaleString()} bp</strong>`);
                if (h.teUtr3Bp) subBits.push(`3' UTR ${h.teUtr3Bp.toLocaleString()} bp`);
                if (h.teNonCdsBp) subBits.push(`noncoding ${h.teNonCdsBp.toLocaleString()} bp`);
                let impactTxt = '';
                if (h.teCdsBp > 0) {
                  impactTxt = h.stopOnlyInTe
                    ? `<strong style="color:#991b1b;">stop codon (after aa ${tx.aaLen})</strong>`
                    : `<strong style="color:#991b1b;">aa ${h.aaStart}–${h.aaEnd} of ${tx.aaLen || '?'}</strong>`;
                  if (h.hasAtgInTe) impactTxt += ' <span class="ex-tag ex-tag-ok">ATG in TE</span>';
                  if (h.hasStopInTe) impactTxt += ' <span class="ex-tag ex-tag-danger">STOP in TE</span>';
                  if (tx.cdsStartNf || tx.cdsEndNf) impactTxt += ` <span class="note-line" title="GENCODE incomplete CDS boundary flag">(${[tx.cdsStartNf ? "5' incomplete" : '', tx.cdsEndNf ? "3' incomplete" : ''].filter(Boolean).join(', ')})</span>`;
                } else if (tx.cdsStart > 0) {
                  impactTxt = `<span class="note-line">UTR only (no CDS overlap)</span>`;
                } else {
                  impactTxt = `<span class="note-line">No CDS in this transcript</span>`;
                }
                const btCls = tx.biotype === 'protein_coding' ? 'ex-tag-info' : (tx.biotype === 'nonsense_mediated_decay' ? 'ex-tag-warn' : 'ex-tag-muted');
                return `<tr>
                  <td><strong>${esc(tx.name)}</strong>${tx.isMane ? ' <span class="ex-tag ex-tag-ok">MANE</span>' : ''}<span class="sub mono">${esc(tx.id)}</span></td>
                  <td><span class="ex-tag ${btCls}">${esc(formatGeneType(tx.biotype))}</span></td>
                  <td class="mono">${h.exonNum}/${h.totalExons}${h.isTss ? ' <span class="ex-tag ex-tag-warn">TSS</span>' : ''}<span class="sub">${h.es.toLocaleString()}–${h.ee.toLocaleString()}</span></td>
                  <td>${h.teBp.toLocaleString()}/${h.exBp.toLocaleString()} bp (${pct}%)<span class="sub">${h.parts.length ? esc(h.parts.join(' + ')) + ' · ' : ''}${subBits.join(' + ')}</span></td>
                  <td>${impactTxt}</td>
                  <td>${imp.orient === 'sense' ? '<span class="ex-tag ex-tag-ok">sense</span>' : '<span class="ex-tag ex-tag-muted">antisense</span>'}</td>
                </tr>`;
              }).join('');
            }).join('');
            return `<div style="margin-bottom:12px;">
              <div style="display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap;margin-bottom:4px;">
                <div style="font-size:12.5px;"><strong>${esc(gObj.gn === gObj.gid.split('.')[0] ? gObj.gid : gObj.gn)}</strong>${gObj.gn === gObj.gid.split('.')[0] ? '' : ` <span class="note-line mono">${esc(gObj.gid)}</span>`} · ${gObj.impacts.length} shown isoform${gObj.impacts.length === 1 ? '' : 's'}${nCdsTx ? ` (<strong style="color:#991b1b;">${nCdsTx} CDS-overlapping</strong>)` : ''}${gc ? ` <span class="note-line">of ${gc[1]} total</span>` : ''}</div>
                <div class="fire-sub-toggles" style="display:flex;gap:4px;">
                  <button type="button" class="fst-btn is-active" data-txm="${tok}:${gi}:compressed">Exon-focused</button>
                  <button type="button" class="fst-btn" data-txm="${tok}:${gi}:genomic">Genomic scale</button>
                </div>
              </div>
              ${intrNote ? `<p class="note-line" style="font-size:11.5px;margin:0 0 4px;">${esc(intrNote)}</p>` : ''}
              <div class="svg-flat" id="${svgId}">${renderHostTranscriptContextSvg(feat, canonTx, gObj.impacts, selfBlocks, 'compressed')}</div>
              ${rowsHtml ? `<div class="table-surface"><table>
                <thead><tr><th>Transcript</th><th>Biotype</th><th>Exon</th><th>TE overlap (% of exon)</th><th>Coding impact</th><th>Orient</th></tr></thead>
                <tbody>${rowsHtml}</tbody>
              </table></div>` : ''}
            </div>`;
          }).join('');
          const extraGenes = genesSorted.length > 3 ? `<p class="note-line" style="font-size:11px;">+${genesSorted.length - 3} additional overlapping gene(s) in this locus.</p>` : '';
          exHost.innerHTML = blocksHtml + extraGenes + `<p class="note-line" style="font-size:11px;margin-top:4px;">Per-transcript GENCODE v50 CDS and TE-only RepeatMasker 4.2.4 overlap (nested insertions excluded). <span style="display:inline-block;width:8px;height:8px;background:#dc2626;vertical-align:-1px;"></span> TE-derived CDS · <span style="display:inline-block;width:8px;height:5px;background:#d97706;vertical-align:0;"></span> TE-derived UTR/noncoding · <span style="display:inline-block;width:8px;height:8px;background:#1e293b;vertical-align:-1px;"></span> host CDS.</p>`;
          // Bind Exon-focused / Genomic scale toggles
          exHost.querySelectorAll(`[data-txm^="${tok}:"]`).forEach(btn => {
            btn.onclick = () => {
              const [, giStr, mode] = btn.dataset.txm.split(':');
              const gi = parseInt(giStr, 10);
              const gObj = genesSorted[gi];
              if (!gObj) return;
              const gc = gcMap[gObj.gid];
              const canonTx = gc && txMap[gc[0]] ? decodeTxEntry(gc[0], txMap[gc[0]], btVocab) : null;
              const hostSvg = document.getElementById(`ex-tx-svg-${tok}-${gi}`);
              if (hostSvg) hostSvg.innerHTML = renderHostTranscriptContextSvg(feat, canonTx, gObj.impacts, selfBlocks, mode);
              exHost.querySelectorAll(`[data-txm^="${tok}:${gi}:"]`).forEach(b => b.classList.toggle('is-active', b === btn));
            };
          });
        }
        return;
      }

      // Non-exonized feature: upgrade instant bar if the chromosome's RM 4.2.4 TE shard is already cached
      if (showRmInTop && rmHost && rmHost.style.display !== 'none' && CACHE.teShards.has(chrom)) {
        const teRows = CACHE.teShards.get(chrom);
        const tv = CACHE.teVocab;
        const pad = 400, w0 = Math.max(1, feat.start - pad), w1 = feat.end + pad;
        const segs = [];
        for (let i = 0; i < teRows.length; i++) {
          const r = teRows[i];
          if (r[1] < w0 || r[0] > w1) continue;
          const rep = tv.repeats[r[4]] || '', fam = tv.classes[r[3]] || '', st = r[2] ? '+' : '-';
          const isSelf = st === feat.strand && r[0] >= feat.start - 5 && r[1] <= feat.end + 5 && fam === feat.fam;
          const isNested = !isSelf && r[0] >= feat.start && r[1] <= feat.end;
          const isInt = isSelf && fam.startsWith('LTR') && (/-INT|_INT|_I$|-I$/i.test(rep) || (fam === 'LTR/ERVL-MaLR' && (r[1] - r[0] + 1) >= 850));
          segs.push({ s: r[0], e: r[1], len: r[1] - r[0] + 1, st, rep, fam, div: (r[5] || 0) / 10, cs: 0, ce: 0, clen: 0, role: isSelf ? (fam.startsWith('LTR') ? (isInt ? 1 : 0) : 2) : (isNested ? 3 : 4) });
        }
        if (segs.length) {
          const selfSegs = segs.filter(s => s.role <= 2);
          const intSegs = selfSegs.filter(s => s.role === 1);
          rmHost.innerHTML = renderRmArchAndExonSvg(feat, segs, [], selfSegs, intSegs.length ? Math.min(...intSegs.map(s => s.s)) : null, intSegs.length ? Math.max(...intSegs.map(s => s.e)) : null);
        }
      }
    } catch (err) {
      if (exHost && hasExon) {
        exHost.innerHTML = `<span class="note-line" style="color:var(--danger);">Could not load transcript diagram: ${esc(err.message)}</span>`;
      }
    }
  }

  // --- Feature Drawer (from Expression & Exons tab) ---
  function openHml2ExprDrawer(entry, navOpts = null) {
    const gm = CACHE.groupsMeta;
    const loc = entry.loc;
    const catTok = ++_exCatSlotSeq;
    const catMatch = findCatalogMatch(loc.chrom, loc.start, loc.end, loc.id, null, 'GRCh38', loc.strand);
    const catRec = (catMatch && (catMatch.kind === 'exact_id' || catMatch.kind === 'same_locus')) ? catMatch.rec : null;
    const catSchem = renderCatSchematicForExpr(catRec);
    const drawerState = { scale: 'log', sort: 'val', expandAll: true };
    const topG = entry.topTumG >= 0 ? gm.groups[entry.topTumG] : null;
    const renderBody = () => `<div data-ex-cs="${catTok}">${catSchem}</div><div data-ex-rm="${catTok}" style="${catSchem ? 'display:none;' : ''}">${!catSchem ? renderInstantFeatureBarSvg({ id: loc.id, chrom: loc.chrom, start: loc.start, end: loc.end, strand: loc.strand, bp: loc.bp, cls: 'LTR', fam: 'LTR/ERVK', clade: 'HML-2', sub: loc.sub, struct: loc.struct }) : ''}</div><div class="sheet-sec"><h4>Locus summary</h4>
      <dl class="kv">
        <dt>Locus ID</dt><dd class="mono">${esc(loc.id)}</dd>
        <dt>GRCh38 coords</dt><dd class="mono">${esc(loc.chrom)}:${loc.start.toLocaleString()}–${loc.end.toLocaleString()} (${esc(loc.strand)}) &middot; ${fmtBp(loc.bp)}</dd>
        <dt>Subfamily / struct</dt><dd>${esc(loc.sub)} &middot; ${esc(formatStructLabel(loc.struct, 'LTR/ERVK', 'HML-2'))} ${loc.exonic ? '<span class="ex-tag ex-tag-info">GENCODE v50 exon</span>' : ''}</dd>
        <dt>Heuristic tier</dt><dd>${tierTagHtml(entry.tier)}</dd>
        <dt>Top TCGA tumor</dt><dd>${topG ? `<strong>${esc(topG.project)}</strong>: ${fmtTpm(entry.maxTum)} TPM (${Number(entry.topPct1).toFixed(1)}% &gt;1 TPM; excl. LAML)` : '—'}</dd>
        <dt>Max GTEx somatic</dt><dd>${(() => { const sn = findTopSomaticAndNormal(gm, loc.med); return `${fmtTpm(entry.maxSom)} TPM${sn.somName ? ` (${esc(sn.somName)})` : ''} &middot; Max TCGA normal: ${fmtTpm(entry.maxNorm)} TPM${sn.normName ? ` (${esc(sn.normName)})` : ''}`; })()}</dd>
        <dt>Testis / Pituitary</dt><dd>${fmtTpm(entry.testis)} / ${fmtTpm(entry.pit)} TPM</dd>
      </dl>
      <div class="link-bar" style="margin-top:8px;">
        <span data-ex-cb="${catTok}">${renderCatalogLinkBtn(catMatch)}</span>
        <a class="act-link" href="${ucscLink(loc.chrom, loc.start, loc.end)}" target="_blank" rel="noopener">UCSC hg38 ${bi('box-arrow-up-right', 11)}</a>
      </div>
    </div>
    <div class="sheet-sec"><h4>GTEx v8 + TCGA 111-group profile</h4>
      <div id="ex-dr-prof">${render111ProfileHtml({ gm, medArr: loc.med, pctArr: loc.pct1, p90Arr: loc.p90, ...drawerState, prefix: 'dr' })}</div>
    </div>
    <div class="sheet-sec"><h4>Exonized GENCODE v50 transcripts</h4>
      <div id="ex-dr-ex-diag"></div>
      <div id="ex-dr-exons">${loc.exonic ? '<span class="note-line">Loading transcript &amp; CDS diagram...</span>' : '<span class="note-line">No annotated GENCODE v50 exon overlaps recorded for this locus.</span>'}</div>
    </div>
    <details class="sheet-sec" style="margin-top:8px;"><summary style="cursor:pointer;font-size:12px;color:var(--muted);">Secondary: 12-sample public kidney dual-EM comparison</summary>
      <div id="ex-dr-kid" style="margin-top:6px;"><button type="button" class="btn btn-sm" id="ex-dr-kid-btn">Load dual-EM kidney medulla vs. cortex (2.4 MB)</button></div>
    </details>`;

    const drTitle = (catRec && catRec.kind === 'hml2') ? `${catRec.name} · ${loc.id}` : loc.id;
    openExprDrawer(drTitle, `HML-2 · ${loc.chrom}:${loc.start.toLocaleString()}–${loc.end.toLocaleString()}`, renderBody(), () => openHml2ExprDrawer(entry, { fromBack: true }), navOpts);
    hydrateExprCatalogSlot(catTok, loc.chrom, loc.start, loc.end, loc.id, null, loc.strand);
    const bind = () => {
      const box = document.getElementById('ex-dr-prof');
      if (box) {
        box.querySelectorAll('[data-ex-act^="dr:"]').forEach(btn => {
          btn.onclick = () => {
            const [, k, v] = btn.dataset.exAct.split(':');
            if (k === 'sort') drawerState.sort = v;
            else if (k === 'scale') drawerState.scale = v;
            else if (k === 'expand') drawerState.expandAll = v === '1';
            box.innerHTML = render111ProfileHtml({ gm, medArr: loc.med, pctArr: loc.pct1, p90Arr: loc.p90, ...drawerState, prefix: 'dr' });
            bind();
          };
        });
      }
      const kidBtn = document.getElementById('ex-dr-kid-btn');
      if (kidBtn) kidBtn.onclick = () => populateKidneyMatchBox('ex-dr-kid', loc.id, loc.chrom, loc.start, loc.end);
      if (CACHE.kidney) populateKidneyMatchBox('ex-dr-kid', loc.id, loc.chrom, loc.start, loc.end);
    };
    bind();
    if (loc.exonic) {
      hydrateFeatureArchAndExons({
        tok: catTok,
        feat: { fId: loc.f_id, id: loc.id, chrom: loc.chrom, start: loc.start, end: loc.end, strand: loc.strand, bp: loc.bp, cls: 'LTR', fam: 'LTR/ERVK', clade: 'HML-2', sub: loc.sub, struct: loc.struct },
        hasExon: true,
        isHml2: true,
        showRmInTop: !catSchem,
      });
    } else if (!catSchem) {
      hydrateFeatureArchAndExons({
        tok: catTok,
        feat: { fId: loc.f_id, id: loc.id, chrom: loc.chrom, start: loc.start, end: loc.end, strand: loc.strand, bp: loc.bp, cls: 'LTR', fam: 'LTR/ERVK', clade: 'HML-2', sub: loc.sub, struct: loc.struct },
        hasExon: false,
        isHml2: true,
        showRmInTop: true,
      });
    }
  }

  function openIndexedFeatureDrawer(row, navOpts = null) {
    const gm = CACHE.groupsMeta;
    const v = CACHE.vocab;
    const K = gm.n_features_indexed;
    const fId = row[0], id = row[2], chrom = v.chrom[row[3]], start = row[4], end = row[5];
    const strand = row[6] ? '+' : '-', bp = row[7];
    const cls = v.top_class[row[8]], fam = v.family[row[9]], clade = v.clade[row[10]], sub = v.subfamily[row[11]], struct = v.structure[row[12]];
    const flags = row[15], tier = v.tier[row[16]];
    const topTumG = row[17] >= 0 ? gm.groups[row[17]] : null;
    const maxTum = decodeU16Tpm(row[18]), topPct1 = row[19] / 2;
    const maxSom = decodeU16Tpm(row[20]), maxNorm = decodeU16Tpm(row[21]);
    const testis = decodeU16Tpm(row[22]), pit = decodeU16Tpm(row[23]);
    const catTok = ++_exCatSlotSeq;
    const catMatch = findCatalogMatch(chrom, start, end, id, cls === 'GENE' ? id : null, 'GRCh38', strand);
    const catRec = (catMatch && (catMatch.kind === 'exact_id' || catMatch.kind === 'same_locus')) ? catMatch.rec : null;
    const catSchem = renderCatSchematicForExpr(catRec);
    const title = cls === 'GENE' && sub && sub !== id && sub !== id.split('.')[0] ? `${sub} (${id})` : (catRec && catRec.kind === 'hml2' ? `${catRec.name} · ${id}` : id);

    const flagLabels = [];
    if (flags & 1) flagLabels.push('Exonized GCv50');
    if (flags & 2) flagLabels.push('CDS overlap');
    if (flags & 4) flagLabels.push('Exact TSS');
    if (flags & 8) flagLabels.push('CS junction');
    if (flags & 16) flagLabels.push('CS cassette');

    const drawerState = { scale: 'log', sort: 'val', expandAll: true };
    const featObj = { fId, id, chrom, start, end, strand, bp, cls, fam, clade, sub, struct };
    const hasExon = cls !== 'GENE' && Boolean(flags & 1);
    const showRmTop = cls !== 'GENE' && !catSchem;
    const isMalr = fam === 'LTR/ERVL-MaLR' || clade === 'ERVL-MaLR';
    const isNonHerv = cls === 'LTR' && isNonHervLtr(fam, clade);
    const spanBp = Math.max(1, end - start + 1);
    const gapBp = Math.max(0, spanBp - bp);
    const rmFallbackHtml = showRmTop ? renderInstantFeatureBarSvg(featObj) : '';
    const rmLoadBtnHtml = (showRmTop && !hasExon && /^chr(\d{1,2}|X|Y)$/.test(chrom) && !CACHE.teShards.has(chrom))
      ? `<div style="margin:-4px 0 8px;"><button type="button" class="act-link" id="ex-load-rm-seg" style="font-size:11.5px;">Load exact RepeatMasker 4.2.4 segments &amp; nested TEs (${esc(chrom)} shard)</button></div>`
      : '';
    const exonSecHtml = cls !== 'GENE' ? `<div class="sheet-sec"><h4>Exonized GENCODE v50 transcripts &amp; CDS context</h4>
      <div id="ex-dr-ex-diag"></div>
      <div id="ex-dr-exons">${hasExon ? '<span class="note-line">Loading GENCODE v50 transcript &amp; CDS diagram...</span>' : '<span class="note-line">No annotated GENCODE v50 exon overlaps recorded for this feature.</span>'}</div>
    </div>` : '';
    const profSecHtml = `<div class="sheet-sec"><h4>Per-group GTEx v8 + TCGA profile</h4>
      <div id="ex-dr-idx-prof">
        <p class="note-line" style="margin:0 0 8px;">Load per-group binary shards on demand (~1.1 MB each; cached per feature).</p>
        <div style="display:flex;gap:8px;flex-wrap:wrap;">
          <button type="button" class="btn btn-sm btn-primary" id="ex-load-33">Load all 33 TCGA tumors (~35 MB)</button>
          <button type="button" class="btn btn-sm" id="ex-load-111">Load all 111 GTEx + TCGA groups (~118 MB)</button>
        </div>
        <div id="ex-load-prog" class="note-line" style="margin-top:6px;"></div>
      </div>
    </div>`;
    const html = `<div data-ex-cs="${catTok}">${catSchem}</div><div data-ex-rm="${catTok}" style="${showRmTop ? '' : 'display:none;'}">${rmFallbackHtml}</div>${rmLoadBtnHtml}<div class="sheet-sec"><h4>Feature summary</h4>
      <dl class="kv">
        <dt>Feature ID</dt><dd class="mono">${esc(id)} <span class="note-line">(f_id ${fId})</span></dd>
        <dt>GRCh38 coords</dt><dd class="mono">${esc(chrom)}:${start.toLocaleString()}–${end.toLocaleString()} (${strand}) &middot; ${fmtBp(bp)}${cls === 'GENE' && gapBp > 20 ? ' exonic' : ''}${gapBp > 20 ? ` <span class="note-line">(${fmtBp(spanBp)} genomic span; ${fmtBp(gapBp)} ${cls === 'GENE' ? 'introns' : 'nested/gap'})</span>` : ''}</dd>
        <dt>Class / Family</dt><dd>${(() => {
          if (cls === 'GENE') {
            return ['Gene', formatGeneType(fam), sub && sub !== id ? sub : ''].filter(Boolean).map(esc).join(' &middot; ');
          }
          const parts = [cls, fam];
          const seen = new Set(parts.filter(Boolean).map(s => s.toLowerCase()));
          const cladeHtml = (clade && clade !== 'GENE' && !seen.has(clade.toLowerCase()) && !isMalr) ? `<strong>${esc(clade)}</strong>` : (isMalr ? ' <span class="ex-tag ex-tag-muted" title="Mammalian apparent LTR retrotransposon: non-autonomous LTR element lacking canonical retroviral gag/pol/env ORFs">non-autonomous MaLR</span>' : '');
          const nonHervTag = (!isMalr && isNonHerv) ? ' <span class="ex-tag ex-tag-muted">non-HERV LTR</span>' : '';
          const out = parts.filter(Boolean).map(esc);
          if (cladeHtml) {
            if (isMalr) out[out.length - 1] += cladeHtml;
            else out.push(cladeHtml + nonHervTag);
          } else if (nonHervTag) {
            out[out.length - 1] += nonHervTag;
          }
          if (sub && !seen.has(sub.toLowerCase())) out.push(esc(sub));
          const stLbl = formatStructLabel(struct, fam, clade);
          if (stLbl && !seen.has(stLbl.toLowerCase())) out.push(esc(stLbl));
          return out.join(' &middot; ');
        })()}</dd>
        <dt>Tier</dt><dd>${tierTagHtml(tier)}${flagLabels.length ? ' ' + flagLabels.map(fl => `<span class="ex-tag ex-tag-info">${esc(fl)}</span>`).join(' ') : ''}</dd>
        <dt>Top TCGA tumor</dt><dd>${topTumG ? `<strong>${esc(topTumG.project)}</strong>: ${fmtTpm(maxTum)} TPM (${topPct1.toFixed(1)}% &gt;1 TPM; excl. LAML)` : '—'}</dd>
        <dt>Max GTEx somatic</dt><dd id="ex-dr-maxsom">${fmtTpm(maxSom)} TPM &middot; Max TCGA normal: ${fmtTpm(maxNorm)} TPM</dd>
        <dt>Testis / Pituitary</dt><dd>${fmtTpm(testis)} / ${fmtTpm(pit)} TPM</dd>
      </dl>
      <div class="link-bar" style="margin-top:8px;">
        <span data-ex-cb="${catTok}">${renderCatalogLinkBtn(catMatch)}</span>
        <a class="act-link" href="${ucscLink(chrom, start, end)}" target="_blank" rel="noopener">UCSC hg38 ${bi('box-arrow-up-right', 11)}</a>
      </div>
    </div>
    ${hasExon ? exonSecHtml + profSecHtml : profSecHtml + exonSecHtml}
    ${cls === 'LTR' ? `<details class="sheet-sec" style="margin-top:8px;"><summary style="cursor:pointer;font-size:12px;color:var(--muted);">Secondary: 12-sample public kidney dual-EM comparison</summary>
      <div id="ex-dr-kid" style="margin-top:6px;"><button type="button" class="btn btn-sm" id="ex-dr-kid-btn">Load dual-EM kidney medulla vs. cortex (2.4 MB)</button></div>
    </details>` : ''}`;

    openExprDrawer(title, `${cls === 'GENE' ? 'Gene' : cls} · ${chrom}:${start.toLocaleString()}–${end.toLocaleString()}`, html, () => openIndexedFeatureDrawer(row, { fromBack: true }), navOpts);
    hydrateExprCatalogSlot(catTok, chrom, start, end, id, cls === 'GENE' ? id : null, strand);

    const renderVec = (vec) => {
      const box = document.getElementById('ex-dr-idx-prof');
      if (!box) return;
      const missing = gm.n_groups - vec.loadedSet.size;
      const extraBtn = missing > 0 ? `<div style="margin-bottom:8px;"><button type="button" class="btn btn-sm" id="ex-load-111-more">Load remaining ${missing} groups</button> <span id="ex-load-prog" class="note-line"></span></div>` : '';
      box.innerHTML = extraBtn + render111ProfileHtml({ gm, medArr: vec.med, pctArr: vec.pct1, ...drawerState, prefix: 'drx' });
      box.querySelectorAll('[data-ex-act^="drx:"]').forEach(btn => {
        btn.onclick = () => {
          const [, k, val] = btn.dataset.exAct.split(':');
          if (k === 'sort') drawerState.sort = val;
          else if (k === 'scale') drawerState.scale = val;
          else if (k === 'expand') drawerState.expandAll = val === '1';
          renderVec(vec);
        };
      });
      const more = document.getElementById('ex-load-111-more');
      if (more) more.onclick = () => fetchGids(gm.groups.map(g => g.id).filter(g => !vec.loadedSet.has(g)));
      const msEl = document.getElementById('ex-dr-maxsom');
      if (msEl && missing === 0) {
        const sn = findTopSomaticAndNormal(gm, vec.med);
        msEl.innerHTML = `${fmtTpm(maxSom)} TPM${sn.somName ? ` (${esc(sn.somName)})` : ''} &middot; Max TCGA normal: ${fmtTpm(maxNorm)} TPM${sn.normName ? ` (${esc(sn.normName)})` : ''}`;
      }
    };

    const fetchGids = async (gids) => {
      const prog = document.getElementById('ex-load-prog');
      let vec = CACHE.fullVecByFid.get(fId);
      if (!vec) {
        vec = { med: new Array(gm.n_groups).fill(null), pct1: new Array(gm.n_groups).fill(null), loadedSet: new Set() };
        CACHE.fullVecByFid.set(fId, vec);
      }
      const todo = gids.filter(g => !vec.loadedSet.has(g));
      let done = 0;
      const batch = 12;
      try {
        for (let i = 0; i < todo.length; i += batch) {
          const slice = todo.slice(i, i + batch);
          await Promise.all(slice.map(async gid => {
            const bin = await loadGroupBin(gid);
            const [m, p] = readGroupBin(bin, K, fId);
            vec.med[gid] = m; vec.pct1[gid] = p; vec.loadedSet.add(gid);
            done++;
            if (prog) prog.textContent = `Loaded ${done} / ${todo.length} group shards...`;
          }));
        }
        renderVec(vec);
      } catch (err) {
        if (prog) { prog.style.color = 'var(--danger)'; prog.textContent = `Error: ${err.message}`; }
      }
    };

    const cachedVec = CACHE.fullVecByFid.get(fId);
    if (cachedVec && cachedVec.loadedSet.size >= 10) {
      renderVec(cachedVec);
    } else {
      const b33 = document.getElementById('ex-load-33');
      const b111 = document.getElementById('ex-load-111');
      if (b33) b33.onclick = () => fetchGids(gm.groups.filter(g => g.source === 'tcga_tumor').map(g => g.id));
      if (b111) b111.onclick = () => fetchGids(gm.groups.map(g => g.id));
    }
    if (cls !== 'GENE') {
      hydrateFeatureArchAndExons({ tok: catTok, feat: featObj, hasExon, isHml2: false, showRmInTop: showRmTop });
    }
    const rmBtn = document.getElementById('ex-load-rm-seg');
    if (rmBtn) {
      rmBtn.onclick = async () => {
        rmBtn.disabled = true;
        rmBtn.textContent = `Loading ${chrom} RepeatMasker 4.2.4 shard...`;
        try {
          await loadTeShard(chrom);
          rmBtn.parentElement?.remove();
          hydrateFeatureArchAndExons({ tok: catTok, feat: featObj, hasExon: false, isHml2: false, showRmInTop: true });
        } catch (err) {
          rmBtn.disabled = false;
          rmBtn.textContent = `Failed (${err.message}); retry`;
        }
      };
    }
    const kidBtn = document.getElementById('ex-dr-kid-btn');
    if (kidBtn) kidBtn.onclick = () => populateKidneyMatchBox('ex-dr-kid', id, chrom, start, end);
    if (cls === 'LTR' && CACHE.kidney) populateKidneyMatchBox('ex-dr-kid', id, chrom, start, end);
  }

  async function populateExonLinksBox(elId, teFid) {
    const el = document.getElementById(elId);
    if (!el) return;
    el.innerHTML = '<span class="note-line">Loading exonized GENCODE v50 links...</span>';
    try {
      await loadExonLinks((d, n) => { el.innerHTML = `<span class="note-line">Loading exonized links shard ${d}/${n}...</span>`; });
      const hits = CACHE.exonByTeFid.get(teFid) || [];
      if (!hits.length) { el.innerHTML = '<span class="note-line">No annotated GENCODE v50 exon overlaps recorded for this feature.</span>'; return; }
      const v = CACHE.vocab;
      el.innerHTML = `<div class="table-surface"><table>
        <thead><tr><th>Gene</th><th>Exon coords</th><th>% of exon covered</th><th>Role / Coding</th><th>Orient</th><th>Transcripts (ENST)</th></tr></thead>
        <tbody>${hits.slice(0, 60).map(r => `<tr>
          <td><strong>${esc(r[2])}</strong><span class="sub mono">${esc(r[3])}</span></td>
          <td class="mono">${r[5].toLocaleString()}–${r[6].toLocaleString()}</td>
          <td class="mono">${(r[10] / 10).toFixed(1)}%</td>
          <td>${esc(v.exon_role[r[7]] || '')}<span class="sub">${esc(v.coding_role[r[8]] || '')}${r[11] ? ` · <strong title="Row TSS transcripts: ${esc(r[14] || '')}">TSS</strong>` : (r[15] ? ` · <span class="note-line" title="Other transcripts of this gene start here: ${esc(r[15])}">other-tx TSS</span>` : '')}</span></td>
          <td>${r[9] ? 'sense' : 'antisense'}</td>
          <td class="mono" style="font-size:11px;word-break:break-word;">${esc(trimText(r[13], 120))}</td>
        </tr>`).join('')}</tbody>
      </table></div>${hits.length > 60 ? `<p class="note-line">Showing first 60 of ${hits.length} exon links.</p>` : ''}`;
    } catch (err) {
      el.innerHTML = `<span class="note-line" style="color:var(--danger);">${esc(err.message)}</span>`;
    }
  }

  async function populateKidneyMatchBox(elId, id, chrom, start, end) {
    const el = document.getElementById(elId);
    if (!el) return;
    el.innerHTML = '<span class="note-line">Loading 12-sample kidney dual-EM dataset (2.4 MB)...</span>';
    try {
      const kd = await loadKidney();
      const ci = kd._ci;
      let hit = id ? CACHE.kidneyById.get(id) : null;
      if (!hit && chrom && start) {
        const list = CACHE.kidneyByChr.get(chrom) || [];
        let bestOvl = 0;
        for (let i = 0; i < list.length; i++) {
          const r = list[i];
          if (r[ci.end] < start || r[ci.start] > end) continue;
          const ovl = Math.min(r[ci.end], end) - Math.max(r[ci.start], start) + 1;
          if (ovl > bestOvl) { bestOvl = ovl; hit = r; }
        }
      }
      if (!hit) { el.innerHTML = '<span class="note-line">Not present in the 35,847-row compact kidney HERV/LTR table (either zero expression, below 100 bp, or below compact cutoff).</span>'; return; }
      const hsv = hit[ci.host_sub_valid] === 1;
      el.innerHTML = `<div class="table-surface"><table>
        <thead><tr><th>Locus</th><th>Primary total TPM (Med / Cor)</th><th>Secondary non-GC (Med / Cor)</th><th>log2FC</th><th>Overlap class</th><th>Identifiability</th></tr></thead>
        <tbody><tr>
          <td class="mono">${esc(hit[ci.id])}<span class="sub">${esc(hit[ci.clade])} · ${esc(hit[ci.struct])}</span></td>
          <td class="mono"><strong>${fmtTpm(hit[ci.med_tot])}</strong> / ${fmtTpm(hit[ci.cor_tot])}<span class="sub">p1: ${fmtTpm(hit[ci.p1_med_tot])}/${fmtTpm(hit[ci.p1_cor_tot])} · p2: ${fmtTpm(hit[ci.p2_med_tot])}/${fmtTpm(hit[ci.p2_cor_tot])}</span></td>
          <td class="mono">${fmtTpm(hit[ci.med_non_gc])} / ${fmtTpm(hit[ci.cor_non_gc])}${hsv ? '' : '<span class="sub" style="color:var(--warn);">self/TSS: use primary</span>'}</td>
          <td class="mono">${Number(hit[ci.l2fc_tot]).toFixed(2)}</td>
          <td>${overlapTagHtml(hit[ci.overlap_class])}${hit[ci.overlap_genes] ? `<span class="sub">${esc(trimText(hit[ci.overlap_genes], 36))}</span>` : ''}</td>
          <td>${identTagHtml(hit[ci.ident_tot])}<span class="sub">uniq ${(Number(hit[ci.unique_frac_tot]) * 100).toFixed(0)}%</span></td>
        </tr></tbody>
      </table></div>
      <p class="note-line" style="font-size:11px;margin-top:4px;">STAR 2.7.11b + telescope_fast 1.0.3-patched1 EM across 12 public normal kidney runs (p1 = PRJNA638927 3+3, p2 = PRJNA878298 3+3; p2 cortex is more mRNA-enriched than medulla).</p>`;
    } catch (err) {
      el.innerHTML = `<span class="note-line" style="color:var(--danger);">${esc(err.message)}</span>`;
    }
  }

  // --- Per-Element Sheet Integration (called by app.js) ---
  window.renderRc3SheetBlock = function (r) {
    if (!r) return '';
    const okKinds = new Set(['hml2', 'locus', 'tandem_herv', 'lncrna', 'pseudogene', 'noncoding', 'mirna']);
    if (!okKinds.has(r.kind)) return '';
    return `<div class="sheet-sec" id="rc3-sheet-sec">
      <h4>Pan-cancer TCGA &amp; GTEx v8 expression <span class="note-line" style="font-weight:400;">(recount3, 111 groups)</span></h4>
      <div id="rc3-sheet-host"><span class="note-line">Loading...</span></div>
    </div>`;
  };

  window.loadRc3SheetBlock = async function (r) {
    const host = document.getElementById('rc3-sheet-host');
    if (!host || !r) return;
    if (r.refGenome === 'CHM13') {
      const hasG38 = r.kind === 'tandem_herv' && (r.raw?.grch38_n || 0) > 0;
      host.innerHTML = `<span class="note-line">${hasG38 ? `T2T-CHM13-anchored locus (GRCh38 carries ${r.raw.grch38_n} cop${r.raw.grch38_n === 1 ? 'y' : 'ies'} without lifted-over coordinates)` : 'T2T-CHM13-only locus'}; GRCh38 recount3 coverage is not mapped directly to CHM13 coordinates.</span>`;
      return;
    }
    const isHml2 = r.kind === 'hml2';
    const x = r.raw || {};
    const isUnlocHml2 = isHml2 && (x.unlocalized || x.et === 'array_bucket' || x.cnv?.scope === 'unlocalized_record_bucket');
    if (isUnlocHml2) {
      host.innerHTML = `<div class="svg-flat" style="font-size:12px;line-height:1.5;">
        <strong>Not mapped in GRCh38 recount3 coverage atlas.</strong> Unlocalized HML-2 duplicate groups lack single-locus GRCh38 coordinates, so GRCh38 TCGA/GTEx recount3 BigWigs cannot assign reads uniquely.
      </div>`;
      return;
    }
    const isEmpty = isHml2 && (x.et === 'empty_site' || r.refGenome === 'Absent from GRCh38' || !r.start || (r.end - r.start) <= 10);
    if (isEmpty) {
      host.innerHTML = `<div class="svg-flat" style="font-size:12px;line-height:1.5;">
        <strong>Absent from GRCh38 recount3 coverage atlas.</strong> Non-reference insertions (such as HERV-K113) are not in GRCh38, so standard TCGA/GTEx recount3 BigWigs do not quantify them directly.
        <div style="margin-top:6px;"><button type="button" class="btn btn-sm" id="rc3-nr-kid-btn">Check 12-sample public kidney non-ref EM (2.4 MB)</button></div>
        <div id="rc3-nr-kid-out" style="margin-top:6px;"></div>
      </div>`;
      const btn = document.getElementById('rc3-nr-kid-btn');
      if (btn) btn.onclick = async () => {
        const out = document.getElementById('rc3-nr-kid-out');
        out.innerHTML = '<span class="note-line">Loading...</span>';
        try {
          const kd = await loadKidney();
          const near = kd.nonref_hervs.filter(nr => {
            const m = String(nr.coord || '').match(/^(chr[^:]+):(\d+)/);
            return m && m[1] === r.chrom && Math.abs(Number(m[2]) - r.start) <= 5000;
          });
          if (!near.length) { out.innerHTML = '<span class="note-line">No nonzero non-reference HERV detected within &plusmn;5 kb in the 12 public kidney runs (donor may lack the insertion).</span>'; return; }
          out.innerHTML = near.map(nr => `<div class="mono" style="font-size:11.5px;"><strong>${esc(nr.id)}</strong> (${esc(nr.coord)}): total Med ${fmtTpm(nr.med_tot)} / Cor ${fmtTpm(nr.cor_tot)} TPM &middot; ${esc(nr.ident_tot)} &middot; uniq ${(nr.unique_frac * 100).toFixed(0)}%</div>`).join('');
        } catch (err) { out.innerHTML = `<span class="note-line" style="color:var(--danger);">${esc(err.message)}</span>`; }
      };
      return;
    }

    if (isHml2) {
      host.innerHTML = '<span class="note-line">Loading HML-2 111-group TCGA + GTEx v8 profile (443 KB)...</span>';
      try {
        await loadHml2Full();
        const gm = CACHE.groupsMeta;
        const list = CACHE.hml2ByChr.get(r.chrom) || [];
        let best = null, bestOvl = 0, bestPri = 9;
        const pri = st => (st === 'provirus_2ltr' ? 0 : st === 'provirus_1ltr' ? 1 : st === 'internal_only' ? 2 : 5);
        for (let i = 0; i < list.length; i++) {
          const e = list[i];
          if (e.end < r.start || e.start > r.end) continue;
          const ovl = Math.min(e.end, r.end) - Math.max(e.start, r.start) + 1;
          const p = pri(e.struct);
          if (p < bestPri || (p === bestPri && ovl > bestOvl)) { best = e; bestOvl = ovl; bestPri = p; }
        }
        if (!best) {
          host.innerHTML = '<span class="note-line">Not indexed in the GRCh38 111-group recount3 HML-2 summary (short fragment or below primary interval filter).</span>';
          return;
        }
        const opt = { scale: 'log', sort: 'val', expandAll: false, tumLimit: 12, normLimit: 6, gtexLimit: 8 };
        const draw = () => {
          const cur = document.getElementById('rc3-sheet-host');
          if (!cur) return;
          cur.innerHTML = `<div class="note-line" style="font-size:11.5px;margin-bottom:4px;">Matched <span class="mono">${esc(best.id)}</span> (${fmtBp(best.bp)}, ${esc(formatStructLabel(best.struct, 'LTR/ERVK', 'HML-2'))}) &middot; <button type="button" class="act-link" id="rc3-open-tab">Open in Expression &amp; Exons &rarr;</button></div>` +
            render111ProfileHtml({ gm, medArr: best.loc.med, pctArr: best.loc.pct1, p90Arr: best.loc.p90, ...opt, prefix: 'sh' }) +
            `<div style="margin-top:8px;" id="rc3-sh-kid"><button type="button" class="btn btn-sm" id="rc3-sh-kid-btn">Compare 12-sample kidney dual-EM (2.4 MB)</button></div>`;
          cur.querySelectorAll('[data-ex-act^="sh:"]').forEach(btn => {
            btn.onclick = () => {
              const [, k, v] = btn.dataset.exAct.split(':');
              if (k === 'sort') opt.sort = v;
              else if (k === 'scale') opt.scale = v;
              else if (k === 'expand') opt.expandAll = v === '1';
              draw();
            };
          });
          const ot = document.getElementById('rc3-open-tab');
          if (ot) ot.onclick = () => {
            if (typeof closeSheet === 'function') closeSheet(false);
            switchTab('expr', true);
            window.initExprTab().then(() => {
              switchExprSub('features');
              const qEl = document.getElementById('ef-q');
              const cEl = document.getElementById('ef-cls');
              if (cEl) cEl.value = 'hml2';
              if (qEl) qEl.value = `${best.chrom}:${best.start}-${best.end}`;
              runExprFeatures();
            });
          };
          const kb = document.getElementById('rc3-sh-kid-btn');
          if (kb) kb.onclick = () => populateKidneyMatchBox('rc3-sh-kid', best.id, best.chrom, best.start, best.end);
          if (CACHE.kidney) populateKidneyMatchBox('rc3-sh-kid', best.id, best.chrom, best.start, best.end);
        };
        draw();
      } catch (err) {
        host.innerHTML = `<span class="note-line" style="color:var(--danger);">${esc(err.message)}</span>`;
      }
      return;
    }

    if (r.refGenome === 'Absent from GRCh38') {
      host.innerHTML = '<div class="svg-flat" style="font-size:12px;line-height:1.5;"><strong>Absent from GRCh38 recount3 coverage atlas.</strong> Non-reference insertions are not present in GRCh38, so standard GRCh38 TCGA/GTEx recount3 BigWigs do not quantify them directly.</div>';
      return;
    }

    // Non-HML-2 catalog records: infer relevant shard & offer 1-click load (auto-show if already cached)
    const part = (r.kind === 'lncrna' || r.kind === 'pseudogene' || r.kind === 'noncoding' || r.kind === 'mirna')
      ? 'genes'
      : (r.cat === 'line1' ? 'line' : (r.cat === 'alu' ? 'sine' : (r.cat === 'sva' ? 'sva_ple' : 'ltr')));
    const sizeHint = { genes: '~2.9 MB', ltr: '~8.9 MB', line: '~13.5 MB', sine: '~18.7 MB', sva_ple: '~0.2 MB' }[part];
    const renderNonHml2Match = async () => {
      host.innerHTML = `<span class="note-line">Loading ${part.toUpperCase()} recount3 feature index (${sizeHint}, cached)...</span>`;
      try {
        await loadFeaturePart(part);
        const gm = CACHE.groupsMeta, v = CACHE.vocab;
        const list = CACHE.featureByChr.get(part)?.get(r.chrom) || [];
        const ensgBase = String(r.ensg || x.ensg || '').split('.')[0];
        let best = null, bestOvl = 0;
        for (let i = 0; i < list.length; i++) {
          const row = list[i];
          if (ensgBase && part === 'genes' && String(row[2]).split('.')[0] === ensgBase) { best = row; break; }
          if (row[5] < r.start || row[4] > r.end) continue;
          const ovl = Math.min(row[5], r.end) - Math.max(row[4], r.start) + 1;
          if (ovl > bestOvl) { bestOvl = ovl; best = row; }
        }
        if (!best) {
          host.innerHTML = `<span class="note-line">No overlapping feature in the indexed ${part.toUpperCase()} recount3 atlas (elements with very low coverage across all 111 groups are retained only on Pax).</span>`;
          return;
        }
        const topG = best[17] >= 0 ? gm.groups[best[17]] : null;
        host.innerHTML = `<dl class="kv">
          <dt>Matched feature</dt><dd class="mono">${esc(best[2])} (${esc(v.subfamily[best[11]] || '')})</dd>
          <dt>Tier</dt><dd>${tierTagHtml(v.tier[best[16]])}</dd>
          <dt>Top TCGA tumor</dt><dd>${topG ? `<strong>${esc(topG.project)}</strong>: ${fmtTpm(decodeU16Tpm(best[18]))} TPM (${(best[19] / 2).toFixed(1)}% &gt;1)` : '—'}</dd>
          <dt>Max somatic / norm</dt><dd>${fmtTpm(decodeU16Tpm(best[20]))} / ${fmtTpm(decodeU16Tpm(best[21]))} TPM</dd>
          <dt>Testis / Pituitary</dt><dd>${fmtTpm(decodeU16Tpm(best[22]))} / ${fmtTpm(decodeU16Tpm(best[23]))} TPM</dd>
        </dl>
        <div class="link-bar" style="margin-top:6px;">
          <button type="button" class="btn btn-sm btn-primary" id="rc3-open-full-dr">Load 33 TCGA / 111-group profile &rarr;</button>
          <button type="button" class="act-link" id="rc3-jump-tab">Open in Expression &amp; Exons &rarr;</button>
        </div>`;
        document.getElementById('rc3-open-full-dr').onclick = () => openIndexedFeatureDrawer(best);
        document.getElementById('rc3-jump-tab').onclick = () => {
          if (typeof closeSheet === 'function') closeSheet(false);
          switchTab('expr', true);
          window.initExprTab().then(() => {
            switchExprSub('features');
            const cEl = document.getElementById('ef-cls');
            const qEl = document.getElementById('ef-q');
            if (cEl) cEl.value = part;
            if (qEl) qEl.value = `${r.chrom}:${r.start}-${r.end}`;
            onExprClassChange();
          });
        };
      } catch (err) {
        host.innerHTML = `<span class="note-line" style="color:var(--danger);">${esc(err.message)}</span>`;
      }
    };

    if (CACHE.featureShards.has(part)) {
      renderNonHml2Match();
    } else {
      const tandemNote = (r.kind === 'tandem_herv' && x.expr_rc3)
        ? `<p class="note-line" style="margin:0 0 6px;">Tandem cross-link available above; click below for full indexed ${part.toUpperCase()} summary and per-group TCGA/GTEx lookup.</p>`
        : '';
      host.innerHTML = `${tandemNote}<div class="link-bar">
        <button type="button" class="btn btn-sm" id="rc3-load-btn">Load recount3 GTEx + TCGA summary (${sizeHint}, once)</button>
        <span class="sep-dot">&middot;</span>
        <button type="button" class="act-link" id="rc3-tab-btn">Open Expression &amp; Exons tab &rarr;</button>
      </div>`;
      document.getElementById('rc3-load-btn').onclick = renderNonHml2Match;
      document.getElementById('rc3-tab-btn').onclick = () => {
        if (typeof closeSheet === 'function') closeSheet(false);
        switchTab('expr', true);
      };
    }
  };

  // --- TAB: EXPRESSION & EXONS ---
  let _pendingExprParams = null;
  let _applyingExprParams = false;

  function notifyExprUrlChange() {
    if (_applyingExprParams || !STATE.exprInited) return;
    const panel = document.getElementById('tab-expr');
    if (panel && panel.classList.contains('active') && typeof window.syncUrlState === 'function') {
      window.syncUrlState(false);
    }
  }

  function setExprExportEnabled(ok) {
    const btn = document.getElementById('ef-export');
    if (btn) btn.disabled = !ok;
  }

  function bindRowClickKey(tr) {
    tr.addEventListener('keydown', ev => {
      if (ev.key !== 'Enter' && ev.key !== ' ') return;
      if (ev.target && ev.target !== tr && (ev.target.tagName === 'BUTTON' || ev.target.tagName === 'A' || ev.target.tagName === 'INPUT')) return;
      ev.preventDefault();
      tr.click();
    });
  }

  function describeExprFilters(sub) {
    const parts = [];
    const add = (k, v) => { if (v !== '' && v != null && v !== false) parts.push(`${k}=${v}`); };
    if (sub === 'features') {
      const cls = STATE.feat.cls || 'hml2';
      add('cls', cls);
      if (cls === 'ltr') {
        const cv = document.getElementById('ef-clade')?.value;
        add('clade', cv === '__TRUE_HERV__' ? 'true_herv_only' : (cv === '__MALR__' ? 'ervl_malr_only' : cv));
      }
      add('tier', document.getElementById('ef-tier')?.value);
      const grpVal = document.getElementById('ef-grp')?.value;
      add('grp', grpVal);
      add('top', document.getElementById('ef-top')?.value);
      if (grpVal) {
        add('min_gtpm', document.getElementById('ef-min-gtpm')?.value);
        add('min_gpct', document.getElementById('ef-min-gpct')?.value);
      }
      add('min_tum', document.getElementById('ef-min-tum')?.value);
      add('max_som', document.getElementById('ef-max-som')?.value);
      const fl = [['ef-f-exon', 'exon'], ['ef-f-tss', 'tss'], ['ef-f-cds', 'cds'], ['ef-f-junc', 'junc'], ['ef-f-cass', 'cass']]
        .filter(([id]) => !(id === 'ef-f-tss' && cls === 'hml2') && document.getElementById(id)?.checked).map(([, n]) => n);
      if (fl.length) add('flags', fl.join(','));
      add('sort', document.getElementById('ef-sort')?.value);
      add('q', (document.getElementById('ef-q')?.value || '').trim());
    } else if (sub === 'exonized') {
      add('q', (document.getElementById('ex-q')?.value || '').trim());
      const tc = document.getElementById('ex-tecls')?.value;
      add('tecls', tc === 'LTR_HERV' ? 'true_herv_only' : (tc === 'LTR_MALR' ? 'ervl_malr_only' : tc));
      add('code', document.getElementById('ex-code')?.value);
      add('role', document.getElementById('ex-role')?.value);
      add('orient', document.getElementById('ex-orient')?.value);
      add('min_frac', document.getElementById('ex-min-frac')?.value);
      if (document.getElementById('ex-tss')?.checked) add('tss', '1');
    } else if (sub === 'splicing') {
      add('ds', STATE.spl.ds);
      add('tier', document.getElementById('sp-tier')?.value);
      add('ev', document.getElementById('sp-ev')?.value);
      add('cancer', document.getElementById('sp-cancer')?.value);
      add('cls', document.getElementById('sp-cls')?.value);
      add('clade', document.getElementById('sp-clade')?.value);
      add('ann', document.getElementById('sp-ann')?.value);
      if (document.getElementById('sp-inframe')?.checked) add('inframe', '1');
      add('min_tum', document.getElementById('sp-min-tum')?.value);
      add('max_som', document.getElementById('sp-max-som')?.value);
      add('q', (document.getElementById('sp-q')?.value || '').trim());
    } else if (sub === 'kidney') {
      add('mode', STATE.kid.mode);
      add('clade', document.getElementById('kd-clade')?.value);
      add('oc', document.getElementById('kd-oc')?.value);
      add('ident', document.getElementById('kd-ident')?.value);
      add('dual', document.getElementById('kd-dual')?.value);
      add('sort', document.getElementById('kd-sort')?.value);
      add('q', (document.getElementById('kd-q')?.value || '').trim());
    } else if (sub === 'shards') {
      const ds = STATE.shards.ds;
      add('ds', ds);
      if (ds === 'herv' || ds === 'te') add('chrom', STATE.shards.chrom);
      const sVal = (document.getElementById('sh-s')?.value || '').trim();
      const eVal = (document.getElementById('sh-e')?.value || '').trim();
      if (sVal !== '') add('start', sVal);
      if (eVal !== '') add('end', eVal);
      if (ds === 'herv') {
        add('clade', document.getElementById('sh-clade')?.value);
        add('struct', document.getElementById('sh-struct')?.value);
      } else if (ds === 'te') {
        const teEl = document.getElementById('sh-tecls');
        const teRaw = teEl ? teEl.value : '';
        if (teRaw !== '') {
          const teIdx = parseInt(teRaw, 10);
          const teLbl = (CACHE.teVocab && CACHE.teVocab.classes && CACHE.teVocab.classes[teIdx]) || teEl.selectedOptions?.[0]?.text || teRaw;
          add('rm_class', teLbl);
        }
      } else if (ds === 'hml2') {
        add('pcls', document.getElementById('sh-pcls')?.value);
      } else if (ds === 'nhrep') {
        add('mech', document.getElementById('sh-nhmech')?.value);
        add('cls', document.getElementById('sh-nhcls')?.value);
        const minN = parseInt(document.getElementById('sh-nhn')?.value, 10) || 1;
        if (minN > 1) add('min_copies', minN);
        const minDl = parseInt(document.getElementById('sh-nhdl')?.value, 10) || 0;
        if (minDl > 0) add('min_abs_dl', minDl);
        const polyEl = document.getElementById('sh-nhpoly');
        if (polyEl) add('poly_only', polyEl.checked ? '1' : '0');
        if (document.getElementById('sh-nhnosd')?.checked) add('exclude_segdup', '1');
      } else if (ds === 'nonref') {
        add('cls', document.getElementById('sh-nrcls')?.value);
      }
      add('q', (document.getElementById('sh-q')?.value || '').trim());
    }
    return parts.join('; ') || 'none (default)';
  }

  window.getExprUrlParams = function () {
    const out = [];
    if (!STATE.exprInited) return out;
    const sub = STATE.exprSub || 'features';
    if (sub !== 'features') out.push(['sub', sub]);
    const push = (k, v) => { if (v !== '' && v != null && v !== false) out.push([k, String(v)]); };
    if (sub === 'features') {
      const cls = document.getElementById('ef-cls')?.value || 'hml2';
      if (cls !== 'hml2') push('cls', cls);
      if (cls === 'ltr') push('clade', document.getElementById('ef-clade')?.value || '');
      push('tier', document.getElementById('ef-tier')?.value || '');
      const grp = document.getElementById('ef-grp')?.value || '';
      push('grp', grp);
      push('top', document.getElementById('ef-top')?.value || '');
      if (grp !== '') {
        push('gt', (document.getElementById('ef-min-gtpm')?.value || '').trim());
        push('gp', (document.getElementById('ef-min-gpct')?.value || '').trim());
      }
      push('mt', (document.getElementById('ef-min-tum')?.value || '').trim());
      push('ms', (document.getElementById('ef-max-som')?.value || '').trim());
      const fl = [['ef-f-exon', 'exon'], ['ef-f-tss', 'tss'], ['ef-f-cds', 'cds'], ['ef-f-junc', 'junc'], ['ef-f-cass', 'cass']]
        .filter(([id]) => document.getElementById(id)?.checked).map(([, n]) => n);
      if (fl.length) push('f', fl.join(','));
      const sort = document.getElementById('ef-sort')?.value || 'max_tum:-1';
      if (sort !== 'max_tum:-1') push('sort', sort);
      push('q', (document.getElementById('ef-q')?.value || '').trim());
      if (STATE.feat.page > 1) push('p', STATE.feat.page);
    } else if (sub === 'exonized') {
      push('q', (document.getElementById('ex-q')?.value || '').trim());
      push('tecls', document.getElementById('ex-tecls')?.value || '');
      push('code', document.getElementById('ex-code')?.value || '');
      push('role', document.getElementById('ex-role')?.value || '');
      push('orient', document.getElementById('ex-orient')?.value || '');
      if (document.getElementById('ex-tss')?.checked) push('tss', '1');
      push('mf', (document.getElementById('ex-min-frac')?.value || '').trim());
      if (STATE.exon.page > 1) push('p', STATE.exon.page);
    } else if (sub === 'splicing') {
      if (STATE.spl.ds && STATE.spl.ds !== 'retro') push('ds', STATE.spl.ds);
      push('tier', document.getElementById('sp-tier')?.value || '');
      if (STATE.spl.ds !== 'cassette') push('ev', document.getElementById('sp-ev')?.value || '');
      push('can', document.getElementById('sp-cancer')?.value || '');
      if (STATE.spl.ds !== 'nonte') {
        push('scls', document.getElementById('sp-cls')?.value || '');
        push('clade', document.getElementById('sp-clade')?.value || '');
      }
      push('ann', document.getElementById('sp-ann')?.value || '');
      if (STATE.spl.ds === 'cassette' && document.getElementById('sp-inframe')?.checked) push('inf', '1');
      push('mt', (document.getElementById('sp-min-tum')?.value || '').trim());
      if (STATE.spl.ds !== 'cassette') push('ms', (document.getElementById('sp-max-som')?.value || '').trim());
      push('q', (document.getElementById('sp-q')?.value || '').trim());
      if (STATE.spl.page > 1) push('p', STATE.spl.page);
    } else if (sub === 'kidney') {
      if (STATE.kid.mode && STATE.kid.mode !== 'herv') push('km', STATE.kid.mode);
      push('clade', document.getElementById('kd-clade')?.value || '');
      if (STATE.kid.mode === 'herv') {
        push('oc', document.getElementById('kd-oc')?.value || '');
        push('dual', document.getElementById('kd-dual')?.value || '');
      }
      push('ident', document.getElementById('kd-ident')?.value || '');
      const sort = document.getElementById('kd-sort')?.value || 'med_tot:-1';
      if (sort !== 'med_tot:-1') push('sort', sort);
      push('q', (document.getElementById('kd-q')?.value || '').trim());
      if (STATE.kid.page > 1) push('p', STATE.kid.page);
    }
    return out;
  };

  async function applyExprParamsNow(params) {
    if (!params) return;
    _applyingExprParams = true;
    const setVal = (id, v) => {
      const el = document.getElementById(id);
      if (!el) return;
      if (el.tagName === 'SELECT') {
        el.value = (v === '' || [...el.options].some(o => o.value === v && !o.disabled)) ? v : '';
      } else {
        el.value = v;
      }
    };
    const targetPage = Math.max(1, parseInt(params.get('p') || '1', 10) || 1);
    try {
      const rawSub = params.get('sub') || 'features';
      const sub = ['features', 'exonized', 'splicing', 'kidney'].includes(rawSub) ? rawSub : 'features';
      if (sub === 'features') {
        const clsEl = document.getElementById('ef-cls');
        const cls = params.get('cls') || 'hml2';
        if (clsEl && [...clsEl.options].some(o => o.value === cls)) clsEl.value = cls;
        setVal('ef-clade', cls === 'ltr' ? (params.get('clade') || '') : '');
        setVal('ef-tier', params.get('tier') || '');
        setVal('ef-top', params.get('top') || '');
        setVal('ef-q', params.get('q') || '');
        setVal('ef-min-tum', params.get('mt') || '');
        setVal('ef-max-som', params.get('ms') || '');
        const fSet = new Set((params.get('f') || '').split(',').map(s => s.trim()).filter(Boolean));
        [['ef-f-exon', 'exon'], ['ef-f-tss', 'tss'], ['ef-f-cds', 'cds'], ['ef-f-junc', 'junc'], ['ef-f-cass', 'cass']].forEach(([id, n]) => {
          const cb = document.getElementById(id);
          if (cb) cb.checked = fSet.has(n);
        });
        const grpEl = document.getElementById('ef-grp');
        const grpVal = params.get('grp') ?? '';
        if (grpEl && (grpVal === '' || [...grpEl.options].some(o => o.value === grpVal))) grpEl.value = grpVal;
        if (grpVal !== '') {
          STATE.feat.activeGid = parseInt(grpVal, 10);
          document.getElementById('ef-gtpm-wrap').style.display = '';
          document.getElementById('ef-gpct-wrap').style.display = '';
          document.getElementById('ef-sort-grp').disabled = false;
          document.getElementById('ef-sort-gpct').disabled = false;
          setVal('ef-min-gtpm', params.get('gt') || '');
          setVal('ef-min-gpct', params.get('gp') || '');
        } else {
          STATE.feat.activeGid = null;
          STATE.feat.activeBin = null;
          STATE.feat.activeBinGid = null;
          document.getElementById('ef-gtpm-wrap').style.display = 'none';
          document.getElementById('ef-gpct-wrap').style.display = 'none';
          document.getElementById('ef-sort-grp').disabled = true;
          document.getElementById('ef-sort-gpct').disabled = true;
          setVal('ef-min-gtpm', '');
          setVal('ef-min-gpct', '');
        }
        const sortEl = document.getElementById('ef-sort');
        const sortVal = params.get('sort') || (grpVal !== '' ? 'grp:-1' : 'max_tum:-1');
        if (sortEl && [...sortEl.options].some(o => o.value === sortVal && !o.disabled)) sortEl.value = sortVal;
        else if (sortEl) sortEl.value = 'max_tum:-1';
        switchExprSub('features', true);
        await onExprClassChange(targetPage);
      } else if (sub === 'exonized') {
        setVal('ex-q', params.get('q') || '');
        setVal('ex-tecls', params.get('tecls') || '');
        setVal('ex-code', params.get('code') || '');
        setVal('ex-role', params.get('role') || '');
        setVal('ex-orient', params.get('orient') || '');
        setVal('ex-min-frac', params.get('mf') || '');
        const tssCb = document.getElementById('ex-tss');
        if (tssCb) tssCb.checked = params.get('tss') === '1';
        switchExprSub('exonized', true);
        await runExonized(targetPage);
      } else if (sub === 'splicing') {
        const rawDs = params.get('ds') || 'retro';
        const ds = ['retro', 'nonte', 'cassette'].includes(rawDs) ? rawDs : 'retro';
        STATE.spl.ds = ds;
        document.querySelectorAll('[data-spl-ds]').forEach(b => b.classList.toggle('btn-primary', b.dataset.splDs === ds));
        setVal('sp-tier', params.get('tier') || '');
        setVal('sp-cancer', params.get('can') || '');
        setVal('sp-cls', params.get('scls') || '');
        setVal('sp-clade', params.get('clade') || '');
        setVal('sp-ann', params.get('ann') || '');
        setVal('sp-min-tum', params.get('mt') || '');
        setVal('sp-max-som', params.get('ms') || '');
        setVal('sp-q', params.get('q') || '');
        const infCb = document.getElementById('sp-inframe');
        if (infCb) infCb.checked = params.get('inf') === '1';
        switchExprSub('splicing', true);
        // Load dataset and populate sp-ev options before applying ev param
        if (!CACHE.splicing.has(ds)) {
          setStatus('sp-status', `Loading ${ds} splicing dataset...`);
          try { await loadSplicing(ds); } catch (err) { setStatus('sp-status', `Error: ${err.message}`, true); return; }
        }
        if (ds !== 'cassette' && CACHE.splicing.has(ds)) {
          const src = CACHE.splicing.get(ds).rows;
          const evIdx = ds === 'retro' ? 7 : 6;
          const evs = [...new Set(src.map(r => r[evIdx]))].sort();
          const sel = document.getElementById('sp-ev');
          if (sel) sel.innerHTML = '<option value="">All events</option>' + evs.map(e => `<option value="${esc(e)}">${esc(e)}</option>`).join('');
          setVal('sp-ev', params.get('ev') || '');
        }
        await runSplicing(targetPage, false);
      } else if (sub === 'kidney') {
        const rawKm = params.get('km') || 'herv';
        const km = ['herv', 'nonref'].includes(rawKm) ? rawKm : 'herv';
        STATE.kid.mode = km;
        document.querySelectorAll('[data-kid-mode]').forEach(b => b.classList.toggle('btn-primary', b.dataset.kidMode === km));
        setVal('kd-clade', params.get('clade') || '');
        setVal('kd-oc', params.get('oc') || '');
        setVal('kd-ident', params.get('ident') || '');
        setVal('kd-dual', params.get('dual') || '');
        const kSort = params.get('sort') || 'med_tot:-1';
        setVal('kd-sort', kSort);
        if (!document.getElementById('kd-sort')?.value) setVal('kd-sort', 'med_tot:-1');
        setVal('kd-q', params.get('q') || '');
        switchExprSub('kidney', true);
        await runKidney(targetPage);
      }
    } finally {
      _applyingExprParams = false;
      notifyExprUrlChange();
    }
  }

  window.setPendingExprParams = function (params) {
    _pendingExprParams = params;
    if (STATE.exprInited) {
      const p = _pendingExprParams;
      _pendingExprParams = null;
      applyExprParamsNow(p);
    }
  };

  window.initExprTab = async function () {
    const root = document.getElementById('tab-expr');
    if (!root) return;
    if (STATE.exprInited) {
      if (_pendingExprParams) {
        const p = _pendingExprParams;
        _pendingExprParams = null;
        await applyExprParamsNow(p);
      }
      return;
    }
    STATE.exprInited = true;
    const wantSub = _pendingExprParams?.get('sub') || 'features';
    const wantCls = _pendingExprParams?.get('cls') || 'hml2';
    if (wantSub === 'features' && wantCls === 'hml2') {
      loadHml2Full().catch(() => {});
    } else if (wantSub === 'splicing') {
      const wantDs = _pendingExprParams?.get('ds') || 'retro';
      if (['retro', 'nonte', 'cassette'].includes(wantDs)) loadSplicing(wantDs).catch(() => {});
    } else if (wantSub === 'kidney') {
      loadKidney().catch(() => {});
    }
    const { gm, vocab } = await loadGroupsAndVocab();
    const nGtex = gm.groups.filter(g => g.source === 'gtex').length;
    const nTum = gm.groups.filter(g => g.source === 'tcga_tumor').length;
    const nNorm = gm.groups.filter(g => g.source === 'tcga_normal').length;

    const grpOpts = [
      '<option value="">All groups (summary columns)</option>',
      `<optgroup label="TCGA Tumor (${nTum})">${gm.groups.filter(g => g.source === 'tcga_tumor').map(g => `<option value="${g.id}">${esc(g.project)} — Tumor (n=${g.n_ok})${g.exclude_from_default_cs_tier ? ' [QC 2.83×]' : ''}</option>`).join('')}</optgroup>`,
      `<optgroup label="TCGA Matched Normal (${nNorm})">${gm.groups.filter(g => g.source === 'tcga_normal').map(g => `<option value="${g.id}">${esc(g.project)} — Normal (n=${g.n_ok})</option>`).join('')}</optgroup>`,
      `<optgroup label="GTEx v8 (${nGtex})">${gm.groups.filter(g => g.source === 'gtex').map(g => `<option value="${g.id}">${esc(g.label)} (n=${g.n_ok})</option>`).join('')}</optgroup>`,
    ].join('');

    const tumOpts = '<option value="">Any TCGA cancer</option>' +
      gm.groups.filter(g => g.source === 'tcga_tumor').map(g => `<option value="${g.id}">${esc(g.project)}${g.exclude_from_default_cs_tier ? ' (excl. tier)' : ''}</option>`).join('');

    const cladeOpts = '<option value="">All LTR / HERV clades</option>' +
      '<option value="__TRUE_HERV__">True HERVs only (ERV1 / ERVK / ERVL)</option>' +
      '<option value="__MALR__">ERVL-MaLR only (non-autonomous)</option>' +
      HERV_CLADES_ORDER.filter(c => vocab.clade.includes(c)).map(c => `<option value="${esc(c)}">${esc(c === 'ERVL-MaLR' ? 'ERVL-MaLR (non-autonomous)' : c)}</option>`).join('');

    const tierOpts = '<option value="">All tiers</option>' +
      vocab.tier.map(t => `<option value="${esc(t)}">${esc(formatTierLabel(t))}</option>`).join('');

    const codeRoleOpts = '<option value="">All coding roles</option>' +
      vocab.coding_role.map(c => `<option value="${esc(c)}">${esc(formatCodingRole(c))}</option>`).join('');
    const exonRoleOpts = '<option value="">All exon roles</option>' +
      vocab.exon_role.map(c => `<option value="${esc(c)}">${esc(formatExonRole(c))}</option>`).join('');

    const kidCladeOpts = '<option value="">All HERV clades</option>' +
      HERV_CLADES_ORDER.map(c => `<option value="${esc(c)}">${esc(c)}</option>`).join('');
    const kidOcOpts = '<option value="">All overlap classes</option>' +
      Object.keys(OVERLAP_META).map(k => `<option value="${esc(k)}">${esc(OVERLAP_META[k].label)}</option>`).join('');

    const tumCodeOpts = '<option value="">Any top cancer</option>' +
      gm.groups.filter(g => g.source === 'tcga_tumor').map(g => `<option value="${esc(g.project)}">${esc(g.project)}</option>`).join('');

    root.innerHTML = `<div class="page-full">
      <h1>Expression, exonization &amp; cancer splicing</h1>
      <p class="lead"><strong>${nTum} TCGA tumors</strong>, <strong>${nNorm} TCGA matched normals</strong>, and <strong>${nGtex} GTEx v8 tissues</strong> (${gm.n_samples_total_ok.toLocaleString()} samples; ${gm.n_features_indexed.toLocaleString()} indexed retrotransposons and GENCODE v50 genes) from <code>recount3</code>.</p>

      <div class="view-tabs" id="expr-sub-tabs" style="margin-bottom:10px;">
        <button type="button" class="view-tab active" data-esub="features">GTEx + TCGA (recount3)</button>
        <button type="button" class="view-tab" data-esub="exonized">Exonized TEs (417,814)</button>
        <button type="button" class="view-tab" data-esub="splicing">Cancer Splicing</button>
        <div class="view-tab-right">
          <details class="inline-menu" id="expr-methods-menu">
            <summary>Methods &amp; QC &#9662;</summary>
            <div class="inline-menu-pop right" style="width:360px;padding:10px 12px;font-size:11.8px;line-height:1.48;color:var(--ink);white-space:normal;">
              <p style="margin:0 0 6px;"><strong>recount3:</strong> STAR coverage depth normalized to TPM over GENCODE v50 primary genes + non-exonic stitched HERV/LTRs (coverage TPM, not EM). DNA repeats excluded.</p>
              <p style="margin:0 0 6px;"><strong>Cohort QC:</strong> <code>LAML</code> (no bone-marrow normal in GTEx v8; 2.83&times; non-exonic retro/gene ratio) is excluded from default cancer-specificity tiers but selectable directly. <code>ESCA</code>/<code>OV</code>/<code>STAD</code> use 75-bp reads (vs. ~48&ndash;50 bp in most other TCGA cohorts).</p>
              <p style="margin:0 0 6px;"><strong>Kidney medulla vs. cortex dual-EM (n=12):</strong> 12 public kidney RNA-seq runs (PRJNA638927, PRJNA878298; STAR 2.7.11b + <code>telescope_fast</code>): <button type="button" class="act-link" id="btn-open-kidney-sub">Open table &rarr;</button></p>
              <p style="margin:0;color:var(--muted);">Raw dbGaP GTEx/TCGA BAMs (for repeat-aware EM on non-reference insertions) are not included under Pax Tier 1 HPC policy.</p>
            </div>
          </details>
        </div>
      </div>

      <!-- Sub-view 1: recount3 Features -->
      <div id="esub-features">
        <div class="cond-bar ex-filters">
          <label style="flex:1 1 200px;min-width:170px;">Search <input id="ef-q" type="text" placeholder="ID, gene, subfamily, chr:start-end" style="width:100%;" /></label>
          <label>Class
            <select id="ef-cls">
              <option value="hml2">HML-2 (1,259, instant)</option>
              <option value="ltr">LTR / HERVs (246,344)</option>
              <option value="line">LINE (359,051)</option>
              <option value="sine">SINE (496,085)</option>
              <option value="sva_ple">Retroposon / SVA &amp; PLE (3,889)</option>
              <option value="genes">GENCODE v50 Genes (72,018)</option>
            </select>
          </label>
          <label id="ef-clade-wrap" style="display:none;">LTR / HERV clade <select id="ef-clade">${cladeOpts}</select></label>
          <label>Tier <select id="ef-tier">${tierOpts}</select></label>
          <label>Specific group (111) <select id="ef-grp">${grpOpts}</select></label>
          <label>Top TCGA cancer <select id="ef-top">${tumOpts}</select></label>
          <label id="ef-gtpm-wrap" style="display:none;">Min grp TPM <input id="ef-min-gtpm" type="number" step="0.1" min="0" placeholder="0" style="width:74px;" /></label>
          <label id="ef-gpct-wrap" style="display:none;">Min %&gt;1 <input id="ef-min-gpct" type="number" step="5" min="0" max="100" placeholder="0" style="width:66px;" /></label>
          <label>Min tumor TPM <input id="ef-min-tum" type="number" step="0.1" min="0" placeholder="0" style="width:74px;" /></label>
          <label>Max somatic TPM <input id="ef-max-som" type="number" step="0.1" min="0" placeholder="any" style="width:74px;" /></label>
          <label>Sort
            <select id="ef-sort">
              <option value="max_tum:-1">Top TCGA tumor TPM</option>
              <option value="grp:-1" id="ef-sort-grp" disabled>Selected group TPM</option>
              <option value="grp_pct:-1" id="ef-sort-gpct" disabled>Selected group %&gt;1 TPM</option>
              <option value="testis:-1">Testis TPM</option>
              <option value="max_som:-1">Max GTEx somatic TPM</option>
              <option value="ratio:-1">Tumor / somatic ratio</option>
              <option value="pos:1">Genomic order</option>
            </select>
          </label>
          <div class="ex-checks">
            <label><input type="checkbox" id="ef-f-exon" /> Contains an annotated exon</label>
            <label class="ef-idx-only"><input type="checkbox" id="ef-f-tss" /> Overlaps a transcript TSS</label>
            <label class="ef-idx-only"><input type="checkbox" id="ef-f-cds" /> Coding exon (CDS)</label>
            <label class="ef-idx-only"><input type="checkbox" id="ef-f-junc" /> Cancer-specific junction</label>
            <label class="ef-idx-only"><input type="checkbox" id="ef-f-cass" /> Cancer-specific cassette</label>
          </div>
          <button type="button" class="btn btn-sm btn-primary" id="ef-apply">Apply</button>
          <button type="button" class="btn btn-sm" id="ef-reset">Reset</button>
          <button type="button" class="act-link" id="ef-export">Export TSV</button>
        </div>
        <div id="ef-status" class="note-line" style="margin:4px 0 8px;"></div>
        <div class="table-wrap">
          <table>
            <thead id="ef-thead"></thead>
            <tbody id="ef-tbody"></tbody>
          </table>
        </div>
        <div class="pager" id="ef-pager"></div>
      </div>

      <!-- Sub-view 2: Exonized TEs -->
      <div id="esub-exonized" style="display:none;">
        <div class="cond-bar ex-filters">
          <label>Search gene / ENSG / ENST / TE <input id="ex-q" type="text" placeholder="e.g. PCAT14, LTR5_Hs, HERVH, L1PA2..." style="width:250px;" /></label>
          <label>TE class
            <select id="ex-tecls">
              <option value="">Any TE</option>
              <option value="LTR">All LTR / HERV</option>
              <option value="LTR_HERV">True HERV only (ERV1/ERVK/ERVL)</option>
              <option value="LTR_MALR">ERVL-MaLR (non-autonomous)</option>
              <option value="LINE">LINE</option>
              <option value="SINE">SINE</option>
              <option value="Retroposon">Retroposon (SVA)</option>
              <option value="PLE">PLE</option>
            </select>
          </label>
          <label>Coding role <select id="ex-code">${codeRoleOpts}</select></label>
          <label>Exon role <select id="ex-role">${exonRoleOpts}</select></label>
          <label>Orientation
            <select id="ex-orient">
              <option value="">Any</option>
              <option value="1">Sense (same strand)</option>
              <option value="0">Antisense</option>
            </select>
          </label>
          <label>Min % exon <input id="ex-min-frac" type="number" min="0" max="100" step="5" placeholder="0" style="width:68px;" /></label>
          <label><input type="checkbox" id="ex-tss" /> Exact TSS only</label>
          <button type="button" class="btn btn-sm btn-primary" id="ex-apply">Apply</button>
          <button type="button" class="act-link" id="ex-export">Export TSV</button>
        </div>
        <div id="ex-status" class="note-line" style="margin:4px 0 8px;"></div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Gene &amp; biotype</th><th>Exon coords (GRCh38)</th><th>% of exon covered</th><th>Exon / Coding role</th><th>Orient &amp; TSS</th><th>Transcripts (ENST)</th><th>TE locus</th></tr></thead>
            <tbody id="ex-tbody"></tbody>
          </table>
        </div>
        <div class="pager" id="ex-pager"></div>
      </div>

      <!-- Sub-view 3: Cancer Splicing -->
      <div id="esub-splicing" style="display:none;">
        <div class="cond-bar ex-filters">
          <div style="display:flex;gap:6px;flex-wrap:wrap;width:100%;margin-bottom:4px;">
            <button type="button" class="btn btn-sm btn-primary" data-spl-ds="retro">Retrotransposon junctions (65,221)</button>
            <button type="button" class="btn btn-sm" data-spl-ds="nonte">Non-TE novel junctions (50,564)</button>
            <button type="button" class="btn btn-sm" data-spl-ds="cassette">Retro cassette exons (14,669)</button>
          </div>
          <label>Tier
            <select id="sp-tier">
              <option value="">All tiers</option>
              <option value="CANCER_SPECIFIC_STRICT">Cancer-specific strict</option>
              <option value="CANCER_TESTIS_OR_PITUITARY">Cancer-testis / pituitary</option>
              <option value="CANCER_ENRICHED">Cancer-enriched</option>
            </select>
          </label>
          <label id="sp-ev-wrap">Event <select id="sp-ev"><option value="">All events</option></select></label>
          <label>Top cancer <select id="sp-cancer">${tumCodeOpts}</select></label>
          <label class="sp-te-only">TE class
            <select id="sp-cls">
              <option value="">All</option>
              <option value="LTR">LTR</option>
              <option value="LINE">LINE</option>
              <option value="SINE">SINE</option>
              <option value="Retroposon">Retroposon</option>
              <option value="PLE">PLE</option>
            </select>
          </label>
          <label class="sp-te-only">HERV clade <select id="sp-clade">${cladeOpts}</select></label>
          <label>GCv50
            <select id="sp-ann">
              <option value="">All</option>
              <option value="0">Novel only</option>
              <option value="1">Annotated only</option>
            </select>
          </label>
          <label id="sp-inf-wrap" style="display:none;"><input type="checkbox" id="sp-inframe" /> In-frame only</label>
          <label>Min tumors &ge;3 <input id="sp-min-tum" type="number" min="0" placeholder="0" style="width:72px;" /></label>
          <label id="sp-som-wrap">Max somatic &ge;3 <input id="sp-max-som" type="number" min="0" placeholder="any" style="width:72px;" /></label>
          <label>Search <input id="sp-q" type="text" placeholder="Gene, repeat, ENST, chr:start-end" style="width:200px;" /></label>
          <button type="button" class="btn btn-sm btn-primary" id="sp-apply">Apply</button>
          <button type="button" class="act-link" id="sp-export">Export TSV</button>
        </div>
        <div id="sp-status" class="note-line" style="margin:4px 0 8px;"></div>
        <div class="table-wrap">
          <table>
            <thead id="sp-thead"></thead>
            <tbody id="sp-tbody"></tbody>
          </table>
        </div>
        <div class="pager" id="sp-pager"></div>
      </div>

      <!-- Sub-view 4: Kidney Dual-EM -->
      <div id="esub-kidney" style="display:none;">
        <div class="cond-bar ex-filters">
          <div style="display:flex;gap:6px;flex-wrap:wrap;width:100%;margin-bottom:4px;">
            <button type="button" class="btn btn-sm btn-primary" data-kid-mode="herv">Reference HERV/LTRs &ge;100 bp (35,847)</button>
            <button type="button" class="btn btn-sm" data-kid-mode="nonref">Non-reference HERVs (51)</button>
            <span id="kd-summary-note" class="note-line" style="margin-left:auto;"></span>
          </div>
          <label>HERV clade <select id="kd-clade">${kidCladeOpts}</select></label>
          <label class="kd-ref-only">Overlap class <select id="kd-oc">${kidOcOpts}</select></label>
          <label>Identifiability
            <select id="kd-ident">
              <option value="">All</option>
              <option value="UNIQUE_DOMINANT">UNIQUE_DOMINANT</option>
              <option value="ANCHORED">ANCHORED</option>
              <option value="SNP_ANCHORED">SNP_ANCHORED</option>
              <option value="WEAKLY_ANCHORED">WEAKLY_ANCHORED</option>
              <option value="UNIDENTIFIABLE">UNIDENTIFIABLE</option>
              <option value="ZERO_ASSIGNED">ZERO_ASSIGNED</option>
            </select>
          </label>
          <label class="kd-ref-only">Dual-cohort
            <select id="kd-dual">
              <option value="">All</option>
              <option value="med_fc1">Both cohorts med &gt; cor (log2FC &ge; 1)</option>
              <option value="med_any">Both cohorts med &gt; cor (any FC)</option>
              <option value="cor_fc1">Both cohorts cor &gt; med (log2FC &le; -1)</option>
              <option value="cor_any">Both cohorts cor &gt; med (any FC)</option>
            </select>
          </label>
          <label>Sort
            <select id="kd-sort">
              <option value="med_tot:-1">Primary Medulla TPM</option>
              <option value="cor_tot:-1">Primary Cortex TPM</option>
              <option value="l2fc:-1">log2FC (Med / Cor)</option>
              <option value="l2fc:1">log2FC (Cor / Med)</option>
              <option value="cnt:-1">Total EM count</option>
              <option value="rc3:-1" class="kd-ref-only">recount3 GTEx Medulla TPM</option>
            </select>
          </label>
          <label>Search <input id="kd-q" type="text" placeholder="Locus, alias, gene, band, chr:start-end" style="width:210px;" /></label>
          <button type="button" class="btn btn-sm btn-primary" id="kd-apply">Apply</button>
          <button type="button" class="act-link" id="kd-export">Export TSV</button>
        </div>
        <div id="kd-status" class="note-line" style="margin:4px 0 8px;"></div>
        <div class="table-wrap">
          <table>
            <thead id="kd-thead"></thead>
            <tbody id="kd-tbody"></tbody>
          </table>
        </div>
        <div class="pager" id="kd-pager"></div>
      </div>
    </div>`;

    // Wire sub-tab switching
    root.querySelectorAll('#expr-sub-tabs .view-tab').forEach(btn => {
      btn.onclick = () => switchExprSub(btn.dataset.esub);
    });
    const kidOpenBtn = document.getElementById('btn-open-kidney-sub');
    if (kidOpenBtn) kidOpenBtn.onclick = () => {
      document.getElementById('expr-methods-menu')?.removeAttribute('open');
      switchExprSub('kidney');
    };

    // Wire sub-view 1 controls
    document.getElementById('ef-cls').onchange = () => onExprClassChange(1);
    document.getElementById('ef-grp').onchange = onExprGroupChange;
    document.getElementById('ef-apply').onclick = () => runExprFeatures(1);
    document.getElementById('ef-sort').onchange = () => runExprFeatures(1);
    document.getElementById('ef-q').onkeydown = e => { if (e.key === 'Enter') runExprFeatures(1); };
    ['ef-clade', 'ef-tier', 'ef-top', 'ef-f-exon', 'ef-f-tss', 'ef-f-cds', 'ef-f-junc', 'ef-f-cass'].forEach(id => {
      document.getElementById(id).onchange = () => runExprFeatures(1);
    });
    document.getElementById('ef-reset').onclick = () => {
      document.getElementById('ef-clade').value = '';
      document.getElementById('ef-tier').value = '';
      document.getElementById('ef-grp').value = '';
      document.getElementById('ef-top').value = '';
      document.getElementById('ef-min-gtpm').value = '';
      document.getElementById('ef-min-gpct').value = '';
      document.getElementById('ef-min-tum').value = '';
      document.getElementById('ef-max-som').value = '';
      document.getElementById('ef-q').value = '';
      ['ef-f-exon', 'ef-f-tss', 'ef-f-cds', 'ef-f-junc', 'ef-f-cass'].forEach(id => { document.getElementById(id).checked = false; });
      onExprGroupChange();
    };
    document.getElementById('ef-export').onclick = exportExprFeatures;

    // Wire sub-view 2 controls
    document.getElementById('ex-apply').onclick = () => runExonized(1);
    document.getElementById('ex-q').onkeydown = e => { if (e.key === 'Enter') runExonized(1); };
    ['ex-tecls', 'ex-code', 'ex-role', 'ex-orient', 'ex-tss'].forEach(id => { document.getElementById(id).onchange = () => runExonized(1); });
    document.getElementById('ex-export').onclick = exportExonized;

    // Wire sub-view 3 controls
    root.querySelectorAll('[data-spl-ds]').forEach(btn => {
      btn.onclick = () => {
        STATE.spl.ds = btn.dataset.splDs;
        root.querySelectorAll('[data-spl-ds]').forEach(b => b.classList.toggle('btn-primary', b === btn));
        runSplicing(1, true);
      };
    });
    document.getElementById('sp-apply').onclick = () => runSplicing(1, false);
    document.getElementById('sp-q').onkeydown = e => { if (e.key === 'Enter') runSplicing(1, false); };
    ['sp-tier', 'sp-ev', 'sp-cancer', 'sp-cls', 'sp-clade', 'sp-ann', 'sp-inframe'].forEach(id => {
      document.getElementById(id).onchange = () => runSplicing(1, false);
    });
    document.getElementById('sp-export').onclick = exportSplicing;

    // Wire sub-view 4 controls
    root.querySelectorAll('[data-kid-mode]').forEach(btn => {
      btn.onclick = () => {
        STATE.kid.mode = btn.dataset.kidMode;
        root.querySelectorAll('[data-kid-mode]').forEach(b => b.classList.toggle('btn-primary', b === btn));
        runKidney(1);
      };
    });
    document.getElementById('kd-apply').onclick = () => runKidney(1);
    document.getElementById('kd-q').onkeydown = e => { if (e.key === 'Enter') runKidney(1); };
    ['kd-clade', 'kd-oc', 'kd-ident', 'kd-dual', 'kd-sort'].forEach(id => {
      document.getElementById(id).onchange = () => runKidney(1);
    });
    document.getElementById('kd-export').onclick = exportKidney;

    // Apply URL params if provided, otherwise load default HML-2 (1,259, instant)
    if (_pendingExprParams && [..._pendingExprParams.keys()].some(k => k !== 'uid' && k !== 'cmp')) {
      const p = _pendingExprParams;
      _pendingExprParams = null;
      await applyExprParamsNow(p);
    } else {
      _pendingExprParams = null;
      await onExprClassChange(1);
    }
    if (typeof window.__panNotifyExprFirstReady === 'function') window.__panNotifyExprFirstReady();
  };

  function switchExprSub(sub, skipAutoRun = false) {
    STATE.exprSub = sub;
    document.querySelectorAll('#expr-sub-tabs .view-tab').forEach(b => b.classList.toggle('active', b.dataset.esub === sub));
    ['features', 'exonized', 'splicing', 'kidney'].forEach(s => {
      const el = document.getElementById(`esub-${s}`);
      if (el) el.style.display = s === sub ? 'block' : 'none';
    });
    if (!skipAutoRun) {
      if (sub === 'exonized' && !STATE.exon.loaded) runExonized(1);
      if (sub === 'splicing' && !CACHE.splicing.has(STATE.spl.ds)) runSplicing(1, true);
      if (sub === 'kidney' && !CACHE.kidney) runKidney(1);
    }
    notifyExprUrlChange();
  }

  function getActiveGroupBin() {
    const gid = STATE.feat.activeGid;
    return (gid != null && STATE.feat.activeBinGid === gid) ? STATE.feat.activeBin : null;
  }

  async function onExprClassChange(targetPage = 1) {
    const pg = Math.max(1, parseInt(targetPage, 10) || 1);
    const seq = ++STATE.feat.reqSeq;
    const cls = document.getElementById('ef-cls').value;
    STATE.feat.cls = cls;
    const isHml2 = cls === 'hml2';
    document.getElementById('ef-clade-wrap').style.display = cls === 'ltr' ? '' : 'none';
    if (cls !== 'ltr') document.getElementById('ef-clade').value = '';
    document.querySelectorAll('.ef-idx-only').forEach(el => { el.style.display = isHml2 ? 'none' : ''; });
    setExprExportEnabled(false);
    const efTb = document.getElementById('ef-tbody');
    if (efTb) efTb.innerHTML = `<tr><td colspan="${STATE.feat.activeGid != null ? 7 : 6}" class="note-line" style="padding:18px;">Loading ${isHml2 ? 'HML-2' : cls.toUpperCase()}...</td></tr>`;
    if (isHml2) {
      STATE.feat.activeBin = null;
      STATE.feat.activeBinGid = null;
      setStatus('ef-status', 'Loading HML-2 111-group matrix (449 KB)...');
      try {
        await loadHml2Full();
        if (seq !== STATE.feat.reqSeq) return;
        runExprFeatures(pg);
      } catch (err) { if (seq === STATE.feat.reqSeq) setStatus('ef-status', `Error: ${err.message}`, true); }
    } else {
      setStatus('ef-status', `Loading ${cls.toUpperCase()} feature shards...`);
      try {
        await loadFeaturePart(cls, (d, n) => { if (seq === STATE.feat.reqSeq) setStatus('ef-status', `Loading ${cls.toUpperCase()} shard ${d} / ${n}...`); });
        if (seq !== STATE.feat.reqSeq) return;
        const gid = STATE.feat.activeGid;
        if (gid != null && STATE.feat.activeBinGid !== gid) {
          STATE.feat.activeBin = null;
          STATE.feat.activeBinGid = null;
          const g = CACHE.groupsMeta.groups[gid];
          setStatus('ef-status', `Loading binary group shard ${String(gid).padStart(3, '0')} (${g.label})...`);
          const bin = await loadGroupBin(gid);
          if (seq !== STATE.feat.reqSeq) return;
          STATE.feat.activeBin = bin;
          STATE.feat.activeBinGid = gid;
        }
        runExprFeatures(pg);
      } catch (err) {
        if (seq === STATE.feat.reqSeq) {
          STATE.feat.activeBin = null;
          STATE.feat.activeBinGid = null;
          setStatus('ef-status', `Error: ${err.message}`, true);
        }
      }
    }
  }

  async function onExprGroupChange() {
    const seq = ++STATE.feat.reqSeq;
    const raw = document.getElementById('ef-grp').value;
    const has = raw !== '';
    document.getElementById('ef-gtpm-wrap').style.display = has ? '' : 'none';
    document.getElementById('ef-gpct-wrap').style.display = has ? '' : 'none';
    document.getElementById('ef-sort-grp').disabled = !has;
    document.getElementById('ef-sort-gpct').disabled = !has;
    if (!has) {
      STATE.feat.activeGid = null;
      STATE.feat.activeBin = null;
      STATE.feat.activeBinGid = null;
      if (document.getElementById('ef-sort').value.startsWith('grp')) document.getElementById('ef-sort').value = 'max_tum:-1';
      runExprFeatures(1);
      return;
    }
    const gid = parseInt(raw, 10);
    STATE.feat.activeGid = gid;
    if (STATE.feat.activeBinGid !== gid) {
      STATE.feat.activeBin = null;
      STATE.feat.activeBinGid = null;
    }
    if (STATE.feat.cls !== 'hml2') {
      setExprExportEnabled(false);
    const efTb = document.getElementById('ef-tbody');
    if (efTb) efTb.innerHTML = `<tr><td colspan="${STATE.feat.activeGid != null ? 7 : 6}" class="note-line" style="padding:18px;">Loading ${isHml2 ? 'HML-2' : cls.toUpperCase()}...</td></tr>`;
      const g = CACHE.groupsMeta.groups[gid];
      setStatus('ef-status', `Loading binary group shard ${String(gid).padStart(3, '0')} (${g.label})...`);
      try {
        const bin = await loadGroupBin(gid);
        if (seq !== STATE.feat.reqSeq) return;
        STATE.feat.activeBin = bin;
        STATE.feat.activeBinGid = gid;
      } catch (err) {
        if (seq === STATE.feat.reqSeq) {
          STATE.feat.activeBin = null;
          STATE.feat.activeBinGid = null;
          setStatus('ef-status', `Error: ${err.message}`, true);
        }
        return;
      }
    }
    document.getElementById('ef-sort').value = 'grp:-1';
    runExprFeatures(1);
  }

  function runExprFeatures(page = 1) {
    const cls = STATE.feat.cls;
    const gm = CACHE.groupsMeta, v = CACHE.vocab;
    if (!gm || !v) return;
    const K = gm.n_features_indexed;
    const gid = STATE.feat.activeGid;
    const bin = getActiveGroupBin();
    const cladeF = cls === 'ltr' ? document.getElementById('ef-clade').value : '';
    const tierF = document.getElementById('ef-tier').value;
    const topF = document.getElementById('ef-top').value;
    const topGid = topF === '' ? -1 : parseInt(topF, 10);
    const minGtpm = parseFloat(document.getElementById('ef-min-gtpm').value) || 0;
    const minGpct = parseFloat(document.getElementById('ef-min-gpct').value) || 0;
    const minTum = parseFloat(document.getElementById('ef-min-tum').value) || 0;
    const maxSomRaw = document.getElementById('ef-max-som').value;
    const maxSom = maxSomRaw === '' ? Infinity : parseFloat(maxSomRaw);
    const fExon = document.getElementById('ef-f-exon').checked;
    const fTss = cls !== 'hml2' && document.getElementById('ef-f-tss').checked;
    const fCds = cls !== 'hml2' && document.getElementById('ef-f-cds').checked;
    const fJunc = cls !== 'hml2' && document.getElementById('ef-f-junc').checked;
    const fCass = cls !== 'hml2' && document.getElementById('ef-f-cass').checked;
    const qRaw = (document.getElementById('ef-q').value || '').trim();
    const coord = parseCoordQuery(qRaw);
    const q = coord ? '' : qRaw.toLowerCase();
    const sortVal = document.getElementById('ef-sort').value;
    STATE.feat.sort = sortVal;

    const grpObj = gid != null ? gm.groups[gid] : null;
    const grpColTh = grpObj ? `<th class="num">${esc(grpObj.source === 'gtex' ? trimText(grpObj.label, 20) : `${grpObj.project} ${grpObj.source === 'tcga_tumor' ? 'Tum' : 'Norm'}`)}</th>` : '';
    document.getElementById('ef-thead').innerHTML = `<tr>
      <th>Feature / Subfamily</th><th>GRCh38</th><th>Tier / Flags</th>${grpColTh}
      <th>Top TCGA Tumor</th><th class="num">Max Somatic</th><th class="num">Testis</th>
    </tr>`;

    let hits = [];
    if (cls === 'hml2') {
      const src = CACHE.hml2Rows || [];
      for (let i = 0; i < src.length; i++) {
        const e = src[i];
        if (tierF && e.tier !== tierF) continue;
        if (topGid >= 0 && e.topTumG !== topGid) continue;
        if (e.maxTum < minTum) continue;
        if (e.maxSom > maxSom) continue;
        if (fExon && !e.exonic) continue;
        if (gid != null) {
          const gv = e.loc.med[gid] || 0;
          const gp = e.loc.pct1[gid] || 0;
          if (gv < minGtpm || gp < minGpct) continue;
        }
        if (coord && (e.chrom !== coord.chrom || e.end < coord.start || e.start > coord.end)) continue;
        if (q && !`${e.id} ${e.sub} ${e.struct} ${e.chrom}`.toLowerCase().includes(q)) continue;
        hits.push(e);
      }
      const cmp = (a, b) => {
        switch (sortVal) {
          case 'grp:-1': return (b.loc.med[gid] || 0) - (a.loc.med[gid] || 0);
          case 'grp_pct:-1': return (b.loc.pct1[gid] || 0) - (a.loc.pct1[gid] || 0);
          case 'medulla:-1': return b.medulla - a.medulla;
          case 'testis:-1': return b.testis - a.testis;
          case 'max_som:-1': return b.maxSom - a.maxSom;
          case 'ratio:-1': return (b.maxTum / Math.max(b.maxSom, 0.05)) - (a.maxTum / Math.max(a.maxSom, 0.05));
          case 'pos:1': return a.chrom.localeCompare(b.chrom, undefined, { numeric: true }) || (a.start - b.start);
          default: return b.maxTum - a.maxTum;
        }
      };
      hits.sort(cmp);
    } else {
      const src = CACHE.featureShards.get(cls) || [];
      const wantTrueHerv = cladeF === '__TRUE_HERV__';
      const wantMalr = cladeF === '__MALR__';
      const exclNonHervIdx = wantTrueHerv ? new Set([...NON_HERV_LTR_CLADES].map(c => v.clade.indexOf(c)).filter(i => i >= 0)) : null;
      const malrIdx = wantMalr ? v.clade.indexOf('ERVL-MaLR') : -1;
      const cladeIdx = (cladeF && !wantTrueHerv && !wantMalr) ? v.clade.indexOf(cladeF) : -1;
      const tierIdx = tierF ? v.tier.indexOf(tierF) : -1;
      const chromIdx = coord ? v.chrom.indexOf(coord.chrom) : -1;
      const dv = (gid != null && bin) ? new DataView(bin.buffer, bin.byteOffset, bin.byteLength) : null;
      const reqMask = (fExon ? 1 : 0) | (fCds ? 2 : 0) | (fTss ? 4 : 0) | (fJunc ? 8 : 0) | (fCass ? 16 : 0);
      for (let i = 0; i < src.length; i++) {
        const r = src[i];
        if (wantTrueHerv && exclNonHervIdx.has(r[10])) continue;
        if (wantMalr && r[10] !== malrIdx) continue;
        if (cladeIdx >= 0 && r[10] !== cladeIdx) continue;
        if (tierIdx >= 0 && r[16] !== tierIdx) continue;
        if (topGid >= 0 && r[17] !== topGid) continue;
        if (reqMask && (r[15] & reqMask) !== reqMask) continue;
        if (coord && (r[3] !== chromIdx || r[5] < coord.start || r[4] > coord.end)) continue;
        const mt = decodeU16Tpm(r[18]);
        if (mt < minTum) continue;
        if (maxSom < Infinity && decodeU16Tpm(r[20]) > maxSom) continue;
        if (dv) {
          const gv = decodeU16Tpm(dv.getUint16(r[0] * 2, true));
          if (gv < minGtpm) continue;
          if (minGpct > 0 && (bin[2 * K + r[0]] / 2) < minGpct) continue;
        }
        if (q) {
          const sub = v.subfamily[r[11]] || '';
          const cl = v.clade[r[10]] || '';
          if (!r[2].toLowerCase().includes(q) && !sub.toLowerCase().includes(q) && !cl.toLowerCase().includes(q)) continue;
        }
        hits.push(r);
      }
      if (sortVal === 'grp:-1' && dv) {
        hits.sort((a, b) => dv.getUint16(b[0] * 2, true) - dv.getUint16(a[0] * 2, true));
      } else if (sortVal === 'grp_pct:-1' && bin) {
        hits.sort((a, b) => bin[2 * K + b[0]] - bin[2 * K + a[0]]);
      } else if (sortVal === 'medulla:-1') {
        hits.sort((a, b) => b[24] - a[24]);
      } else if (sortVal === 'testis:-1') {
        hits.sort((a, b) => b[22] - a[22]);
      } else if (sortVal === 'max_som:-1') {
        hits.sort((a, b) => b[20] - a[20]);
      } else if (sortVal === 'ratio:-1') {
        hits.sort((a, b) => (decodeU16Tpm(b[18]) / Math.max(decodeU16Tpm(b[20]), 0.05)) - (decodeU16Tpm(a[18]) / Math.max(decodeU16Tpm(a[20]), 0.05)));
      } else if (sortVal === 'pos:1') {
        hits.sort((a, b) => (a[3] - b[3]) || (a[4] - b[4]));
      } else {
        hits.sort((a, b) => b[18] - a[18]);
      }
    }

    STATE.feat.filtered = hits;
    STATE.feat.page = page;
    setExprExportEnabled(cls === 'hml2' || gid == null || Boolean(bin));
    setStatus('ef-status', `${hits.length.toLocaleString()} matching ${cls === 'hml2' ? 'HML-2' : cls.toUpperCase()} feature${hits.length === 1 ? '' : 's'}${grpObj ? ` · active group: ${grpObj.code} (n=${grpObj.n_ok})` : ''}. Click any row for its full GTEx + TCGA profile.`);
    renderExprFeaturesPage();
    notifyExprUrlChange();
  }

  function renderExprFeaturesPage() {
    const cls = STATE.feat.cls, hits = STATE.feat.filtered;
    const totPages = Math.max(1, Math.ceil(hits.length / EXPR_PAGE_SIZE));
    const page = Math.max(1, Math.min(totPages, parseInt(STATE.feat.page, 10) || 1));
    STATE.feat.page = page;
    const gm = CACHE.groupsMeta, v = CACHE.vocab, K = gm.n_features_indexed;
    const gid = STATE.feat.activeGid, bin = getActiveGroupBin();
    const slice = hits.slice((page - 1) * EXPR_PAGE_SIZE, page * EXPR_PAGE_SIZE);
    const tb = document.getElementById('ef-tbody');
    const colSpan = gid != null ? 7 : 6;
    if (!slice.length) {
      tb.innerHTML = `<tr><td colspan="${colSpan}" class="note-line" style="padding:18px;">No features match the current filters.</td></tr>`;
    } else if (cls === 'hml2') {
      tb.innerHTML = slice.map((e, i) => {
        const tg = e.topTumG >= 0 ? gm.groups[e.topTumG] : null;
        const gCell = gid != null ? `<td class="mono num"><strong>${fmtTpm(e.loc.med[gid])}</strong><span class="sub">${Number(e.loc.pct1[gid]).toFixed(0)}%&gt;1</span></td>` : '';
        return `<tr class="row-click" tabindex="0" role="button" data-efi="${(page - 1) * EXPR_PAGE_SIZE + i}">
          <td><strong class="mono">${esc(e.id)}</strong><span class="sub">${esc(e.sub)} &middot; ${esc(formatStructLabel(e.struct, 'LTR/ERVK', 'HML-2'))}</span></td>
          <td class="mono">${esc(e.chrom)}:${e.start.toLocaleString()}–${e.end.toLocaleString()}<span class="sub">${esc(e.strand)} &middot; ${e.bp.toLocaleString()} bp</span></td>
          <td>${tierTagHtml(e.tier)}${e.exonic ? ' <span class="ex-tag ex-tag-info">exon</span>' : ''}</td>
          ${gCell}
          <td class="mono">${tg ? `<strong>${esc(tg.project)}</strong> ${fmtTpm(e.maxTum)}<span class="sub">${Number(e.topPct1).toFixed(0)}%&gt;1</span>` : '—'}</td>
          <td class="mono num">${fmtTpm(e.maxSom)}<span class="sub">norm ${fmtTpm(e.maxNorm)}</span></td>
          <td class="mono num">${fmtTpm(e.testis)}</td>
        </tr>`;
      }).join('');
      tb.querySelectorAll('tr[data-efi]').forEach(tr => {
        tr.onclick = () => openHml2ExprDrawer(hits[parseInt(tr.dataset.efi, 10)]);
        bindRowClickKey(tr);
      });
    } else {
      const dv = (gid != null && bin) ? new DataView(bin.buffer, bin.byteOffset, bin.byteLength) : null;
      tb.innerHTML = slice.map((r, i) => {
        const isGene = r[8] === 0;
        const sub = v.subfamily[r[11]] || '';
        const clade = v.clade[r[10]] || '';
        const tg = r[17] >= 0 ? gm.groups[r[17]] : null;
        const fl = r[15];
        const gCell = dv ? `<td class="mono num"><strong>${fmtTpm(decodeU16Tpm(dv.getUint16(r[0] * 2, true)))}</strong><span class="sub">${(bin[2 * K + r[0]] / 2).toFixed(0)}%&gt;1</span></td>` : '';
        const miniFlags = [
          (fl & 1) ? 'exon' : '', (fl & 4) ? 'TSS' : '', (fl & 2) ? 'CDS' : '', (fl & 8) ? 'SJ' : '', (fl & 16) ? 'cass' : '',
        ].filter(Boolean).map(t => `<span class="ex-tag ex-tag-info">${t}</span>`).join(' ');
        return `<tr class="row-click" tabindex="0" role="button" data-efi="${(page - 1) * EXPR_PAGE_SIZE + i}">
          <td><strong>${esc(isGene && sub ? sub : r[2])}</strong><span class="sub mono">${esc(isGene ? r[2] : `${clade} · ${sub} · ${formatStructLabel(v.structure[r[12]], v.family[r[9]], clade)}`)}</span></td>
          <td class="mono">${esc(v.chrom[r[3]])}:${r[4].toLocaleString()}–${r[5].toLocaleString()}<span class="sub">${r[6] ? '+' : '-'} &middot; ${r[7].toLocaleString()} bp</span></td>
          <td>${tierTagHtml(v.tier[r[16]])}${miniFlags ? '<div style="margin-top:2px;">' + miniFlags + '</div>' : ''}</td>
          ${gCell}
          <td class="mono">${tg ? `<strong>${esc(tg.project)}</strong> ${fmtTpm(decodeU16Tpm(r[18]))}<span class="sub">${(r[19] / 2).toFixed(0)}%&gt;1</span>` : '—'}</td>
          <td class="mono num">${fmtTpm(decodeU16Tpm(r[20]))}<span class="sub">norm ${fmtTpm(decodeU16Tpm(r[21]))}</span></td>
          <td class="mono num">${fmtTpm(decodeU16Tpm(r[22]))}</td>
        </tr>`;
      }).join('');
      tb.querySelectorAll('tr[data-efi]').forEach(tr => {
        tr.onclick = () => openIndexedFeatureDrawer(hits[parseInt(tr.dataset.efi, 10)]);
        bindRowClickKey(tr);
      });
    }
    renderPager('ef-pager', page, totPages, hits.length, p => { STATE.feat.page = p; renderExprFeaturesPage(); notifyExprUrlChange(); });
  }

  function exportExprFeatures() {
    const cls = STATE.feat.cls, hits = STATE.feat.filtered, gm = CACHE.groupsMeta, v = CACHE.vocab, K = gm.n_features_indexed;
    const gid = STATE.feat.activeGid, bin = getActiveGroupBin();
    if (cls !== 'hml2' && gid != null && !bin) {
      setStatus('ef-status', 'Selected group values are still loading or failed to load; retry export once ready.', true);
      return;
    }
    const hdr = ['f_id', 'id', 'chrom', 'start', 'end', 'strand', 'bp', 'clade', 'subfamily', 'structure', 'tier', 'top_tcga_tumor', 'max_tum_tpm', 'top_tum_pct_gt1', 'max_somatic_tpm', 'max_tcga_norm_tpm', 'kidney_medulla_tpm', 'kidney_cortex_tpm', 'testis_tpm'];
    if (gid != null) hdr.push(`${gm.groups[gid].code}_tpm`, `${gm.groups[gid].code}_pct_gt1`);
    const groups = gm.groups;
    const dv = (gid != null && bin) ? new DataView(bin.buffer, bin.byteOffset, bin.byteLength) : null;
    const pctOff = 2 * K;
    const mapRow = cls === 'hml2'
      ? (item => {
        const tg = item.topTumG >= 0 ? groups[item.topTumG].project : '';
        const out = [item.f_id, item.id, item.chrom, item.start, item.end, item.strand, item.bp, 'HML-2', item.sub, item.struct, item.tier, tg, item.maxTum, item.topPct1, item.maxSom, item.maxNorm, item.medulla, item.cortex, item.testis];
        if (gid != null) out.push(item.loc.med[gid], item.loc.pct1[gid]);
        return out;
      })
      : (item => {
        const tg = item[17] >= 0 ? groups[item[17]].project : '';
        const out = [item[0], item[2], v.chrom[item[3]], item[4], item[5], item[6] ? '+' : '-', item[7], v.clade[item[10]], v.subfamily[item[11]], v.structure[item[12]], v.tier[item[16]], tg, decodeU16Tpm(item[18]), item[19] / 2, decodeU16Tpm(item[20]), decodeU16Tpm(item[21]), decodeU16Tpm(item[24]), decodeU16Tpm(item[25]), decodeU16Tpm(item[22])];
        if (dv) out.push(decodeU16Tpm(dv.getUint16(item[0] * 2, true)), bin[pctOff + item[0]] / 2);
        return out;
      });
    return exportTsv(`PanDarkDB_recount3_${cls}.tsv`, hdr, hits, hits.length, { filters: describeExprFilters('features'), mapRow });
  }

  // --- Sub-view 2: Exonized TEs ---
  async function runExonized(page = 1) {
    if (!CACHE.exonLinks) {
      setStatus('ex-status', 'Loading 417,814 exonized TE → GENCODE v50 transcript links + TE metadata (~14 MB once)...');
      try {
        await loadExonLinks((d, n) => setStatus('ex-status', `Loading exonized links shard ${d} / ${n}...`));
        STATE.exon.loaded = true;
      } catch (err) { setStatus('ex-status', `Error: ${err.message}`, true); return; }
    }
    const v = CACHE.vocab;
    const teMeta = CACHE.exonTeMeta;
    const q = (document.getElementById('ex-q').value || '').trim().toLowerCase();
    const teClsF = document.getElementById('ex-tecls')?.value || '';
    const wantExHerv = teClsF === 'LTR_HERV';
    const wantExMalr = teClsF === 'LTR_MALR';
    const ltrTopIdx = v.top_class.indexOf('LTR');
    const exclExNonHerv = wantExHerv ? new Set([...NON_HERV_LTR_CLADES].map(c => v.clade.indexOf(c)).filter(i => i >= 0)) : null;
    const malrExIdx = wantExMalr ? v.clade.indexOf('ERVL-MaLR') : -1;
    const teClsIdx = (teClsF && !wantExHerv && !wantExMalr) ? v.top_class.indexOf(teClsF) : -1;
    const codeF = document.getElementById('ex-code').value;
    const roleF = document.getElementById('ex-role').value;
    const orientF = document.getElementById('ex-orient').value;
    const minFrac = (parseFloat(document.getElementById('ex-min-frac').value) || 0) * 10;
    const tssOnly = document.getElementById('ex-tss').checked;
    const codeIdx = codeF ? v.coding_role.indexOf(codeF) : -1;
    const roleIdx = roleF ? v.exon_role.indexOf(roleF) : -1;
    const src = CACHE.exonLinks;
    const hits = [];
    for (let i = 0; i < src.length; i++) {
      const r = src[i];
      if (codeIdx >= 0 && r[8] !== codeIdx) continue;
      if (roleIdx >= 0 && r[7] !== roleIdx) continue;
      if (orientF !== '' && String(r[9]) !== orientF) continue;
      if (r[10] < minFrac) continue;
      if (tssOnly && !r[11]) continue;
      const tm = teMeta ? teMeta.get(r[0]) : null;
      if (wantExHerv && (!tm || tm[2] !== ltrTopIdx || exclExNonHerv.has(tm[3]))) continue;
      if (wantExMalr && (!tm || tm[2] !== ltrTopIdx || tm[3] !== malrExIdx)) continue;
      if (teClsIdx >= 0 && (!tm || tm[2] !== teClsIdx)) continue;
      if (q) {
        const hitGene = r[2].toLowerCase().includes(q) || r[3].toLowerCase().includes(q) || r[13].toLowerCase().includes(q) || r[12].toLowerCase().includes(q);
        const hitTe = tm && (
          tm[1].toLowerCase().includes(q) ||
          (v.subfamily[tm[4]] || '').toLowerCase().includes(q) ||
          (v.clade[tm[3]] || '').toLowerCase().includes(q) ||
          (v.top_class[tm[2]] || '').toLowerCase().includes(q)
        );
        if (!hitGene && !hitTe && String(r[0]) !== q) continue;
      }
      hits.push(r);
    }
    hits.sort((a, b) => (b[10] - a[10]) || (b[11] - a[11]));
    STATE.exon.filtered = hits;
    STATE.exon.page = page;
    setStatus('ex-status', `${hits.length.toLocaleString()} of ${src.length.toLocaleString()} exonized TE–transcript links. Sorted by % exon covered by TE. Click any row to open its TE expression profile.`);
    renderExonizedPage();
    notifyExprUrlChange();
  }

  function renderExonizedPage() {
    const v = CACHE.vocab, hits = STATE.exon.filtered;
    const totPages = Math.max(1, Math.ceil(hits.length / EXPR_PAGE_SIZE));
    const page = Math.max(1, Math.min(totPages, parseInt(STATE.exon.page, 10) || 1));
    STATE.exon.page = page;
    const slice = hits.slice((page - 1) * EXPR_PAGE_SIZE, page * EXPR_PAGE_SIZE);
    const tb = document.getElementById('ex-tbody');
    if (!slice.length) {
      tb.innerHTML = '<tr><td colspan="7" class="note-line" style="padding:18px;">No exonized TE links match the current filters.</td></tr>';
    } else {
      const teMeta = CACHE.exonTeMeta;
      tb.innerHTML = slice.map(r => {
        const gt = v.gene_type[r[4]] || '';
        const tm = teMeta ? teMeta.get(r[0]) : null;
        const hml2Hit = CACHE.hml2ByFid?.get(r[0]);
        const teChrom = tm ? v.chrom[tm[5]] : (hml2Hit ? hml2Hit.chrom : '');
        const teCls = tm ? v.top_class[tm[2]] : (hml2Hit ? 'LTR' : '');
        const teSub = tm ? (v.subfamily[tm[4]] || tm[1]) : (hml2Hit ? hml2Hit.sub : String(r[0]));
        const teClade = tm ? (v.clade[tm[3]] || '') : (hml2Hit ? 'HML-2' : '');
        const teCoord = tm ? `${teChrom}:${tm[6].toLocaleString()}–${tm[7].toLocaleString()} (${tm[8] ? '+' : '-'})` : (hml2Hit ? `${hml2Hit.chrom}:${hml2Hit.start.toLocaleString()}–${hml2Hit.end.toLocaleString()} (${hml2Hit.strand})` : '');
        const teId = tm ? tm[1] : (hml2Hit ? hml2Hit.id : String(r[0]));
        const fidCell = (tm || hml2Hit)
          ? `<button type="button" class="act-link mono" data-ex-fid="${r[0]}" title="${esc(teId)} · f_id ${r[0]}">${esc(teSub)}${teClade && teClade !== teSub && teClade !== 'GENE' ? ` <span class="note-line">(${esc(teClade)})</span>` : ''}</button><span class="sub mono">${esc(teCls)} &middot; ${esc(teCoord)}</span>`
          : `<span class="mono">${r[0]}</span>`;
        const exonCoordStr = teChrom ? `${esc(teChrom)}:${r[5].toLocaleString()}–${r[6].toLocaleString()}` : `${r[5].toLocaleString()}–${r[6].toLocaleString()}`;
        const otherTss = r[15] || '';
        const tssBadge = r[11]
          ? ` <span class="ex-tag ex-tag-warn" title="TSS matches row transcript(s): ${esc(r[14] || '')}${otherTss ? ' · Other gene-level TSS tx: ' + esc(otherTss) : ''}">TSS</span>`
          : (otherTss ? ` <span class="ex-tag ex-tag-muted" title="Other transcript(s) of ${esc(r[2])} start at this TE: ${esc(otherTss)}">other-tx TSS</span>` : '');
        const canClick = Boolean(tm || hml2Hit);
        return `<tr${canClick ? ` class="row-click" tabindex="0" role="button" data-ex-row-fid="${r[0]}"` : ''}>
          <td><strong>${esc(r[2])}</strong><span class="sub mono">${esc(r[3])} &middot; ${esc(formatGeneType(gt))}</span></td>
          <td class="mono">${exonCoordStr}</td>
          <td class="mono num">${(r[10] / 10).toFixed(1)}%</td>
          <td>${esc(formatExonRole(v.exon_role[r[7]]))}<span class="sub">${esc(formatCodingRole(v.coding_role[r[8]]))}</span></td>
          <td>${r[9] ? '<span class="ex-tag ex-tag-ok">sense</span>' : '<span class="ex-tag ex-tag-muted">antisense</span>'}${tssBadge}</td>
          <td class="mono" style="font-size:11px;max-width:300px;word-break:break-word;" title="${esc(r[12])}">${esc(trimText(r[13], 95))}</td>
          <td>${fidCell}</td>
        </tr>`;
      }).join('');
      tb.querySelectorAll('[data-ex-fid]').forEach(btn => {
        btn.onclick = (ev) => { ev.stopPropagation(); openExonTeDrawer(parseInt(btn.dataset.exFid, 10)); };
      });
      tb.querySelectorAll('tr[data-ex-row-fid]').forEach(tr => {
        tr.onclick = () => openExonTeDrawer(parseInt(tr.dataset.exRowFid, 10));
        bindRowClickKey(tr);
      });
    }
    renderPager('ex-pager', page, totPages, hits.length, p => { STATE.exon.page = p; renderExonizedPage(); notifyExprUrlChange(); });
  }

  function exportExonized() {
    const v = CACHE.vocab, teMeta = CACHE.exonTeMeta, total = STATE.exon.filtered.length;
    const hdr = [
      'te_f_id', 'te_id', 'te_class', 'te_clade', 'te_subfamily', 'te_chrom', 'te_start', 'te_end', 'te_strand', 'te_tier',
      'gene_f_id', 'gene_name', 'gene_id', 'gene_type', 'exon_start', 'exon_end', 'exon_role', 'coding_role',
      'orientation', 'frac_exon_pct', 'is_row_tx_tss', 'tx_names', 'tx_ids', 'tss_tx_ids', 'other_gene_tss_tx_ids',
    ];
    const mapRow = r => {
      const tm = teMeta ? teMeta.get(r[0]) : null;
      return [
        r[0],
        tm ? tm[1] : '',
        tm ? (v.top_class[tm[2]] || '') : '',
        tm ? (v.clade[tm[3]] || '') : '',
        tm ? (v.subfamily[tm[4]] || '') : '',
        tm ? (v.chrom[tm[5]] || '') : '',
        tm ? tm[6] : '',
        tm ? tm[7] : '',
        tm ? (tm[8] ? '+' : '-') : '',
        tm ? (v.tier[tm[9]] || '') : '',
        r[1], r[2], r[3], v.gene_type[r[4]], r[5], r[6], v.exon_role[r[7]], v.coding_role[r[8]],
        r[9] ? 'sense' : 'antisense', (r[10] / 10).toFixed(1), r[11], r[12], r[13], r[14], r[15] || '',
      ];
    };
    return exportTsv('PanDarkDB_exonized_te_links.tsv', hdr, STATE.exon.filtered, total, { filters: describeExprFilters('exonized'), mapRow });
  }

  // --- Sub-view 3: Cancer Splicing ---
  async function runSplicing(page = 1, refreshEvents = false) {
    const ds = STATE.spl.ds;
    document.getElementById('sp-ev-wrap').style.display = ds === 'cassette' ? 'none' : '';
    document.getElementById('sp-inf-wrap').style.display = ds === 'cassette' ? '' : 'none';
    document.getElementById('sp-som-wrap').style.display = ds === 'cassette' ? 'none' : '';
    document.querySelectorAll('.sp-te-only').forEach(el => { el.style.display = ds === 'nonte' ? 'none' : ''; });

    if (!CACHE.splicing.has(ds)) {
      setStatus('sp-status', `Loading ${ds} splicing dataset...`);
      try { await loadSplicing(ds); refreshEvents = true; }
      catch (err) { setStatus('sp-status', `Error: ${err.message}`, true); return; }
    }
    const data = CACHE.splicing.get(ds);
    const src = data.rows;
    if (refreshEvents && ds !== 'cassette') {
      const evIdx = ds === 'retro' ? 7 : 6;
      const evs = [...new Set(src.map(r => r[evIdx]))].sort();
      const sel = document.getElementById('sp-ev');
      const prev = sel.value;
      sel.innerHTML = '<option value="">All events</option>' + evs.map(e => `<option value="${esc(e)}">${esc(formatSpliceEvent(e))}</option>`).join('');
      if (evs.includes(prev)) sel.value = prev;
    }

    const tierF = document.getElementById('sp-tier').value;
    const evF = document.getElementById('sp-ev').value;
    const canF = document.getElementById('sp-cancer').value;
    const clsF = document.getElementById('sp-cls').value;
    const cladeF = document.getElementById('sp-clade').value;
    const annF = document.getElementById('sp-ann').value;
    const inframe = document.getElementById('sp-inframe').checked;
    const minTum = parseInt(document.getElementById('sp-min-tum').value, 10) || 0;
    const maxSomRaw = document.getElementById('sp-max-som').value;
    const maxSom = maxSomRaw === '' ? Infinity : parseInt(maxSomRaw, 10);
    const qRaw = (document.getElementById('sp-q').value || '').trim();
    const coord = parseCoordQuery(qRaw);
    const q = coord ? '' : qRaw.toLowerCase();

    const hits = [];
    for (let i = 0; i < src.length; i++) {
      const r = src[i];
      if (coord && (r[0] !== coord.chrom || r[2] < coord.start || r[1] > coord.end)) continue;
      if (ds === 'retro') {
        if (tierF && r[8] !== tierF) continue;
        if (evF && r[7] !== evF) continue;
        if (canF && r[18] !== canF) continue;
        if (clsF && r[9] !== clsF) continue;
        if (cladeF && r[11] !== cladeF) continue;
        if (annF !== '' && String(r[5]) !== annF) continue;
        if (r[16] < minTum || r[22] > maxSom) continue;
        if (q && !`${r[12]} ${r[13]} ${r[14]} ${r[15]} ${r[26]} ${r[27]}`.toLowerCase().includes(q)) continue;
      } else if (ds === 'nonte') {
        if (tierF && r[7] !== tierF) continue;
        if (evF && r[6] !== evF) continue;
        if (canF && r[12] !== canF) continue;
        if (annF !== '' && String(r[5]) !== annF) continue;
        if (r[10] < minTum || r[16] > maxSom) continue;
        if (q && !`${r[8]} ${r[9]} ${r[0]}`.toLowerCase().includes(q)) continue;
      } else {
        if (tierF && r[16] !== tierF) continue;
        if (canF && r[20] !== canF && r[21] !== canF) continue;
        if (clsF && r[8] !== clsF) continue;
        if (cladeF && r[9] !== cladeF) continue;
        if (annF === '0' && (r[14] === 1 && r[15] === 1)) continue;
        if (annF === '1' && (r[14] !== 1 || r[15] !== 1)) continue;
        if (inframe && r[5] !== 1) continue;
        if (Math.max(r[18], r[19]) < minTum) continue;
        if (q && !`${r[6]} ${r[10]} ${r[11]} ${r[9]}`.toLowerCase().includes(q)) continue;
      }
      hits.push(r);
    }
    const tumCol = ds === 'retro' ? 16 : (ds === 'nonte' ? 10 : 18);
    hits.sort((a, b) => b[tumCol] - a[tumCol]);
    STATE.spl.filtered = hits;
    STATE.spl.page = page;
    setStatus('sp-status', `${hits.length.toLocaleString()} of ${src.length.toLocaleString()} ${ds === 'cassette' ? 'cassette exons' : 'junctions'}. Click any row for full counts and transcripts.`);
    renderSplicingPage();
    notifyExprUrlChange();
  }

  function renderSplicingPage() {
    const ds = STATE.spl.ds, hits = STATE.spl.filtered;
    const totPages = Math.max(1, Math.ceil(hits.length / EXPR_PAGE_SIZE));
    const page = Math.max(1, Math.min(totPages, parseInt(STATE.spl.page, 10) || 1));
    STATE.spl.page = page;
    const slice = hits.slice((page - 1) * EXPR_PAGE_SIZE, page * EXPR_PAGE_SIZE);
    const th = document.getElementById('sp-thead'), tb = document.getElementById('sp-tbody');
    if (ds === 'retro') {
      th.innerHTML = '<tr><th>Intron (GRCh38)</th><th>Event / Tier</th><th>TE &amp; Genes (L &rarr; R)</th><th>Top Cancer</th><th class="num">Tumors &ge;3</th><th class="num">Norm / Som &ge;3</th><th>GCv50</th></tr>';
      tb.innerHTML = slice.length ? slice.map((r, i) => {
        const teRep = (r[12] && r[13] && r[12] !== r[13] && !/^\(/.test(r[13])) ? `${r[12]} / ${r[13]}` : (r[12] || r[13] || '—');
        const teFamLbl = r[9] === 'LTR' ? (r[11] || r[10]) : ((r[11] && r[12] && r[13] && !/^\(/.test(r[13])) ? `${r[10]} + ${r[11]}` : r[10]);
        return `<tr class="row-click" tabindex="0" role="button" data-spi="${(page - 1) * EXPR_PAGE_SIZE + i}">
        <td class="mono">${esc(r[0])}:${r[1].toLocaleString()}–${r[2].toLocaleString()}<span class="sub">${esc(r[3])} &middot; ${r[4].toLocaleString()} bp</span></td>
        <td>${esc(formatSpliceEvent(r[7]))}<div style="margin-top:2px;">${tierTagHtml(r[8])}</div></td>
        <td><strong>${esc(teRep)}</strong> <span class="note-line">${esc(teFamLbl)}</span><span class="sub">${esc(r[14] || '—')} &rarr; ${esc(r[15] || '—')}</span></td>
        <td class="mono"><strong>${esc(r[18])}</strong> ${r[19]} (${Number(r[20]).toFixed(1)}%)<span class="sub">${r[17]} cancer${r[17] === 1 ? '' : 's'}</span></td>
        <td class="mono num"><strong>${r[16].toLocaleString()}</strong></td>
        <td class="mono num">${r[21]} / ${r[22]}<span class="sub">testis ${r[23]}</span></td>
        <td>${r[5] ? '<span class="ex-tag ex-tag-muted">annotated</span>' : '<span class="ex-tag ex-tag-danger">novel</span>'}</td>
      </tr>`;
      }).join('') : '<tr><td colspan="7" class="note-line" style="padding:18px;">No junctions match.</td></tr>';
    } else if (ds === 'nonte') {
      th.innerHTML = '<tr><th>Intron (GRCh38)</th><th>Event / Tier</th><th>Genes (L &rarr; R)</th><th>Top Cancer</th><th class="num">Tumors &ge;3</th><th class="num">Norm / Som &ge;3</th><th class="num">Testis &ge;3</th></tr>';
      tb.innerHTML = slice.length ? slice.map((r, i) => `<tr class="row-click" tabindex="0" role="button" data-spi="${(page - 1) * EXPR_PAGE_SIZE + i}">
        <td class="mono">${esc(r[0])}:${r[1].toLocaleString()}–${r[2].toLocaleString()}<span class="sub">${esc(r[3])} &middot; ${r[4].toLocaleString()} bp</span></td>
        <td>${esc(formatSpliceEvent(r[6]))}<div style="margin-top:2px;">${tierTagHtml(r[7])}</div></td>
        <td>${esc(r[8] || '—')} &rarr; ${esc(r[9] || '—')}</td>
        <td class="mono"><strong>${esc(r[12])}</strong> ${r[13]} (${Number(r[14]).toFixed(1)}%)<span class="sub">${r[11]} cancers</span></td>
        <td class="mono num"><strong>${r[10].toLocaleString()}</strong></td>
        <td class="mono num">${r[15]} / ${r[16]}</td>
        <td class="mono num">${r[17]}</td>
      </tr>`).join('') : '<tr><td colspan="7" class="note-line" style="padding:18px;">No junctions match.</td></tr>';
    } else {
      th.innerHTML = '<tr><th>Cassette Exon</th><th>TE / Clade</th><th>Gene (in &rarr; out)</th><th>Tiers (in / out)</th><th class="num">In / Out Tumors &ge;3</th><th>Top Cancer</th><th>Frame</th></tr>';
      tb.innerHTML = slice.length ? slice.map((r, i) => `<tr class="row-click" tabindex="0" role="button" data-spi="${(page - 1) * EXPR_PAGE_SIZE + i}">
        <td class="mono">${esc(r[0])}:${r[1].toLocaleString()}–${r[2].toLocaleString()}<span class="sub">${esc(r[3])} &middot; ${r[4]} bp</span></td>
        <td><strong>${esc(r[6])}</strong><span class="sub">${esc(r[8] === 'LTR' ? (r[9] || r[7]) : r[7])}</span></td>
        <td>${esc(r[10] || '—')} &rarr; ${esc(r[11] || '—')}</td>
        <td>${tierTagHtml(r[16])} <div style="margin-top:2px;">${tierTagHtml(r[17])}</div></td>
        <td class="mono num"><strong>${r[18]}</strong> / ${r[19]}</td>
        <td class="mono">${esc(r[20])} / ${esc(r[21])}</td>
        <td>${r[5] ? '<span class="ex-tag ex-tag-ok">in-frame</span>' : '<span class="ex-tag ex-tag-muted">shift</span>'}</td>
      </tr>`).join('') : '<tr><td colspan="7" class="note-line" style="padding:18px;">No cassette exons match.</td></tr>';
    }
    tb.querySelectorAll('tr[data-spi]').forEach(tr => {
      tr.onclick = () => openSplicingDrawer(ds, hits[parseInt(tr.dataset.spi, 10)]);
      bindRowClickKey(tr);
    });
    renderPager('sp-pager', page, totPages, hits.length, p => { STATE.spl.page = p; renderSplicingPage(); notifyExprUrlChange(); });
  }

  function openSplicingDrawer(ds, r) {
    const cols = CACHE.splicing.get(ds).cols;
    const colLbl = {
      chrom: 'Chromosome', start: 'Start', end: 'End', strand: 'Strand', len: 'Length (bp)',
      gc49_ann: 'GENCODE annotated', rc3_ann: 'recount3 annotated', event: 'Event', tier: 'Tier',
      te_class: 'TE class', te_fam: 'TE family', herv_clade: 'HERV clade', left_rep: 'Left repeat', right_rep: 'Right repeat',
      left_gene: 'Left gene', right_gene: 'Right gene', tum_n3: 'TCGA tumors ≥3 reads', tum_cancers: 'TCGA cohorts',
      top_cancer: 'Top cancer', top_n3: 'Top cancer ≥3 reads', top_pct: 'Top cancer %', norm_n3: 'TCGA normal ≥3 reads',
      som_n3: 'GTEx somatic \u22653 reads', testis_n3: 'Testis \u22653 reads', pit_n3: 'Pituitary \u22653 reads', medulla_n1: 'Kidney medulla \u22651 read',
      gc49_tx_names: 'Transcripts', gc49_tx_ids: 'Transcript IDs', exon_start: 'Exon start', exon_end: 'Exon end',
      exon_len: 'Exon length (bp)', in_frame: 'In-frame', te_rep: 'TE repeat', in_gene: 'Inclusion gene', out_gene: 'Exclusion gene',
    };
    const txNamesIdx = cols.indexOf('gc49_tx_names');
    const txIdsIdx = cols.indexOf('gc49_tx_ids');
    const kv = cols.map((c, i) => {
      if (r[i] == null || r[i] === '') return '';
      if (c === 'medulla_n1' && Number(r[i]) === 0) return '';
      if (c === 'gc49_tx_names' && txIdsIdx >= 0 && r[txIdsIdx]) {
        const a = String(r[i]).split(/[;,]\s*/).map(s => s.replace(/\.\d+$/, '')).join(',');
        const b = String(r[txIdsIdx]).split(/[;,]\s*/).map(s => s.replace(/\.\d+$/, '')).join(',');
        if (a === b) return '';
      }
      let val = String(r[i]);
      let isHtml = false;
      if (c === 'event') val = formatSpliceEvent(val);
      else if (c === 'tier' || c === 'in_tier' || c === 'out_tier') val = formatTierLabel(val);
      else if (c === 'top_pct') val = `${Number(r[i]).toFixed(1)}%`;
      else if (c === 'tum_cancers' && Number.isFinite(Number(r[i]))) val = `${Number(r[i])} / 33 (${((Number(r[i]) / 33) * 100).toFixed(1)}%)`;
      else if ((c === 'start' || c === 'end' || c === 'len' || c === 'exon_start' || c === 'exon_end' || c === 'exon_len' || c === 'tum_n3' || c === 'top_n3' || c === 'norm_n3' || c === 'som_n3' || c === 'testis_n3' || c === 'pit_n3' || c === 'medulla_n1') && Number.isFinite(Number(r[i]))) val = Number(r[i]).toLocaleString();
      else if (c === 'gc49_ann' || c === 'rc3_ann' || c === 'in_frame') val = r[i] ? 'Yes' : 'No';
      else if (c === 'herv_clade' && cols.includes('te_class') && r[cols.indexOf('te_class')] !== 'LTR' && !(r[cols.indexOf('left_rep')] && r[cols.indexOf('right_rep')])) return '';
      else if (c === 'gc49_tx_names') val = val.replace(/[;,]\s*/g, ', ');
      else if ((c === 'left_gene' || c === 'right_gene' || c === 'in_gene' || c === 'out_gene' || c === 'gc49_tx_ids') && typeof linkifyPanBio === 'function') {
        val = linkifyPanBio(val.replace(/[;,]\s*/g, ', '));
        isHtml = true;
      }
      return `<dt>${esc(colLbl[c] || c.replace(/_/g, ' '))}</dt><dd class="mono" style="word-break:break-word;">${isHtml ? val : esc(val)}</dd>`;
    }).join('');
    const dsLbl = ds === 'retro' ? 'Retrotransposon junction' : (ds === 'nonte' ? 'Non-TE novel junction' : 'Retrotransposon cassette exon');
    openExprDrawer(`${r[0]}:${r[1].toLocaleString()}–${r[2].toLocaleString()}`, `Cancer splicing · ${dsLbl}`, `<div class="sheet-sec"><h4>Event details</h4>
      <div class="link-bar" style="margin-bottom:8px;"><a class="act-link" href="${ucscLink(r[0], r[1], r[2], 500)}" target="_blank" rel="noopener">UCSC hg38 ${bi('box-arrow-up-right', 11)}</a></div>
      <dl class="kv">${kv}</dl></div>`);
  }

  function exportSplicing() {
    const ds = STATE.spl.ds;
    const data = CACHE.splicing.get(ds);
    if (!data) return;
    return exportTsv(`PanDarkDB_cancer_splicing_${ds}.tsv`, data.cols, STATE.spl.filtered, STATE.spl.filtered.length, { filters: describeExprFilters('splicing') });
  }

  // --- Sub-view 4: Kidney Dual-EM ---
  async function runKidney(page = 1) {
    const mode = STATE.kid.mode;
    document.querySelectorAll('.kd-ref-only').forEach(el => { el.style.display = mode === 'herv' ? '' : 'none'; });
    if (!CACHE.kidney) {
      setStatus('kd-status', 'Loading 12-sample public kidney dual-EM dataset (2.4 MB)...');
      try { await loadKidney(); }
      catch (err) { setStatus('kd-status', `Error: ${err.message}`, true); return; }
    }
    const kd = CACHE.kidney, ci = kd._ci;
    const sNote = document.getElementById('kd-summary-note');
    if (sNote && kd.summary) {
      sNote.textContent = `Full-table dual-cohort summary: ${kd.summary.dual_cohort_reproducible_medulla_enriched.toLocaleString()} medulla-enriched, ${kd.summary.dual_cohort_reproducible_cortex_enriched.toLocaleString()} cortex-enriched (HML-2 recount3 Spearman: ${kd.summary.recount3_gtex_v8_correlation_ge100bp_vs_total.hml2_medulla_spearman.toFixed(2)} med / ${kd.summary.recount3_gtex_v8_correlation_ge100bp_vs_total.hml2_cortex_spearman.toFixed(2)} cor)`;
    }
    const cladeF = document.getElementById('kd-clade').value;
    const ocF = document.getElementById('kd-oc').value;
    const idF = document.getElementById('kd-ident').value;
    const dualF = document.getElementById('kd-dual').value;
    const sortVal = document.getElementById('kd-sort').value;
    const qRaw = (document.getElementById('kd-q').value || '').trim();
    const coord = parseCoordQuery(qRaw);
    const q = coord ? '' : qRaw.toLowerCase();

    let hits = [];
    if (mode === 'herv') {
      const src = kd.herv_rows;
      for (let i = 0; i < src.length; i++) {
        const r = src[i];
        if (cladeF && r[ci.clade] !== cladeF) continue;
        if (ocF && r[ci.overlap_class] !== ocF) continue;
        if (idF && r[ci.ident_tot] !== idF) continue;
        if (dualF) {
          const p1m = r[ci.p1_med_tot], p1c = r[ci.p1_cor_tot], p2m = r[ci.p2_med_tot], p2c = r[ci.p2_cor_tot], l2 = r[ci.l2fc_tot];
          if (dualF === 'med_fc1' && !(p1m > p1c && p2m > p2c && l2 >= 1)) continue;
          if (dualF === 'med_any' && !(p1m > p1c && p2m > p2c)) continue;
          if (dualF === 'cor_fc1' && !(p1c > p1m && p2c > p2m && l2 <= -1)) continue;
          if (dualF === 'cor_any' && !(p1c > p1m && p2c > p2m)) continue;
        }
        if (coord && (r[ci.chrom] !== coord.chrom || r[ci.end] < coord.start || r[ci.start] > coord.end)) continue;
        if (q && !`${r[ci.id]} ${r[ci.alias]} ${r[ci.overlap_genes]} ${r[ci.cytoband]} ${r[ci.clade]}`.toLowerCase().includes(q)) continue;
        hits.push(r);
      }
      hits.sort((a, b) => {
        switch (sortVal) {
          case 'cor_tot:-1': return b[ci.cor_tot] - a[ci.cor_tot];
          case 'l2fc:-1': return b[ci.l2fc_tot] - a[ci.l2fc_tot];
          case 'l2fc:1': return a[ci.l2fc_tot] - b[ci.l2fc_tot];
          case 'cnt:-1': return b[ci.sum_cnt_tot] - a[ci.sum_cnt_tot];
          case 'rc3:-1': return (b[ci.rc3_med_tpm] || 0) - (a[ci.rc3_med_tpm] || 0);
          default: return b[ci.med_tot] - a[ci.med_tot];
        }
      });
    } else {
      const src = kd.nonref_hervs;
      for (let i = 0; i < src.length; i++) {
        const r = src[i];
        if (cladeF && r.clade !== cladeF) continue;
        if (idF && r.ident_tot !== idF) continue;
        if (q && !`${r.id} ${r.alias} ${r.coord} ${r.clade}`.toLowerCase().includes(q)) continue;
        hits.push(r);
      }
      hits.sort((a, b) => {
        switch (sortVal) {
          case 'cor_tot:-1': return b.cor_tot - a.cor_tot;
          case 'l2fc:-1': return b.l2fc - a.l2fc;
          case 'l2fc:1': return a.l2fc - b.l2fc;
          case 'cnt:-1': return b.sum_cnt_tot - a.sum_cnt_tot;
          default: return b.med_tot - a.med_tot;
        }
      });
    }
    STATE.kid.filtered = hits;
    STATE.kid.page = page;
    setStatus('kd-status', `${hits.length.toLocaleString()} matching ${mode === 'herv' ? 'reference HERV/LTRs' : 'non-reference HERVs'}. Click any row for per-cohort medians and identifiability.`);
    renderKidneyPage();
    notifyExprUrlChange();
  }

  function renderKidneyPage() {
    const mode = STATE.kid.mode, hits = STATE.kid.filtered, ci = CACHE.kidney._ci;
    const totPages = Math.max(1, Math.ceil(hits.length / EXPR_PAGE_SIZE));
    const page = Math.max(1, Math.min(totPages, parseInt(STATE.kid.page, 10) || 1));
    STATE.kid.page = page;
    const slice = hits.slice((page - 1) * EXPR_PAGE_SIZE, page * EXPR_PAGE_SIZE);
    const th = document.getElementById('kd-thead'), tb = document.getElementById('kd-tbody');
    if (mode === 'herv') {
      th.innerHTML = '<tr><th>Locus / Clade</th><th class="num">Primary Total TPM<br/><span class="note-line" style="font-weight:400;">Med / Cor</span></th><th class="num">Secondary Non-GC<br/><span class="note-line" style="font-weight:400;">Med / Cor</span></th><th class="num">log2FC</th><th>Overlap Class</th><th>Identifiability</th><th class="num">recount3 GTEx<br/><span class="note-line" style="font-weight:400;">Med / Cor</span></th></tr>';
      tb.innerHTML = slice.length ? slice.map((r, i) => {
        const hsv = r[ci.host_sub_valid] === 1;
        return `<tr class="row-click" tabindex="0" role="button" data-kdi="${(page - 1) * EXPR_PAGE_SIZE + i}">
          <td><strong class="mono">${esc(r[ci.id])}</strong><span class="sub">${esc(r[ci.clade])} &middot; ${esc(r[ci.struct])} &middot; ${r[ci.len]} bp</span></td>
          <td class="mono num"><strong>${fmtTpm(r[ci.med_tot])}</strong> / ${fmtTpm(r[ci.cor_tot])}<span class="sub">p1 ${fmtTpm(r[ci.p1_med_tot])}/${fmtTpm(r[ci.p1_cor_tot])} &middot; p2 ${fmtTpm(r[ci.p2_med_tot])}/${fmtTpm(r[ci.p2_cor_tot])}</span></td>
          <td class="mono num">${fmtTpm(r[ci.med_non_gc])} / ${fmtTpm(r[ci.cor_non_gc])}${hsv ? '' : '<span class="sub" style="color:var(--warn);">use primary</span>'}</td>
          <td class="mono num">${Number(r[ci.l2fc_tot]).toFixed(2)}</td>
          <td>${overlapTagHtml(r[ci.overlap_class])}${r[ci.overlap_genes] ? `<span class="sub">${esc(trimText(r[ci.overlap_genes], 28))}</span>` : ''}</td>
          <td>${identTagHtml(r[ci.ident_tot])}<span class="sub">uniq ${(Number(r[ci.unique_frac_tot]) * 100).toFixed(0)}%</span></td>
          <td class="mono num">${fmtTpm(r[ci.rc3_med_tpm])} / ${fmtTpm(r[ci.rc3_cor_tpm])}</td>
        </tr>`;
      }).join('') : '<tr><td colspan="7" class="note-line" style="padding:18px;">No kidney HERV/LTR rows match.</td></tr>';
    } else {
      th.innerHTML = '<tr><th>Non-ref HERV</th><th>Insertion site</th><th class="num">Primary Total TPM (Med / Cor)</th><th class="num">Secondary Non-GC</th><th class="num">log2FC</th><th class="num">Nonzero (M / C)</th><th>Identifiability</th></tr>';
      tb.innerHTML = slice.length ? slice.map((r, i) => `<tr class="row-click" tabindex="0" role="button" data-kdi="${(page - 1) * EXPR_PAGE_SIZE + i}">
        <td><strong class="mono">${esc(r.id)}</strong><span class="sub">${esc(r.clade)} &middot; ${esc(r.struct)} &middot; ${r.len} bp</span></td>
        <td class="mono">${esc(r.coord)}</td>
        <td class="mono num"><strong>${fmtTpm(r.med_tot)}</strong> / ${fmtTpm(r.cor_tot)}</td>
        <td class="mono num">${fmtTpm(r.med_ind)} / ${fmtTpm(r.cor_ind)}</td>
        <td class="mono num">${Number(r.l2fc).toFixed(2)}</td>
        <td class="mono num">${r.n_nz_m}/6 · ${r.n_nz_c}/6</td>
        <td>${identTagHtml(r.ident_tot)}<span class="sub">uniq ${(r.unique_frac * 100).toFixed(0)}%</span></td>
      </tr>`).join('') : '<tr><td colspan="7" class="note-line" style="padding:18px;">No non-reference HERVs match.</td></tr>';
    }
    tb.querySelectorAll('tr[data-kdi]').forEach(tr => {
      tr.onclick = () => openKidneyDrawer(mode, hits[parseInt(tr.dataset.kdi, 10)]);
      bindRowClickKey(tr);
    });
    renderPager('kd-pager', page, totPages, hits.length, p => { STATE.kid.page = p; renderKidneyPage(); notifyExprUrlChange(); });
  }

  function openKidneyDrawer(mode, r) {
    const kd = CACHE.kidney;
    if (mode === 'herv') {
      const ci = kd._ci;
      const oc = r[ci.overlap_class];
      const note = OVERLAP_META[oc]?.note || '';
      const hsv = r[ci.host_sub_valid] === 1;
      const catTok = ++_exCatSlotSeq;
      const catMatch = findCatalogMatch(r[ci.chrom], r[ci.start], r[ci.end], r[ci.id], null, 'GRCh38', ci.strand != null ? r[ci.strand] : '');
      const catRec = (catMatch && (catMatch.kind === 'exact_id' || catMatch.kind === 'same_locus')) ? catMatch.rec : null;
      const catSchem = renderCatSchematicForExpr(catRec);
      const html = `<div data-ex-cs="${catTok}">${catSchem}</div><div class="sheet-sec"><h4>Dual-mode EM summary</h4>
        <dl class="kv">
          <dt>Locus</dt><dd class="mono">${esc(r[ci.id])}</dd>
          <dt>GRCh38</dt><dd class="mono">${esc(r[ci.chrom])}:${r[ci.start].toLocaleString()}–${r[ci.end].toLocaleString()} &middot; ${r[ci.len]} bp &middot; ${esc(r[ci.cytoband])}</dd>
          <dt>Clade / Struct</dt><dd>${esc(r[ci.clade])} &middot; ${esc(r[ci.struct])} (${esc(r[ci.alias])})</dd>
          <dt>Primary total TPM</dt><dd class="mono"><strong>Medulla ${fmtTpm(r[ci.med_tot])}</strong> &middot; Cortex ${fmtTpm(r[ci.cor_tot])} &middot; log2FC ${Number(r[ci.l2fc_tot]).toFixed(2)}</dd>
          <dt>Per-cohort total</dt><dd class="mono">PRJNA638927: ${fmtTpm(r[ci.p1_med_tot])} / ${fmtTpm(r[ci.p1_cor_tot])} &middot; PRJNA878298: ${fmtTpm(r[ci.p2_med_tot])} / ${fmtTpm(r[ci.p2_cor_tot])}</dd>
          <dt>Secondary non-GC</dt><dd class="mono">Medulla ${fmtTpm(r[ci.med_non_gc])} &middot; Cortex ${fmtTpm(r[ci.cor_non_gc])} ${hsv ? '<span class="ex-tag ex-tag-ok">host_sub_valid=1</span>' : '<span class="ex-tag ex-tag-warn">host_sub_valid=0 (use primary)</span>'}</dd>
          <dt>Counts (12 runs)</dt><dd class="mono">Total ${Number(r[ci.sum_cnt_tot]).toFixed(1)} (unique ${Number(r[ci.sum_uniq_tot]).toFixed(1)}) &middot; Non-GC ${Number(r[ci.sum_cnt_ind]).toFixed(1)}</dd>
          <dt>Overlap class</dt><dd>${overlapTagHtml(oc)} (${esc(r[ci.overlap_orient] || '—')}) ${r[ci.overlap_genes] ? `&middot; ${esc(r[ci.overlap_genes])}` : ''}<div class="note-line" style="margin-top:2px;">${esc(note)}</div></dd>
          ${r[ci.tss_tx_ids] ? `<dt>TSS transcripts</dt><dd class="mono" style="font-size:11px;word-break:break-word;">${esc(r[ci.tss_tx_ids])}</dd>` : ''}
          <dt>Identifiability</dt><dd>${identTagHtml(r[ci.ident_tot])} &middot; unique ${(Number(r[ci.unique_frac_tot]) * 100).toFixed(1)}% &middot; mean posterior ${Number(r[ci.mean_post_prob_tot]).toFixed(3)} &middot; equiv group ${r[ci.equiv_group_size_tot]}</dd>
          <dt>recount3 GTEx v8</dt><dd class="mono">Medulla ${fmtTpm(r[ci.rc3_med_tpm])} (n=4) &middot; Cortex ${fmtTpm(r[ci.rc3_cor_tpm])} (n=85) &middot; ${esc(r[ci.rc3_tier] || '—')}</dd>
        </dl>
        <div class="link-bar" style="margin-top:8px;"><span data-ex-cb="${catTok}">${renderCatalogLinkBtn(catMatch)}</span><a class="act-link" href="${ucscLink(r[ci.chrom], r[ci.start], r[ci.end])}" target="_blank" rel="noopener">UCSC hg38 ${bi('box-arrow-up-right', 11)}</a></div>
      </div>`;
      openExprDrawer(r[ci.id], `Kidney dual-EM · ${r[ci.clade]}`, html);
      hydrateExprCatalogSlot(catTok, r[ci.chrom], r[ci.start], r[ci.end], r[ci.id], null, ci.strand != null ? r[ci.strand] : '');
    } else {
      const samps = kd.samples || [];
      const items = samps.map((s, i) => ({
        label: `${s.srr} (${s.region === 'Kidney_Medulla' ? 'Med' : 'Cor'}, ${s.bioproject === 'PRJNA638927' ? 'p1' : 'p2'})`,
        val: r.per_sample_tot?.[i] || 0,
        color: s.region === 'Kidney_Medulla' ? '#0b57a4' : '#2c6e49',
        right: `${fmtTpm(r.per_sample_tot?.[i])} TPM (${Number(r.per_sample_cnt_tot?.[i] || 0).toFixed(1)} cnt)`,
      }));
      const maxV = Math.max(...items.map(x => x.val), 0.1);
      openExprDrawer(r.id, `Non-ref HERV · ${r.coord}`, `<div class="sheet-sec"><h4>Non-reference HERV summary</h4>
        <dl class="kv">
          <dt>ID / Alias</dt><dd class="mono">${esc(r.id)} (${esc(r.alias)})</dd>
          <dt>GRCh38 site</dt><dd class="mono">${esc(r.coord)} &middot; ${r.len} bp &middot; ${esc(r.src)}</dd>
          <dt>Primary total TPM</dt><dd class="mono">Medulla ${fmtTpm(r.med_tot)} &middot; Cortex ${fmtTpm(r.cor_tot)} &middot; log2FC ${Number(r.l2fc).toFixed(2)}</dd>
          <dt>Identifiability</dt><dd>${identTagHtml(r.ident_tot)} &middot; unique ${(r.unique_frac * 100).toFixed(1)}% &middot; mean posterior ${Number(r.mean_post_prob).toFixed(3)}</dd>
        </dl>
      </div>
      <div class="sheet-sec"><h4>Per-sample primary total TPM (12 runs)</h4>${renderBarList(items, maxV, { log: false })}</div>`);
    }
  }

  function exportKidney() {
    const kd = CACHE.kidney;
    if (!kd) return;
    const kMeta = { filters: describeExprFilters('kidney') };
    if (STATE.kid.mode === 'herv') {
      return exportTsv('PanDarkDB_kidney_dual_em_herv.tsv', kd.herv_cols, STATE.kid.filtered, STATE.kid.filtered.length, kMeta);
    }
    const hdr = ['id', 'src', 'clade', 'alias', 'struct', 'len', 'coord', 'med_tot', 'cor_tot', 'med_ind', 'cor_ind', 'l2fc', 'sum_cnt_tot', 'unique_frac', 'ident_tot'];
    return exportTsv('PanDarkDB_kidney_dual_em_nonref.tsv', hdr, STATE.kid.filtered, STATE.kid.filtered.length, { ...kMeta, mapRow: r => hdr.map(k => r[k]) });
  }

  // --- BROWSE VIEW 4: GENOME-WIDE RM 4.2.4 SHARDS ---
  window.initShardsView = async function () {
    const root = document.getElementById('view-browse-shards');
    if (!root) return;
    if (STATE.shardsInitPromise) {
      await STATE.shardsInitPromise;
      const bc = document.getElementById('browse-count');
      if (bc) bc.textContent = `${STATE.shards.filtered.length.toLocaleString()} shard rows`;
      return;
    }
    STATE.shardsInitPromise = (async () => {
      STATE.shardsInited = true;
      const tv = await loadTeVocab();
      const chrOpts = SHARD_CHROMS.map(c => `<option value="${c}" ${c === 'chr22' ? 'selected' : ''}>${c === 'alt_fix_unplaced' ? 'alt_fix_unplaced' : c}</option>`).join('');
      const cladeOpts = '<option value="">All clades</option>' + HERV_CLADES_ORDER.map(c => `<option value="${esc(c)}">${esc(c)}</option>`).join('');
      const teClsOpts = '<option value="">All RepeatMasker classes</option>' + (tv.classes || []).map((c, i) => `<option value="${i}">${esc(c)}</option>`).join('');

      root.innerHTML = `<div style="padding:10px 18px 24px;">
        <div class="note-line" style="margin-bottom:8px;">
          On-demand browser over the full <strong>RepeatMasker 4.2.4 / patched CONS-Dfam_4.0</strong> GRCh38.p14 rebuild and HPRC Rel. 2–3 non-reference clusters. Shards are fetched lazily per chromosome (every file &lt; 7 MB).
        </div>
        <div class="cond-bar ex-filters">
          <div style="display:flex;gap:6px;flex-wrap:wrap;width:100%;margin-bottom:4px;">
            <button type="button" class="btn btn-sm btn-primary" data-sh-ds="herv">Stitched HERV/LTRs (523,082 primary + alt)</button>
            <button type="button" class="btn btn-sm" data-sh-ds="te">All RM 4.2.4 TEs (5,777,551)</button>
            <button type="button" class="btn btn-sm" data-sh-ds="hml2">All GRCh38 HML-2 (1,259)</button>
            <button type="button" class="btn btn-sm" data-sh-ds="nonref">Non-ref HERV / LINE-1 (473)</button>
            <button type="button" class="btn btn-sm" data-sh-ds="nhrep">Non-HERV TE repeats &amp; SVA VNTRs (22,928)</button>
          </div>
          <label class="sh-chr-only">Chromosome <select id="sh-chr">${chrOpts}</select></label>
          <label class="sh-coord-only">Start <input id="sh-s" type="number" min="0" placeholder="any" style="width:100px;" /></label>
          <label class="sh-coord-only">End <input id="sh-e" type="number" min="0" placeholder="any" style="width:100px;" /></label>
          <label class="sh-herv-only">Clade <select id="sh-clade">${cladeOpts}</select></label>
          <label class="sh-herv-only">Structure
            <select id="sh-struct">
              <option value="">All</option>
              <option value="provirus_2ltr">2-LTR provirus / internal</option>
              <option value="provirus_1ltr">1-LTR provirus / internal</option>
              <option value="internal_only">Internal only</option>
              <option value="ltr_bearing_remnant">LTR-bearing remnant</option>
              <option value="solo_ltr">Solo-LTR</option>
              <option value="ltr_fragment">LTR fragment</option>
            </select>
          </label>
          <label class="sh-te-only" style="display:none;">RM class <select id="sh-tecls">${teClsOpts}</select></label>
          <label class="sh-hml2-only" style="display:none;">Polymorphism
            <select id="sh-pcls">
              <option value="">All</option>
              <option value="fixed_ref">Fixed in reference</option>
              <option value="polymorphic_provirus_to_solo_or_del">Provirus to solo-LTR / deletion</option>
              <option value="polymorphic_del">Polymorphic deletion</option>
              <option value="polymorphic_provirus_ins">Polymorphic provirus insertion</option>
              <option value="polymorphic_ins">Polymorphic insertion</option>
              <option value="polymorphic_solo_hiding_provirus">Solo-LTR hiding provirus</option>
              <option value="rare_sv">Rare structural variant</option>
            </select>
          </label>
          <label class="sh-nr-only" style="display:none;">Class
            <select id="sh-nrcls">
              <option value="">All</option>
              <option value="HML-2">HML-2 (59)</option>
              <option value="HERV_LTR">HERV_LTR (45)</option>
              <option value="LINE-1">LINE-1 (369)</option>
            </select>
          </label>
          <label class="sh-nh-only" style="display:none;">Mechanism
            <select id="sh-nhmech">
              <option value="">All (22,928)</option>
              <option value="SVA_VNTR_POLYMORPHIC">SVA VNTR polymorphic (2,148)</option>
              <option value="SVA_TANDEM_CLUSTER">SVA tandem cluster (26)</option>
              <option value="L1_TANDEM_CLUSTER">LINE-1 tandem cluster (15,282)</option>
              <option value="L1_SEGDUP_CLUSTER">LINE-1 segdup cluster (940)</option>
              <option value="ALU_TANDEM_CLUSTER">Alu tandem cluster (4,532)</option>
            </select>
          </label>
          <label class="sh-nh-only" style="display:none;">Class
            <select id="sh-nhcls">
              <option value="">All</option>
              <option value="SVA">SVA</option>
              <option value="LINE-1">LINE-1</option>
              <option value="Alu">Alu</option>
            </select>
          </label>
          <label class="sh-nh-only" style="display:none;">Min copies <input id="sh-nhn" type="number" min="1" placeholder="1" style="width:62px;" /></label>
          <label class="sh-nh-only" style="display:none;">Min |&Delta;bp| <input id="sh-nhdl" type="number" min="0" placeholder="0" style="width:76px;" /></label>
          <label class="sh-nh-only" style="display:none;flex-direction:row;align-items:center;gap:4px;"><input id="sh-nhpoly" type="checkbox" checked /> Polymorphic only</label>
          <label class="sh-nh-only" style="display:none;flex-direction:row;align-items:center;gap:4px;"><input id="sh-nhnosd" type="checkbox" /> Exclude segdup</label>
          <label>Search <input id="sh-q" type="text" placeholder="Subfamily, ID, band, chr:start-end" style="width:200px;" /></label>
          <button type="button" class="btn btn-sm btn-primary" id="sh-apply">Load / Filter</button>
          <button type="button" class="act-link" id="sh-export">Export TSV</button>
        </div>
        <div id="sh-status" class="note-line" style="margin:4px 0 8px;"></div>
        <div class="table-wrap">
          <table>
            <thead id="sh-thead"></thead>
            <tbody id="sh-tbody"></tbody>
          </table>
        </div>
        <div class="pager" id="sh-pager"></div>
      </div>`;

      root.querySelectorAll('[data-sh-ds]').forEach(btn => {
        btn.onclick = () => {
          STATE.shards.ds = btn.dataset.shDs;
          root.querySelectorAll('[data-sh-ds]').forEach(b => b.classList.toggle('btn-primary', b === btn));
          updateShardControlVisibility();
          runShards(1);
        };
      });
      document.getElementById('sh-apply').onclick = () => runShards(1);
      document.getElementById('sh-chr').onchange = () => runShards(1);
      document.getElementById('sh-q').onkeydown = e => { if (e.key === 'Enter') runShards(1); };
      ['sh-clade', 'sh-struct', 'sh-tecls', 'sh-pcls', 'sh-nrcls', 'sh-nhmech', 'sh-nhcls', 'sh-nhpoly', 'sh-nhnosd'].forEach(id => {
        document.getElementById(id).onchange = () => runShards(1);
      });
      document.getElementById('sh-export').onclick = exportShards;
      root.querySelectorAll('[data-sh-ds]').forEach(b => b.classList.toggle('btn-primary', b.dataset.shDs === STATE.shards.ds));
      updateShardControlVisibility();
      await runShards(1);
    })();
    return STATE.shardsInitPromise;
  };

  function updateShardControlVisibility() {
    const ds = STATE.shards.ds;
    document.querySelectorAll('.sh-chr-only').forEach(el => { el.style.display = (ds === 'herv' || ds === 'te') ? '' : 'none'; });
    document.querySelectorAll('.sh-herv-only').forEach(el => { el.style.display = ds === 'herv' ? '' : 'none'; });
    document.querySelectorAll('.sh-te-only').forEach(el => { el.style.display = ds === 'te' ? '' : 'none'; });
    document.querySelectorAll('.sh-hml2-only').forEach(el => { el.style.display = ds === 'hml2' ? '' : 'none'; });
    document.querySelectorAll('.sh-nr-only').forEach(el => { el.style.display = ds === 'nonref' ? '' : 'none'; });
    document.querySelectorAll('.sh-nh-only').forEach(el => { el.style.display = ds === 'nhrep' ? '' : 'none'; });
  }

  async function runShards(page = 1) {
    const ds = STATE.shards.ds;
    const qEl = document.getElementById('sh-q');
    if (!qEl) return;
    const qRaw = (qEl.value || '').trim();
    const coord = parseCoordQuery(qRaw);
    if (coord && (ds === 'herv' || ds === 'te') && SHARD_CHROMS.includes(coord.chrom)) {
      document.getElementById('sh-chr').value = coord.chrom;
      document.getElementById('sh-s').value = coord.start;
      document.getElementById('sh-e').value = coord.end;
    }
    const chrom = document.getElementById('sh-chr').value;
    STATE.shards.chrom = chrom;
    const isAlt = chrom === 'alt_fix_unplaced';
    const sF = parseInt(document.getElementById('sh-s').value, 10) || 0;
    const eRaw = document.getElementById('sh-e').value;
    const eF = eRaw === '' ? Infinity : parseInt(eRaw, 10);
    const q = coord ? '' : qRaw.toLowerCase();

    let hits = [];
    try {
      if (ds === 'herv') {
        setStatus('sh-status', `Loading stitched HERV/LTR shard ${chrom}...`);
        const src = await loadHervShard(chrom);
        const cladeF = document.getElementById('sh-clade').value;
        const structF = document.getElementById('sh-struct').value;
        for (let i = 0; i < src.length; i++) {
          const r = src[i];
          const c = isAlt ? r[1] : chrom;
          const s = isAlt ? r[2] : r[1];
          const e = isAlt ? r[3] : r[2];
          const clade = r[5], sub = r[6], struct = r[7];
          if (e < sF || s > eF) continue;
          if (cladeF && clade !== cladeF) continue;
          if (structF && struct !== structF) continue;
          if (q && !`${r[0]} ${c} ${isAlt ? '' : r[4]} ${clade} ${sub} ${struct}`.toLowerCase().includes(q)) continue;
          hits.push(r);
        }
      } else if (ds === 'te') {
        setStatus('sh-status', `Loading RM 4.2.4 TE shard ${chrom}...`);
        const src = await loadTeShard(chrom);
        const tv = CACHE.teVocab;
        const clsRaw = document.getElementById('sh-tecls').value;
        const clsIdx = clsRaw === '' ? -1 : parseInt(clsRaw, 10);
        for (let i = 0; i < src.length; i++) {
          const r = src[i];
          const off = isAlt ? 1 : 0;
          const s = r[off], e = r[off + 1], ci = r[off + 3], ri = r[off + 4];
          if (e < sF || s > eF) continue;
          if (clsIdx >= 0 && ci !== clsIdx) continue;
          if (q) {
            const rep = tv.repeats[ri] || '';
            const cl = tv.classes[ci] || '';
            const contig = isAlt ? r[0] : chrom;
            if (!rep.toLowerCase().includes(q) && !cl.toLowerCase().includes(q) && !contig.toLowerCase().includes(q)) continue;
          }
          hits.push(r);
        }
      } else if (ds === 'hml2') {
        setStatus('sh-status', 'Loading all 1,259 GRCh38 HML-2 loci...');
        const src = await loadRm424Hml2();
        const pclsF = document.getElementById('sh-pcls').value;
        for (let i = 0; i < src.length; i++) {
          const r = src[i];
          if (coord && (r.c !== coord.chrom || r.e < coord.start || r.s > coord.end)) continue;
          if (r.e < sF || r.s > eF) continue;
          if (pclsF && r.pcls !== pclsF) continue;
          if (q && !`${r.id} ${r.c} ${r.cb} ${r.sub} ${r.stype} ${r.pcls}`.toLowerCase().includes(q)) continue;
          hits.push(r);
        }
      } else if (ds === 'nhrep') {
        setStatus('sh-status', 'Loading 22,928 non-HERV TE repeat & SVA VNTR loci (~0.84 MB once)...');
        const doc = await loadNonhervRepeats();
        const src = doc.loci || [];
        const mechF = document.getElementById('sh-nhmech').value;
        const clsF = document.getElementById('sh-nhcls').value;
        const minN = parseInt(document.getElementById('sh-nhn').value, 10) || 1;
        const minDl = parseInt(document.getElementById('sh-nhdl').value, 10) || 0;
        const polyOnly = document.getElementById('sh-nhpoly').checked;
        const noSd = document.getElementById('sh-nhnosd').checked;
        for (let i = 0; i < src.length; i++) {
          const r = src[i];
          if (coord && (r.c !== coord.chrom || r.e < coord.start || r.s > coord.end)) continue;
          if (r.e < sF || r.s > eF) continue;
          if (mechF && r.mech !== mechF) continue;
          if (clsF && r.cls !== clsF) continue;
          if ((r.n || 1) < minN) continue;
          if (polyOnly && !r.poly) continue;
          if (noSd && r.sd) continue;
          const absDl = Math.max(Math.abs(r.max_dl || 0), Math.abs(r.min_dl || 0));
          if (minDl > 0 && absDl < minDl) continue;
          if (q && !`${r.id} ${r.c} ${r.cls} ${r.sub} ${r.mech}`.toLowerCase().includes(q)) continue;
          hits.push(r);
        }
        hits.sort((a, b) => (Number(b.poly) - Number(a.poly)) || (Math.max(Math.abs(b.max_dl || 0), Math.abs(b.min_dl || 0)) - Math.max(Math.abs(a.max_dl || 0), Math.abs(a.min_dl || 0))) || ((b.n || 0) - (a.n || 0)));
      } else {
        setStatus('sh-status', 'Loading 473 non-reference HERV / LINE-1 clusters...');
        const src = await loadNonref473();
        const nrF = document.getElementById('sh-nrcls').value;
        for (let i = 0; i < src.length; i++) {
          const r = src[i];
          if (coord && (r.c !== coord.chrom || r.e < coord.start || r.s > coord.end)) continue;
          if (r.e < sF || r.s > eF) continue;
          if (nrF && r.cls !== nrF) continue;
          if (q && !`${r.id} ${r.c} ${r.cls} ${r.sub} ${r.members} ${(r.srcs || []).join(' ')}`.toLowerCase().includes(q)) continue;
          hits.push(r);
        }
      }
    } catch (err) {
      setStatus('sh-status', `Error: ${err.message}`, true);
      return;
    }

    STATE.shards.filtered = hits;
    STATE.shards.page = page;
    STATE.shards.lastLoadedDs = ds;
    STATE.shards.lastLoadedChrom = (ds === 'herv' || ds === 'te') ? chrom : '';
    STATE.shards.activeFilters = describeExprFilters('shards');
    setStatus('sh-status', `${hits.length.toLocaleString()} matching row${hits.length === 1 ? '' : 's'}${(ds === 'herv' || ds === 'te') ? ` on ${chrom}` : ''}.`);
    const bc = document.getElementById('browse-count');
    if (bc) bc.textContent = `${hits.length.toLocaleString()} shard rows`;
    renderShardsPage();
  }

  function renderShardsPage() {
    const ds = STATE.shards.ds, chrom = STATE.shards.chrom, isAlt = chrom === 'alt_fix_unplaced';
    const hits = STATE.shards.filtered, page = STATE.shards.page;
    const slice = hits.slice((page - 1) * EXPR_PAGE_SIZE, page * EXPR_PAGE_SIZE);
    const th = document.getElementById('sh-thead'), tb = document.getElementById('sh-tbody');

    if (ds === 'herv') {
      th.innerHTML = '<tr><th>Locus ID</th><th>GRCh38</th><th>Clade / Subfamily</th><th>Structure</th><th class="num">Exonic bp</th><th class="num">Div %</th><th>Link</th></tr>';
      tb.innerHTML = slice.length ? slice.map(r => {
        const c = isAlt ? r[1] : chrom, s = isAlt ? r[2] : r[1], e = isAlt ? r[3] : r[2], st = (isAlt ? r[4] : r[3]) ? '+' : '-';
        const band = isAlt ? 'alt/unplaced' : r[4];
        return `<tr>
          <td class="mono">${esc(r[0])}</td>
          <td class="mono">${esc(c)}:${s.toLocaleString()}–${e.toLocaleString()} (${st})<span class="sub">${esc(band)}</span></td>
          <td><strong>${esc(r[5])}</strong><span class="sub">${esc(r[6])}</span></td>
          <td>${esc(r[7])}<span class="sub">${r[11]} seg${r[11] === 1 ? '' : 's'}</span></td>
          <td class="mono num">${r[8].toLocaleString()}</td>
          <td class="mono num">${(r[9] / 10).toFixed(1)}%</td>
          <td>${(() => { const m = findCatalogRecord(c, s, e, r[0], null, 'GRCh38', st); return m ? `<button type="button" class="act-link" onclick="openRecordSheet(DB.byUid['${esc(m.uid)}'])">Open</button><span class="sep-dot">&middot;</span>` : ''; })()}<a class="act-link" href="${ucscLink(c, s, e)}" target="_blank" rel="noopener">UCSC</a></td>
        </tr>`;
      }).join('') : '<tr><td colspan="7" class="note-line" style="padding:18px;">No HERV/LTR rows match.</td></tr>';
    } else if (ds === 'te') {
      const tv = CACHE.teVocab;
      th.innerHTML = '<tr><th>Repeat</th><th>Class / Family</th><th>GRCh38</th><th class="num">Length</th><th class="num">Div %</th><th class="num">SW</th><th>Link</th></tr>';
      tb.innerHTML = slice.length ? slice.map(r => {
        const off = isAlt ? 1 : 0;
        const c = isAlt ? r[0] : chrom, s = r[off], e = r[off + 1], st = r[off + 2] ? '+' : '-';
        const cl = tv.classes[r[off + 3]] || '', rep = tv.repeats[r[off + 4]] || '';
        return `<tr>
          <td class="mono"><strong>${esc(rep)}</strong></td>
          <td>${esc(cl)}</td>
          <td class="mono">${esc(c)}:${s.toLocaleString()}–${e.toLocaleString()} (${st})</td>
          <td class="mono num">${(e - s + 1).toLocaleString()} bp</td>
          <td class="mono num">${(r[off + 5] / 10).toFixed(1)}%</td>
          <td class="mono num">${r[off + 6]}</td>
          <td><a class="act-link" href="${ucscLink(c, s, e)}" target="_blank" rel="noopener">UCSC</a></td>
        </tr>`;
      }).join('') : '<tr><td colspan="7" class="note-line" style="padding:18px;">No TE rows match.</td></tr>';
    } else if (ds === 'hml2') {
      th.innerHTML = '<tr><th>HML-2 ID</th><th>GRCh38 / Band</th><th>Subfamily / Struct</th><th class="num">Span bp</th><th class="num">Div %</th><th>HPRC Polymorphism</th><th class="num">Del / Ins AF</th></tr>';
      tb.innerHTML = slice.length ? slice.map(r => `<tr>
        <td class="mono"><strong>${esc(r.id)}</strong></td>
        <td class="mono">${esc(r.c)}:${r.s.toLocaleString()}–${r.e.toLocaleString()} (${esc(r.st)})<span class="sub">${esc(r.cb)}</span></td>
        <td>${esc(r.sub)}<span class="sub">${esc(r.stype)}</span></td>
        <td class="mono num">${r.span_bp.toLocaleString()}</td>
        <td class="mono num">${Number(r.div).toFixed(1)}%</td>
        <td><span class="ex-tag ${r.pcls === 'fixed_ref' ? 'ex-tag-muted' : 'ex-tag-accent'}">${esc(r.pcls)}</span></td>
        <td class="mono num">${(r.del_af * 100).toFixed(1)}% / ${(r.ins_af * 100).toFixed(1)}%${(() => { const m = findCatalogRecord(r.c, r.s, r.e, r.id, null, 'GRCh38', r.st); return m ? `<span class="sub"><button type="button" class="act-link" onclick="openRecordSheet(DB.byUid['${esc(m.uid)}'])">Open &rarr;</button></span>` : ''; })()}</td>
      </tr>`).join('') : '<tr><td colspan="7" class="note-line" style="padding:18px;">No HML-2 loci match.</td></tr>';
    } else if (ds === 'nhrep') {
      const mechNice = {
        SVA_VNTR_POLYMORPHIC: 'SVA VNTR poly',
        SVA_TANDEM_CLUSTER: 'SVA cluster',
        L1_TANDEM_CLUSTER: 'LINE-1 cluster',
        L1_SEGDUP_CLUSTER: 'LINE-1 segdup',
        ALU_TANDEM_CLUSTER: 'Alu cluster',
      };
      th.innerHTML = '<tr><th>Locus</th><th>Mechanism / Class</th><th>GRCh38</th><th class="num">Copies / Span</th><th class="num">HPRC Rel. 2 &Delta;bp</th><th class="num">SV AF (AN)</th><th>Flags</th></tr>';
      tb.innerHTML = slice.length ? slice.map((r, idx) => {
        const gIdx = (page - 1) * EXPR_PAGE_SIZE + idx;
        const dlStr = (r.poly || r.reg_sv)
          ? `${r.min_dl < 0 ? r.min_dl.toLocaleString() : '0'} to ${r.max_dl > 0 ? '+' + r.max_dl.toLocaleString() : '0'} bp`
          : '—';
        const afStr = r.sv_an ? `${((r.sv_af || 0) * 100).toFixed(1)}% (${r.sv_an})` : '—';
        const flags = [
          r.poly ? '<span class="ex-tag ex-tag-accent">local poly</span>' : '',
          r.reg_sv ? '<span class="ex-tag ex-tag-warn">regional SV</span>' : '',
          r.sd ? '<span class="ex-tag ex-tag-muted">segdup</span>' : '',
        ].filter(Boolean).join(' ');
        return `<tr style="cursor:pointer;" onclick="window.openNonhervRepeatSheet(${gIdx})">
          <td class="mono"><strong>${esc(r.sub)}</strong><span class="sub">${esc(r.id)}</span></td>
          <td><span class="ex-tag ${r.cls === 'SVA' ? 'ex-tag-info' : (r.cls === 'LINE-1' ? 'ex-tag-accent' : 'ex-tag-muted')}">${esc(mechNice[r.mech] || r.mech)}</span><span class="sub">${esc(r.cls)}</span></td>
          <td class="mono">${esc(r.c)}:${r.s.toLocaleString()}–${r.e.toLocaleString()} (${esc(r.st || '.')})</td>
          <td class="mono num">${r.n} &middot; ${r.bp.toLocaleString()} bp</td>
          <td class="mono num">${dlStr}</td>
          <td class="mono num">${afStr}</td>
          <td>${flags || '<span class="note-line">fixed</span>'}</td>
        </tr>`;
      }).join('') : '<tr><td colspan="7" class="note-line" style="padding:18px;">No non-HERV repeat loci match.</td></tr>';
    } else {
      th.innerHTML = '<tr><th>Cluster ID</th><th>Class / Subfamily</th><th>GRCh38 site</th><th class="num">Modal / Max len</th><th class="num">Carriers (np/nh)</th><th>Sources</th><th>Link</th></tr>';
      tb.innerHTML = slice.length ? slice.map(r => `<tr>
        <td class="mono"><strong>${esc(String(r.id).replace(/_new$/i, ''))}</strong></td>
        <td><span class="ex-tag ${r.cls === 'HML-2' ? 'ex-tag-danger' : (r.cls === 'HERV_LTR' ? 'ex-tag-accent' : 'ex-tag-muted')}">${esc(r.cls)}</span><span class="sub">${esc(r.sub)}</span></td>
        <td class="mono">${esc(r.c)}:${r.s.toLocaleString()}–${r.e.toLocaleString()}</td>
        <td class="mono num">${(r.mod_len || 0).toLocaleString()} / ${(r.max_len || 0).toLocaleString()} bp</td>
        <td class="mono num">${r.np != null && r.nh ? `${r.np}/${r.nh} (${((r.np / r.nh) * 100).toFixed(1)}%)` : '—'}</td>
        <td style="font-size:11.5px;">${esc((r.srcs || []).join(', '))}</td>
        <td><a class="act-link" href="${ucscLink(r.c, r.s, r.e, 500)}" target="_blank" rel="noopener">UCSC</a></td>
      </tr>`).join('') : '<tr><td colspan="7" class="note-line" style="padding:18px;">No non-reference clusters match.</td></tr>';
    }
    renderPager('sh-pager', page, Math.max(1, Math.ceil(hits.length / EXPR_PAGE_SIZE)), hits.length, p => { STATE.shards.page = p; renderShardsPage(); });
  }

  function exportShards() {
    const ds = STATE.shards.lastLoadedDs || STATE.shards.ds;
    const chrom = (ds === 'herv' || ds === 'te') ? (STATE.shards.lastLoadedChrom || STATE.shards.chrom) : '';
    const isAlt = chrom === 'alt_fix_unplaced';
    const hits = STATE.shards.filtered;
    const total = hits.length;
    const sMeta = { filters: STATE.shards.activeFilters || describeExprFilters('shards') };
    if (ds === 'herv') {
      return exportTsv(`PanDarkDB_rm424_herv_${chrom}.tsv`, ['id', 'chrom', 'start', 'end', 'strand', 'cytoband', 'clade', 'subfamily', 'structure', 'exonic_bp', 'div_pct', 'sw', 'n_segs'],
        hits, total, { ...sMeta, mapRow: r => [r[0], isAlt ? r[1] : chrom, isAlt ? r[2] : r[1], isAlt ? r[3] : r[2], (isAlt ? r[4] : r[3]) ? '+' : '-', isAlt ? '' : r[4], r[5], r[6], r[7], r[8], (r[9] / 10).toFixed(1), r[10], r[11]] });
    }
    if (ds === 'te') {
      const tv = CACHE.teVocab;
      return exportTsv(`PanDarkDB_rm424_te_${chrom}.tsv`, ['chrom', 'start', 'end', 'strand', 'class_family', 'repeat', 'div_pct', 'sw', 'rm_id'],
        hits, total, { ...sMeta, mapRow: r => { const o = isAlt ? 1 : 0; return [isAlt ? r[0] : chrom, r[o], r[o + 1], r[o + 2] ? '+' : '-', tv.classes[r[o + 3]], tv.repeats[r[o + 4]], (r[o + 5] / 10).toFixed(1), r[o + 6], r[o + 7]]; } });
    }
    if (ds === 'hml2') {
      const hdr = ['id', 'c', 's', 'e', 'st', 'cb', 'sub', 'stype', 'ex_bp', 'span_bp', 'div', 'pcls', 'del_af', 'ins_af', 'sv_n'];
      return exportTsv('PanDarkDB_rm424_hml2_1259.tsv', hdr, hits, total, { ...sMeta, mapRow: r => hdr.map(k => r[k]) });
    }
    if (ds === 'nhrep') {
      const hdr = ['id', 'cls', 'mech', 'c', 's', 'e', 'st', 'n', 'sub', 'bp', 'spacers', 'sd', 'sv_af', 'sv_an', 'min_dl', 'max_dl', 'n_alleles', 'poly', 'reg_sv'];
      return exportTsv('PanDarkDB_nonherv_te_repeats.tsv', hdr, hits, total, { ...sMeta, mapRow: r => hdr.map(k => Array.isArray(r[k]) ? r[k].join(',') : r[k]) });
    }
    const hdr = ['id', 'c', 's', 'e', 'cls', 'sub', 'mod_len', 'max_len', 'np', 'nh', 'nsrc', 'srcs', 'members', 'notes'];
    return exportTsv('PanDarkDB_nonref_herv_473.tsv', hdr, hits, total, { ...sMeta, mapRow: r => hdr.map(k => Array.isArray(r[k]) ? r[k].join(',') : r[k]) });
  }

  window.openNonhervRepeatSheet = function (idx) {
    const r = STATE.shards.filtered?.[idx];
    if (!r) return;
    let svg = '';
    if (r.mech === 'SVA_VNTR_POLYMORPHIC') {
      const dlTxt = `${r.min_dl < 0 ? r.min_dl.toLocaleString() : '0'} to ${r.max_dl > 0 ? '+' + r.max_dl.toLocaleString() : '0'} bp`;
      svg = `<svg viewBox="0 0 540 76" width="100%" style="display:block;">
        <text x="4" y="13" font-size="9.2" font-weight="600" fill="#475569">${esc(r.sub)} composite SVA retroposon · ${r.bp.toLocaleString()} bp in GRCh38 · internal VNTR length variation</text>
        <rect x="6" y="24" width="66" height="24" rx="1" fill="#475569"/><text x="39" y="39" text-anchor="middle" font-size="7.8" fill="#fff">(CCCTCT)n</text>
        <rect x="74" y="24" width="84" height="24" rx="1" fill="#2c4c76"/><text x="116" y="39" text-anchor="middle" font-size="8" fill="#fff">Alu-like</text>
        <rect x="160" y="24" width="188" height="24" rx="1" fill="#0b57a4" stroke="#1e3a8a" stroke-width="1"/><text x="254" y="36" text-anchor="middle" font-size="8.2" font-weight="700" fill="#fff">Polymorphic VNTR</text><text x="254" y="45" text-anchor="middle" font-size="6.9" fill="#dbeafe">${esc(dlTxt)} (${r.n_alleles || 1} SV allele${r.n_alleles === 1 ? '' : 's'})</text>
        <rect x="350" y="24" width="128" height="24" rx="1" fill="#945200"/><text x="414" y="39" text-anchor="middle" font-size="8" fill="#fff">SINE-R (HERV-K)</text>
        <rect x="480" y="24" width="54" height="24" rx="1" fill="#cbd5e1"/><text x="507" y="39" text-anchor="middle" font-size="7.8" fill="#1e293b">Poly(A)</text>
        <text x="270" y="64" text-anchor="middle" font-size="7.4" fill="#64748b">Mechanism: slippage / unequal crossing-over inside the GC-rich VNTR domain (distinct from LTR-mediated HERV tandem arrays)</text>
      </svg>`;
    } else {
      const n = Math.max(1, r.n || 1);
      const sp = Array.isArray(r.spacers) ? r.spacers : [];
      const col = r.cls === 'SVA' ? '#945200' : (r.cls === 'LINE-1' ? '#0b57a4' : '#2c4c76');
      const plotX = 12, plotW = 516;
      const totSp = sp.reduce((a, b) => a + Math.max(0, b), 0);
      const copyW = Math.max(10, (plotW - Math.min(plotW * 0.45, Math.max(0, n - 1) * 18)) / n);
      const spW = n > 1 ? Math.max(4, (plotW - copyW * n) / (n - 1)) : 0;
      let cx = plotX, parts = '';
      for (let i = 0; i < n; i++) {
        parts += `<rect x="${cx.toFixed(1)}" y="26" width="${Math.max(4, copyW - 1).toFixed(1)}" height="22" rx="1" fill="${col}"/>`;
        if (copyW >= 20) parts += `<text x="${(cx + copyW / 2).toFixed(1)}" y="40" text-anchor="middle" font-size="7.3" font-weight="600" fill="#fff">${i + 1} (${esc(r.st || '+')})</text>`;
        cx += copyW;
        if (i < n - 1) {
          const sbp = sp[i] ?? 0;
          const sl = sbp >= 1000 ? `${(sbp / 1000).toFixed(1)}kb` : `${sbp}bp`;
          parts += `<line x1="${cx.toFixed(1)}" y1="37" x2="${(cx + spW).toFixed(1)}" y2="37" stroke="#64748b" stroke-width="1.2" stroke-dasharray="2.5,2"/>`;
          if (spW >= 18) parts += `<text x="${(cx + spW / 2).toFixed(1)}" y="33" text-anchor="middle" font-size="6" fill="#475569">${sl}</text>`;
          cx += spW;
        }
      }
      svg = `<svg viewBox="0 0 540 76" width="100%" style="display:block;">
        <text x="4" y="13" font-size="9.2" font-weight="600" fill="#475569">${esc(r.sub)} (${esc(r.cls)}) · ${n} same-strand copies in GRCh38 · total span ${r.bp.toLocaleString()} bp${totSp ? ` (spacers sum ${totSp.toLocaleString()} bp)` : ''}</text>
        ${parts}
        <text x="270" y="64" text-anchor="middle" font-size="7.4" fill="#64748b">${r.sd ? 'Overlaps GRCh38 segmental duplication' : 'Local tandem cluster (dashed = intervening genomic DNA)'} · all copies same color (homologous subfamily)</text>
      </svg>`;
    }
    const body = `<div class="sheet-sec"><h4>Repeat cluster architecture</h4><div class="svg-flat">${svg}</div></div>
      <div class="sheet-sec"><h4>Summary &amp; HPRC Rel. 2 variation</h4>
      <dl class="kv">
        <dt>Locus ID</dt><dd class="mono">${esc(r.id)}</dd>
        <dt>Mechanism</dt><dd>${esc(r.mech.replace(/_/g, ' '))}</dd>
        <dt>Class / Subfamily</dt><dd>${esc(r.cls)} &middot; <strong>${esc(r.sub)}</strong></dd>
        <dt>GRCh38 coords</dt><dd class="mono">${esc(r.c)}:${r.s.toLocaleString()}–${r.e.toLocaleString()} (${esc(r.st || '.')}) &middot; ${r.bp.toLocaleString()} bp</dd>
        <dt>GRCh38 copies</dt><dd>${r.n}${Array.isArray(r.spacers) && r.spacers.length ? ` (spacers: ${r.spacers.map(v => v.toLocaleString() + ' bp').join(', ')})` : ''}</dd>
        <dt>HPRC Rel. 2 SVs</dt><dd>${r.poly ? `<strong>Locus-contained polymorphic</strong>` : (r.reg_sv ? 'Encompassing regional SV only' : 'Fixed in HPRC Rel. 2 wave VCF')} &middot; AF ${r.sv_an ? ((r.sv_af || 0) * 100).toFixed(2) + '% (' + r.sv_an + ' haps)' : '—'} &middot; &Delta;bp ${r.min_dl} to ${r.max_dl > 0 ? '+' + r.max_dl : r.max_dl}</dd>
        <dt>Segmental dup</dt><dd>${r.sd ? 'Yes (overlaps UCSC genomicSuperDups)' : 'No'}</dd>
        <dt>Target-site dup (TSD)</dt><dd><span class="note-line">Not resolved in cluster scan</span></dd>
      </dl>
      <div class="link-bar" style="margin-top:8px;"><a class="act-link" href="${ucscLink(r.c, r.s, r.e, 500)}" target="_blank" rel="noopener">Open in UCSC hg38</a></div></div>`;
    openExprDrawer(`${r.sub} (${r.n} cop${r.n === 1 ? 'y' : 'ies'})`, `${r.cls} · ${r.c}:${r.s.toLocaleString()}–${r.e.toLocaleString()}`, body);
  };

  window.openNonhervRepeatsBrowser = function () {
    STATE.shards.ds = 'nhrep';
    if (typeof window.switchTab === 'function') window.switchTab('browse');
    if (typeof window.setBrowseView === 'function') window.setBrowseView('shards');
    window.initShardsView().then(() => {
      const root = document.getElementById('view-browse-shards');
      if (root) root.querySelectorAll('[data-sh-ds]').forEach(b => b.classList.toggle('btn-primary', b.dataset.shDs === 'nhrep'));
      updateShardControlVisibility();
      if (STATE.shards.lastLoadedDs !== 'nhrep') runShards(1);
    });
  };

  if (typeof window.__panExprModuleReady === 'function') window.__panExprModuleReady();
})();
