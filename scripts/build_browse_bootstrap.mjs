#!/usr/bin/env node
/**
 * Generate deterministic docs/data/browse_bootstrap.json.gz (~15 KB) directly
 * from docs/js/app.js's exact buildUnifiedIndex + computeFacetCounts logic and
 * the live files in docs/data/ (zero duplicated business logic, no release_id
 * embedded so manifest hashing remains acyclic).
 */
import fs from 'fs';
import path from 'path';
import zlib from 'zlib';
import vm from 'vm';
import { fileURLToPath } from 'url';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const ROOT = path.resolve(__dirname, '..');
const DOCS = path.join(ROOT, 'docs');
const DATA = path.join(DOCS, 'data');
const OUT_PATH = path.join(DATA, 'browse_bootstrap.json.gz');
const PAGE_SIZE = 50;

function loadJson(fname) {
  const fp = path.join(DATA, fname);
  const buf = fs.readFileSync(fp);
  if (buf.length >= 2 && buf[0] === 0x1f && buf[1] === 0x8b) {
    return JSON.parse(zlib.gunzipSync(buf).toString('utf8'));
  }
  return JSON.parse(buf.toString('utf8'));
}

const appSrc = fs.readFileSync(path.join(DOCS, 'js', 'app.js'), 'utf8');
const cut = appSrc.indexOf('\n// =====================================================================\n// CRYSTAL-CLEAR EXPORTS');
if (cut < 0) throw new Error('Could not locate CRYSTAL-CLEAR EXPORTS sentinel in docs/js/app.js');

const dummyEl = () => ({
  addEventListener() {},
  removeEventListener() {},
  classList: { toggle() {}, add() {}, remove() {}, contains() { return false; } },
  style: {},
  setAttribute() {},
  getAttribute() { return null; },
  value: '',
  checked: false,
  innerHTML: '',
  textContent: '',
  options: [],
  selectedIndex: -1,
});

const ctx = {
  console, Math, Date, Number, String, Boolean, Array, Object, Set, Map, RegExp, JSON, Promise, Error, Intl,
  URLSearchParams, parseInt, parseFloat, isNaN, isFinite, encodeURIComponent, decodeURIComponent,
  setTimeout: () => 0,
  clearTimeout: () => {},
  performance: { now: () => 0 },
  window: { location: { hash: '' }, addEventListener() {}, history: { pushState() {}, replaceState() {} } },
  history: { pushState() {}, replaceState() {} },
  document: { getElementById: dummyEl, querySelectorAll: () => [], addEventListener() {}, createElement: dummyEl },
  fetch: () => Promise.reject(new Error('network disabled in bootstrap generator')),
};

vm.runInNewContext(appSrc.slice(0, cut) + '\nglobalThis.__DB = DB;\nglobalThis.__FACETS = () => CATALOG_FACET_TOTALS;', ctx);

const fiberFire = loadJson('fiberseq_fire.json.gz');
const cytoIdx = ctx.buildCytobandIndex(loadJson('cytobands_hg38.json'));

await ctx.buildUnifiedIndex(
  loadJson('ncorfs.json.gz'),
  loadJson('noncoding_1992.json.gz'),
  loadJson('te_loci.json.gz'),
  loadJson('te_orfs_16013.json.gz'),
  loadJson('poly_traits.json.gz'),
  [],
  loadJson('epigenome_76.json'),
  loadJson('gwas_qtl_441.json'),
  loadJson('hml2_322.json'),
  loadJson('line1_catalog.json.gz'),
  loadJson('mei_alu_sva.json.gz'),
  loadJson('mirnas_1918.json.gz'),
  loadJson('lncrna_te_exons.json.gz'),
  loadJson('pseudogenes_te.json.gz'),
  loadJson('tandem_754hap_locus_summary.json.gz'),
  { yieldCtrl: null, cytoIdx, fireMeta: fiberFire._meta || {}, fireByUid: fiberFire.loci || {} }
);

const DB = ctx.__DB;
const facets = ctx.__FACETS();
const topRows = DB.defaultCatalog.slice(0, PAGE_SIZE).map(r => {
  const out = { ...r, intactOrfs: r.intactOrfs && r.intactOrfs.size ? [...r.intactOrfs].sort() : [] };
  delete out.search;
  return out;
});

const side = { traits: {}, orfs: {}, epi: {}, gwas: {}, l1: {}, fire: {} };
for (const r of topRows) {
  const id = r.raw?.id;
  if (id && DB.traitsByLocus[id]) side.traits[id] = DB.traitsByLocus[id];
  if (id && DB.orfsByLocus[id]) side.orfs[id] = DB.orfsByLocus[id];
  if (id && DB.epiByLocus[id]) side.epi[id] = DB.epiByLocus[id];
  if (id && DB.gwasByLocus[id]) side.gwas[id] = DB.gwasByLocus[id];
  if (id && DB.l1ByLocus[id]) side.l1[id] = DB.l1ByLocus[id];
  if (DB.fireByUid[r.uid]) side.fire[r.uid] = DB.fireByUid[r.uid];
}

const payload = {
  schema: 'pandarkdb_browse_bootstrap_v1',
  page_size: PAGE_SIZE,
  total_unified: DB.unified.length,
  total_catalog: DB.defaultCatalog.length,
  fire_meta: DB.fireMeta || {},
  facets,
  rows: topRows,
  side,
};

const raw = JSON.stringify(payload);
const gz = zlib.gzipSync(Buffer.from(raw, 'utf8'), { level: 9 });
// Zero the gzip OS byte (index 9 = 255 unknown) and mtime (bytes 4..7 = 0) for byte-identical determinism
gz[4] = 0; gz[5] = 0; gz[6] = 0; gz[7] = 0; gz[9] = 255;

fs.writeFileSync(OUT_PATH, gz);
console.log(`Built ${path.relative(ROOT, OUT_PATH)}: ${topRows.length} rows of ${DB.defaultCatalog.length} catalog (${DB.unified.length} unified), ${raw.length} B raw -> ${gz.length} B gz`);
