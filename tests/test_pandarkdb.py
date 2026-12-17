#!/usr/bin/env python3
"""Regression tests for PanDarkDB data bundle, manifest, SQLite parity, API health, and frontend."""
import gzip
import hashlib
import json
import os
import sqlite3
import subprocess
import sys
import threading
import unittest
from collections import Counter
from http.server import ThreadingHTTPServer
from urllib.request import urlopen

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DOCS = os.path.join(ROOT, "docs")
DATA = os.path.join(DOCS, "data")
SQLITE = os.path.join(ROOT, "api", "pandarkdb.sqlite")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(name):
    p = os.path.join(DATA, name)
    if name.endswith(".gz"):
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(p, encoding="utf-8") as f:
        return json.load(f)


class TestPanDarkDB(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manifest = load_json("manifest.json")
        cls.summary = load_json("summary.json")
        cls.hml2 = load_json("hml2_322.json")
        cls.te_loci = load_json("te_loci.json.gz")
        cls.te_orfs = load_json("te_orfs_16013.json.gz")
        cls.poly_traits = load_json("poly_traits.json.gz")
        cls.ncorfs = load_json("ncorfs.json.gz")
        cls.noncoding = load_json("noncoding_1992.json.gz")
        cls.epigenome = load_json("epigenome_76.json")
        cls.donors = load_json("donors_377.json")
        cls.fiberseq = load_json("fiberseq_fire.json.gz")

    def test_manifest_and_summary_checksums_and_counts(self):
        self.assertEqual(self.manifest["build_date"], "2026-12-17")
        self.assertEqual(self.summary["build_date"], "2026-12-17")
        self.assertNotIn("version", self.summary)
        self.assertEqual(self.manifest["counts"]["browser_catalog_records"], 65669)
        self.assertEqual(self.manifest["counts"]["te_loci_overlapping_hml2_deduped"], 186)
        self.assertEqual(self.manifest["counts"]["pfam_te_orfs_optional"], 15052)
        for fname, info in self.manifest["files"].items():
            fp = os.path.join(DATA, fname)
            self.assertTrue(os.path.isfile(fp), fname)
            self.assertEqual(sha256_file(fp), info["sha256"], fname)
            self.assertEqual(os.path.getsize(fp), info["bytes"], fname)

    def test_sqlite_parity_and_composite_pk(self):
        conn = sqlite3.connect(SQLITE)
        counts = {
            tbl: conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
            for tbl in ("ncorfs", "te_loci", "te_orfs", "poly_traits", "noncoding_genes", "epigenome")
        }
        pk_cols = [r[1] for r in conn.execute("PRAGMA table_info(ncorfs)").fetchall() if r[5] > 0]
        conn.close()
        self.assertEqual(
            counts,
            {
                "ncorfs": 7391,
                "te_loci": 9359,
                "te_orfs": 15052,
                "poly_traits": 2432,
                "noncoding_genes": 1992,
                "epigenome": 76,
            },
        )
        self.assertEqual(pk_cols, ["id", "track"])
        self.assertEqual(counts["ncorfs"], len(self.ncorfs))
        self.assertEqual(counts["te_loci"], len(self.te_loci))
        self.assertEqual(counts["te_orfs"], len(self.te_orfs))
        self.assertEqual(counts["poly_traits"], len(self.poly_traits))
        self.assertEqual(counts["noncoding_genes"], len(self.noncoding))
        self.assertEqual(counts["epigenome"], len(self.epigenome))

    def test_hml2_counts_and_paired_examples(self):
        self.assertEqual(len(self.hml2), 316)
        with_cnv = [x for x in self.hml2 if x.get("cnv")]
        phys = [x for x in with_cnv if x["cnv"].get("scope") == "physical_locus"]
        unloc = [x for x in with_cnv if x["cnv"].get("scope") != "physical_locus"]
        dual = [x for x in phys if (x["cnv"].get("prv") or 0) > 0 and (x["cnv"].get("sltr") or 0) > 0]
        self.assertEqual(len(with_cnv), 103)
        self.assertEqual(len(phys), 99)
        self.assertEqual(len(unloc), 4)
        self.assertEqual(len(dual), 21)

        k102 = next(x for x in self.hml2 if x.get("loc") == "HML-2_1q22")
        self.assertEqual((k102["cnv"]["prv"], k102["cnv"]["sltr"], k102["cnv"]["el"]), (581, 3, 584))
        self.assertEqual((k102["routes"]["gag"], k102["routes"]["n"]), (223, 581))
        k102_orfs = {o["ft"]: o for o in self.te_orfs if o["lid"] == k102["id"]}
        self.assertEqual((k102_orfs["gag"]["n_int"], k102_orfs["gag"]["nh"], k102_orfs["gag"]["n_res"]), (751, 753, 295))

        q8 = next(x for x in self.hml2 if x.get("loc") == "HML-2_8q11.23_new")
        self.assertEqual((q8["cnv"]["prv"], q8["cnv"]["sltr"], q8["cnv"]["el"]), (1, 583, 584))

        # kn + unk == el for all 99 localized structural summaries; 45 have unk > 0
        self.assertEqual(sum(1 for x in phys if (x["cnv"].get("unk") or 0) > 0), 45)
        for x in phys:
            c = x["cnv"]
            self.assertEqual(c["kn"] + c["unk"], c["el"], x.get("loc"))
        yq = next(x for x in self.hml2 if x.get("loc") == "HML-2_Yq11.23a")
        self.assertEqual((yq["c"], yq["cnv"]["kn"], yq["cnv"]["unk"], yq["cnv"]["el"]), ("chrY", 114, 30, 144))
        xq = next(x for x in self.hml2 if x.get("loc") == "HML-2_Xq11.1")
        self.assertEqual((xq["c"], xq["cnv"]["kn"], xq["cnv"]["unk"], xq["cnv"]["el"]), ("chrX", 430, 2, 432))
        p10 = next(x for x in self.hml2 if x.get("loc") == "HML-2_10p14")
        self.assertEqual((p10["c"], p10["cnv"]["kn"], p10["cnv"]["unk"], p10["cnv"]["el"]), ("chr10", 583, 1, 584))

        # Fiber-seq 1q22 check
        fs = self.fiberseq["loci"]["hml2:GEVE_HML-2_chr1_155627590"]
        self.assertAlmostEqual(fs["pa"], 28.5, places=1)
        self.assertEqual((fs["nh"], fs["nd"]), (20, 16))

    def test_donors_and_zero_orphan_orfs(self):
        self.assertEqual(len(self.donors), 377)
        sp = Counter(d.get("sp") or "NA" for d in self.donors)
        self.assertEqual(sp["NA"], 9)
        self.assertEqual(sum(v for k, v in sp.items() if k != "NA"), 368)
        valid_lids = {x["id"] for x in self.hml2} | {x["id"] for x in self.te_loci}
        orphans = [o for o in self.te_orfs if o["lid"] not in valid_lids]
        self.assertEqual(len(orphans), 0)

    def test_frontend_syntax_and_clean_labels(self):
        app_js = os.path.join(DOCS, "js", "app.js")
        res = subprocess.run(["node", "--check", app_js], capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, res.stderr)
        with open(app_js, encoding="utf-8") as fh:
            js_txt = fh.read()
        with open(os.path.join(DOCS, "index.html"), encoding="utf-8") as fh:
            html_txt = fh.read()
        with open(os.path.join(ROOT, "README.md"), encoding="utf-8") as fh:
            readme_txt = fh.read()
        with open(os.path.join(ROOT, "CITATION.cff"), encoding="utf-8") as fh:
            cff_txt = fh.read()
        self.assertNotIn("349 loci", html_txt)
        self.assertNotIn("66,520", html_txt)
        self.assertNotIn("deduplicated loci", html_txt.lower())
        self.assertNotIn("deduplicated loci", readme_txt.lower())
        self.assertIn("65,669 catalog records", html_txt)
        self.assertIn("65,669 catalog records", readme_txt)
        self.assertIn("pooled fiber percentage", js_txt)
        self.assertNotIn("version: 1.0.0", cff_txt)
        self.assertIn('version: "2026-12-17"', cff_txt)
        self.assertNotIn("return `Intact ${orfNm} ORF", js_txt)
        self.assertIn("ORF restoration call (377-donor survey)", js_txt)
        self.assertIn("trimText(r.how, 190)", js_txt)

        # Evaluate actual JS trait label helpers on real 1q22 + LINE-1 restored records
        k102 = next(x for x in self.hml2 if x.get("loc") == "HML-2_1q22")
        k102_tr = next(t for t in self.poly_traits if t.get("lid") == k102["id"] and t.get("ft") == "gag")
        l1_tr = next(t for t in self.poly_traits if t.get("cat") == "LINE1_ORF_RESTORED")
        node_script = r"""
const fs = require('fs');
const src = fs.readFileSync(process.argv[1], 'utf8');
const start = src.indexOf('function isRestoredOrfTrait(');
const end = src.indexOf('\nfunction buildUnifiedIndex(', start);
const trimStart = src.indexOf('function trimText(');
const trimEnd = src.indexOf('\n}', trimStart) + 2;
if (start < 0 || end < 0 || trimStart < 0) throw new Error('helpers not found');
const code = 'function cleanClassLabel(c){return String(c||"");}\n'
  + src.slice(trimStart, trimEnd) + '\n'
  + src.slice(start, end) + '\n'
  + 'module.exports = { traitEventLabel, humanTraitHeadline, isRestoredOrfTrait, trimText };';
const vm = require('vm');
const mod = { exports: {} };
vm.runInNewContext(code, { module: mod, exports: mod.exports });
const payload = JSON.parse(process.argv[2]);
const { traitEventLabel, humanTraitHeadline, isRestoredOrfTrait, trimText } = mod.exports;
const out = {
  k102_label: traitEventLabel(payload.k102_tr),
  k102_headline: humanTraitHeadline(payload.k102_tr, payload.k102_rt),
  k102_row: trimText(humanTraitHeadline(payload.k102_tr, payload.k102_rt) + ' · EAS 73% vs. SAS 29%', 190),
  k102_is_rest: isRestoredOrfTrait(payload.k102_tr),
  l1_label: traitEventLabel(payload.l1_tr),
  l1_is_rest: isRestoredOrfTrait(payload.l1_tr),
};
console.log(JSON.stringify(out));
"""
        ev = subprocess.run(
            ["node", "-e", node_script, app_js, json.dumps({"k102_tr": k102_tr, "k102_rt": k102["routes"], "l1_tr": l1_tr})],
            capture_output=True, text=True, check=True,
        )
        rendered = json.loads(ev.stdout)
        self.assertTrue(rendered["k102_is_rest"])
        self.assertNotIn("Intact Gag ORF", rendered["k102_label"])
        self.assertNotIn("Intact Gag ORF", rendered["k102_headline"])
        self.assertEqual(rendered["k102_label"], "Gag ORF restoration call (377-donor survey)")
        for tok in ("Gag ORF restoration call (377-donor survey)", "39.3%", "295/751 scored haps", "max 666 vs. ref 434 aa", "292-donor canonical gag: 223/581"):
            self.assertIn(tok, rendered["k102_headline"])
            self.assertIn(tok, rendered["k102_row"])
        self.assertTrue(rendered["l1_is_rest"])
        self.assertIn("ORF restoration call (377-donor survey)", rendered["l1_label"])
        # Compact sequencing-depth summary layout collapsed under a single toggle (no main heading or Multi-copy QC row)
        self.assertIn('class="kv depth-kv"', js_txt)
        self.assertIn('<details class="depth-details depth-sec-toggle">', js_txt)
        self.assertNotIn("<h4>Sequencing-depth copy number", js_txt)
        self.assertNotIn("<dt>Multi-copy QC</dt>", js_txt)
        # Collapsed cohort reconciliation (no duplicate expanded table above What varies here)
        self.assertIn('class="depth-details cohort-details"', js_txt)
        self.assertNotIn("<h4>Counts by cohort series</h4>", js_txt)
        self.assertNotIn("<h4>Structural &amp; copy-number spectrum", js_txt)
        self.assertIn("formatUncalledBadge(", js_txt)
        # No citations inside GTEx headings; Pfam-A scan never labeled "Reading-frame coding intactness" / "Intact"
        self.assertNotIn("Burn et al. 2022)</h4>", js_txt)
        self.assertNotIn("Reading-frame coding intactness (", js_txt)
        self.assertIn("Pfam-A domain scan", js_txt)
        self.assertIn("&ge;100 aa Pfam ORF", js_txt)
        self.assertIn("renderOverlappingRnaHtml(r)", js_txt)
        self.assertIn("if (topSchematic) body = topSchematic + body;", js_txt)
        self.assertIn("function cnColor(cp)", js_txt)
        self.assertIn("function buildCopyNumberSegs(r, cnv)", js_txt)

    def test_hml2_msa_stop_coords_and_type1_canon(self):
        hd = load_json("hap_diversity.json.gz")
        hml2_div = hd["hml2"]
        # All 45 physical HML-2 loci with unk > 0 have recorded uncalled reasons
        unk_locs = {x["loc"] for x in self.hml2 if x.get("cnv") and x["cnv"].get("scope") == "physical_locus" and (x["cnv"].get("unk") or 0) > 0}
        self.assertEqual(len(unk_locs), 45)
        self.assertEqual(set((hd.get("unk_r") or {}).keys()), unk_locs)
        d5 = hml2_div["HML-2_5q33.3"]["dis"]
        self.assertEqual((d5["gag"]["stop_lbl"], d5["gag"]["fs_aa"], d5["gag"]["canon"]), ("W427*", 603, 666))
        self.assertEqual((d5["pol"]["stop_lbl"], d5["pol"]["stop_aa"], d5["pol"]["canon"]), ("W831*", 831, 874))
        self.assertEqual((d5["env"]["stop_lbl"], d5["env"]["stop_aa"], d5["env"]["canon"]), ("Q137*", 137, 581))
        d1 = hml2_div["HML-2_1q22"]["dis"]
        self.assertEqual((d1["gag"]["stop_lbl"], d1["pro"]["stop_lbl"], d1["pol"]["stop_lbl"]), ("R179*", "R9*", "R178*"))
        self.assertEqual((d1["pol"]["canon"], d1["env"]["canon"]), (874, 581))
        self.assertEqual(hml2_div["HML-2_Xq28a"]["dis"]["env"]["stop_lbl"], "W132*")
        # Every HML-2 domain whose primary disruption is stop >= 5% must carry stop_aa,
        # except the single provirus HML-2_19p12d pro (stop=1; absent from its solo-LTR carrier MSA).
        unloc = []
        for loc, entry in hml2_div.items():
            if not isinstance(entry, dict):
                continue
            for g, d in (entry.get("dis") or {}).items():
                tot = sum(d.get(k, 0) or 0 for k in ("ok", "stop", "fs", "del", "abs", "start", "ins", "miss"))
                if tot == 0 or (d.get("abs") or 0) / tot >= 0.5 or (d.get("del") or 0) / tot >= 0.5:
                    continue
                if round((tot - (d.get("ok") or 0)) / tot * 100) < 5:
                    continue
                if (d.get("stop") or 0) > (d.get("fs") or 0) and (d.get("stop") or 0) > (d.get("del") or 0):
                    if not d.get("stop_aa"):
                        unloc.append((loc, g, d.get("stop")))
        self.assertEqual(unloc, [("HML-2_19p12d", "pro", 1)], f"Unexpected unlocalized HML-2 stops: {unloc}")

        # Verify multi-lesion schematic labels on 1q22 and 5q33.3 via Node vm
        app_js = os.path.join(DOCS, "js", "app.js")
        k102 = next(x for x in self.hml2 if x.get("loc") == "HML-2_1q22")
        k107 = next(x for x in self.hml2 if x.get("loc") == "HML-2_5q33.3")
        k3q = next(x for x in self.hml2 if x.get("loc") == "HML-2_3q27.2")
        k1p = next(x for x in self.hml2 if x.get("loc") == "HML-2_1p31.1b")
        d3q = hml2_div["HML-2_3q27.2"]["dis"]
        d1p = hml2_div["HML-2_1p31.1b"]["dis"]
        self.assertEqual((d3q["gag"].get("ins_aa"), d3q["gag"].get("ins_lbl")), (640, "Ins@640"))
        svg_script = r"""
const fs = require('fs'), vm = require('vm');
const p = JSON.parse(process.argv[2]);
const src = fs.readFileSync(process.argv[1], 'utf8');
const s = src.indexOf('function renderHml2SchematicSvg(');
const e = src.indexOf('\nfunction renderHml2NonProvSchematicSvg(', s);
const run = (x) => {
  const ctx = {
    esc: v => String(v ?? ''),
    getHml2DisruptMap: row => p.dis[row.loc] || null,
    renderHml2MinimapStrip: () => '',
  };
  vm.runInNewContext(src.slice(s, e) + '\nout = renderHml2SchematicSvg(x, x.pt, []);', Object.assign(ctx, { x }));
  return ctx.out;
};
console.log(JSON.stringify({ k102: run(p.k102), k107: run(p.k107), k3q: run(p.k3q), k1p: run(p.k1p) }));
"""
        ev = subprocess.run(
            ["node", "-e", svg_script, app_js, json.dumps({"k102": k102, "k107": k107, "k3q": k3q, "k1p": k1p, "dis": {"HML-2_1q22": d1, "HML-2_5q33.3": d5, "HML-2_3q27.2": d3q, "HML-2_1p31.1b": d1p}})],
            capture_output=True, text=True, check=True,
        )
        svgs = json.loads(ev.stdout)
        self.assertIn("R179* (12%)", svgs["k102"])
        self.assertIn("FS@487 (50%)", svgs["k102"])
        self.assertNotIn("FS@487 (62%)", svgs["k102"])
        for tok in ("W427* (4%)", "FS@603 (6%)", "FS@2 (6%)", "W831* (13%)", "Q137* (100%)"):
            self.assertIn(tok, svgs["k107"])
        self.assertIn("Ins@640 (100%)", svgs["k3q"])
        self.assertIn("(~4bp)", svgs["k3q"])
        self.assertNotIn("((~4bp))", svgs["k3q"])
        self.assertIn("Start lost (97%)", svgs["k1p"])

    def test_local_api_health(self):
        sys.path.insert(0, os.path.join(ROOT, "api"))
        import server as pan_api
        srv = ThreadingHTTPServer(("127.0.0.1", 0), pan_api.PanDarkHandler)
        port = srv.server_address[1]
        t = threading.Thread(target=srv.serve_forever, daemon=True)
        t.start()
        try:
            with urlopen(f"http://127.0.0.1:{port}/api/health") as resp:
                health = json.loads(resp.read())
            self.assertEqual(health["status"], "ok", health)
            self.assertEqual(health["sqlite_counts"]["ncorfs"], 7391)
            self.assertEqual(health["mismatches"], [])
            self.assertEqual(health["browser_catalog_records"], 65669)
        finally:
            srv.shutdown()
            srv.server_close()


if __name__ == "__main__":
    unittest.main()
