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
        self.assertEqual(self.manifest["build_date"], "2026-12-18")
        self.assertEqual(self.summary["build_date"], "2026-12-18")
        self.assertNotIn("version", self.summary)
        self.assertEqual(self.manifest["counts"]["browser_catalog_records"], 77031)
        self.assertEqual(self.manifest["counts"]["te_loci_overlapping_hml2_deduped"], 185)
        self.assertEqual(self.manifest["counts"]["pfam_te_orfs_optional"], 13904)
        for fname, info in self.manifest["files"].items():
            fp = os.path.join(DATA, fname)
            self.assertTrue(os.path.isfile(fp), fname)
            self.assertEqual(sha256_file(fp), info["sha256"], fname)
            self.assertEqual(os.path.getsize(fp), info["bytes"], fname)

    def test_sqlite_parity_and_composite_pk(self):
        conn = sqlite3.connect(SQLITE)
        counts = {
            tbl: conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
            for tbl in ("ncorfs", "te_loci", "te_orfs", "poly_traits", "noncoding_genes", "epigenome", "hml2_all_grch38", "nonref_herv")
        }
        pk_cols = [r[1] for r in conn.execute("PRAGMA table_info(ncorfs)").fetchall() if r[5] > 0]
        conn.close()
        self.assertEqual(
            counts,
            {
                "ncorfs": 7391,
                "te_loci": 9358,
                "te_orfs": 13904,
                "poly_traits": 2432,
                "noncoding_genes": 1992,
                "epigenome": 76,
                "hml2_all_grch38": 1259,
                "nonref_herv": 473,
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
        self.assertEqual(len(self.hml2), 315)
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
        k102_orfs = [o for o in self.te_orfs if o["lid"] == k102["id"] or o.get("sub") == "HML-2"]
        self.assertEqual(len(k102_orfs), 0)
        self.assertEqual((k102["r754"]["prv"], k102["r754"]["sltr"], k102["r754"]["el"]), (751, 3, 754))
        self.assertEqual((k102["r754"]["sc"]["gag"], k102["r754"]["sc"]["n"]), (286, 751))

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
        self.assertIn("77,031 catalog records", html_txt)
        self.assertIn("77,031 catalog records", readme_txt)
        self.assertIn("pooled fiber percentage", js_txt)
        self.assertNotIn("version: 1.0.0", cff_txt)
        self.assertIn('version: "2026-12-18"', cff_txt)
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
const end = src.indexOf('\nfunction addOrfKey(', start);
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
        # Every HML-2 domain whose primary disruption is stop >= 5% must carry stop_aa
        # (including HML-2_19q13.42 rec P105* and HML-2_19p12d pro S264*, verified from alignments).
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
        self.assertEqual(unloc, [], f"Unexpected unlocalized HML-2 stops: {unloc}")
        d19q = hml2_div["HML-2_19q13.42"]["dis"]["rec"]
        self.assertEqual((d19q.get("stop_aa"), d19q.get("stop_lbl"), d19q.get("pos")), (105, "P105*", "P105*"))
        d19p = hml2_div["HML-2_19p12d"]["dis"]["pro"]
        self.assertEqual((d19p.get("stop_aa"), d19p.get("stop_lbl")), (264, "S264*"))
        d1q24 = hml2_div["HML-2_1q24.1"]["dis"]["rec"]
        self.assertEqual((d1q24.get("stop_aa"), d1q24.get("stop_lbl")), (20, "R20*"))
        by_loc_h = {x.get("loc"): x for x in self.hml2 if x.get("loc")}
        self.assertEqual(by_loc_h["HML-2_19q13.42"]["acc_st"], "Nonsense · P105* (0/583 fragments)")
        self.assertNotIn("Intact", by_loc_h["HML-2_1q21.3"].get("acc_st") or "")
        for x in self.hml2:
            if (x.get("cnv") or {}).get("scope") == "physical_locus":
                ast = x.get("acc_st") or ""
                for stale in ("/585 ", "/586 ", "/587 ", "/588 ", "588 proviruses"):
                    self.assertNotIn(stale, ast, f"Stale acc_st on {x.get('loc')}: {ast}")
        self.assertIn("ERVK-19", by_loc_h["HML-2_19q12"].get("alias") or "")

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
        self.assertIn("Start lost (96%)", svgs["k1p"])
        # Zero artificial whitespace gap at -1 frameshifts (staggered overlapping reading frames)
        self.assertIn("overlapping reading frames (no physical DNA/RNA gap)", svgs["k102"])
        self.assertIn("−1 nt ribosomal frameshift (no DNA/RNA gap)", svgs["k102"])

    def test_audit2_interactive_table_s5_and_routes_parity(self):
        hd = load_json("hap_diversity.json.gz")["hml2"]
        by_loc = {x.get("loc"): x for x in self.hml2 if x.get("loc")}
        phys = [x for x in self.hml2 if (x.get("cnv") or {}).get("scope") == "physical_locus"]
        unloc = [x for x in self.hml2 if x.get("cnv") and x["cnv"].get("scope") != "physical_locus"]
        self.assertEqual(len(phys), 99)
        self.assertEqual(len(unloc), 4)
        for x in phys:
            loc = x["loc"]
            cnv = x["cnv"]
            entry = hd.get(loc) or hd.get(x["id"])
            if isinstance(entry, str):
                entry = hd[entry]
            self.assertIsNotNone(entry, f"Missing interactive entry for {loc}")
            st = Counter()
            for row in entry["rows"]:
                st[row[1]] += row[-1]
            self.assertEqual(sum(st.values()), cnv["kn"], loc)
            self.assertEqual(st["P"], cnv["prv"], loc)
            self.assertEqual(st["M"], cnv["mc"], loc)
            self.assertEqual(st["S"], cnv["sltr"], loc)
            self.assertEqual(st["D"], cnv["delp"], loc)
            self.assertEqual(st["R"], cnv["rem"], loc)
            self.assertEqual(st["I"], cnv.get("ifrag", 0), loc)
            self.assertEqual(st["A"], cnv["pre"], loc)
            rt = x.get("routes")
            if rt:
                self.assertGreater(cnv["prv"], 0, loc)
                self.assertEqual(rt["n"], cnv["prv"], loc)
                self.assertLessEqual(rt["n"], cnv["el"], loc)

        # Key loci: K102, Xq21.33, 7p22.1, 11q12.1
        xq21 = by_loc["HML-2_Xq21.33"]
        self.assertEqual((xq21["cnv"]["el"], xq21["cnv"]["kn"], xq21["cnv"]["pre"], xq21["cnv"]["prv"], xq21["cnv"]["unk"], xq21["cnv"]["na"], xq21["cnv"]["up"]), (432, 431, 425, 6, 1, 144, 8))
        k102_rows = hd["HML-2_1q22"]["rows"]
        self.assertEqual(sum(r[-1] for r in k102_rows), 584)
        self.assertEqual(sum(r[-1] for r in k102_rows if (r[2] & 1)), 223)
        p7 = by_loc["HML-2_7p22.1"]
        self.assertEqual((p7["routes"]["n"], p7["routes_mc"]["n"], p7["routes_all_prv"]["n"], p7["routes_s8"]["n"]), (335, 247, 582, 852))
        self.assertEqual((p7["routes"]["gag"], p7["routes_all_prv"]["gag"], p7["routes_s8"]["gag"]), (295, 421, 494))
        q11 = by_loc["HML-2_11q12.1"]
        self.assertIsNone(q11.get("routes"))
        self.assertEqual(q11["frag_routes"]["n"], 584)
        for x in unloc:
            self.assertIsNone(x["nh"], x["id"])
            self.assertIsNone(x["pf"], x["id"])
            self.assertEqual(x.get("unlocalized"), 1, x["id"])
            self.assertGreater(x["np"], 0, x["id"])

    def test_audit2_te_orfs_uids_denominators_and_exports(self):
        self.assertEqual(len(self.te_orfs), 13904)
        uids = [o["uid"] for o in self.te_orfs]
        self.assertEqual(len(uids), len(set(uids)))
        leg = Counter(f"teorf:{o['lid']}:{o['ft']}" for o in self.te_orfs)
        self.assertEqual(sum(1 for c in leg.values() if c > 1), 8)
        fh = [o for o in self.te_orfs if o["lid"] == "HERVFH21_1p36.31" and o["ft"] == "gag"]
        self.assertEqual(len(fh), 2)
        self.assertNotEqual(fh[0]["uid"], fh[1]["uid"])
        withheld = []
        for o in self.te_orfs:
            self.assertEqual(o.get("nh_src"), "singleframe_754_sexgated", o["uid"])
            self.assertEqual(o.get("nh") is None, o.get("freq") is None, o["uid"])
            if o.get("nh") is not None:
                self.assertGreater(o["nh"], 0, o["uid"])
                self.assertLessEqual(o["nh"], 754, o["uid"])
                self.assertLessEqual(o["n_int"], o["nh"], o["uid"])
            else:
                withheld.append(o)
        self.assertEqual(len(withheld), 0)

        # SQLite te_orfs schema & zero NULL denominators
        conn = sqlite3.connect(SQLITE)
        pk_cols = [r[1] for r in conn.execute("PRAGMA table_info(te_orfs)").fetchall() if r[5] > 0]
        null_cnt = conn.execute("SELECT COUNT(*) FROM te_orfs WHERE total_haps IS NULL OR intact_freq IS NULL").fetchone()[0]
        over_cnt = conn.execute("SELECT COUNT(*) FROM te_orfs WHERE total_haps IS NOT NULL AND n_intact > total_haps").fetchone()[0]
        conn.close()
        self.assertEqual(pk_cols, ["record_uid"])
        self.assertEqual(null_cnt, 0)
        self.assertEqual(over_cnt, 0)

        # Release ID & manifest checks
        rid = self.manifest["release_id"]
        sid = self.manifest["release_short_id"]
        self.assertEqual(rid, f"2026-12-18-{sid}")
        self.assertEqual(self.summary["release_id"], rid)
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh_js:
            js_txt = fh_js.read()
        with open(os.path.join(DOCS, "index.html"), encoding="utf-8") as fh_html:
            html_txt = fh_html.read()
        self.assertIn(f"const PAN_RELEASE_ID = '{rid}';", js_txt)
        self.assertIn(f"css/style.css?r={sid}", html_txt)
        self.assertIn(f"js/app.js?r={sid}", html_txt)
        self.assertIn(f"js/expr.js?r={sid}", html_txt)
        self.assertIn('id="tab-expr"', html_txt)
        self.assertIn('id="view-browse-shards"', html_txt)
        self.assertIn('data-tab="expr"', html_txt)
        self.assertIn("data/manifest.json", html_txt)
        with open(os.path.join(DOCS, "js", "expr.js"), encoding="utf-8") as fh_ex:
            ex_txt = fh_ex.read()
        self.assertIn(f"const EXPR_REL_STAMP = '?r={sid}';", ex_txt)
        self.assertNotIn("confound-note", ex_txt)
        self.assertNotIn("Math.max(pPro, pPol)", js_txt)
        self.assertIn("function renderTandemSchematicSvg(", js_txt)
        self.assertIn("isTandemCladeCompatible", js_txt)
        # Ensure batch-q is never added inside syncUrlState
        su_s = js_txt.index("function syncUrlState(")
        su_e = js_txt.index("\nasync function copyCurrentViewLink(", su_s)
        self.assertNotIn("batch-q", js_txt[su_s:su_e])

        # Verify Node vm exports for K102, 7p22.1, 11q12.1, acro_type2, and withheld XP22.2 ORF
        xp_orf = next(o for o in self.te_orfs if o["lid"] == "DISCOV_LINE_1_chrX_11219071_11219072" and o["ft"] == "orf2p_en")
        by_loc = {x.get("loc"): x for x in self.hml2 if x.get("loc")}
        payload = {
            "xp_orf": xp_orf,
            "k102": by_loc["HML-2_1q22"],
            "p7": by_loc["HML-2_7p22.1"],
            "q11": by_loc["HML-2_11q12.1"],
            "acro2": by_loc["HML-2_acro_type2"],
        }
        node_code = r"""
const fs = require('fs'), vm = require('vm');
const src = fs.readFileSync(process.argv[1], 'utf8');
const p = JSON.parse(process.argv[2]);
function sliceFn(name, nextMarker) {
  const s = src.indexOf(name);
  const e = src.indexOf(nextMarker, s);
  if (s < 0 || e < 0) throw new Error('missing ' + name);
  return src.slice(s, e);
}
const code = sliceFn('const PAN_BUILD_DATE =', '\nfunction toggleMobileFilters(')
  + '\nfunction fmtPct(v){return (v!=null&&!Number.isNaN(Number(v)))?(Number(v)*100).toFixed(1):"";}'
  + '\nfunction popExtremes(){return {hi:"",lo:""};}'
  + '\nfunction formatOrfLabel(o){return {title:o.ft,note:""};}'
  + '\nlet captured=null; function exportTable(h,r){captured={hdr:h,rows:r};}'
  + '\n' + sliceFn('function buildUnifiedExportRows(', '\nfunction exportUnifiedBed6(')
  + '\n' + sliceFn('function exportLookupOrfs(', '\nfunction exportActiveTable(')
  + '\nconst mk = (x, kind="hml2") => ({uid: kind+":"+x.id, kind, name:x.loc||x.id, subId:x.id, chrom:x.c, start:x.s, end:x.e, strand:x.st, globalFreq:x.pf, cnv:x.cnv, raw:x, isUnlocalized:isUnlocalizedBucket(x.cnv,x), how:"", varLabel:"", typeLabel:"", origin:"", note:""});'
  + '\nconst synthWithheld = Object.assign({}, p.xp_orf, { uid: "teorf:SYNTH:orf:chr1:1-2:+", nh: null, freq: null, nh_flag: "denom_mismatch_hg002_split", nh_753: 560 });'
  + '\nconst DB = { orfsByLocus: { [p.xp_orf.lid]: [p.xp_orf, synthWithheld] } };'
  + '\nconst xpRec = { uid:"loc:"+p.xp_orf.lid, kind:"locus", name:p.xp_orf.lid, subId:p.xp_orf.lid, chrom:"chrX", start:1, end:2, strand:"+", raw:{id:p.xp_orf.lid, c:"chrX", nh:561, np:561}, cnv:null };'
  + '\nconst lookupHits = [xpRec];'
  + '\nexportLookupOrfs();'
  + '\nconst uni = buildUnifiedExportRows([mk(p.k102), mk(p.p7), mk(p.q11), mk(p.acro2), xpRec]);'
  + '\nconsole.log(JSON.stringify({ orfExp: captured, uni }));';
const ctx = { p, fullCatalogLoaded: true, console, JSON, Number, String, Boolean, Math, Array, Object, Set, Map, Date };
vm.runInNewContext(code, ctx);
"""
        ev = subprocess.run(["node", "-e", node_code, os.path.join(DOCS, "js", "app.js"), json.dumps(payload)], capture_output=True, text=True, check=True)
        out = json.loads(ev.stdout)
        oh = out["orfExp"]["hdr"]
        orow = dict(zip(oh, out["orfExp"]["rows"][0]))
        self.assertEqual(orow["record_uid"], xp_orf["uid"])
        self.assertEqual(orow["release_id"], rid)
        self.assertEqual(orow["intact_haps"], 561)
        self.assertEqual(orow["total_haps"], 561)
        self.assertEqual(orow["intact_pct"], "100.0")
        self.assertEqual(orow["denom_flag"], "")
        self.assertEqual(orow["denom_source"], "singleframe_754_sexgated")
        # Defensive check: a synthetic null-denominator row still exports blank & withheld (never capped)
        srow = dict(zip(oh, out["orfExp"]["rows"][1]))
        self.assertEqual(srow["total_haps"], "")
        self.assertEqual(srow["intact_pct"], "")
        self.assertEqual(srow["denom_flag"], "denom_mismatch_hg002_split")
        uh = out["uni"]["hdr"]
        urows = [dict(zip(uh, r)) for r in out["uni"]["rows"]]
        self.assertEqual(urows[0]["series_292_canon_gag_of_provirus"], "223/581")
        self.assertEqual(urows[1]["series_292_canon_gag_of_provirus"], "295/335")
        self.assertEqual(urows[1]["series_292_canon_gag_of_provirus_incl_mc"], "421/582")
        self.assertEqual(urows[1]["series_292_table_s8_gag_of_proviral_copies"], "494/852")
        self.assertEqual(urows[2]["series_292_canon_gag_of_provirus"], "")
        self.assertTrue(urows[2]["series_292_canon_gag_reason"])
        self.assertEqual(urows[2]["series_292_fragment_gag_of_fragments"], "0/584")
        self.assertEqual(urows[3]["global_freq_pct"], "")
        self.assertEqual(urows[3]["series_292_eligible_haps"], "")
        self.assertEqual(urows[3]["series_292_group_observed_haps"], 277)
        self.assertIn("561/561", urows[4]["series_377_pfam_orfs"])
        self.assertNotIn("561/560", urows[4]["series_377_pfam_orfs"])

    def test_audit2_settings_import_preserves_chip_sort_and_privacy(self):
        app_js = os.path.join(DOCS, "js", "app.js")
        node_code = r"""
const fs = require('fs'), vm = require('vm');
const src = fs.readFileSync(process.argv[1], 'utf8');
function sliceFn(a, b) {
  const s = src.indexOf(a), e = src.indexOf(b, s);
  if (s < 0 || e < 0) throw new Error('missing ' + a);
  return src.slice(s, e);
}
const els = {};
const mkEl = (id) => ({ id, value: '', style: {}, textContent: '', classList: { contains: () => false, toggle: () => {} }, options: [{ value: '0' }, { value: '10000' }] });
const getEl = (id) => (els[id] ||= mkEl(id));
const document = {
  getElementById: getEl,
  querySelector: (sel) => sel === '.nav-btn.active' ? { dataset: { tab: 'browse' } } : null,
  querySelectorAll: () => [],
};
let lastHash = '';
const window = { location: { hash: '' } };
const history = {
  replaceState: (_a, _b, h) => { lastHash = h; window.location.hash = h; },
  pushState: (_a, _b, h) => { lastHash = h; window.location.hash = h; },
};
let lookupMode = 'single', lookupSubFilter = 'all', activeLookupMode = false, suppressHashSync = false, browseSortCustomized = false;
let browseView = 'elements', currentSheetUid = '';
const SORT_STATE = { browse: { col: 'var', dir: 1 } };
const compareMap = new Map();
const DB = { byUid: {}, legacyTeorfByUid: {} };
const calls = [];
function syncAllMasterCheckboxes() {}
function syncSortPresetSelect() { calls.push(['syncSort', browseSortCustomized, { ...SORT_STATE.browse }]); }
function updateCompareBars() {}
function switchTab() {}
function toggleBatchDrawer(v) { calls.push(['batchDrawer', v]); }
function runLookup(pushUrl = true, preserveSubFilter = false) {
  calls.push(['runLookup', pushUrl, preserveSubFilter]);
  if (!preserveSubFilter) browseSortCustomized = false;
  if (!preserveSubFilter) lookupSubFilter = 'all';
  activeLookupMode = true;
}
function setLookupSubFilter(f, syncUrl = true) {
  lookupSubFilter = f;
  calls.push(['setLf', f, syncUrl]);
}
function renderBrowse() {}
function setBrowseView() {}
function showViewCopyNotice() {}
function getActiveTabId() { return 'browse'; }
function dl() {}

const ctx = {
  document, window, history, URLSearchParams, console, JSON, Number, String, Boolean, Array, Object, Set, Map, Date, Error,
  syncAllMasterCheckboxes, syncSortPresetSelect, updateCompareBars, switchTab, toggleBatchDrawer,
  runLookup, setLookupSubFilter, renderBrowse, setBrowseView, showViewCopyNotice, getActiveTabId, dl,
  DB, compareMap, SORT_STATE, calls,
  get lookupMode() { return lookupMode; }, set lookupMode(v) { lookupMode = v; },
  get lookupSubFilter() { return lookupSubFilter; }, set lookupSubFilter(v) { lookupSubFilter = v; },
  get activeLookupMode() { return activeLookupMode; }, set activeLookupMode(v) { activeLookupMode = v; },
  get suppressHashSync() { return suppressHashSync; }, set suppressHashSync(v) { suppressHashSync = v; },
  get browseSortCustomized() { return browseSortCustomized; }, set browseSortCustomized(v) { browseSortCustomized = v; },
  get browseView() { return browseView; }, set browseView(v) { browseView = v; },
  get currentSheetUid() { return currentSheetUid; }, set currentSheetUid(v) { currentSheetUid = v; },
};
const body = 'const PAN_RELEASE_ID="test";\n'
  + sliceFn('async function loadPanSettingsFile(', '\nfunction toggleMobileFilters(')
  + '\n' + sliceFn('function syncUrlState(', '\nasync function copyCurrentViewLink(');
vm.runInNewContext(body, ctx);

(async () => {
  const singleCfg = { resource: 'PanDarkDB', tab: 'browse', lookupMode: 'single', q: 'HML-2', flank: '10000', lookupSubFilter: 'internal', browseSortCustomized: true, sort: { col: 'freq', dir: -1 } };
  await ctx.loadPanSettingsFile({ name: 's.json', text: async () => JSON.stringify(singleCfg) });
  const singleRes = { lf: lookupSubFilter, sortCustom: browseSortCustomized, sort: SORT_STATE.browse, flank: getEl('coord-flank').value, hash: lastHash };

  const batchCfg = { resource: 'PanDarkDB', tab: 'browse', lookupMode: 'batch', q: '', batchText: 'SECRET_PATIENT_GENE_1\nchr1\t100\t200', flank: '10000', lookupSubFilter: 'partial', browseSortCustomized: true, sort: { col: 'fst', dir: -1 } };
  await ctx.loadPanSettingsFile({ name: 'b.json', text: async () => JSON.stringify(batchCfg) });
  const batchRes = { lf: lookupSubFilter, sortCustom: browseSortCustomized, sort: SORT_STATE.browse, flank: getEl('coord-flank').value, hash: lastHash, batchVal: getEl('batch-q').value };
  console.log(JSON.stringify({ singleRes, batchRes }));
})();
"""
        ev = subprocess.run(["node", "-e", node_code, app_js], capture_output=True, text=True, check=True)
        out = json.loads(ev.stdout)
        self.assertEqual(out["singleRes"]["lf"], "internal")
        self.assertTrue(out["singleRes"]["sortCustom"])
        self.assertEqual(out["singleRes"]["sort"], {"col": "freq", "dir": -1})
        self.assertEqual(out["singleRes"]["flank"], "10000")
        self.assertIn("lf=internal", out["singleRes"]["hash"])
        self.assertIn("flank=10000", out["singleRes"]["hash"])
        self.assertIn("sort=freq", out["singleRes"]["hash"])
        self.assertEqual(out["batchRes"]["lf"], "partial")
        self.assertTrue(out["batchRes"]["sortCustom"])
        self.assertEqual(out["batchRes"]["sort"], {"col": "fst", "dir": -1})
        self.assertEqual(out["batchRes"]["flank"], "10000")
        self.assertIn("SECRET_PATIENT_GENE_1", out["batchRes"]["batchVal"])
        self.assertNotIn("SECRET_PATIENT_GENE_1", out["batchRes"]["hash"])
        self.assertIn("lf=partial", out["batchRes"]["hash"])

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
            self.assertEqual(health["browser_catalog_records"], 77031)
            self.assertEqual(health["release_id"], self.manifest["release_id"])
            xp_uid = next(o["uid"] for o in self.te_orfs if o["lid"] == "DISCOV_LINE_1_chrX_11219071_11219072" and o["ft"] == "orf2p_en")
            from urllib.parse import quote
            with urlopen(f"http://127.0.0.1:{port}/api/te_orfs?uid={quote(xp_uid, safe='')}") as resp:
                rows = json.loads(resp.read())["results"]
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["n_intact"], 561)
            self.assertEqual(rows[0]["total_haps"], 561)
            self.assertEqual(rows[0]["intact_freq"], 1.0)
            self.assertEqual(rows[0]["denom_source"], "singleframe_754_sexgated")
            self.assertIsNone(rows[0]["denom_flag"])
            # New rebuild endpoints
            with urlopen(f"http://127.0.0.1:{port}/api/hml2_all?chrom=chr1&limit=5") as resp:
                self.assertEqual(resp.status, 200)
                self.assertEqual(len(json.loads(resp.read())["results"]), 5)
            with urlopen(f"http://127.0.0.1:{port}/api/nonref_herv?hml2=1&limit=5") as resp:
                self.assertEqual(resp.status, 200)
                self.assertEqual(len(json.loads(resp.read())["results"]), 5)
            with urlopen(f"http://127.0.0.1:{port}/api/shards/herv?chrom=chr22&limit=5") as resp:
                self.assertEqual(resp.status, 200)
                sh = json.loads(resp.read())
                self.assertEqual(sh["shard_total"], 5523)
                self.assertEqual(len(sh["results"]), 5)
            with urlopen(f"http://127.0.0.1:{port}/api/shards/te?chrom=chr22&start=10510000&end=10520000&limit=5") as resp:
                self.assertEqual(resp.status, 200)
                st = json.loads(resp.read())
                self.assertGreaterEqual(len(st["results"]), 1)
                self.assertEqual(st["shard_total"], 80685)
            # alt_fix_unplaced column-offset check
            with urlopen(f"http://127.0.0.1:{port}/api/shards/herv?chrom=alt_fix_unplaced&limit=2") as resp:
                self.assertEqual(resp.status, 200)
                af = json.loads(resp.read())["results"]
                self.assertEqual(len(af), 2)
                self.assertIsInstance(af[0]["start"], int)
                self.assertIsInstance(af[0]["end"], int)
                self.assertEqual(af[0]["cytoband"], "alt_or_unplaced")
            # Expansion expression endpoints
            with urlopen(f"http://127.0.0.1:{port}/api/expr/groups") as resp:
                eg = json.loads(resp.read())
                self.assertEqual(eg["n_groups"], 111)
                laml = next(g for g in eg["groups"] if g["code"] == "TCGA_TUM::LAML")
                self.assertTrue(laml["exclude_from_default_cs_tier"])
            with urlopen(f"http://127.0.0.1:{port}/api/expr/search?cls=LTR&tier=CANCER_SPECIFIC_STRICT&limit=5") as resp:
                es = json.loads(resp.read())
                self.assertEqual(es["matched"], 1442)
                self.assertEqual(len(es["results"]), 5)
            with urlopen(f"http://127.0.0.1:{port}/api/expr/junctions?type=retro&tier=CANCER_SPECIFIC_STRICT&limit=3") as resp:
                ej = json.loads(resp.read())
                self.assertEqual(len(ej["results"]), 3)
            with urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?gene=WASH7P&limit=3") as resp:
                ee = json.loads(resp.read())
                self.assertGreaterEqual(len(ee["results"]), 1)
            with urlopen(f"http://127.0.0.1:{port}/api/expr/locus?f_id=0") as resp:
                el = json.loads(resp.read())
                self.assertEqual(len(el["profile"]), 111)
            if os.path.isfile(os.path.join(DATA, "public_kidney_medulla_herv_tpm.json.gz")):
                with urlopen(f"http://127.0.0.1:{port}/api/kidney_medulla?limit=3") as resp:
                    km = json.loads(resp.read())
                    self.assertEqual(len(km["results"]), 3)
                with urlopen(f"http://127.0.0.1:{port}/api/kidney_medulla?nonref=1&limit=5") as resp:
                    kn = json.loads(resp.read())
                    self.assertGreaterEqual(len(kn["results"]), 5)
            if os.path.isfile(os.path.join(DATA, "tandem_754hap_locus_summary.json.gz")):
                with urlopen(f"http://127.0.0.1:{port}/api/tandem_herv?poly_only=1&limit=5") as resp:
                    th = json.loads(resp.read())
                    self.assertGreaterEqual(len(th["results"]), 5)
        finally:
            srv.shutdown()
            srv.server_close()

    def test_rebuild_20261217_invariants(self):
        # Zero HML-2 automated rows & zero cross-sex / denominator violations in te_orfs
        self.assertEqual(sum(1 for o in self.te_orfs if o.get("sub") == "HML-2"), 0)
        self.assertEqual(sum(1 for o in self.te_orfs if o.get("nh_flag") == "denom_mismatch_hg002_split"), 0)
        for o in self.te_orfs:
            self.assertIn(o.get("tier"), ("INTACT_FULL", "PARTIAL_ORF", "DOMAIN_FRAGMENT"))
            self.assertLessEqual(o["n_int"], o["nh"], o["uid"])
            if o["c"] == "chrX":
                self.assertLessEqual(o["nh"], 561, o["uid"])
            elif o["c"] == "chrY":
                self.assertLessEqual(o["nh"], 190, o["uid"])
            else:
                self.assertLessEqual(o["nh"], 754, o["uid"])
        # Ghost CHM13-coord duplicate HML-2_8q24.3c absent; real locus has verified GRCh38 span
        self.assertFalse(any(x.get("id") == "HML-2_8q24.3c" for x in self.hml2))
        self.assertFalse(any(x.get("id") == "HML-2_8q24.3c" for x in self.te_loci))
        real_8q = next(x for x in self.hml2 if x["id"] == "GEVE_HML-2_chr8_145022315")
        self.assertEqual((real_8q["c"], real_8q["s"], real_8q["e"], real_8q["st"]), ("chr8", 145021244, 145028834, "-"))
        # Mislabeled solo-LTR prv fixed
        by_id = {x["id"]: x for x in self.hml2}
        for sid in ("KCON_NOVEL_LTR5_Hs_chr5_4537481", "KCON_NOVEL_LTR5_Hs_chr7_158980690", "POLYLTR_LTR5_chr9_63823057"):
            self.assertEqual(by_id[sid]["prv"], 0, sid)
            self.assertGreater(by_id[sid]["sltr"], 0, sid)
        # Authoritative r754 canonical invariants
        by_loc = {x.get("loc"): x for x in self.hml2 if x.get("loc")}
        for x in self.hml2:
            r = x.get("r754")
            if not r:
                continue
            self.assertEqual(r["kn"] + r["err"], r["el"], x.get("loc"))
            self.assertIn(r["el"], (754, 561, 190), x.get("loc"))
            self.assertEqual(r["prv"] + r["mc"] + r["delp"] + r["sltr"] + r["rem"] + r["frag"] + r["pre"], r["kn"], x.get("loc"))
        self.assertEqual(by_loc["HML-2_19p12b"]["r754"]["prv"], 121)
        self.assertEqual(by_loc["HML-2_3q13.2"]["r754"]["sc"]["gag"], 662)
        self.assertEqual(by_loc["HML-2_19q13.42"]["r754"]["dr"]["acc"], 0)
        self.assertEqual(by_loc["HML-2_19q13.42"]["r754"]["rem"], 753)
        self.assertEqual(by_loc["HML-2_1q24.1"]["r754"]["dr"]["acc"], 750)
        self.assertEqual(by_loc["HML-2_19p12d"]["r754"]["prv"], 3)
        self.assertEqual(by_loc["HML-2_19p12d"]["r754"]["pre"], 751)
        # Divergent ancient loci are NOT misclassified as pre-integration
        hr = load_json("hml2_rebuild_754hap.json.gz")
        hr_by = {x["locus_id"]: x for x in hr["loci"]}
        for dloc in ("HML-2_8p22", "HML-2_8q24.3b", "HML-2_17p13.1_hg38"):
            self.assertEqual(hr_by[dloc]["pre"], 0, dloc)
            self.assertGreater(hr_by[dloc]["rem"], 700, dloc)
        # Track 2 catalogs & class labels
        h2_all = load_json("rm424_all_hml2_1259.json.gz")
        nr = load_json("nonref_herv_473.json.gz")
        self.assertEqual(len(h2_all), 1259)
        self.assertEqual(len(nr), 473)
        self.assertEqual(Counter(x["cls"] for x in nr), Counter({"LINE-1": 369, "HML-2": 59, "HERV_LTR": 45}))
        self.assertFalse(any(x["sub"] == "INS" for x in nr))
        # Shard manifest & GitHub 100 MB file limit (strictly < 50 MB everywhere)
        self.assertEqual(self.manifest["shards"]["file_count"], 53)
        self.assertLess(self.manifest["shards"]["max_file_bytes"], 10 * 1024 * 1024)
        for root_dir in (DOCS, os.path.join(ROOT, "api")):
            for dp, _, fns in os.walk(root_dir):
                for fn in fns:
                    fp = os.path.join(dp, fn)
                    self.assertLess(os.path.getsize(fp), 50 * 1024 * 1024, fp)

    def test_expansion_20261217_clades_and_expr(self):
        # v2 HERV clade classifier parity across all 26 HERV shards
        hdir = os.path.join(DATA, "shards", "herv")
        clade_prim = Counter()
        total_prim = 0
        for fn in sorted(os.listdir(hdir)):
            if not fn.endswith(".herv.json.gz") or fn == "alt_fix_unplaced.herv.json.gz":
                continue
            with gzip.open(os.path.join(hdir, fn), "rt", encoding="utf-8") as fh:
                for r in json.load(fh):
                    clade_prim[r[5]] += 1
                    total_prim += 1
        self.assertEqual(total_prim, 523082)
        self.assertEqual(clade_prim["HML-2"], 1259)
        self.assertEqual(clade_prim["HML-6"], 503)
        self.assertEqual(clade_prim["HML-7"], 227)
        self.assertEqual(clade_prim["HML-8"], 2221)
        self.assertEqual(clade_prim["MER41"], 5696)
        self.assertEqual(clade_prim["MER4/HERV-4"], 9635)
        hervk_sum = sum(clade_prim[f"HML-{i}"] for i in range(1, 11)) + clade_prim["ERVK-other"]
        self.assertEqual(hervk_sum, 7499)

        # Manifest & receipt checks for recount3 111-group retrotransposon TPM bundle
        em = self.manifest.get("expr")
        self.assertIsNotNone(em)
        self.assertEqual(em["metric"], "recount3_coverage_TPM")
        self.assertEqual(em["clade_classifier_version"], "v2_strict_boundary_repclass_gated")
        self.assertEqual(em["n_groups"], 111)
        self.assertEqual(em["n_samples_ok"], 28858)
        self.assertEqual(em["file_count"], 188)
        self.assertEqual(len(em["group_shards"]), 111)
        self.assertEqual(len(em.get("tx_models") or {}), 25)
        self.assertEqual(len(em.get("rm_arch") or {}), 25)
        self.assertLess(em["max_file_bytes"], 10 * 1024 * 1024)
        self.assertTrue(em["laml_excluded_from_default_cs_tier"])
        # Exact parity between full and indexed counts for every non-LOW tier
        for k, v in em["tier_counts_full"].items():
            if "::LOW" in k:
                continue
            self.assertEqual(em["tier_counts_indexed"][k], v, k)
        # No DNA/RC/Unknown classes in vocab
        edir = os.path.join(DATA, "expr")
        with open(os.path.join(edir, "vocab.json"), "r", encoding="utf-8") as fh:
            vocab = json.load(fh)
        with open(os.path.join(edir, "groups_111.json"), "r", encoding="utf-8") as fh:
            g111 = json.load(fh)
        self.assertEqual(g111.get("gencode_release"), "v50")
        self.assertEqual(vocab["top_class"], ["GENE", "LTR", "LINE", "SINE", "Retroposon", "PLE"])
        # Spot-check binary shard raw lengths for Kidney - Medulla (032) and LAML (067)
        exp_raw = 3 * em["n_features_indexed_web"]
        for gid in ("000", "032", "067", "110"):
            with gzip.open(os.path.join(edir, "g", f"{gid}.bin.gz"), "rb") as fh:
                raw = fh.read()
            self.assertEqual(len(raw), exp_raw, gid)
        # Tandem HERV 754-haplotype & dual-mode public kidney invariants
        tp = os.path.join(DATA, "tandem_754hap_locus_summary.json.gz")
        if os.path.isfile(tp):
            td = load_json("tandem_754hap_locus_summary.json.gz")
            tloci = td.get("loci", [])
            self.assertEqual(len(tloci), 228)
            by_tid = {x["locus_id"]: x for x in tloci}
            self.assertEqual(by_tid["TH_176_HML2_chr7_4582k"]["max_n_units"], 6)
            self.assertEqual(by_tid["TH_176_HML2_chr7_4582k"]["n_hprc_ok"], 754)
            self.assertEqual(by_tid["TH_097_HERVH_chr19_43323k"]["max_n_units"], 12)
            self.assertEqual(by_tid["TH_046_HERVH_chr11_94345k"]["max_n_units"], 8)
            self.assertEqual(by_tid["TH_017_HERVE_chr1_206052k"]["max_n_units"], 4)
            self.assertEqual(sum(1 for x in tloci if x["classification"] == "SINGLE_TO_TANDEM_POLYMORPHIC"), 47)
            self.assertEqual(sum(1 for x in tloci if x["classification"] == "TRUE_DIRECT_TANDEM_POLYMORPHIC"), 13)
            self.assertEqual(sum(1 for x in tloci if x["classification"] == "NESTED_L1_OR_SVA_INSERTION"), 20)
            self.assertGreaterEqual(td.get("expr_crosslink", {}).get("n_loci_linked_ltr", 0), 220)
        kp = os.path.join(DATA, "public_kidney_medulla_herv_tpm.json.gz")
        if os.path.isfile(kp):
            kd = load_json("public_kidney_medulla_herv_tpm.json.gz")
            self.assertEqual(kd.get("n_samples_done"), 12)
            self.assertEqual(kd.get("quantification_mode"), "dual_total_and_indep_shared_denom")
            self.assertGreater(len(kd.get("herv_rows", [])), 30000)
            self.assertGreaterEqual(len(kd.get("nonref_hervs", [])), 40)
            cols = kd["herv_cols"]
            ci = {c: i for i, c in enumerate(cols)}
            by_kid = {r[ci["id"]]: r for r in kd["herv_rows"]}
            # Direction-respecting overlap checks
            r_3q = by_kid["HERVK-int__3q12.3__chr3_101691893_101701015_p"]
            self.assertEqual(r_3q[ci["overlap_class"]], "ANNOTATED_TE_TRANSCRIPT")
            self.assertEqual(r_3q[ci["host_sub_valid"]], 0)
            self.assertGreater(r_3q[ci["med_tot"]], r_3q[ci["med_non_gc"]])
            r_c11 = by_kid["LTR5B__11q21__chr11_93744697_93745652_m"]
            self.assertEqual(r_c11[ci["overlap_class"]], "TE_TSS_INITIATED")
            self.assertEqual(r_c11[ci["host_sub_valid"]], 0)
            self.assertGreater(r_c11[ci["med_tot"]], 1.0)
            r_aco = by_kid["LTR5_Hs__1p32.3__chr1_54636121_54637097_m"]
            self.assertEqual(r_aco[ci["overlap_class"]], "EXONIZED_INTERNAL_OR_3P")
            self.assertEqual(r_aco[ci["host_sub_valid"]], 1)

    def test_wave2_20261218_profiles_repeats_and_freqs(self):
        # Consensus structural profiles + exact breaks + TSDs
        cp = load_json("te_cons_profiles.json.gz")
        self.assertEqual(cp["n_profiles"], 7554)
        loci = cp["loci"]
        nonref_ids = {x["id"] for x in self.te_loci if x.get("rs") in ("ABSENT", "empty_site")}
        self.assertEqual(sum(1 for lid in nonref_ids if lid in loci), 0)
        ervw = loci["CURATED_ERVW-1"]
        self.assertEqual(ervw["l5"][0], "LTR17")
        self.assertEqual(ervw["l3"][0], "LTR17")
        self.assertEqual(ervw["tsd"][:4], ["CAAC", "CAAC", 4, 0])
        self.assertEqual(len(ervw["gb"]["env"]["b"]), 0)
        k102_cp = loci["GEVE_HML-2_chr1_155627590"]
        self.assertEqual(k102_cp["tsd"][:4], ["GGGATG", "GGGATG", 6, 0])
        l1 = loci["GEVE_L1PA3_chr19_43242872"]
        self.assertEqual(len(l1["gb"]["orf2p"]["b"]), 5)
        self.assertGreaterEqual(sum(1 for v in loci.values() if "tsd" in v), 2200)

        # Non-HERV TE repeats & SVA VNTRs
        nh = load_json("nonherv_te_repeats.json.gz")
        self.assertEqual(nh["n_total"], 22928)
        self.assertEqual(nh["n_poly"], 11715)
        self.assertEqual(nh["by_mechanism"]["SVA_VNTR_POLYMORPHIC"], 2148)

        # Zero bogus autosomal 0% frequency on GRCh38-present loci (only verified 463/463-deleted GRCh38-private PRIMA4_LTR)
        rem_tl = [x["id"] for x in self.te_loci if x.get("rs") != "empty_site" and (x.get("nh") or 0) > 0 and x.get("pf") == 0]
        self.assertEqual(rem_tl, ["POLYLTR_PRIMA4_LTR_chr19_54679941"])
        rem_h2 = [x["id"] for x in self.hml2 if x.get("et") != "empty_site" and (x.get("nh") or 0) > 0 and x.get("pf") == 0]
        self.assertEqual(rem_h2, [])
        ltr16 = next(x for x in self.te_loci if x["id"] == "POLYLTR_LTR16D2_chr12_10961538")
        self.assertEqual((ltr16["np"], ltr16["nh"], ltr16["pf"]), (754, 754, 1.0))
        self.assertEqual(ltr16["polyltr_sv"][:3], [22, 463, -431])

        # GENCODE v50 lncRNAs & pseudogenes (incl. 1q22 chimeric locus ENSG00000287839)
        lnc = load_json("lncrna_te_exons.json.gz")
        pg = load_json("pseudogenes_te.json.gz")
        self.assertGreater(len(lnc), 25000)
        self.assertTrue(any(g["ensg"] == "ENSG00000287839" and g.get("tx_fusion") for g in pg))
        k102 = next(x for x in self.hml2 if x["id"] == "GEVE_HML-2_chr1_155627590")
        self.assertEqual(k102["tx_fusion"]["partner_uid"], "pg:ENSG00000287839")

        # Frontend hygiene: zero legacy tandem jargon or generic ORF2p disruption string
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh:
            app_js = fh.read()
        with open(os.path.join(DOCS, "js", "expr.js"), encoding="utf-8") as fh:
            expr_js = fh.read()
        self.assertEqual(subprocess.run(["node", "--check", os.path.join(DOCS, "js", "expr.js")], capture_output=True).returncode, 0)
        for bad in ("Internal unit (I", "Expanded copy (>", "ORF2p disrupted by premature stop / frameshift"):
            self.assertNotIn(bad, app_js)
        self.assertIn("renderCatSchematicForExpr", expr_js)
        self.assertIn("openNonhervRepeatSheet", expr_js)
        # Ensure renderCladeArchitectureAndRoutes hits renderTeConsensusSchematicSvg for gamma_class1 (HERVH/ERVW)
        self.assertIn("if (hervProf) {", app_js)
        self.assertNotIn("['beta_hervk', 'spuma_hervl', 'metaviridae', 'other_rt', 'gamma_herv'", app_js)

    def test_audit_20261218_all_classes(self):
        # 1. Single authoritative tier across all 1,259 HML-2 loci (HML-2 vs LTR shards) + all 111 group bins valid
        expr_dir = os.path.join(DATA, "expr")
        vocab = load_json(os.path.join("expr", "vocab.json"))
        g111 = load_json(os.path.join("expr", "groups_111.json"))
        hml2_full = load_json(os.path.join("expr", "hml2_1259_full_111grp.json.gz"))
        K = g111["n_features_indexed"]
        self.assertEqual(len(hml2_full["loci"]), 1259)
        self.assertEqual(len(g111["groups"]), 111)
        h_by_fid = {loc["f_id"]: loc for loc in hml2_full["loci"]}
        ltr_tiers = {}
        for fn in ("features_ltr_0.json.gz", "features_ltr_1.json.gz", "features_ltr_2.json.gz"):
            for r in load_json(os.path.join("expr", fn)):
                if r[0] in h_by_fid:
                    ltr_tiers[r[0]] = (r[2], vocab["tier"][r[16]], r[16])
        self.assertEqual(len(ltr_tiers), 1259)
        tier_diffs = [fid for fid, loc in h_by_fid.items() if loc.get("tier") != ltr_tiers[fid][1] or loc.get("tier_i") != ltr_tiers[fid][2]]
        self.assertEqual(tier_diffs, [], f"HML-2 vs LTR tier mismatch: {tier_diffs[:5]}")
        # Verify all 111 binary group shards exist and match exact byte length 3 * K (u16 med + u8 pct*2)
        for g in g111["groups"]:
            bp = os.path.join(expr_dir, "g", f"{g['id']:03d}.bin.gz")
            self.assertTrue(os.path.isfile(bp), bp)
            with gzip.open(bp, "rb") as fh:
                raw = fh.read()
            self.assertEqual(len(raw), 3 * K, f"Bad bin size for group {g['id']}: {len(raw)} vs {3 * K}")

        # 2. Exonized TE links: zero disjoint TSS rows, 100% of te_f_ids resolved in exonized_te_meta.json.gz
        te_meta_doc = load_json(os.path.join("expr", "exonized_te_meta.json.gz"))
        meta_fids = {r[0] for r in te_meta_doc["rows"]}
        self.assertEqual(len(meta_fids), len(te_meta_doc["rows"]))
        disjoint = 0
        unresolved = 0
        tot_ex = 0
        row_tss = 0
        for i in range(5):
            for r in load_json(os.path.join("expr", f"exonized_tx_links_{i}.json.gz")):
                tot_ex += 1
                if r[0] not in meta_fids:
                    unresolved += 1
                txs = {x for x in (r[13] or "").split(",") if x}
                tsxs = {x for x in (r[14] or "").split(",") if x}
                if r[11]:
                    row_tss += 1
                    if not tsxs or not tsxs.issubset(txs):
                        disjoint += 1
                else:
                    self.assertEqual(tsxs, set())
        self.assertEqual(tot_ex, 417814)
        self.assertEqual(unresolved, 0)
        self.assertEqual(disjoint, 0)
        self.assertEqual(row_tss, 46555)

        # 3 & 4. Manifest tracks js/expr.js, 77,031 total (76,933 + 98 standalone tandem), 168 classified arrays, zero /754 literals in app.js
        self.assertIn("js/expr.js", self.manifest["assets"])
        self.assertEqual(self.manifest["counts"]["browser_catalog_records"], 77031)
        self.assertEqual(self.manifest["counts"]["tandem_herv_classified_arrays"], 168)
        self.assertEqual(self.manifest["counts"]["tandem_herv_standalone_records"], 98)
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh:
            app_js = fh.read()
        with open(os.path.join(DOCS, "js", "expr.js"), encoding="utf-8") as fh:
            expr_js = fh.read()
        self.assertIn("const PAN_BUILD_DATE = '2026-12-18';", app_js)
        self.assertNotIn("/754", app_js)
        self.assertNotIn("/ 754", app_js)
        self.assertNotIn("MAX_EXPORT_ROWS", expr_js)
        self.assertNotIn("# warning: Truncated", expr_js)
        self.assertNotIn("browser export cap", expr_js)
        self.assertIn("e - s > 25000", app_js)
        self.assertIn("e - r.start > 25000", app_js)
        self.assertIn("x.bp <= 25000", app_js)
        self.assertIn("function buildRecordSearchText(", app_js)
        self.assertIn("function getRecordExons(", app_js)
        self.assertIn("function ensureDetailData(", app_js)
        self.assertIn("function ensureFullCatalog(", app_js)
        self.assertIn("function runWhenFullCatalogReady(", app_js)
        self.assertIn("function applyBrowseBootstrap(", app_js)
        self.assertIn("function renderRmArchAndExonSvg(", expr_js)
        self.assertIn("function renderHostTranscriptContextSvg(", expr_js)
        self.assertIn("function formatStructLabel(", expr_js)
        self.assertIn("__TRUE_HERV__", expr_js)
        self.assertIn("LTR_HERV", expr_js)
        # Verify THE1A__1p36.21__chr1_15305545_15308092_p (Dfam 4.0 dual-length MaLR) & FHAD1 per-tx CDS accuracy
        with gzip.open(os.path.join(DATA, "expr", "rm_arch", "chr1.rm.json.gz"), "rt", encoding="utf-8") as fh:
            rm1 = json.load(fh)
        with open(os.path.join(DATA, "expr", "rm_arch", "vocab.json"), "r", encoding="utf-8") as fh:
            rmv = json.load(fh)
        the1a_id = "THE1A__1p36.21__chr1_15305545_15308092_p"
        self.assertIn(the1a_id, rm1)
        the1a_segs, the1a_links = rm1[the1a_id]
        self.assertEqual(len(the1a_segs), 8)
        self.assertTrue(any(rmv["rep"][s[3]] == "THE1A" and s[9] == 1 and s[8] == 1580 for s in the1a_segs))
        self.assertTrue(any(rmv["rep"][s[3]] == "AluY" and s[9] == 3 and s[2] == 0 for s in the1a_segs))
        link_cr_by_tx = {lk[10][0]: lk[4] for lk in the1a_links}
        self.assertEqual(link_cr_by_tx.get("375996.6"), 3)  # FHAD1-204 retained_intron -> PC_GENE_OTHER_EXON (not CDS)
        self.assertEqual(link_cr_by_tx.get("375997.8"), 2)  # FHAD1-205 protein_coding -> CDS
        self.assertEqual(link_cr_by_tx.get("524761.5"), 2)  # FHAD1-220 protein_coding -> CDS
        self.assertEqual(link_cr_by_tx.get("375995.3"), 2)  # FHAD1-203 protein_coding -> CDS
        with gzip.open(os.path.join(DATA, "expr", "tx_models", "chr1.tx.json.gz"), "rt", encoding="utf-8") as fh:
            tx1 = json.load(fh)
        self.assertIn("ENSG00000142621.23", tx1["gc"])
        self.assertEqual(tx1["gc"]["ENSG00000142621.23"][0], "688493.1")
        with gzip.open(os.path.join(DATA, "shards", "herv", "chr1.herv.json.gz"), "rt", encoding="utf-8") as fh:
            h1 = {r[0]: r for r in json.load(fh)}
        self.assertEqual(h1[the1a_id][7], "provirus_2ltr")
        fix_rec = self.manifest["expr"].get("exon_arch_and_coding_role_fix_20261218") or {}
        self.assertEqual(fix_rec.get("coding_role_final_counts", {}).get("CDS"), 23418)
        self.assertEqual(sum((fix_rec.get("coding_role_final_counts") or {}).values()), 417814)
        self.assertIn("if (!summaryViewsBuilt && DB.unified.length) buildSummaryViews();", app_js)
        self.assertIn("|| a.name.localeCompare(b.name);", app_js)
        boot_path = os.path.join(DATA, "browse_bootstrap.json.gz")
        self.assertTrue(os.path.isfile(boot_path), "browse_bootstrap.json.gz missing")
        with gzip.open(boot_path, "rt", encoding="utf-8") as bfh:
            boot_doc = json.load(bfh)
        self.assertEqual(boot_doc.get("total_unified"), 90935)
        self.assertEqual(boot_doc.get("total_catalog"), 77031)
        self.assertEqual(len(boot_doc.get("rows") or []), 50)
        self.assertLess(os.path.getsize(boot_path), 100_000)
        self.assertNotIn("DB.byUid[`nc:${base}`]", expr_js)
        self.assertIn("DB.byUid[`ncg:${base}`]", expr_js)
        self.assertIn("activeBinGid", expr_js)
        self.assertIn("reqSeq", expr_js)
        self.assertIn("setExprExportEnabled", expr_js)
        self.assertIn("cls === 'ltr' ? document.getElementById('ef-clade').value : ''", expr_js)
        self.assertIn("cls !== 'hml2' && document.getElementById('ef-f-tss').checked", expr_js)
        self.assertIn("<th>% of exon covered</th>", expr_js)
        self.assertNotIn("<th>% TE</th>", expr_js)
        self.assertNotIn("pct_ge1", expr_js)
        self.assertNotIn("≥1", expr_js)
        self.assertNotIn("&ge;1 TPM", expr_js)
        self.assertIn("getExprUrlParams", expr_js)
        self.assertIn("setPendingExprParams", expr_js)
        self.assertIn("prev.mode === 'expr'", app_js)
        self.assertIn("panRegisterExprSheet", app_js)
        self.assertIn("x.r754", app_js)
        self.assertIn("Total prv-bearing", app_js)
        self.assertIn("series_754_kcon_total_prv_bearing", app_js)
        self.assertNotIn("if (r.kind === 'hml2' && (r.cnv.mc || 0) > 0) r.hasTandem = true;", app_js)

        # 5. Manifest distinguishes active GENCODE v50 from legacy v49 secondary kidney/EM inputs
        uv = self.manifest["upstream_versions"]
        self.assertEqual(uv.get("gencode_active_release"), "v50")
        self.assertIn("v50", uv.get("gencode", ""))
        self.assertIn("v49", uv.get("gencode_legacy_secondary", ""))
        self.assertIn("v50", uv.get("genome_hg38", ""))

        # 6. check_upstream_versions.py must fail (exit 1) when offline / unreachable
        import sys
        import importlib.util
        import unittest.mock as mock
        import io
        spec = importlib.util.spec_from_file_location("cuv", os.path.join(ROOT, "scripts", "check_upstream_versions.py"))
        cuv = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cuv)
        buf = io.StringIO()
        with mock.patch.object(cuv, "fetch_text", side_effect=OSError("offline")), \
             mock.patch.object(sys, "stdout", buf):
            with self.assertRaises(SystemExit) as cm:
                cuv.main()
        self.assertEqual(cm.exception.code, 1)
        self.assertNotIn("All checked upstream references match", buf.getvalue())
        self.assertIn("UNKNOWN", buf.getvalue())

        # Execute JS helpers in Node vm: getL1OrfStat, isChm13OnlyRec, exportTsv true total, single renderBrowse on #browse
        node_code = r"""
const fs = require('fs'), vm = require('vm');
const appSrc = fs.readFileSync(process.argv[1], 'utf8');
const exprSrc = fs.readFileSync(process.argv[2], 'utf8');
const s1 = appSrc.indexOf('const PAN_BUILD_DATE =');
const e1 = appSrc.indexOf('\nlet activeLookupMode', s1);
const ctx = { console };
vm.runInNewContext(appSrc.slice(s1, e1), ctx);
const l1x = ctx.getL1OrfStat({ c: 'chrX', o1h: 561, o2h: 557 }, { c: 'chrX', nh: 561 }, 'orf1', []);
const l1x2 = ctx.getL1OrfStat({ c: 'chrX', o1h: 561, o2h: 557 }, { c: 'chrX', nh: 561 }, 'orf2', []);
const l1xtr = ctx.getL1OrfStat({ c: 'chrX', o1h: 745, o2h: 0 }, { c: 'chrX', nh: 561 }, 'orf1', [{ ft: 'orf1p', n_int: 561, nh: 561 }]);
const l1y = ctx.getL1OrfStat({ c: 'chrY', o1h: 185, o2h: 190 }, { c: 'chrY', nh: 189 }, 'orf2', [{ ft: 'orf2p', n_int: 189, nh: 189 }]);
const chm = ctx.isChm13OnlyRec({ refGenome: 'CHM13' });
const hg = ctx.isChm13OnlyRec({ refGenome: 'GRCh38' });
// Test exportTsv streams >25,000 rows via chunked Blob with mapRow, escaping, and zero truncation
const es = exprSrc.indexOf('function exportTsv(');
const ee = exprSrc.indexOf('\n  function findCatalogRecord(', es);
let captured = null;
const ectx = { PAN_RELEASE_ID: 'rel-test', Blob, dl: (fn, data) => { captured = data; } };
const items30k = Array.from({ length: 30000 }, (_, i) => i === 0 ? ['x\ty\r\nz', 1] : ['v' + i, i]);
ectx.items30k = items30k;
const expMeta = vm.runInNewContext(exprSrc.slice(es, ee) + '\nexportTsv("t.tsv", ["a", "b"], items30k, 30000, { filters: "cls=hml2", mapRow: x => x });', ectx);
const expIsBlob = captured instanceof Blob;
const expText = expIsBlob ? '' : String(captured || '');
// Test describeExprFilters('shards') emits only applicable filters (no stale chrom on hml2/nonref/nhrep; explicit poly_only on nhrep)
const ds1 = exprSrc.indexOf('function describeExprFilters(');
const de1 = exprSrc.indexOf('\n  window.getExprUrlParams =', ds1);
const makeShDom = vals => ({ getElementById: id => vals[id] || null });
const runDesc = (ds, chrom, vals) => {
  const sctx = { STATE: { feat: { cls: 'hml2' }, spl: { ds: 'retro' }, kid: { mode: 'herv' }, shards: { ds, chrom } }, CACHE: { teVocab: { classes: ['LINE/L1', 'SINE/Alu'] } }, document: makeShDom(vals) };
  return vm.runInNewContext(exprSrc.slice(ds1, de1) + '\ndescribeExprFilters("shards");', sctx);
};
const shHerv = runDesc('herv', 'chr1', { 'sh-clade': { value: 'HERV-H' }, 'sh-struct': { value: 'provirus' } });
const shHml2 = runDesc('hml2', 'chr1', { 'sh-pcls': { value: 'polymorphic_del' } });
const shNonref = runDesc('nonref', 'chr1', { 'sh-nrcls': { value: 'HML-2' } });
const shNhPoly1 = runDesc('nhrep', 'chr1', { 'sh-nhpoly': { checked: true }, 'sh-nhnosd': { checked: true }, 'sh-nhn': { value: '3' } });
const shNhPoly0 = runDesc('nhrep', 'chr1', { 'sh-nhpoly': { checked: false }, 'sh-nhnosd': { checked: false } });
const shTe = runDesc('te', 'chr22', { 'sh-tecls': { value: '0' } });
// Test runWhenFullCatalogReady fails visibly without looping or calling action on failed load
const rf1 = appSrc.indexOf('function showCatalogActionError(');
const rf2 = appSrc.indexOf('\nfunction ensureFullCatalog(', rf1);
let actionCalls = 0, noticeMsg = '', ensureCalls = 0;
const fctx = {
  fullCatalogLoaded: false, catalogYieldUrgent: false, activeLookupMode: false, fullCatalogError: new Error('HTTP 500'),
  document: { getElementById: () => ({ textContent: '', innerHTML: '' }) },
  esc: s => String(s), showViewCopyNotice: m => { noticeMsg = m; }, console,
  ensureFullCatalog: () => { ensureCalls++; return Promise.resolve(false); },
};
vm.runInNewContext(appSrc.slice(rf1, rf2), fctx);
const failPromise = fctx.runWhenFullCatalogReady(() => { actionCalls++; return true; }, 'export');
// Test applyUrlState on #browse invokes renderBrowse exactly once
const as1 = appSrc.indexOf('function applyUrlState()');
const ae1 = appSrc.indexOf('\nfunction handleBrowserHistoryNav()', as1);
const ss1 = appSrc.indexOf('function switchTab(');
const se1 = appSrc.indexOf('\ndocument.querySelectorAll(\'.nav-btn\')', ss1);
let rbCount = 0;
const fakeEl = () => ({ value: '', options: [], selectedIndex: -1, style: {}, classList: { toggle() {}, contains() { return false; } }, setAttribute() {} });
const els = { 'tab-browse': fakeEl(), 'single-q': fakeEl(), 'lookup-results': fakeEl() };
const rctx = {
  suppressHashSync: false, lastAppliedHash: '', browseView: 'elements', activeLookupMode: false,
  lookupMode: 'single', lookupSubFilter: 'all', browseSortCustomized: false,
  SORT_STATE: { browse: { col: 'var', dir: 1 } }, compareMap: new Map(), DB: { byUid: {}, legacyTeorfByUid: {} },
  URLSearchParams, window: { location: { hash: '#browse' } },
  document: { getElementById: id => els[id] || null, querySelectorAll: () => [] },
  syncAllMasterCheckboxes() {}, syncSortPresetSelect() {}, updateCompareBars() {},
  toggleBatchDrawer() {}, runLookup() {}, setLookupSubFilter() {}, syncUrlState() {},
  renderBrowse() { rbCount++; }, renderLookupPage() {}, renderSubfamSummary() {}, renderTfSummary() {},
  setBrowseView(v, doRender) { rctx.browseView = v; if (doRender && v === 'elements') rbCount++; },
};
vm.runInNewContext(appSrc.slice(as1, ae1) + '\n' + appSrc.slice(ss1, se1) + '\napplyUrlState();', rctx);
Promise.all([expIsBlob ? captured.text() : Promise.resolve(expText), failPromise]).then(([txt, failRes]) => {
  const expLines = txt.trimEnd().split('\n');
  const expHdrComments = expLines.filter(l => l.startsWith('# '));
  console.log(JSON.stringify({
    l1x: l1x.text, l1x2: l1x2.text, l1xtr: l1xtr.text, l1y: l1y.text, chm, hg,
    expIsBlob, expMeta, hdrComments: expHdrComments.join('\n'),
    headerLine: expLines[expHdrComments.length],
    firstRow: expLines[expHdrComments.length + 1],
    lastLine: expLines[expLines.length - 1],
    dataRows: expLines.length - expHdrComments.length - 1,
    shHerv, shHml2, shNonref, shNhPoly1, shNhPoly0, shTe,
    failRes, actionCalls, ensureCalls, noticeMsg,
    rbCount,
  }));
});
"""
        ev = subprocess.run(["node", "-e", node_code, os.path.join(DOCS, "js", "app.js"), os.path.join(DOCS, "js", "expr.js")], capture_output=True, text=True, check=True)
        out = json.loads(ev.stdout)
        self.assertEqual(out["l1x"], "561/561")
        self.assertEqual(out["l1x2"], "557/561")
        self.assertEqual(out["l1xtr"], "561/561")
        self.assertEqual(out["l1y"], "189/189")
        self.assertTrue(out["chm"])
        self.assertFalse(out["hg"])
        self.assertTrue(out["expIsBlob"])
        self.assertEqual(out["expMeta"]["exportedRows"], 30000)
        self.assertEqual(out["expMeta"]["totalRows"], 30000)
        self.assertGreater(out["expMeta"]["chunks"], 1)
        self.assertEqual(out["dataRows"], 30000)
        self.assertNotIn("Truncated", out["hdrComments"])
        self.assertIn("# exported_rows: 30000", out["hdrComments"])
        self.assertIn("total_matching_rows: 30000", out["hdrComments"])
        self.assertIn("# release: rel-test", out["hdrComments"])
        self.assertIn("# assembly: GRCh38.p14", out["hdrComments"])
        self.assertIn("# filters: cls=hml2", out["hdrComments"])
        self.assertEqual(out["headerLine"], "a\tb")
        self.assertEqual(out["firstRow"], "x y z\t1")
        self.assertEqual(out["lastLine"], "v29999\t29999")
        self.assertIn("chrom=chr1", out["shHerv"])
        self.assertIn("clade=HERV-H", out["shHerv"])
        self.assertNotIn("chrom=", out["shHml2"])
        self.assertIn("pcls=polymorphic_del", out["shHml2"])
        self.assertNotIn("chrom=", out["shNonref"])
        self.assertIn("cls=HML-2", out["shNonref"])
        self.assertNotIn("chrom=", out["shNhPoly1"])
        self.assertIn("poly_only=1", out["shNhPoly1"])
        self.assertIn("exclude_segdup=1", out["shNhPoly1"])
        self.assertIn("min_copies=3", out["shNhPoly1"])
        self.assertIn("poly_only=0", out["shNhPoly0"])
        self.assertNotIn("exclude_segdup=", out["shNhPoly0"])
        self.assertIn("chrom=chr22", out["shTe"])
        self.assertIn("rm_class=LINE/L1", out["shTe"])
        self.assertFalse(out["failRes"])
        self.assertEqual(out["actionCalls"], 0)
        self.assertEqual(out["ensureCalls"], 1)
        self.assertIn("HTTP 500", out["noticeMsg"])
        self.assertEqual(out["rbCount"], 1, f"Expected 1 renderBrowse call on #browse, got {out['rbCount']}")

        # 7. API pagination (offset + limit > 500) and /api/files/ direct download
        import threading
        import urllib.request
        import urllib.error
        aspec = importlib.util.spec_from_file_location("pan_api_srv", os.path.join(ROOT, "api", "server.py"))
        pan_api = importlib.util.module_from_spec(aspec)
        aspec.loader.exec_module(pan_api)
        srv = pan_api.ThreadingHTTPServer(("127.0.0.1", 0), pan_api.PanDarkHandler)
        port = srv.server_address[1]
        th = threading.Thread(target=srv.serve_forever, daemon=True)
        th.start()
        try:
            p0 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/hml2_all?limit=10&offset=0").read())
            p1 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/hml2_all?limit=10&offset=10").read())
            self.assertEqual(p0["returned"], 10)
            self.assertEqual(p1["returned"], 10)
            self.assertEqual(p1["offset"], 10)
            self.assertTrue({r["locus_id"] for r in p0["results"]}.isdisjoint({r["locus_id"] for r in p1["results"]}))
            big = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/hml2_all?limit=600").read())
            self.assertEqual(big["returned"], 600)
            mf_raw = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/files/manifest.json").read())
            self.assertEqual(mf_raw["release_id"], self.manifest["release_id"])
            with self.assertRaises(urllib.error.HTTPError) as herr:
                urllib.request.urlopen(f"http://127.0.0.1:{port}/api/files/..%2Findex.html")
            self.assertIn(herr.exception.code, (403, 404))
            ex0 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?limit=3&offset=0").read())
            ex1 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?limit=3&offset=3").read())
            self.assertEqual(ex0["returned"], 3)
            self.assertEqual(ex1["returned"], 3)
            self.assertIn("other_gene_tss_tx_ids", ex0["results"][0])
            self.assertNotEqual(ex0["results"][0], ex1["results"][0])
            extss = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?is_tss=1&limit=3").read())
            self.assertEqual(extss["returned"], 3)
            self.assertTrue(all(r["is_tss"] for r in extss["results"]))
            exq0 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?q=LTR5_Hs&limit=2&offset=0").read())
            exq1 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?q=LTR5_Hs&limit=2&offset=2").read())
            self.assertGreaterEqual(exq0["returned"], 1)
            self.assertIn("te_subfamily", exq0["results"][0])
            if exq1["returned"]:
                self.assertNotEqual(exq0["results"][0], exq1["results"][0])
            exte = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?te=LTR5_Hs&limit=2").read())
            self.assertGreaterEqual(exte["returned"], 1)
            self.assertTrue(all("ltr5_hs" in (r["te_subfamily"] + r["te_id"]).lower() for r in exte["results"]))
            kn0 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/kidney_medulla?nonref=1&offset=0&limit=2").read())
            kn1 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/kidney_medulla?nonref=1&offset=2&limit=2").read())
            self.assertEqual(kn0["returned"], 2)
            self.assertEqual(kn1["returned"], 2)
            self.assertTrue({r["id"] for r in kn0["results"]}.isdisjoint({r["id"] for r in kn1["results"]}))
            thp = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/tandem_herv?poly_only=1&limit=5").read())
            self.assertEqual(thp["matched"], 105)
            thu = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/tandem_herv?unit_var_only=1&limit=5").read())
            self.assertEqual(thu["matched"], 106)
        finally:
            srv.shutdown()
            srv.server_close()

        # 8. Pass 2 checks: 104 embedded r754, 119 twin_primed L1s, 0 chrY LTR12B unlabeled, manifest receipt
        hml2 = load_json("hml2_322.json")
        self.assertEqual(sum(1 for x in hml2 if x.get("r754")), 104)
        for nid in ("POLYLTR_LTR5_Hs_chr4_9979980", "POLYLTR_LTR5_chr6_26734078", "KCON_NOVEL_LTR5_Hs_chr10_132630708", "POLYLTR_LTR5_Hs_chr19_57485569"):
            self.assertTrue(any(x["id"] == nid and x.get("r754") for x in hml2), nid)
        cp_loci = load_json("te_cons_profiles.json.gz")["loci"]
        self.assertEqual(sum(1 for v in cp_loci.values() if v.get("twin_primed")), 114)
        self.assertIn("strand_mismatch_note", cp_loci.get("POLYLTR_LTR12B_chrY_20083088", {}))
        self.assertIn("audit_pass2_20261218", self.manifest)
        self.assertIn("5&prime;-inverted (twin-primed) LINE-1", app_js)
        self.assertIn("Component fragment (", app_js)

        # 9. UI/data polish checks (2026-12-18):
        #    - Kidney Medulla demoted from #expr-sub-tabs & ex-kid-strip removed
        #    - 75bp tooltip present; Exonized TE rows clickable via data-ex-row-fid
        #    - Single unified track in renderTeConsensusSchematicSvg (no row2Bg / Partial/frag amber)
        #    - DOMAIN_FRAGMENT stubs rendered muted (not amber #d97706 or #92400e)
        #    - hap_diversity.json.gz maps Protein_Missing/Deletion accurately (0 miss > 0; 1p31.1b pol abs=115)
        with open(os.path.join(DOCS, "js", "expr.js"), encoding="utf-8") as fh:
            expr_js = fh.read()
        self.assertNotIn('data-esub="kidney"', expr_js)
        self.assertIn('id="btn-open-kidney-sub"', expr_js)
        self.assertNotIn("ex-kid-strip", expr_js)
        self.assertNotIn("Kidney Med / Cor", expr_js)
        self.assertIn("75 bp RNA-seq reads", expr_js)
        self.assertIn("data-ex-row-fid=", expr_js)
        self.assertNotIn("Partial/frag", app_js)
        self.assertNotIn("aa frag)</span>", app_js)
        self.assertNotIn("${row2Bg}", app_js)
        self.assertNotIn("${row2Ends}", app_js)
        hd_hml2 = load_json("hap_diversity.json.gz")["hml2"]
        self.assertEqual(hd_hml2["HML-2_1p31.1b"]["dis"]["pol"], {"abs": 115, "canon": 874})
        self.assertEqual(hd_hml2["HML-2_12q24.33"]["dis"]["pro"], {"abs": 550, "canon": 334})
        self.assertEqual(hd_hml2["HML-2_21p13"]["dis"]["pro"], {"abs": 403, "canon": 334})
        self.assertEqual(hd_hml2["HML-2_15q25.2"]["dis"]["gag"], {"del": 122, "canon": 666})
        self.assertFalse(
            any(
                isinstance(v, dict) and any(d.get("miss", 0) > 0 for d in v.get("dis", {}).values())
                for v in hd_hml2.values()
            )
        )
        # Verify HML-2 1p31.1b SVG renders "Gag-Pro-Pol deleted" (not 92%) and 11q12.3 gag lists remainder
        svg_chk = subprocess.run(
            [
                "node", "-e",
                r"""
const fs = require('fs'), vm = require('vm');
const src = fs.readFileSync(process.argv[1], 'utf8');
const s = src.indexOf('function renderHml2SchematicSvg(');
const e = src.indexOf('\nfunction renderHml2NonProvSchematicSvg(', s);
const p = JSON.parse(process.argv[2]);
const run = (x) => {
  const ctx = { esc: v => String(v ?? ''), getHml2DisruptMap: r => p.dis[r.loc] || null, renderHml2MinimapStrip: () => '' };
  vm.runInNewContext(src.slice(s, e) + '\nout = renderHml2SchematicSvg(x, x.pt, []);', Object.assign(ctx, { x }));
  return ctx.out;
};
console.log(JSON.stringify({ k1p: run(p.k1p), k11: run(p.k11) }));
""",
                os.path.join(DOCS, "js", "app.js"),
                json.dumps({
                    "k1p": next(x for x in hml2 if x.get("loc") == "HML-2_1p31.1b"),
                    "k11": next(x for x in hml2 if x.get("loc") == "HML-2_11q12.3"),
                    "dis": {"HML-2_1p31.1b": hd_hml2["HML-2_1p31.1b"]["dis"], "HML-2_11q12.3": hd_hml2["HML-2_11q12.3"]["dis"]},
                }),
            ],
            capture_output=True, text=True, check=True,
        )
        sv2 = json.loads(svg_chk.stdout)
        self.assertIn("Gag-Pro-Pol deleted", sv2["k1p"])
        self.assertNotIn("Gag-Pro-Pol del (92%)", sv2["k1p"])
        self.assertIn("139 absent/del", sv2["k11"])
        self.assertIn("0% intact", sv2["k11"])

        # 10. Recheck Pass (2026-12-18): single HML-2 SVG, split-bar contrast, two-source labels,
        #     TSS flag exact parity (27,921), KCON crosswalk (104+1+12=117), keyboard rows, Back hash, index.html count
        self.assertEqual(subprocess.run(["node", "--check", os.path.join(DOCS, "js", "app.js")], capture_output=True).returncode, 0)
        self.assertEqual(subprocess.run(["node", "--check", os.path.join(DOCS, "js", "expr.js")], capture_output=True).returncode, 0)
        self.assertIn("Two sources differ here:", sv2["k1p"])
        self.assertIn("backbone/LTRs:", sv2["k1p"])
        self.assertIn("tabindex=\"0\" role=\"button\"", expr_js)
        self.assertIn("bindRowClickKey(", expr_js)
        self.assertIn("panRegisterExprSheet", app_js)
        self.assertIn("currentSheetUid = '';", app_js)
        with open(os.path.join(DOCS, "index.html"), encoding="utf-8") as fh:
            idx_html = fh.read()
        self.assertIn("136 unique outside GENCODE v50 lncRNA/pseudogene", idx_html)
        self.assertNotIn("1,963 deduped", idx_html)
        krec = self.manifest["audit_pass2_20261218"]["hml2_754_linkage"]
        self.assertEqual(krec["embedded_in_hml2_322"], 104)
        self.assertEqual(krec["embedded_kcon_ids_covered"], 105)
        self.assertEqual(krec["shared_alias_duplicate_count"], 1)
        self.assertEqual(krec["unlinked_count"], 12)
        self.assertEqual(krec["embedded_in_hml2_322"] + krec["shared_alias_duplicate_count"] + krec["unlinked_count"], 117)
        self.assertEqual(sum(1 for u in krec["unlinked"] if u["reason"] == "washu_candidate_proximity_association_le_10kb"), 7)
        self.assertEqual(sum(1 for u in krec["unlinked"] if u["reason"] == "washu_graph_sv_duplicate_of_existing_hml2_322_locus"), 0)
        expr_dir = os.path.join(DATA, "expr")
        tss_any = set()
        for fn in sorted(os.listdir(expr_dir)):
            if fn.startswith("exonized_tx_links_") and fn.endswith(".json.gz"):
                with gzip.open(os.path.join(expr_dir, fn), "rt", encoding="utf-8") as fh:
                    for r in json.load(fh):
                        if r[11]:
                            tss_any.add(int(r[0]))
        tss_flag = 0
        for fn in sorted(os.listdir(expr_dir)):
            if fn.startswith("features_") and fn.endswith(".json.gz"):
                with gzip.open(os.path.join(expr_dir, fn), "rt", encoding="utf-8") as fh:
                    for r in json.load(fh):
                        if int(r[15]) & 4:
                            tss_flag += 1
        self.assertEqual(len(tss_any), 27921)
        self.assertEqual(tss_flag, 27921)


if __name__ == "__main__":
    unittest.main()
