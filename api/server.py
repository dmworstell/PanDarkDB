#!/usr/bin/env python3
"""
PanDarkDB REST API Server (optional dynamic backend for programmatic NAR API access & custom domain hosting).
Uses Python standard library + sqlite3 (or FastAPI/uvicorn if installed) against api/pandarkdb.sqlite.
Run locally: python3 api/server.py --port 8010
"""
import argparse
import gzip
import json
import os
import re
import sqlite3
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

DB_PATH = os.path.join(os.path.dirname(__file__), "pandarkdb.sqlite")
DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "docs", "data"))
SHARDS_DIR = os.path.join(DATA_DIR, "shards")
_CHROM_RE = re.compile(r"^[A-Za-z0-9_]+$")
_VOCAB_CACHE = {}


def get_te_vocab():
    if "v" not in _VOCAB_CACHE:
        vp = os.path.join(SHARDS_DIR, "te_vocab.json")
        if os.path.isfile(vp):
            with open(vp, "r", encoding="utf-8") as fh:
                _VOCAB_CACHE["v"] = json.load(fh)
        else:
            _VOCAB_CACHE["v"] = None
    return _VOCAB_CACHE["v"]


def query_db(sql, params=()):
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    rows = [dict(r) for r in conn.execute(sql, params).fetchall()]
    conn.close()
    return rows


class PanDarkHandler(BaseHTTPRequestHandler):
    def _send_json(self, obj, code=200):
        body = json.dumps(obj).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        u = urlparse(self.path)
        qs = parse_qs(u.query)
        q = (qs.get("q", [""])[0] or "").strip()
        limit = min(500, max(1, int(qs.get("limit", ["50"])[0])))

        if u.path in ("/", "/api/health"):
            mpath = os.path.join(DATA_DIR, "manifest.json")
            if os.path.exists(mpath):
                with open(mpath, "r", encoding="utf-8") as fh:
                    manifest = json.load(fh)
            else:
                manifest = {}
            conn = sqlite3.connect(DB_PATH)
            live_counts = {
                tbl: conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
                for tbl in ("ncorfs", "te_loci", "te_orfs", "poly_traits", "noncoding_genes", "epigenome", "hml2_all_grch38", "nonref_herv")
            }
            conn.close()
            mc = manifest.get("counts", {})
            expected = {
                "ncorfs": mc.get("ncorf_records"),
                "te_loci": mc.get("te_loci"),
                "te_orfs": mc.get("pfam_te_orfs_optional"),
                "poly_traits": mc.get("poly_traits"),
                "noncoding_genes": mc.get("noncoding_transcripts"),
                "epigenome": mc.get("epigenome_leads"),
                "hml2_all_grch38": mc.get("rm424_all_hml2_primary"),
                "nonref_herv": mc.get("nonref_herv_clusters"),
            }
            mismatches = [
                f"{k}: sqlite={live_counts[k]} != manifest={expected[k]}"
                for k in live_counts
                if expected[k] is not None and live_counts[k] != expected[k]
            ]
            ok = len(mismatches) == 0 and bool(manifest)
            return self._send_json({
                "status": "ok" if ok else "mismatch",
                "service": "PanDarkDB API",
                "build_date": manifest.get("build_date"),
                "release_id": manifest.get("release_id"),
                "release_short_id": manifest.get("release_short_id"),
                "sqlite_counts": live_counts,
                "manifest_expected_counts": expected,
                "browser_catalog_records": mc.get("browser_catalog_records"),
                "mismatches": mismatches,
            })

        if u.path == "/api/manifest":
            with open(os.path.join(DATA_DIR, "manifest.json"), "r", encoding="utf-8") as fh:
                return self._send_json(json.load(fh))

        if u.path == "/api/ncorfs":
            track = qs.get("track", [""])[0]
            orf_class = qs.get("orf_class", [""])[0]
            min_intact = float(qs.get("min_intact", ["0"])[0])
            sql = "SELECT * FROM ncorfs WHERE COALESCE(intact_pct, 0) >= ?"
            params = [min_intact]
            if track:
                sql += " AND track LIKE ?"
                params.append(f"%{track}%")
            if orf_class:
                sql += " AND orf_class = ?"
                params.append(orf_class)
            if q:
                sql += " AND (sym LIKE ? OR id LIKE ? OR ensg LIKE ? OR edits LIKE ?)"
                params.extend([f"%{q}%"] * 4)
            sql += " ORDER BY intact_pct DESC LIMIT ?"
            params.append(limit)
            return self._send_json({"results": query_db(sql, params)})

        if u.path == "/api/te_orfs":
            fam = qs.get("family", [""])[0]
            tier = qs.get("tier", [""])[0]
            poly = qs.get("poly", [""])[0]
            uid = (qs.get("uid", [""])[0] or "").strip()
            sql = "SELECT * FROM te_orfs WHERE 1=1"
            params = []
            if uid:
                sql += " AND record_uid = ?"
                params.append(uid)
            if fam:
                sql += " AND family = ?"
                params.append(fam)
            if tier:
                sql += " AND tier = ?"
                params.append(tier)
            if poly == "1":
                sql += " AND is_poly = 1"
            if q:
                sql += " AND (locus_id LIKE ? OR subfamily LIKE ? OR feature LIKE ? OR domain LIKE ?)"
                params.extend([f"%{q}%"] * 4)
            sql += " ORDER BY global_fst DESC NULLS LAST LIMIT ?"
            params.append(limit)
            return self._send_json({"results": query_db(sql, params)})

        if u.path == "/api/te_loci":
            fam = qs.get("family", [""])[0]
            chrom = qs.get("chrom", [""])[0]
            sql = "SELECT * FROM te_loci WHERE 1=1"
            params = []
            if fam:
                sql += " AND family = ?"
                params.append(fam)
            if chrom:
                sql += " AND chrom = ?"
                params.append(chrom)
            if q:
                sql += " AND (locus_id LIKE ? OR subfamily LIKE ? OR gene_symbol LIKE ?)"
                params.extend([f"%{q}%"] * 3)
            sql += " ORDER BY top_fst DESC NULLS LAST LIMIT ?"
            params.append(limit)
            return self._send_json({"results": query_db(sql, params)})

        if u.path == "/api/traits":
            min_fst = float(qs.get("min_fst", ["0"])[0])
            tier = qs.get("tag_tier", [""])[0]
            sql = "SELECT * FROM poly_traits WHERE COALESCE(global_fst, 0) >= ?"
            params = [min_fst]
            if tier:
                sql += " AND tag_tier = ?"
                params.append(tier)
            if q:
                sql += " AND (trait_id LIKE ? OR subfamily LIKE ? OR top_gwas LIKE ? OR top_qtl LIKE ?)"
                params.extend([f"%{q}%"] * 4)
            sql += " ORDER BY global_fst DESC LIMIT ?"
            params.append(limit)
            return self._send_json({"results": query_db(sql, params)})

        if u.path == "/api/noncoding":
            bt = qs.get("biotype", [""])[0]
            sql = "SELECT * FROM noncoding_genes WHERE 1=1"
            params = []
            if bt:
                sql += " AND biotype = ?"
                params.append(bt)
            if q:
                sql += " AND (sym LIKE ? OR ensg LIKE ? OR top_cancers LIKE ?)"
                params.extend([f"%{q}%"] * 3)
            sql += " ORDER BY best_pct DESC LIMIT ?"
            params.append(limit)
            return self._send_json({"results": query_db(sql, params)})

        if u.path == "/api/epigenome":
            mod = qs.get("modality", [""])[0]
            sql = "SELECT * FROM epigenome WHERE 1=1"
            params = []
            if mod:
                sql += " AND modality = ?"
                params.append(mod)
            if q:
                sql += " AND (trait_id LIKE ? OR subfamily LIKE ? OR notes LIKE ?)"
                params.extend([f"%{q}%"] * 3)
            sql += " LIMIT ?"
            params.append(limit)
            return self._send_json({"results": query_db(sql, params)})

        if u.path == "/api/hml2_all":
            chrom = qs.get("chrom", [""])[0]
            stype = qs.get("stype", [""])[0]
            pcls = qs.get("pcls", [""])[0]
            sub = qs.get("sub", [""])[0]
            sql = "SELECT * FROM hml2_all_grch38 WHERE 1=1"
            params = []
            if chrom:
                sql += " AND chrom = ?"
                params.append(chrom)
            if stype:
                sql += " AND structure_type = ?"
                params.append(stype)
            if pcls:
                sql += " AND polym_class = ?"
                params.append(pcls)
            if sub:
                sql += " AND subfamily = ?"
                params.append(sub)
            if q:
                sql += " AND (locus_id LIKE ? OR cytoband LIKE ? OR subfamily LIKE ?)"
                params.extend([f"%{q}%"] * 3)
            sql += " ORDER BY chrom, start LIMIT ?"
            params.append(limit)
            return self._send_json({"results": query_db(sql, params)})

        if u.path == "/api/nonref_herv":
            chrom = qs.get("chrom", [""])[0]
            cls_ = qs.get("cls", [""])[0]
            hml2_only = qs.get("hml2", [""])[0]
            sql = "SELECT * FROM nonref_herv WHERE 1=1"
            params = []
            if chrom:
                sql += " AND chrom = ?"
                params.append(chrom)
            if cls_:
                sql += " AND element_class = ?"
                params.append(cls_)
            if hml2_only == "1":
                sql += " AND is_hml2 = 1"
            if q:
                sql += " AND (cluster_id LIKE ? OR subfamily LIKE ? OR members LIKE ?)"
                params.extend([f"%{q}%"] * 3)
            sql += " ORDER BY n_present DESC, chrom, start LIMIT ?"
            params.append(limit)
            return self._send_json({"results": query_db(sql, params)})

        if u.path in ("/api/shards/herv", "/api/shards/te"):
            chrom = (qs.get("chrom", [""])[0] or "").strip()
            if not chrom or not _CHROM_RE.match(chrom):
                return self._send_json({"error": "Provide a valid chrom parameter (e.g. chrom=chr22)"}, 400)
            is_herv = u.path.endswith("/herv")
            shard_path = os.path.join(SHARDS_DIR, "herv" if is_herv else "te_json", f"{chrom}.{'herv' if is_herv else 'te'}.json.gz")
            if not os.path.isfile(shard_path):
                return self._send_json({"error": f"Shard not found for {chrom}"}, 404)
            start_f = int(qs["start"][0]) if qs.get("start", [""])[0] else None
            end_f = int(qs["end"][0]) if qs.get("end", [""])[0] else None
            with gzip.open(shard_path, "rt", encoding="utf-8") as fh:
                rows = json.load(fh)
            out = []
            if is_herv:
                clade_f = qs.get("clade", [""])[0]
                struct_f = qs.get("structure", [""])[0]
                for r in rows:
                    # [id, s, e, st_plus, cytoband, clade, subfamily, structure, exonic_bp, div_x10, sw, n_exons]
                    if start_f is not None and r[2] < start_f:
                        continue
                    if end_f is not None and r[1] > end_f:
                        continue
                    if clade_f and r[5] != clade_f:
                        continue
                    if struct_f and r[7] != struct_f:
                        continue
                    out.append({
                        "id": r[0], "chrom": chrom, "start": r[1], "end": r[2],
                        "strand": "+" if r[3] else "-", "cytoband": r[4], "clade": r[5],
                        "subfamily": r[6], "structure": r[7], "exonic_bp": r[8],
                        "div": round(r[9] / 10.0, 1), "sw": r[10], "n_exons": r[11],
                    })
                    if len(out) >= limit:
                        break
            else:
                vocab = get_te_vocab() or {}
                classes = vocab.get("classes", [])
                repeats = vocab.get("repeats", [])
                cls_f = qs.get("cls", [""])[0]
                rep_f = qs.get("rep", [""])[0]
                for r in rows:
                    # [s, e, st_plus, cls_i, rep_i, div_x10, sw, rm_id]
                    if start_f is not None and r[1] < start_f:
                        continue
                    if end_f is not None and r[0] > end_f:
                        continue
                    c_name = classes[r[3]] if r[3] < len(classes) else ""
                    r_name = repeats[r[4]] if r[4] < len(repeats) else ""
                    if cls_f and cls_f not in c_name:
                        continue
                    if rep_f and rep_f != r_name:
                        continue
                    out.append({
                        "chrom": chrom, "start": r[0], "end": r[1],
                        "strand": "+" if r[2] else "-", "class_family": c_name,
                        "repeat": r_name, "div": round(r[5] / 10.0, 1), "sw": r[6], "rm_id": r[7],
                    })
                    if len(out) >= limit:
                        break
            return self._send_json({"chrom": chrom, "returned": len(out), "shard_total": len(rows), "results": out})

        if u.path == "/api/fasta":
            fasta_path = os.path.join(DATA_DIR, "pandark_hprc_proteomics.fasta")
            with open(fasta_path, "rb") as fh:
                body = fh.read()
            self.send_response(200)
            self.send_header("Content-Type", "text/plain")
            self.send_header("Content-Disposition", "attachment; filename=PanDarkDB_HPRC_Proteomics.fasta")
            self.send_header("Access-Control-Allow-Origin", "*")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return

        return self._send_json({"error": "Not found", "endpoints": ["/api/health", "/api/manifest", "/api/ncorfs", "/api/te_loci", "/api/te_orfs", "/api/hml2_all", "/api/nonref_herv", "/api/shards/herv", "/api/shards/te", "/api/traits", "/api/noncoding", "/api/epigenome", "/api/fasta"]}, 404)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8010)
    args = ap.parse_args()
    srv = ThreadingHTTPServer((args.host, args.port), PanDarkHandler)
    print(f"PanDarkDB API listening on http://{args.host}:{args.port}")
    srv.serve_forever()
