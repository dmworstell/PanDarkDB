#!/usr/bin/env python3
"""
PanDarkDB REST API Server (optional dynamic backend for programmatic NAR API access & custom domain hosting).
Uses Python standard library + sqlite3 (or FastAPI/uvicorn if installed) against api/pandarkdb.sqlite.
Run locally: python3 api/server.py --port 8010
"""
import argparse
import json
import os
import sqlite3
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

DB_PATH = os.path.join(os.path.dirname(__file__), "pandarkdb.sqlite")
DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "docs", "data"))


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
                for tbl in ("ncorfs", "te_loci", "te_orfs", "poly_traits", "noncoding_genes", "epigenome")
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

        return self._send_json({"error": "Not found", "endpoints": ["/api/health", "/api/manifest", "/api/ncorfs", "/api/te_loci", "/api/te_orfs", "/api/traits", "/api/noncoding", "/api/epigenome", "/api/fasta"]}, 404)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8010)
    args = ap.parse_args()
    srv = ThreadingHTTPServer((args.host, args.port), PanDarkHandler)
    print(f"PanDarkDB API listening on http://{args.host}:{args.port}")
    srv.serve_forever()
