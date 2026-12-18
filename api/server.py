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
import struct
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

DB_PATH = os.path.join(os.path.dirname(__file__), "pandarkdb.sqlite")
DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "docs", "data"))
SHARDS_DIR = os.path.join(DATA_DIR, "shards")
EXPR_DIR = os.path.join(DATA_DIR, "expr")
_CHROM_RE = re.compile(r"^[A-Za-z0-9_]+$")
_VOCAB_CACHE = {}
_EXPR_CACHE = {}
_GROUP_BIN_CACHE = {}


def get_te_vocab():
    if "v" not in _VOCAB_CACHE:
        vp = os.path.join(SHARDS_DIR, "te_vocab.json")
        if os.path.isfile(vp):
            with open(vp, "r", encoding="utf-8") as fh:
                _VOCAB_CACHE["v"] = json.load(fh)
        else:
            _VOCAB_CACHE["v"] = None
    return _VOCAB_CACHE["v"]


def _decode_u16_tpm(u):
    if u <= 10000:
        return round(u * 0.01, 2)
    if u <= 55000:
        return round(100.0 + (u - 10000) * 0.1, 1)
    return float(4600 + (u - 55000))


def _load_expr_meta():
    if "meta" not in _EXPR_CACHE:
        gp = os.path.join(EXPR_DIR, "groups_111.json")
        vp = os.path.join(EXPR_DIR, "vocab.json")
        rp = os.path.join(EXPR_DIR, "expr_build_receipt.json")
        if not (os.path.isfile(gp) and os.path.isfile(vp)):
            return None
        with open(gp, "r", encoding="utf-8") as fh:
            groups = json.load(fh)
        with open(vp, "r", encoding="utf-8") as fh:
            vocab = json.load(fh)
        receipt = {}
        if os.path.isfile(rp):
            with open(rp, "r", encoding="utf-8") as fh:
                receipt = json.load(fh)
        _EXPR_CACHE["meta"] = (groups, vocab, receipt)
    return _EXPR_CACHE["meta"]


def _load_group_bin(gid):
    if gid not in _GROUP_BIN_CACHE:
        bp = os.path.join(EXPR_DIR, "g", f"{gid:03d}.bin.gz")
        if not os.path.isfile(bp):
            return None
        with gzip.open(bp, "rb") as fh:
            _GROUP_BIN_CACHE[gid] = fh.read()
    return _GROUP_BIN_CACHE[gid]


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
        try:
            limit = min(10000, max(1, int(qs.get("limit", ["50"])[0])))
            offset = max(0, int(qs.get("offset", ["0"])[0]))
        except ValueError:
            return self._send_json({"error": "limit and offset must be integers"}, 400)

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

        if u.path.startswith("/api/files/"):
            rel = u.path[len("/api/files/"):].lstrip("/")
            if not rel or ".." in rel.split("/"):
                return self._send_json({"error": "Invalid file path"}, 403)
            allowed_ext = (".json.gz", ".tsv.gz", ".bin.gz", ".json", ".tsv", ".bed", ".fasta")
            if not rel.endswith(allowed_ext):
                return self._send_json({"error": "Unsupported file extension"}, 403)
            real_root = os.path.realpath(DATA_DIR)
            target = os.path.realpath(os.path.join(real_root, rel))
            if not (target.startswith(real_root + os.sep) and os.path.isfile(target)):
                return self._send_json({"error": "File not found"}, 404)
            ctype = "application/gzip" if rel.endswith(".gz") else ("application/json" if rel.endswith(".json") else "text/plain")
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Disposition", f"attachment; filename={os.path.basename(target)}")
            self.send_header("Access-Control-Allow-Origin", "*")
            self.send_header("Content-Length", str(os.path.getsize(target)))
            self.end_headers()
            with open(target, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    self.wfile.write(chunk)
            return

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
            sql += " ORDER BY intact_pct DESC LIMIT ? OFFSET ?"
            params.extend([limit, offset])
            rows = query_db(sql, params)
            return self._send_json({"offset": offset, "limit": limit, "returned": len(rows), "results": rows})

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
            sql += " ORDER BY global_fst DESC NULLS LAST LIMIT ? OFFSET ?"
            params.extend([limit, offset])
            rows = query_db(sql, params)
            return self._send_json({"offset": offset, "limit": limit, "returned": len(rows), "results": rows})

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
            sql += " ORDER BY top_fst DESC NULLS LAST LIMIT ? OFFSET ?"
            params.extend([limit, offset])
            rows = query_db(sql, params)
            return self._send_json({"offset": offset, "limit": limit, "returned": len(rows), "results": rows})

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
            sql += " ORDER BY global_fst DESC LIMIT ? OFFSET ?"
            params.extend([limit, offset])
            rows = query_db(sql, params)
            return self._send_json({"offset": offset, "limit": limit, "returned": len(rows), "results": rows})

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
            sql += " ORDER BY best_pct DESC LIMIT ? OFFSET ?"
            params.extend([limit, offset])
            rows = query_db(sql, params)
            return self._send_json({"offset": offset, "limit": limit, "returned": len(rows), "results": rows})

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
            sql += " LIMIT ? OFFSET ?"
            params.extend([limit, offset])
            rows = query_db(sql, params)
            return self._send_json({"offset": offset, "limit": limit, "returned": len(rows), "results": rows})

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
            sql += " ORDER BY chrom, start LIMIT ? OFFSET ?"
            params.extend([limit, offset])
            rows = query_db(sql, params)
            return self._send_json({"offset": offset, "limit": limit, "returned": len(rows), "results": rows})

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
            sql += " ORDER BY n_present DESC, chrom, start LIMIT ? OFFSET ?"
            params.extend([limit, offset])
            rows = query_db(sql, params)
            return self._send_json({"offset": offset, "limit": limit, "returned": len(rows), "results": rows})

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
                is_alt = (chrom == "alt_fix_unplaced")
                for r in rows:
                    if is_alt:
                        # [id, contig, s, e, st_plus, clade, subfamily, structure, exonic_bp, div_x10, sw, n_exons]
                        rid, rchr, rs, re_, rst, rcb = r[0], r[1], r[2], r[3], r[4], "alt_or_unplaced"
                        rcl, rsub, rstr, rexbp, rdiv, rsw, rnex = r[5], r[6], r[7], r[8], r[9], r[10], r[11]
                    else:
                        # [id, s, e, st_plus, cytoband, clade, subfamily, structure, exonic_bp, div_x10, sw, n_exons]
                        rid, rchr, rs, re_, rst, rcb = r[0], chrom, r[1], r[2], r[3], r[4]
                        rcl, rsub, rstr, rexbp, rdiv, rsw, rnex = r[5], r[6], r[7], r[8], r[9], r[10], r[11]
                    if start_f is not None and re_ < start_f:
                        continue
                    if end_f is not None and rs > end_f:
                        continue
                    if clade_f and rcl != clade_f:
                        continue
                    if struct_f and rstr != struct_f:
                        continue
                    out.append({
                        "id": rid, "chrom": rchr, "start": rs, "end": re_,
                        "strand": "+" if rst else "-", "cytoband": rcb, "clade": rcl,
                        "subfamily": rsub, "structure": rstr, "exonic_bp": rexbp,
                        "div": round(rdiv / 10.0, 1), "sw": rsw, "n_exons": rnex,
                    })
                    if len(out) >= offset + limit:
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
                    if len(out) >= offset + limit:
                        break
            page = out[offset:offset + limit]
            return self._send_json({"chrom": chrom, "offset": offset, "limit": limit, "returned": len(page), "shard_total": len(rows), "results": page})

        if u.path == "/api/expr/groups":
            meta = _load_expr_meta()
            if not meta:
                return self._send_json({"error": "Expression bundle not installed"}, 404)
            groups, _vocab, _receipt = meta
            return self._send_json(groups)

        if u.path == "/api/expr/search":
            meta = _load_expr_meta()
            if not meta:
                return self._send_json({"error": "Expression bundle not installed"}, 404)
            gdoc, vocab, receipt = meta
            cls_f = (qs.get("cls", [""])[0] or "").strip()
            clade_f = (qs.get("clade", [""])[0] or "").strip()
            sub_f = (qs.get("sub", [""])[0] or "").strip().lower()
            tier_f = (qs.get("tier", [""])[0] or "").strip()
            chrom_f = (qs.get("chrom", [""])[0] or "").strip()
            top_ca_f = (qs.get("top_cancer", [""])[0] or "").strip().upper()
            exon_f = qs.get("exonized", [""])[0] == "1"
            cds_f = qs.get("cds", [""])[0] == "1"
            tss_f = qs.get("tss", [""])[0] == "1"
            junc_f = qs.get("cs_junc", [""])[0] == "1"
            cass_f = qs.get("cassette", [""])[0] == "1"
            min_tum = float(qs["min_tum_tpm"][0]) if qs.get("min_tum_tpm", [""])[0] else None
            max_som = float(qs["max_som_tpm"][0]) if qs.get("max_som_tpm", [""])[0] else None
            gid_s = (qs.get("group_id", [""])[0] or "").strip()
            gid_f = int(gid_s) if gid_s.isdigit() else None
            min_g = float(qs["min_group_tpm"][0]) if qs.get("min_group_tpm", [""])[0] else None
            max_g = float(qs["max_group_tpm"][0]) if qs.get("max_group_tpm", [""])[0] else None
            g_raw = None
            K = gdoc["n_features_indexed"]
            if gid_f is not None:
                if not (0 <= gid_f < len(gdoc["groups"])):
                    return self._send_json({"error": f"group_id out of range (0..{len(gdoc['groups'])-1})"}, 400)
                g_raw = _load_group_bin(gid_f)

            part_map = {"GENE": "genes", "LTR": "ltr", "LINE": "line", "SINE": "sine", "Retroposon": "sva_ple", "PLE": "sva_ple"}
            want_part = part_map.get(cls_f)
            fshards = [s["file"] for s in receipt.get("feature_shards", []) if not want_part or s["part"] == want_part]
            if not fshards:
                fshards = sorted(fn for fn in os.listdir(EXPR_DIR) if fn.startswith("features_") and fn.endswith(".json.gz"))
            v_chr = vocab["chrom"]
            v_cls = vocab["top_class"]
            v_fam = vocab["family"]
            v_cl = vocab["clade"]
            v_sub = vocab["subfamily"]
            v_st = vocab["structure"]
            v_tier = vocab["tier"]
            grp_list = gdoc["groups"]
            ql = q.lower()
            hits = []
            for sfn in fshards:
                with gzip.open(os.path.join(EXPR_DIR, sfn), "rt", encoding="utf-8") as fh:
                    rows = json.load(fh)
                for r in rows:
                    cn = v_cls[r[8]]
                    if cls_f and cn != cls_f:
                        continue
                    cln = v_cl[r[10]]
                    if clade_f and cln != clade_f:
                        continue
                    tn = v_tier[r[16]]
                    if tier_f and tn != tier_f:
                        continue
                    chn = v_chr[r[3]]
                    if chrom_f and chn != chrom_f:
                        continue
                    fl = r[15]
                    if exon_f and not (fl & 1):
                        continue
                    if cds_f and not (fl & 2):
                        continue
                    if tss_f and not (fl & 4):
                        continue
                    if junc_f and not (fl & 8):
                        continue
                    if cass_f and not (fl & 16):
                        continue
                    tg = r[17]
                    tproj = grp_list[tg]["project"] if tg >= 0 else ""
                    if top_ca_f and tproj != top_ca_f:
                        continue
                    tm = _decode_u16_tpm(r[18])
                    if min_tum is not None and tm < min_tum:
                        continue
                    sm = _decode_u16_tpm(r[20])
                    if max_som is not None and sm > max_som:
                        continue
                    subn = v_sub[r[11]]
                    if sub_f and sub_f not in subn.lower():
                        continue
                    if ql and ql not in r[2].lower() and ql not in subn.lower():
                        continue
                    g_tpm = None
                    g_pct1 = None
                    if g_raw is not None:
                        fid = r[0]
                        u16 = struct.unpack_from("<H", g_raw, fid * 2)[0]
                        g_tpm = _decode_u16_tpm(u16)
                        g_pct1 = round(g_raw[K * 2 + fid] * 0.5, 1)
                        if min_g is not None and g_tpm < min_g:
                            continue
                        if max_g is not None and g_tpm > max_g:
                            continue
                    rec = {
                        "f_id": r[0], "locus_id": r[2], "chrom": chn, "start": r[4], "end": r[5],
                        "strand": "+" if r[6] == 1 else ("-" if r[6] == 0 else "."),
                        "exonic_bp": r[7], "top_class": cn, "family": v_fam[r[9]],
                        "clade": cln, "subfamily": subn, "structure": v_st[r[12]],
                        "tier": tn, "flags": fl, "top_cancer": tproj,
                        "max_tum_med_tpm": tm, "top_tum_pct1": round(r[19] * 0.5, 1),
                        "max_som_med_tpm": sm, "max_norm_med_tpm": _decode_u16_tpm(r[21]),
                        "testis_med_tpm": _decode_u16_tpm(r[22]), "pit_med_tpm": _decode_u16_tpm(r[23]),
                        "medulla_med_tpm": _decode_u16_tpm(r[24]), "cortex_med_tpm": _decode_u16_tpm(r[25]),
                    }
                    if g_tpm is not None:
                        rec["group_med_tpm"] = g_tpm
                        rec["group_pct_gt1"] = g_pct1
                    hits.append((g_tpm if g_tpm is not None else tm, rec))
            hits.sort(key=lambda x: -x[0])
            page = hits[offset:offset + limit]
            return self._send_json({"matched": len(hits), "offset": offset, "limit": limit, "returned": len(page), "results": [x[1] for x in page]})

        if u.path == "/api/expr/locus":
            meta = _load_expr_meta()
            if not meta:
                return self._send_json({"error": "Expression bundle not installed"}, 404)
            gdoc, vocab, receipt = meta
            fid_s = (qs.get("f_id", [""])[0] or "").strip()
            lid_s = (qs.get("id", [""])[0] or "").strip()
            fid = int(fid_s) if fid_s.isdigit() else None
            feat_row = None
            if fid is None and lid_s:
                for sfn in sorted(fn for fn in os.listdir(EXPR_DIR) if fn.startswith("features_") and fn.endswith(".json.gz")):
                    with gzip.open(os.path.join(EXPR_DIR, sfn), "rt", encoding="utf-8") as fh:
                        for r in json.load(fh):
                            if r[2] == lid_s:
                                fid = r[0]
                                feat_row = r
                                break
                    if fid is not None:
                        break
            K = gdoc["n_features_indexed"]
            if fid is None or not (0 <= fid < K):
                return self._send_json({"error": "Provide valid f_id or id"}, 404)
            profile = []
            for g in gdoc["groups"]:
                gid = g["id"]
                raw = _load_group_bin(gid)
                if raw is None:
                    continue
                u16 = struct.unpack_from("<H", raw, fid * 2)[0]
                profile.append({
                    "id": gid, "code": g["code"], "category": g["category"],
                    "med_tpm": _decode_u16_tpm(u16), "pct_gt1": round(raw[K * 2 + fid] * 0.5, 1),
                    "qc_flag": g.get("qc_flag", ""),
                })
            return self._send_json({"f_id": fid, "locus_id": feat_row[2] if feat_row else lid_s, "metric": gdoc["metric"], "profile": profile})

        if u.path == "/api/expr/junctions":
            kind = (qs.get("type", ["retro"])[0] or "retro").strip()
            fn_map = {
                "retro": "cancer_junctions_retro.json.gz",
                "nonte": "cancer_junctions_nonte_ge5.json.gz",
                "cassette": "cancer_cassette_exons_retro.json.gz",
            }
            if kind not in fn_map:
                return self._send_json({"error": "type must be retro, nonte, or cassette"}, 400)
            jp = os.path.join(EXPR_DIR, fn_map[kind])
            if not os.path.isfile(jp):
                return self._send_json({"error": "Junction bundle not found"}, 404)
            key = f"junc_{kind}"
            if key not in _EXPR_CACHE:
                with gzip.open(jp, "rt", encoding="utf-8") as fh:
                    _EXPR_CACHE[key] = json.load(fh)
            doc = _EXPR_CACHE[key]
            cols = doc["cols"]
            ci = {c: i for i, c in enumerate(cols)}
            cls_f = (qs.get("cls", [""])[0] or "").strip()
            clade_f = (qs.get("clade", [""])[0] or "").strip()
            tier_f = (qs.get("tier", [""])[0] or "").strip()
            chrom_f = (qs.get("chrom", [""])[0] or "").strip()
            top_ca_f = (qs.get("top_cancer", [""])[0] or "").strip().upper()
            gene_f = (qs.get("gene", [""])[0] or "").strip().lower()
            gc49_f = (qs.get("gc49_ann", [""])[0] or "").strip()
            min_n3 = int(qs["min_tum_n3"][0]) if qs.get("min_tum_n3", [""])[0] else None
            ql = q.lower()
            out = []
            matched = 0
            for r in doc["rows"]:
                if chrom_f and r[ci["chrom"]] != chrom_f:
                    continue
                if cls_f and "te_class" in ci and r[ci["te_class"]] != cls_f:
                    continue
                if clade_f and "herv_clade" in ci and r[ci["herv_clade"]] != clade_f:
                    continue
                if tier_f:
                    tcol = "tier" if "tier" in ci else "in_tier"
                    if r[ci[tcol]] != tier_f:
                        continue
                if top_ca_f:
                    ccol = "top_cancer" if "top_cancer" in ci else "in_cancer"
                    if r[ci[ccol]] != top_ca_f:
                        continue
                if min_n3 is not None:
                    ncol = "tum_n3" if "tum_n3" in ci else "in_tum_n3"
                    if r[ci[ncol]] < min_n3:
                        continue
                if gc49_f in ("0", "1") and "gc49_ann" in ci and str(r[ci["gc49_ann"]]) != gc49_f:
                    continue
                if gene_f:
                    g1 = str(r[ci["left_gene" if "left_gene" in ci else "in_gene"]]).lower()
                    g2 = str(r[ci["right_gene" if "right_gene" in ci else "out_gene"]]).lower()
                    if gene_f not in g1 and gene_f not in g2:
                        continue
                if ql and ql not in " ".join(str(x) for x in r).lower():
                    continue
                if matched >= offset and len(out) < limit:
                    out.append(dict(zip(cols, r)))
                matched += 1
            return self._send_json({
                "type": kind, "total": len(doc["rows"]), "matched": matched, "offset": offset, "limit": limit, "returned": len(out),
                "gencode_release": "v50",
                "schema_note": "gc49_ann, gc49_tx_names, gc49_tx_ids, in_gc49, and out_gc49 are legacy compatibility field names populated from GENCODE v50 (merged_v50).",
                "results": out,
            })

        if u.path == "/api/expr/exonized":
            meta = _load_expr_meta()
            if not meta:
                return self._send_json({"error": "Expression bundle not installed"}, 404)
            _gdoc, vocab, receipt = meta
            if "exon_te_meta" not in _EXPR_CACHE:
                mp = os.path.join(EXPR_DIR, "exonized_te_meta.json.gz")
                if os.path.isfile(mp):
                    with gzip.open(mp, "rt", encoding="utf-8") as mfh:
                        mobj = json.load(mfh)
                    mrows = mobj.get("rows", []) if isinstance(mobj, dict) else mobj
                    _EXPR_CACHE["exon_te_meta"] = {int(mr[0]): mr for mr in mrows}
                else:
                    _EXPR_CACHE["exon_te_meta"] = {}
            te_meta = _EXPR_CACHE["exon_te_meta"]
            v_gt = vocab["gene_type"]
            v_er = vocab["exon_role"]
            v_cr = vocab["coding_role"]
            v_tc = vocab.get("top_class", [])
            v_cl = vocab.get("clade", [])
            v_sf = vocab.get("subfamily", [])
            gene_f = (qs.get("gene", [""])[0] or "").strip().lower()
            tx_f = (qs.get("tx", [""])[0] or "").strip().lower()
            te_f = (qs.get("te", [""])[0] or "").strip().lower()
            te_fid_s = (qs.get("te_f_id", [""])[0] or "").strip()
            te_fid_f = int(te_fid_s) if te_fid_s.isdigit() else None
            crole_f = (qs.get("coding_role", [""])[0] or "").strip()
            tss_f = qs.get("is_tss", [""])[0] == "1"
            ql = q.lower()
            # Pre-filter matching TE f_ids when te= or q= is provided
            out = []
            eshards = [s["file"] for s in receipt.get("exon_link_shards", [])]
            if not eshards:
                eshards = sorted(fn for fn in os.listdir(EXPR_DIR) if fn.startswith("exonized_tx_links_") and fn.endswith(".json.gz"))
            for efn in eshards:
                with gzip.open(os.path.join(EXPR_DIR, efn), "rt", encoding="utf-8") as fh:
                    rows = json.load(fh)
                for r in rows:
                    if te_fid_f is not None and r[0] != te_fid_f:
                        continue
                    if tss_f and not r[11]:
                        continue
                    crn = v_cr[r[8]]
                    if crole_f and crn != crole_f:
                        continue
                    if gene_f and gene_f not in r[2].lower() and gene_f not in r[3].lower():
                        continue
                    if tx_f and tx_f not in r[12].lower() and tx_f not in r[13].lower():
                        continue
                    tm = te_meta.get(r[0])
                    if te_f:
                        if not tm:
                            continue
                        if (te_f not in str(tm[1]).lower()
                                and te_f not in str(v_sf[tm[4]] if tm[4] < len(v_sf) else "").lower()
                                and te_f not in str(v_cl[tm[3]] if tm[3] < len(v_cl) else "").lower()
                                and te_f not in str(v_tc[tm[2]] if tm[2] < len(v_tc) else "").lower()):
                            continue
                    if ql:
                        hit_g = (ql in r[2].lower() or ql in r[3].lower() or ql in r[12].lower() or ql in r[13].lower() or str(r[0]) == ql)
                        if not hit_g:
                            if not tm or (
                                ql not in str(tm[1]).lower()
                                and ql not in str(v_sf[tm[4]] if tm[4] < len(v_sf) else "").lower()
                                and ql not in str(v_cl[tm[3]] if tm[3] < len(v_cl) else "").lower()
                                and ql not in str(v_tc[tm[2]] if tm[2] < len(v_tc) else "").lower()
                            ):
                                continue
                    out.append({
                        "te_f_id": r[0],
                        "te_id": tm[1] if tm else "",
                        "te_class": v_tc[tm[2]] if (tm and tm[2] < len(v_tc)) else "",
                        "te_clade": v_cl[tm[3]] if (tm and tm[3] < len(v_cl)) else "",
                        "te_subfamily": v_sf[tm[4]] if (tm and tm[4] < len(v_sf)) else "",
                        "gene_f_id": r[1], "gene_name": r[2], "gene_id": r[3],
                        "gene_type": v_gt[r[4]], "exon_start": r[5], "exon_end": r[6],
                        "exon_role": v_er[r[7]], "coding_role": crn,
                        "same_strand": bool(r[9]), "frac_exon": round(r[10] / 1000.0, 3),
                        "is_tss": bool(r[11]), "is_row_tx_tss": bool(r[11]),
                        "tx_names": r[12], "tx_ids": r[13], "tss_tx_ids": r[14],
                        "other_gene_tss_tx_ids": r[15] if len(r) > 15 else "",
                    })
                    if len(out) >= offset + limit:
                        break
                if len(out) >= offset + limit:
                    break
            page = out[offset:offset + limit]
            return self._send_json({"offset": offset, "limit": limit, "returned": len(page), "results": page})

        if u.path == "/api/tandem_herv":
            tp = os.path.join(DATA_DIR, "tandem_754hap_locus_summary.json.gz")
            if not os.path.isfile(tp):
                return self._send_json({"error": "Tandem HERV bundle not installed"}, 404)
            if "tandem" not in _EXPR_CACHE:
                with gzip.open(tp, "rt", encoding="utf-8") as fh:
                    _EXPR_CACHE["tandem"] = json.load(fh)
            doc = _EXPR_CACHE["tandem"]
            loci = doc.get("loci", doc) if isinstance(doc, dict) else doc
            cls_f = (qs.get("cls", [""])[0] or "").strip()
            clade_f = (qs.get("clade", [""])[0] or "").strip()
            chrom_f = (qs.get("chrom", [""])[0] or "").strip()
            poly_f = qs.get("poly_only", [""])[0] == "1"
            uvar_f = qs.get("unit_var_only", [""])[0] == "1"
            ql = q.lower()
            out = []
            for x in loci:
                if cls_f and x.get("classification") != cls_f:
                    continue
                if clade_f and x.get("clade") != clade_f:
                    continue
                if chrom_f and x.get("chrom") != chrom_f:
                    continue
                if poly_f and not str(x.get("classification") or "").endswith("_POLYMORPHIC"):
                    continue
                if uvar_f and x.get("min_n_units") == x.get("max_n_units"):
                    continue
                if ql and ql not in json.dumps(x).lower():
                    continue
                out.append(x)
            page = out[offset:offset + limit]
            return self._send_json({
                "total": len(loci), "matched": len(out), "offset": offset, "limit": limit, "returned": len(page),
                "poly_only_scope": "classification ending in _POLYMORPHIC (matches UI tandem_poly facet; excludes COMPLEX_OR_OTHER_SV 0-1 contraction TH_124_MER4_HERV4_chr3_50304k; use unit_var_only=1 for min_n_units != max_n_units)",
                "results": page,
            })

        if u.path == "/api/kidney_medulla":
            kp = os.path.join(DATA_DIR, "public_kidney_medulla_herv_tpm.json.gz")
            if not os.path.isfile(kp):
                return self._send_json({"error": "Public kidney medulla bundle not installed"}, 404)
            if "kidney" not in _EXPR_CACHE:
                with gzip.open(kp, "rt", encoding="utf-8") as fh:
                    _EXPR_CACHE["kidney"] = json.load(fh)
            doc = _EXPR_CACHE["kidney"]
            if qs.get("nonref", [""])[0] == "1":
                nrs = doc.get("nonref_hervs", [])
                ql = q.lower()
                if ql:
                    nrs = [x for x in nrs if ql in str(x.get("id", "")).lower() or ql in str(x.get("alias", "")).lower() or ql in str(x.get("clade", "")).lower() or ql in str(x.get("coord", "")).lower()]
                page = nrs[offset:offset + limit]
                return self._send_json({"metric": doc.get("metric"), "samples": doc.get("samples", []), "total": len(nrs), "offset": offset, "limit": limit, "returned": len(page), "results": page})
            cols = doc.get("herv_cols", [])
            ci = {c: i for i, c in enumerate(cols)}
            mc = ci.get("med_tot", ci.get("med_eff"))
            cc = ci.get("cor_tot", ci.get("cor_eff"))
            lc = ci.get("l2fc_tot", ci.get("l2fc_eff"))
            clade_f = (qs.get("clade", [""])[0] or "").strip()
            ov_f = (qs.get("overlap_class", [""])[0] or "").strip()
            id_f = (qs.get("ident", [""])[0] or "").strip()
            min_tpm = float(qs["min_tpm"][0]) if qs.get("min_tpm", [""])[0] else None
            min_l2 = float(qs["min_l2fc"][0]) if qs.get("min_l2fc", [""])[0] else None
            max_l2 = float(qs["max_l2fc"][0]) if qs.get("max_l2fc", [""])[0] else None
            ql = q.lower()
            out = []
            for r in doc.get("herv_rows", []):
                if clade_f and r[ci["clade"]] != clade_f:
                    continue
                if ov_f and "overlap_class" in ci and r[ci["overlap_class"]] != ov_f:
                    continue
                if id_f:
                    ic = ci.get("ident_tot", ci.get("identifiability"))
                    if ic is not None and r[ic] != id_f:
                        continue
                if min_tpm is not None and max(r[mc], r[cc]) < min_tpm:
                    continue
                if min_l2 is not None and r[lc] < min_l2:
                    continue
                if max_l2 is not None and r[lc] > max_l2:
                    continue
                if ql and ql not in r[ci["id"]].lower() and ql not in r[ci["alias"]].lower() and ("overlap_genes" not in ci or ql not in str(r[ci["overlap_genes"]]).lower()):
                    continue
                out.append(dict(zip(cols, r)))
            page = out[offset:offset + limit]
            return self._send_json({"metric": doc.get("metric"), "summary": doc.get("summary", {}), "matched": len(out), "offset": offset, "limit": limit, "returned": len(page), "results": page})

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

        return self._send_json({"error": "Not found", "endpoints": ["/api/health", "/api/manifest", "/api/files/<relpath>", "/api/ncorfs", "/api/te_loci", "/api/te_orfs", "/api/hml2_all", "/api/nonref_herv", "/api/shards/herv", "/api/shards/te", "/api/expr/groups", "/api/expr/search", "/api/expr/locus", "/api/expr/junctions", "/api/expr/exonized", "/api/tandem_herv", "/api/kidney_medulla", "/api/traits", "/api/noncoding", "/api/epigenome", "/api/fasta"]}, 404)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8010)
    args = ap.parse_args()
    srv = ThreadingHTTPServer((args.host, args.port), PanDarkHandler)
    print(f"PanDarkDB API listening on http://{args.host}:{args.port}")
    srv.serve_forever()
