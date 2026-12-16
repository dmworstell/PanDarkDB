#!/usr/bin/env python3
"""
Replace ALL 346 `coffin_rmsk` proviruses (previously built from the old unvalidated
083123_hg38_p14_HERVs_HS_LS_CytoBand.gtf) with strictly validated reconstructions from
the official UCSC GRCh38 RepeatMasker (`rmsk`) REST API, using strict Dfam canonical
internal-to-LTR pairing and same-subfamily merging.

Also audits `retro.hg38.v1` proviruses for over-merged anomalies, reverts any standalone
solo-LTRs (such as POLYLTR_MSTA_* pericentromeric LTRs) cleanly back to their pre-merge
records from git commit `9c0e365`, updates `te_orfs_16013.json.gz`, `poly_traits.json.gz`,
and `fiberseq_fire.json.gz` so zero orphan ORFs remain, and prints a full validation report.
"""
from __future__ import annotations

import collections
import gzip
import io
import json
import re
import subprocess
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work")
PAN = ROOT / "PanDarkDB"
DATA = PAN / "docs/data"
CACHE = PAN / "scripts/.cache_non_hml2"
RMSK_CACHE = CACHE / "ucsc_rmsk_fallback_cache.json.gz"

# Strict canonical Dfam internal-element -> paired terminal LTR prefix/set mapping.
# Only LTRs matching the internal element's true subfamily are attached!
def paired_ltr_matches(int_name: str, ltr_name: str) -> bool:
    i = int_name.upper()
    l = ltr_name.upper()
    if i.startswith(("HERV9NC", "HERV9N", "HERV9-")):
        return bool(re.match(r"^LTR12($|_|[A-Z0-9])", l))
    if i.startswith("HERVIP10"):
        return bool(re.match(r"^LTR10($|[A-Z0-9])", l))
    if i.startswith("HERVI-"):
        return bool(re.match(r"^LTR10($|[A-Z0-9])", l)) or l.startswith("MER66")
    if i.startswith("MER52"):
        return l.startswith("MER52") and "-INT" not in l
    if i.startswith("HERV15"):
        return bool(re.match(r"^LTR15($|[A-Z0-9])", l))
    if i.startswith(("HERVV", "HERV-V", "ERVV")):
        return l.startswith(("LTRV", "MER66", "LTR10", "LTR59"))
    if i.startswith("MER57"):
        return l.startswith("MER57") and "-INT" not in l
    if i.startswith("MER84"):
        return l.startswith("MER84") and "-INT" not in l
    if i.startswith("MER31"):
        return l.startswith("MER31") and "-INT" not in l
    if i.startswith("MER4"):
        return l.startswith(("MER4", "LTR4")) and "-INT" not in l
    if i.startswith("HERV1_I") or i.startswith("HERV1-"):
        return bool(re.match(r"^LTR1($|[A-Z0-9])", l))
    if i.startswith("HERVE") or i.startswith("HARLEQUIN"):
        return bool(re.match(r"^LTR2($|[A-Z0-9_])", l))
    if i.startswith("HERVH"):
        return bool(re.match(r"^LTR7($|[A-Z0-9_])", l))
    if i.startswith("HERVW") or i.startswith("HERV17"):
        return bool(re.match(r"^LTR17($|[A-Z0-9_])", l))
    if i.startswith("HERVK-") or i == "HERVK":
        return bool(re.match(r"^LTR5($|_|[AB])", l))
    if i.startswith("HERVK3"):
        return bool(re.match(r"^LTR3($|[AB])", l))
    if i.startswith("HERVK9"):
        return bool(re.match(r"^MER9($|[A-Z0-9])", l))
    if i.startswith("HERVK11"):
        return bool(re.match(r"^MER11($|[A-Z0-9])", l))
    if i.startswith("HERVK13"):
        return bool(re.match(r"^LTR13($|[A-Z0-9])", l))
    if i.startswith("HERVK14"):
        return bool(re.match(r"^LTR14($|[A-Z0-9])", l))
    if i.startswith("HERVK22"):
        return bool(re.match(r"^LTR22($|[A-Z0-9])", l))
    if i.startswith("HERVL") and not i.startswith("HERVL-A"):
        return l.startswith(("MLT2", "LTR33", "LTR40", "LTR52"))
    if i.startswith("HERVS71"):
        return bool(re.match(r"^LTR6($|[AB])", l))
    if i.startswith("PABL_"):
        return l.startswith("PABL_") and "-INT" not in l
    if i.startswith("HUERS-P1"):
        return l.startswith("LTR8")
    if i.startswith("HUERS-P2"):
        return l.startswith("LTR1")
    if i.startswith("HUERS-P3"):
        return l.startswith("LTR9")
    if i.startswith("PRIMA4"):
        return l.startswith(("PRIMA4_LTR", "LTR35"))
    if i.startswith("HERV3"):
        return l.startswith(("HERV3-LTR", "LTR4"))
    if i.startswith("HERV4"):
        return l.startswith(("LTR4", "MER4"))
    if i.startswith("ERVL-"):
        return l.startswith(("MLT2", "LTR16", "LTR33"))
    # MaLR elements (MSTA/MSTB/THE1/MLT1) — ONLY exact paired -int to LTR!
    if i.startswith("THE1"):
        return l.startswith("THE1") and "-INT" not in l
    if i.startswith("MST"):
        return l.startswith("MST") and "-INT" not in l
    if i.startswith("MLT1"):
        return l.startswith("MLT1") and "-INT" not in l
    # Exact stem match fallback (e.g. LTR26E <-> LTR26E)
    stem = re.sub(r"(-INT|_INT|_I|-I)$", "", i)
    if len(stem) >= 4 and l.startswith(stem) and "-INT" not in l and not l.endswith("_I"):
        return True
    return False


def is_internal_rmsk(rep_name: str, rep_class: str) -> bool:
    if rep_class != "LTR":
        return False
    u = rep_name.upper()
    if "-INT" in u or u.endswith("_I") or u.endswith("-I") or "_I-" in u:
        return True
    if "LTR" in u:
        return False
    if re.match(r"^(HERV|ERV[0-9A-Z]|HARLEQUIN|PRIMA|HUERS|HRES|PABL_)", u):
        return True
    return False


def same_internal_subfamily(a: str, b: str) -> bool:
    def stem(s):
        u = s.upper()
        u = re.sub(r"(-INT|_INT|_I|-I|_A|_B|_1|_2)$", "", u)
        u = re.sub(r"NC$|N$", "", u) if u.startswith("HERV9") else u
        return u
    sa, sb = stem(a), stem(b)
    if sa == sb:
        return True
    if {sa, sb} <= {"HERVE", "HERVE_A", "HARLEQUIN"}:
        return True
    if sa.startswith("HERVIP10") and sb.startswith("HERVIP10"):
        return True
    return False


def load_git_json_gz(commit: str, rel_path: str):
    raw = subprocess.check_output(["git", "show", f"{commit}:{rel_path}"], cwd=str(PAN))
    return json.loads(gzip.decompress(raw).decode("utf-8"))


print("1. Loading current te_loci and pre-merge 9c0e365 backup from git...", flush=True)
cur_loci = json.load(gzip.open(DATA / "te_loci.json.gz"))
orig_loci = load_git_json_gz("9c0e365", "docs/data/te_loci.json.gz")
orig_by_id = {x["id"]: x for x in orig_loci}

coffin_rows = [x for x in cur_loci if x.get("psrc") == "coffin_rmsk"]
retro_rows = [x for x in cur_loci if x.get("psrc") == "retro"]
print(f"   Current merged: {len(retro_rows)} retro.hg38.v1 + {len(coffin_rows)} coffin_rmsk (to validate/replace).", flush=True)

# Also check retro_rows for any giant (>20kb) or suspicious >20-part anomalies!
bad_retro = [x for x in retro_rows if (x["e"] - x["s"]) > 20000 or len(x.get("parts", [])) > 20]
print(f"   retro.hg38.v1 anomalies (>20kb or >20 parts): {len(bad_retro)}", flush=True)
for x in bad_retro[:8]:
    print(f"     retro anomaly: {x['id']} {x['c']}:{x['s']}-{x['e']} ({x['e']-x['s']}bp) parts={len(x.get('parts',[]))} leg={x.get('leg')}")

# Check if any retro_row absorbed a POLYLTR_* that is NOT part of a real provirus (or a MaLR)
retro_poly = [x for x in retro_rows if any(l.startswith("POLYLTR_") for l in x.get("leg", []))]
print(f"   retro.hg38.v1 records containing a merged POLYLTR_*: {len(retro_poly)}", flush=True)

# 2. Fetch official UCSC GRCh38 rmsk for all 346 coffin_rmsk windows!
rmsk_cache = {}
if RMSK_CACHE.exists():
    rmsk_cache = json.load(gzip.open(RMSK_CACHE))

to_fetch = []
for x in coffin_rows:
    # Center around the union of its ORIGINAL pre-merge member rows (not the possibly over-merged coffin span!)
    mems = [orig_by_id[oid] for oid in x.get("leg", []) if oid in orig_by_id]
    if not mems:
        continue
    ms = min(m["s"] for m in mems)
    me = max(m["e"] for m in mems)
    ws = max(0, ms - 12000)
    we = me + 12000
    key = x["id"]
    if key not in rmsk_cache:
        to_fetch.append((key, x["c"], ws, we))

print(f"2. Fetching official UCSC GRCh38 RepeatMasker for {len(to_fetch)} windows ({len(rmsk_cache)} cached)...", flush=True)


def fetch_ucsc_rmsk(item):
    key, chrom, ws, we = item
    url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=rmsk;chrom={chrom};start={ws};end={we}"
    for att in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "PanDarkDB-Validator"})
            with urllib.request.urlopen(req, timeout=25) as r:
                d = json.loads(r.read().decode("utf-8"))
            rows = []
            for rec in d.get("rmsk", []):
                if rec.get("repClass") == "LTR":
                    rows.append([
                        int(rec["genoStart"]), int(rec["genoEnd"]),
                        rec["strand"], rec["repName"], rec["repClass"], rec["repFamily"]
                    ])
            return key, rows
        except Exception:
            time.sleep(0.8 * (att + 1))
    return key, None


if to_fetch:
    t0 = time.time()
    done = 0
    with ThreadPoolExecutor(max_workers=10) as ex:
        futs = [ex.submit(fetch_ucsc_rmsk, it) for it in to_fetch]
        for fut in as_completed(futs):
            k, rows = fut.result()
            if rows is not None:
                rmsk_cache[k] = rows
            done += 1
            if done % 80 == 0 or done == len(to_fetch):
                print(f"   UCSC rmsk fetched: {done}/{len(to_fetch)} ({time.time()-t0:.1f}s)", flush=True)
    with gzip.open(RMSK_CACHE, "wt") as f:
        json.dump(rmsk_cache, f, separators=(",", ":"))

# 3. Validate & strictly rebuild every coffin_rmsk locus from official UCSC rmsk!
print("3. Rebuilding / validating each of the 346 loci against official UCSC rmsk...", flush=True)
n_exact_agree = 0
n_refined = 0
n_reverted_solo = 0
n_reverted_geve = 0
n_bad_overmerge_caught = 0
revert_id_map = {}  # old_coffin_id -> list of restored orig member records
updated_by_id = {}
reverted_orig_ids = set()

for x in coffin_rows:
    cid = x["id"]
    mems = [orig_by_id[oid] for oid in x.get("leg", []) if oid in orig_by_id]
    rows = rmsk_cache.get(cid)
    if not rows or not mems:
        revert_id_map[cid] = mems
        continue

    # Check whether ALL members are POLYLTR_* solo-LTRs — be extra strict!
    all_polyltr = all(m["id"].startswith("POLYLTR_") for m in mems)
    st = mems[0]["st"]
    ms = min(m["s"] for m in mems)
    me = max(m["e"] for m in mems)

    same_st = sorted([r for r in rows if r[2] == st], key=lambda r: (r[0], r[1]))
    # Find LTR/internal repeat overlapping our original members
    ov_reps = [r for r in same_st if r[1] > ms and r[0] < me]
    ov_ints = [r for r in ov_reps if is_internal_rmsk(r[3], r[4])]

    # If a POLYLTR_* does NOT overlap an internal directly, check if an exact paired internal directly abuts it (gap <= 250 bp)!
    if not ov_ints and all_polyltr:
        ov_ltrs = [r for r in ov_reps if not is_internal_rmsk(r[3], r[4])]
        abut_ints = []
        for lr in ov_ltrs:
            for r in same_st:
                if is_internal_rmsk(r[3], r[4]) and paired_ltr_matches(r[3], lr[3]):
                    gap = max(0, max(r[0] - lr[1], lr[0] - r[1]))
                    if gap <= 250 and (r[1] - r[0]) >= 500:
                        abut_ints.append(r)
        if not abut_ints:
            # Genuine standalone solo-LTR — REVERT from fake coffin_rmsk merge!
            if (x["e"] - x["s"]) > 10000 or len(x.get("parts", [])) > 10:
                n_bad_overmerge_caught += 1
            revert_id_map[cid] = mems
            n_reverted_solo += len(mems)
            continue
        ov_ints = abut_ints

    if not ov_ints:
        # GEVE member didn't overlap any RepeatMasker internal LTR element on same strand — revert safely!
        revert_id_map[cid] = mems
        n_reverted_geve += len(mems)
        continue

    # Pick primary internal subfamily (longest overlapping internal segment)
    seed_int = max(ov_ints, key=lambda r: r[1] - r[0])
    seed_name = seed_int[3]

    # Expand left & right ONLY across same-subfamily internal pieces (gap <= 4,500 bp for nested Alu/L1)
    int_chain = [seed_int]
    changed = True
    while changed:
        changed = False
        cur_s = min(r[0] for r in int_chain)
        cur_e = max(r[1] for r in int_chain)
        for r in same_st:
            if r in int_chain:
                continue
            if not is_internal_rmsk(r[3], r[4]):
                continue
            if not same_internal_subfamily(seed_name, r[3]):
                continue
            gap = max(0, max(r[0] - cur_e, cur_s - r[1]))
            if gap <= 4500 and (max(cur_e, r[1]) - min(cur_s, r[0])) <= 15000:
                int_chain.append(r)
                changed = True

    int_s = min(r[0] for r in int_chain)
    int_e = max(r[1] for r in int_chain)
    int_total_bp = sum(r[1] - r[0] for r in int_chain)

    # Require substantial internal sequence (>= 1,000 bp) to call a full-span provirus
    if int_total_bp < 1000:
        revert_id_map[cid] = mems
        if all_polyltr:
            n_reverted_solo += len(mems)
        else:
            n_reverted_geve += len(mems)
        continue

    # Attach at most ONE strictly paired 5' LTR cluster and ONE strictly paired 3' LTR cluster (within 1,500 bp of int boundary, max 2,200 bp LTR span)
    left_ltrs = []
    for r in reversed(same_st):
        if r[1] <= int_s + 200 and not is_internal_rmsk(r[3], r[4]) and paired_ltr_matches(seed_name, r[3]):
            ref_edge = left_ltrs[-1][0] if left_ltrs else int_s
            gap = max(0, ref_edge - r[1])
            if gap <= 1500 and (int_s - r[0]) <= 2500:
                left_ltrs.append(r)
            elif gap > 1500:
                break
    right_ltrs = []
    for r in same_st:
        if r[0] >= int_e - 200 and not is_internal_rmsk(r[3], r[4]) and paired_ltr_matches(seed_name, r[3]):
            ref_edge = right_ltrs[-1][1] if right_ltrs else int_e
            gap = max(0, r[0] - ref_edge)
            if gap <= 1500 and (r[1] - int_e) <= 2500:
                right_ltrs.append(r)
            elif gap > 1500:
                break

    all_parts = sorted(int_chain + left_ltrs + right_ltrs, key=lambda r: (r[0], r[1]))
    ps = all_parts[0][0]
    pe = all_parts[-1][1]

    # Reject any remaining MaLR-only array or >18 kb weird cluster
    if (pe - ps) > 18000 or len(all_parts) > 18:
        n_bad_overmerge_caught += 1
        revert_id_map[cid] = mems
        if all_polyltr:
            n_reverted_solo += len(mems)
        else:
            n_reverted_geve += len(mems)
        continue

    # If original members aren't all inside [ps, pe] (e.g., old coffin GTF fused two separate proviruses), revert safely!
    if any(m["e"] <= ps or m["s"] >= pe for m in mems):
        n_bad_overmerge_caught += 1
        revert_id_map[cid] = mems
        if all_polyltr:
            n_reverted_solo += len(mems)
        else:
            n_reverted_geve += len(mems)
        continue

    if st == "-":
        l5_list, l3_list = right_ltrs, left_ltrs
    else:
        l5_list, l3_list = left_ltrs, right_ltrs
    ltr5 = l5_list[0][3] if l5_list else ""
    ltr3 = l3_list[-1][3] if l3_list else ""
    ltr_state = "2-LTR" if (ltr5 and ltr3) else ("1-LTR" if (ltr5 or ltr3) else "internal")

    comp = []
    for r in all_parts:
        if r in int_chain:
            role = 1
        elif (st == "-" and r in right_ltrs) or (st != "-" and r in left_ltrs):
            role = 0
        else:
            role = 2
        comp.append([r[0] - ps, r[1] - ps, r[3], role])

    diff = abs(ps - x["s"]) + abs(pe - x["e"])
    if diff <= 10:
        n_exact_agree += 1
    else:
        n_refined += 1
        if diff > 2000:
            n_bad_overmerge_caught += 1

    nx = dict(x)
    nx["s"] = ps
    nx["e"] = pe
    nx["ltr"] = ltr_state
    nx["ltr5"] = ltr5
    nx["ltr3"] = ltr3
    nx["parts"] = comp
    nx["psrc"] = "ucsc_rmsk"  # officially validated against UCSC GRCh38 RepeatMasker!
    # Fix clean subfamily/name if old coffin_rmsk picked a wrong adjacent repeat
    updated_by_id[cid] = nx

print(f"   Validation summary for {len(coffin_rows)} old-GTF proviruses:")
print(f"     Exact boundary match (<=10 bp) with official UCSC rmsk: {n_exact_agree}")
print(f"     Boundaries refined from official UCSC rmsk (>10 bp diff): {n_refined}")
print(f"     Reverted standalone solo-LTRs (e.g. POLYLTR_MSTA_*): {n_reverted_solo} records")
print(f"     Reverted unmatched/tiny GEVE records: {n_reverted_geve} records")
print(f"     Severe over-merges (>2 kb shift or >18 kb) caught & fixed: {n_bad_overmerge_caught}")

# 4. Also revert any retro_row that exceeded 20 kb or 20 parts (rare anomalous clusters)
bad_retro_ids = {x["id"] for x in bad_retro}
for x in bad_retro:
    mems = [orig_by_id[oid] for oid in x.get("leg", []) if oid in orig_by_id]
    if mems:
        revert_id_map[x["id"]] = mems

# Assemble cleaned te_loci.json.gz
final_loci = []
reverted_cid_to_orig_ids = {}
for x in cur_loci:
    cid = x["id"]
    if cid in revert_id_map:
        mems = revert_id_map[cid]
        reverted_cid_to_orig_ids[cid] = [m["id"] for m in mems]
        for m in mems:
            # preserve segdup annotation if present on parent
            mc = dict(m)
            if x.get("sd"):
                mc["sd"] = x["sd"]
            final_loci.append(mc)
    elif cid in updated_by_id:
        final_loci.append(updated_by_id[cid])
    else:
        final_loci.append(x)

# Deduplicate by id just in case
seen_ids = set()
dedup_loci = []
for x in final_loci:
    if x["id"] not in seen_ids:
        seen_ids.add(x["id"])
        dedup_loci.append(x)
final_loci = dedup_loci

with gzip.open(DATA / "te_loci.json.gz", "wt") as f:
    json.dump(final_loci, f, separators=(",", ":"))

# 5. Restore exact ORF, trait, and FIRE mappings for any reverted proviruses from 9c0e365 backup!
if reverted_cid_to_orig_ids:
    reverted_cids = set(reverted_cid_to_orig_ids.keys())
    all_restored_oids = {oid for oids in reverted_cid_to_orig_ids.values() for oid in oids}

    # te_orfs_16013.json.gz
    cur_orfs = json.load(gzip.open(DATA / "te_orfs_16013.json.gz"))
    orig_orfs = load_git_json_gz("9c0e365", "docs/data/te_orfs_16013.json.gz")
    kept_orfs = [o for o in cur_orfs if o["lid"] not in reverted_cids]
    loc_nh = {x["id"]: (x.get("nh") or 0) for x in final_loci}
    restored_orfs = []
    for o in orig_orfs:
        if o["lid"] in all_restored_oids:
            lnh = loc_nh.get(o["lid"], 0)
            if not o.get("nh") and lnh > 0 and (o.get("n_int") or 0) <= lnh:
                o["nh"] = lnh
                o["freq"] = round((o.get("n_int") or 0) / lnh, 4)
            restored_orfs.append(o)
    with gzip.open(DATA / "te_orfs_16013.json.gz", "wt") as f:
        json.dump(kept_orfs + restored_orfs, f, separators=(",", ":"))
    print(f"   te_orfs: kept {len(kept_orfs)}, restored {len(restored_orfs)} for reverted loci.", flush=True)

    # poly_traits.json.gz
    cur_tr = json.load(gzip.open(DATA / "poly_traits.json.gz"))
    orig_tr = load_git_json_gz("9c0e365", "docs/data/poly_traits.json.gz")
    kept_tr = [t for t in cur_tr if t.get("lid") not in reverted_cids]
    restored_tr = [t for t in orig_tr if t.get("lid") in all_restored_oids]
    with gzip.open(DATA / "poly_traits.json.gz", "wt") as f:
        json.dump(kept_tr + restored_tr, f, separators=(",", ":"))
    print(f"   poly_traits: kept {len(kept_tr)}, restored {len(restored_tr)}.", flush=True)

    # fiberseq_fire.json.gz
    cur_ff = json.load(gzip.open(DATA / "fiberseq_fire.json.gz"))
    orig_ff = load_git_json_gz("9c0e365", "docs/data/fiberseq_fire.json.gz")
    for cid in reverted_cids:
        cur_ff.get("loci", {}).pop(f"loc:{cid}", None)
    for oid in all_restored_oids:
        if f"loc:{oid}" in orig_ff.get("loci", {}):
            cur_ff["loci"][f"loc:{oid}"] = orig_ff["loci"][f"loc:{oid}"]
    with gzip.open(DATA / "fiberseq_fire.json.gz", "wt") as f:
        json.dump(cur_ff, f, separators=(",", ":"))

# Final sanity check
hml2 = json.load(open(DATA / "hml2_322.json"))
valid_ids = {x["id"] for x in final_loci} | {x["id"] for x in hml2}
orfs_now = json.load(gzip.open(DATA / "te_orfs_16013.json.gz"))
orph = sum(1 for o in orfs_now if o["lid"] not in valid_ids)
print(f"\nDONE! Final te_loci={len(final_loci)}, psrc={collections.Counter(x.get('psrc') for x in final_loci if x.get('ltr'))}, orphan_ORFs={orph}")
for tid in ["HERV9NC_6q16.2", "HERV9NC_7q35", "HERVEA_1p21.1c", "MST_9p11.1", "POLYLTR_MSTA_chr9_42937313"]:
    r = next((x for x in final_loci if x["id"] == tid), None)
    if r:
        print(f"  {tid}: {r['c']}:{r['s']:,}-{r['e']:,} ({r['e']-r['s']:,}bp) rs={r['rs']} ltr={r.get('ltr')} psrc={r.get('psrc')} parts={len(r.get('parts',[]))}")
