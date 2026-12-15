#!/usr/bin/env python3
"""
1. Clean Pfam bleed-through & clade-mismatch artifacts from te_orfs_16013.json.gz & te_loci.json.gz
   (fixes GEVE_HERVW_chr1_155625191 falsely inheriting HML-2 1q22's HERV-K_env_2 / 1217 aa ORF, etc.).
2. Build compact exact per-haplotype conditional diversity tables (docs/data/hap_diversity.json.gz)
   from:
   - Artifact-filtered HML-2 per-haplotype ORF dataset (combined_hml2_orf_analysis.CNV_WEIGHTED.v3r1.ARTIFACT_FILTERED.tsv.gz)
   - Full 754-haplotype pan-HERV & LINE-1 polymorphic genotype matrix (haplotype_genotypes_754.tsv.gz)
   - Complete 377-donor + 294-donor superpopulation metadata
"""
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

PAN_DATA = Path("/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data")
PAN_REF = Path("/Users/Daniel/Documents/Gemini/HML2_Work/pan_herv_reference_v1.0/tables")
HML2_ORF_PATH = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/inputs/orf_analysis/current_v3r1/combined_hml2_orf_analysis.CNV_WEIGHTED.v3r1.ARTIFACT_FILTERED.tsv.gz")
FIG4_BURDEN = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/manuscript/Figure_4_person_orf_burden.tsv")
SAMPLE_FRAME = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/runtime_deploys/dating_101_grouped_compact_panel_overlay_e8da94cd21b0ee39/inputs/sampling_frame/human_sample_frame.tsv")

# ---------------------------------------------------------------------
# STEP 1: Clean bleed-through & cross-clade artifacts in te_orfs & te_loci
# ---------------------------------------------------------------------
with gzip.open(PAN_DATA / "te_loci.json.gz", "rt") as f:
    loci = json.load(f)
with gzip.open(PAN_DATA / "te_orfs_16013.json.gz", "rt") as f:
    orfs = json.load(f)

loci_by_id = {x["id"]: x for x in loci}
purged_pairs = set()
clean_orfs = []
purge_reasons = Counter()

for o in orfs:
    lid = o["lid"]
    loc = loci_by_id.get(lid)
    dom = o.get("dom") or ""
    fam = o.get("fam") or ""
    ft = o.get("ft") or ""
    reason = None

    # 1a. Cross-clade HERV-K Pfam domains misassigned to a non-HERV-K locus
    if fam != "HERV-K" and "HERV-K" in dom:
        reason = "cross_clade_hervk"
    # 1b. Solo-LTR locus falsely assigned LINE-1 ORF1p/ORF2p from an adjacent element
    elif lid.startswith("POLYLTR_") and ft in ("orf1p", "orf2p", "orf2p_en"):
        reason = "sololtr_l1_bleed"
    # 1c. Physically impossible ORF length exceeding reference locus span (flanking-window bleed-through)
    elif loc is not None:
        bp = max(0, (loc.get("e") or 0) - (loc.get("s") or 0))
        if bp > 50 and (o.get("mod_aa") or 0) * 3 > bp * 1.25 + 150:
            reason = "len_exceeds_locus_bleed"

    if reason:
        purge_reasons[reason] += 1
        purged_pairs.add((lid, ft))
    else:
        clean_orfs.append(o)

print(f"te_orfs cleaned: {len(orfs)} -> {len(clean_orfs)} (purged {len(orfs) - len(clean_orfs)}: {dict(purge_reasons)})")

# Recompute nf & ft on te_loci from clean_orfs
orfs_by_lid = defaultdict(list)
for o in clean_orfs:
    orfs_by_lid[o["lid"]].append(o)

updated_loci_cnt = 0
for loc in loci:
    lid = loc["id"]
    if any(p[0] == lid for p in purged_pairs):
        rem = orfs_by_lid.get(lid, [])
        loc["nf"] = len(rem)
        loc["ft"] = ",".join(sorted({x["ft"] for x in rem}))
        updated_loci_cnt += 1

print(f"te_loci updated after bleed-through purge: {updated_loci_cnt}")
print("Verify GEVE_HERVW_chr1_155625191:", loci_by_id.get("GEVE_HERVW_chr1_155625191"))
print("Verify GEVE_HERVW_chr1_155625191 remaining ORFs:", orfs_by_lid.get("GEVE_HERVW_chr1_155625191"))

with gzip.open(PAN_DATA / "te_orfs_16013.json.gz", "wt") as f:
    json.dump(clean_orfs, f, separators=(",", ":"))
with gzip.open(PAN_DATA / "te_loci.json.gz", "wt") as f:
    json.dump(loci, f, separators=(",", ":"))

# ---------------------------------------------------------------------
# STEP 2: Load complete superpopulation map (377 HPRC + 294 HML-2 samples)
# ---------------------------------------------------------------------
pop_map = {}
cohort_meta = {}
with open(PAN_REF / "01_cohort_377_donors.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        sp = r["superpopulation"] if r["superpopulation"] in ("AFR", "AMR", "EAS", "EUR", "SAS") else "UNK"
        pop_map[r["sample_id"]] = sp
        cohort_meta[r["sample_id"]] = {
            "id": r["sample_id"],
            "sp": sp,
            "pop": r["population"],
            "sex": r["sex"],
            "herv": int(r["diploid_pfam_herv_orfs"]),
            "hervk": int(r["diploid_pfam_hervk_orfs"]),
            "hervh": int(r["diploid_pfam_hervh_orfs"]),
            "hervw": int(r["diploid_pfam_hervw_orfs"]),
            "herve": int(r["diploid_pfam_herve_orfs"]),
            "l1": int(r["diploid_pfam_line1_orfs"]),
            "rest_herv": int(r["diploid_restored_herv_orfs"]),
            "rest_l1": int(r["diploid_restored_line1_orfs"]),
            "prov": int(r["poly_herv_provirus_burden"]),
            "sltr": int(r["poly_sololtr_all_burden"]),
            "l1rc": int(r["poly_l1_both_intact_burden"]),
        }

if SAMPLE_FRAME.exists():
    with open(SAMPLE_FRAME) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sid = r.get("sample_id")
            sp = r.get("superpopulation")
            if sid and sp in ("AFR", "AMR", "EAS", "EUR", "SAS") and pop_map.get(sid, "UNK") == "UNK":
                pop_map[sid] = sp

if FIG4_BURDEN.exists():
    with open(FIG4_BURDEN) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sid = r.get("sample")
            sp = r.get("superpopulation")
            if sid and sp in ("AFR", "AMR", "EAS", "EUR", "SAS") and pop_map.get(sid, "UNK") == "UNK":
                pop_map[sid] = sp

print(f"Combined sample->superpop map: {len(pop_map)} samples")

# ---------------------------------------------------------------------
# STEP 3: Build exact HML-2 per-haplotype conditional diversity tables
# ---------------------------------------------------------------------
with open(PAN_DATA / "hml2_322.json") as f:
    hml2_json = json.load(f)
loc_to_ids = defaultdict(list)
for x in hml2_json:
    if x.get("loc"):
        loc_to_ids[x["loc"]].append(x["id"])

INTACT_STATES = {"Intact", "Intact_FS_End"}
STRUCT_PRIO = {"Provirus": 4, "Provirus_from_Multi": 3, "Solo-LTR": 2, "Fragment": 1, "Absent": 0, "Pre-integration": 0}

def map_struct(s):
    if s in ("Provirus", "Provirus_from_Multi"):
        return "P"
    if s == "Solo-LTR":
        return "S"
    if s == "Fragment":
        return "F"
    return "A"

# Deduplicate per (locus, sample, haplotype) choosing highest biological copy priority
best_hap = {}
hml2_pt_by_loc = {}
with gzip.open(HML2_ORF_PATH, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r.get("haplotype_class") != "SAMPLE_HAPLOTYPE":
            continue
        st_raw = r.get("Structure") or ""
        if st_raw == "Technical_Error":
            continue
        loc = r["Locus"]
        sid = r["ID"]
        hap = r.get("haplotype_pansn_digit") or r.get("Haplotype") or "1"
        pt = r.get("provirus_type") or ""
        if pt in ("type1", "type2") and loc not in hml2_pt_by_loc:
            hml2_pt_by_loc[loc] = "Type 1" if pt == "type1" else "Type 2"
        key = (loc, sid, hap)
        prio = (STRUCT_PRIO.get(st_raw, 0), float(r.get("observation_weight") or 0))
        prev = best_hap.get(key)
        if prev is None or prio > prev[0]:
            best_hap[key] = (prio, r)

hml2_counts = defaultdict(Counter)
hml2_disrupt = defaultdict(lambda: {g: Counter() for g in ("gag", "pro", "pol", "env", "rec", "np9")})
hml2_mut_pos = defaultdict(lambda: {g: Counter() for g in ("gag", "pro", "pol", "env", "rec", "np9")})
hml2_sample_carriers = defaultdict(lambda: defaultdict(int))  # loc_feature -> sample -> dosage
import re as _re
for (loc, sid, hap), (_, r) in best_hap.items():
    sp = pop_map.get(sid, "UNK")
    st = map_struct(r.get("Structure") or "")
    pt = hml2_pt_by_loc.get(loc, "Type 2")
    g_ok = 1 if r.get("gag") in INTACT_STATES else 0
    pr_ok = 1 if (g_ok and r.get("pro") in INTACT_STATES) else 0
    po_ok = 1 if (pr_ok and r.get("pol") in INTACT_STATES) else 0
    e_ok = 1 if r.get("env") in INTACT_STATES else 0
    gppe_ok = 1 if (pt == "Type 1" and po_ok and e_ok) else 0
    acc_ok = 1 if ((r.get("np9") if pt == "Type 1" else r.get("rec")) in INTACT_STATES) else 0
    mask = g_ok | (pr_ok << 1) | (po_ok << 2) | (e_ok << 3) | (gppe_ok << 4) | (acc_ok << 5)
    hml2_counts[loc][(sp, st, mask)] += 1

    # Record per-ORF disruption mechanisms on proviruses/fragments
    if st in ("P", "F"):
        for g in ("gag", "pro", "pol", "env", "rec", "np9"):
            raw_st = r.get(g) or "NA"
            if raw_st == "NA":
                continue
            if raw_st in INTACT_STATES:
                cat = "ok"
            elif raw_st == "Nonsense":
                cat = "stop"
            elif raw_st == "Frameshift":
                cat = "fs"
            elif raw_st == "Start_Lost":
                cat = "start"
            elif raw_st == "Insertion":
                cat = "ins"
            else:
                cat = "miss"
            hml2_disrupt[loc][g][cat] += 1
            if cat in ("fs", "stop"):
                mtxt = r.get(f"missense_{g}") or ""
                m_fs = _re.search(r"Frameshift_at_(\d+)", mtxt)
                if m_fs:
                    hml2_mut_pos[loc][g][f"FS@{m_fs.group(1)}"] += 1
                else:
                    m_st = _re.search(r"([A-Z]\d+\*|Stop_at_\d+)", mtxt)
                    if m_st:
                        hml2_mut_pos[loc][g][m_st.group(1)] += 1

    if sid in cohort_meta:
        if g_ok:
            hml2_sample_carriers[f"{loc}|Gag"][sid] += 1
        if po_ok:
            hml2_sample_carriers[f"{loc}|Gag-Pro-Pol"][sid] += 1
        if e_ok:
            hml2_sample_carriers[f"{loc}|Env"][sid] += 1
        if st == "P":
            hml2_sample_carriers[f"{loc}|Provirus"][sid] += 1

hml2_div = {}
for loc, ctr in hml2_counts.items():
    pt = hml2_pt_by_loc.get(loc, "Type 2")
    rows = [[sp, st, mask, cnt] for (sp, st, mask), cnt in sorted(ctr.items())]
    total = sum(cnt for _, _, _, cnt in rows)
    if total >= 10:
        dis = {}
        for g in ("gag", "pro", "pol", "env", "rec", "np9"):
            c = hml2_disrupt[loc][g]
            if sum(c.values()) > 0:
                top_m = hml2_mut_pos[loc][g].most_common(1)
                obj = dict(c)
                if top_m:
                    obj["pos"] = top_m[0][0]
                dis[g] = obj
        entry = {"pt": pt, "n": total, "rows": rows, "dis": dis}
        hml2_div[loc] = entry
        for hid in loc_to_ids.get(loc, []):
            hml2_div[hid] = loc  # lightweight pointer to canonical loc key!

print(f"HML-2 stratified loci built: {len(hml2_counts)} canonical loci ({len(hml2_div)} keys incl. GEVE aliases)")

# ---------------------------------------------------------------------
# STEP 4: Build exact 754-hap conditional diversity for ALL non-HML-2 clades
# ---------------------------------------------------------------------
def human_trait_label(tid):
    parts = tid.split("::")
    if len(parts) == 2 and parts[1] == "L1_BOTH_INTACT":
        return "Dual-intact L1 (ORF1p + ORF2p)"
    if len(parts) >= 3:
        ft, kind = parts[1], parts[2]
        ft_map = {
            "STRUCT": "Element present",
            "SOLOLTR": "Solo-LTR present",
            "gag": "Gag intact",
            "pro": "Pro intact",
            "pol": "Pol intact",
            "env": "Env intact",
            "rec": "Rec intact",
            "orf1p": "ORF1p intact",
            "orf2p": "ORF2p intact",
            "orf2p_en": "ORF2p EN intact",
        }
        base = ft_map.get(ft, f"{ft} intact")
        if kind == "RESTORED_ORF" or kind == "L1_RESTORED_ORF":
            return f"{base} (restored vs. GRCh38)"
        return base
    return parts[-1]

loc_traits = defaultdict(list)  # lid -> [(label, hap_vec)]
poly_sample_carriers = defaultdict(lambda: defaultdict(int))

with gzip.open(PAN_REF / "haplotype_genotypes_754.tsv.gz", "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    hap_cols = hdr[1:]
    hap_sps = [pop_map.get(c.split("#")[0], "UNK") for c in hap_cols]
    hap_sids = [c.split("#")[0] for c in hap_cols]
    for line in f:
        parts = line.rstrip("\n").split("\t")
        tid = parts[0]
        tparts = tid.split("::")
        lid = tparts[0]
        ft = tparts[1] if len(tparts) >= 2 else ""
        if (lid, ft) in purged_pairs:
            continue
        vals = parts[1:]
        # Keep only traits with actual binary calls
        lbl = human_trait_label(tid)
        loc_traits[lid].append((tid, lbl, vals))

poly_div = {}
# Also track top iconic polymorphic loci across clades for Global Cohort Stratified Explorer
iconic_candidates = []
for lid, tlist in loc_traits.items():
    # Cap at 6 traits per locus (max is 4)
    tlist = tlist[:6]
    labels = [lbl for _, lbl, _ in tlist]
    ctr = Counter()
    for i, sp in enumerate(hap_sps):
        mask = 0
        valid = True
        for bit, (_, _, vals) in enumerate(tlist):
            v = vals[i]
            if v == "1":
                mask |= (1 << bit)
            elif v != "0":
                valid = False
                break
        if valid:
            ctr[(sp, mask)] += 1
    total = sum(ctr.values())
    if total < 50:
        continue
    poly_div[lid] = {
        "t": labels,
        "n": total,
        "r": [[sp, mask, cnt] for (sp, mask, cnt) in sorted((k[0], k[1], v) for k, v in ctr.items())],
    }

    # Check if good candidate for global cohort filter presets
    loc_obj = loci_by_id.get(lid)
    if loc_obj:
        for bit, (tid, lbl, vals) in enumerate(tlist):
            ones = sum(1 for v in vals if v == "1")
            af = ones / max(1, len(vals))
            if 0.08 <= af <= 0.88:
                iconic_candidates.append((loc_obj.get("fst") or 0, loc_obj.get("fam") or "", lid, lbl, vals))

print(f"Pan-clade 754-hap stratified loci built: {len(poly_div)} loci (multi-trait: {sum(1 for v in poly_div.values() if len(v['t']) >= 2)})")

# ---------------------------------------------------------------------
# STEP 5: Build Global Cohort Stratified Diversity Preset Markers (377 donors)
# ---------------------------------------------------------------------
# Pick balanced high-interest markers across HML-2, HERV-W, HERV-H, HERV-E, HERV-9, HERV-K, LINE-1
cohort_markers = []
marker_vecs = {}  # marker_id -> list of 0/1/2 dosages aligned to donor_ids
donor_ids = sorted(cohort_meta.keys())
donor_idx = {sid: i for i, sid in enumerate(donor_ids)}

# Add curated HML-2 markers from artifact-filtered HML-2 dataset
for m_key, m_label, clade in [
    ("HML-2_1q22|Gag", "HML-2 1q22 (K102) · Gag intact", "HERV-K HML-2"),
    ("HML-2_7p22.1|Gag-Pro-Pol", "HML-2 7p22.1 (K108) · Gag-Pro-Pol intact", "HERV-K HML-2"),
    ("HML-2_19q11|Env", "HML-2 19q11 (K113/ERVK-19) · Env intact", "HERV-K HML-2"),
    ("HML-2_11q22.1|Gag", "HML-2 11q22.1 (K118) · Gag intact", "HERV-K HML-2"),
    ("HML-2_12q14.1|Env", "HML-2 12q14.1 (K119) · Env intact", "HERV-K HML-2"),
    ("HML-2_6q14.1|Gag", "HML-2 6q14.1 (K109) · Gag intact", "HERV-K HML-2"),
    ("HML-2_3q27.2|Env", "HML-2 3q27.2 (K50b) · Env intact", "HERV-K HML-2"),
    ("HML-2_8p23.1a|Env", "HML-2 8p23.1a (K115) · Env intact", "HERV-K HML-2"),
]:
    cdict = hml2_sample_carriers.get(m_key, {})
    vec = [min(2, cdict.get(sid, 0)) for sid in donor_ids]
    n_car = sum(1 for v in vec if v > 0)
    if 15 <= n_car <= 350:
        cohort_markers.append({"id": m_key, "label": m_label, "clade": clade, "n_car": n_car})
        marker_vecs[m_key] = vec

# Add top polymorphic markers across non-HML-2 clades (HERV-W, HERV-H, HERV-E, HERV-9, LINE-1)
wanted_fams = ["LINE-1", "HERV-W", "HERV-H", "HERV-E", "HERV9-int", "HERV-L", "HERV-Fb1", "HERV-T"]
picked_fams = Counter()
for fst, fam, lid, lbl, vals in sorted(iconic_candidates, key=lambda x: -x[0]):
    if fam not in wanted_fams:
        continue
    cap = 4 if fam == "LINE-1" else 2
    if picked_fams[fam] >= cap:
        continue
    if "Solo-LTR" in lbl:
        continue
    m_key = f"{lid}|{lbl}"
    if m_key in marker_vecs:
        continue
    vec = [0] * len(donor_ids)
    for i, sid in enumerate(hap_sids):
        if vals[i] == "1" and sid in donor_idx:
            vec[donor_idx[sid]] += 1
    n_car = sum(1 for v in vec if v > 0)
    if 20 <= n_car <= 345:
        picked_fams[fam] += 1
        loc_obj = loci_by_id[lid]
        nice_lid = f"{loc_obj['sub']} ({loc_obj['c']}:{loc_obj['s']//1000000}Mb)"
        cohort_markers.append({
            "id": m_key,
            "lid": lid,
            "label": f"{nice_lid} · {lbl}",
            "clade": fam,
            "n_car": n_car,
        })
        marker_vecs[m_key] = vec

# Pack donor table + marker carrier bitstrings compactly
donor_rows = [cohort_meta[sid] for sid in donor_ids]
payload = {
    "hml2": hml2_div,
    "poly": poly_div,
    "cohort": {
        "donors": donor_rows,
        "markers": cohort_markers,
        "dosages": {k: "".join(str(x) for x in v) for k, v in marker_vecs.items()},
    },
}

out_path = PAN_DATA / "hap_diversity.json.gz"
with gzip.open(out_path, "wt") as f:
    json.dump(payload, f, separators=(",", ":"))

print(f"Wrote {out_path} ({out_path.stat().st_size:,} bytes gzipped)")
print(f"Cohort stratification markers ({len(cohort_markers)}):")
for m in cohort_markers:
    print(f"  [{m['clade']:12s}] {m['label']} (carriers: {m['n_car']}/377)")
