#!/usr/bin/env python3
"""
Fold all 213 records from sololtr_217.json directly into their canonical parent
records in hml2_322.json (28 records: 26 direct + 2 merged leg) and
te_loci.json.gz (185 records: 174 direct + 11 merged leg) so every solo-LTR
appears once in PanDarkDB with zero duplicate catalog rows.

Preserves:
  - sl: {pur, bp, tsd, af, afr, amr, eas, eur, sas, fst, r2, mc5, mc5p, lid?}
  - Backfills missing ccre, tfbs/ntf, rna, gwas (and afr/eas/eur on hml2)
  - Idempotent on re-run.
"""
import gzip
import json
from pathlib import Path

DATA = Path("/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data")

sltr = json.load(open(DATA / "sololtr_217.json"))
hml2 = json.load(open(DATA / "hml2_322.json"))
loci = json.load(gzip.open(DATA / "te_loci.json.gz"))

h_by_id = {x["id"]: x for x in hml2}
h_by_leg = {}
for x in hml2:
    for lg in (x.get("leg") or []):
        h_by_leg[lg] = x

l_by_id = {x["id"]: x for x in loci}
l_by_leg = {}
for x in loci:
    for lg in (x.get("leg") or []):
        l_by_leg[lg] = x


def make_sl(s, parent_id):
    d = {}
    if s.get("pur"):
        d["pur"] = s["pur"]
    if (s.get("bp") or 0) > 0:
        d["bp"] = int(s["bp"])
    if s.get("tsd"):
        d["tsd"] = s["tsd"]
    for k in ("af", "afr", "amr", "eas", "eur", "sas", "fst", "r2"):
        if s.get(k) is not None:
            d[k] = s[k]
    if s.get("mc5") is not None:
        d["mc5"] = s["mc5"]
    if s.get("mc5p") not in (None, "", "NA"):
        d["mc5p"] = s["mc5p"]
    if s["lid"] != parent_id:
        d["lid"] = s["lid"]
    return d


def backfill(parent, s, is_hml2=False):
    if not parent.get("ccre") and s.get("ccre"):
        parent["ccre"] = s["ccre"]
    if not parent.get("tfbs") and s.get("tfbs"):
        parent["tfbs"] = s["tfbs"]
        parent["ntf"] = s.get("ntf") or len([t for t in s["tfbs"].split(",") if t.strip()])
    if not parent.get("rna") and s.get("rna"):
        parent["rna"] = s["rna"]
    if not parent.get("gwas") and s.get("gwas"):
        parent["gwas"] = s["gwas"]
    if is_hml2:
        for k in ("afr", "eas", "eur"):
            if parent.get(k) is None and s.get(k) is not None:
                parent[k] = s[k]


n_hml2 = 0
n_loci = 0
n_leg = 0
n_collide = 0
unmatched = []

# Track all matched parents to detect collisions
seen_parent = {}

for s in sltr:
    lid = s["lid"]
    target = None
    is_hml2 = False
    via_leg = False

    if lid in h_by_id:
        target, is_hml2 = h_by_id[lid], True
    elif lid in h_by_leg:
        target, is_hml2, via_leg = h_by_leg[lid], True, True
    elif lid in l_by_id:
        target = l_by_id[lid]
    elif lid in l_by_leg:
        target, via_leg = l_by_leg[lid], True

    if target is None:
        unmatched.append(lid)
        continue

    pid = target["id"]
    sl_obj = make_sl(s, pid)
    pkey = ("hml2" if is_hml2 else "locus", pid)
    if pkey in seen_parent:
        n_collide += 1
        # Keep the richer annotation (prefer non-null mc5, then higher fst)
        prev = target["sl"]
        if (sl_obj.get("mc5") is not None and prev.get("mc5") is None) or (
            (sl_obj.get("fst") or 0) > (prev.get("fst") or 0) and (prev.get("mc5") is None or sl_obj.get("mc5") is not None)
        ):
            target["sl"] = sl_obj
        # Keep secondary lid in leg if distinct
        if lid != pid:
            leg = list(target.get("leg") or [])
            if lid not in leg:
                leg.append(lid)
                target["leg"] = leg
    else:
        target["sl"] = sl_obj
        seen_parent[pkey] = lid
    backfill(target, s, is_hml2=is_hml2)

    if is_hml2:
        n_hml2 += 1
    else:
        n_loci += 1
    if via_leg:
        n_leg += 1

assert not unmatched, f"Unmatched sololtr IDs: {unmatched}"

(DATA / "hml2_322.json").write_text(json.dumps(hml2, separators=(",", ":")))
with gzip.open(DATA / "te_loci.json.gz", "wt") as f:
    json.dump(loci, f, separators=(",", ":"))

print(f"Folded {len(sltr)} sololtr records: {n_hml2} -> hml2, {n_loci} -> te_loci ({n_leg} via merged leg, {n_collide} shared-parent collisions, 0 unmatched).")
