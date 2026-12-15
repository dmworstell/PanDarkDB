#!/usr/bin/env python3
"""
Genotype ALL 7,264 GENCODE Phase-I Ribo-seq ORFs (Mudge et al., Nat Biotechnol 2022)
across ALL 462 phased HPRC Release 2 haplotypes (sex-ploidy adjusted for chrX=346, chrY=116).

Uses:
  - Coalesced HTTP 206 Range reads against EBI 1KGP uncompressed GRCh38 FASTA (+ .fai)
  - 1 exon-only `bcftools query -R` call per chromosome against HPRC Release 2 wave VCF
  - Per-chromosome checkpoint cache for instant resumability
"""
import bisect
import csv
import gzip
import http.client
import os
import re
import subprocess
import time
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

SCRATCH = "/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch"
PANC = f"{SCRATCH}/pancancer_hprc"
RIBO_BED = f"{SCRATCH}/dm6/Ribo-seq_ORFs.bed"
CACHE_DIR = f"{PANC}/all7264_chr_cache"
OUT_TSV = f"{PANC}/all_7264_gencode_riboseq_hprc_v2.tsv"

HPRC2 = "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/hprc-v2.0-mc-grch38.wave.vcf.gz"
UCSC_CHR_BASE = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes"

CODON = {
    'ATA':'I','ATC':'I','ATT':'I','ATG':'M','ACA':'T','ACC':'T','ACG':'T','ACT':'T',
    'AAC':'N','AAT':'N','AAA':'K','AAG':'K','AGC':'S','AGT':'S','AGA':'R','AGG':'R',
    'CTA':'L','CTC':'L','CTG':'L','CTT':'L','CCA':'P','CCC':'P','CCG':'P','CCT':'P',
    'CAC':'H','CAT':'H','CAA':'Q','CAG':'Q','CGA':'R','CGC':'R','CGG':'R','CGT':'R',
    'GTA':'V','GTC':'V','GTG':'V','GTT':'V','GCA':'A','GCC':'A','GCG':'A','GCT':'A',
    'GAC':'D','GAT':'D','GAA':'E','GAG':'E','GGA':'G','GGC':'G','GGG':'G','GGT':'G',
    'TCA':'S','TCC':'S','TCG':'S','TCT':'S','TTC':'F','TTT':'F','TTA':'L','TTG':'L',
    'TAC':'Y','TAT':'Y','TAA':'*','TAG':'*','TGC':'C','TGT':'C','TGA':'*','TGG':'W'
}
RC_TAB = str.maketrans("ACGTNacgtn", "TGCANtgcan")
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]

def rc(s):
    return s.translate(RC_TAB)[::-1]

def trans(seq):
    return "".join(CODON.get(seq[i:i+3], "X") for i in range(0, len(seq) - 2, 3))

def fetch_chrom_seq(chrom):
    """Download and decompress UCSC hg38 per-chromosome FASTA into an uppercase string."""
    url = f"{UCSC_CHR_BASE}/{chrom}.fa.gz"
    for attempt in range(4):
        try:
            raw = urllib.request.urlopen(url, timeout=180).read()
            lines = gzip.decompress(raw).decode("ascii").splitlines()
            return "".join(l for l in lines if l and not l.startswith(">")).upper()
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 * (attempt + 1))

# Load HPRC hap metadata (463 entries: 0=CHM13, 1..462=231 diploid donors)
hap_meta = list(csv.DictReader(open(f"{PANC}/hprc_v2_hap_meta.tsv"), delimiter="\t"))
hap_sp = [r["superpop"] for r in hap_meta]
hap_sex = [r["sex"] for r in hap_meta]
hap_num = [int(r["hap_num"]) for r in hap_meta]
samples = [l.strip() for l in open(f"{PANC}/hprc_v2_samples.txt") if l.strip()]
N_HAPS = len(hap_sp)

# Donor -> (hap1_idx, hap2_idx, sex, superpop)
donor_pairs = []
for si, s in enumerate(samples):
    if s == "CHM13":
        continue
    h1 = 1 + (si - 1) * 2
    h2 = h1 + 1
    donor_pairs.append((h1, h2, hap_sex[h1], hap_sp[h1]))

# Load GTEx v8 median TPM
VITAL = ("Brain", "Heart", "Lung", "Liver", "Kidney", "Whole Blood", "Artery", "Adrenal", "Pancreas")
gtex_info = {}
with gzip.open(f"{PANC}/gtex_v8_median_tpm.gct.gz", "rt") as f:
    f.readline(); f.readline()
    tissues = f.readline().rstrip("\n").split("\t")[2:]
    som_idx = [i for i, t in enumerate(tissues) if t != "Testis" and "Cells -" not in t]
    vit_idx = [i for i, t in enumerate(tissues) if any(t.startswith(k) for k in VITAL)]
    tes_i = tissues.index("Testis")
    for l in f:
        p = l.rstrip("\n").split("\t")
        gid = p[0].split(".")[0]
        vals = [float(x) for x in p[2:]]
        bi = max(som_idx, key=lambda i: vals[i])
        gtex_info[gid] = (round(vals[bi], 4), round(max(vals[i] for i in vit_idx), 4), round(vals[tes_i], 4), tissues[bi])

# Load ALL 7,264 GENCODE Phase-I Ribo-seq ORFs grouped by chromosome
by_chrom = defaultdict(list)
with open(RIBO_BED) as f:
    for l in f:
        p = l.rstrip("\n").split("\t")
        if len(p) < 24:
            continue
        chrom = p[0]
        cstart = int(p[1])
        cend = int(p[2])
        bsizes = [int(x) for x in p[10].rstrip(",").split(",") if x]
        bstarts = [int(x) for x in p[11].rstrip(",").split(",") if x]
        exons = sorted((cstart + bs + 1, cstart + bs + sz) for bs, sz in zip(bstarts, bsizes))
        ensg = p[17].split(".")[0]
        gi = gtex_info.get(ensg)
        som_m, vit_m, tes_m, som_t = gi if gi else (-1.0, -1.0, -1.0, "NOT_IN_GTEX")
        by_chrom[chrom].append({
            "orf_id": p[3], "orf_type": p[16], "ensg": ensg, "sym": p[18],
            "biotype": p[19], "replicated": p[24] if len(p) > 24 else "",
            "pmids": p[25] if len(p) > 25 else "",
            "chrom": chrom, "start": cstart + 1, "end": cend, "strand": p[5],
            "exons": exons, "bed_prot": p[21],
            "gtex_som_med": som_m, "gtex_vit_med": vit_m,
            "gtex_testis_med": tes_m, "gtex_som_tis": som_t,
        })

os.makedirs(CACHE_DIR, exist_ok=True)
COLS = [
    "orf_id", "orf_type", "sym", "ensg", "biotype", "replicated", "pmids",
    "chrom", "start", "end", "strand", "aa_len", "start_codon",
    "gtex_som_med", "gtex_vit_med", "gtex_testis_med", "gtex_som_tis",
    "n_valid_haps", "pct_intact", "pct_refprot",
    "n_del_miss", "n_start_loss", "n_fs", "n_ptc", "n_splice_loss", "n_stoploss",
    "sv_orf", "pi_kb",
    "intact_AFR", "intact_AMR", "intact_EAS", "intact_EUR", "intact_SAS",
    "max_intact_delta", "top_lof", "top_missense", "stoploss_ext", "ref_prot",
]

def run_bcftools(tmp_bed):
    for attempt in range(3):
        try:
            return subprocess.check_output(
                ["/usr/local/bin/bcftools", "query", "-R", tmp_bed, "-f", "%POS\t%REF\t%ALT[\t%GT]\n", HPRC2],
                text=True, timeout=300
            )
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2 * (attempt + 1))

def process_chrom(chrom, orfs):
    cache_path = f"{CACHE_DIR}/{chrom}.tsv"
    if os.path.exists(cache_path) and os.path.getsize(cache_path) > 100:
        with open(cache_path) as f:
            existing = list(csv.DictReader(f, delimiter="\t"))
        if len(existing) == len(orfs):
            print(f"  [CACHE] {chrom:5s}: {len(existing):4d} ORFs loaded", flush=True)
            return existing

    t0 = time.time()
    # 1. Build merged exon-only BED intervals
    bed_intervals = []
    for o in orfs:
        for s, e in o["exons"]:
            bed_intervals.append((max(0, s - 3), e + 3))
    bed_intervals.sort()
    merged = []
    for s, e in bed_intervals:
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))

    tmp_bed = f"/tmp/pandark_ribo_{chrom}.bed"
    with open(tmp_bed, "w") as w:
        for s, e in merged:
            w.write(f"{chrom}\t{s}\t{e}\n")

    # 2. Download chrom FASTA and stream HPRC R2 variants concurrently!
    with ThreadPoolExecutor(max_workers=2) as sub_ex:
        f_seq = sub_ex.submit(fetch_chrom_seq, chrom)
        f_vcf = sub_ex.submit(run_bcftools, tmp_bed)
        chrom_seq = f_seq.result()
        vcf_txt = f_vcf.result()
    clen = len(chrom_seq)
    seq_lookup = lambda s1, e1: chrom_seq[max(0, s1 - 1) : min(clen, e1)]
    t_io = time.time() - t0

    # Parse chromosome variants into position-indexed list
    var_pos = []
    variants = [] # (pos, ref_end, ref, alleles, ha_list)
    for line in vcf_txt.splitlines():
        if not line:
            continue
        parts = line.split("\t")
        pos = int(parts[0])
        ref = parts[1].upper()
        alts = [a.upper() for a in parts[2].split(",")]
        alleles = [ref] + alts
        ref_end = pos + len(ref) - 1
        ha_list = []
        for si, gt in enumerate(parts[3:]):
            if si == 0: # CHM13
                ha_list.append(gt.split("|")[0].split("/")[0])
            else:
                if "|" in gt:
                    a, b = gt.split("|", 1)
                elif "/" in gt:
                    a, b = gt.split("/", 1)
                else:
                    a, b = gt, gt
                ha_list.append(a)
                ha_list.append(b)
        var_pos.append(pos)
        variants.append((pos, ref_end, ref, alleles, ha_list))

    # 3. Reconstruct every ORF on this chromosome across all valid HPRC R2 haplotypes
    out_rows = []
    for o in orfs:
        strand = o["strand"]
        exons = o["exons"]
        e_min, e_max = exons[0][0], exons[-1][1]
        exon_refs = {(s, e): seq_lookup(s, e) for s, e in exons}
        ref_cdna = "".join(exon_refs[(s, e)] for s, e in exons)
        if strand == "-":
            ref_cdna = rc(ref_cdna)
        ref_start_codon = ref_cdna[:3]
        ref_raw_aa = trans(ref_cdna)
        ref_has_stop = ref_raw_aa.endswith("*")
        ref_prot = ref_raw_aa.rstrip("*")
        if strand == "+":
            dn_dna = seq_lookup(e_max + 1, e_max + 120)
        else:
            dn_dna = rc(seq_lookup(max(1, e_min - 120), max(1, e_min - 1)))

        splice_pos = set()
        if len(exons) > 1:
            for i in range(len(exons) - 1):
                splice_pos.update([exons[i][1] + 1, exons[i][1] + 2, exons[i + 1][0] - 2, exons[i + 1][0] - 1])

        # Find variants overlapping [e_min - 5000, e_max + 3] (5 kb left pad catches large SV deletions starting upstream)
        lo_i = bisect.bisect_left(var_pos, max(1, e_min - 50000))
        hi_i = bisect.bisect_right(var_pos, e_max + 3)

        hap_edits = [[] for _ in range(N_HAPS)]
        hap_miss = [0] * N_HAPS
        hap_sv_del = [0] * N_HAPS
        hap_splice_mut = [0] * N_HAPS
        sv_orf = 0
        n_orf_vars = 0

        for vi in range(lo_i, hi_i):
            pos, ref_end, ref, alleles, ha_list = variants[vi]
            if ref_end < e_min - 2 or pos > e_max + 2:
                continue
            ov_orf = any(not (ref_end < s or pos > e) for s, e in exons)
            ov_splice = bool(splice_pos) and any(not (ref_end < sp or pos > sp) for sp in splice_pos)
            if not ov_orf and not ov_splice:
                continue

            if ov_orf and max(abs(len(a) - len(ref)) for a in alleles[1:]) >= 50:
                if any(ha not in (".", "0") and abs(len(alleles[int(ha)]) - len(ref)) >= 50 for ha in ha_list[1:]):
                    sv_orf += 1

            if ov_splice:
                for hi, ha in enumerate(ha_list):
                    if ha not in (".", "0"):
                        hap_splice_mut[hi] += 1

            if not ov_orf:
                continue
            n_orf_vars += 1
            for hi, ha in enumerate(ha_list):
                if ha == ".":
                    hap_miss[hi] += 1
                elif ha != "0":
                    alt = alleles[int(ha)]
                    if alt != ref:
                        hap_edits[hi].append((pos, ref, alt))
                        if len(ref) - len(alt) >= 50:
                            hap_sv_del[hi] += 1

        # Select sex-ploidy-valid haplotype indices for this chromosome
        if chrom == "chrX":
            valid_his = []
            for h1, h2, sex, sp in donor_pairs:
                if sex == "female":
                    valid_his.extend([h1, h2])
                else:
                    valid_his.append(h1 if hap_miss[h1] <= hap_miss[h2] else h2)
        elif chrom == "chrY":
            valid_his = []
            for h1, h2, sex, sp in donor_pairs:
                if sex == "male":
                    valid_his.append(h1 if hap_miss[h1] <= hap_miss[h2] else h2)
        else:
            valid_his = list(range(1, N_HAPS))

        n_valid = len(valid_his)
        sp_tot, sp_intact = Counter(), Counter()
        lof_reasons, mis_counter, stoploss_ext = Counter(), Counter(), Counter()
        hap_seqs_pi = []
        tot_del_miss = tot_intact = tot_refprot = tot_sl = tot_fs = tot_ptc = tot_spl = tot_stoploss = 0

        for hi in valid_his:
            sp = hap_sp[hi]
            sp_tot[sp] += 1
            if (hap_sv_del[hi] > 0) or (n_orf_vars > 0 and (hap_miss[hi] / n_orf_vars) > 0.35):
                tot_del_miss += 1
                lof_reasons["SV_DEL_OR_MISSING"] += 1
                continue
            edits = hap_edits[hi]
            if not edits:
                h_cdna = ref_cdna
            else:
                edits.sort(key=lambda x: x[0])
                h_exons = []
                for s, e in exons:
                    ref_ex = exon_refs[(s, e)]
                    chunks = []
                    cur = s
                    for vp, vr, va in edits:
                        ve = vp + len(vr) - 1
                        if ve < s or vp > e or vp < cur:
                            continue
                        if vp > cur:
                            chunks.append(ref_ex[cur - s : vp - s])
                        if vp < s:
                            cur = s + (min(ve, e) - s + 1)
                        elif ve > e:
                            chunks.append(va[: max(0, e - vp + 1)])
                            cur = e + 1
                        else:
                            chunks.append(va)
                            cur = ve + 1
                    if cur <= e:
                        chunks.append(ref_ex[cur - s : e - s + 1])
                    h_exons.append("".join(chunks))
                h_cdna = "".join(h_exons)
                if strand == "-":
                    h_cdna = rc(h_cdna)

            has_spl = hap_splice_mut[hi] > 0
            if not edits and not has_spl:
                tot_intact += 1
                sp_intact[sp] += 1
                tot_refprot += 1
                hap_seqs_pi.append(ref_cdna)
                continue

            start_ok = (h_cdna[:3] == ref_start_codon) or (h_cdna[:3] == "ATG")
            len_diff = len(h_cdna) - len(ref_cdna)
            is_fs = (len_diff % 3 != 0)
            raw_aa = trans(h_cdna)
            first_stop = raw_aa.find("*")
            has_ptc = (first_stop != -1 and first_stop < len(ref_prot))
            has_stoploss = (ref_has_stop and not is_fs and first_stop == -1)

            if has_spl:
                tot_spl += 1; lof_reasons["SPLICE_LOSS"] += 1
            elif not start_ok:
                tot_sl += 1; lof_reasons[f"START_LOSS({ref_start_codon}>{h_cdna[:3]})"] += 1
            elif is_fs:
                tot_fs += 1; lof_reasons[f"FS(d={len_diff})"] += 1
            elif has_ptc:
                tot_ptc += 1; lof_reasons[f"PTC(aa{first_stop+1}/{len(ref_prot)})"] += 1
            else:
                tot_intact += 1
                sp_intact[sp] += 1
                h_prot = raw_aa[:first_stop] if first_stop != -1 else raw_aa
                if has_stoploss:
                    tot_stoploss += 1
                    ext_aa = trans(h_cdna + dn_dna)
                    es = ext_aa.find("*", len(ref_prot))
                    stoploss_ext[f"+{(es - len(ref_prot)) if es != -1 else 40}aa"] += 1
                if h_prot == ref_prot and not has_stoploss:
                    tot_refprot += 1

            if len(h_cdna) == len(ref_cdna) and not has_spl:
                hap_seqs_pi.append(h_cdna)
                for ci in range(0, len(ref_cdna) - 2, 3):
                    rcod, hcod = ref_cdna[ci : ci + 3], h_cdna[ci : ci + 3]
                    if rcod != hcod and CODON.get(rcod, "X") != CODON.get(hcod, "X"):
                        mis_counter[f"{CODON.get(rcod,'X')}{ci//3+1}{CODON.get(hcod,'X')}"] += 1

        pi_kb = 0.0
        if len(hap_seqs_pi) >= 10 and n_orf_vars > 0:
            ns, L = len(hap_seqs_pi), len(ref_cdna)
            if L > 0:
                het = 0.0
                for j in range(L):
                    c0 = hap_seqs_pi[0][j]
                    if all(s[j] == c0 for s in hap_seqs_pi):
                        continue
                    cnt = Counter(s[j] for s in hap_seqs_pi)
                    het += (1.0 - sum((v / ns) ** 2 for v in cnt.values())) * (ns / (ns - 1))
                pi_kb = (het / L) * 1000.0

        sp_ip = {sp: round(100.0 * sp_intact[sp] / max(1, sp_tot[sp]), 1) for sp in SUPERPOPS}
        out_rows.append({
            "orf_id": o["orf_id"], "orf_type": o["orf_type"], "sym": o["sym"], "ensg": o["ensg"],
            "biotype": o["biotype"], "replicated": o["replicated"], "pmids": o["pmids"],
            "chrom": chrom, "start": o["start"], "end": o["end"], "strand": strand,
            "aa_len": len(ref_prot), "start_codon": ref_start_codon,
            "gtex_som_med": o["gtex_som_med"], "gtex_vit_med": o["gtex_vit_med"],
            "gtex_testis_med": o["gtex_testis_med"], "gtex_som_tis": o["gtex_som_tis"],
            "n_valid_haps": n_valid,
            "pct_intact": round(100.0 * tot_intact / max(1, n_valid), 2),
            "pct_refprot": round(100.0 * tot_refprot / max(1, n_valid), 2),
            "n_del_miss": tot_del_miss, "n_start_loss": tot_sl, "n_fs": tot_fs,
            "n_ptc": tot_ptc, "n_splice_loss": tot_spl, "n_stoploss": tot_stoploss,
            "sv_orf": sv_orf, "pi_kb": round(pi_kb, 3),
            "intact_AFR": sp_ip["AFR"], "intact_AMR": sp_ip["AMR"], "intact_EAS": sp_ip["EAS"],
            "intact_EUR": sp_ip["EUR"], "intact_SAS": sp_ip["SAS"],
            "max_intact_delta": round(max(sp_ip.values()) - min(sp_ip.values()), 1),
            "top_lof": "; ".join(f"{k}({v})" for k, v in lof_reasons.most_common(3)),
            "top_missense": "; ".join(f"{k}({v})" for k, v in mis_counter.most_common(3)),
            "stoploss_ext": "; ".join(f"{k}({v})" for k, v in stoploss_ext.most_common(2)),
            "ref_prot": ref_prot,
        })

    with open(cache_path, "w", newline="") as w:
        wr = csv.DictWriter(w, fieldnames=COLS, delimiter="\t")
        wr.writeheader()
        wr.writerows(out_rows)
    try:
        os.remove(tmp_bed)
    except Exception:
        pass
    print(f"  [DONE] {chrom:5s}: {len(out_rows):4d} ORFs | io={t_io:5.1f}s ({len(variants):4d} vars) | tot={time.time()-t0:5.1f}s", flush=True)
    return out_rows

if __name__ == "__main__":
    t_all = time.time()
    chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    # Schedule smallest chromosomes first for fast feedback + even tail load balancing
    chrom_list = sorted([c for c in chrom_order if c in by_chrom], key=lambda c: len(by_chrom[c]))
    print(f"Genotyping ALL {sum(len(by_chrom[c]) for c in chrom_list)} GENCODE Phase-I Ribo-seq ORFs across {len(chrom_list)} chroms (6 workers)...", flush=True)

    all_rows = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(process_chrom, c, by_chrom[c]): c for c in chrom_list}
        for fut in as_completed(futs):
            c = futs[fut]
            rows = fut.result()
            all_rows.extend(rows)

    chrom_rank = {c: i for i, c in enumerate(chrom_order)}
    all_rows.sort(key=lambda r: (chrom_rank.get(r["chrom"], 99), int(r["start"]), r["orf_id"]))
    with open(OUT_TSV, "w", newline="") as w:
        wr = csv.DictWriter(w, fieldnames=COLS, delimiter="\t")
        wr.writeheader()
        wr.writerows(all_rows)
    n_poly = sum(1 for r in all_rows if float(r["pct_intact"]) < 95.0)
    n_gap20 = sum(1 for r in all_rows if float(r["max_intact_delta"]) >= 20.0)
    print(f"\nALL DONE in {time.time()-t_all:.1f}s: {len(all_rows)} GENCODE Phase-I Ribo-seq ORFs -> {OUT_TSV}")
    print(f"  Polymorphic (<95% intact): {n_poly} | Ancestry gap >=20%: {n_gap20}")
