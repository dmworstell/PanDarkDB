#!/usr/bin/env python3
"""Enrich PanDarkDB HML-2 loci and HML-2 ORF annotations with authoritative Type 1 (Δ292 / Np9)
vs. Type 2 (canonical Env / Rec) classification and canonical Subramanian/K-series aliases.

Sources:
- GRCh38 curated HML-2 coordinates & TypeI/TypeII classification:
  hml2_loci.CORRECTED_grch38.FULL_candidate.v1.tsv
- Accessory ORF (Rec vs. Np9) integrity calls:
  catalog_reclassified.tsv (primary_record proviral calls)
- Pfam domain fallback for non-reference HPRC R2+R3 HML-2 proviruses (HERV-K_REC presence vs.
  in-frame Δ292 Pol-Env fusion lacking HERV-K_REC).
"""
import csv
import gzip
import json
import pathlib
from collections import Counter, defaultdict

ROOT = pathlib.Path('/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data')
HML2_COORD = pathlib.Path(
    '/Users/Daniel/Documents/HML-2 manuscript work/project/working/loci_table_grch38_coord_fix_20260719/hml2_loci.CORRECTED_grch38.FULL_candidate.v1.tsv'
)
CATALOG_RECL = pathlib.Path(
    '/Users/Daniel/Documents/HML-2 manuscript work/outputs/Analyses/Structural reclassification/catalog_reclassified.tsv'
)

# Well-known literature aliases (Subramanian et al. 2011 / HGNC ERVK / K-series)
KNOWN_ALIASES = {
    'HML-2_1q22': 'K102, ERVK-7',
    'HML-2_1q23.3': 'K110, K18, ERVK-18',
    'HML-2_1p31.1b': 'K4, ERVK-4',
    'HML-2_3q12.3': 'K(II), ERVK-5',
    'HML-2_3q27.2': 'K50b, ERVK-11',
    'HML-2_5q33.3': 'K107, K10, ERVK-10',
    'HML-2_6q14.1': 'K109, ERVK-9',
    'HML-2_7p22.1': 'K108, ERVK-6',
    'HML-2_8p23.1a': 'K115, ERVK-8',
    'HML-2_10p14': 'K(C14), ERVK-16',
    'HML-2_11q22.1': 'K(C11a), ERVK-25',
    'HML-2_11q23.3': 'K(C11b), ERVK-20',
    'HML-2_12q14.1': 'K(C12), ERVK-21',
    'HML-2_19p12b': 'K113, HERV-K113',
    'HML-2_19q11': 'K(C19), ERVK-19',
    'HML-2_19q12': 'ERVK-28',
    'HML-2_22q11.21': 'K101, ERVK-24',
    'HML-2_22q11.23': 'K(C22)',
}


def main():
    hml2_path = ROOT / 'hml2_322.json'
    teorfs_path = ROOT / 'te_orfs_16013.json.gz'

    hml2 = json.loads(hml2_path.read_text())
    teorfs = json.loads(gzip.open(teorfs_path, 'rt').read())

    # 1. Load GRCh38 authoritative HML-2 intervals & TypeI/TypeII
    grch38_loci = []
    with open(HML2_COORD) as f:
        for line in f:
            p = line.strip().split('\t')
            if len(p) >= 5:
                grch38_loci.append((p[0], p[1], int(p[2]), int(p[3]), p[4]))

    # 2. Load Rec / Np9 primary-record calls from catalog_reclassified.tsv
    acc_calls = defaultdict(lambda: {'rec': Counter(), 'np9': Counter(), 'pt': Counter()})
    with open(CATALOG_RECL) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row.get('record_relationship') != 'primary_record':
                continue
            loc = row['Locus']
            pt = row.get('provirus_type') or ''
            if pt and pt != 'NA':
                acc_calls[loc]['pt'][pt] += 1
            if row.get('Structure') == 'Provirus':
                for g in ('rec', 'np9'):
                    v = row.get(g) or ''
                    if v and v != 'NA':
                        acc_calls[loc][g][v] += 1

    # Index TE ORFs by locus ID for domain-level fallback
    orfs_by_lid = defaultdict(list)
    for o in teorfs:
        orfs_by_lid[o['lid']].append(o)

    # 3. Enrich every hml2_322 record
    pt_by_lid = {}
    counts = Counter()
    for x in hml2:
        # Match against curated GRCh38 HML-2 loci (strict overlap for provirus/solo, <=12kb for empty insertion points)
        best = None
        best_dist = 10**9
        max_dist = 12000 if x['et'] == 'empty_site' else 2500
        for loc, c, s, e, pt_raw in grch38_loci:
            if c != x['c']:
                continue
            ov = min(x['e'], e) - max(x['s'], s)
            dist = 0 if ov >= 0 else min(abs(x['s'] - e), abs(s - x['e']))
            if dist <= max_dist and dist < best_dist:
                best_dist = dist
                best = (loc, pt_raw, dist)

        loc_name = ''
        pt_label = ''
        acc_gene = ''
        acc_status = ''
        alias = ''

        if best:
            loc_name, pt_raw, _ = best
            alias = KNOWN_ALIASES.get(loc_name, '')
            # Prefer catalog_reclassified provirus_type if present, else GRCh38 table
            c_pt = acc_calls[loc_name]['pt']
            if c_pt:
                top_pt = c_pt.most_common(1)[0][0]
                pt_label = 'Type 1' if top_pt == 'type1' else 'Type 2'
            else:
                pt_label = 'Type 1' if pt_raw == 'TypeI' else 'Type 2'

            if pt_label == 'Type 1':
                acc_gene = 'Np9'
                np9_c = acc_calls[loc_name]['np9']
                if np9_c:
                    n_int = np9_c.get('Intact', 0) + np9_c.get('Intact_FS_End', 0)
                    tot = sum(np9_c.values())
                    acc_status = f'Intact ({n_int}/{tot} proviruses)' if n_int else f'{np9_c.most_common(1)[0][0]} ({tot} proviruses)'
            else:
                acc_gene = 'Rec'
                rec_c = acc_calls[loc_name]['rec']
                if rec_c:
                    n_int = rec_c.get('Intact', 0) + rec_c.get('Intact_FS_End', 0)
                    tot = sum(rec_c.values())
                    acc_status = f'Intact ({n_int}/{tot} proviruses)' if n_int else f'{rec_c.most_common(1)[0][0]} ({tot} proviruses)'

        # Domain-based fallback for non-reference/uncataloged HML-2 proviruses & empty sites with internal ORFs
        l_orfs = orfs_by_lid.get(x['id'], [])
        if not pt_label and l_orfs:
            env_orfs = [o for o in l_orfs if o['ft'] == 'env']
            if env_orfs:
                doms = ';'.join(o.get('dom') or '' for o in env_orfs)
                if 'HERV-K_REC' in doms:
                    pt_label = 'Type 2'
                    acc_gene = 'Rec'
                elif any(k in doms for k in ('RVT_1', 'RVT_thumb', 'RNase_H', 'Integrase_Zn', 'IN_DBD_C')) and ('HERV-K_env' in doms or 'GP41' in doms):
                    pt_label = 'Type 1'
                    acc_gene = 'Np9'

        # Solo-LTRs have no internal pol-env boundary; keep pt only if it actually has provirus copies
        if x['et'] in ('solo_ltr', 'HML2_SOLO_LTR') and x.get('prv', 0) == 0:
            pt_label = ''
            acc_gene = ''
            acc_status = ''

        x['loc'] = loc_name
        x['alias'] = alias
        x['pt'] = pt_label       # 'Type 1' | 'Type 2' | ''
        x['acc'] = acc_gene      # 'Np9' | 'Rec' | ''
        x['acc_st'] = acc_status
        if pt_label:
            pt_by_lid[x['id']] = pt_label
            counts[pt_label] += 1
        else:
            counts['Solo-LTR / unclassified'] += 1

    # 4. Annotate Type 1 vs. Type 2 distinction directly on HML-2 env ORFs in te_orfs_16013.json.gz
    # Type 1 proviruses carry Δ292 at the pol-env junction: removes canonical Env signal peptide (HERV-K_REC)
    # and can create an in-frame Pol-Env fusion ORF rather than canonical Type 2 Env!
    t1_env_fixed = 0
    t2_env_tagged = 0
    for o in teorfs:
        if o.get('sub') != 'HML-2':
            continue
        pt = pt_by_lid.get(o['lid'], '')
        dom = o.get('dom') or ''
        if not pt and o['ft'] == 'env':
            if 'HERV-K_REC' in dom:
                pt = 'Type 2'
            elif any(k in dom for k in ('RVT_1', 'RNase_H', 'IN_DBD_C')) and ('HERV-K_env' in dom or 'GP41' in dom):
                pt = 'Type 1'
        if pt:
            o['pt'] = pt
        if o['ft'] == 'env':
            has_pol = any(k in dom for k in ('RVT_1', 'RVT_thumb', 'RNase_H', 'Integrase_Zn', 'rve', 'IN_DBD_C'))
            if pt == 'Type 1' or (has_pol and 'HERV-K_REC' not in dom):
                o['pt'] = 'Type 1'
                o['env_cls'] = 'Type 1 Δ292 pol–env fusion (lacks canonical Env signal peptide / Rec)' if has_pol else 'Type 1 Δ292 env frame (lacks canonical signal peptide / Rec)'
                t1_env_fixed += 1
            elif pt == 'Type 2' or 'HERV-K_REC' in dom:
                o['pt'] = 'Type 2'
                o['env_cls'] = 'Type 2 canonical Env (includes signal peptide / Rec exon 1)'
                t2_env_tagged += 1

    hml2_path.write_text(json.dumps(hml2, separators=(',', ':')))
    with gzip.open(teorfs_path, 'wt') as gz:
        gz.write(json.dumps(teorfs, separators=(',', ':')))

    print('HML-2 provirus types:', dict(counts))
    print(f'HML-2 env ORFs annotated: Type 1 Δ292={t1_env_fixed}, Type 2 canonical={t2_env_tagged}')
    # Print verification samples
    for target in ('HML-2_1q22', 'HML-2_7p22.1', 'HML-2_19p12b', 'HML-2_19p12e', 'HML-2_11q22.1', 'HML-2_22q11.21', 'HML-2_3q27.2'):
        hits = [x for x in hml2 if x.get('loc') == target]
        for h in hits:
            eo = [o for o in orfs_by_lid.get(h['id'], []) if o['ft'] == 'env']
            print(f"  {target} -> {h['id']} ({h['alias']}) | {h['pt']} | {h['acc']}: {h['acc_st']} | env_cls={[e.get('env_cls') for e in eo]}")


if __name__ == '__main__':
    main()
