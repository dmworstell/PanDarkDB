#!/usr/bin/env python3
"""Enrich PanDarkDB HML-2 loci and HML-2 ORF annotations with:
- Authoritative Type 1 (Δ292 / Np9) vs. Type 2 (canonical Env / Rec) classification
- Accurate retrovirology ORF labels (no bogus 'pol-env ORF' — pol has no start codon)
- Both GRCh38 AND T2T-CHM13 coordinates
- Reviewed UniProtKB/Swiss-Prot accessions where present in sprot_human.min.gz
- Artifact-filtered structural spectrum, tandem arrays & multi-copy CNV (Table S5 & Table S7),
  including acrocentric p-arm arrays (13p13, 15p13a/b, 21p13, 22p13), 7p22.1 (1-6 copies),
  1p31.1b (1-4 copies), 8p23.1, and X/Y HML-2 loci.
"""
import csv
import gzip
import json
import pathlib
from collections import Counter, defaultdict

ROOT = pathlib.Path('/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data')
SPROT_PATH = pathlib.Path('/Users/Daniel/Documents/Gemini/HML2_Work/DarkEpi/docs/data/sprot_human.min.gz')
HML2_GRCH38 = pathlib.Path(
    '/Users/Daniel/Documents/HML-2 manuscript work/project/working/loci_table_grch38_coord_fix_20260719/hml2_loci.CORRECTED_grch38.FULL_candidate.v1.tsv'
)
HML2_CHM13 = pathlib.Path(
    '/Users/Daniel/Documents/HML-2 manuscript work/project/working/loci_table_grch38_coord_fix_20260719/hml2_loci.CORRECTED_grch38.v1.tsv'
)
CATALOG_RECL = pathlib.Path(
    '/Users/Daniel/Documents/HML-2 manuscript work/outputs/Analyses/Structural reclassification/catalog_reclassified.tsv'
)
TABLE_S5 = pathlib.Path(
    '/Users/Daniel/Documents/HML-2 manuscript work/project/manuscript/supplement/Table_S5_artifact_filtered_structural_spectrum.tsv'
)
TABLE_S7 = pathlib.Path(
    '/Users/Daniel/Documents/HML-2 manuscript work/project/manuscript/supplement/Table_S7_array_copy_number_distributions.tsv'
)
TABLE_S8 = pathlib.Path(
    '/Users/Daniel/Documents/HML-2 manuscript work/project/manuscript/supplement/Table_S8_artifact_filtered_orf_coding_potential.tsv'
)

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
    'HML-2_19q12': 'ERVK-28, K(C19)',
    'HML-2_22q11.21': 'K101, ERVK-24',
    'HML-2_22q11.23': 'K(C22)',
}

LOCUS_UNIPROT_GENE = {
    'HML-2_1q22': 'ERVK-7',
    'HML-2_1q23.3': 'ERVK-18',
    'HML-2_3q12.3': 'ERVK-5',
    'HML-2_3q27.2': 'ERVK-11',
    'HML-2_5q33.3': 'ERVK-10',
    'HML-2_6q14.1': 'ERVK-9',
    'HML-2_7p22.1': 'ERVK-6',
    'HML-2_8p23.1a': 'ERVK-8',
    'HML-2_10p14': 'ERVK-16',
    'HML-2_11q22.1': 'ERVK-25',
    'HML-2_12q14.1': 'ERVK-21',
    'HML-2_19p12b': 'HERVK_113',
    'HML-2_19q11': 'ERVK-19',
    'HML-2_19q12': 'ERVK-19',
    'HML-2_22q11.21': 'ERVK-24',
}


def load_sprot_map():
    by_gene = defaultdict(list)
    with gzip.open(SPROT_PATH, 'rt') as f:
        for line in f:
            if '\t' not in line:
                continue
            meta, _ = line.split('\t', 1)
            parts = meta.split('|')
            if len(parts) >= 2:
                acc, gene = parts[0], parts[1].upper()
                entry = parts[2] if len(parts) > 2 else ''
                by_gene[gene].append(f'{acc} ({entry})' if entry else acc)
    return by_gene


def main():
    hml2_path = ROOT / 'hml2_322.json'
    teorfs_path = ROOT / 'te_orfs_16013.json.gz'
    ncorfs_path = ROOT / 'ncorfs.json.gz'

    # Keep only original 322 pan-herv records before re-appending curated S5 array/missing loci (idempotent!)
    hml2_raw = [x for x in json.loads(hml2_path.read_text()) if x.get('src') != 'HML2_CURATED_S5']
    teorfs = json.loads(gzip.open(teorfs_path, 'rt').read())
    ncorfs = json.loads(gzip.open(ncorfs_path, 'rt').read())
    sp_map = load_sprot_map()

    # Load GRCh38 & T2T-CHM13 authoritative coordinates
    chm13_by_loc = {}
    chm13_parsed = {}
    with open(HML2_CHM13) as f:
        for line in f:
            p = line.strip().split('\t')
            if len(p) >= 5:
                chm13_by_loc[p[0]] = f'{p[1]}:{int(p[2]):,}-{int(p[3]):,}'
                chm13_parsed[p[0]] = (p[1], int(p[2]), int(p[3]), p[4])

    grch38_loci = []
    grch38_by_loc = {}
    with open(HML2_GRCH38) as f:
        for line in f:
            p = line.strip().split('\t')
            if len(p) >= 5:
                rec = (p[0], p[1], int(p[2]), int(p[3]), p[4])
                grch38_loci.append(rec)
                grch38_by_loc[p[0]] = rec

    # Load Table S7 exact array copy-number distributions
    s7_dist = defaultdict(list)
    with open(TABLE_S7) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row.get('call_status') != 'called' or not row.get('copy_number'):
                continue
            loc_key = 'HML-2_' + row['locus']
            s7_dist[loc_key].append([int(row['copy_number']), int(row['haplotypes'])])
    for k in s7_dist:
        s7_dist[k].sort(key=lambda pair: pair[0])

    # Load Table S5 artifact-filtered structural spectrum & CNV counts
    s5_map = {}
    with open(TABLE_S5) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            loc = row['locus']
            mc = int(row.get('Multi-copy') or 0)
            mx = int(row.get('maximum_retained_copies_per_eligible_haplotype') or 0)
            el = int(row.get('eligible_haplotypes') or 0)
            kn = int(row.get('known_haplotypes') or 0)
            pre = int(row.get('Pre-integration site') or 0)
            sltr = int(row.get('Solo-LTR') or 0)
            delp = int(row.get('Deletion-bearing provirus') or 0)
            rem = int(row.get('LTR-bearing remnant') or 0)
            ifrag = int(row.get('Internal fragment') or 0)
            prv = int(row.get('Provirus') or 0)
            unk = int(row.get('Unknown') or 0)
            na = int(row.get('not_applicable_haplotypes') or 0)
            up = int(row.get('unknown_ploidy_haplotypes') or 0)
            s5_map[loc] = {
                'mc': mc, 'max_cp': mx, 'el': el, 'kn': kn,
                'scope': row.get('label_scope', 'physical_locus'),
                'pre': pre, 'sltr': sltr, 'delp': delp, 'rem': rem, 'ifrag': ifrag, 'prv': prv, 'unk': unk,
                'na': na, 'up': up,
                'obs': row.get('structural_observations', ''),
                'dist': s7_dist.get(loc, []),
            }

    # Load Table S8 artifact-filtered canonical frameshift coding routes + catalog_reclassified per-haplotype routes
    ok_states = {'Intact', 'Intact_FS_End'}
    cat_routes = defaultdict(Counter)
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
                g_ok = row.get('gag') in ok_states
                p_ok = row.get('pro') in ok_states
                po_ok = row.get('pol') in ok_states
                e_ok = row.get('env') in ok_states
                cat_routes[loc]['n'] += 1
                if g_ok: cat_routes[loc]['gag'] += 1
                if g_ok and p_ok: cat_routes[loc]['gag_pro'] += 1
                if g_ok and p_ok and po_ok: cat_routes[loc]['gag_pro_pol'] += 1
                if pt == 'type1' and g_ok and p_ok and po_ok and e_ok: cat_routes[loc]['gag_pro_pol_env'] += 1
                if pt == 'type1' and e_ok: cat_routes[loc]['t1_env'] += 1
                if pt == 'type2' and e_ok: cat_routes[loc]['env'] += 1
                if row.get('rec') in ok_states: cat_routes[loc]['rec'] += 1
                if row.get('np9') in ok_states: cat_routes[loc]['np9'] += 1

    routes_map = {}
    with open(TABLE_S8) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            loc = row['locus']
            pt = row.get('provirus_type', '')
            n = int(row.get('proviral_copy_rows') or 0)
            g = int(row.get('gag_compatible') or 0)
            gp = int(row.get('gag_pro_route_compatible') or 0)
            gpp = int(row.get('gag_pro_pol_route_compatible') or 0)
            env_c = int(row.get('env_compatible') or 0)
            acc_c = int(row.get('accessory_compatible') or 0)
            # For Type 1, Gag-Pro-Pol-Env is true only when Gag-Pro-Pol frameshift route AND Δ292 Env frame are open together
            gppe = min(gpp, env_c) if pt == 'type1' else 0
            if loc in cat_routes and pt == 'type1':
                gppe = min(gpp, cat_routes[loc]['gag_pro_pol_env']) if gpp else 0
            routes_map[loc] = {
                'n': n, 'gag': g, 'gag_pro': gp, 'gag_pro_pol': gpp,
                'gag_pro_pol_env': gppe,
                't1_env': env_c if pt == 'type1' else 0,
                'env': env_c if pt == 'type2' else 0,
                'rec': acc_c if pt == 'type2' else 0,
                'np9': acc_c if pt == 'type1' else 0,
            }
    for loc, cr in cat_routes.items():
        if loc not in routes_map and cr['n'] > 0:
            routes_map[loc] = {
                'n': cr['n'], 'gag': cr['gag'], 'gag_pro': cr['gag_pro'], 'gag_pro_pol': cr['gag_pro_pol'],
                'gag_pro_pol_env': cr['gag_pro_pol_env'], 't1_env': cr['t1_env'], 'env': cr['env'], 'rec': cr['rec'], 'np9': cr['np9'],
            }

    orfs_by_lid = defaultdict(list)
    for o in teorfs:
        orfs_by_lid[o['lid']].append(o)

    def resolve_acc_and_type(loc_name, pt_raw=''):
        c_pt = acc_calls[loc_name]['pt']
        if c_pt:
            pt_label = 'Type 1' if c_pt.most_common(1)[0][0] == 'type1' else 'Type 2'
        elif pt_raw:
            pt_label = 'Type 1' if pt_raw == 'TypeI' else 'Type 2'
        elif 'type1' in loc_name.lower():
            pt_label = 'Type 1'
        elif 'type2' in loc_name.lower():
            pt_label = 'Type 2'
        else:
            pt_label = ''

        acc_gene, acc_status = '', ''
        if pt_label == 'Type 1':
            acc_gene = 'Np9'
            np9_c = acc_calls[loc_name]['np9']
            if np9_c:
                n_int = np9_c.get('Intact', 0) + np9_c.get('Intact_FS_End', 0)
                tot = sum(np9_c.values())
                acc_status = f'Intact ({n_int}/{tot} proviruses)' if n_int else f'{np9_c.most_common(1)[0][0]} ({tot} proviruses)'
        elif pt_label == 'Type 2':
            acc_gene = 'Rec'
            rec_c = acc_calls[loc_name]['rec']
            if rec_c:
                n_int = rec_c.get('Intact', 0) + rec_c.get('Intact_FS_End', 0)
                tot = sum(rec_c.values())
                acc_status = f'Intact ({n_int}/{tot} proviruses)' if n_int else f'{rec_c.most_common(1)[0][0]} ({tot} proviruses)'
        return pt_label, acc_gene, acc_status

    pt_by_lid = {}
    matched_locs = set()
    counts = Counter()
    cnv_attached = 0

    for x in hml2_raw:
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

        loc_name, pt_label, acc_gene, acc_status, alias, chm13, uniprot = '', '', '', '', '', '', ''
        cnv = None

        if best:
            loc_name, pt_raw, _ = best
            matched_locs.add(loc_name)
            alias = KNOWN_ALIASES.get(loc_name, '')
            chm13 = chm13_by_loc.get(loc_name, '')
            up_gene = LOCUS_UNIPROT_GENE.get(loc_name, '')
            if up_gene and up_gene.upper() in sp_map:
                uniprot = '; '.join(sp_map[up_gene.upper()][:3])
            pt_label, acc_gene, acc_status = resolve_acc_and_type(loc_name, pt_raw)
            if loc_name in s5_map:
                cnv = s5_map[loc_name]
                cnv_attached += 1

        l_orfs = orfs_by_lid.get(x['id'], [])
        if not pt_label and l_orfs:
            env_orfs = [o for o in l_orfs if o['ft'] == 'env']
            if env_orfs:
                doms = ';'.join(o.get('dom') or '' for o in env_orfs)
                if 'HERV-K_REC' in doms:
                    pt_label, acc_gene = 'Type 2', 'Rec'
                elif any(k in doms for k in ('RVT_1', 'RVT_thumb', 'RNase_H', 'Integrase_Zn', 'IN_DBD_C')) and ('HERV-K_env' in doms or 'GP41' in doms):
                    pt_label, acc_gene = 'Type 1', 'Np9'

        if x['et'] in ('solo_ltr', 'HML2_SOLO_LTR') and x.get('prv', 0) == 0 and not (cnv and (cnv['prv'] > 0 or cnv['mc'] > 0)):
            pt_label, acc_gene, acc_status = '', '', ''

        x['loc'] = loc_name
        x['alias'] = alias
        x['pt'] = pt_label
        x['acc'] = acc_gene
        x['acc_st'] = acc_status
        x['chm13'] = chm13
        x['up'] = uniprot
        x['cnv'] = cnv
        x['routes'] = routes_map.get(loc_name) if loc_name else None
        if pt_label:
            pt_by_lid[x['id']] = pt_label
            counts[pt_label] += 1
        else:
            counts['Solo-LTR / unclassified'] += 1

    # Add the curated Table S5 HML-2 loci absent from the original 322 (acrocentric arrays 13p13/15p13/21p13/22p13,
    # 8p23.1b/c/d, Yq11.23a/b, Xq11.1/21.33/28a, 19p12c, etc.) so array & CNV variation is COMPLETE!
    added_s5 = 0
    for loc, cnv in sorted(s5_map.items()):
        if loc in matched_locs:
            continue
        g38 = grch38_by_loc.get(loc)
        c13 = chm13_parsed.get(loc)
        chrom, s, e, pt_raw = ('', 0, 0, '')
        if g38:
            _, chrom, s, e, pt_raw = g38
        elif c13:
            chrom, _, _, pt_raw = c13  # CHM13-only (e.g. acrocentric p-arm absent in GRCh38)
        elif 'acro' in loc:
            chrom = 'Acrocentric (13p/15p/21p/22p)'
        elif '8p23.1' in loc:
            chrom = 'chr8'
        elif 'Yq11.23' in loc:
            chrom = 'chrY'

        pt_label, acc_gene, acc_status = resolve_acc_and_type(loc, pt_raw)
        is_unloc = cnv['scope'] != 'physical_locus'
        kn = max(1, cnv['kn'] or cnv['el'] or 1)
        present_haps = cnv['prv'] + cnv['delp'] + cnv['sltr'] + cnv['rem'] + cnv.get('ifrag', 0) + cnv['mc']
        pf = None if is_unloc else round(min(1.0, present_haps / kn), 4)
        et_label = 'tandem_array' if (cnv['mc'] >= 5 or cnv['max_cp'] >= 3) else ('provirus' if (cnv['prv'] + cnv['delp']) > 0 else 'solo_ltr')
        if is_unloc:
            et_label = 'array_bucket'

        hml2_raw.append({
            'id': loc,
            'src': 'HML2_CURATED_S5',
            'et': et_label,
            'c': chrom, 's': s, 'e': e, 'st': '',
            'nh': None if is_unloc else (cnv['el'] or cnv['kn']),
            'np': present_haps,
            'pf': pf,
            **({'unlocalized': 1} if is_unloc else {}),
            'prv': cnv['prv'] + cnv['delp'],
            'sltr': cnv['sltr'],
            'ft': 'none',
            'afr': None, 'eur': None, 'eas': None, 'fst': None, 'gwas': '',
            'loc': loc,
            'alias': KNOWN_ALIASES.get(loc, ''),
            'pt': pt_label,
            'acc': acc_gene,
            'acc_st': acc_status,
            'chm13': chm13_by_loc.get(loc, ''),
            'up': '; '.join(sp_map[LOCUS_UNIPROT_GENE[loc].upper()][:3]) if loc in LOCUS_UNIPROT_GENE and LOCUS_UNIPROT_GENE[loc].upper() in sp_map else '',
            'cnv': cnv,
            'routes': routes_map.get(loc),
        })
        added_s5 += 1

    # Annotate HML-2 Type 1 vs. Type 2 env frames accurately (no bogus 'pol-env ORF')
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
                o['env_cls'] = (
                    'Type 1 Δ292 non-canonical frame (no Env start/signal peptide; no start codon at pol — Np9-type)'
                    if has_pol else
                    'Type 1 Δ292 partial env frame (lacks canonical Env start/signal peptide — Np9-type)'
                )
            elif pt == 'Type 2' or 'HERV-K_REC' in dom:
                o['pt'] = 'Type 2'
                o['env_cls'] = 'Type 2 canonical Env (retains Env start/signal peptide & Rec exon 1)'

    for x in ncorfs:
        sym = (x.get('sym') or '').upper()
        if sym in sp_map:
            x['up'] = '; '.join(sp_map[sym][:2])

    hml2_path.write_text(json.dumps(hml2_raw, separators=(',', ':')))
    with gzip.open(teorfs_path, 'wt') as gz:
        gz.write(json.dumps(teorfs, separators=(',', ':')))
    with gzip.open(ncorfs_path, 'wt') as gz:
        gz.write(json.dumps(ncorfs, separators=(',', ':')))

    mc_total = sum(1 for x in hml2_raw if x.get('cnv') and (x['cnv']['mc'] > 0 or x['cnv']['max_cp'] > 1))
    print(f'HML-2 catalog total={len(hml2_raw)} (added {added_s5} curated S5 array/CNV loci); S5 attached={cnv_attached + added_s5}; multi-copy/array loci={mc_total}')
    for loc in ('HML-2_7p22.1', 'HML-2_1p31.1b', 'HML-2_21p13', 'HML-2_15p13a', 'HML-2_12q24.33'):
        rec = next((x for x in hml2_raw if x.get('loc') == loc), None)
        if rec:
            print(f"  {loc}: mc={rec['cnv']['mc']}/{rec['cnv']['el']} max_cp={rec['cnv']['max_cp']} dist={rec['cnv']['dist']} chm13={rec['chm13']}")


if __name__ == '__main__':
    main()
