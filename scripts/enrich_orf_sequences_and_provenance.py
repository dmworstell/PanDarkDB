#!/usr/bin/env python3
"""Enrich PanDarkDB ncorfs.json.gz with exact spliced CDS exon coordinates (exons),
Ensembl transcript IDs (tx), source Ribo-seq study PMIDs (pmids), clear provenance (origin),
and fill missing AA sequences & coordinates for the 24 GBM RT-inducible dark matter ORFs.
"""
import csv
import gzip
import json
import pathlib

PANDARK_DATA = pathlib.Path('/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data')
SCRATCH = pathlib.Path('/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch')
RIBO_BED = SCRATCH / 'dm6/Ribo-seq_ORFs.bed'
NONRIBO_JSON = SCRATCH / 'dm6/resolved_nonribo_orfs.json'
AIM_A1_TSV = SCRATCH / 'pancancer_hprc/final_verified_aim_a1_hprc_orfs.tsv'
SPROT_PATH = pathlib.Path('/Users/Daniel/Documents/Gemini/HML2_Work/DarkEpi/docs/data/sprot_human.min.gz')

JET_COORDS = {
    'THE1A->ALDH1A2_48aa': ('chr15', 58260199, 58274268, '+', 'GRCh38 · TE-initiated chimeric exon (THE1A -> ALDH1A2)'),
    'THE1B->ENSG00000258077_63aa': ('chr12', 75659176, 75662542, '-', 'GRCh38 · TE-initiated chimeric exon (THE1B -> ENSG00000258077)'),
    'THE1B_chr2_113M_31aa': ('chr2', 113052987, 113054183, '-', 'GRCh38 · Radiation-induced THE1B locus'),
    'HERV9NC->ENSG00000298500_63aa': ('chr4', 102235823, 102244635, '+', 'GRCh38 · TE-initiated chimeric exon (HERV9NC -> ENSG00000298500)'),
}


def main():
    nc_path = PANDARK_DATA / 'ncorfs.json.gz'
    ncorfs = json.loads(gzip.open(nc_path, 'rt').read())

    # 1. Load Ribo-seq BED12 (exons, tx, pmids, prot)
    ribo_map = {}
    with open(RIBO_BED) as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) < 26:
                continue
            oid = p[3]
            cstart = int(p[1])
            bsizes = [int(x) for x in p[10].rstrip(',').split(',') if x]
            bstarts = [int(x) for x in p[11].rstrip(',').split(',') if x]
            exons = [[cstart + bs + 1, cstart + bs + sz] for bs, sz in zip(bstarts, bsizes)]
            tx_first = (p[22].split(',')[0] if p[22] else '').strip()
            ribo_map[oid] = {
                'c': p[0], 's': exons[0][0], 'e': exons[-1][1], 'st': p[5],
                'exons': exons, 'seq': p[21], 'tx': tx_first, 'ensg': p[17].split('.')[0],
                'pmids': p[25] if p[25] != 'none' else '',
            }

    # 2. Load resolved_nonribo_orfs.json
    nonribo_map = {}
    for rec in json.loads(NONRIBO_JSON.read_text()):
        exons = [[int(a), int(b)] for a, b in rec.get('orf_exons', [])]
        nonribo_map[rec['orf_id']] = {
            'c': rec['chrom'],
            's': min(a for a, _ in exons) if exons else 0,
            'e': max(b for _, b in exons) if exons else 0,
            'st': rec['strand'],
            'exons': exons,
            'seq': rec.get('prot', ''),
            'ensg': (rec.get('ensg') or '').split('.')[0],
            'tx': rec['orf_id'].split('_')[0] if rec['orf_id'].startswith('ENST') else '',
        }

    # 3. Load Aim (a) HPRC non-ref tx_id & exact edits
    a1_tx = {}
    with open(AIM_A1_TSV) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            a1_tx[(row['sym'].upper(), int(row['hprc_orf_aa']))] = {
                'tx': row.get('tx_id', ''),
                'ensg': (row.get('ensg') or '').split('.')[0],
                'edits': row.get('sample_edits', ''),
                'seq': row.get('hprc_orf_seq', ''),
            }

    # 4. Fill exons, tx, pmids, origin, and missing seq/coords
    n_exons, n_seq, n_tx = 0, 0, 0
    for x in ncorfs:
        oid = x['id']
        if oid in ribo_map:
            rm = ribo_map[oid]
            x['exons'] = rm['exons']
            x['tx'] = rm['tx']
            if rm['pmids']:
                x['pmids'] = rm['pmids']
            if not x.get('seq') and rm['seq']:
                x['seq'] = rm['seq']
            if not x.get('s') and rm['s']:
                x['s'], x['e'] = rm['s'], rm['e']
            if not x.get('ensg') and rm['ensg']:
                x['ensg'] = rm['ensg']
        elif oid in nonribo_map:
            nm = nonribo_map[oid]
            x['exons'] = nm['exons']
            x['tx'] = nm['tx']
            if not x.get('seq') and nm['seq']:
                x['seq'] = nm['seq']
            if not x.get('s') and nm['s']:
                x['s'], x['e'] = nm['s'], nm['e']
            if not x.get('ensg') and nm['ensg']:
                x['ensg'] = nm['ensg']
        elif oid in JET_COORDS:
            c, s, e, st, orig = JET_COORDS[oid]
            x['c'], x['s'], x['e'], x['st'] = c, s, e, st
            x['origin'] = orig

        a1 = a1_tx.get((x['sym'].upper(), int(x.get('aa') or 0)))
        if a1:
            if a1['tx'] and not x.get('tx'):
                x['tx'] = a1['tx']
            if a1['ensg'] and not x.get('ensg'):
                x['ensg'] = a1['ensg']
            if a1['seq'] and not x.get('seq'):
                x['seq'] = a1['seq']

        # Human provenance string ("where it's from")
        if not x.get('origin'):
            tr = x.get('track', '')
            if tr.startswith('Aim (a)'):
                x['origin'] = 'HPRC Release 2 phased assemblies · non-reference ORF (absent or disrupted in GRCh38)'
            elif tr.startswith('RT-Inducible'):
                x['origin'] = 'GRCh38 · GBM radiation-inducible dark-genome ORF'
            elif 'nuORFdb' in tr:
                x['origin'] = 'GRCh38 · nuORFdb Ribo-seq catalog (Ouspenskaia et al.)'
            else:
                pm = f" ({x['pmids'].split(',')[0]})" if x.get('pmids') else ''
                x['origin'] = f'GRCh38 · GENCODE Phase-I Ribo-seq{pm}'

        if x.get('exons'):
            n_exons += 1
        if x.get('seq'):
            n_seq += 1
        if x.get('tx'):
            n_tx += 1

    with gzip.open(nc_path, 'wt') as gz:
        gz.write(json.dumps(ncorfs, separators=(',', ':')))

    size_kb = nc_path.stat().st_size / 1024
    print(f'ncorfs.json.gz enriched ({len(ncorfs)} total, {size_kb:.1f} KB): with seq={n_seq}, with exons={n_exons}, with tx={n_tx}')


if __name__ == '__main__':
    main()
