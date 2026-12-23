#!/usr/bin/env python3
"""
Precompute the Vertebrate Modelability Atlas across all 3.63M verified GRCh38 ClinVar coding variants.

Joins:
  - /home/antigravity/clinvar-conserved-db/out/clinvar_conserved.sqlite
  - data/orthology_3sp/g_*.json + data/orthology_groups/grp_*.json (1:1:1 vs 1:1:2 ohnolog vs paralog family)
  - data/gnomad/g_*.json (pLI, LOEUF / oe_lof_upper, mis_z)
  - data/zf_cds/cds_*.json.gz (real GRCz12tu coding-sequence SpCas9 NGG/CCN PAM reachability around zf_pos)

Outputs:
  - data/modelability_atlas_summary.json       (headline quotable numbers for UI & manuscript)
  - data/modelability_atlas_genes.csv.gz       (downloadable per-gene atlas table)
"""

import csv
import gzip
import json
import pathlib
import sqlite3
import time
from collections import defaultdict

APP_ROOT = pathlib.Path('/home/antigravity/daniomarrvel')
DATA_DIR = APP_ROOT / 'data'
SQLITE_PATH = pathlib.Path('/home/antigravity/clinvar-conserved-db/out/clinvar_conserved.sqlite')
OUT_SUMMARY = DATA_DIR / 'modelability_atlas_summary.json'
OUT_GENES_CSV = DATA_DIR / 'modelability_atlas_genes.csv.gz'


def load_gnomad():
    out = {}
    for p in sorted((DATA_DIR / 'gnomad').glob('g_*.json')):
        d = json.loads(p.read_text())
        for k, v in d.items():
            out[k.lower()] = {
                'pLI': v.get('pLI'),
                'loeuf': v.get('oe_lof_upper'),
                'mis_z': v.get('mis_z'),
            }
    return out


def load_orthology_classes():
    groups = {}
    for p in sorted((DATA_DIR / 'orthology_groups').glob('grp_*.json')):
        d = json.loads(p.read_text())
        for gid, g in d.items():
            cnt = g.get('cnt') or [0, 0, 0]
            h_n, m_n, z_n = (cnt + [0, 0, 0])[:3]
            if g.get('type') == 'strict_one_human_one_mouse' and z_n == 1:
                cls = '1:1:1'
            elif g.get('type') == 'strict_one_human_one_mouse' and z_n == 2:
                cls = '1:1:2_ohnolog'
            elif g.get('type') == 'documented_paralog_family':
                cls = 'paralog_family'
            else:
                cls = f'{h_n}:{m_n}:{z_n}'
            groups[gid] = {'class': cls, 'zf_count': z_n, 'mm_count': m_n}

    out = {}
    for p in sorted((DATA_DIR / 'orthology_3sp').glob('g_*.json')):
        d = json.loads(p.read_text())
        for k, v in d.items():
            gid = v.get('groupId') or ''
            gi = groups.get(gid)
            if gi:
                out[k.lower()] = gi
            elif v.get('zfSupported') and v.get('mmSupported'):
                out[k.lower()] = {'class': 'supported_other', 'zf_count': 1, 'mm_count': 1}
            elif v.get('mmSupported'):
                out[k.lower()] = {'class': 'mouse_only', 'zf_count': 0, 'mm_count': 1}
            else:
                out[k.lower()] = {'class': 'unmapped', 'zf_count': 0, 'mm_count': 0}
    return out


def load_zf_cds_pam_mask():
    """
    For each canonical GRCz12tu zebrafish CDS, record a bytearray indicating whether each
    1-based amino-acid position has an SpCas9 NGG (+ strand) or CCN (- strand) PAM within +/- 20 nt
    in the coding sequence (fast proxy for BE/PE/HDR coding-window reachability).
    """
    cds_len = {}
    pam_sites = {}
    for p in sorted((DATA_DIR / 'zf_cds').glob('cds_*.json.gz')):
        with gzip.open(p, 'rt', encoding='utf-8') as fh:
            d = json.load(fh)
        for sym, rec in d.items():
            seq = (rec.get('s') or '').upper()
            if len(seq) < 30:
                continue
            key = sym.lower()
            cds_len[key] = len(seq)
            hits = []
            # Record sorted 0-based nt indices of GG (plus strand NGG) or CC (minus strand CCN)
            n = len(seq)
            for i in range(n - 2):
                b1, b2 = seq[i + 1], seq[i + 2]
                if b1 == 'G' and b2 == 'G':
                    hits.append(i)
                elif seq[i] == 'C' and b1 == 'C':
                    hits.append(i)
            pam_sites[key] = hits
    return cds_len, pam_sites


def load_mm_cds_pam_mask():
    """
    Parse NCBI RefSeq GRCm39 cds_from_genomic.fna.gz, keep longest CDS per mouse gene symbol,
    and record sorted 0-based nt indices of NGG (+ strand) / CCN (- strand) PAMs.
    """
    import re
    best_seq = {}
    gene_re = re.compile(r'\[gene=([^\]]+)\]')
    fna_path = pathlib.Path('/home/antigravity/clinvar-conserved-db/raw/mouse_grcm39_cds.fna.gz')
    cur_gene = None
    chunks = []
    def flush():
        if cur_gene and chunks:
            s = ''.join(chunks).upper()
            prev = best_seq.get(cur_gene)
            if prev is None or len(s) > len(prev):
                best_seq[cur_gene] = s
    with gzip.open(fna_path, 'rt', encoding='utf-8') as fh:
        for line in fh:
            if line.startswith('>'):
                flush()
                m = gene_re.search(line)
                cur_gene = m.group(1).lower() if m else None
                chunks = []
            elif cur_gene:
                chunks.append(line.strip())
    flush()
    pam_sites = {}
    for gkey, seq in best_seq.items():
        if len(seq) < 30:
            continue
        hits = []
        n = len(seq)
        for i in range(n - 2):
            b1, b2 = seq[i + 1], seq[i + 2]
            if b1 == 'G' and b2 == 'G':
                hits.append(i)
            elif seq[i] == 'C' and b1 == 'C':
                hits.append(i)
        pam_sites[gkey] = hits
    return pam_sites


def has_pam_within(hits, nt_pos, window=20):
    if not hits:
        return False
    # Binary search
    lo, hi = 0, len(hits) - 1
    target_lo = nt_pos - window
    target_hi = nt_pos + window
    while lo <= hi:
        mid = (lo + hi) // 2
        val = hits[mid]
        if target_lo <= val <= target_hi:
            return True
        if val < target_lo:
            lo = mid + 1
        else:
            hi = mid - 1
    return False


def main():
    t0 = time.time()
    print('Loading gnomAD constraint...')
    gnomad = load_gnomad()
    print(f'  {len(gnomad):,} genes')

    print('Loading 3-species orthology & gene groups...')
    ortho = load_orthology_classes()
    print(f'  {len(ortho):,} genes')

    print('Indexing GRCz12tu zebrafish CDS PAM windows...')
    cds_len, pam_sites = load_zf_cds_pam_mask()
    print(f'  {len(pam_sites):,} zebrafish CDS indexed ({time.time() - t0:.1f}s)')

    print('Indexing GRCm39 mouse CDS PAM windows...')
    mm_pam_sites = load_mm_cds_pam_mask()
    print(f'  {len(mm_pam_sites):,} mouse CDS indexed ({time.time() - t0:.1f}s)')

    def make_bucket():
        return {
            'total': 0,
            'mm_exact': 0,
            'mm_exact_pam20': 0,
            'zf_exact': 0,
            'both_exact': 0,
            'zf_exact_pam20': 0,
            'zf_exact_1to1': 0,
            'zf_exact_1to1_pam20': 0,
            'zf_exact_ohnolog': 0,
            'zf_exact_lof_intol': 0,
        }

    # Subsets: missense_vus, missense_plp, missense_blb, missense_all, all_coding
    buckets = {
        'missense_vus': make_bucket(),
        'missense_plp': make_bucket(),
        'missense_blb': make_bucket(),
        'missense_all': make_bucket(),
        'all_coding': make_bucket(),
    }

    by_ortho_vus = defaultdict(lambda: {'n': 0, 'zf_exact': 0, 'zf_exact_pam20': 0})

    # Per-gene aggregates for downloadable CSV
    genes = defaultdict(lambda: {
        'miss_total': 0, 'miss_vus': 0, 'miss_plp': 0,
        'mm_exact_miss': 0, 'mm_pam_miss': 0, 'zf_exact_miss': 0, 'zf_pam_miss': 0,
        'plp_zf_exact': 0, 'plp_mm_exact': 0,
        'zf_sym': '', 'mm_sym': '',
    })

    # Cache PAM check per (sym, pos) to keep scan blazing fast
    pam_cache = {}
    mm_pam_cache = {}

    con = sqlite3.connect(str(SQLITE_PATH))
    cur = con.cursor()
    cur.execute(
        'SELECT gene, var_type, clin_cat, mm_sym, mm_pos, mm_exact, zf_sym, zf_pos, zf_exact FROM variants'
    )

    n_rows = 0
    for gene, var_type, clin_cat, mm_sym, mm_pos, mm_exact, zf_sym, zf_pos, zf_exact in cur:
        n_rows += 1
        gkey = (gene or '').lower()
        oi = ortho.get(gkey)
        oclass = oi['class'] if oi else 'unmapped'
        is_1to1 = oclass == '1:1:1'
        is_ohno = oclass == '1:1:2_ohnolog'
        gn = gnomad.get(gkey)
        is_lof_intol = bool(gn and ((gn['pLI'] is not None and gn['pLI'] >= 0.9) or (gn['loeuf'] is not None and gn['loeuf'] < 0.6)))

        mm_has_pam = False
        if mm_exact and mm_sym and mm_pos:
            mk = mm_sym.lower()
            mck = (mk, mm_pos)
            mm_has_pam = mm_pam_cache.get(mck)
            if mm_has_pam is None:
                mhits = mm_pam_sites.get(mk)
                mm_has_pam = has_pam_within(mhits, (mm_pos - 1) * 3, 20) if mhits else False
                if len(mm_pam_cache) < 600000:
                    mm_pam_cache[mck] = mm_has_pam

        has_pam = False
        if zf_exact and zf_sym and zf_pos:
            zk = zf_sym.lower()
            ck = (zk, zf_pos)
            has_pam = pam_cache.get(ck)
            if has_pam is None:
                hits = pam_sites.get(zk)
                has_pam = has_pam_within(hits, (zf_pos - 1) * 3, 20) if hits else False
                if len(pam_cache) < 600000:
                    pam_cache[ck] = has_pam

        def add_to(b):
            b['total'] += 1
            if mm_exact:
                b['mm_exact'] += 1
                if mm_has_pam:
                    b['mm_exact_pam20'] += 1
            if zf_exact:
                b['zf_exact'] += 1
                if has_pam:
                    b['zf_exact_pam20'] += 1
                if is_1to1:
                    b['zf_exact_1to1'] += 1
                    if has_pam:
                        b['zf_exact_1to1_pam20'] += 1
                if is_ohno:
                    b['zf_exact_ohnolog'] += 1
                if is_lof_intol:
                    b['zf_exact_lof_intol'] += 1
            if mm_exact and zf_exact:
                b['both_exact'] += 1

        add_to(buckets['all_coding'])

        gd = genes[gene]
        if zf_sym and not gd['zf_sym']:
            gd['zf_sym'] = zf_sym
        if mm_sym and not gd['mm_sym']:
            gd['mm_sym'] = mm_sym

        if var_type == 'missense':
            add_to(buckets['missense_all'])
            gd['miss_total'] += 1
            if mm_exact:
                gd['mm_exact_miss'] += 1
                if mm_has_pam:
                    gd['mm_pam_miss'] += 1
            if zf_exact:
                gd['zf_exact_miss'] += 1
                if has_pam:
                    gd['zf_pam_miss'] += 1
            if clin_cat == 'Uncertain significance (VUS)':
                add_to(buckets['missense_vus'])
                gd['miss_vus'] += 1
                ob = by_ortho_vus[oclass]
                ob['n'] += 1
                if zf_exact:
                    ob['zf_exact'] += 1
                    if has_pam:
                        ob['zf_exact_pam20'] += 1
            elif clin_cat in ('Pathogenic', 'Likely pathogenic'):
                add_to(buckets['missense_plp'])
                gd['miss_plp'] += 1
                if zf_exact:
                    gd['plp_zf_exact'] += 1
                if mm_exact:
                    gd['plp_mm_exact'] += 1
            elif clin_cat in ('Benign', 'Likely benign'):
                add_to(buckets['missense_blb'])

        if n_rows % 500000 == 0:
            print(f'  scanned {n_rows:,} variants ({time.time() - t0:.1f}s)')

    con.close()

    def pct(num, den):
        return round((num / den) * 100, 2) if den else 0.0

    def finalize_bucket(b):
        t = b['total']
        return {
            'total': t,
            'mm_exact_n': b['mm_exact'],
            'mm_exact_pct': pct(b['mm_exact'], t),
            'mm_tractable_pam20_n': b['mm_exact_pam20'],
            'mm_tractable_pam20_pct': pct(b['mm_exact_pam20'], t),
            'zf_exact_n': b['zf_exact'],
            'zf_exact_pct': pct(b['zf_exact'], t),
            'both_exact_n': b['both_exact'],
            'both_exact_pct': pct(b['both_exact'], t),
            'zf_tractable_pam20_n': b['zf_exact_pam20'],
            'zf_tractable_pam20_pct': pct(b['zf_exact_pam20'], t),
            'zf_strict_1to1_n': b['zf_exact_1to1'],
            'zf_strict_1to1_pct': pct(b['zf_exact_1to1'], t),
            'zf_strict_1to1_pam20_n': b['zf_exact_1to1_pam20'],
            'zf_strict_1to1_pam20_pct': pct(b['zf_exact_1to1_pam20'], t),
            'zf_exact_ohnolog_n': b['zf_exact_ohnolog'],
            'zf_exact_ohnolog_pct': pct(b['zf_exact_ohnolog'], t),
            'zf_exact_lof_intol_n': b['zf_exact_lof_intol'],
            'zf_exact_lof_intol_pct': pct(b['zf_exact_lof_intol'], t),
        }

    final_buckets = {k: finalize_bucket(v) for k, v in buckets.items()}
    vus = final_buckets['missense_vus']
    plp = final_buckets['missense_plp']

    summary = {
        'builtAt': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'elapsedSec': round(time.time() - t0, 1),
        'totalVariantsScanned': n_rows,
        'totalGenes': len(genes),
        'headline': (
            f"Of {vus['total']:,} ClinVar missense VUS, {vus['mm_exact_pct']}% are exactly conserved in mouse (GRCm39; "
            f"{vus['mm_tractable_pam20_pct']}% [{vus['mm_tractable_pam20_n']:,}] with SpCas9 NGG/CCN PAM ±20 nt in coding DNA) "
            f"and {vus['zf_exact_pct']}% in zebrafish (GRCz12tu; {vus['zf_tractable_pam20_pct']}% [{vus['zf_tractable_pam20_n']:,}] "
            f"with PAM ±20 nt, and {vus['zf_strict_1to1_pam20_pct']}% [{vus['zf_strict_1to1_pam20_n']:,}] additionally in a clean 1:1:1 ortholog). "
            f"Among P/LP missense variants ({plp['total']:,}), {plp['mm_tractable_pam20_pct']}% in mouse and {plp['zf_tractable_pam20_pct']}% in zebrafish are conserved + PAM-reachable."
        ),
        'note': 'PAM reachability is measured apples-to-apples on canonical GRCm39 mouse and GRCz12tu zebrafish coding sequences (±20 nt of target codon nt1; intronic flanks may add additional PAM sites near splice boundaries).',
        'subsets': final_buckets,
        'missenseVusByOrthology': {
            k: {
                'total': v['n'],
                'zf_exact_pct': pct(v['zf_exact'], v['n']),
                'zf_tractable_pam20_pct': pct(v['zf_exact_pam20'], v['n']),
            }
            for k, v in sorted(by_ortho_vus.items(), key=lambda kv: -kv[1]['n'])
        },
    }

    OUT_SUMMARY.write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(f'Wrote {OUT_SUMMARY} ({OUT_SUMMARY.stat().st_size:,} bytes)')

    with gzip.open(OUT_GENES_CSV, 'wt', newline='', encoding='utf-8') as gz:
        w = csv.writer(gz)
        w.writerow([
            'gene', 'orthology_class', 'gnomad_pLI', 'gnomad_LOEUF', 'lof_intolerant',
            'zf_symbol', 'zf_cds_bp', 'mm_symbol',
            'missense_total', 'missense_vus', 'missense_plp',
            'mm_exact_missense_pct', 'mm_exact_pam20_missense_pct',
            'zf_exact_missense_pct', 'zf_exact_pam20_missense_pct',
            'plp_mm_exact_pct', 'plp_zf_exact_pct',
        ])
        for gene in sorted(genes.keys()):
            gd = genes[gene]
            gkey = gene.lower()
            oi = ortho.get(gkey)
            oclass = oi['class'] if oi else 'unmapped'
            gn = gnomad.get(gkey) or {}
            pli = gn.get('pLI')
            loeuf = gn.get('loeuf')
            lof_intol = 1 if ((pli is not None and pli >= 0.9) or (loeuf is not None and loeuf < 0.6)) else 0
            zbp = cds_len.get(gd['zf_sym'].lower(), 0) if gd['zf_sym'] else 0
            w.writerow([
                gene, oclass, pli if pli is not None else '', loeuf if loeuf is not None else '', lof_intol,
                gd['zf_sym'], zbp, gd['mm_sym'],
                gd['miss_total'], gd['miss_vus'], gd['miss_plp'],
                pct(gd['mm_exact_miss'], gd['miss_total']),
                pct(gd['mm_pam_miss'], gd['miss_total']),
                pct(gd['zf_exact_miss'], gd['miss_total']),
                pct(gd['zf_pam_miss'], gd['miss_total']),
                pct(gd['plp_mm_exact'], gd['miss_plp']),
                pct(gd['plp_zf_exact'], gd['miss_plp']),
            ])
    print(f'Wrote {OUT_GENES_CSV} ({OUT_GENES_CSV.stat().st_size:,} bytes)')
    print('HEADLINE:', summary['headline'])
    print(f'Done in {summary["elapsedSec"]}s')


if __name__ == '__main__':
    main()
