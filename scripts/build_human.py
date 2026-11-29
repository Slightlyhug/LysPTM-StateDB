#!/usr/bin/env python3
"""Build the additional human prediction/function/PPI layer without altering Zenodo data."""
import argparse
import collections
import csv
import datetime
import gzip
import hashlib
import json
import math
import shutil
import urllib.parse
import urllib.request
from pathlib import Path

from build_data import bucket, write_gzip, write_json

THRESHOLDS = ['0.5', '0.6', '0.7', '0.8']
PTMS = ['Kub', 'Ksumo', 'Ksucc', 'Kme', 'Kcr', 'Kac', 'Khib', 'Kla']
NAMESPACES = {'biological_process': 'GO_BP', 'molecular_function': 'GO_MF', 'cellular_component': 'GO_CC'}


def source_info(path, root):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return {'file': str(path.relative_to(root)), 'bytes': path.stat().st_size, 'sha256': digest.hexdigest()}


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def download_uniprot(cache):
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / 'uniprot-human-reviewed-functions.tsv.gz'
    params = {'query': 'organism_id:9606 AND reviewed:true', 'format': 'tsv', 'compressed': 'true',
              'fields': 'accession,protein_name,gene_primary,cc_function,cc_subcellular_location,length'}
    url = 'https://rest.uniprot.org/uniprotkb/stream?' + urllib.parse.urlencode(params)
    if not path.exists():
        print('Downloading frozen UniProt human function summaries', flush=True)
        part = path.with_suffix('.part')
        with urllib.request.urlopen(url, timeout=180) as response, part.open('wb') as handle:
            shutil.copyfileobj(response, handle)
            headers = dict(response.headers)
        with gzip.open(part, 'rt') as handle:
            if not handle.readline().startswith('Entry\t'):
                raise ValueError('Unexpected UniProt TSV schema')
        part.replace(path)
        write_json(cache / 'uniprot-provenance.json', {'url': url, 'retrieved_at': datetime.datetime.now(datetime.timezone.utc).isoformat(),
                   'release': headers.get('X-UniProt-Release', headers.get('x-uniprot-release', 'not supplied')),
                   'release_date': headers.get('X-UniProt-Release-Date', headers.get('x-uniprot-release-date', 'not supplied'))})
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, default=Path('/home/pengjiahua/LysPTM-StateDB'))
    parser.add_argument('--output', type=Path, default=Path('docs/data/human'))
    parser.add_argument('--cache', type=Path, default=Path('.cache/human'))
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError('Use a new output path; refusing to mix human releases')
    root = args.source_dir
    annotation = root / 'clinical_functional_annotations_20261123/functional_enrichment/observed_state'
    functions_path = download_uniprot(args.cache)
    args.output.mkdir(parents=True)
    files, stats, proteins = [], [], {}
    columns = None
    site_keys = set()
    scores_by_site = {}

    def protein(uid):
        return proteins.setdefault(uid, {'gene': '', 'length': 0, 'counts': [0]*4, 'max': [0]*4, 'masks': [0]*4, 'site_masks': [set() for _ in range(4)],
                                        'degree': 0, 'go': {}, 'reactome': {}, 'function': '', 'name': '', 'location': ''})

    for ti, threshold in enumerate(THRESHOLDS):
        path = root / f'human-Protein-prediction/OmniK_human_proteome_lysine_hubs_ge_{threshold}.tsv'
        info = source_info(path, root)
        info['threshold'] = threshold
        info['download'] = f'downloads/predictions-ge-{threshold}.tsv.gz'
        files.append(info)
        groups = [collections.defaultdict(list) for _ in range(256)]
        hist = collections.Counter()
        n_rows = 0
        current_keys = set()
        with path.open(encoding='utf-8-sig', newline='') as handle:
            reader = csv.reader(handle, delimiter='\t')
            header = next(reader)
            if columns is None:
                columns = header
            if header != columns:
                raise ValueError('Prediction schemas disagree')
            ix = {key: index for index, key in enumerate(header)}
            for row in reader:
                if len(row) != len(header):
                    raise ValueError('Malformed prediction row')
                uid, position = row[ix['uniprot_id']], row[ix['position']]
                key = (uid, position)
                if key in current_keys:
                    raise ValueError(f'Duplicate prediction coordinate {key}')
                current_keys.add(key)
                count = int(row[ix['hub_ptm_count']])
                selected = [ptm for ptm in PTMS if float(row[ix['score_'+ptm]]) >= float(threshold)]
                if row[ix['threshold']] != threshold or len(selected) != count or set(selected) != set(row[ix['hub_ptm_types']].split(';')):
                    raise ValueError(f'Invalid threshold calls: {key}')
                if any(int(row[ix['call_'+ptm]]) != int(ptm in selected) for ptm in PTMS):
                    raise ValueError(f'Invalid binary call: {key}')
                if not 3 <= count <= 8 or int(position) <= 0 or int(position) > int(row[ix['protein_length']]):
                    raise ValueError(f'Invalid hub/position: {key}')
                scores = tuple(row[ix['score_'+ptm]] for ptm in PTMS)
                if ti == 0:
                    scores_by_site[key] = scores
                elif key not in site_keys or scores_by_site[key] != scores:
                    raise ValueError('Higher-threshold sites/scores disagree with 0.5 source')
                p = protein(uid)
                p['gene'] = row[ix['gene_symbol']]
                p['length'] = int(row[ix['protein_length']])
                p['counts'][ti] += 1
                p['max'][ti] = max(p['max'][ti], count)
                p['masks'][ti] |= sum(1 << PTMS.index(ptm) for ptm in selected)
                p['site_masks'][ti].add(sum(1 << PTMS.index(ptm) for ptm in selected))
                groups[bucket(uid)][uid].append(row)
                hist[count] += 1
                n_rows += 1
        if ti == 0:
            site_keys = current_keys
        else:
            if not current_keys <= previous_keys:
                raise ValueError('Threshold source sets are not nested')
        previous_keys = current_keys
        for bi, group in enumerate(groups):
            for records in group.values():
                records.sort(key=lambda record: int(record[ix['position']]))
            write_gzip(args.output / f'predictions/{threshold}/{bi:02x}.json.gz', group)
        download = args.output / info['download']
        download.parent.mkdir(parents=True, exist_ok=True)
        with path.open('rb') as source, download.open('wb') as target:
            with gzip.GzipFile(fileobj=target, mode='wb', mtime=0) as compressed:
                shutil.copyfileobj(source, compressed)
        stats.append({'threshold': threshold, 'sites': n_rows, 'proteins': sum(p['counts'][ti] > 0 for p in proteins.values()), 'multiplicity': dict(sorted(hist.items()))})
        print('Threshold:', stats[-1], flush=True)

    ppi_path = root / 'PPI_human_all_high_confidence_interactions_score_gt_0.5.csv'
    files.append(source_info(ppi_path, root))
    ppi, seen, ppi_count = collections.defaultdict(list), set(), 0
    with ppi_path.open(encoding='utf-8-sig', newline='') as handle:
        for row in csv.DictReader(handle):
            a, b, score = row['Protein1'], row['Protein2'], row['ensemble_mean']
            if not math.isfinite(float(score)) or float(score) <= .5:
                raise ValueError('PPI input contains a score not strictly greater than 0.5')
            edge = tuple(sorted((a, b)))
            if edge in seen:
                raise ValueError('Duplicate undirected PPI edge')
            seen.add(edge)
            ppi[a].append([b, score])
            if a != b:
                ppi[b].append([a, score])
            protein(a); protein(b)
            ppi_count += 1
    for uid, partners in ppi.items():
        partners.sort(key=lambda item: (-float(item[1]), item[0]))
        protein(uid)['degree'] = len(partners)
    with ppi_path.open('rb') as source, (args.output / 'downloads/ppi-score-gt-0.5.csv.gz').open('wb') as target:
        with gzip.GzipFile(fileobj=target, mode='wb', mtime=0) as compressed:
            shutil.copyfileobj(source, compressed)

    go_path = annotation / 'annotations/go/go_annotation_snapshot.tsv'
    reactome_path = annotation / 'annotations/reactome/reactome_human_uniprot_pathways.tsv'
    files.extend([source_info(go_path, root), source_info(reactome_path, root)])
    terms = {}
    for row in rows(go_path):
        uid = row['uniprot_id']
        if uid not in proteins or row['taxon'] != 'taxon:9606':
            continue
        p = protein(uid)
        if not p['gene']:
            p['gene'] = row['symbol']
        key = row['go_id']
        terms[key] = [NAMESPACES[row['namespace']], key, row['term']]
        item = p['go'].setdefault(key, [set(), set()])
        item[0].add(row['evidence_code']); item[1].add(row['reference'])
    for row in rows(reactome_path):
        uid = row['uniprot_id']
        if uid not in proteins:
            continue
        key = row['reactome_id']
        terms[key] = ['Reactome', key, row['pathway_name']]
        protein(uid)['reactome'].setdefault(key, set()).add(row['evidence_code'])

    with gzip.open(functions_path, 'rt', encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            uid = row['Entry']
            if uid not in proteins:
                continue
            p = protein(uid)
            p['name'], p['function'], p['location'] = row['Protein names'], row['Function [CC]'], row['Subcellular location [CC]']
            if not p['gene']:
                p['gene'] = row['Gene Names (primary)']
            if not p['length']:
                p['length'] = int(row['Length'])
    terms = sorted(terms.values(), key=lambda t: (t[0], t[2], t[1]))
    term_lookup = {term[1]: i for i, term in enumerate(terms)}
    members = [set() for _ in terms]
    annotations, interactions = [dict() for _ in range(256)], [dict() for _ in range(256)]
    index = []
    for uid, p in sorted(proteins.items()):
        go = [[term_lookup[key], ';'.join(sorted(item[0])), ';'.join(sorted(item[1]))] for key, item in sorted(p['go'].items())]
        reactome = [[term_lookup[key], ';'.join(sorted(item))] for key, item in sorted(p['reactome'].items())]
        for item in [*go, *reactome]:
            members[item[0]].add(uid)
        annotations[bucket(uid)][uid] = {'name': p['name'], 'function': p['function'], 'location': p['location'], 'go': go, 'reactome': reactome}
        interactions[bucket(uid)][uid] = ppi.get(uid, [])
        index.append([uid, p['gene'], p['length'], p['counts'], p['max'], p['masks'], p['degree'], len(go), len(reactome), [sorted(values) for values in p['site_masks']]])
    for bi in range(256):
        write_gzip(args.output / f'annotations/{bi:02x}.json.gz', annotations[bi])
        write_gzip(args.output / f'ppi/{bi:02x}.json.gz', interactions[bi])
    write_gzip(args.output / 'index.json.gz', index)
    write_gzip(args.output / 'terms.json.gz', terms)
    write_gzip(args.output / 'term-members.json.gz', [sorted(group) for group in members])
    provenance = json.loads((args.cache / 'uniprot-provenance.json').read_text())
    provenance.update(source_info(functions_path, args.cache))
    manifest = {'schema_version': 1, 'layer': 'Human predictions, functions and interactions',
                'built_at': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'thresholds': THRESHOLDS, 'ptms': PTMS,
                'columns': columns, 'index_columns': ['uniprot', 'gene', 'length', 'sites_by_threshold', 'max_multiplicity_by_threshold', 'ptm_mask_by_threshold', 'ppi_degree', 'go_terms', 'reactome_pathways', 'site_ptm_masks_by_threshold'],
                'stats': stats, 'proteins': len(index), 'ppi_edges': ppi_count, 'ppi_proteins': len(ppi),
                'go_proteins': sum(bool(p['go']) for p in proteins.values()), 'reactome_proteins': sum(bool(p['reactome']) for p in proteins.values()),
                'function_proteins': sum(bool(p['function']) for p in proteins.values()),
                'sources': files, 'uniprot': provenance,
                'annotations': {'GO': 'Human GAF annotation snapshot retrieved 2026-08-20; direct annotations, all evidence codes retained, NOT excluded upstream.',
                                'Reactome': 'Human UniProt pathway membership, release 97, retrieved 2026-08-25.'},
                'policy': {'predictions': 'Original rows and scores from all four supplied threshold files; no inference is run by the website. A score cutoff is not a calibrated probability or experimental occupancy.',
                           'mapping': 'Exact accessions only; no canonical/isoform substitution or gene-based annotation transfer.',
                           'function': 'Protein-level function/GO/pathway membership supplies context, not a functional effect of a particular lysine or evidence of pathway activation.',
                           'ppi': 'Undirected supplied Protein1/Protein2 edges, ensemble_mean > 0.5. Score semantics/model provenance are not specified in the supplied CSV; not asserted to be experimentally validated binding.',
                           'annotations': 'Frozen observed-state annotation source files are reused only as accession annotations; archived enrichment p-values are not transferred to prediction cohorts.'}}
    write_json(args.output / 'manifest.json', manifest)
    print(json.dumps({key: manifest[key] for key in ['proteins','ppi_edges','ppi_proteins','go_proteins','reactome_proteins','function_proteins']}, indent=2), flush=True)


if __name__ == '__main__':
    main()
