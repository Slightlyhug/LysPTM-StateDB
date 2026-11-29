#!/usr/bin/env python3
"""Independently compare all deployed human records with the supplied sources."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path
from build_data import bucket


def load(path):
    with gzip.open(path, 'rt') as handle:
        return json.load(handle)


def digest(path, compressed=False):
    result = hashlib.sha256()
    with (gzip.open(path, 'rb') if compressed else path.open('rb')) as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, default=Path('/home/pengjiahua/LysPTM-StateDB'))
    parser.add_argument('--data', type=Path, default=Path('docs/data/human'))
    args = parser.parse_args()
    root = args.data
    manifest = json.loads((root / 'manifest.json').read_text())
    index = {p[0]: p for p in load(root / 'index.json.gz')}
    terms = load(root / 'terms.json.gz')
    term_ids = {term[1]: i for i, term in enumerate(terms)}
    for source in manifest['sources']:
        assert digest(args.source_dir / source['file']) == source['sha256'], source['file']
    previous = None
    for ti, cutoff in enumerate(manifest['thresholds']):
        source = next(item for item in manifest['sources'] if item.get('threshold') == cutoff)
        assert digest(root / source['download'], True) == source['sha256']
        expected = {}
        with (args.source_dir / source['file']).open(newline='', encoding='utf-8-sig') as handle:
            reader = csv.reader(handle, delimiter='\t')
            columns = next(reader)
            assert columns == manifest['columns']
            ui, pi = columns.index('uniprot_id'), columns.index('position')
            for row in reader:
                key = (row[ui], row[pi])
                assert key not in expected
                expected[key] = row
        current = set(expected)
        if previous is not None:
            assert current <= previous
        previous = current
        total = 0
        for shard in sorted((root / 'predictions' / cutoff).glob('*.gz')):
            for uid, rows in load(shard).items():
                assert shard.name == f'{bucket(uid):02x}.json.gz'
                assert len(rows) == index[uid][3][ti]
                masks = set()
                for row in rows:
                    assert row[ui] == uid
                    assert expected.pop((uid, row[pi])) == row
                    masks.add(sum(1 << i for i, ptm in enumerate(manifest['ptms']) if row[columns.index('call_'+ptm)] == '1'))
                assert sorted(masks) == index[uid][9][ti]
                assert max(mask.bit_count() for mask in masks) == index[uid][4][ti]
                total += len(rows)
        assert not expected
        assert total == manifest['stats'][ti]['sites']
        print(f'Cutoff {cutoff}: all {total:,} complete rows match source strings exactly', flush=True)
    expected_edges = {}
    source = next(s for s in manifest['sources'] if s['file'].endswith('.csv'))
    assert digest(root / 'downloads/ppi-score-gt-0.5.csv.gz', True) == source['sha256']
    with (args.source_dir / source['file']).open(newline='', encoding='utf-8-sig') as handle:
        for row in csv.DictReader(handle):
            a, b, score = row['Protein1'], row['Protein2'], row['ensemble_mean']
            expected_edges[a, b] = score
            expected_edges[b, a] = score
    count = len(expected_edges)
    for shard in sorted((root / 'ppi').glob('*.gz')):
        for uid, partners in load(shard).items():
            assert len(partners) == index[uid][6]
            for partner, score in partners:
                assert expected_edges.pop((uid, partner)) == score
    assert not expected_edges
    print(f'PPI: {manifest["ppi_edges"]:,} source edges; {count:,} directed adjacency entries verified', flush=True)
    expected_go, expected_reactome = {}, {}
    for source in manifest['sources']:
        if '/go/' in source['file']:
            with (args.source_dir / source['file']).open(newline='', encoding='utf-8-sig') as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    if row['uniprot_id'] not in index or row['taxon'] != 'taxon:9606':
                        continue
                    key = (row['uniprot_id'], term_ids[row['go_id']])
                    item = expected_go.setdefault(key, [set(), set()])
                    item[0].add(row['evidence_code']); item[1].add(row['reference'])
        if '/reactome/' in source['file']:
            with (args.source_dir / source['file']).open(newline='', encoding='utf-8-sig') as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    if row['uniprot_id'] in index:
                        expected_reactome.setdefault((row['uniprot_id'], term_ids[row['reactome_id']]), set()).add(row['evidence_code'])
    actual_members = [set() for _ in terms]
    counts = collections.Counter()
    for shard in sorted((root / 'annotations').glob('*.gz')):
        for uid, annotation in load(shard).items():
            assert len(annotation['go']) == index[uid][7]
            assert len(annotation['reactome']) == index[uid][8]
            for tid, evidence, refs in annotation['go']:
                expected = expected_go.pop((uid, tid))
                assert [set(evidence.split(';')), set(refs.split(';'))] == expected
                actual_members[tid].add(uid); counts['GO'] += 1
            for tid, evidence in annotation['reactome']:
                assert set(evidence.split(';')) == expected_reactome.pop((uid, tid))
                actual_members[tid].add(uid); counts['Reactome'] += 1
    assert not expected_go and not expected_reactome
    members = load(root / 'term-members.json.gz')
    assert actual_members == [set(group) for group in members]
    print(f'All GO/Reactome evidence sets and reverse memberships match source annotations: {dict(counts)}', flush=True)


if __name__ == '__main__':
    main()
