#!/usr/bin/env python3
"""Independently compare every deployed kinase record with the supplied source tables."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path

from build_data import bucket

V1_DEFAULT = Path('/home/pengjiahua/LysPTM-crosstalk/data_cleaning_v1_20261014/kinase_lysptm_atlas_20261204_v1/outputs')
ORTHO_DEFAULT = Path('/home/pengjiahua/LysPTM-crosstalk/data_cleaning_v1_20261014/kinase_lysptm_atlas_orthogonal_20261204_v1/outputs')


def load(path):
    with gzip.open(path, 'rt') as handle:
        return json.load(handle)


def digest(path, compressed=False):
    result = hashlib.sha256()
    with (gzip.open(path, 'rb') if compressed else path.open('rb')) as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def read_tsv(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--v1-dir', type=Path, default=V1_DEFAULT)
    parser.add_argument('--ortho-dir', type=Path, default=ORTHO_DEFAULT)
    parser.add_argument('--data', type=Path, default=Path('docs/data/kinase'))
    args = parser.parse_args()
    data, v1, ortho = args.data, args.v1_dir, args.ortho_dir
    root = Path(os.path.commonpath([str(v1), str(ortho)]))
    manifest = json.loads((data / 'manifest.json').read_text())

    for source in manifest['sources']:
        assert digest(root / source['file']) == source['sha256'], source['file']
    assert len(manifest['downloads']) == len(manifest['sources'])
    for download, source in zip(manifest['downloads'], manifest['sources']):
        assert digest(data / download, True) == source['sha256'], download
    print(f"Provenance: {len(manifest['sources'])} sources and {len(manifest['downloads'])} downloads match their SHA-256 hashes", flush=True)

    catalog = {row['kinase_gene']: row for row in read_tsv(v1 / '02_reference/kinase_catalog.tsv')}
    curated_keys, curated_rows = set(), {}
    for row in read_tsv(ortho / '04_curated/curated_nodes.tsv'):
        curated_keys.add((row['background'], row['kinase_gene']))
        curated_rows[(row['background'], row['kinase_gene'])] = row

    # Atlas nodes: merge the three atlas-keyed tables on (background, kinase_gene). The
    # builder keeps the base fields from the v1 atlas, so the v1 table is applied last.
    combined = collections.defaultdict(dict)
    for row in read_tsv(ortho / '03_validation/orthogonal_validation_nodes.tsv'):
        combined[(row['background'], row['kinase_gene'])].update(row)
    for row in read_tsv(ortho / '08_ortho_integration/atlas_ortho.tsv'):
        combined[(row['background'], row['kinase_gene'])].update(row)
    for row in read_tsv(v1 / '05_atlas/tissue_kinase_atlas.tsv'):
        combined[(row['background'], row['kinase_gene'])].update(row)
    for key in combined:
        combined[key]['curated'] = key in curated_keys
    expected_nodes = dict(combined)
    atlas_fields = manifest['atlas_fields']
    gene_nodes = collections.Counter()
    for shard in sorted((data / 'atlas').glob('*.gz')):
        for gene, nodes in load(shard).items():
            assert shard.name == f'{bucket(gene):02x}.json.gz', shard.name
            gene_nodes[gene] += len(nodes)
            for node in nodes:
                key = (node['background'], gene)
                row = expected_nodes.pop(key)
                for field in atlas_fields:
                    assert node[field] == row[field], (key, field, node[field], row[field])
                assert node['curated'] == row['curated']
    assert not expected_nodes
    print(f'Atlas: all {sum(gene_nodes.values()):,} nodes match the merged source fields exactly', flush=True)

    # Event records: merge the event-level orthogonal annotation and the association table.
    # The builder keeps the base fields from the association table, so it is applied last.
    events = collections.defaultdict(dict)
    for row in read_tsv(ortho / '07_event_ortho/event_ortho_annotated.tsv'):
        events[(row['comparison'], row['kinase_gene'])].update(row)
    for row in read_tsv(v1 / '03_association/kinase_activity_status.tsv'):
        events[(row['comparison'], row['kinase_gene'])].update(row)
    expected_events = dict(events)
    event_fields = manifest['event_fields']
    gene_events, comparison_events = collections.Counter(), collections.Counter()
    for shard in sorted((data / 'events').glob('*.gz')):
        for gene, rows in load(shard).items():
            assert shard.name == f'{bucket(gene):02x}.json.gz', shard.name
            gene_events[gene] += len(rows)
            for row in rows:
                key = (row['comparison'], gene)
                source = expected_events.pop(key)
                for field in event_fields:
                    assert row[field] == source[field], (key, field)
    assert not expected_events
    seen = set()
    for shard in sorted((data / 'comparison-events').glob('*.gz')):
        for comparison, rows in load(shard).items():
            assert shard.name == f'{bucket(comparison):02x}.json.gz', shard.name
            for row in rows:
                assert row['comparison'] == comparison
                key = (comparison, row['kinase_gene'])
                assert key not in seen
                seen.add(key)
                comparison_events[comparison] += 1
    assert sum(gene_events.values()) == sum(comparison_events.values()) == len(events)
    print(f'Events: all {sum(gene_events.values()):,} activity records match both source tables', flush=True)

    # Directory index and comparison directory.
    index = {row[0]: row for row in load(data / 'index.json.gz')}
    assert set(index) == set(catalog)
    for gene, row in index.items():
        assert row[1] == catalog[gene]['kinase_uniprot'] and row[3] == catalog[gene]['family']
        assert row[4] == gene_nodes[gene]
        assert row[11] == gene_events[gene]
        assert row[15] == sum(1 for key in curated_keys if key[1] == gene)
    comparisons = {row['comparison']: row for row in load(data / 'comparisons.json.gz')}
    assert sum(row['rows'] for row in comparisons.values()) == sum(gene_events.values())
    for comparison, row in comparisons.items():
        assert row['rows'] == comparison_events[comparison]
    deployed_curated = load(data / 'curated.json.gz')
    assert len(deployed_curated) == len(curated_rows)
    for row in deployed_curated:
        source = curated_rows.pop((row['background'], row['kinase_gene']))
        for field, value in source.items():
            assert row[field] == value, field
    assert not curated_rows
    print(f"Directory: {len(index):,} kinases, {len(comparisons):,} comparisons and {len(deployed_curated):,} curated nodes validated", flush=True)


if __name__ == '__main__':
    main()
