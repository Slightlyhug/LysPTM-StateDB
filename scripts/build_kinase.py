#!/usr/bin/env python3
"""Build the perturbation-kinase atlas layer without altering the Zenodo tables.

This layer is derived: it reports perturbation-derived kinase -> lysine-PTM association
strength reconstructed by the kinase_lysptm_atlas pipeline, together with the orthogonal
(M7) evidence merge and the orthogonal-curated node set. It is kept separate from the two
frozen Zenodo V1.0 experimental tables and their counts are not changed.
"""
import argparse
import collections
import csv
import datetime
import gzip
import hashlib
import os
import shutil
from pathlib import Path

from build_data import bucket, write_gzip, write_json

PARTITIONS = 256
V1_DEFAULT = Path('/home/pengjiahua/LysPTM-crosstalk/data_cleaning_v1_20261014/kinase_lysptm_atlas_20261204_v1/outputs')
ORTHO_DEFAULT = Path('/home/pengjiahua/LysPTM-crosstalk/data_cleaning_v1_20261014/kinase_lysptm_atlas_orthogonal_20261204_v1/outputs')

# Fields retained in per-kinase atlas shards. Source strings are preserved verbatim; the
# two redundant intermediate columns (mean_z_corrected, std_z_corrected) and the logit
# internals stay in the full TSV download only.
ATLAS_FIELDS = ['tissue_group', 'n_events', 'n_sig', 'mean_z', 'mean_abs_lfc', 'layer_agreement',
                'tier_reliability_mean', 'dominant_treatment_category', 'dominant_perturbation_subtype',
                'dominant_ptm_type', 'time_dynamics', 'n_projects', 'reprogramming_index', 'posterior',
                'expressed', 'tpm_available', 'cv_consistency', 'tau_specificity', 'preferred_tissue_group',
                'tpm_fallback', 'confidence', 'confidence_level',
                'matched_cell_line', 'ortho_detected', 'ortho_cscore', 'ortho_active',
                'ortho_activity', 'ortho_response_status', 'ortho_response', 'ortho_supported',
                'in_ortho_kinome', 'in_response', 'confidence_v3', 'confidence_level_v3']
# Fields retained in event shards, merged from the association table and the event-level
# orthogonal annotation on the shared (comparison, kinase_gene) key.
EVENT_FIELDS = ['status', 'combined_q_bh', 'combined_z', 'n_layers', 'layers', 'fisher_p', 'best_layer',
                'best_layer_q', 'm_total', 'v1_significant',
                'matched_cell_line', 'match_grade', 'cell_model',
                'ortho_detected', 'ortho_cscore', 'ortho_activity', 'ortho_response_status', 'ortho_active',
                'ortho_response', 'in_ortho_kinome', 'in_response', 'ortho_supported']
INDEX_COLUMNS = ['kinase_gene', 'kinase_uniprot', 'group', 'family', 'atlas_backgrounds',
                 'atlas_high', 'atlas_medium', 'atlas_low', 'atlas_high_v3', 'atlas_best_confidence',
                 'atlas_ortho_supported', 'events_total', 'events_activated', 'events_inhibited',
                 'events_ns', 'curated_nodes']


def source_info(path, root):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return {'file': str(path.relative_to(root)), 'bytes': path.stat().st_size, 'sha256': digest.hexdigest()}


def read_tsv(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def copy_gzip(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    with source.open('rb') as raw, target.open('wb') as out:
        with gzip.GzipFile(fileobj=out, mode='wb', mtime=0, compresslevel=6) as compressed:
            shutil.copyfileobj(raw, compressed)


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--v1-dir', type=Path, default=V1_DEFAULT)
    parser.add_argument('--ortho-dir', type=Path, default=ORTHO_DEFAULT)
    parser.add_argument('--output', type=Path, default=Path('docs/data/kinase'))
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError('Use a new output path; refusing to mix kinase releases')
    v1, ortho = args.v1_dir, args.ortho_dir
    root = Path(os.path.commonpath([str(v1), str(ortho)]))

    catalog_path = v1 / '02_reference/kinase_catalog.tsv'
    atlas_path = v1 / '05_atlas/tissue_kinase_atlas.tsv'
    status_path = v1 / '03_association/kinase_activity_status.tsv'
    ortho_atlas_path = ortho / '08_ortho_integration/atlas_ortho.tsv'
    ortho_val_path = ortho / '03_validation/orthogonal_validation_nodes.tsv'
    event_ortho_path = ortho / '07_event_ortho/event_ortho_annotated.tsv'
    curated_path = ortho / '04_curated/curated_nodes.tsv'

    catalog = {}
    for row in read_tsv(catalog_path):
        gene = row['kinase_gene']
        if gene in catalog:
            raise ValueError(f'Duplicate catalog kinase {gene}')
        catalog[gene] = {'kinase_gene': gene, 'kinase_uniprot': row['kinase_uniprot'],
                         'group': row['group'], 'family': row['family']}

    atlas = {}
    for row in read_tsv(atlas_path):
        key = (row['background'], row['kinase_gene'])
        if key in atlas:
            raise ValueError(f'Duplicate atlas node {key}')
        atlas[key] = row
    v3 = {}
    for row in read_tsv(ortho_atlas_path):
        v3[(row['background'], row['kinase_gene'])] = row
    val = {}
    for row in read_tsv(ortho_val_path):
        val[(row['background'], row['kinase_gene'])] = row
    if set(v3) != set(atlas) or set(val) != set(atlas):
        raise ValueError('Atlas/orthogonal key sets disagree')

    curated_keys, curated_rows = set(), []
    for row in read_tsv(curated_path):
        curated_rows.append(row)
        curated_keys.add((row['background'], row['kinase_gene']))
    if not curated_keys <= set(atlas):
        raise ValueError('Curated nodes are not a subset of atlas nodes')

    status = {}
    for row in read_tsv(status_path):
        key = (row['comparison'], row['kinase_gene'])
        if key in status:
            raise ValueError(f'Duplicate event {key}')
        status[key] = row
    event_ortho = {}
    for row in read_tsv(event_ortho_path):
        event_ortho[(row['comparison'], row['kinase_gene'])] = row
    if set(event_ortho) != set(status):
        raise ValueError('Event/orthogonal key sets disagree')

    genes = sorted(set(catalog) | {gene for _, gene in atlas} | {gene for _, gene in status})

    # Per-kinase atlas nodes. Source strings stay verbatim; only the curated flag is derived.
    atlas_by_gene = collections.defaultdict(list)
    atlas_stats = collections.defaultdict(lambda: {'backgrounds': 0, 'high': 0, 'medium': 0, 'low': 0,
                                                   'high_v3': 0, 'best': None, 'ortho_supported': 0, 'curated': 0})
    for key, row in sorted(atlas.items()):
        background, gene = key
        v3row, valrow = v3[key], val[key]
        node = {'background': background, 'kinase_gene': gene}
        for field in ATLAS_FIELDS:
            node[field] = row.get(field, '')
        for field in ('matched_cell_line', 'ortho_detected', 'ortho_cscore', 'ortho_active',
                      'confidence_v3', 'confidence_level_v3'):
            node[field] = v3row.get(field, '')
        for field in ('ortho_activity', 'ortho_response_status', 'ortho_response', 'ortho_supported',
                      'in_ortho_kinome', 'in_response'):
            node[field] = valrow.get(field, '')
        node['curated'] = key in curated_keys
        atlas_by_gene[gene].append(node)
        stats = atlas_stats[gene]
        stats['backgrounds'] += 1
        level = row.get('confidence_level', '')
        if level in ('HIGH', 'MEDIUM', 'LOW'):
            stats[level.lower()] += 1
        if v3row.get('confidence_level_v3') == 'HIGH':
            stats['high_v3'] += 1
        if valrow.get('ortho_supported') == 'True':
            stats['ortho_supported'] += 1
        confidence = number(row.get('confidence'))
        if confidence is not None and (stats['best'] is None or confidence > stats['best']):
            stats['best'] = confidence
        stats['curated'] += key in curated_keys

    # Event-level kinase activity, merged with the event-level orthogonal annotation.
    events_by_gene = collections.defaultdict(list)
    events_by_comparison = collections.defaultdict(list)
    event_stats = collections.defaultdict(lambda: collections.Counter())
    comparison_stats = {}
    for key, row in sorted(status.items()):
        comparison, gene = key
        ortho_row = event_ortho[key]
        event = {'comparison': comparison, 'kinase_gene': gene}
        for field in EVENT_FIELDS:
            event[field] = row.get(field, '') if field in row else ortho_row.get(field, '')
        events_by_gene[gene].append(event)
        events_by_comparison[comparison].append(event)
        event_stats[gene][event['status'] or 'N/R'] += 1
        current = comparison_stats.setdefault(comparison, {'rows': 0, 'ACTIVATED': 0, 'INHIBITED': 0,
                                                           'NS': 0, 'ortho_supported': 0})
        current['rows'] += 1
        if event['status'] in ('ACTIVATED', 'INHIBITED', 'NS'):
            current[event['status']] += 1
        current['ortho_supported'] += event['ortho_supported'] == 'True'

    args.output.mkdir(parents=True)
    for gene, nodes in atlas_by_gene.items():
        nodes.sort(key=lambda node: (-(number(node['confidence']) or -1), node['background']))
    for gene, events in events_by_gene.items():
        events.sort(key=lambda event: (-abs(number(event['combined_z']) or 0), event['comparison']))
    for comparison, events in events_by_comparison.items():
        events.sort(key=lambda event: (number(event['combined_q_bh']) if number(event['combined_q_bh']) is not None else 1,
                                       event['kinase_gene']))

    atlas_shards = [dict() for _ in range(PARTITIONS)]
    event_shards = [dict() for _ in range(PARTITIONS)]
    comparison_shards = [dict() for _ in range(PARTITIONS)]
    for gene, nodes in atlas_by_gene.items():
        atlas_shards[bucket(gene)][gene] = nodes
    for gene, events in events_by_gene.items():
        event_shards[bucket(gene)][gene] = events
    for comparison, events in events_by_comparison.items():
        comparison_shards[bucket(comparison)][comparison] = events
    for index in range(PARTITIONS):
        write_gzip(args.output / f'atlas/{index:02x}.json.gz', atlas_shards[index])
        write_gzip(args.output / f'events/{index:02x}.json.gz', event_shards[index])
        write_gzip(args.output / f'comparison-events/{index:02x}.json.gz', comparison_shards[index])

    # Kinase directory: one row per catalog gene, with atlas and event summaries.
    index_rows = []
    for gene in genes:
        entry = catalog.get(gene, {})
        stats = atlas_stats.get(gene)
        events = event_stats.get(gene, collections.Counter())
        index_rows.append([gene, entry.get('kinase_uniprot', ''), entry.get('group', ''), entry.get('family', ''),
                           stats['backgrounds'] if stats else 0,
                           stats['high'] if stats else 0, stats['medium'] if stats else 0, stats['low'] if stats else 0,
                           stats['high_v3'] if stats else 0, stats['best'] if stats else None,
                           stats['ortho_supported'] if stats else 0,
                           sum(events.values()), events.get('ACTIVATED', 0), events.get('INHIBITED', 0), events.get('NS', 0),
                           stats['curated'] if stats else 0])
    write_gzip(args.output / 'index.json.gz', index_rows)

    comparisons = []
    for order, comparison in enumerate(sorted(comparison_stats)):
        current = comparison_stats[comparison]
        comparisons.append({'id': str(order), 'comparison': comparison, 'rows': current['rows'],
                            'activated': current['ACTIVATED'], 'inhibited': current['INHIBITED'],
                            'ns': current['NS'], 'ortho_supported': current['ortho_supported']})
    write_gzip(args.output / 'comparisons.json.gz', comparisons)

    curated = []
    for row in curated_rows:
        entry = dict(row)
        entry['kinase_uniprot'] = catalog.get(row['kinase_gene'], {}).get('kinase_uniprot', '')
        curated.append(entry)
    write_gzip(args.output / 'curated.json.gz', curated)

    downloads = []
    for name, path in [('tissue-kinase-atlas.tsv.gz', atlas_path), ('kinase-activity-status.tsv.gz', status_path),
                       ('atlas-ortho.tsv.gz', ortho_atlas_path), ('event-ortho-annotated.tsv.gz', event_ortho_path),
                       ('orthogonal-validation-nodes.tsv.gz', ortho_val_path), ('curated-nodes.tsv.gz', curated_path),
                       ('kinase-catalog.tsv.gz', catalog_path)]:
        copy_gzip(path, args.output / 'downloads' / name)
        downloads.append('downloads/' + name)

    sources = [source_info(path, root) for path in
               [atlas_path, status_path, ortho_atlas_path, event_ortho_path, ortho_val_path, curated_path, catalog_path]]
    stats = {'atlas_nodes': len(atlas), 'atlas_backgrounds': len({background for background, _ in atlas}),
             'kinases': len(genes), 'catalog_kinases': len(catalog), 'catalog_with_uniprot': sum(bool(c['kinase_uniprot']) for c in catalog.values()),
             'events': len(status), 'comparisons': len(comparisons), 'curated_nodes': len(curated),
             'confidence_levels': dict(collections.Counter(row['confidence_level'] for row in atlas.values())),
             'confidence_levels_v3': dict(collections.Counter(row['confidence_level_v3'] for row in v3.values())),
             'event_status': dict(collections.Counter(row['status'] for row in status.values())),
             'ortho_supported_nodes': sum(row['ortho_supported'] == 'True' for row in val.values())}
    manifest = {'schema_version': 1, 'layer': 'Perturbation kinase -> lysine-PTM association atlas (derived)',
                'built_at': datetime.datetime.now(datetime.timezone.utc).isoformat(),
                'stats': stats, 'index_columns': INDEX_COLUMNS,
                'atlas_fields': ATLAS_FIELDS, 'event_fields': EVENT_FIELDS,
                'key_semantics': {'index': 'kinase_gene',
                                  'atlas': 'kinase_gene -> atlas nodes keyed by (background); bucket by gene',
                                  'events': 'kinase_gene -> activity records keyed by (comparison); bucket by gene',
                                  'comparison-events': 'comparison -> activity records keyed by (kinase_gene); bucket by comparison'},
                'partition': {'algorithm': 'FNV-1a UTF-8 unsigned 32-bit modulo 256', 'count': PARTITIONS},
                'sources': sources, 'downloads': downloads,
                'policy': {
                    'layer': 'Derived reconstruction, not a frozen experimental table. The kinase layer is separate from the two Zenodo V1.0 tables and does not change their counts.',
                    'activity': 'Kinase "activity" is redefined as the strength of the association between a kinase and the lysine modifications observed under a perturbation, because the perturbation data contain no Ser/Thr/Tyr phosphorylation and classical KSEA is unavailable.',
                    'significance': 'combined_q_bh, fisher_p and status are source-reported by the kinase pipeline; the website performs no new p-value or FDR certification.',
                    'confidence': 'confidence and confidence_level are hierarchically reconstructed (M1-M6); confidence_v3 additionally folds in orthogonal evidence with weight 0.5 and applies only to nodes with a matched cell line.',
                    'orthogonal': 'ortho_* fields come from the orthogonal cell-line kinome Cscore landscape, which is a baseline activity context. Orthogonal support is not asserted to raise the reconstructed confidence level (HIGH nodes are not enriched among ortho-active nodes in the pipeline report).',
                    'missing': 'A missing node, comparison or orthogonal record is limited coverage, not a negative observation.'}}

    write_json(args.output / 'manifest.json', manifest)
    total = sum(path.stat().st_size for path in args.output.rglob('*') if path.is_file())
    print('atlas nodes %d, backgrounds %d, kinases %d, events %d, comparisons %d, curated %d' %
          (stats['atlas_nodes'], stats['atlas_backgrounds'], stats['kinases'], stats['events'],
           stats['comparisons'], stats['curated_nodes']), flush=True)
    print('deployed bytes %d (%.2f MB)' % (total, total / 1e6), flush=True)
    if total > 300_000_000:
        raise ValueError('Kinase layer exceeds its deployment size budget')


if __name__ == '__main__':
    main()
