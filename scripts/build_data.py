#!/usr/bin/env python3
"""Build lossless, browser-queryable shards from the two versioned Zenodo TSVs."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import re
import shutil
import tempfile
import time
import urllib.request
from pathlib import Path

FILES = {
    'LysPTM-StateDB-all-resours.tsv': (65335427, '25793225e8d29864ded4b32052d40560'),
    'Perturbation_PTM_data.tsv': (2425119569, 'ddd6b83fafea3c777769426943a71e3d'),
}
DOI = '10.5281/zenodo.24533479'
PARTITIONS = 256

def compact(obj):
    return json.dumps(obj, ensure_ascii=False, separators=(',', ':'), allow_nan=False)

def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(compact(obj) + '\n', encoding='utf-8')

def write_gzip(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('wb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', mtime=0, compresslevel=6) as f:
        f.write(compact(obj).encode())

def bucket(uid):
    value = 2166136261
    for b in uid.encode('utf-8'):
        value = ((value ^ b) * 16777619) & 0xffffffff
    return value % PARTITIONS

def verify(path, size, expected):
    digest = hashlib.md5()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            digest.update(block)
    if path.stat().st_size != size or digest.hexdigest() != expected:
        raise ValueError('Zenodo checksum/size mismatch: ' + path.name)
    return {'name': path.name, 'bytes': size, 'md5': expected,
            'url': f'https://zenodo.org/records/24533479/files/{path.name}?download=1'}

def get_source(directory, name, download):
    path = directory / name
    if not path.exists():
        if not download:
            raise FileNotFoundError(path)
        directory.mkdir(parents=True, exist_ok=True)
        part = path.with_suffix('.part')
        url = f'https://zenodo.org/records/24533479/files/{name}?download=1'
        for attempt in range(4):
            try:
                print('Downloading', name, flush=True)
                with urllib.request.urlopen(url, timeout=120) as response, part.open('wb') as out:
                    shutil.copyfileobj(response, out, 8 * 1024 * 1024)
                verify(part, *FILES[name])
                part.replace(path)
                break
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(2 ** attempt)
    return path, verify(path, *FILES[name])

def token_list(value):
    return [t.strip() for t in value.split(',') if t.strip()]

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source-dir', type=Path, default=Path('source-data'))
    ap.add_argument('--output', type=Path, default=Path('docs/data'))
    ap.add_argument('--download', action='store_true')
    args = ap.parse_args()
    if args.output.exists():
        raise ValueError('Use a new/empty output path; refusing to mix releases')
    args.output.mkdir(parents=True)
    inputs = [get_source(args.source_dir, name, args.download) for name in FILES]
    proteins = {}  # accession -> [gene labels, states, multistates, PTM mask, source mask, responses]
    ptms, sources = [], []
    state_ptms, state_sources = collections.Counter(), collections.Counter()
    stats = {'state_rows': 0, 'multistate_rows': 0, 'response_rows': 0}
    counters = {k: collections.Counter() for k in ('species','response_ptms','directions','tiers','treatments','measurement_types')}
    studies, contexts = {}, {}
    context_lookup = {}
    with tempfile.TemporaryDirectory(prefix='lysptm-build-') as tmp:
        tmp = Path(tmp)
        state_handles = [(tmp / f's{i}').open('w') for i in range(PARTITIONS)]
        with inputs[0][0].open(newline='') as f:
            reader = csv.reader(f, delimiter='\t')
            state_columns = next(reader)
            assert state_columns == ['site_id','uniprot','position','ptm','gene_symbol','n_ptm','ptm_combo','source_database']
            for row in reader:
                if len(row) != len(state_columns):
                    raise ValueError('Malformed state row')
                uid = row[1]
                p = proteins.setdefault(uid, ['',0,0,0,0,0])
                if row[4] and row[4] not in ('nan','NA'):
                    genes = set(p[0].split(';')) if p[0] else set()
                    genes.add(row[4]); p[0] = ';'.join(sorted(genes))
                p[1] += 1; p[2] += int(row[5]) > 1
                for ptm in token_list(row[3]):
                    if ptm not in ptms: ptms.append(ptm)
                    p[3] |= 1 << ptms.index(ptm)
                    state_ptms[ptm] += 1
                for source in [s.strip() for s in re.split(r'[|,]', row[7]) if s.strip()]:
                    if source not in sources: sources.append(source)
                    p[4] |= 1 << sources.index(source)
                    state_sources[source] += 1
                stats['state_rows'] += 1; stats['multistate_rows'] += int(row[5]) > 1
                state_handles[bucket(uid)].write(compact(row) + '\n')
        for h in state_handles: h.close()
        print('State rows:', stats['state_rows'], flush=True)
        for i in range(PARTITIONS):
            groups = collections.defaultdict(list)
            with (tmp / f's{i}').open() as f:
                for line in f:
                    row = json.loads(line); groups[row[1]].append(row)
            write_gzip(args.output / f'states/{i:02x}.json.gz', groups)
            (tmp / f's{i}').unlink()
        response_handles = [(tmp / f'r{i}').open('w') for i in range(PARTITIONS)]
        context_handles = {}
        with inputs[1][0].open(newline='') as f:
            reader = csv.reader(f, delimiter='\t'); response_columns = next(reader)
            ix = {k:i for i,k in enumerate(response_columns)}
            assert len(response_columns) == 36
            for row in reader:
                if len(row) != len(response_columns):
                    raise ValueError('Malformed response row')
                uid = row[ix['protein_accession']]
                proteins.setdefault(uid, ['',0,0,0,0,0])[5] += 1
                stats['response_rows'] += 1
                project = row[ix['project_accession']]
                comparison = row[ix['comparison']]
                # Exact source study and comparison strings; no inferred pairing or identifier conversion.
                key = (project, comparison)
                if key not in context_lookup:
                    cid = str(len(context_lookup))
                    context_lookup[key] = cid
                    contexts[cid] = {'id': cid, 'project': project, 'comparison': comparison, 'rows': 0,
                                     'species': set(), 'ptms': set(), 'treatments': set(), 'conditions': set()}
                    context_handles[cid] = (tmp / f'c{cid}').open('w')
                cid = context_lookup[key]; ctx = contexts[cid]
                ctx['rows'] += 1
                ctx['species'].add(row[ix['species_clean']])
                ctx['ptms'].add(row[ix['ptm_type_clean']])
                ctx['treatments'].add(row[ix['treatment_type_clean']])
                ctx['conditions'].add((row[ix['condition_case']],row[ix['condition_control']]))
                study = studies.setdefault(project, {'project':project, 'rows':0, 'contexts':set(), 'species':set(), 'ptms':set()})
                study['rows'] += 1; study['contexts'].add(cid)
                study['species'].add(row[ix['species_clean']]); study['ptms'].add(row[ix['ptm_type_clean']])
                for category, column in [('species','species_clean'),('response_ptms','ptm_type_clean'),('directions','regulation_direction'),('tiers','quality_tier'),('treatments','treatment_type_clean'),('measurement_types','measurement_type')]:
                    counters[category][row[ix[column]]] += 1
                encoded = compact(row) + '\n'
                response_handles[bucket(uid)].write(encoded)
                context_handles[cid].write(encoded)
                if stats['response_rows'] % 1000000 == 0:
                    print('Response rows:', stats['response_rows'], flush=True)
        for h in [*response_handles,*context_handles.values()]: h.close()
        print('Compressing response protein shards', flush=True)
        for i in range(PARTITIONS):
            groups = collections.defaultdict(list)
            with (tmp / f'r{i}').open() as f:
                for line in f:
                    row = json.loads(line); groups[row[ix['protein_accession']]].append(row)
            write_gzip(args.output / f'responses/{i:02x}.json.gz', groups)
            (tmp / f'r{i}').unlink()
        print('Compressing',len(contexts),'source comparisons',flush=True)
        for cid, ctx in contexts.items():
            ctx['files'] = []
            chunk = []; chunk_number = 0
            def emit_chunk():
                filename = f'comparisons/{cid}-{chunk_number}.json.gz'
                write_gzip(args.output / filename, chunk)
                ctx['files'].append(filename)
            with (tmp / f'c{cid}').open() as f:
                for line in f:
                    chunk.append(json.loads(line))
                    if len(chunk) == 25000:
                        emit_chunk(); chunk_number += 1; chunk = []
            if chunk: emit_chunk()
            for k in ('species','ptms','treatments','conditions'): ctx[k] = sorted(ctx[k])
            (tmp / f'c{cid}').unlink()
    for study in studies.values():
        for k in ('contexts','species','ptms'): study[k] = sorted(study[k])
    ordered_proteins = [[uid,*values] for uid,values in sorted(proteins.items())]
    write_gzip(args.output / 'proteins.json.gz', ordered_proteins)
    write_json(args.output / 'studies.json', {'studies': sorted(studies.values(),key=lambda s:s['project']), 'comparisons':list(contexts.values())})
    manifest = {'schema_version':1,'release':'Zenodo V1.0','doi':DOI,'record_url':'https://zenodo.org/records/24533479',
                'source_files':[entry for _,entry in inputs], 'stats':{**stats,'proteins':len(proteins),
                    'state_proteins':sum(p[1]>0 for p in proteins.values()), 'response_proteins':sum(p[5]>0 for p in proteins.values()),
                    'projects':len(studies),'comparisons':len(contexts)},
                'state_columns':state_columns,'response_columns':response_columns,
                'protein_index_columns':['uniprot','gene_labels','state_rows','multistate_rows','state_ptm_mask','source_mask','response_rows'],
                'state_ptm_order':ptms,'source_order':sources,'state_ptm_counts':dict(state_ptms),'state_source_counts':dict(state_sources),
                'facets':{k:dict(v) for k,v in counters.items()},
                'partition':{'algorithm':'FNV-1a UTF-8 unsigned 32-bit modulo 256','count':PARTITIONS},
                'policy':{'rows':'All source rows and all source field strings are preserved; no deduplication or imputation.',
                          'coordinates':'Source-declared positions; no silent isoform mapping or sequence re-certification.',
                          'scope':'Published Zenodo tables, not the older internal workbench analysis snapshots.',
                          'states':'Across-source state overlap does not establish simultaneous occupancy or causal crosstalk.',
                          'perturbations':'Source-reported effects, significance flags and quality tiers are retained, not independently re-certified.'}}
    write_json(args.output / 'manifest.json',manifest)
    total=sum(p.stat().st_size for p in args.output.rglob('*') if p.is_file())
    print(compact({'stats':manifest['stats'],'deployed_bytes':total}),flush=True)
    if total > 900_000_000:
        raise ValueError('Static dataset exceeds deployment size budget')

if __name__ == '__main__':
    main()
