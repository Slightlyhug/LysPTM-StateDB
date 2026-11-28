#!/usr/bin/env python3
"""Validate every deployed shard and sample exact source rows through both query paths."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path
from build_data import bucket, FILES, verify

def load(path):
    if path.suffix == '.gz':
        with gzip.open(path, 'rt') as f: return json.load(f)
    return json.loads(path.read_text())

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source-dir',type=Path,required=True)
    ap.add_argument('--data',type=Path,default=Path('docs/data'))
    args=ap.parse_args(); root=args.data
    manifest=load(root/'manifest.json'); index=load(root/'proteins.json.gz')
    proteins={p[0]:p for p in index}; studies=load(root/'studies.json')
    samples={}; expected_counts={}
    for kind,name,column in [('states','LysPTM-StateDB-all-resours.tsv','uniprot'),('responses','Perturbation_PTM_data.tsv','protein_accession')]:
        path=args.source_dir/name;verify(path,*FILES[name])
        source_count=0; selection=collections.defaultdict(list); count_by_protein=collections.Counter()
        with path.open(newline='') as f:
            reader=csv.reader(f,delimiter='\t');columns=next(reader);uidx=columns.index(column)
            assert columns==manifest['state_columns' if kind=='states' else 'response_columns']
            for i,row in enumerate(reader):
                source_count+=1;count_by_protein[row[uidx]]+=1
                if i%25001==0 or row[uidx] in ('P04637','Q00169'):
                    selection[row[uidx]].append(row)
        expected_counts[kind]=source_count;samples[kind]=selection
        total=0
        for shard in sorted((root/kind).glob('*.gz')):
            data=load(shard)
            for uid,rows in data.items():
                assert shard.stem.split('.')[0]==f'{bucket(uid):02x}'
                assert len(rows)==count_by_protein[uid]==proteins[uid][2 if kind=='states' else 6]
                assert all(len(row)==len(columns) and row[uidx]==uid for row in rows)
                if uid in selection:
                    actual=collections.Counter(tuple(r) for r in rows)
                    for r,n in collections.Counter(tuple(r) for r in selection[uid]).items():assert actual[r]>=n
                total+=len(rows)
        assert total==source_count
        print(kind,source_count,'rows; exact samples',sum(map(len,selection.values())),flush=True)
    context_samples=collections.defaultdict(collections.Counter)
    columns=manifest['response_columns'];pi=columns.index('project_accession');ci=columns.index('comparison')
    for rows in samples['responses'].values():
        for row in rows:context_samples[(row[pi],row[ci])][tuple(row)]+=1
    total=0
    for ctx in studies['comparisons']:
        n=0;actual=collections.Counter()
        for file in ctx['files']:
            rows=load(root/file)
            assert all(len(r)==len(columns) and r[pi]==ctx['project'] and r[ci]==ctx['comparison'] for r in rows)
            n+=len(rows)
            wanted=context_samples.get((ctx['project'],ctx['comparison']))
            if wanted:
                for row in rows:
                    t=tuple(row)
                    if t in wanted:actual[t]+=1
        assert n==ctx['rows'];total+=n
        for row,n in context_samples.get((ctx['project'],ctx['comparison']),{}).items():assert actual[row]>=n
    assert total==expected_counts['responses']==manifest['stats']['response_rows']
    assert expected_counts['states']==manifest['stats']['state_rows']
    assert len(studies['comparisons'])==manifest['stats']['comparisons']
    assert sum(s['rows'] for s in studies['studies'])==total
    print('All protein shards, all comparison shards, all index counts, both source hashes, and exact sampled rows passed.',flush=True)

if __name__=='__main__':main()
