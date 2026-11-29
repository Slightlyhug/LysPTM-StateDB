import assert from 'node:assert/strict';
import {alphaFoldMapping, normalizeAlphaFoldAtoms, indexAtoms, resolveResidue} from '../docs/assets/structure-mapping.js';

const atom = {index: 9, lchain: 'B', lresi: 4, chain: 'P', resi: 382, resn: 'ALY', atom: 'CA', x: 1, y: 2, z: 3};
const indexed = indexAtoms([atom]);
const entry = {position: 382, labelChain: 'B', labelResidue: 4, chain: 'P', authorResidue: '382', residueName: 'ALY', aminoAcid: 'K', observed: true};
assert.equal(resolveResidue([entry], indexed).status, 'mapped');
assert.deepEqual(resolveResidue([entry], indexed).selection.index, [9]);
assert.equal(resolveResidue([], indexed).status, 'outside');
assert.equal(resolveResidue([entry, {...entry, labelResidue: 5}], indexed).status, 'ambiguous');
assert.equal(resolveResidue([{...entry, observed: false}], indexed).status, 'unobserved');
assert.equal(resolveResidue([{...entry, aminoAcid: 'R'}], indexed).status, 'mismatch');
assert.equal(resolveResidue([{...entry, residueName: 'ARG'}], indexed).status, 'mismatch');
assert.equal(resolveResidue([{...entry, chain: 'A'}], indexed).status, 'mismatch');
assert.equal(resolveResidue([{...entry, labelChain: 'A'}], indexed).status, 'unobserved');
assert.equal(resolveResidue([{...entry, labelResidue: 382}], indexed).status, 'unobserved');
// Author insertion codes are metadata, never inferred by adding an offset.
assert.equal(resolveResidue([{...entry, authorResidue: '41A'}], indexed).entry.authorResidue, '41A');

const meta = {uniprotAccession: 'TEST-2', uniprotStart: 5, uniprotEnd: 7, sequence: 'AKA', uniprotSequence: 'MMMMMKA', chainId: 'A'};
assert.equal(alphaFoldMapping(meta, 'TEST-2', [6]).size, 0, 'Inconsistent sequence rejected');
const valid = {...meta, uniprotSequence: 'MMMMAKA'};
assert.equal(alphaFoldMapping(valid, 'TEST', [6]).size, 0, 'Isoform never replaced with canonical');
const mapped = alphaFoldMapping(valid, 'TEST-2', [1, 5, 6, 7, 8]);
assert.deepEqual([...mapped.keys()], [5, 6, 7]);
assert.equal(mapped.get(6)[0].labelResidue, 2);
assert.equal(mapped.get(6)[0].aminoAcid, 'K');
assert.equal(alphaFoldMapping({...valid, sequence: 'KK'}, 'TEST-2', [6]).size, 0);
const fragment = [{chain:'A',resi:100,atom:'CA',resn:'ALA'},{chain:'A',resi:101,atom:'CA',resn:'LYS'},{chain:'A',resi:102,atom:'CA',resn:'ALA'}];
assert(normalizeAlphaFoldAtoms(fragment,valid));
assert.deepEqual(fragment.map(a=>a.lresi),[1,2,3]);
assert(!normalizeAlphaFoldAtoms(fragment.slice(1),valid));
assert(!normalizeAlphaFoldAtoms(fragment,{...valid,sequence:'AAA'}));
assert(!normalizeAlphaFoldAtoms(fragment.map(a=>({...a,icode:'A'})),valid));
for (const first of [1, 100]) {
  const coordinates = fragment.map((a, i) => ({...a, index:i, resi:first+i, x:i, y:0, z:0}));
  assert(normalizeAlphaFoldAtoms(coordinates, valid));
  const residue = resolveResidue(mapped.get(6), indexAtoms(coordinates));
  assert.equal(residue.status, 'mapped');
  assert.equal(residue.entry.authorResidue, String(first + 1), 'Fragment author number comes from coordinates, not UniProt');
  assert.equal(residue.entry.position, 6);
  assert.deepEqual(residue.selection.index, [1]);
}
assert.equal(resolveResidue([entry], indexAtoms([{...atom, x:NaN}])).status, 'unobserved');
console.log('PASS: exact accessions, fragment offsets, modified lysine, absent atoms, ambiguity, mismatches, and author insertion-code preservation.');
