// Resolve coordinates conservatively: accession, label chain and label residue
// must agree before a source annotation can be drawn on structure atoms.
const lysineNames = new Set(['LYS', 'ALY', 'MLY', 'MLZ', 'M3L', 'KCX']);
const aminoAcids = {ALA:'A',ARG:'R',ASN:'N',ASP:'D',CYS:'C',GLN:'Q',GLU:'E',GLY:'G',HIS:'H',ILE:'I',LEU:'L',LYS:'K',MET:'M',PHE:'F',PRO:'P',SER:'S',THR:'T',TRP:'W',TYR:'Y',VAL:'V',SEC:'U',PYL:'O',UNK:'X'};

export function parseSifts(xml, accession, chain, segments) {
  if (xml.querySelector('parsererror')) throw new Error('Invalid SIFTS residue mapping.');
  const labels = new Set(segments.filter(s => s.chain_id === chain).map(s => s.struct_asym_id));
  const result = new Map();
  for (const entity of xml.getElementsByTagName('entity')) {
    const labelChain = entity.getAttribute('entityId');
    if (!labels.has(labelChain)) continue;
    for (const residue of entity.getElementsByTagName('residue')) {
      const refs = [...residue.getElementsByTagName('crossRefDb')];
      const pdb = refs.find(r => r.getAttribute('dbSource') === 'PDB' && r.getAttribute('dbChainId') === chain);
      const uni = refs.filter(r => r.getAttribute('dbSource') === 'UniProt' && r.getAttribute('dbAccessionId') === accession);
      if (!pdb) continue;
      for (const ref of uni) {
        const position = Number(ref.getAttribute('dbResNum'));
        if (!Number.isInteger(position) || position < 1) continue;
        const entry = {
          position, chain, labelChain, labelResidue: Number(residue.getAttribute('dbResNum')),
          authorResidue: pdb.getAttribute('dbResNum'), residueName: pdb.getAttribute('dbResName'),
          aminoAcid: ref.getAttribute('dbResName'),
          observed: ![...residue.getElementsByTagName('residueDetail')].some(d => d.textContent.trim() === 'Not_Observed') && pdb.getAttribute('dbResNum') !== 'null',
        };
        if (!result.has(position)) result.set(position, []);
        const entries = result.get(position);
        if (!entries.some(r => r.labelChain === entry.labelChain && r.labelResidue === entry.labelResidue)) entries.push(entry);
      }
    }
  }
  return result;
}

export function alphaFoldMapping(meta, accession, positions) {
  const result = new Map();
  if (meta.uniprotAccession !== accession) return result;
  const start = Number(meta.uniprotStart), end = Number(meta.uniprotEnd), sequence = meta.sequence;
  if (!Number.isInteger(start) || start < 1 || !Number.isInteger(end) || end < start || typeof sequence !== 'string' || sequence.length !== end - start + 1) return result;
  if (meta.uniprotSequence && meta.uniprotSequence.slice(start - 1, end) !== sequence) return result;
  for (const position of positions) {
    if (position < start || position > end) continue;
    result.set(position, [{position, labelChain: meta.chainId || 'A', labelResidue: position - start + 1,
      chain: meta.chainId || 'A', authorResidue: null, residueName: 'LYS',
      aminoAcid: sequence[position - start], observed: true}]);
  }
  return result;
}

export function normalizeAlphaFoldAtoms(atoms, meta) {
  const chain = meta.chainId || 'A';
  const residues = atoms.filter(a => a.chain === chain && a.atom === 'CA').sort((a, b) => a.resi - b.resi);
  const first = residues[0]?.resi;
  // A full, consecutive sequence match validates numbering even for fragments
  // whose deposited atom numbers start at 1 instead of the UniProt offset.
  if (!residues.length || residues.length !== meta.sequence?.length || residues.some((a, i) => a.resi !== first + i || aminoAcids[a.resn] !== meta.sequence[i] || String(a.icode || '').trim())) return false;
  for (const atom of atoms) if (atom.chain === chain) {atom.lchain = chain; atom.lresi = atom.resi - first + 1;}
  return true;
}

export function indexAtoms(atoms) {
  const result = new Map();
  for (const atom of atoms) {
    const key = `${atom.lchain}:${Number(atom.lresi)}`;
    if (!result.has(key)) result.set(key, []);
    result.get(key).push(atom);
  }
  return result;
}

export function resolveResidue(entries, atomsByResidue) {
  if (!entries?.length) return {status: 'outside', message: 'No exact-accession residue mapping in this chain.'};
  if (entries.length !== 1) return {status: 'ambiguous', message: 'Multiple residue correspondences; highlighting is withheld.'};
  const entry = entries[0];
  if (!entry.observed) return {status: 'unobserved', message: 'Mapped in sequence, but this residue has no observed coordinates.'};
  if (entry.aminoAcid !== 'K' || !lysineNames.has(entry.residueName)) return {status: 'mismatch', message: 'The mapped residue is not a supported lysine or modified lysine.'};
  const atoms = atomsByResidue.get(`${entry.labelChain}:${entry.labelResidue}`) || [];
  if (!atoms.length) return {status: 'unobserved', message: 'No atoms for the mapped residue in the displayed coordinate model.'};
  if (atoms.some(a => ![a.x, a.y, a.z].every(Number.isFinite))) return {status: 'unobserved', message: 'The mapped residue has invalid atom coordinates.'};
  if (atoms.some(a => a.resn !== entry.residueName || a.chain !== entry.chain)) return {status: 'mismatch', message: 'Mapping and coordinate residue identities disagree; highlighting is withheld.'};
  const anchor = atoms.find(a => a.atom === 'CA') || atoms[0];
  const resolvedEntry = entry.authorResidue == null ? {...entry, authorResidue: `${anchor.resi}${String(anchor.icode || '').trim()}`} : entry;
  return {status: 'mapped', entry: resolvedEntry, atoms, anchor, selection: {index: atoms.map(a => a.index)}};
}
