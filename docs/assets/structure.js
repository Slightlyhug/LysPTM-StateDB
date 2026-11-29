import {parseSifts, alphaFoldMapping, normalizeAlphaFoldAtoms, indexAtoms, resolveResidue} from './structure-mapping.js';

const escape = value => String(value ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const positionsOf = rows => [...new Set(rows.map(r => Number(r[2])).filter(n => Number.isInteger(n) && n > 0))].sort((a, b) => a - b);
let libraryPromise, sharedViewer, sharedStage;

export function structurePanel(rows, selected) {
  const positions = positionsOf(rows);
  if (!positions.length) return '';
  return `<section class="structure-panel" data-structure-panel aria-labelledby="structure-title">
    <div class="structure-head"><span class="eyebrow">3D STRUCTURE CONTEXT</span><h2 id="structure-title">Reported sites in three dimensions</h2></div>
    <div class="structure-controls"><label class="field structure-choice"><span>Structure / chain</span><select data-structure-select disabled><option>Not loaded</option></select></label>
    <label class="field structure-site"><span>UniProt site</span><select data-site-select>${positions.map(p => `<option value="${p}"${p === Number(selected) ? ' selected' : ''}>K${p}</option>`).join('')}</select></label>
    <button class="button secondary small" data-load-structure type="button">Load 3D structure</button></div>
    <p class="structure-notice" data-structure-notice role="status" aria-live="polite"></p>
    <div class="structure-body"><div class="structure-viewer" data-structure-viewer aria-label="Interactive protein structure"><div class="structure-placeholder"><strong>PDB experimental structures · AlphaFold predictions</strong><span>Structures and residue mappings are retrieved from public services on request.</span></div></div>
    <aside class="structure-info" data-structure-info aria-live="polite"><h3>Structure mapping</h3><p>Exact accession and observed residue coordinates are required for site highlighting.</p></aside></div>
    <div class="structure-tools"><button class="structure-tool" data-focus-site disabled type="button" aria-label="Focus site" title="Focus site"><img src="assets/vendor/focus.svg" alt=""></button><button class="structure-tool" data-reset-structure disabled type="button" aria-label="Reset view" title="Reset view"><img src="assets/vendor/rotate-ccw.svg" alt=""></button><button class="structure-tool" data-export-structure disabled type="button" aria-label="Export PNG" title="Export PNG"><img src="assets/vendor/download.svg" alt=""></button><label><input type="checkbox" data-rotate-structure disabled> Rotate</label><label><input type="checkbox" data-show-sites checked> All reported sites</label></div>
    <div class="structure-legend"><span><i class="structure-key reported"></i>Reported site</span><span><i class="structure-key selected"></i>Selected site</span><span data-structure-legend>Experimental and predicted structures are labelled separately.</span></div>
    <p class="structure-note">PTM labels describe atlas records, not structural evidence of modification or simultaneous occupancy. Missing coordinates and sequence mismatches are not highlighted. Live structure sources are separate from the archived StateDB release.</p>
  </section>`;
}

async function resource(url, signal, format = 'json') {
  const request = new AbortController();
  const abort = () => request.abort();
  signal.addEventListener('abort', abort, {once: true});
  if (signal.aborted) request.abort();
  const timeout = setTimeout(abort, 30000);
  try {
    const response = await fetch(url, {signal: request.signal});
    if (!response.ok) throw new Error(`${new URL(url).hostname} returned HTTP ${response.status}.`);
    if (format === 'gzip') {
      const bytes = await response.arrayBuffer();
      return new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).text();
    }
    return await response[format]();
  } catch (error) {
    if (request.signal.aborted && !signal.aborted) throw new Error('Structure request timed out. Please retry.');
    throw error;
  } finally {
    clearTimeout(timeout);
    signal.removeEventListener('abort', abort);
  }
}

function library() {
  if (globalThis.$3Dmol) return Promise.resolve(globalThis.$3Dmol);
  if (!libraryPromise) libraryPromise = new Promise((resolve, reject) => {
    const script = document.createElement('script');
    const fail = () => {script.remove(); libraryPromise = null; reject(new Error('The 3D viewer could not be loaded. Please retry.'));};
    const timeout = setTimeout(fail, 30000);
    script.src = new URL('./vendor/3Dmol-min.js', import.meta.url).href;
    script.onload = () => {clearTimeout(timeout); if (globalThis.$3Dmol) resolve(globalThis.$3Dmol); else fail();};
    script.onerror = () => {clearTimeout(timeout); fail();};
    document.head.append(script);
  });
  return libraryPromise;
}

function cleanViewer() {
  if (sharedViewer) {sharedViewer.spin(false); sharedViewer.stopAnimate(); sharedViewer.clear();}
  sharedStage?.remove();
}

export function mountStructure(panel, accession, rows, onSiteChange = () => {}) {
  const query = selector => panel.querySelector(selector);
  const select = query('[data-structure-select]'), site = query('[data-site-select]'), load = query('[data-load-structure]');
  const host = query('[data-structure-viewer]'), info = query('[data-structure-info]'), notice = query('[data-structure-notice]');
  const focus = query('[data-focus-site]'), reset = query('[data-reset-structure]'), save = query('[data-export-structure]');
  const rotate = query('[data-rotate-structure]'), all = query('[data-show-sites]'), legend = query('[data-structure-legend]');
  const positions = positionsOf(rows), labels = new Map();
  for (const row of rows) {
    const p = Number(row[2]);
    if (!labels.has(p)) labels.set(p, new Set());
    String(row[3] || '').split(/[,;|]/).filter(Boolean).forEach(ptm => labels.get(p).add(ptm));
  }
  let alive = true, epoch = 0, request, candidates = [], viewer, current, resolved = new Map(), ready = false, catalogueNotice = '';
  const active = token => alive && panel.isConnected && token === epoch;
  const buttons = enabled => {reset.disabled = save.disabled = rotate.disabled = !enabled; focus.disabled = !enabled;};
  const status = (message, error = false) => {notice.textContent = message; notice.classList.toggle('error', error);};
  const shareSelection = (updateSite = false) => {
    const [route, search = ''] = location.hash.slice(1).split('?'), params = new URLSearchParams(search);
    if (updateSite) {params.set('position', site.value); params.delete('page'); onSiteChange(Number(site.value));}
    if (current) {params.set('structure', current.id); params.set('chain', current.chain);}
    // Preserve filters and route without destroying the current WebGL context.
    history.replaceState(null, '', `#${route}?${params}`);
  };

  function paint(zoom = false) {
    if (!ready || !viewer || !current) return;
    viewer.removeAllLabels();
    const confidenceColor = atom => atom.b >= 90 ? '#0053d6' : atom.b >= 70 ? '#65cbf3' : atom.b >= 50 ? '#ffdb13' : '#ff7d45';
    viewer.setStyle({}, {cartoon: current.alpha ? {colorfunc: confidenceColor} : {color: '#b9c5cb'}});
    if (!current.alpha) {
      viewer.setStyle({chain: current.chain}, {cartoon: {color: '#6d9d88'}});
      viewer.setStyle({hetflag: true, not: {resn: ['HOH', 'DOD']}}, {stick: {colorscheme: 'Jmol', radius: .1}});
    }
    if (all.checked) {
      const indexes = [...resolved.values()].filter(r => r.status === 'mapped').flatMap(r => r.selection.index);
      if (indexes.length) viewer.addStyle({index: indexes}, {stick: {color: '#d99d24', radius: .19}, sphere: {color: '#d99d24', scale: .22}});
    }
    const position = Number(site.value), mapped = resolved.get(position);
    const description = [...(labels.get(position) || [])].map(p => `<span class="ptm-badge">${escape(p)}</span>`).join('');
    let details;
    if (mapped?.status === 'mapped') {
      viewer.addStyle(mapped.selection, {stick: {color: '#bc3e79', radius: .28}, sphere: {color: '#bc3e79', scale: .3}});
      viewer.addLabel(`K${position}`, {position: {x: mapped.anchor.x, y: mapped.anchor.y, z: mapped.anchor.z}, backgroundColor: '#153b3c', fontColor: 'white', fontSize: 13, inFront: true});
      if (zoom) {viewer.zoomTo({within: {distance: 12, sel: mapped.selection}}); viewer.zoom(.8);}
      const entry = mapped.entry;
      details = `<p class="structure-mapped">Observed coordinates mapped</p><dl><dt>UniProt site</dt><dd>${escape(accession)} · K${position}</dd><dt>Author chain / residue</dt><dd>${escape(entry.chain)} / ${escape(entry.authorResidue)}</dd><dt>Coordinate residue</dt><dd>${escape(entry.residueName)}</dd></dl>`;
      if (current.alpha) {
        const score = Number(mapped.anchor.b);
        details = details.replace('Observed coordinates mapped', 'Predicted coordinates mapped');
        details += Number.isFinite(score) ? `<p><strong>Local pLDDT ${score.toFixed(1)} / 100</strong><br>${score < 50 ? 'Very low' : score < 70 ? 'Low' : score < 90 ? 'Confident' : 'Very high'} structure confidence. This is not a PTM probability.</p>` : '<p>Local pLDDT unavailable.</p>';
      }
      focus.disabled = false;
    } else {
      details = `<p class="structure-unmapped">${escape(mapped?.message || 'No exact residue mapping available.')}</p>`;
      focus.disabled = true;
    }
    const mappedCount = [...resolved.values()].filter(r => r.status === 'mapped').length;
    const source = current.alpha ? `https://alphafold.ebi.ac.uk/entry/${encodeURIComponent(accession)}` : `https://www.ebi.ac.uk/pdbe/entry/pdb/${encodeURIComponent(current.id)}`;
    const method = current.alpha ? `AlphaFold predicted model · version ${escape(current.meta.latestVersion ?? 'reported by source')}` : `${escape(current.method)}${current.resolution ? ` · ${escape(current.resolution)} Å` : ''}`;
    info.innerHTML = `<h3>${current.alpha ? 'AlphaFold prediction' : `PDB ${escape(current.id.toUpperCase())}`}</h3><p class="structure-method">${method}</p><h4>K${position}</h4>${details}<div class="structure-ptms">${description}</div><p>${mappedCount} / ${positions.length} reported sites mapped in this chain and coordinate model.</p><a href="${source}" target="_blank" rel="noopener">Open structure source ↗</a>`;
    panel.dataset.mappingStatus = mapped?.status || 'outside';
    panel.dataset.structure = current.id;
    panel.dataset.mappedSites = String(mappedCount);
    legend.innerHTML = current.alpha ? '<span class="confidence-key very-high"></span> pLDDT ≥90 <span class="confidence-key high"></span> 70–90 <span class="confidence-key low"></span> 50–70 <span class="confidence-key very-low"></span> &lt;50' : `Target chain ${escape(current.chain)} in green · other chains in grey`;
    viewer.render();
  }

  async function showStructure() {
    const chosen = candidates[Number(select.value)];
    if (!chosen) return;
    request?.abort(); request = new AbortController(); const token = ++epoch, signal = request.signal;
    ready = false; buttons(false); current = chosen; rotate.checked = false;
    cleanViewer(); host.innerHTML = '<div class="structure-placeholder"><span class="spinner" aria-hidden="true"></span><strong>Loading coordinates and residue mappings…</strong></div>';
    panel.dataset.mappingStatus = 'loading'; panel.dataset.structure = chosen.id;
    status('Loading live structure sources…'); load.disabled = true;
    try {
      const coordinateUrl = chosen.alpha ? chosen.meta.pdbUrl : `https://models.rcsb.org/${encodeURIComponent(chosen.id)}.bcif`;
      const [mol, bytes, mapping] = await Promise.all([
        library(), resource(coordinateUrl, signal, chosen.alpha ? 'text' : 'arrayBuffer'),
        chosen.alpha ? Promise.resolve(alphaFoldMapping(chosen.meta, accession, positions)) : Promise.all([
          resource(`https://ftp.ebi.ac.uk/pub/databases/msd/sifts/xml/${encodeURIComponent(chosen.id)}.xml.gz`, signal, 'gzip'),
          resource(`https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/${encodeURIComponent(chosen.id)}`, signal),
        ]).then(([xml, data]) => parseSifts(new DOMParser().parseFromString(xml, 'application/xml'), accession, chosen.chain, data[chosen.id]?.UniProt?.[accession]?.mappings || [])),
      ]);
      if (!active(token)) return;
      host.replaceChildren();
      if (!sharedStage) {sharedStage = document.createElement('div'); sharedStage.className = 'structure-stage';}
      host.append(sharedStage);
      if (!sharedViewer) sharedViewer = mol.createViewer(sharedStage, {backgroundColor: '#f7faf9', antialias: true, cartoonQuality: 6});
      viewer = sharedViewer; viewer.resize(); viewer.clear();
      const model = viewer.addModel(bytes, chosen.alpha ? 'pdb' : 'bcif', {doAssembly: false, multimodel: false});
      const atoms = model.selectedAtoms({});
      if (!atoms.length) throw new Error('The coordinate file contains no displayable atoms.');
      if (chosen.alpha && !normalizeAlphaFoldAtoms(atoms, chosen.meta)) throw new Error('Prediction coordinates could not be matched to the complete API-reported sequence.');
      const indexed = indexAtoms(atoms);
      resolved = new Map(positions.map(p => [p, resolveResidue(mapping.get(p), indexed)]));
      viewer.setClickable({}, true, atom => {
        if (!alive || !ready) return;
        for (const [p, mapped] of resolved) if (mapped.status === 'mapped' && mapped.selection.index.includes(atom.index)) {site.value = String(p); shareSelection(true); paint(); break;}
      });
      ready = true; buttons(true); viewer.zoomTo(); paint(false); shareSelection();
      status(`Live ${chosen.alpha ? 'AlphaFold prediction' : 'PDB structure and SIFTS mapping'} · retrieved ${new Date().toISOString().slice(0, 10)}${catalogueNotice}`);
      load.textContent = 'Reload structure';
    } catch (error) {
      if (!active(token)) return;
      request.abort(); cleanViewer(); host.innerHTML = '<div class="structure-placeholder"><strong>Structure could not be displayed</strong><span>Choose another structure or retry.</span></div>';
      status(error.message, true); panel.dataset.mappingStatus = 'error'; info.innerHTML = '<h3>Structure unavailable</h3><p>Atlas source records remain available below.</p>'; load.textContent = 'Retry structure';
    } finally {if (active(token)) load.disabled = false;}
  }

  async function lookup() {
    request?.abort(); request = new AbortController(); const token = ++epoch, signal = request.signal;
    load.disabled = true; status('Finding exact-accession structures…');
    const results = await Promise.allSettled([
      resource(`https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/${encodeURIComponent(accession)}`, signal),
      resource(`https://alphafold.ebi.ac.uk/api/prediction/${encodeURIComponent(accession)}`, signal),
    ]);
    if (!active(token)) return;
    const target = Number(site.value), seen = new Set();
    const available = results[0].status === 'fulfilled' ? results[0].value[accession] : [];
    const pdb = (Array.isArray(available) ? available : []).filter(s => s.pdb_id && s.chain_id && Number.isFinite(Number(s.unp_start)) && Number.isFinite(Number(s.unp_end)));
    // Prefer a selected-site fragment to avoid defaulting to a huge complex.
    pdb.sort((a, b) => Number(target >= b.unp_start && target <= b.unp_end) - Number(target >= a.unp_start && target <= a.unp_end) || (Number(a.unp_end) - Number(a.unp_start)) - (Number(b.unp_end) - Number(b.unp_start)) || (Number(a.resolution) || 99) - (Number(b.resolution) || 99));
    candidates = pdb.filter(s => {const key = `${s.pdb_id}:${s.chain_id}`; if (seen.has(key)) return false; seen.add(key); return true;}).map(s => ({id: s.pdb_id.toLowerCase(), chain: s.chain_id, method: s.experimental_method || 'Experimental structure', resolution: s.resolution, start: s.unp_start, end: s.unp_end}));
    const af = results[1].status === 'fulfilled' && Array.isArray(results[1].value) ? results[1].value : [];
    for (const meta of af) if (meta.uniprotAccession === accession && meta.pdbUrl && (meta.entryId || meta.modelEntityId) && !meta.isComplex) candidates.push({id: meta.entryId || meta.modelEntityId, chain: meta.chainId || 'A', alpha: true, meta});
    catalogueNotice = results[0].status === 'rejected' ? ' · PDBe catalogue unavailable; only available predictions are listed.' : results[1].status === 'rejected' ? ' · AlphaFold lookup returned no model or was unavailable.' : '';
    select.innerHTML = candidates.length ? candidates.map((s, i) => `<option value="${i}">${escape(s.alpha ? `AlphaFold prediction · ${s.id}` : `${s.id.toUpperCase()} · chain ${s.chain} · UniProt ${s.start}–${s.end}`)}</option>`).join('') : '<option>No exact-accession structures found</option>';
    select.disabled = !candidates.length;
    load.disabled = false;
    if (!candidates.length) {status('No exact-accession structure is available, or public structure services could not be reached. Isoforms are never silently replaced by canonical accessions.', true); load.textContent = 'Retry lookup'; return;}
    const params = new URLSearchParams(location.hash.split('?')[1] || '');
    const selected = candidates.findIndex(s => s.id.toLowerCase() === String(params.get('structure')).toLowerCase() && s.chain === params.get('chain'));
    if (selected >= 0) select.value = String(selected);
    await showStructure();
  }

  load.addEventListener('click', () => candidates.length ? showStructure() : lookup());
  select.addEventListener('change', showStructure);
  site.addEventListener('change', () => {shareSelection(true); paint(false);});
  focus.addEventListener('click', () => paint(true));
  reset.addEventListener('click', () => {if (ready) {viewer.zoomTo(); viewer.render();}});
  all.addEventListener('change', () => paint());
  rotate.addEventListener('change', () => {if (ready) viewer.spin(rotate.checked ? 'y' : false);});
  save.addEventListener('click', () => {
    if (!ready) return;
    viewer.render(); const a = document.createElement('a'); a.href = viewer.pngURI(); a.download = `${accession}-K${site.value}-${current.id}-${current.chain}.png`; a.click();
  });
  return () => {alive = false; ++epoch; request?.abort(); ready = false; cleanViewer();};
}
