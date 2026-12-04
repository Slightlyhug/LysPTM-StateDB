import {readJSON,cachedJSON,bucket,toTSV,number} from './data.js';
import {INDEX_COLUMNS,CONFIDENCE_LEVELS,EVENT_STATUSES,truthy,filterKinaseIndex,filterAtlasNodes,filterEventRows,filterComparisons} from './kinase-data.js';

const e=value=>String(value??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=n=>Number(n).toLocaleString('en-US');
const numText=value=>{const n=number(value);return n===null?'—':(Math.abs(n)>0&&Math.abs(n)<.001?n.toExponential(2):Number(n.toPrecision(4)).toString());};
const level=(value)=>`<span class="source-pill">${e(value||'N/R')}</span>`;
const statusTag=value=>`<span class="direction ${value==='ACTIVATED'?'up':value==='INHIBITED'?'down':'unknown'}">${e(value||'N/R')}</span>`;
const orthoTag=value=>truthy(value)?'<span class="direction up">supported</span>':'<span class="muted">—</span>';
const href=q=>'#kinases'+(Object.values(q).some(v=>v!==undefined&&v!==null&&v!=='')?'?'+new URLSearchParams(Object.entries(q).filter(([,v])=>v!==undefined&&v!==null&&v!=='')).toString():'');
const link=(q,label,cls='')=>`<a class="${cls}" href="${e(href(q))}">${label}</a>`;
const external=(url,label)=>`<a href="${e(url)}" target="_blank" rel="noopener">${e(label)} ↗</a>`;
const noResults=(title,detail)=>`<div class="empty"><h3>${e(title)}</h3><p>${e(detail)}</p></div>`;
const options=(values,current)=>values.map(([value,label])=>`<option value="${e(value)}"${String(current||'')===value?' selected':''}>${e(label)}</option>`).join('');
function field(name,label,value,placeholder='',type='text',extra='') {return `<label class="field"><span>${e(label)}</span><input name="${name}" type="${type}" value="${e(value||'')}" placeholder="${e(placeholder)}"${type==='number'?' min="0" step="any"':''} ${extra}></label>`;}
function dropdown(name,label,values,current) {return `<label class="field"><span>${e(label)}</span><select name="${name}">${options(values,current)}</select></label>`;}
function checkbox(name,label,value,checked) {return `<label class="human-checkbox"><input type="checkbox" name="${name}" value="${value}"${checked?' checked':''}>${e(label)}</label>`;}
function pageControls(total,q,key='page',size=25) {
  const max=Math.max(1,Math.ceil(total/size)),page=Math.min(max,Math.max(1,parseInt(q[key],10)||1)),start=(page-1)*size;
  return {start,page,html:`<div class="pagination"><span>${total?`${fmt(start+1)}–${fmt(Math.min(start+size,total))} of ${fmt(total)}`:'0 results'}</span><form class="page-jump" data-page-jump data-page-key="${key}"><label><span>Page</span><input type="number" name="page" aria-label="Page number" inputmode="numeric" min="1" max="${max}" step="1" value="${page}" required><span>/ ${fmt(max)}</span></label><button type="submit">Go</button></form><div class="pagination-buttons">${link({...q,[key]:page-1},'← Previous',`button secondary small ${page<=1?'is-disabled':''}`)}${link({...q,[key]:page+1},'Next →',`button secondary small ${page>=max?'is-disabled':''}`)}</div></div>`};
}
function actionBar(title,detail,exportId) {return `<div class="results-toolbar"><div><h2>${e(title)}</h2><p>${e(detail)}</p></div><div class="toolbar-actions">${exportId?`<button class="button secondary small" data-kinase-export="${exportId}"><img src="assets/vendor/download.svg" alt="">Export TSV</button>`:''}<button class="button secondary small" data-share>Copy link ↗</button></div></div>`;}
function exportFile(columns,rows,name) {
  const object=URL.createObjectURL(new Blob([toTSV(columns,rows)],{type:'text/tab-separated-values;charset=utf-8'}));
  const a=document.createElement('a');a.href=object;a.download=`LysPTM-kinase-${name}.tsv`;a.click();setTimeout(()=>URL.revokeObjectURL(object),1000);
}

let manifestPromise,indexPromise,comparisonsPromise;
let events;
const loadManifest=()=>manifestPromise??=(readJSON('kinase/manifest.json').catch(err=>{manifestPromise=null;throw err;}));
const loadIndex=()=>indexPromise??=(readJSON('kinase/index.json.gz').catch(err=>{indexPromise=null;throw err;}));
const loadComparisons=()=>comparisonsPromise??=(readJSON('kinase/comparisons.json.gz').catch(err=>{comparisonsPromise=null;throw err;}));

function tabs(q) {
  return `<nav class="human-tabs" aria-label="Kinase views">${[['','By kinase'],['studies','By study & condition'],['sources','Sources & downloads']].map(([tab,label])=>link({...q,tab:tab||undefined,gene:undefined,ctx:undefined,page:undefined,apage:undefined,epage:undefined,cpage:undefined},label,(q.tab||'')===tab?'active':'')).join('')}</nav>`;
}
function statsBand(cat) {
  const s=cat.stats;
  return `<div class="human-release"><span><strong>${fmt(s.kinases)}</strong> kinases</span><span><strong>${fmt(s.atlas_nodes)}</strong> atlas nodes across ${fmt(s.atlas_backgrounds)} backgrounds</span><span><strong>${fmt(s.events)}</strong> activity records in ${fmt(s.comparisons)} comparisons</span><span><strong>${fmt(s.curated_nodes)}</strong> curated nodes</span><a href="#kinases?tab=sources">Sources & downloads ↗</a></div>`;
}

// -- By kinase -----------------------------------------------------------------
function filters(q) {
  return `<aside class="filter-panel human-filter"><h2>Perturbation kinases</h2><form class="filters" data-kinase-query>
  ${field('q','Kinase / group / UniProt',q.q,'e.g. AKT1, CMGC, P31749')}
  ${dropdown('sort','Kinase ranking',[['','Most activity records'],['atlas','Most atlas backgrounds'],['curated','Most curated nodes'],['gene','Gene name']],q.sort)}
  ${checkbox('hasatlas','With an atlas node','1',q.hasatlas==='1')}
  ${checkbox('ortho','With orthogonal support','1',q.ortho==='1')}
  ${checkbox('curated','In the curated set','1',q.curated==='1')}
  <button class="button" type="submit">Apply filters →</button>${link({tab:q.tab},'Reset search','reset')}</form><div class="filter-hint">Confidence levels are a hierarchical reconstruction (M1–M6). Orthogonal support reflects a cell-line kinome baseline context and is not asserted to raise confidence.</div></aside>`;
}
function directoryTable(index,q,setExport) {
  const rows=filterKinaseIndex(index,q),pg=pageControls(rows.length,q);
  setExport('kinases',INDEX_COLUMNS,rows.map(p=>[...p]),'catalog');
  return `<div class="result-card">${actionBar(`${fmt(rows.length)} kinases`,'Association strength between a kinase and the lysine modifications observed under perturbation.','kinases')}${rows.length?`<div class="table-wrap"><table><thead><tr><th>Kinase</th><th>Group / family</th><th>Tissue backgrounds</th><th>Best confidence</th><th>Orthogonal</th><th>Activity records</th><th>Curated</th></tr></thead><tbody>${rows.slice(pg.start,pg.start+25).map(p=>`<tr><td>${link({...q,gene:p[0],page:undefined},e(p[0]),'mono')}<small class="human-cell-sub">${p[1]?e(p[1]):'No UniProt'}</small></td><td>${e(p[2])}<small class="human-cell-sub">${e(p[3]||'—')}</small></td><td>${fmt(p[4])}<small class="human-cell-sub">${fmt(p[5])} high · ${fmt(p[6])} med · ${fmt(p[7])} low</small></td><td>${(p[5]+p[6]+p[7])?`<span class="ptm-badge multi">${numText(p[9])}</span>`:'<span class="muted">—</span>'}<small class="human-cell-sub">${fmt(p[8])} high (conf v3)</small></td><td>${p[10]?fmt(p[10]):'<span class="muted">—</span>'}</td><td>${fmt(p[11])}<small class="human-cell-sub">${fmt(p[12])} act · ${fmt(p[13])} inh · ${fmt(p[14])} ns</small></td><td>${p[15]?fmt(p[15]):'<span class="muted">—</span>'}</td></tr>`).join('')}</tbody></table></div>`:noResults('No matching kinases','Try a shorter gene name or a different group. A missing kinase is limited coverage, not a negative observation.')}${pg.html}</div>`;
}
async function byKinase(el,index,q,cat,isCurrent,setExport) {
  if(q.gene){
    const row=index.find(p=>p[0]===q.gene);
    if(!row){el.innerHTML=noResults('Kinase absent from this layer','Search the catalogue for an exact gene name. Aliases are not silently remapped.');return;}
    const key=bucket(q.gene);
    const [atlasShard,eventShard,curated]=await Promise.all([cachedJSON(`kinase/atlas/${key}.json.gz`),cachedJSON(`kinase/events/${key}.json.gz`),cachedJSON('kinase/curated.json.gz')]);if(!isCurrent())return;
    const nodes=atlasShard[q.gene]||[],ev=eventShard[q.gene]||[],cur=curated.filter(c=>c.kinase_gene===q.gene);
    el.innerHTML=profileHeader(row,q,cat)+profileViews(nodes,ev,cur,q,setExport);
    return;
  }
  el.innerHTML=statsBand(cat)+directoryTable(index,q,setExport);
}
function profileHeader(p,q,cat) {
  const uniprot=p[1]?external('https://www.uniprot.org/uniprotkb/'+encodeURIComponent(p[1])+'/entry','UniProt'):'';
  return `<div class="scope-header human-profile"><span class="eyebrow">PERTURBATION KINASE · ASSOCIATION RECONSTRUCTION</span><h2><span class="mono">${e(p[0])}</span><span class="gene">${e(p[2]||'')}${p[3]?' · '+e(p[3]):''}</span></h2><p>${p[1]?`UniProt <span class="mono">${e(p[1])}</span> · `:''}${fmt(p[4])} tissue backgrounds · ${fmt(p[11])} activity records · ${fmt(p[15])} curated nodes</p><div class="scope-actions">${uniprot}<a href="#human?q=${encodeURIComponent(p[0])}">Human predictions →</a><a href="#states?q=${encodeURIComponent(p[0])}">Reported PTM states →</a><a href="#perturbations?mode=proteins&q=${encodeURIComponent(p[0])}">Perturbation responses →</a>${link({...q,gene:undefined,page:undefined},'← Kinases')}</div></div><div class="human-interpretation">Kinase “activity” here is the strength of the association between the kinase and the lysine modifications observed under perturbation; the perturbation data contain no Ser/Thr/Tyr phosphorylation, so classical KSEA is unavailable.</div>`;
}
function profileViews(nodes,ev,cur,q,setExport) {
  return atlasSection(nodes,q,setExport)+eventSection(ev,q,setExport)+curatedSection(cur,q,setExport);
}
function atlasSection(nodes,q,setExport) {
  const rows=filterAtlasNodes(nodes,q),pg=pageControls(rows.length,q,'apage');
  setExport('atlas',['background',...manifestAtlasFields],rows.map(node=>[node.background,...manifestAtlasFields.map(f=>node[f])]));
  return `<div class="result-card">${actionBar(`${fmt(rows.length)} atlas nodes`,'Kinase-by-background reconstruction. Confidence is hierarchical (M1–M6); the −v3 value folds orthogonal evidence at weight 0.5.','atlas')}
    <form class="human-inline-filters" data-kinase-local><input type="hidden" name="gene" value="${e(q.gene)}">
      ${field('background','Background / tissue',q.background,'e.g. HEK293, liver')}
      ${dropdown('bgconfidence','Confidence level',[['','All levels'],...CONFIDENCE_LEVELS.map(l=>[l,l])],q.bgconfidence)}
      ${checkbox('bgortho','With orthogonal support','1',q.bgortho==='1')}
      <button class="button small" type="submit">Filter</button>
    </form>
    ${rows.length?`<div class="table-wrap"><table><thead><tr><th>Background</th><th>Tissue</th><th>Events (sig)</th><th>Mean z</th><th>Mean |log₂FC|</th><th>Reprogr.</th><th>Confidence</th><th>Confidence v3</th><th>Orthogonal</th></tr></thead><tbody>${rows.slice(pg.start,pg.start+25).map(node=>`<tr><td>${e(node.background)}</td><td>${e(node.tissue_group||'—')}</td><td>${fmt(node.n_events)} <small class="muted">(${fmt(node.n_sig)})</small></td><td class="mono">${numText(node.mean_z)}</td><td class="mono">${numText(node.mean_abs_lfc)}</td><td class="mono">${numText(node.reprogramming_index)}</td><td>${numText(node.confidence)}<small class="human-cell-sub">${level(node.confidence_level)}</small></td><td>${numText(node.confidence_v3)}<small class="human-cell-sub">${level(node.confidence_level_v3)}</small></td><td>${orthoTag(node.ortho_supported)}</td></tr>`).join('')}</tbody></table></div>`:noResults('No atlas nodes match','Remove a filter. A missing node is limited coverage, not a negative observation.')}${pg.html}</div>`;
}
function eventSection(ev,q,setExport) {
  const rows=filterEventRows(ev,q),pg=pageControls(rows.length,q,'epage');
  setExport('events',['comparison','kinase_gene',...manifestEventFields.slice(0)],rows.map(row=>[row.comparison,q.gene,...manifestEventFields.map(f=>row[f])]));
  return `<div class="result-card">${actionBar(`${fmt(rows.length)} activity records`,'Per-comparison kinase activity. combined_q_bh, fisher_p and status are source-reported by the kinase pipeline.','events')}
    <form class="human-inline-filters" data-kinase-local><input type="hidden" name="gene" value="${e(q.gene)}">
      ${field('event','Comparison / model',q.event,'e.g. HDAC, liver, L2')}
      ${dropdown('status','Activity status',[['','All statuses'],...EVENT_STATUSES.map(s=>[s,s])],q.status)}
      ${checkbox('eventv1','Source-significant (v1)','1',q.eventv1==='1')}
      ${checkbox('eventortho','With orthogonal support','1',q.eventortho==='1')}
      <button class="button small" type="submit">Filter</button>
    </form>
    ${rows.length?`<div class="table-wrap"><table><thead><tr><th>Comparison</th><th>Status</th><th>combined_z</th><th>combined_q (BH)</th><th>Layers</th><th>Best layer (q)</th><th>Cell model</th><th>Orthogonal</th></tr></thead><tbody>${rows.slice(pg.start,pg.start+25).map(row=>`<tr><td>${e(row.comparison)}</td><td>${statusTag(row.status)}</td><td class="mono">${numText(row.combined_z)}</td><td class="mono">${numText(row.combined_q_bh)}</td><td>${e(row.n_layers)} <small class="muted">${e(row.layers||'—')}</small></td><td>${e(row.best_layer||'—')}<small class="human-cell-sub">${numText(row.best_layer_q)}</small></td><td class="compact-line" title="${e(row.cell_model||'')}">${e(row.cell_model||'—')}</td><td>${orthoTag(row.ortho_supported)}</td></tr>`).join('')}</tbody></table></div>`:noResults('No activity records match','Remove a status or orthogonal filter.')}${pg.html}</div>`;
}
function curatedSection(cur,q,setExport) {
  const pg=pageControls(cur.length,q,'cpage');
  setExport('curated',manifestCuratedFields,cur.map(row=>manifestCuratedFields.map(f=>row[f])));
  return `<div class="result-card">${actionBar(`${fmt(cur.length)} curated nodes`,'Curated nodes pair a reconstructed HIGH confidence with orthogonal support. Orthogonal support is not asserted to raise the reconstructed confidence level.','curated')}
    ${cur.length?`<div class="table-wrap"><table><thead><tr><th>Background</th><th>Confidence</th><th>Events (sig)</th><th>Ortho Cscore</th><th>Response status</th><th>Support tier</th><th>Dominant PTM</th></tr></thead><tbody>${cur.slice(pg.start,pg.start+25).map(row=>`<tr><td>${e(row.background)}</td><td>${numText(row.confidence)}<small class="human-cell-sub">${level(row.confidence_level)}</small></td><td>${fmt(row.n_events)} <small class="muted">(${fmt(row.n_sig)})</small></td><td class="mono">${numText(row.ortho_cscore)}</td><td>${e(row.ortho_response_status||'—')}</td><td>${e(row.support_tier||'—')}</td><td>${e(row.dominant_ptm_type||'—')}</td></tr>`).join('')}</tbody></table></div>`:noResults('No curated nodes for this kinase','This kinase is not part of the curated HIGH-plus-orthogonal subset.')}${pg.html}</div>`;
}

// -- By study & condition ------------------------------------------------------
function studiesFilters(q) {
  return `<aside class="filter-panel human-filter"><h2>Source comparisons</h2><form class="filters" data-kinase-query>
  ${field('q','Comparison',q.q,'e.g. HDAC, ATO, liver')}
  ${dropdown('status','Activity status',[['','Any'],['activated','With an activated kinase'],['inhibited','With an inhibited kinase'],['noresponse','No activated/inhibited kinase']],q.status)}
  ${checkbox('ortho','With orthogonal support','1',q.ortho==='1')}
  <button class="button" type="submit">Apply filters →</button>${link({tab:'studies'},'Reset search','reset')}</form><div class="filter-hint">Comparison labels come from the kinase pipeline and are indexed separately from the perturbation-atlas comparison names.</div></aside>`;
}
function studiesTable(comparisons,q,setExport) {
  const rows=filterComparisons(comparisons,q),pg=pageControls(rows.length,q);
  setExport('comparisons',['comparison','rows','activated','inhibited','ns','ortho_supported'],rows.map(c=>[c.comparison,c.rows,c.activated,c.inhibited,c.ns,c.ortho_supported]),'comparisons');
  return `<div class="result-card">${actionBar(`${fmt(rows.length)} source comparisons`,'Choose a comparison to inspect every kinase activity record in it.','comparisons')}${rows.length?`<div class="table-wrap"><table><thead><tr><th>Comparison</th><th>Kinases</th><th>Activated</th><th>Inhibited</th><th>No response</th><th>Orthogonal</th><th></th></tr></thead><tbody>${rows.slice(pg.start,pg.start+25).map(c=>`<tr><td class="study-name mono">${e(c.comparison)}</td><td class="records-count">${fmt(c.rows)}</td><td>${c.activated?`<span class="direction up">${fmt(c.activated)}</span>`:'<span class="muted">0</span>'}</td><td>${c.inhibited?`<span class="direction down">${fmt(c.inhibited)}</span>`:'<span class="muted">0</span>'}</td><td>${fmt(c.ns)}</td><td>${c.ortho_supported?fmt(c.ortho_supported):'<span class="muted">—</span>'}</td><td>${link({...q,ctx:c.id,page:undefined},'Open →')}</td></tr>`).join('')}</tbody></table></div>`:noResults('No matching comparison','Try a shorter condition term or remove a filter.')}${pg.html}</div>`;
}
async function comparisonView(el,comparisons,q,isCurrent,setExport) {
  const ctx=comparisons.find(c=>c.id===q.ctx);if(!ctx){el.innerHTML=noResults('Comparison absent from this layer','Return to the study browser and choose a comparison from the current release.');return;}
  const shard=await cachedJSON(`kinase/comparison-events/${bucket(ctx.comparison)}.json.gz`);if(!isCurrent())return;
  const all=shard[ctx.comparison]||[],rows=filterEventRows(all,q),pg=pageControls(rows.length,q);
  setExport('comparison',['comparison','kinase_gene',...manifestEventFields.slice(0)],rows.map(row=>[row.comparison,row.kinase_gene,...manifestEventFields.map(f=>row[f])]));
  el.innerHTML=`<div class="scope-header"><span class="eyebrow">SOURCE COMPARISON</span><h2 class="mono">${e(ctx.comparison)}</h2><p>${fmt(ctx.rows)} kinase records · ${fmt(ctx.activated)} activated · ${fmt(ctx.inhibited)} inhibited · ${fmt(ctx.ns)} no response · ${fmt(ctx.ortho_supported)} orthogonal</p><div class="scope-actions">${link({...q,ctx:undefined,page:undefined},'← Choose another comparison')}</div></div>
    <div class="result-card">${actionBar(`${fmt(rows.length)} kinase records`,'Every kinase scored in this comparison, with source-reported combined statistics.','comparison')}
      <form class="human-inline-filters" data-kinase-local><input type="hidden" name="ctx" value="${e(q.ctx)}">
        ${field('event','Kinase / model',q.event,'e.g. AKT1, HDAC')}
        ${dropdown('status','Activity status',[['','All statuses'],...EVENT_STATUSES.map(s=>[s,s])],q.status)}
        ${checkbox('eventortho','With orthogonal support','1',q.eventortho==='1')}
        <button class="button small" type="submit">Filter</button>
      </form>
      ${rows.length?`<div class="table-wrap"><table><thead><tr><th>Kinase</th><th>Status</th><th>combined_z</th><th>combined_q (BH)</th><th>Layers</th><th>Best layer (q)</th><th>Orthogonal</th></tr></thead><tbody>${rows.slice(pg.start,pg.start+25).map(row=>`<tr><td>${link({...q,ctx:undefined,gene:row.kinase_gene,page:undefined},e(row.kinase_gene),'mono')}</td><td>${statusTag(row.status)}</td><td class="mono">${numText(row.combined_z)}</td><td class="mono">${numText(row.combined_q_bh)}</td><td>${e(row.n_layers)} <small class="muted">${e(row.layers||'—')}</small></td><td>${e(row.best_layer||'—')}<small class="human-cell-sub">${numText(row.best_layer_q)}</small></td><td>${orthoTag(row.ortho_supported)}</td></tr>`).join('')}</tbody></table></div>`:noResults('No kinase records match','Remove a status or orthogonal filter.')}${pg.html}</div>`;
}

// -- Sources -------------------------------------------------------------------
function sources(cat) {
  return `<section class="human-sources"><h2>Perturbation kinase data sources & downloads</h2><p>The kinase layer is a derived reconstruction, separate from the two Zenodo V1.0 experimental tables. It does not change their counts.</p><div class="table-wrap"><table><thead><tr><th>Table</th><th>Rows</th><th>Content</th><th>Download</th></tr></thead><tbody>
    <tr><td class="mono">tissue_kinase_atlas.tsv</td><td>${fmt(cat.stats.atlas_nodes)}</td><td>Kinase × background reconstruction (M1–M6)</td><td><a href="data/kinase/downloads/tissue-kinase-atlas.tsv.gz" download>TSV.gz ↓</a></td></tr>
    <tr><td class="mono">kinase_activity_status.tsv</td><td>${fmt(cat.stats.events)}</td><td>Per-comparison kinase activity status</td><td><a href="data/kinase/downloads/kinase-activity-status.tsv.gz" download>TSV.gz ↓</a></td></tr>
    <tr><td class="mono">atlas_ortho.tsv</td><td>${fmt(cat.stats.atlas_nodes)}</td><td>Atlas nodes with orthogonal confidence (v3)</td><td><a href="data/kinase/downloads/atlas-ortho.tsv.gz" download>TSV.gz ↓</a></td></tr>
    <tr><td class="mono">event_ortho_annotated.tsv</td><td>${fmt(cat.stats.events)}</td><td>Events with orthogonal annotation</td><td><a href="data/kinase/downloads/event-ortho-annotated.tsv.gz" download>TSV.gz ↓</a></td></tr>
    <tr><td class="mono">orthogonal_validation_nodes.tsv</td><td>${fmt(cat.stats.atlas_nodes)}</td><td>Orthogonal validation per atlas node</td><td><a href="data/kinase/downloads/orthogonal-validation-nodes.tsv.gz" download>TSV.gz ↓</a></td></tr>
    <tr><td class="mono">curated_nodes.tsv</td><td>${fmt(cat.stats.curated_nodes)}</td><td>Curated HIGH + orthogonal subset</td><td><a href="data/kinase/downloads/curated-nodes.tsv.gz" download>TSV.gz ↓</a></td></tr>
    <tr><td class="mono">kinase_catalog.tsv</td><td>${fmt(cat.stats.catalog_kinases)}</td><td>Kinase gene → UniProt catalogue</td><td><a href="data/kinase/downloads/kinase-catalog.tsv.gz" download>TSV.gz ↓</a></td></tr></tbody></table></div><dl class="key-values"><dt>Layer</dt><dd>${e(cat.policy.layer)}</dd><dt>Activity</dt><dd>${e(cat.policy.activity)}</dd><dt>Significance</dt><dd>${e(cat.policy.significance)}</dd><dt>Confidence</dt><dd>${e(cat.policy.confidence)}</dd><dt>Orthogonal</dt><dd>${e(cat.policy.orthogonal)}</dd><dt>Missing data</dt><dd>${e(cat.policy.missing)}</dd></dl><p><a href="data/kinase/manifest.json">Kinase layer manifest, versions & SHA-256 hashes ↗</a></p></section>`;
}

let manifestAtlasFields=[],manifestEventFields=[],manifestCuratedFields=[];
export function disposeKinase() {events?.abort();events=null;}
export async function renderKinase(main,rawQuery,isCurrent) {
  const q={...rawQuery};
  main.innerHTML=`<div class="container page-head"><div class="breadcrumb"><a href="#home">Overview</a> / Perturbation kinase atlas</div><span class="eyebrow">PERTURBATION KINASE · LYSINE-PTM ASSOCIATION</span><h1>Perturbation kinase atlas</h1><p class="lead">Reconstructed kinase–lysine-PTM association strength across backgrounds and perturbations, with optional orthogonal cell-line evidence.</p></div><div class="container loading"><span class="spinner"></span><p>Opening the kinase catalogue…</p></div>`;
  const [cat,index,comparisons]=await Promise.all([loadManifest(),loadIndex(),loadComparisons()]);if(!isCurrent())return;
  manifestAtlasFields=cat.atlas_fields;manifestEventFields=cat.event_fields;
  manifestCuratedFields=['background','kinase_gene','confidence','posterior','confidence_level','n_events','n_sig','layer_agreement','tau_specificity','cv_consistency','matched_cell_line','ortho_cscore','ortho_response_status','support_tier','tissue_group','dominant_ptm_type','dominant_treatment_category','dominant_perturbation_subtype','reprogramming_index','preferred_tissue_group','time_dynamics','n_projects','kinase_uniprot'];
  main.innerHTML=main.querySelector('.page-head').outerHTML+`<div class="container"><div class="tabs">${tabs(q)}</div></div><div id="kinase-results"></div>`;
  const el=main.querySelector('#kinase-results'),exports=new Map();
  const setExport=(id,columns,rows,name)=>exports.set(id,{columns,rows,name});
  events=new AbortController();
  main.addEventListener('click',event=>{const button=event.target.closest('[data-kinase-export]');if(!button||!isCurrent())return;const data=exports.get(button.dataset.kinaseExport);if(data)exportFile(data.columns,data.rows,data.name);},{signal:events.signal});
  main.addEventListener('submit',event=>{const form=event.target.closest('[data-kinase-query]');if(!form||!isCurrent())return;event.preventDefault();const data=Object.fromEntries(new FormData(form));location.hash=href({...data,tab:q.tab||undefined,page:undefined});},{signal:events.signal});
  const bindLocal=()=>el.querySelectorAll('[data-kinase-local]').forEach(form=>form.addEventListener('submit',event=>{event.preventDefault();const data=Object.fromEntries(new FormData(form)),next={...q,...data,page:undefined,apage:undefined,epage:undefined,cpage:undefined};for(const key of ['bgortho','eventv1','eventortho'])if(!data[key])delete next[key];location.hash=href(next);}));
  if(q.tab==='sources'){el.innerHTML=`<div class="container">${sources(cat)}</div>`;return;}
  const inner=document.createElement('div');
  if(q.tab==='studies'){
    if(!q.ctx){el.innerHTML=`<div class="container workspace human-workspace">${studiesFilters(q)}<div class="results-area">${studiesTable(comparisons,q,setExport)}</div></div>`;return;}
    el.appendChild(inner);inner.className='container';await comparisonView(inner,comparisons,q,isCurrent,setExport);
  }else if(q.gene){
    el.appendChild(inner);inner.className='container';await byKinase(inner,index,q,cat,isCurrent,setExport);
  }else{
    el.innerHTML=`<div class="container workspace human-workspace">${filters(q)}</div>`;
    el.querySelector('.workspace').appendChild(inner);inner.className='results-area';await byKinase(inner,index,q,cat,isCurrent,setExport);
  }
  if(isCurrent())bindLocal();
}
