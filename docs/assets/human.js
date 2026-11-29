import {readJSON,cachedJSON,bucket,proteinRows,toTSV} from './data.js';
import {HUMAN_THRESHOLDS,HUMAN_PTMS,thresholdIndex,selectedPTMs,filterHumanProteins,filterPredictionRows,sharedAnnotations} from './human-data.js';

const e=value=>String(value??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=n=>Number(n).toLocaleString('en-US');
const LIBRARIES=[['GO_BP','GO biological process'],['GO_MF','GO molecular function'],['GO_CC','GO cellular component'],['Reactome','Reactome pathways']];
const EXPERIMENTAL=new Set(['EXP','IDA','IPI','IMP','IGI','IEP','HTP','HDA','HMP','HGI','HEP']);
let cataloguePromise,indexPromise,termsPromise,membersPromise;
let graphCleanup;
let events;
const loadCatalogue=()=>cataloguePromise??=(readJSON('human/manifest.json').catch(err=>{cataloguePromise=null;throw err;}));
const loadIndex=()=>indexPromise??=(readJSON('human/index.json.gz').catch(err=>{indexPromise=null;throw err;}));
const loadTerms=()=>termsPromise??=(readJSON('human/terms.json.gz').catch(err=>{termsPromise=null;throw err;}));
const loadMembers=()=>membersPromise??=(readJSON('human/term-members.json.gz').catch(err=>{membersPromise=null;throw err;}));
const href=q=>'#human'+(Object.values(q).some(v=>v!==undefined&&v!=='')?'?'+new URLSearchParams(Object.entries(q).filter(([,v])=>v!==undefined&&v!==null&&v!=='')).toString():'');
const link=(q,label,cls='')=>`<a class="${cls}" href="${e(href(q))}">${label}</a>`;
const badges=value=>String(value).split(';').filter(Boolean).map(p=>`<span class="ptm-badge">${e(p)}</span>`).join('');
const noResults=(title,detail)=>`<div class="empty"><h3>${e(title)}</h3><p>${e(detail)}</p></div>`;
const external=(url,label)=>`<a href="${e(url)}" target="_blank" rel="noopener">${e(label)} ↗</a>`;
const options=(values,current)=>values.map(([value,label])=>`<option value="${e(value)}"${String(current||'')===value?' selected':''}>${e(label)}</option>`).join('');
function field(name,label,value,placeholder='',type='text',extra='') {return `<label class="field"><span>${e(label)}</span><input name="${name}" type="${type}" value="${e(value||'')}" placeholder="${e(placeholder)}" ${extra}></label>`;}
function dropdown(name,label,values,current) {return `<label class="field"><span>${e(label)}</span><select name="${name}">${options(values,current)}</select></label>`;}
function pageControls(total,q,key='page',size=25) {
  const max=Math.max(1,Math.ceil(total/size)),page=Math.min(max,Math.max(1,parseInt(q[key],10)||1)),start=(page-1)*size;
  return {start,page,html:`<div class="pagination"><span>${total?`${fmt(start+1)}–${fmt(Math.min(start+size,total))} of ${fmt(total)}`:'0 results'}</span><form class="page-jump" data-page-jump><label><span>Page</span><input type="number" name="page" aria-label="Page number" inputmode="numeric" min="1" max="${max}" step="1" value="${page}" required><span>/ ${fmt(max)}</span></label><button type="submit">Go</button></form><div class="pagination-buttons">${link({...q,[key]:page-1},'← Previous',`button secondary small ${page<=1?'is-disabled':''}`)}${link({...q,[key]:page+1},'Next →',`button secondary small ${page>=max?'is-disabled':''}`)}</div></div>`};
}
function actionBar(title,detail,exportId) {return `<div class="results-toolbar"><div><h2>${e(title)}</h2><p>${e(detail)}</p></div><div class="toolbar-actions">${exportId?`<button class="button secondary small" data-human-export="${exportId}"><img src="assets/vendor/download.svg" alt="">Export TSV</button>`:''}<button class="button secondary small" data-share>Copy link ↗</button></div></div>`;}
function thresholdTabs(q) {return `<fieldset class="threshold-picker"><legend>OmniK score cutoff · low → high</legend><div class="threshold-options">${HUMAN_THRESHOLDS.map(t=>link({...q,threshold:t,page:undefined},`≥ ${t}`,t===q.threshold?'active':'')).join('')}</div></fieldset>`;}
function filters(q,terms) {
  return `<aside class="filter-panel human-filter"><h2>Human candidates</h2><form class="filters" data-human-query>
  ${field('q','Protein / gene / list',q.q,'e.g. TP53, EP300, P04637')}
  <input type="hidden" name="threshold" value="${q.threshold}">
  ${q.protein?`<input type="hidden" name="protein" value="${e(q.protein)}"><input type="hidden" name="tab" value="${e(q.tab||'sites')}">`:''}
  ${dropdown('scope','Protein scope',[['','Predicted human hubs'],['all','All proteins incl. PPI-only']],q.scope)}
  ${dropdown('min','Minimum predicted PTMs',Array.from({length:6},(_,i)=>[String(i+3),`${i+3} PTM classes at one K`]),q.min||'3')}
  <fieldset class="ptm-checks"><legend>Required PTM calls at one site</legend>${HUMAN_PTMS.map(ptm=>`<label><input type="checkbox" name="ptms" value="${ptm}"${selectedPTMs(q.ptms).includes(ptm)?' checked':''}>${ptm}</label>`).join('')}</fieldset>
  ${field('term','GO / Reactome term',q.term,'GO:0006915 or apoptosis','text','list="human-term-options"')}
  <datalist id="human-term-options">${terms.filter(t=>q.term&&`${t[1]} ${t[2]}`.toLowerCase().includes(q.term.toLowerCase())).slice(0,30).map(t=>`<option value="${e(t[1])}">${e(t[2])}</option>`).join('')}</datalist>
  ${dropdown('connected','PPI coverage',[['','Any coverage'],['1','With PPI partners']],q.connected)}
  ${dropdown('sort','Protein ranking',[['','Multiplicity, then site count'],['degree','PPI degree'],['accession','Accession']],q.sort)}
  ${q.protein?field('position','Residue position',q.position,'e.g. 382','number','min="1" step="1"'):''}
  ${q.protein?dropdown('overlap','Reported-site overlap',[['','All predicted hubs'],['reported','Coordinate in StateDB'],['unreported','Coordinate absent from StateDB']],q.overlap):''}
  <button class="button" type="submit">Apply filters →</button>${link({},'Reset search','reset')}</form></aside>`;
}
function statsBand(cat) {return `<div class="human-release"><span><strong>${fmt(cat.stats[0].proteins)}</strong> predicted human proteins</span><span><strong>${fmt(cat.ppi_edges)}</strong> PPI edges</span><span><strong>${fmt(cat.go_proteins)}</strong> GO-annotated proteins</span><a href="#human?tab=sources">Sources & downloads ↗</a></div>`;}
function termLink(id,terms,q,label) {const term=terms[id];return term?link({...q,protein:undefined,tab:undefined,term:term[1],q:undefined,page:undefined,position:undefined,overlap:undefined},e(label||term[2]),'term-link'):'';}
function exportFile(columns,rows,name) {
  const object=URL.createObjectURL(new Blob([toTSV(columns,rows)],{type:'text/tab-separated-values;charset=utf-8'}));
  const a=document.createElement('a');a.href=object;a.download=`LysPTM-human-${name}.tsv`;a.click();setTimeout(()=>URL.revokeObjectURL(object),1000);
}
function sources(cat) {return `<section class="human-sources"><h2>Human data sources & downloads</h2><p>The human prediction and interaction layer is an additional snapshot, separate from the two Zenodo V1.0 experimental tables.</p><div class="table-wrap"><table><thead><tr><th>Cutoff</th><th>Hub rows</th><th>Proteins</th><th>Original table</th></tr></thead><tbody>${cat.stats.map(s=>`<tr><td>≥ ${s.threshold}</td><td>${fmt(s.sites)}</td><td>${fmt(s.proteins)}</td><td><a href="data/human/downloads/predictions-ge-${s.threshold}.tsv.gz" download>TSV.gz ↓</a></td></tr>`).join('')}<tr><td>PPI > 0.5</td><td>${fmt(cat.ppi_edges)} edges</td><td>${fmt(cat.ppi_proteins)}</td><td><a href="data/human/downloads/ppi-score-gt-0.5.csv.gz" download>CSV.gz ↓</a></td></tr></tbody></table></div><dl class="key-values"><dt>Model predictions</dt><dd>${e(cat.policy.predictions)}</dd><dt>UniProt functions</dt><dd>Reviewed human entries. Release ${e(cat.uniprot.release)}. Retrieved ${e(cat.uniprot.retrieved_at)}. ${external('https://www.uniprot.org','UniProt')}</dd><dt>GO</dt><dd>${e(cat.annotations.GO)} ${external('https://geneontology.org','Gene Ontology')}</dd><dt>Reactome</dt><dd>${e(cat.annotations.Reactome)} ${external('https://reactome.org','Reactome')}</dd><dt>Mapping</dt><dd>${e(cat.policy.mapping)}</dd><dt>Function context</dt><dd>${e(cat.policy.function)}</dd><dt>PPI scope</dt><dd>${e(cat.policy.ppi)}</dd></dl><p><a href="data/human/manifest.json">Human layer manifest, versions & SHA-256 hashes ↗</a></p></section>`;}

async function proteinDirectory(el,index,q,terms,cat,isCurrent,setExport) {
  let members,matchedTerms=[];
  if(q.term){
    const needle=q.term.trim().toLowerCase();matchedTerms=terms.map((t,i)=>({t,i})).filter(({t})=>`${t[1]} ${t[2]}`.toLowerCase().includes(needle));
    const membership=await loadMembers();if(!isCurrent())return;
    members=new Set(matchedTerms.flatMap(({i})=>membership[i]));
  }
  let rows=filterHumanProteins(index,q,members);
  const ti=thresholdIndex(q.threshold),pg=pageControls(rows.length,q);
  setExport('proteins',['uniprot','gene','protein_length','threshold','hub_sites','max_predicted_ptms','ppi_degree','go_terms','reactome_pathways'],rows.map(p=>[p[0],p[1],p[2],q.threshold,p[3][ti],p[4][ti],p[6],p[7],p[8]]),'proteins-ge-'+q.threshold);
  el.innerHTML=thresholdTabs(q)+statsBand(cat)+(q.term?`<div class="human-term-scope">${fmt(matchedTerms.length)} annotation terms match <strong>${e(q.term)}</strong>${matchedTerms.length?`<details><summary>Matched terms</summary><ul>${matchedTerms.slice(0,100).map(({t})=>`<li>${e(t[1])} · ${e(t[2])}</li>`).join('')}</ul></details>`:''}</div>`:'')+`<div class="result-card">${actionBar(`${fmt(rows.length)} human proteins`,`OmniK ≥ ${q.threshold} · minimum ${q.min||3} predicted PTM calls at one lysine · site counts are protein totals at this cutoff`,'proteins')}${rows.length?`<div class="table-wrap"><table><thead><tr><th>Protein / gene</th><th>Hub sites</th><th>Max PTMs / K</th><th>GO / Reactome</th><th>PPI partners</th></tr></thead><tbody>${rows.slice(pg.start,pg.start+25).map(p=>`<tr><td>${link({...q,protein:p[0],tab:'sites',page:undefined},e(p[0]),'mono')}<small class="human-cell-sub">${e(p[1]||'No gene label')}</small></td><td>${fmt(p[3][ti])}</td><td><span class="ptm-badge multi">${p[4][ti]||'—'}</span></td><td>${link({...q,protein:p[0],tab:'function',page:undefined},`${fmt(p[7])} / ${fmt(p[8])}`)}</td><td>${link({...q,protein:p[0],tab:'network',page:undefined},fmt(p[6]))}</td></tr>`).join('')}</tbody></table></div>`:noResults('No matching human proteins','Try another term, accession, cutoff or PTM combination.')}${pg.html}</div>`;
}
function proteinHeader(p,q,cat) {return `<div class="scope-header human-profile"><span class="eyebrow">HUMAN PROTEIN · OMNIK PREDICTIONS</span><h2><span class="mono">${e(p[0])}</span><span class="gene">${e(p[1])}</span></h2><p>${p[2]?fmt(p[2])+' aa · ':''}Exact accession annotation · ${fmt(p[6])} PPI partners</p><div class="scope-actions">${external('https://www.uniprot.org/uniprotkb/'+encodeURIComponent(p[0])+'/entry','UniProt')}<a href="#states?protein=${encodeURIComponent(p[0])}">Reported PTM states →</a><a href="#perturbations?mode=proteins&protein=${encodeURIComponent(p[0])}">Perturbations →</a>${link({...q,protein:undefined,tab:undefined,page:undefined},'← Human proteins')}</div></div>${thresholdTabs(q)}<div class="human-threshold-counts">${cat.thresholds.map((t,i)=>link({...q,threshold:t,page:undefined},`<span>≥ ${t}</span><strong>${fmt(p[3][i])}</strong><small>hub sites · max ${p[4][i]||0} PTMs/K</small>`,q.threshold===t?'active':'')).join('')}</div><nav class="human-tabs" aria-label="Protein views">${[['sites','Predicted sites'],['function','Function · GO · Reactome'],['network','PPI network']].map(([tab,label])=>link({...q,tab,page:undefined},label,(q.tab||'sites')===tab?'active':'')).join('')}</nav>`;}
function annotationSummary(annotation) {
  if(!annotation)return '';
  const text=(annotation.function||'').replace(/^FUNCTION: /,''),split=text.length>1000?text.lastIndexOf(' ',800):-1;
  const summary=split>0?`<p>${e(text.slice(0,split))}…</p><details><summary>Full UniProt function summary</summary><p>${e(text)}</p></details>`:text?`<p>${e(text)}</p>`:'<p class="muted">No reviewed UniProt function summary is available for this exact accession.</p>';
  return `<div class="human-function-summary">${annotation.name?`<h3>${e(annotation.name)}</h3>`:''}${summary}${annotation.location?`<details><summary>Subcellular location</summary><p>${e(annotation.location.replace(/^SUBCELLULAR LOCATION: /,''))}</p></details>`:''}</div>`;
}
function scoreHeatmap(rows,cat,q) {
  if(!rows.length)return '';
  const ix=Object.fromEntries(cat.columns.map((c,i)=>[c,i])),selected=rows.slice(0,120),cell=26,width=105+selected.length*cell,height=252;
  return `<div class="human-heatmap"><div class="chart-header"><h3>PTM score matrix</h3><span>${rows.length>120?'First 120 of '+fmt(rows.length):fmt(rows.length)} filtered sites</span></div><div class="heatmap-scroll"><svg viewBox="0 0 ${width} ${height}" width="${width}" height="${height}" role="img" aria-label="Eight PTM scores at each filtered lysine; outlined calls meet the selected cutoff">${HUMAN_PTMS.map((ptm,pi)=>`<text x="0" y="${30+pi*25}" font-size="12" fill="#435e59">${ptm}</text>${selected.map((r,j)=>{const score=Number(r[ix['score_'+ptm]]),call=r[ix['call_'+ptm]]==='1';return `<a href="${e(href({...q,position:r[ix.position],page:undefined}))}"><title>K${r[ix.position]} · ${ptm}: ${r[ix['score_'+ptm]]} · ${call?'called':'below cutoff'}</title><rect x="${77+j*cell}" y="${15+pi*25}" width="21" height="20" rx="2" fill="${call?'#14665c':'#dde5e5'}" fill-opacity="${call?.3+.7*score:1}" stroke="${call?'#0b4a43':'#cad5d3'}"/></a>`;}).join('')}`).join('')}${selected.map((r,j)=>`<text transform="translate(${89+j*cell},224) rotate(55)" font-size="10" fill="#60736a">K${r[ix.position]}</text>`).join('')}</svg></div><div class="heatmap-key"><i></i>Score meets ≥ ${q.threshold}<span class="heatmap-low"></span>Below cutoff</div></div>`;
}
async function sitesView(el,p,q,cat,index,isCurrent,setExport) {
  const [shard,observed]=await Promise.all([cachedJSON(`human/predictions/${q.threshold}/${bucket(p[0])}.json.gz`),proteinRows('states',p[0])]);if(!isCurrent())return;
  const all=shard[p[0]]||[],observedMap=new Map();for(const row of observed){const position=Number(row[2]);if(!observedMap.has(position))observedMap.set(position,new Set());for(const ptm of row[3].split(','))observedMap.get(position).add(ptm);}
  const rows=filterPredictionRows(all,cat.columns,q,new Set(observedMap.keys())),ix=Object.fromEntries(cat.columns.map((c,i)=>[c,i])),pg=pageControls(rows.length,q);
  setExport('sites',cat.columns,rows,`${p[0]}-sites-ge-${q.threshold}`);
  el.innerHTML=`<div class="human-interpretation">OmniK model predictions · a score cutoff does not establish simultaneous occupancy. GO and pathways describe protein-level context.</div>`+scoreHeatmap(rows,cat,q)+`<div class="result-card">${actionBar(`${fmt(rows.length)} predicted hub sites`,`≥ ${q.threshold} · eight original task scores · original source fields retained in export`,'sites')}${rows.length?`<div class="table-wrap"><table class="human-site-table"><thead><tr><th>Lysine</th><th>Predicted PTMs</th><th>PTMs / K</th><th>StateDB coordinate</th><th>pLDDT</th><th>Scores / source</th></tr></thead><tbody>${rows.slice(pg.start,pg.start+25).map((row,offset)=>{const pos=Number(row[ix.position]),reported=observedMap.get(pos);return `<tr><td>${link({...q,position:pos,page:undefined},'K'+pos,'mono')}</td><td>${badges(row[ix.hub_ptm_types])}</td><td>${row[ix.hub_ptm_count]}</td><td>${reported?`<a href="#states?protein=${encodeURIComponent(p[0])}&position=${pos}">${e([...reported].join(', '))} ↗</a>`:'<span class="muted">Not in source table</span>'}</td><td>${Number(row[ix.plddt]).toFixed(1)}</td><td><button class="row-action" data-human-record="${pg.start+offset}">Inspect scores ↗</button></td></tr>`;}).join('')}</tbody></table></div>`:noResults('No predicted hubs match','This cutoff file contains only hub sites. Absence here does not imply no modification or no model score.')}${pg.html}</div>`;
  el.querySelectorAll('[data-human-record]').forEach(button=>button.addEventListener('click',()=>{
    const row=rows[Number(button.dataset.humanRecord)],dialog=document.getElementById('record-dialog');
    document.getElementById('dialog-title').textContent=`${p[0]} · K${row[ix.position]} · OmniK ≥ ${q.threshold}`;
    document.getElementById('record-content').innerHTML=`<div class="human-score-list">${HUMAN_PTMS.map(ptm=>{const score=Number(row[ix['score_'+ptm]]);return `<div><strong>${ptm}</strong><meter min="0" max="1" value="${score}" aria-label="${ptm} score"></meter><span class="mono">${e(row[ix['score_'+ptm]])}</span><span>${row[ix['call_'+ptm]]==='1'?'Called':'Below cutoff'}</span></div>`;}).join('')}</div><dl class="key-values">${cat.columns.map((col,i)=>`<dt>${e(col)}</dt><dd>${e(row[i])}</dd>`).join('')}</dl>`;dialog.showModal();
  }));
}
async function functionView(el,p,q,cat,terms,isCurrent,setExport) {
  const shard=await cachedJSON(`human/annotations/${bucket(p[0])}.json.gz`);if(!isCurrent())return;
  const annotation=shard[p[0]]||{go:[],reactome:[]};
  const needle=String(q.annotation||'').toLowerCase(),items=[...annotation.go,...annotation.reactome].filter(item=>{
    const term=terms[item[0]];if(q.library&&term[0]!==q.library)return false;
    if(q.experimental==='1'&&(term[0]==='Reactome'||!item[1].split(';').some(code=>EXPERIMENTAL.has(code))))return false;
    return !needle||`${term.join(' ')} ${item[1]} ${item[2]||''}`.toLowerCase().includes(needle);
  });
  const pg=pageControls(items.length,q);
  setExport('annotations',['uniprot','library','term_id','term_name','evidence_codes','references'],items.map(item=>[p[0],...terms[item[0]],item[1],item[2]||'']),p[0]+'-annotations');
  const referenceLink=ref=>/^PMID:\d+$/.test(ref)?external('https://pubmed.ncbi.nlm.nih.gov/'+ref.slice(5)+'/',ref):e(ref);
  const references=value=>{
    const refs=String(value||'').split(';').filter(Boolean);
    return refs.slice(0,3).map(referenceLink).join('; ')+(refs.length>3?`<details><summary>${refs.length-3} more references</summary>${refs.slice(3).map(referenceLink).join('; ')}</details>`:'')||'—';
  };
  el.innerHTML=annotationSummary(annotation)+`
    <form class="human-inline-filters" data-human-local><input type="hidden" name="tab" value="function">
      ${field('annotation','Annotation search',q.annotation,'Term, ID, evidence or reference')}
      ${dropdown('library','Library',[['','All libraries'],...LIBRARIES],q.library)}
      <label class="human-checkbox"><input type="checkbox" name="experimental" value="1"${q.experimental==='1'?' checked':''}>Experimental GO evidence</label>
      <button class="button small" type="submit">Filter</button>
    </form>
    <div class="human-interpretation">Direct exact-accession annotations · ${cat.annotations.Reactome} Protein function annotations do not assign a function to an individual predicted lysine.</div>
    <div class="result-card">
      ${actionBar(`${fmt(items.length)} functional annotations`,`${fmt(annotation.go.length)} GO terms · ${fmt(annotation.reactome.length)} Reactome pathways`,'annotations')}
      ${items.length?`<div class="table-wrap"><table class="human-annotation-table"><thead><tr><th>Library</th><th>Term / pathway</th><th>Evidence</th><th>References</th></tr></thead><tbody>
        ${items.slice(pg.start,pg.start+25).map(item=>{const t=terms[item[0]];return `<tr><td>${e(t[0])}</td><td>${termLink(item[0],terms,q)}<small class="human-cell-sub">${external(t[0]==='Reactome'?'https://reactome.org/content/detail/'+t[1]:'https://amigo.geneontology.org/amigo/term/'+t[1],t[1])}</small></td><td>${e(item[1])}</td><td class="human-references">${references(item[2])}</td></tr>`;}).join('')}
      </tbody></table></div>`:noResults('No annotations match','No annotation is transferred from another accession or isoform. Try another library or remove the evidence filter.')}
      ${pg.html}
    </div>`;
}
function mountNetwork(container,uid,partners,index,q,cytoscape) {
  const lookup=new Map(index.map(p=>[p[0],p])),ti=thresholdIndex(q.threshold),tooltip=container.parentElement.querySelector('[data-network-tooltip]');
  // The graph is an ego neighborhood. Edges between partners are not inferred.
  const chosen=partners.filter(([id])=>id!==uid).slice(0,20),nodeIds=[uid,...chosen.map(([id])=>id)];
  const cy=cytoscape({container,elements:[...nodeIds.map(id=>({data:{id,label:lookup.get(id)?.[1]||id,color:id===uid?'#153b3c':lookup.get(id)?.[3][ti]>0?'#167a68':'#9e647f'}})),...chosen.map(([id,score],i)=>({data:{id:'edge-'+i,source:uid,target:id,score}}))],
    layout:{name:'concentric',concentric:node=>node.id()===uid?2:1,levelWidth:()=>1,minNodeSpacing:22,avoidOverlap:true,padding:38},
    minZoom:.2,maxZoom:4,wheelSensitivity:.15,
    style:[{selector:'node',style:{'background-color':'data(color)',label:'data(label)',width:18,height:18,'font-size':11,color:'#435e59','text-valign':'bottom','text-margin-y':6,'text-wrap':'ellipsis','text-max-width':90,'text-background-color':'#fff','text-background-opacity':.85,'text-background-padding':2}},
      {selector:`node[id = "${uid}"]`,style:{width:32,height:32,'font-weight':650}},
      {selector:'edge',style:{width:1,'line-color':'#bfceca','curve-style':'straight'}},
      {selector:':selected',style:{'border-width':3,'border-color':'#be863b'}}]});
  const describe=node=>{const p=lookup.get(node.id()),edge=node.connectedEdges().first();tooltip.textContent=`${node.id()}${p?.[1]?' · '+p[1]:''}${node.id()!==uid&&edge.length?' · score '+Number(edge.data('score')).toFixed(4):''}`;};
  cy.on('mouseover','node',event=>{container.style.cursor='pointer';describe(event.target);});
  cy.on('mouseout','node',()=>{container.style.cursor='default';tooltip.textContent='';});
  cy.on('tap','node',event=>{const id=event.target.id();if(id!==uid)location.hash=href({...q,protein:id,position:undefined,page:undefined});});
  const reset=()=>cy.fit(undefined,38),button=container.parentElement.querySelector('[data-network-reset]');button.addEventListener('click',reset);
  const zoomButtons=[];
  for(const [name,factor] of [['in',1.3],['out',1/1.3]]){
    const zoomButton=document.createElement('button');zoomButton.type='button';zoomButton.className='icon-button human-icon';zoomButton.title=`Zoom ${name}`;zoomButton.setAttribute('aria-label',`Zoom ${name}`);zoomButton.innerHTML=`<img src="assets/vendor/zoom-${name}.svg" alt="">`;
    const handler=()=>cy.zoom({level:Math.min(4,Math.max(.2,cy.zoom()*factor)),renderedPosition:{x:container.clientWidth/2,y:container.clientHeight/2}});
    zoomButton.addEventListener('click',handler);button.before(zoomButton);zoomButtons.push([zoomButton,handler]);
  }
  const observer=new ResizeObserver(()=>{cy.resize();cy.fit(undefined,38);});observer.observe(container);
  return ()=>{observer.disconnect();button.removeEventListener('click',reset);for(const [zoomButton,handler] of zoomButtons)zoomButton.removeEventListener('click',handler);cy.destroy();};
}
async function networkView(el,p,q,cat,index,terms,isCurrent,setExport) {
  const [ppiShard,annotationShard,members]=await Promise.all([cachedJSON(`human/ppi/${bucket(p[0])}.json.gz`),cachedJSON(`human/annotations/${bucket(p[0])}.json.gz`),loadMembers()]);if(!isCurrent())return;
  const all=ppiShard[p[0]]||[],annotation=annotationShard[p[0]]||{go:[],reactome:[]},ids=[...annotation.go,...annotation.reactome].map(item=>item[0]),lookup=new Map(index.map(row=>[row[0],row])),ti=thresholdIndex(q.threshold),needle=String(q.partner||'').toLowerCase();
  const min=Math.max(.5,Math.min(1,Number(q.score)||.5));
  const rows=all.map(([uid,score])=>{const partner=lookup.get(uid);return {uid,score,p:partner,shared:sharedAnnotations(ids,uid,members)};}).filter(row=>Number(row.score)>=min&&(!needle||`${row.uid} ${row.p?.[1]||''}`.toLowerCase().includes(needle))&&(q.hubs!=='1'||row.p?.[3][ti]>0)&&(!q.shared||row.shared.some(id=>terms[id][0]===q.shared)));
  const pg=pageControls(rows.length,q),sharedCounts=new Map();for(const row of rows)for(const id of row.shared)sharedCounts.set(id,(sharedCounts.get(id)||0)+1);
  const topTerms=[...sharedCounts].sort((a,b)=>b[1]-a[1]).slice(0,12);
  setExport('ppi',['protein','partner','partner_gene','ensemble_mean','threshold','partner_hub_sites','partner_max_ptms','shared_GO','shared_Reactome'],rows.map(row=>[p[0],row.uid,row.p?.[1]||'',row.score,q.threshold,row.p?.[3][ti]||0,row.p?.[4][ti]||0,row.shared.filter(id=>terms[id][0]!=='Reactome').map(id=>terms[id][1]).join(';'),row.shared.filter(id=>terms[id][0]==='Reactome').map(id=>terms[id][1]).join(';')]),p[0]+'-ppi');
  el.innerHTML=`<form class="human-inline-filters" data-human-local><input type="hidden" name="tab" value="network">${field('partner','Partner protein / gene',q.partner,'Accession or gene')}${field('score','Minimum ensemble score',q.score||'.5','0.5','number','min="0.5" max="1" step="0.01"')}${dropdown('shared','Shared annotation',[['','Any annotation'],...LIBRARIES],q.shared)}<label class="human-checkbox"><input type="checkbox" name="hubs" value="1"${q.hubs==='1'?' checked':''}>Partners with predicted hubs</label><button class="button small" type="submit">Filter</button></form><div class="human-interpretation">${e(cat.policy.ppi)} Shared GO/Reactome membership supplies functional context; it is not evidence of PTM-dependent binding.</div>${rows.length?`<div class="human-network-tool"><div class="chart-header"><h3>${e(p[1]||p[0])} interaction neighborhood</h3><button type="button" class="icon-button human-icon" title="Reset network view" aria-label="Reset network view" data-network-reset><img src="assets/vendor/focus.svg" alt=""></button></div><canvas class="human-network" aria-label="Interaction neighborhood of ${e(p[0])}; top ${Math.min(20,rows.length)} partners by supplied score. All partners are available in the table below." role="img"></canvas><div class="network-tooltip" data-network-tooltip aria-live="polite"></div><div class="network-key"><span><i></i>Predicted hubs ≥ ${q.threshold}</span><span><i class="network-other"></i>Other partner</span><span>Top ${Math.min(20,rows.length)} of ${fmt(rows.length)} filtered partners</span></div></div>`:''}${topTerms.length?`<section class="human-shared-terms"><h3>Shared functional context</h3><div>${topTerms.map(([id,count])=>`<span>${termLink(id,terms,q)}<b>${fmt(count)} partners</b></span>`).join('')}</div></section>`:''}<div class="result-card">${actionBar(`${fmt(rows.length)} interaction partners`,`${fmt(all.length)} original neighbors · undirected supplied edges · score > 0.5`,'ppi')}${rows.length?`<div class="table-wrap"><table><thead><tr><th>Partner</th><th>Ensemble score</th><th>Predicted hubs</th><th>Shared GO / Reactome</th></tr></thead><tbody>${rows.slice(pg.start,pg.start+25).map(row=>`<tr><td>${link({...q,protein:row.uid,position:undefined,page:undefined},e(row.uid),'mono')}<small class="human-cell-sub">${e(row.p?.[1]||'')}</small></td><td class="mono" title="${e(row.score)}">${Number(row.score).toFixed(4)}</td><td>${link({...q,protein:row.uid,tab:'sites',position:undefined,page:undefined},`${fmt(row.p?.[3][ti]||0)} sites · max ${row.p?.[4][ti]||0} PTMs/K`)}</td><td class="human-shared-cell">${row.shared.slice(0,3).map(id=>termLink(id,terms,q)).join(' · ')||'<span class="muted">No shared direct annotations</span>'}${row.shared.length>3?`<details><summary>${row.shared.length-3} more</summary>${row.shared.slice(3).map(id=>termLink(id,terms,q)).join(' · ')}</details>`:''}</td></tr>`).join('')}</tbody></table></div>`:noResults('No interaction partners match','Remove a filter or choose another protein. Missing edges are not evidence of no interaction.')}${pg.html}</div>`;
  graphCleanup?.();graphCleanup=null;
  const oldCanvas=el.querySelector('canvas');
  if(oldCanvas){
    const container=document.createElement('div');container.className=oldCanvas.className;container.setAttribute('role','img');container.setAttribute('aria-label',oldCanvas.getAttribute('aria-label'));oldCanvas.replaceWith(container);
    const {default:cytoscape}=await import('./vendor/cytoscape-3.30.4.mjs');if(!isCurrent())return;
    graphCleanup=mountNetwork(container,p[0],rows.map(row=>[row.uid,row.score]),index,q,cytoscape);
  }
}

export function disposeHuman() {graphCleanup?.();graphCleanup=null;events?.abort();events=null;}
export async function proteinContext(uid) {
  const index=await loadIndex(),p=index.find(row=>row[0]===uid);if(!p)return '';
  const shard=await cachedJSON(`human/annotations/${bucket(uid)}.json.gz`),annotation=shard[uid];
  return `<details class="human-context"><summary>Human protein function · ${fmt(p[7])} GO terms · ${fmt(p[8])} Reactome pathways · ${fmt(p[6])} PPI partners</summary>${annotationSummary(annotation)}<div class="inline-links">${link({protein:uid,tab:'sites'},'Four prediction cutoffs →')}${link({protein:uid,tab:'function'},'GO & Reactome →')}${link({protein:uid,tab:'network'},'PPI neighborhood →')}</div></details>`;
}
export async function renderHuman(main,rawQuery,isCurrent) {
  const q={...rawQuery,threshold:HUMAN_THRESHOLDS[thresholdIndex(rawQuery.threshold)]};
  main.innerHTML=`<div class="container page-head"><div class="breadcrumb"><a href="#home">Overview</a> / Human predictions & function</div><span class="eyebrow">HUMAN PROTEOME · OMNIK · FUNCTIONAL CONTEXT</span><h1>Human predictions & function</h1><p class="lead">Human lysine hubs across four score cutoffs, with GO, Reactome and protein interaction context.</p></div><div class="container loading"><span class="spinner"></span><p>Opening human protein and annotation catalogues…</p></div>`;
  const [cat,index,terms]=await Promise.all([loadCatalogue(),loadIndex(),loadTerms()]);if(!isCurrent())return;
  main.innerHTML=main.querySelector('.page-head').outerHTML+`<div class="container workspace human-workspace">${filters(q,terms)}<div id="results" class="results-area"><div class="loading"><span class="spinner"></span></div></div></div>`;
  const el=main.querySelector('#results'),exports=new Map();
  const setExport=(id,columns,rows,name)=>exports.set(id,{columns,rows,name});
  main.querySelector('[data-human-query]').addEventListener('submit',event=>{
    event.preventDefault();const data=new FormData(event.currentTarget),next=Object.fromEntries(data);next.ptms=data.getAll('ptms').join(',');
    if((next.q||'')!==(q.q||'')||(next.term||'')!==(q.term||'')){delete next.protein;delete next.tab;delete next.position;delete next.overlap;}
    next.page=undefined;location.hash=href(next);
  });
  const termInput=main.querySelector('input[name="term"]');termInput.addEventListener('input',()=>{const needle=termInput.value.toLowerCase();main.querySelector('#human-term-options').innerHTML=needle.length<2?'':terms.filter(t=>`${t[1]} ${t[2]}`.toLowerCase().includes(needle)).slice(0,30).map(t=>`<option value="${e(t[1])}">${e(t[2])}</option>`).join('');});
  events=new AbortController();
  main.addEventListener('click',event=>{const button=event.target.closest('[data-human-export]');if(!button||!isCurrent())return;const data=exports.get(button.dataset.humanExport);if(data)exportFile(data.columns,data.rows,data.name);},{signal:events.signal});
  const bindLocal=()=>el.querySelectorAll('[data-human-local]').forEach(form=>form.addEventListener('submit',event=>{event.preventDefault();const data=Object.fromEntries(new FormData(form)),next={...q,...data,page:undefined};for(const key of ['hubs','experimental'])if(form.querySelector(`[name="${key}"]`)&&!data[key])delete next[key];location.hash=href(next);}));
  if(q.tab==='sources'&&!q.protein){el.innerHTML=sources(cat);return;}
  if(!q.protein){await proteinDirectory(el,index,q,terms,cat,isCurrent,setExport);return;}
  const p=index.find(row=>row[0]===q.protein);
  if(!p){el.innerHTML=noResults('Accession absent from the human layer','Search the human catalogue for an exact accession. Isoforms and other species are not silently remapped.');return;}
  el.innerHTML=proteinHeader(p,q,cat)+'<div data-human-profile-view><div class="loading"><span class="spinner"></span></div></div>';
  const view=el.querySelector('[data-human-profile-view]');
  if(q.tab==='function')await functionView(view,p,q,cat,terms,isCurrent,setExport);
  else if(q.tab==='network')await networkView(view,p,q,cat,index,terms,isCurrent,setExport);
  else await sitesView(view,p,q,cat,index,isCurrent,setExport);
  if(isCurrent())bindLocal();
}
