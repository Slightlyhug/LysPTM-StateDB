import {number} from './data.js';

export const HUMAN_THRESHOLDS = ['0.5','0.6','0.7','0.8'];
export const HUMAN_PTMS = ['Kub','Ksumo','Ksucc','Kme','Kcr','Kac','Khib','Kla'];
export function thresholdIndex(value) {const i=HUMAN_THRESHOLDS.indexOf(value);return i<0?0:i;}
export function selectedPTMs(value) {return String(value||'').split(',').filter(p=>HUMAN_PTMS.includes(p));}
export function queryTokens(value) {return String(value||'').trim().toUpperCase().split(/[\s,;]+/).filter(Boolean);}
export function bitCount(value) {let n=0;for(let mask=value;mask;mask&=mask-1)n++;return n;}
export function filterHumanProteins(index,q,members) {
  const ti=thresholdIndex(q.threshold),queries=queryTokens(q.q),min=Math.min(8,Math.max(3,Number(q.min)||3));
  const mask=selectedPTMs(q.ptms).reduce((n,p)=>n|(1<<HUMAN_PTMS.indexOf(p)),0);
  const result=index.filter(p=>{
    if((q.scope!=='all'||mask||min>3) && (!p[3][ti]||!p[9][ti].some(site=>(site&mask)===mask&&bitCount(site)>=min)))return false;
    if(queries.length&&!queries.some(token=>p[0].toUpperCase().includes(token)||String(p[1]).toUpperCase().includes(token)))return false;
    if(q.connected==='1'&&!p[6])return false;
    if(members&&!members.has(p[0]))return false;
    return true;
  });
  const exactRank=p=>queries.some(token=>p[0]===token)?0:queries.some(token=>String(p[1]).toUpperCase().split(/[;|\s]+/).includes(token))?1:2;
  return result.sort((a,b)=>{
    const exact=queries.length?exactRank(a)-exactRank(b):0;if(exact)return exact;
    if(q.sort==='degree')return b[6]-a[6]||a[0].localeCompare(b[0]);
    if(q.sort==='accession')return a[0].localeCompare(b[0]);
    return b[4][ti]-a[4][ti]||b[3][ti]-a[3][ti]||a[0].localeCompare(b[0]);
  });
}
export function filterPredictionRows(rows,columns,q,observed=new Set()) {
  const ix=Object.fromEntries(columns.map((key,i)=>[key,i])),ptms=selectedPTMs(q.ptms);
  return rows.filter(row=>{
    if(Number(row[ix.hub_ptm_count])<Math.min(8,Math.max(3,Number(q.min)||3)))return false;
    if(q.position&&number(row[ix.position])!==number(q.position))return false;
    if(!ptms.every(ptm=>row[ix['call_'+ptm]]==='1'))return false;
    if(q.overlap==='reported'&&!observed.has(Number(row[ix.position])))return false;
    if(q.overlap==='unreported'&&observed.has(Number(row[ix.position])))return false;
    return true;
  });
}
export function sharedAnnotations(ids,partner,members) {return ids.filter(id=>members[id]?.includes(partner));}
