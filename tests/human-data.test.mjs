import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {gunzipSync} from 'node:zlib';
import {thresholdIndex,filterHumanProteins,filterPredictionRows,bitCount,sharedAnnotations} from '../docs/assets/human-data.js';
import {bucket} from '../docs/assets/data.js';
const read=path=>JSON.parse(gunzipSync(readFileSync(new URL('../docs/data/human/'+path,import.meta.url))));
const cat=JSON.parse(readFileSync(new URL('../docs/data/human/manifest.json',import.meta.url))),index=read('index.json.gz');
assert.equal(thresholdIndex('bad'),0);assert.equal(thresholdIndex('0.8'),3);assert.equal(bitCount(255),8);
const fake=['X','GENE',100,[2,0,0,0],[4,0,0,0],[255,0,0,0],0,0,0,[[15,240],[],[],[]]];
assert.equal(filterHumanProteins([fake],{ptms:'Kub,Kla'}).length,0,'PTMs at different sites must not match a combination');
assert.equal(filterHumanProteins([fake],{ptms:'Kub,Ksumo',min:'4'}).length,1);
assert.equal(filterHumanProteins([fake],{min:'5'}).length,0);
assert.equal(filterHumanProteins(index,{q:'TP53'})[0][0],'P04637');
assert.equal(index.length,cat.proteins);
for(let ti=0;ti<4;ti++){
  assert.equal(index.reduce((n,p)=>n+p[3][ti],0),cat.stats[ti].sites);
  assert.equal(index.filter(p=>p[3][ti]).length,cat.stats[ti].proteins);
  assert(index.every(p=>p[9][ti].every(mask=>bitCount(mask)>=3)));
}
const rows=read('predictions/0.5/'+bucket('P04637')+'.json.gz').P04637;
assert(rows.length);const ix=Object.fromEntries(cat.columns.map((key,i)=>[key,i]));
for(const row of filterPredictionRows(rows,cat.columns,{ptms:'Kac,Kub',min:'4'})){
  assert.equal(row[ix.call_Kac],'1');assert.equal(row[ix.call_Kub],'1');assert(Number(row[ix.hub_ptm_count])>=4);
}
assert.equal(filterPredictionRows(rows,cat.columns,{position:rows[0][ix.position]}).length,1);
assert.equal(filterPredictionRows(rows,cat.columns,{overlap:'reported'},new Set()).length,0);
assert.deepEqual(sharedAnnotations([0,1,2],'P1',[['P1'],['P2'],['P1','P3']]),[0,2]);
const terms=read('terms.json.gz'),members=read('term-members.json.gz');
assert.equal(terms.length,members.length);
const go=terms.findIndex(t=>t[1]==='GO:0006915');assert(go>=0);assert(members[go].length);
console.log('PASS: human threshold counts, exact accession search, single-site PTM conjunction, annotation membership and site filters.');
