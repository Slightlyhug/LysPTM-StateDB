const {chromium}=require('playwright');
const assert=require('node:assert/strict');
const fs=require('node:fs/promises');
const base=process.env.BASE_URL||'http://127.0.0.1:8093/';
(async()=>{
  const browser=await chromium.launch({headless:true,args:['--no-sandbox','--disable-dev-shm-usage','--disable-gpu']});
  const context=await browser.newContext({viewport:{width:1440,height:1080},permissions:['clipboard-read','clipboard-write']});
  const page=await context.newPage(),errors=[];
  page.on('pageerror',err=>errors.push(err.message));
  const go=async hash=>{await page.goto(base+hash,{waitUntil:'domcontentloaded'});await page.locator('#results .results-toolbar, #results .empty, .human-sources').first().waitFor();};
  const capture=async name=>{if(process.env.SCREENSHOTS==='1')await page.screenshot({path:'/tmp/lysptm-human-'+name+'.png',fullPage:true});};
  const noOverflow=async()=>assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1));
  const exportText=async id=>{const pending=page.waitForEvent('download');await page.locator(`[data-human-export="${id}"]`).click();return fs.readFile(await (await pending).path(),'utf8');};
  await go('#human');assert.match(await page.locator('.results-toolbar h2').innerText(),/19,951/);
  assert.deepEqual(await page.locator('.threshold-options a').allTextContents(),['≥ 0.5','≥ 0.6','≥ 0.7','≥ 0.8']);
  await noOverflow();await capture('directory-desktop');
  await page.locator('[data-page-jump] input').fill('524');await page.locator('[data-page-jump] button').click();await page.waitForFunction(()=>new URLSearchParams(location.hash.split('?')[1]).get('page')==='524');
  await page.locator('[data-human-export="proteins"]').waitFor();assert.equal(await page.locator('[data-page-jump] input').inputValue(),'524');
  for(const [threshold,count] of [['0.6','19,845'],['0.7','19,745'],['0.8','19,665']]){
    await page.locator(`.threshold-options a[href*="threshold=${threshold}"]`).click();
    await page.getByRole('heading',{name:count+' human proteins',exact:true}).waitFor();
  }
  await page.locator('input[name="q"]').fill('TP53');await page.locator('[data-human-query] button[type="submit"]').click();
  await page.getByRole('link',{name:'P04637',exact:true}).first().waitFor();
  await page.getByRole('link',{name:'P04637',exact:true}).first().click();await page.locator('[data-human-record]').first().waitFor();
  assert.equal(await page.locator('tbody tr').count(),13);
  await page.locator('[data-human-record]').first().click();assert(await page.locator('#record-dialog').isVisible());
  assert.equal(await page.locator('#record-content dt').count(),27);assert.equal(await page.locator('.human-score-list meter').count(),8);await page.keyboard.press('Escape');
  await page.locator('input[name="ptms"][value="Kac"]').check();await page.locator('input[name="ptms"][value="Kub"]').check();
  await page.locator('select[name="min"]').selectOption('5');await page.locator('[data-human-query] button[type="submit"]').click();
  await page.locator('[data-human-record]').first().waitFor();
  const tsv=await exportText('sites'),lines=tsv.trim().split('\n').map(row=>row.split('\t')),header=lines.shift();
  assert.equal(header.length,27);assert(lines.length>0);
  for(const row of lines){assert.equal(row[header.indexOf('call_Kac')],'1');assert.equal(row[header.indexOf('call_Kub')],'1');assert(Number(row[header.indexOf('hub_ptm_count')])>=5);}
  await capture('sites-desktop');
  await go('#human?protein=P04637&tab=function');await page.locator('.human-function-summary h3').waitFor();
  assert.match(await page.locator('.results-toolbar h2').innerText(),/177 functional annotations/);
  await page.locator('select[name="library"]').selectOption('Reactome');await page.locator('[data-human-local] button[type="submit"]').click();
  await page.getByRole('heading',{name:'46 functional annotations',exact:true}).waitFor();
  assert((await page.locator('tbody tr td:first-child').allTextContents()).every(v=>v==='Reactome'));
  const annotationTsv=await exportText('annotations');assert.match(annotationTsv,/R-HSA-/);
  await page.locator('tbody .term-link').first().click();await page.locator('[data-human-export="proteins"]').waitFor();assert(await page.locator('.human-term-scope').isVisible());
  await go('#human?protein=P04637&tab=function&experimental=1');
  const goTsv=await exportText('annotations');assert(!goTsv.includes('\tReactome\t'));assert.match(goTsv,/\t(IDA|IMP|IPI|EXP|IGI|IEP|HDA|HMP|HGI|HEP|HTP)(;|\t)/);
  await capture('function-desktop');
  await go('#human?term=GO%3A0006915');assert.match(await page.locator('.human-term-scope').innerText(),/GO:0006915/);
  await go('#human?protein=P04406&tab=network');await page.locator('.human-network canvas').first().waitFor();
  await page.waitForTimeout(350);
  assert.match(await page.locator('.results-toolbar h2').innerText(),/777 interaction partners/);
  const pixelCheck=await page.locator('.human-network canvas').evaluateAll(canvases=>canvases.some(canvas=>{const ctx=canvas.getContext('2d');if(!ctx)return false;const bytes=ctx.getImageData(0,0,canvas.width,canvas.height).data;let count=0;for(let i=3;i<bytes.length;i+=4)if(bytes[i])count++;return count>500;}));assert(pixelCheck,'Network canvas must render nodes and edges');
  await noOverflow();await capture('network-desktop');
  const network=page.locator('.human-network');await network.scrollIntoViewIfNeeded();const box=await network.boundingBox();
  const initialZoom=await network.evaluate(el=>el._cyreg.cy.zoom());
  await page.getByRole('button',{name:'Zoom in',exact:true}).click();
  assert((await network.evaluate(el=>el._cyreg.cy.zoom()))>initialZoom);
  await page.getByRole('button',{name:'Reset network view',exact:true}).click();
  const target=await network.evaluate(el=>{const node=el._cyreg.cy.nodes()[1];return {id:node.id(),...node.renderedPosition()};});
  await page.mouse.click(box.x+target.x,box.y+target.y);await page.waitForFunction(id=>new URLSearchParams(location.hash.split('?')[1]).get('protein')===id,target.id);
  await page.locator('[data-human-export="ppi"]').waitFor();
  await go('#human?protein=P04406&tab=network');await page.locator('.human-network canvas').first().waitFor();
  await page.locator('input[name="score"]').fill('0.7');await page.locator('input[name="hubs"]').check();await page.locator('select[name="shared"]').selectOption('Reactome');
  await page.locator('[data-human-local] button[type="submit"]').click();await page.locator('[data-human-export="ppi"]').waitFor();
  const ppi=(await exportText('ppi')).trim().split('\n').map(row=>row.split('\t')),ph=ppi.shift();assert(ppi.length);
  for(const row of ppi){assert(Number(row[ph.indexOf('ensemble_mean')])>=.7);assert(Number(row[ph.indexOf('partner_hub_sites')])>0);assert(row[ph.indexOf('shared_Reactome')]);}
  await page.locator('tbody tr td:first-child a').first().click();await page.locator('[data-human-export="ppi"]').waitFor();assert(!page.url().includes('protein=P04406&'));
  await go('#human?protein=P04637&tab=network');assert(await page.getByRole('heading',{name:'No interaction partners match',exact:true}).isVisible());
  await go('#human?q=NO_SUCH_PROTEIN');assert(await page.getByRole('heading',{name:'No matching human proteins',exact:true}).isVisible());
  await go('#human?protein=NO_SUCH_ACCESSION');assert(await page.getByRole('heading',{name:'Accession absent from the human layer',exact:true}).isVisible());
  await go('#human?tab=sources');assert.equal(await page.locator('.human-sources a[download]').count(),5);
  await context.newPage().then(async p=>{
    await p.route('**/data/human/index.json.gz',r=>r.abort());await p.goto(base+'#human');await p.getByRole('alert').waitFor();
    await p.unroute('**/data/human/index.json.gz');await p.getByRole('button',{name:'Retry query'}).click();await p.locator('[data-human-export="proteins"]').waitFor();await p.close();
  });
  await page.setViewportSize({width:390,height:844});
  for(const [name,hash] of [['directory','#human'],['sites','#human?protein=P04637'],['function','#human?protein=P04637&tab=function'],['network','#human?protein=P04406&tab=network'],['sources','#human?tab=sources']]){
    await go(hash);await noOverflow();if(name==='network')await page.waitForTimeout(300);await capture(name+'-mobile');
  }
  await go('#states?protein=P04637');await page.locator('.human-context').waitFor();await page.locator('.human-context > summary').click();assert(await page.locator('.human-context .human-function-summary').isVisible());
  assert.deepEqual(errors,[]);await browser.close();
  console.log('PASS: human thresholds, same-site combinations, full exports, functional evidence, term reverse search, PPI filters, rendered network, cross-links, desktop/mobile, empty states and retry.');
})().catch(err=>{console.error(err);process.exit(1);});
