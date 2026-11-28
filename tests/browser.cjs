/* Run a local HTTP server first. BASE_URL can target the deployed Pages site. */
const {chromium} = require('playwright');
const assert = require('node:assert/strict');
const fs = require('node:fs/promises');
const base = process.env.BASE_URL || 'http://127.0.0.1:8093/';
(async()=>{
  const browser=await chromium.launch({headless:true,args:['--no-sandbox','--disable-dev-shm-usage','--disable-gpu']});
  const context=await browser.newContext({viewport:{width:1440,height:1080},permissions:['clipboard-read','clipboard-write']});
  const page=await context.newPage(),errors=[];
  page.on('pageerror',err=>errors.push(err.message));
  const go=async(hash)=>{await page.goto(base+hash,{waitUntil:'domcontentloaded'});await page.waitForSelector('main h1');};
  const done=async()=>page.waitForSelector('#results .results-toolbar');
  await go('#home');await page.getByRole('heading',{name:/Every site has/}).waitFor();
  assert.equal(await page.locator('.metric').count(),4);
  await page.screenshot({path:'/tmp/lysptm-home-desktop.png',fullPage:true});
  await page.locator('[data-home-search] input').fill('TP53');await page.locator('[data-home-search] button').click();await done();
  await page.getByRole('link',{name:'P04637',exact:true}).first().click();await page.locator('[data-record]').first().waitFor();
  await page.locator('[data-record]').first().click();assert(await page.locator('#record-dialog').isVisible());
  assert.equal(await page.locator('#record-content dt').count(),8);
  await page.getByRole('button',{name:'Close source record'}).click();
  await page.locator('select[name="ptm"]').selectOption('Kac');await page.locator('[data-query-form] button[type="submit"]').click();await done();
  assert((await page.locator('tbody .ptm-badge').allTextContents()).includes('Kac'));
  const downloadPromise=page.waitForEvent('download');await page.locator('[data-export]').click();
  const download=await downloadPromise;const output=await fs.readFile(await download.path(),'utf8');
  assert(output.startsWith('site_id\tuniprot\tposition\tptm\tgene_symbol\tn_ptm\tptm_combo\tsource_database\n'));
  assert(output.includes('P04637'));
  await page.screenshot({path:'/tmp/lysptm-states-desktop.png',fullPage:true});
  await page.locator('[data-share]').click();assert((await page.evaluate(()=>navigator.clipboard.readText())).includes('protein=P04637'));
  await go('#states?q=NO_SUCH_PROTEIN_987654');await done();assert(await page.getByRole('heading',{name:'No matching protein',exact:true}).isVisible());
  await go('#perturbations?mode=studies&study=PXD026010');await done();
  const open=page.locator('tbody tr').filter({hasText:'HDAC6_H651A_vs_WT'}).getByRole('link',{name:'Open →'});await open.click();await page.locator('[data-record]').first().waitFor();
  await page.locator('[data-record]').first().click();assert.equal(await page.locator('#record-content dt').count(),36);await page.keyboard.press('Escape');
  await page.locator('input[name="effect"]').fill('1');await page.locator('input[name="qvalue"]').fill('0.05');
  await page.locator('[data-query-form] button[type="submit"]').click();await done();
  const dp=page.waitForEvent('download');await page.locator('[data-export]').click();const d=await dp;const tsv=await fs.readFile(await d.path(),'utf8');
  const lines=tsv.trim().split('\n'),header=lines[0].split('\t');assert.equal(header.length,36);
  const fx=header.indexOf('canonical_log2fc'),qx=header.indexOf('q_value');
  assert(lines.length>1);for(const line of lines.slice(1)){const v=line.split('\t');assert(Math.abs(Number(v[fx]))>=1);assert(Number(v[qx])<=.05);}
  await page.screenshot({path:'/tmp/lysptm-perturbations-desktop.png',fullPage:true});
  await go('#perturbations?protein=P04637');await done();assert(await page.locator('.scope-header').getByText('P04637',{exact:true}).isVisible());
  await go('#downloads');assert(await page.getByRole('heading',{name:'Suggested data availability statement'}).isVisible());
  await go('#help');assert(await page.getByRole('heading',{name:'Interpreting perturbation filters'}).isVisible());
  // Simulate a failed request, verify a real error state and a successful retry.
  await context.newPage().then(async p=>{
    await p.route('**/data/proteins.json.gz',r=>r.abort());await p.goto(base+'#states?q=TP53',{waitUntil:'domcontentloaded'});
    await p.getByRole('alert').waitFor();assert(await p.getByText('Unable to complete this query.').isVisible());
    await p.unroute('**/data/proteins.json.gz');await p.getByRole('button',{name:'Retry query'}).click();await p.waitForSelector('tbody');await p.close();
  });
  await page.setViewportSize({width:390,height:844});await go('#home');await page.getByRole('heading',{name:/Every site has/}).waitFor();
  assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1));await page.screenshot({path:'/tmp/lysptm-home-mobile.png',fullPage:true});
  await go('#states?protein=P04637');await done();assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1));
  await page.screenshot({path:'/tmp/lysptm-states-mobile.png',fullPage:true});
  assert.deepEqual(errors,[]);
  console.log('PASS: desktop/mobile routes, gene/accession search, source dialogs, filters, full TSV export, share links, empty results, failure/retry, and no uncaught browser errors.');
  await browser.close();
})().catch(err=>{console.error(err);process.exit(1);});
