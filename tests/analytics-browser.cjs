/* Run a local HTTP server first. BASE_URL can target the deployed Pages site.
   Busuanzi and Zenodo are mocked so the test is deterministic and moves no public counters. */
const {chromium} = require('playwright');
const assert = require('node:assert/strict');
const base = process.env.BASE_URL || 'http://127.0.0.1:8093/';
(async()=>{
  const browser=await chromium.launch({headless:true,args:['--no-sandbox','--disable-dev-shm-usage','--disable-gpu']});
  const page=await browser.newPage(),errors=[],consoleErrors=[];
  let busuanziHits=0;
  page.on('pageerror',err=>errors.push(err.message));
  page.on('console',m=>{if(m.type()==='error')consoleErrors.push(m.text());});
  // Load the real files under the production URL so analytics.js's production guard engages.
  await page.route('https://slightlyhug.github.io/LysPTM-StateDB/**',async route=>{
    const url=new URL(route.request().url());
    const rel=url.pathname.replace(/^\/LysPTM-StateDB\//,'')||'';
    await route.fulfill({response:await route.fetch({url:base+rel+url.search})});
  });
  await page.route('https://busuanzi.ibruce.info/busuanzi**',async route=>{
    const cb=new URL(route.request().url()).searchParams.get('jsonpCallback');
    // Same JSONP shape as the real endpoint, including the try/catch wrapper.
    await route.fulfill({status:200,contentType:'application/json',body:`try{${cb}({"site_uv":99,"page_pv":${1233+ ++busuanziHits},"version":2.4,"site_pv":99});}catch(e){}`});
  });
  await page.route('https://zenodo.org/api/records/24533479',route=>route.fulfill({status:200,contentType:'application/json',body:JSON.stringify({stats:{version_views:5678,version_downloads:9012,version_unique_downloads:345}})}));
  const shown=()=>page.evaluate(()=>({
    pageviews:document.getElementById('usage-pageviews').textContent,
    views:document.getElementById('usage-views').textContent,
    downloads:document.getElementById('usage-downloads').textContent,
    unique:document.getElementById('usage-downloaders').textContent,
    status:document.getElementById('usage-status').textContent
  }));
  await page.goto('https://slightlyhug.github.io/LysPTM-StateDB/#home',{waitUntil:'domcontentloaded'});
  await page.waitForFunction(()=>document.getElementById('usage-status').textContent!=='Loading public statistics…');
  assert.deepEqual(await shown(),{pageviews:'1,234',views:'5,678',downloads:'9,012',unique:'345',status:'Zenodo V1.0 totals · updated periodically'});
  await page.locator('a[href="#downloads"]').first().click();
  await page.waitForFunction(()=>document.getElementById('usage-pageviews').textContent==='1,235');
  assert.equal(busuanziHits,2);
  assert.equal(await page.locator('.note').filter({hasText:'Busuanzi'}).count(),1);
  assert.deepEqual(errors,[]);assert.deepEqual(consoleErrors,[]);
  // Local previews must not contact the counter and must keep Zenodo figures.
  await page.unroute('https://slightlyhug.github.io/LysPTM-StateDB/**');
  await page.goto(base+'#home',{waitUntil:'domcontentloaded'});
  await page.waitForFunction(()=>document.getElementById('usage-status').textContent.startsWith('Zenodo'));
  assert.equal((await shown()).pageviews,'Preview');assert.equal(busuanziHits,2);
  console.log('PASS: usage strip shows website and Zenodo counts, reloads on navigation, and stays disabled in preview.');
  await browser.close();
})().catch(err=>{console.error(err);process.exit(1);});
