const busuanziEndpoint = 'https://busuanzi.ibruce.info/busuanzi';
const zenodoEndpoint = 'https://zenodo.org/api/records/24533479';
const production = location.hostname === 'slightlyhug.github.io' && /^\/LysPTM-StateDB\//.test(location.pathname);
let requestId = 0;
let pending = false;
let queued = false;
let archiveResult;

function count(value) {
  if (typeof value !== 'number' || !Number.isSafeInteger(value) || value < 0) throw new Error('Invalid statistics');
  return value.toLocaleString('en-US');
}
function display(id, value) { document.getElementById(id).textContent = count(value); }

function loadSiteUsage() {
  if (!production) {
    document.getElementById('usage-pageviews').textContent = 'Preview';
    return Promise.resolve();
  }
  return new Promise((resolve, reject) => {
    const callback = `BusuanziCallback_${Date.now()}_${++requestId}`;
    const script = document.createElement('script');
    const finish = error => {
      clearTimeout(timeout);
      script.remove();
      // A response arriving after the timeout must not throw in the page.
      window[callback] = () => {};
      setTimeout(() => { delete window[callback]; }, 60000);
      if (error) reject(error); else resolve();
    };
    const timeout = setTimeout(() => finish(new Error('Website statistics unavailable')), 8000);
    window[callback] = data => {
      try {
        // site_pv/site_uv cover the entire github.io host. page_pv isolates this project path.
        display('usage-pageviews', data.page_pv);
        finish();
      } catch (error) { finish(error); }
    };
    script.src = `${busuanziEndpoint}?jsonpCallback=${callback}&t=${Date.now()}`;
    // Busuanzi needs the full project path, rather than the browser's default origin-only referrer.
    script.referrerPolicy = 'no-referrer-when-downgrade';
    script.onerror = () => finish(new Error('Website statistics unavailable'));
    document.head.append(script);
  });
}

async function loadArchiveUsage() {
  if (archiveResult) return archiveResult;
  const controller = new AbortController();
  const timeout = setTimeout(() => controller.abort(), 8000);
  try {
    const response = await fetch(zenodoEndpoint, {signal: controller.signal});
    if (!response.ok) throw new Error('Archive statistics unavailable');
    const stats = (await response.json()).stats;
    // Validate every field before changing the UI; missing values are never reported as zero.
    for (const field of ['version_views', 'version_downloads', 'version_unique_downloads']) count(stats?.[field]);
    display('usage-views', stats.version_views);
    display('usage-downloads', stats.version_downloads);
    display('usage-downloaders', stats.version_unique_downloads);
    archiveResult = stats;
    return stats;
  } finally { clearTimeout(timeout); }
}

async function updateUsage() {
  // Serialize route updates so an old response cannot overwrite a newer count.
  if (pending) { queued = true; return; }
  pending = true;
  const results = await Promise.allSettled([loadSiteUsage(), loadArchiveUsage()]);
  const unavailable = results.map((result, i) => result.status === 'rejected' ? ['Website', 'Zenodo'][i] : null).filter(Boolean);
  document.getElementById('usage-status').textContent = unavailable.length
    ? `${unavailable.join(' and ')} statistics temporarily unavailable`
    : 'Zenodo V1.0 totals · updated periodically';
  pending = false;
  if (queued) { queued = false; void updateUsage(); }
}

void updateUsage();
window.addEventListener('hashchange', () => { void updateUsage(); });
