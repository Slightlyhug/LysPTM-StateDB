const pending = new Map();
export async function readJSON(path, {signal} = {}) {
  const response = await fetch(new URL('../data/' + path, import.meta.url), {signal});
  if (!response.ok) throw new Error(`Data request failed (HTTP ${response.status}). Please retry.`);
  if (path.endsWith('.gz')) {
    if (!globalThis.DecompressionStream) throw new Error('This browser cannot open the compressed data. Please use a current Chrome, Edge, Firefox or Safari browser, or download the TSV from Zenodo.');
    const stream = response.body.pipeThrough(new DecompressionStream('gzip'));
    return JSON.parse(await new Response(stream).text());
  }
  return response.json();
}
export async function cachedJSON(path) {
  if (!pending.has(path)) {
    const promise = readJSON(path).catch(error => {pending.delete(path); throw error;});
    pending.set(path, promise);
    // Limit retained decoded protein shards, which may contain many response records.
    if (pending.size > 4) pending.delete(pending.keys().next().value);
  }
  return pending.get(path);
}
export function bucket(uid) {
  let hash = 2166136261;
  for (const byte of new TextEncoder().encode(uid)) hash = Math.imul(hash ^ byte, 16777619) >>> 0;
  return (hash % 256).toString(16).padStart(2, '0');
}
export async function proteinRows(kind, uid) {
  const data = await cachedJSON(`${kind}/${bucket(uid)}.json.gz`);
  return data[uid] || [];
}
export function number(value) {
  if (value === null || value === undefined || String(value).trim() === '') return null;
  const n = Number(value);
  return Number.isFinite(n) ? n : null;
}
export function tokens(value) {return String(value).split(',').map(s => s.trim()).filter(Boolean);}
export function sourceTokens(value) {return String(value).split(/[|,]/).map(s => s.trim()).filter(Boolean);}
export function trueFlag(value) {return ['true', '1'].includes(String(value).toLowerCase());}
export function matchesResponse(row, columns, q) {
  const v = key => row[columns.indexOf(key)];
  if (q.ptm && v('ptm_type_clean') !== q.ptm) return false;
  if (q.species && v('species_clean') !== q.species) return false;
  if (q.direction && v('regulation_direction') !== q.direction) return false;
  if (q.tier && v('quality_tier') !== q.tier) return false;
  if (q.hc === '1' && !trueFlag(v('high_confidence'))) return false;
  if (q.position && number(v('position')) !== number(q.position)) return false;
  if (q.effect !== undefined && q.effect !== '') {
    const n = number(v('canonical_log2fc'));
    if (n === null || Math.abs(n) < Number(q.effect)) return false;
  }
  if (q.qvalue !== undefined && q.qvalue !== '') {
    const n = number(v('q_value'));
    if (n === null || n < 0 || n > Number(q.qvalue)) return false;
  }
  return true;
}
export function toTSV(columns, rows) {
  const quote = value => /[\t\r\n"]/.test(String(value)) ? '"' + String(value).replaceAll('"', '""') + '"' : String(value);
  // Raw source strings are preserved, including empty fields and flags.
  return [columns, ...rows].map(row => row.map(quote).join('\t')).join('\n') + '\n';
}
