import {number} from './data.js';

export const INDEX_COLUMNS = ['kinase_gene','kinase_uniprot','group','family','atlas_backgrounds','atlas_high','atlas_medium','atlas_low','atlas_high_v3','atlas_best_confidence','atlas_ortho_supported','events_total','events_activated','events_inhibited','events_ns','curated_nodes'];
export const CONFIDENCE_LEVELS = ['HIGH','MEDIUM','LOW'];
export const EVENT_STATUSES = ['ACTIVATED','INHIBITED','NS'];
export const GROUP_ORDER = ['AGC','CAMK','CK1','CMGC','NEK','STE','TK','TKL','Atypical','Other'];

export function truthy(value) {return ['true','1'].includes(String(value??'').toLowerCase());}
export function queryTokens(value) {return String(value||'').trim().toUpperCase().split(/[\s,;]+/).filter(Boolean);}

export function filterKinaseIndex(index, q) {
  const queries = queryTokens(q.q);
  const rows = index.filter(p => {
    if (queries.length && !queries.some(t => p[0].toUpperCase().includes(t) || String(p[1]).toUpperCase().includes(t) || String(p[2]).toUpperCase().includes(t) || String(p[3]).toUpperCase().includes(t))) return false;
    if (q.hasatlas === '1' && !p[4]) return false;
    if (q.ortho === '1' && !p[10]) return false;
    if (q.curated === '1' && !p[15]) return false;
    return true;
  });
  const exactRank = p => queries.some(t => p[0] === t) ? 0 : queries.some(t => String(p[1]).toUpperCase() === t) ? 1 : 2;
  return rows.sort((a,b) => {
    if (queries.length) {const d = exactRank(a) - exactRank(b); if (d) return d;}
    if (q.sort === 'gene') return a[0].localeCompare(b[0]);
    if (q.sort === 'atlas') return b[4] - a[4] || a[0].localeCompare(b[0]);
    if (q.sort === 'curated') return b[15] - a[15] || b[11] - a[11] || a[0].localeCompare(b[0]);
    return b[11] - a[11] || a[0].localeCompare(b[0]);
  });
}

export function filterAtlasNodes(nodes, q) {
  const needle = String(q.background||'').trim().toLowerCase();
  return nodes.filter(node => {
    if (q.bgconfidence && node.confidence_level !== q.bgconfidence) return false;
    if (q.bgortho === '1' && !truthy(node.ortho_supported)) return false;
    if (needle && !`${node.background} ${node.tissue_group}`.toLowerCase().includes(needle)) return false;
    return true;
  });
}

export function filterEventRows(rows, q) {
  const needle = String(q.event||'').trim().toLowerCase();
  return rows.filter(row => {
    if (q.status && row.status !== q.status) return false;
    if (q.eventv1 === '1' && !truthy(row.v1_significant)) return false;
    if (q.eventortho === '1' && !truthy(row.ortho_supported)) return false;
    if (needle && !`${row.comparison} ${row.cell_model} ${row.best_layer}`.toLowerCase().includes(needle)) return false;
    return true;
  });
}

export function filterComparisons(comparisons, q) {
  const queries = queryTokens(q.q);
  return comparisons.filter(c => {
    if (queries.length && !queries.some(t => c.comparison.toUpperCase().includes(t))) return false;
    if (q.status === 'activated' && !c.activated) return false;
    if (q.status === 'inhibited' && !c.inhibited) return false;
    if (q.status === 'noresponse' && (c.activated || c.inhibited)) return false;
    if (q.ortho === '1' && !c.ortho_supported) return false;
    return true;
  }).sort((a,b) => a.comparison.localeCompare(b.comparison));
}

export function comparisonStats(rows) {
  let activated = 0, inhibited = 0, ns = 0, ortho = 0;
  for (const row of rows) {
    if (row.status === 'ACTIVATED') activated++;
    else if (row.status === 'INHIBITED') inhibited++;
    else ns++;
    if (truthy(row.ortho_supported)) ortho++;
  }
  return {activated, inhibited, ns, ortho};
}
