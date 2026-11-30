# Third-party browser assets

The website's own code is MIT-licensed. The following vendored assets retain their original licences:

| Asset | Version | Upstream | Licence |
|---|---|---|---|
| 3Dmol.js, `docs/assets/vendor/3Dmol-min.js` | 2.5.3 | https://github.com/3dmol/3Dmol.js | BSD-3-Clause and incorporated notices in `3Dmol-LICENSE.txt` |
| Lucide focus, rotate-ccw, download, zoom-in and zoom-out icons | lucide-static 0.468.0 | https://github.com/lucide-icons/lucide | ISC and incorporated Feather notice in `lucide-LICENSE.txt` |
| Cytoscape.js, `docs/assets/vendor/cytoscape-3.30.4.mjs` | 3.30.4 | https://github.com/cytoscape/cytoscape.js | MIT, retained in `cytoscape-LICENSE.txt` |

Files were retrieved from version-pinned npm distributions. The structure viewer and interaction graph library are served locally and are not runtime CDN dependencies. Cytoscape.js is loaded only for a nonempty interaction neighborhood.

Experimental structures are retrieved from RCSB/PDBe; residue mappings are from PDBe/SIFTS; predictions and confidence data are from AlphaFold DB. These upstream scientific resources are attributed in the viewer and retain their respective terms. Their live availability does not change the version or licence of the archived StateDB tables.

The optional usage strip contacts the Busuanzi counter (`busuanzi.ibruce.info`) and the Zenodo public API (`zenodo.org/api`). Neither is a vendored asset; the page only loads Busuanzi's JSONP payload. Visitors' browsers send this page's URL to the counter, and the strip is disabled in local previews.
