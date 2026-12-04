# Public atlas validation

## Usage statistics strip, 30 November 2026

The strip below the header reports website views and Zenodo V1.0 archive views, downloads and unique downloads. Website views are read from Busuanzi's `page_pv` for the project page; Zenodo figures are read from `version_views`, `version_downloads` and `version_unique_downloads` in the public record API for DOI 10.5281/zenodo.24533479.

A deterministic Playwright check loads the site under the production URL, mocks the Busuanzi JSONP response and Zenodo statistics, and verifies the rendered numbers, the JSONP callback shape, refresh after internal navigation, and the disabled `Preview` state on local previews. Mocking keeps the public counters unchanged. Chromium executed the live Busuanzi JSONP response and delivered its callback payload from a browser test origin; the live Zenodo API response contained all four statistic fields. The complete existing browser suite passed with the strip loaded, with no uncaught or console errors and no document-level horizontal overflow at 390 × 844. The original data files were not regenerated.

The feature was deployed in commit `f6eb4baff346afe2d7f7e957d018f98349705f16`; GitHub Pages reported a successful build. The deployed page loaded in Chromium displayed numeric Busuanzi website views and the three Zenodo V1.0 figures, with no console errors or document-level overflow at 1440 × 1080.

## Human prediction, function and interaction layer, 30 November 2026

The separate human layer was validated against the supplied local files using `scripts/validate_human.py`. All 27 original field strings in every prediction row match their sources: 404,399 rows at 0.5; 349,816 at 0.6; 317,535 at 0.7; and 290,795 at 0.8. All source SHA-256 hashes match the manifest, and decompressing each full download reproduces the original file hash. The higher-cutoff coordinate sets are nested.

Every prediction shard's accession, count, maximum multiplicity and distinct per-site PTM masks match its index. All 93,471 PPI source edges and 186,942 directed adjacency entries match the supplied scores exactly. All 287,410 protein–GO associations, evidence/reference sets and 46,639 protein–Reactome associations match the supplied annotation sources. Every term's reverse membership index matches the protein annotation shards. No archived enrichment statistics are transferred.

Focused unit tests distinguish PTMs at the same lysine from PTMs spread across different sites. Browser tests cover all four cutoffs, direct page entry, TP53 search/profile, source-score dialog, same-site PTM/minimum-count filters and all-column TSV exports. Functional checks include GO evidence, Reactome filtering, reference exports and term-to-protein navigation. Network checks include GAPDH's 777 neighbors, score/hub/shared-Reactome filters, full partner export, a nonblank canvas, zoom/reset and node navigation. Missing PPI coverage, unknown accessions, empty searches and failed-request/retry behavior are exercised.

Desktop 1440 × 1080 and mobile 390 × 844 views were checked for document overflow and screenshots inspected. Annotation tables retain sensible column widths and scroll within their container; long reference lists and function summaries expand on demand. Existing experimental data and structure-viewer regression tests also passed. The original experimental data were not rebuilt or altered.

This validation establishes presentation/data fidelity within the tested snapshots. It does not validate model accuracy, source PPI score semantics, pathway activation or site-specific functional consequences.

Validated locally on 28 November 2026. Input files match Zenodo V1.0, DOI https://doi.org/10.5281/zenodo.24533479 .

The full browser suite also passed against the deployed public site, https://slightlyhug.github.io/LysPTM-StateDB/, on 28 November 2026. It covered the same desktop/mobile searches, source dialogs, numeric filters, complete TSV exports, copied URLs, empty results, and simulated failure/retry behavior. GitHub Pages reported a successful build of website commit `a98f6c50b82ae661a31a7f00cb2987a7ec0bab42`; the public HTML and data manifest were independently retrieved over HTTPS. The public manifest matches the checked source counts and lists the four independently indexed source database names.

| Check | Result |
|---|---|
| StateDB source identity | 65,335,427 bytes; MD5 `25793225e8d29864ded4b32052d40560` |
| Perturbation source identity | 2,425,119,569 bytes; MD5 `ddd6b83fafea3c777769426943a71e3d` |
| StateDB coverage | All 1,039,044 source rows; 210,543 exact accessions; 201,845 rows with source `n_ptm > 1` |
| Perturbation coverage | All 2,363,865 source rows; 23,581 exact accession strings; 131 source project identifiers; 589 exact project/comparison groups |
| Original schema | Eight StateDB and 36 perturbation columns; source strings, blanks and duplicate rows retained |
| Protein query partitions | Every shard row count, field width, accession and index count verified against source-derived counts |
| Comparison query partitions | Every row checked against its exact source project/comparison; totals equal the complete source table |
| Exact source samples | 88 StateDB rows and 1,136 perturbation rows, including P04637/Q00169 and systematic samples, checked with duplicate multiplicity through protein routes; response samples also checked through comparison routes |
| Source attribution | Pipe/comma-separated database names indexed independently; original full attribution string retained in all records |
| Browser workflow | Chromium 145 via Playwright 1.58.2: gene search, accession selection, StateDB PTM filter, all-column source dialogs, study/condition search, response effect/q filters, TSV exports, copied query links and all navigation routes |
| Error states | Empty search and simulated failed data request; retry recovered successfully |
| Mobile | 390 × 844 viewport: overview and protein page have no document-level horizontal overflow; wide result tables scroll within their own container |
| Desktop | 1440 × 1080 viewport; overview, protein and perturbation screenshots inspected |
| Runtime | No uncaught browser errors across the tested routes; JavaScript syntax and Python compilation checked |

The response filter/export check opened PXD026010 / HDAC6_H651A_vs_WT and applied `abs(log2FC) >= 1` and source `q <= 0.05`; all 97 exported rows passed both criteria. Export contains every matching row and every original field, rather than only the visible 25-row page.

Run `python scripts/validate_data.py --source-dir /path/to/tsvs` for full deployed-data validation. Serve `docs/` locally, install development dependencies with `npm install`, then run `npm test` for browser checks (install Chromium with `npx playwright install chromium`). `BASE_URL` can target the deployed GitHub Pages site. Set `SCREENSHOTS=1` to also save visual checks under `/tmp/lysptm-*.png` (screenshot capture requires a working Chromium graphics backend).

## Structure viewer, 29 November 2026

The new structure feature was validated locally; this section does not claim it is already deployed to GitHub Pages. All prior search/filter/export browser tests continued to pass. The original data files were not regenerated.

- Real 4BUZ BinaryCIF, PDBe chain mappings and residue-level SIFTS fixtures: P04637 K382 correctly maps to chain P / residue 382 (ALY), label chain B / label residue 4. K386 is explicitly unobserved. Wrong chains and isoform substitutions do not map.
- AlphaFold's API-returned coordinate URL and version are used dynamically. The actual TP53 coordinate sequence is matched in full; all 20 reported StateDB positions map in this model. The selected site's pLDDT is labelled as structural confidence, separately from the PTM annotations.
- Unit tests exercise fragment offsets, amino-acid and chain mismatches, missing/invalid coordinates, ambiguous correspondences, modified lysines, and insertion-code preservation.
- Chromium/SwiftShader renders a nonblank structure canvas. Pixel checks, focus/reset/rotation controls, PNG export, lazy loading, failed-request recovery, route cancellation and source-table synchronization passed. Desktop 1440 × 1100 and mobile 390 × 844 screenshots were inspected; no document-level horizontal overflow was present.
- Live-network browser checks loaded 4BUZ and its SIFTS/PDBe mappings directly from public services, and the API-selected AlphaFold version 6 PDB model for P04637. The AlphaFold model mapped all 20 reported sites and displayed K382 pLDDT 47.1. Separate fixed fixtures make the normal test suite independent of external network availability.

These checks establish faithful data presentation and executable queries in the tested environment. They do not independently establish source-study statistical validity, causal PTM relationships, matched biological samples or sequence certification of every source coordinate. Other browsers and network conditions can differ.

## Perturbation kinase association layer, 4 December 2026

The separate kinase layer was validated against the supplied local files using `scripts/validate_kinase.py`. All seven provenance sources and their seven lossless downloads match the manifest SHA-256 hashes, and decompressing each download reproduces the original file hash. All 26,582 atlas nodes match the merged source fields exactly. All 165,822 event-level activity records match both source tables. The directory covers 575 kinases, 584 source comparisons and 284 curated nodes, with every partition row checked against its merged source record. The original two frozen Zenodo tables were not rebuilt or altered.

The merged manifest reports 26,582 atlas nodes across 113 backgrounds, 575 catalogued kinases (513 with a UniProt accession), 165,822 event-level activity records, 584 comparisons, 284 curated nodes and 3,395 orthogonally supported atlas nodes. Base confidence splits into 1,900 HIGH, 23,270 MEDIUM and 1,412 LOW nodes; the `conf_v3` variant splits into 1,684 HIGH, 23,476 MEDIUM and 1,422 LOW. Event status splits into 21,981 INHIBITED, 10,533 ACTIVATED and 133,308 NS. This layer is a derived reconstruction, not a frozen experimental table: kinase activity is redefined as kinase-to-K-PTM association strength from an M1–M6 hierarchical reconstruction, `combined_q_bh` and `fisher_p` remain source-reported, `conf_v3` folds orthogonal evidence at weight 0.5, and orthogonal support is not asserted to raise confidence.

Focused unit tests (`tests/kinase-data.test.mjs`) reconcile the directory column sums against the manifest counts, exercise exact gene search, atlas and event status filters, and comparison directory/stats. Browser tests (`tests/kinase-browser.cjs`) cover the 575-kinase directory, the 26,582-node atlas count and paging, the AKT1 profile with cross-links to the human and perturbation layers, atlas status/confidence and event-status filters, all-column TSV exports for kinases/atlas/events/curated/comparison, the 584-comparison study directory and single-comparison view, the seven-driver source page, empty states for unknown gene and unknown directory queries, failed-request/retry, and desktop 1440 × 1080 and mobile 390 × 844 views without document-level horizontal overflow. The complete existing suite continued to pass, including the experimental, human and structure-viewer regression tests.

These checks establish presentation and data fidelity within the tested snapshots. They do not independently establish model accuracy, causal kinase–substrate relationships, matched biological samples or the statistical validity of the redefined association score.
