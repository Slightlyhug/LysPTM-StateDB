# Public atlas validation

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
