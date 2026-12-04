# LysPTM-StateDB

Public web atlas for lysine modification states and perturbation responses.

- **Website:** https://slightlyhug.github.io/LysPTM-StateDB/
- **OmniK preprint DOI:** [10.64898/2026.12.02.770747](https://doi.org/10.64898/2026.12.02.770747)
- **Data DOI:** https://doi.org/10.5281/zenodo.24533479

This website provides browser-based searches of the published Zenodo V1.0 tables. It includes all 1,039,044 StateDB source rows and all 2,363,865 perturbation source rows, preserving every original field string and duplicate source row. It is independent of the internal workbench server.

Search by UniProt accession or source gene label, inspect PTM states and cross-source attributions, explore perturbation records by protein or by project/comparison, filter source-reported effects and significance, and download filtered TSV results. Query URLs can be copied and shared. Model code, weights and the complete FASTA/PDB demo are available in [OmniK](https://github.com/Slightlyhug/OmniK).

## Human predictions, function and PPI

The additional `#human` layer contains the four supplied OmniK human hub tables, with ascending score cutoffs 0.5, 0.6, 0.7 and 0.8. These contain 404,399 / 349,816 / 317,535 / 290,795 lysine sites across 19,951 / 19,845 / 19,745 / 19,665 proteins. The supplied tables include sites with 3–8 called PTM classes. PTM conjunction and minimum multiplicity filters must match the same lysine, not different sites on a protein. Batch accession/gene searches, functional term searches, PPI coverage and ranking support candidate discovery.

Protein pages connect original prediction scores and source fields to reviewed UniProt function summaries, subcellular location, GO BP/MF/CC with evidence/references, Reactome membership and the supplied 93,471 PPI edges among 1,928 proteins. GO/Reactome terms link back to matching human candidates. PPI neighborhoods support pan/zoom, node dragging and partner navigation; the table and exports contain every filtered neighbor, while the graph shows the top 20 by supplied score. Shared annotations are descriptive context, not enrichment statistics. Full original threshold/PPI files and filtered TSV exports are available.

All functional joins use exact accessions. The annotation snapshot, UniProt release, source SHA-256 hashes and scientific interpretation policies are recorded in `docs/data/human/manifest.json`. This is a separate addition to the Zenodo V1.0 experimental tables; it does not change their counts or imply that the new files are part of that DOI. Missing annotations/PPI edges do not establish a biological negative. Predictions are not observed occupancy, and protein annotations do not assign lysine-specific effects or pathway activation.

Rebuild and validate this layer separately, retaining the existing experimental `docs/data/` files:

```bash
python3 scripts/build_human.py --source-dir /path/to/LysPTM-StateDB --output rebuilt-human --cache .cache/human
python3 scripts/validate_human.py --source-dir /path/to/LysPTM-StateDB --data rebuilt-human
```

Use a new output directory, then replace only `docs/data/human/` after validation. The builder downloads and caches reviewed human UniProt function summaries on its first run. Retain the cache and provenance JSON to reproduce the same UniProt snapshot. GO and Reactome source paths are under `clinical_functional_annotations_20261123/functional_enrichment/observed_state/annotations/`. Archived enrichment results are not reused for prediction cohorts.

## Perturbation kinase association layer

The additional `#kinases` layer is a **derived reconstruction**, separate from the two Zenodo V1.0 experimental tables; it does not change their counts. The perturbation data contain no Ser/Thr/Tyr phosphorylation, so classical KSEA is unavailable and kinase "activity" is redefined as the **strength of the association between a kinase and the lysine modifications observed under a perturbation**.

It contains 26,582 kinase×background atlas nodes across 113 backgrounds, 575 catalogue kinases, 165,822 per-comparison activity records across 584 comparisons, and 284 curated HIGH-plus-orthogonal nodes. Confidence levels (HIGH / MEDIUM / LOW) are a hierarchical reconstruction (M1–M6); `confidence_v3` additionally folds orthogonal cell-line kinome evidence at weight 0.5 and applies only to nodes with a matched cell line. `combined_q_bh`, `fisher_p` and the activity `status` are source-reported by the kinase pipeline; the website performs no new p-value or FDR certification.

The layer exposes two query routes: **By kinase** (catalogue → atlas nodes, activity records and curated nodes) and **By study & condition** (comparison directory → its kinase activity records). Both routes, plus an in-layer sources/downloads view, are indexed separately from the perturbation-atlas comparison names. Orthogonal fields describe a cell-line kinome Cscore baseline; orthogonal support is not asserted to raise the reconstructed confidence level. Source SHA-256 hashes and scientific interpretation policies are recorded in `docs/data/kinase/manifest.json`.

Rebuild and validate this layer separately, retaining the existing experimental and human `docs/data/` files:

```bash
python3 scripts/build_kinase.py --v1-dir /path/to/kinase_lysptm_atlas_20261204_v1/outputs --ortho-dir /path/to/kinase_lysptm_atlas_orthogonal_20261204_v1/outputs --output rebuilt-kinase
python3 scripts/validate_kinase.py --v1-dir /path/to/kinase_lysptm_atlas_20261204_v1/outputs --ortho-dir /path/to/kinase_lysptm_atlas_orthogonal_20261204_v1/outputs --data rebuilt-kinase
```

Use a new output directory, then replace only `docs/data/kinase/` after validation. The builder refuses to write into a non-empty output path.

## Run locally

The published static site is in `docs/`. Serve it over HTTP (opening `index.html` as a local file will not work):

```bash
python -m http.server 8080 --directory docs
# Open http://localhost:8080/
```

Use a current browser supporting `DecompressionStream`. No login, backend database, private network access or model inference service is required. Compressed shards are loaded only for selected proteins, kinases or experimental comparisons. The complete public snapshot is approximately 690 MB including human predictions, the kinase layer and full downloads; a search downloads a small index and the relevant shards, rather than all records.

## Usage statistics

The strip below the header reports website views and Zenodo V1.0 archive views, downloads and unique downloads. Website views use the Busuanzi counter, keyed to this project's GitHub Pages URL and counted from the introduction of the strip; navigation between atlas views counts as a view. Zenodo figures come from the public record API and cover the whole V1.0 archive, including model weights and files not used by the website, not only the two experimental tables. Zenodo's unique download metric follows its own deduplication and does not identify people. Statistics are informational only: failures leave the atlas and downloads usable, and local previews show `Preview` instead of contacting the counter. Busuanzi is a third-party service, so visitors' browsers contact it and send this page's URL.

## Three-dimensional structure context

Each PTM-state protein page includes a **Load 3D structure** action. For example, open `#states?protein=P04637&position=382&structure=4buz&chain=P` and load the structure. The selector lists experimental PDB entries/chains and available AlphaFold predictions for the exact accession. Reported sites are amber; the selected site is magenta. Select a site or click its atoms to update the record table and shareable URL. Focus, reset, rotation and PNG export are available on desktop and mobile.

The site remains fully static. It loads the locally vendored 3Dmol.js 2.5.3 viewer only on request, uses PDBe's `best_structures` catalogue and UniProt/chain mappings, retrieves residue-level SIFTS XML from EBI, and renders the asymmetric-unit BinaryCIF coordinates from RCSB. PDB annotation uses the SIFTS residue's label chain and label sequence number, verified against the displayed atoms and a supported lysine residue identity. Author numbering is displayed without assuming that a constant offset maps UniProt to PDB. Insertions, unobserved residues, ambiguous correspondences and sequence mismatches cannot silently acquire a highlight. Unknown modified residue codes are withheld rather than guessed.

AlphaFold metadata is queried dynamically; the model version and PDB download URL come from that response. Only exact-accession, single-chain predictions with a fully matched coordinate/API sequence are eligible. Isoforms are not replaced by canonical accessions. AlphaFold uses its standard pLDDT confidence colours and displays the selected residue's pLDDT separately from PTM labels. Predictions are explicitly labelled and are not experimental structural evidence. Structure availability, sequence versions and experimental coverage vary between proteins. The viewer does not infer simultaneous PTM occupancy or run OmniK inference.

Structure metadata and coordinates are live external resources, separate from the frozen Zenodo tables. Network failures leave the atlas records usable and allow another structure or retry. All reported source positions for the protein are considered for structural annotation, independently of table filters. The viewer reuses one WebGL context when navigating and cancels obsolete requests. Its implementation is in `docs/assets/structure.js` and `structure-mapping.js`; fixture-based tests include real TP53 4BUZ K382 (ALY), absent K386 and an AlphaFold model.

Third-party viewer and icon licences are retained in `docs/assets/vendor/`. See [THIRD_PARTY.md](THIRD_PARTY.md).

## Rebuild the data

Python 3.10+ standard library only:

```bash
python scripts/build_data.py --download --output rebuilt-data
# Or use verified copies of the two TSVs already on disk:
python scripts/build_data.py --source-dir /path/to/zenodo-tsvs --output rebuilt-data
```

The builder verifies exact byte sizes and MD5 hashes against the versioned Zenodo files before processing. Use a new output directory; existing releases are not overwritten. Replace `docs/data/` with the rebuilt directory after validation. Plan for about 12 GB of temporary disk space and sufficient free memory for one response shard. The generated manifest records counts, facets, columns, provenance and query conventions. Gzip timestamps are fixed for stable artifacts.

The experimental layer uses only `LysPTM-StateDB-all-resours.tsv` and `Perturbation_PTM_data.tsv`. Neither live database changes nor older internal analysis statistics are silently added. Gene labels in this layer are available only where supplied by the StateDB table; a missing match does not establish absence of a protein or PTM. Rebuild the separate human and kinase layers as described above after replacing experimental data.

## Validation

`python scripts/validate_data.py --source-dir /path/to/zenodo-tsvs` verifies all deployed shard counts against the sources and checks sampled complete rows through both protein and study routes. `python3 scripts/validate_human.py` and `python3 scripts/validate_kinase.py` independently verify their layers against the supplied source tables, checking every deployed field and SHA-256 provenance. Browser tests cover search, filters, empty states, source-record dialogs, shared links, export, mobile layout and data failures. With a local server on port 8080, run `BASE_URL=http://127.0.0.1:8080/ npm test` after installing the development dependencies and Playwright Chromium. The structure tests use fixed public-source fixtures, not live API availability, and require a working WebGL backend (software SwiftShader is enabled in the test). See [VALIDATION.md](VALIDATION.md) for the tested release.

## Publication and maintenance

GitHub Pages serves `main:/docs` at the website address above, with HTTPS. All runtime URLs are relative, so project-site hosting works without the internal IP. To update, rebuild and validate the snapshot, commit the intended changes, push `main`, and check the Pages build and public URL. Keep the DOI, source manifest and field interpretation synchronized with any new release. Do not replace published counts with counts from a different analysis layer.

If you use LysPTM-StateDB in your research, cite the [OmniK bioRxiv preprint](https://doi.org/10.64898/2026.12.02.770747). For data availability, link to the website for interactive access and cite the version DOI for the underlying archive. See [Data & citation](https://slightlyhug.github.io/LysPTM-StateDB/#downloads) for suggested wording and separate BibTeX entries for the preprint and the archive.

## Interpretation and license

State overlap across sources does not demonstrate simultaneous occupancy, competition or causal crosstalk. Perturbation effects, quality tiers, significance flags and coordinate labels are source-reported, not newly certified here. No absent record is treated as a negative observation. No new inferential p-values or model predictions are generated by this website. In the kinase layer, "activity" is a derived kinase–lysine-PTM association strength, combined statistics are source-reported, and orthogonal support is not asserted to raise the reconstructed confidence level.

Website code: [MIT](LICENSE). Experimental data and their query shards: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), with attribution to the [Zenodo V1.0 archive](https://doi.org/10.5281/zenodo.24533479). The additional human layer retains its separate source attributions and terms in [DATA_LICENSE.md](DATA_LICENSE.md). The additional kinase layer retains its own source tables and policy in `docs/data/kinase/manifest.json`. Upstream database attributions are retained in source fields.
