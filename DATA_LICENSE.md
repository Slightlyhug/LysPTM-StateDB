# Data attribution

The experimental tables and generated shards under `docs/data/`, excluding the separate `human/` layer, derive from the published OmniK / LysPTM-StateDB resource release, Zenodo V1.0:

Peng, Jiahua; Fang, Yingbo; Li, Muxuan; Xiao, Yueming; Qian, Qiuting; Wang, Zirui; Qu, Yuan; Liu, Jingliang; Fu, Rao; Zhao, Jingjing; Zhao, Make; Chen, Qiuxu; Ke, Yuehai; and Chi, Ying (2026). *OmniK: Model weights and benchmark datasets for lysine post-translational modification prediction*. Zenodo. https://doi.org/10.5281/zenodo.24533479

License: Creative Commons Attribution 4.0 International, https://creativecommons.org/licenses/by/4.0/ . The website adds lossless query partitions, indexes, counts and presentation. All original source columns, values and duplicate records are retained. Cite the resource archive and retain source database / project attribution when redistributing results. Data records do not themselves establish causality or simultaneous modification occupancy.

## Additional human layer

`docs/data/human/` is an additional snapshot of author-supplied OmniK predictions and a PPI CSV, combined with exact-accession annotations. It is not asserted to be part of Zenodo V1.0. Original filenames and SHA-256 hashes are recorded in its manifest. The PPI CSV does not specify its underlying model, source databases or independent reuse terms; the website preserves that limitation and does not claim experimentally validated binding or assign it a new upstream licence.

UniProt function summaries are from UniProtKB reviewed human entries, release 2026_04 (https://www.uniprot.org/help/license, CC BY 4.0). GO terms and human direct annotations are from the Gene Ontology snapshot retrieved 2026-08-20 (https://geneontology.org/docs/go-citation-policy/, CC BY 4.0); evidence and source references are retained. Reactome human pathway membership is from release 97, retrieved 2026-08-25 (https://reactome.org/license, CC0). Cite these resources and the original annotation contributors when reusing functional exports. Resource-level provenance remains distinct from a lysine-specific functional claim.
