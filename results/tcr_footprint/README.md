# Stream A (TCR footprint): result tables and provenance

Tables behind report section 6.2 (Q1/Q2). They were produced in July 2026 in an interactive analysis session; the Fisher tests, the NK denominator subsetting and the T-cell comparator code ran inline and were **not saved as a standalone script**. `scripts/tcr_footprint/harvest_footprint.py` reproduces the per-library contig pooling and NK bright/dim counts only. These CSVs are therefore the primary record of the numbers.

| File | Content |
|---|---|
| `q1q2_bright_vs_dim_footprint.csv` (+ `.png`) | bright vs dim k/n, odds ratio, p (report 6.2 direct Q2 test) |
| `footprint_by_cellclass.csv` (+ `.png`) | NK bright/dim, gdT, CD8, CD4 footprint rates (noise-floor benchmark) |
| `domconde_nk_footprint_percell.csv` | per-NK-cell contig calls, Dominguez Conde atlas |
| `footprint_stage_bycell.csv` | per-cell join of atlas labels and contig class |
| `emtab12524_footprint_percell.csv` | cycloheximide (NMD-block) control, E-MTAB-12524 |
| `harvest_map.json` | VDJ library to GEX/atlas prefix map used by `harvest_footprint.py` (77 libraries: 64 direct, 13 pooled via `czi_prefix_map.json`) |

## Inputs and versions
- Contig tables: Zenodo data record (Cell Ranger 9.0.1, `refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0`, `--chain TR`).
- Atlas object `tildc.h5ad` (Dominguez Conde T/ILC compartment, CellTypist labels), downloaded 2026-07-07, 1,762,461,938 bytes, sha256 `6996ccd3e63db4a936e58ff38dcfa2d5570ede7966d26a4afd747e08903ef5d4`. It is believed to be CELLxGENE collection dataset `ae29ebd0-1973-40a4-a6af-d15a5f77a80f`, but this was not verified; match on the sha256 first.
- Dandelion container: `sc-dandelion_latest.sif` pulled 2026-07-07 (unpinned), sha256 `28d54131833c5faec8d63190252bacbbe255e3ce9a4b812facd2a0a3040991e6`.

## Known caveat
A later independent barcode-overlap check (ILT-atlas project, `DC22_vdj_library_map.csv`) disagrees with `harvest_map.json` for 8 of the 77 Dominguez Conde libraries (3 point to a different GEX library: TCR_Pan_T7991613, TCR_Pan_T7991624, TCR_Pan_T8010345; 5 have too little barcode evidence to join). For the Suo libraries the deposited lane-to-GEX map is overridden in 2 cases and weak in 8. The Q1/Q2 and Dandelion joins used the deposited maps. The effect is expected to be small (a wrong prefix gives few matches) but has not been quantified.
