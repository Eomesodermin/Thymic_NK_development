# Stream A (TCR footprint): result tables and provenance

Tables behind report section 6.2 (Q1/Q2), **regenerated in December 2026** by `scripts/tcr_footprint/harvest_footprint.py` from the archived Cell Ranger contig tables (Zenodo data record), `harvest_map.json` and the atlas object `tildc.h5ad`.

## Correction history (read this)
The July 2026 tables were produced in an interactive session and had two problems, found in an audit before the HPC workspace was deleted:
1. The bright-vs-dim table used a superseded library-to-atlas join (13 pooled CZI libraries mapped onto 6 prefixes; denominators 2,762 / 2,847). The join was corrected later the same morning (7 libraries re-assigned) and the cell-class table used the corrected one (4,071 / 5,071), so the report mixed two joins.
2. Cells that appear in both an alpha-beta (TCR) and a gamma-delta (TCRgd) library of the same sample share an atlas prefix and were counted once per library. The corrected run collapses to one row per unique atlas cell (347 unique NK cells with a contig, from 366 library-level rows).

Corrected result (conclusion unchanged: no enrichment in CD56bright): non-productive-only 16/4071 vs 22/5071 (OR 0.91, p 0.87); any non-productive 55/4071 vs 54/5071 (OR 1.27, p 0.24); any TCR contig 160/4071 vs 187/5071 (OR 1.07, p 0.55). The superseded July files are kept in the Zenodo record under `superseded_2026-07-08/` for the audit trail.

## Files
| File | Content |
|---|---|
| `q1q2_bright_vs_dim_footprint.csv` | bright vs dim k/n, odds ratio, Fisher p (report 6.2) |
| `bright_vs_dim_counts.csv` | counts per NK class and aligned-NK denominators |
| `footprint_by_cellclass.csv` | NK rows regenerated; **gdT, CD8, CD4 rows are unchanged from July and were not re-checked** for library-level double counting (the original inline code for those comparators was not recovered into a script) |
| `domconde_nk_footprint_percell.csv` | one row per unique NK cell with a TCR contig |
| `per_library_join_summary.csv` | per-library barcode match counts for the join |
| `emtab12524_footprint_percell.csv` | cycloheximide (NMD-block) control, E-MTAB-12524 (unchanged) |
| `harvest_map.json` | VDJ library to atlas prefix map (77 libraries: 64 direct, 13 pooled), the corrected version |

## Inputs and versions
- Contig tables: Zenodo data record (Cell Ranger 9.0.1, `refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0`, `--chain TR`).
- Atlas object `tildc.h5ad` (Dominguez Conde T/ILC compartment, CellTypist labels), downloaded 2026-07-07, 1,762,461,938 bytes, sha256 `6996ccd3e63db4a936e58ff38dcfa2d5570ede7966d26a4afd747e08903ef5d4`. Believed to be CELLxGENE dataset `ae29ebd0-1973-40a4-a6af-d15a5f77a80f` (not verified; match on the sha256 first).
- Dandelion container `sc-dandelion_latest.sif`, pulled 2026-07-07 (unpinned; signature verification was skipped at pull), sha256 `28d54131833c5faec8d63190252bacbbe255e3ce9a4b812facd2a0a3040991e6`.
- Reproduce: `python scripts/tcr_footprint/harvest_footprint.py <dir with unpacked contig tables> results/tcr_footprint/harvest_map.json tildc.h5ad`

## Known caveat
An independent barcode-overlap check (ILT-atlas project, `DC22_vdj_library_map.csv`) disagrees with `harvest_map.json` for 8 of the 77 Dominguez Conde libraries (3 point to a different GEX library: TCR_Pan_T7991613, TCR_Pan_T7991624, TCR_Pan_T8010345; 5 have too little barcode evidence to join). For the Suo libraries the deposited lane-to-GEX map is overridden in 2 cases and weak in 8. The Q1/Q2 and Dandelion joins used the deposited maps; the effect has not been quantified.
