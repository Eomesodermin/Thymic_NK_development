# Marvin (Uni Bonn HPC) job scripts for Stream A VDJ re-alignment

Provenance only: these are the SLURM scripts as run in July 2026. Paths are hard-coded to the (now deleted) workspace
`/lustre/scratch/data/dcorvino_hpc-thymic_nk_development` and to `$HOME/software`.

Software: Cell Ranger 9.0.1; reference `refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0`; `sc-dandelion` Apptainer image (`sc-dandelion_latest.sif`).
All jobs ran `cellranger vdj --chain TR` on public ENA FASTQs (URLs are inside the submit scripts).

| Script | Purpose |
|---|---|
| `cr_vdj_smoke.sh`, `egress_test.sh` | one-library smoke test and download test |
| `cr_vdj_one.sh`, `submit_all.sh`, `resubmit.sh`, `resubmit15.sh` | Dominguez Conde atlas (E-MTAB-11536): 77 libraries (63 TCR + 14 TCRgd) |
| `cr_vdj_suo_one.sh`, `cr_vdj_suo_fix.sh`, `cr_vdj_suo_fix2.sh`, `submit_suo_all.sh`, `resubmit_suo_failed.sh`, `suo_align_batch.json` | Suo developing-immune atlas (E-MTAB-11388): 64 TCR libraries, with verified-download fixes |
| `ddl_pp_test.sh`, `dandelion_preprocess_all.sh` | `dandelion-preprocess` on the Suo contigs, producing `*_all_contig_dandelion.tsv` |

Outputs (contig tables, metrics, logs) are archived on Zenodo (draft data record; DOI to be added on publication). Raw FASTQs are not archived.
