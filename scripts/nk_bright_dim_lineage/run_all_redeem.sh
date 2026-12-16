#!/bin/bash
# Batch: extract each BMMC consensus tarball, export its Seurat annotation, ingest joined h5ad.
set -e
R=/Users/dilloncorvino/Documents/HPC_data/Thymic_NK_development/raw/GSE219014_redeem
P=/Users/dilloncorvino/Documents/HPC_data/Thymic_NK_development/processed/GSE219014
S=/Users/dilloncorvino/Documents/Github/Eomesodermin/Thymic_NK_development/scripts/analysis/development_brightdim
RS=/Users/dilloncorvino/.claude-science/conda/envs/mtclone-r/bin/Rscript
PY=/Users/dilloncorvino/.claude-science/conda/envs/mtclone/bin/python
mkdir -p "$P" "$R/extracted"

# donor : consensus_tarball_stem : seurat_rds : out_prefix : donor_label : sample_label
# (Young1.T1 already done)
run() {
  local cons="$1" seurat="$2" pref="$3" donor="$4" sample="$5"
  echo "=========== $donor ($sample) ==========="
  if [ ! -d "$R/extracted/$cons" ]; then
    echo "-- extracting $cons"; tar xzf "$R/consensus/$cons.tar.gz" -C "$R/extracted/"
  fi
  if [ ! -f "$P/$pref.cellmeta.tsv.gz" ]; then
    echo "-- seurat export $pref"; $RS "$S/export_redeem_seurat.R" "$R/seurat/$seurat" "$P/$pref" 2>&1 | grep -E "NK cells|exported|wrote" || true
  fi
  echo "-- ingest"
  $PY "$S/ingest_redeem.py" "$R/extracted/$cons" "$P/$pref" "$P/$pref.BMMC.h5ad" \
      --donor "$donor" --sample "$sample" 2>&1 | grep -E "match|final|cell types|schema|->" || true
}

run "Young1.T2.BMMC.Consensus.final" "Young1.All.T2.Seurat.RDS" "Young1.T2" "young-1-t2" "Young1_T2_BMMC"
run "Youn2.BMMC.Consensus.final"     "Young2.All.Seurat.RDS"    "Young2"    "young-2"    "Young2_BMMC"
run "Old1.BMMC.Consensus.final"      "Old1.BMMC_HSPC.Seurat.RDS" "Old1"     "old-1"      "Old1_BMMC"
run "Old2.BMMC.Consensus.final"      "Old2.BMMC_HSPC.Seurat.RDS" "Old2"     "old-2"      "Old2_BMMC"
echo "ALL REDEEM DONORS DONE"
