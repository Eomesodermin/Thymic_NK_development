#!/bin/bash
#SBATCH --job-name=ddl_pp_test
#SBATCH --account=ag_iei_abdullah
#SBATCH --partition=intelsr_short
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=32G --time=01:00:00
#SBATCH --output=%x_%j.log
set -euo pipefail
WS=/lustre/scratch/data/dcorvino_hpc-thymic_nk_development
SIF=$HOME/software/sc-dandelion_latest.sif
PP=$WS/processed/dandelion_reproduction/pp_test
rm -rf $PP; mkdir -p $PP; cd $PP
for LANE in FCA_gut8090111 FCA_gut8090112; do
  D=$WS/work/suovdj_$LANE/outs
  mkdir -p $PP/$LANE
  cp $D/all_contig_annotations.csv $PP/$LANE/
  cp $D/all_contig.fasta $PP/$LANE/
  echo "staged $LANE $(wc -l < $PP/$LANE/all_contig_annotations.csv) contigs"
done
START=$SECONDS
apptainer run -B $PP:$PP --pwd $PP $SIF \
  dandelion-preprocess --chain TR --org human --file_prefix all --keep_trailing_hyphen_number 2>&1 | tail -20
echo "=== PP DONE ELAPSED $((SECONDS-START))s ==="
echo "=== outputs ==="
find $PP -name '*_dandelion.tsv' -exec sh -c 'echo "$1: $(wc -l < $1) rows"' _ {} \;
