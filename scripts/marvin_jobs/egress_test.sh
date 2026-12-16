#!/bin/bash
#SBATCH --job-name=egress_test
#SBATCH --account=ag_iei_abdullah
#SBATCH --partition=intelsr_devel
#SBATCH --ntasks=1 --cpus-per-task=1 --mem=2G --time=00:03:00
#SBATCH --output=/lustre/scratch/data/dcorvino_hpc-thymic_nk_development/work/egress_%j.log
echo "NODE $(hostname)"
curl -sI --max-time 20 "https://ftp.sra.ebi.ac.uk/vol1/run/ERR924/ERR9249344/TCR_Pan_T7935503_S1_L001_R1_001.fastq.gz" 2>&1 | grep -i "HTTP\|content-length" || echo "NO_EGRESS_or_timeout"
