#!/usr/bin/env bash
# Twin zigzag checks (2026-12-13): STAGE=split (MODE=early|late|bins) or STAGE=composition.
#SBATCH --job-name=twins-check
#SBATCH --account=torch_pr_570_general
#SBATCH --partition=cs
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/td2248/projects/kleven_acs_pilot_20260917/output/national_acs_twins_es_20261211/logs/%x_%j.log
set -euo pipefail
ROOT=/scratch/td2248/projects/kleven_acs_pilot_20260917
C=$ROOT/code_twins_es_20261211
module load r/4.5.1
export R_LIBS_USER="$ROOT/Rlibs:/scratch/td2248/R_libs" OMP_NUM_THREADS=1
export TWINS_OUT=$ROOT/output/national_acs_twins_es_20261211 PARTITION_DIR=$ROOT/output/national_acs_source_stage_20260921/partitions
case "${STAGE:?}" in
  split) Rscript --vanilla $C/twins_es_split.R ;;
  composition) Rscript --vanilla $C/twins_es_composition.R ;;
esac
