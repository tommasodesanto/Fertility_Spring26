#!/usr/bin/env bash
# Twins inside the ACS pseudo-panel: first stage, per-child ratios, age splits (2026-12-11).
#SBATCH --job-name=twins-fs
#SBATCH --account=torch_pr_570_general
#SBATCH --partition=cs
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/td2248/projects/kleven_acs_pilot_20260917/output/national_acs_twins_es_20261211/logs/%x_%j.log
set -euo pipefail
ROOT=/scratch/td2248/projects/kleven_acs_pilot_20260917
module load r/4.5.1
export R_LIBS_USER="$ROOT/Rlibs:/scratch/td2248/R_libs" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
DESIGN=${DESIGN:?} AGE_BAND=${AGE_BAND:?} TWINS_OUT=$ROOT/output/national_acs_twins_es_20261211 \
PARTITION_DIR=$ROOT/output/national_acs_source_stage_20260921/partitions \
Rscript --vanilla $ROOT/code_twins_es_20261211/twins_es_fs.R
