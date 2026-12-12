#!/usr/bin/env bash
# Twins inside the ACS pseudo-panel (2026-12-11). STAGE=build (array over 51 states),
# STAGE=estimate (DESIGN=A_twin|A_single|B_twin|B_single, unchanged estimator),
# STAGE=gap (DESIGN=A|B, twin-minus-singleton regression).
#SBATCH --job-name=acs-twins-es
#SBATCH --account=torch_pr_570_general
#SBATCH --partition=cs
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/td2248/projects/kleven_acs_pilot_20260917/output/national_acs_twins_es_20261211/logs/%x_%A_%a.log
set -euo pipefail
ROOT=/scratch/td2248/projects/kleven_acs_pilot_20260917
CODE=$ROOT/code_twins_es_20261211
OUT=$ROOT/output/national_acs_twins_es_20261211
module load r/4.5.1
export R_LIBS_USER="$ROOT/Rlibs:/scratch/td2248/R_libs" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
case "${STAGE:?}" in
  build)
    FIPS=(1 2 4 5 6 8 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 44 45 46 47 48 49 50 51 53 54 55 56)
    STATEFIP=${FIPS[$SLURM_ARRAY_TASK_ID]} PARTITION_DIR=$ROOT/output/national_acs_source_stage_20260921/partitions \
    DESIGNS_DIR=$ROOT/output/national_acs_headship_20261112/main/states OUTDIR=$OUT Rscript --vanilla $CODE/twins_es_build.R ;;
  estimate)
    DESIGN=${DESIGN:?} HEADSHIP_OUT=$OUT \
    ESTIMATOR_FILE=$ROOT/snapshots/national_acs_f81814dd/code/empirical/acs/kleven_pseudo/estimate_national_first_birth_housing.R \
    Rscript --vanilla $CODE/headship_estimate_rerun.R ;;
  gap)
    DESIGN=${DESIGN:?} TWINS_OUT=$OUT Rscript --vanilla $CODE/twins_es_gap.R ;;
esac
