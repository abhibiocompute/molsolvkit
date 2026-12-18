#!/usr/bin/env bash
#SBATCH --job-name=molsolvkit
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=24:00:00
#SBATCH --output=molsolvkit-%j.out
#SBATCH --error=molsolvkit-%j.err

# SLURM batch template for molsolvkit on a Linux cluster.
#
# Usage:
#   sbatch examples/run_slurm.sh molecules.csv [output.csv]
#
# Edit the executable paths below (or export MOPAC_BIN, ORCA_BIN,
# MULTIWFN_BIN in your environment / job script before submitting).
# JOBS (molecules in parallel) and THREADS (ORCA/Multiwfn threads per job)
# can also be overridden from the environment.

set -euo pipefail

# Load your site's modules here if needed, for example:
# module load orca mopac multiwfn

MOPAC_BIN="${MOPAC_BIN:-$HOME/mopac/build/mopac}"
ORCA_BIN="${ORCA_BIN:-/opt/orca/orca}"
MULTIWFN_BIN="${MULTIWFN_BIN:-$HOME/Multiwfn/Multiwfn_noGUI}"

INPUT_CSV="${1:?usage: sbatch run_slurm.sh molecules.csv [output.csv]}"
OUTPUT_CSV="${2:-$(basename "${INPUT_CSV%.*}")_descriptors.csv}"

# 2 molecules in parallel x 8 threads each = 16 CPUs (see --cpus-per-task above)
JOBS="${JOBS:-2}"
THREADS="${THREADS:-8}"

cd "${SLURM_SUBMIT_DIR:-$PWD}"

echo "molsolvkit SLURM job ${SLURM_JOB_ID:-local} on $(hostname)"
echo "input : ${INPUT_CSV}"
echo "output: ${OUTPUT_CSV}"
echo "mopac : ${MOPAC_BIN}"
echo "orca  : ${ORCA_BIN}"
echo "mwfn  : ${MULTIWFN_BIN}"
echo "jobs=${JOBS} threads=${THREADS} cpus=${SLURM_CPUS_PER_TASK:-?}"

molsolvkit "${INPUT_CSV}" \
  --mopac-path "${MOPAC_BIN}" \
  --orca-path "${ORCA_BIN}" \
  --multiwfn-path "${MULTIWFN_BIN}" \
  --jobs "${JOBS}" \
  --qm-threads "${THREADS}" \
  --multiwfn-threads "${THREADS}" \
  -o "${OUTPUT_CSV}"
