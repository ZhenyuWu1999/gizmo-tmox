#!/bin/bash
#SBATCH --job-name=GIZMO-Hydro
#SBATCH --time=00:20:00
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=/home/zwu/Hydro_data_analysis/Data_gizmo/_sbatch/slurm-%j.log

set -euo pipefail

REPO_ROOT="/home/zwu/gizmo/gizmo-tmox"
TEST_NAME="${TEST_NAME:-gresho_2d}"
TEST_ROOT="${TEST_ROOT:-${REPO_ROOT}/hydro_tests/${TEST_NAME}}"
DATA_ROOT="${DATA_ROOT:-/home/zwu/Hydro_data_analysis/Data_gizmo/${TEST_NAME}}"

RUN_NAME="${RUN_NAME:-mfv_glass48_ngb20}"
PARAM_TEMPLATE="${PARAM_TEMPLATE:-${TEST_ROOT}/params/gresho48.params}"
IC_FILE="${IC_FILE:-${TEST_ROOT}/ICs/gresho_ics_glass48.hdf5}"
BINARY="${BINARY:-${REPO_ROOT}/GIZMO}"
OUTPUT_DIR="${OUTPUT_DIR:-${DATA_ROOT}/${RUN_NAME}}"
RUNTIME_PARAM="${OUTPUT_DIR}/$(basename "${PARAM_TEMPLATE}")"
IC_PARAM_VALUE="${IC_FILE%.hdf5}"

mkdir -p "${DATA_ROOT}"
mkdir -p "${OUTPUT_DIR}"

SLURM_LOG="${OUTPUT_DIR}/slurm-${SLURM_JOB_ID:-nojob}.$(date +%Y%m%d_%H%M%S).log"
GIZMO_LOG="${OUTPUT_DIR}/gizmo-${SLURM_JOB_ID:-nojob}.$(date +%Y%m%d_%H%M%S).log"

exec > "${SLURM_LOG}" 2>&1

echo "Host: $(hostname)"
echo "Job ID: ${SLURM_JOB_ID:-no_slurm_jobid}"
echo "Repository root: ${REPO_ROOT}"
echo "Test name: ${TEST_NAME}"
echo "Test root: ${TEST_ROOT}"
echo "Binary: ${BINARY}"
echo "Parameter template: ${PARAM_TEMPLATE}"
echo "Initial conditions: ${IC_FILE}"
echo "InitCondFile parameter value: ${IC_PARAM_VALUE}"
echo "Output directory: ${OUTPUT_DIR}"
echo "Slurm log: ${SLURM_LOG}"
echo "GIZMO log: ${GIZMO_LOG}"
echo "MPI tasks: ${SLURM_NTASKS:-1}"

if [ ! -x "${BINARY}" ]; then
  echo "GIZMO binary not found or not executable: ${BINARY}"
  exit 1
fi

if [ ! -f "${PARAM_TEMPLATE}" ]; then
  echo "Parameter template not found: ${PARAM_TEMPLATE}"
  exit 1
fi

if [ ! -f "${IC_FILE}" ]; then
  echo "Initial conditions file not found: ${IC_FILE}"
  exit 1
fi

# Keep the checked-in template unchanged. Each job writes its own runtime
# parameter file inside the output directory, then patches the actual IC and
# output paths below.
cp "${PARAM_TEMPLATE}" "${RUNTIME_PARAM}"

python3 - "${RUNTIME_PARAM}" "${OUTPUT_DIR}" "${IC_PARAM_VALUE}" <<'PY'
import pathlib
import sys

param_path = pathlib.Path(sys.argv[1])
output_dir = sys.argv[2]
ic_file = sys.argv[3]

# Rewrite the runtime parameter copy so job-specific paths from submit_slurm.sh
# take precedence over the placeholder values stored in the template.
lines = param_path.read_text().splitlines()
keys = {"OutputDir": output_dir, "InitCondFile": ic_file}
seen = set()
updated = []

for line in lines:
    stripped = line.strip()
    if not stripped or stripped.startswith("%"):
        updated.append(line)
        continue
    parts = stripped.split()
    key = parts[0]
    if key in keys:
        updated.append(f"{key:<34} {keys[key]}")
        seen.add(key)
    else:
        updated.append(line)

for key, value in keys.items():
    if key not in seen:
        updated.append(f"{key:<34} {value}")

param_path.write_text("\n".join(updated) + "\n")
PY

git -C "${REPO_ROOT}" rev-parse HEAD > "${OUTPUT_DIR}/git_commit.txt"
git -C "${REPO_ROOT}" status --short > "${OUTPUT_DIR}/git_status.txt"

if [ -f "${TEST_ROOT}/Config.sh" ]; then
  cp "${TEST_ROOT}/Config.sh" "${OUTPUT_DIR}/Config.sh.used"
fi

if [ -f "${REPO_ROOT}/GIZMO_config.h" ]; then
  cp "${REPO_ROOT}/GIZMO_config.h" "${OUTPUT_DIR}/GIZMO_config.h.used"
fi

echo "Runtime parameter file written to ${RUNTIME_PARAM}"
echo "Launching GIZMO..."

cd "${OUTPUT_DIR}"

if command -v mpirun >/dev/null 2>&1; then
  mpirun -np "${SLURM_NTASKS:-1}" "${BINARY}" "${RUNTIME_PARAM}" > "${GIZMO_LOG}" 2>&1
else
  "${BINARY}" "${RUNTIME_PARAM}" > "${GIZMO_LOG}" 2>&1
fi

echo "Run completed."
