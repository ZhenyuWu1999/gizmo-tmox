#!/bin/bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${REPO_ROOT:-${SCRIPT_DIR}}"
CONFIG_FILE="${CONFIG_FILE:-hydro_tests/gresho_2d/Config_MFV.sh}"
EXEC="${EXEC:-GIZMO}"
CLEAN_FIRST="${CLEAN_FIRST:-1}"
SYSTYPE="${SYSTYPE:-LocalMac}"
JOBS="${JOBS:-8}"

cd "${REPO_ROOT}"

echo "Repository root: ${REPO_ROOT}"
echo "Config file: ${CONFIG_FILE}"
echo "Executable: ${EXEC}"
echo "System type: ${SYSTYPE}"

if [ ! -f "${CONFIG_FILE}" ]; then
  echo "Config file not found: ${CONFIG_FILE}"
  exit 1
fi

if [ "${CLEAN_FIRST}" = "1" ]; then
  echo "Running make clean"
  make SYSTYPE="${SYSTYPE}" CONFIG="${CONFIG_FILE}" EXEC="${EXEC}" clean
fi

echo "Building GIZMO"
make -j "${JOBS}" SYSTYPE="${SYSTYPE}" CONFIG="${CONFIG_FILE}" EXEC="${EXEC}"

echo "Build completed: ${REPO_ROOT}/${EXEC}"
