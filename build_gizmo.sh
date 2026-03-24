#!/bin/bash

set -euo pipefail

REPO_ROOT="/home/zwu/gizmo/gizmo-tmox"
CONFIG_FILE="${CONFIG_FILE:-hydro_tests/gresho_2d/Config_MFV.sh}"
EXEC="${EXEC:-GIZMO}"
CLEAN_FIRST="${CLEAN_FIRST:-1}"

cd "${REPO_ROOT}"

echo "Repository root: ${REPO_ROOT}"
echo "Config file: ${CONFIG_FILE}"
echo "Executable: ${EXEC}"

if [ ! -f "${CONFIG_FILE}" ]; then
  echo "Config file not found: ${CONFIG_FILE}"
  exit 1
fi

if [ "${CLEAN_FIRST}" = "1" ]; then
  echo "Running make clean"
  make clean
fi

echo "Building GIZMO"
make CONFIG="${CONFIG_FILE}" EXEC="${EXEC}"

echo "Build completed: ${REPO_ROOT}/${EXEC}"
