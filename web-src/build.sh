#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
: "${EIGEN_DIR:?Set EIGEN_DIR to the directory containing Eigen/}"
em++ -O3 -DNDEBUG -fexceptions -std=c++17 -I. -I"$EIGEN_DIR" \
 -DSTARSOLVE_SINGLE_DEEP_CATALOG web-src/browser.cpp solver.cpp deep.cpp catalog.cpp \
 -lworkerfs.js -sMODULARIZE=1 -sEXPORT_NAME=StarSolve -sENVIRONMENT=worker \
 -sALLOW_MEMORY_GROWTH=1 -sSTACK_SIZE=2097152 -sEXPORTED_FUNCTIONS=_solve_frame,_malloc,_free \
 -sEXPORTED_RUNTIME_METHODS=FS,WORKERFS,UTF8ToString,HEAPU8 -o web/core.js
