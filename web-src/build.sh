#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
: "${EIGEN_DIR:?Set EIGEN_DIR to the directory containing Eigen/}"
: "${OPENCV_SRC:?Set OPENCV_SRC to the OpenCV source directory}"
: "${OPENCV_BUILD:=build-web/opencv}"
mkdir -p build-web
emcc -O3 -DNDEBUG -fexceptions -c third_party/engine/astronomy.c -o build-web/astro.o
em++ -O3 -DNDEBUG -fexceptions -std=c++17 -I. -I"$EIGEN_DIR" \
 -I"$OPENCV_BUILD" -I"$OPENCV_SRC/modules/core/include" -I"$OPENCV_SRC/modules/imgproc/include" \
 -DSTARSOLVE_SINGLE_DEEP_CATALOG web-src/browser.cpp imaging.cpp objects.cpp build-web/astro.o solver.cpp deep.cpp catalog.cpp \
 "$OPENCV_BUILD/lib/libopencv_imgproc.a" "$OPENCV_BUILD/lib/libopencv_core.a" \
 -lworkerfs.js -sMODULARIZE=1 -sEXPORT_NAME=StarSolve -sENVIRONMENT=worker \
 -sALLOW_MEMORY_GROWTH=1 -sSTACK_SIZE=2097152 -sEXPORTED_FUNCTIONS=_solve_frame,_malloc,_free \
 -sEXPORTED_RUNTIME_METHODS=FS,WORKERFS,UTF8ToString,HEAPU8 -o web/core.js
