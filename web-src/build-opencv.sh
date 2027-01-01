#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
: "${OPENCV_SRC:?Set OPENCV_SRC to the OpenCV source directory}"
: "${OPENCV_BUILD:=build-web/opencv}"
emcmake cmake -S "$OPENCV_SRC" -B "$OPENCV_BUILD" -G Ninja \
 -DCMAKE_BUILD_TYPE=Release "-DBUILD_LIST=core,imgproc" -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTS=OFF -DBUILD_PERF_TESTS=OFF -DBUILD_EXAMPLES=OFF -DBUILD_opencv_apps=OFF -DBUILD_opencv_js=OFF \
 -DWITH_IPP=OFF -DWITH_OPENCL=OFF -DWITH_ITT=OFF -DWITH_PTHREADS_PF=OFF -DWITH_ADE=OFF \
 -DCV_ENABLE_INTRINSICS=OFF -DCMAKE_CXX_FLAGS=-fexceptions -DCMAKE_C_FLAGS=-fexceptions -DOPENCV_DISABLE_FILESYSTEM_SUPPORT=ON
cmake --build "$OPENCV_BUILD" --target opencv_imgproc
