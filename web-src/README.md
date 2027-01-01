# StarSolve browser edition

Serve web/ on HTTPS or run python -m http.server 8080 --directory web and open http://localhost:8080/. The JavaScript and WebAssembly are prebuilt. Apache can use the bundled .htaccess if overrides are enabled. Use application/wasm for core.wasm. Increment the version in web/sw.js before deploying changed assets.

To rebuild from the project root activate Emscripten 4.0.23, point EIGEN_DIR at Eigen 3.4.0 and run sh web-src/build.sh. The browser detector consumes RGBA and calls the C++ matching engines. The worker retains one catalog and is replaced when switching modes. Only one solve runs at a time. Photos are resized to a maximum long edge of 3000 pixels. JSON pixel coordinates refer to that image. Live mode is wide only. This build omits CLI planet and aircraft annotations and GoPro-specific preprocessing.

Catalog downloads are optional and excluded from this package. To host the links place the matching hipparcos.bin and deep.bin in web/catalogs/ from https://www.awright2009.com/starsolve/catalogs/ using the individual filenames. web/catalogs.json lists file sizes and SHA-256 hashes of consecutive 8 MiB chunks. Select catalogs with the file picker. IndexedDB stores a copy when requested. Keep original files outside the app as storage can be evicted. The offline shell cache never downloads catalogs.

Test by importing Hipparcos, waiting for Offline ready and Saved on device, disconnecting, reloading, then pressing Solve image on Orion. Confirm a new verified result near RA 86°, Dec −7° replaces the saved example. Check camera permission, capture, live stop and switching catalogs. See web/NOTICE.txt for data attribution. Orion by Taavi Niittee (CC0).
