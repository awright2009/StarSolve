# StarSolve 0.6 • Windows x64

Offline blind plate solving for rectilinear sky photos. Extract the entire ZIP and keep StarSolve.exe, opencv_world4100.dll hipparcos.bin and deep.bin together. The included index is ready to use. Windows needs the Microsoft Visual C++ 2015–2022 x64 runtime. No Python, online service or catalog download is required to solve photos.

## Objects on a verified sky image

    StarSolve.exe sky.jpg --utc 2026-12-20T00:41:39Z --output marked.png --json marked.json
    StarSolve.exe later.jpg --planes earlier.jpg --unknowns --output motion.png

* Blue circles label planet candidates by default. Use --no-planets to disable them. Supply the exposure midpoint with --utc or use a JPEG with DateTimeOriginal and OffsetTimeOriginal. The JPEG fallback adds half the recorded exposure duration and applies only to planets. Missing time skips planets.
* Gray circles (--unknowns) show remaining unmatched detections, including noise and faint stars outside the catalog. No object identification is implied.
* Red circles (--trails) indicate suspected aircraft within one long exposure. The detector looks for a thin red or green streak with three or more approximately regularly spaced bright pulses. It marks the midpoint and endpoints of the supported segment. JSON flash_count counts candidate pulses, and trail_segment_px gives endpoints in sensor pixels without inferring direction. A steady line alone is insufficient. White-only, curved or faint tracks can be missed. Repeating lights can mimic aircraft. Use StarSolve.exe frame.jpg --preprocess --trails --output marked.png --json frame.json for the HERO13.
* The FAA Airplane Flying Handbook chapter 11, Figure 11-4 describes position lights relative to the airplane. A color by itself does not establish direction in the image. See https://www.faa.gov/sites/faa.gov/files/regulations_policies/handbooks_manuals/aviation/airplane_handbook/12_afh_ch11.pdf#page=6
* Red circles (--planes earlier.jpg) also enable trail detection, suppress stationary colored tracks, and flag compact red lights moving left or green lights moving right in image coordinates. Use consecutive, equally sized frames with a stationary camera. Lights can be confused with reflections, other moving objects or camera movement. A single photo cannot establish direction.

The offline ephemeris covers Mercury through Neptune excluding Earth. A predicted position needs a nearby detected object that is not already matched to a star. Blends, saturation, lens distortion and timestamp errors can cause misses or false positives. JSON objects use original pixel coordinates. Inspect planet_time_source and planet_jd for timing. Run python tests/objects_test.py path/to/StarSolve.exe with OpenCV for a motion regression check.

## Automatic wide and narrow search

Drag one JPEG, TIFF or PNG onto StarSolve.exe. The same program handles telescope and ordinary sky photographs. Keep both .bin files beside the executable. The program tries the low-memory wide search first and loads the larger AT-HYG index only if the first search finds no verified solution. No target, pointing, focal length, Python or network access is required. An ambiguous solution is rejected. The second pass needs roughly 400 MB of additional RAM. The console and JSON search field indicate the final search used.

For automatic mode omit --catalog. An explicit --catalog selects only a custom wide catalog. --threshold and --fit-lens apply to the wide pass. The telescope pass uses its own local peak detector and centered pinhole model. In narrow results the numeric ID is an AT-HYG ID and the name contains a proper name or TYC/AT designation. Do not mix these IDs with the HIP constellation edge file. The supplied real examples are wide field. Personal telescope images are excluded.

## GoPro HERO13 photos

Run this from the extracted directory using an original 5568 × 4872, 8-bit HERO13 Black 8:7 photo.

~~~powershell
.\StarSolve.exe GPAD1993.JPG --preprocess --labels 20 --output labeled.png --json solution.json
~~~

This optional profile uses an empirical lens calibration for one shooting mode. It checks the stored dimensions, not EXIF or camera model. Other crops, lenses, orientations or digital stabilization settings may give incorrect results. Leave the flag off for ordinary and telescope photos.

With `--preprocess`, StarSolve first identifies the central 1200 × 1200 rectified view. It then detects stars across the entire photograph at half resolution and maps those measured centroids to native pixels. The second fit adjusts orientation, focal length, optical center and radial distortion. Only measured stars near projected catalog positions can be labeled. The output retains the original full-resolution photograph.

The fit must improve the match count, meet a 2-pixel RMS limit and have spatially distributed support beyond the central field. If verification fails, the original center result remains available. A successful center solve is required. Use `--center-only` to reproduce the 0.4 behavior. This empirical profile targets the tested HERO13 8:7 mode. Other lens settings may have different distortion.

Check `full_frame` and `projection` in the JSON. For a full fit, width, height, x, y, focal length, optical center, FOV and residuals describe the original frame. The independent count and chance estimate use only outer matches beyond 0.70 times the initial focal length from the nominal center. These matches also participate in fitting. For a center solve, those coordinates and residuals describe the rectified view. In both modes source_x and source_y refer to the original photograph, in zero-based pixels.

Run `python preprocess_test.py StarSolve.exe GPAD1993.JPG` with NumPy and OpenCV Python to check a known solvable frame.

## First solve

Open PowerShell in the extracted folder and run

    .\StarSolve.exe examples\sky40.tiff --output check.png --json check.json
    .\StarSolve.exe "C:\photos\sky.jpg" --magnitudes --labels 30

The first command should report 26 matches near RA 230.668°, Dec +11.036°. By default a separate PNG named like sky_solved.png appears beside the input. Choose a writable destination. Existing output files can be replaced. Input and output paths must be distinct. Pixel coordinates refer to the stored raster, without EXIF autorotation. JPEG, PNG and 8/16-bit TIFF are the primary formats. The annotated image is an 8-bit preview, contrast stretched for 16-bit input.

* --catalog PATH selects another binary index. Otherwise StarSolve checks the working directory then the executable folder.
* --labels N limits text labels. --named-only hides unnamed labels. --magnitudes includes apparent magnitudes. Circles still mark all verified centroids. --edges pairs.csv draws lines only between matched endpoints of supplied catalog ID pairs, two integers per line without a header. No constellation geometry is inferred. N and E arrows give sky directions at center.
* --threshold 5 controls detection in robust noise standard deviations. Try 4 for faint skies or increase it for excessive clutter. Automatic solving starts with 8 to 100 degrees horizontal and falls back to a narrow search of approximately 0.5 to 11 degrees. It needs at least 12 well-distributed stars. This range is a search bound, not a coverage guarantee.
* --try-mirror checks both horizontal parities. --fit-lens attempts mild radial and principal-point refinement after acquisition with at least 30 associations. These switches cost time. Severe distortion, large crops, unusually dense star fields, streaks and fisheye lenses can defeat acquisition.
* The text and optional JSON give degrees, pixels, pixel RMS, matched IDs, camera-to-sky rotation, Hamilton quaternion in w,x,y,z order and verification statistics. Null means unavailable or singular. Seconds exclude annotation and final file output. Exit codes are 0 verified or test passed, 1 unsolved or test failed, 2 invalid argument, 3 I/O or processing failure. Unsolved PNGs have no proposed star labels.

## Local sky and inferred site

    .\StarSolve.exe examples\sky60.tiff --utc 2026-12-18T03:30:00Z --lat 32.87 --lon -97.25 --json local.json
    .\StarSolve.exe photo.jpg --utc 2026-12-18T03:30:00Z --up-camera 0,-1,0

These are illustrative inputs. Supply the real exposure instant and east-positive site longitude. Use Z or an explicit offset such as -06:00. A calibrated vertical in physical camera axes allows an approximate site estimate with time. The example up vector is valid only for an exactly level, upright camera. If both site and vertical are given the site drives horizontal coordinates, and JSON also contains the vertical estimate. No time or location is inferred from EXIF. J2000 directions are approximately precessed to mean of date before using GMST. UTC approximates UT1. Proper motion, aberration, nutation, refraction and precise Earth orientation are omitted. No mount control is included.

## Simulation and checks

    .\StarSolve.exe --synthetic --seed 12345 --fov 60 --noise 0.5 --dropout 0.2 --false-stars 10
    .\StarSolve.exe --synthetic --noise 0 --distortion 0.012 --dx 8 --dy -6 --fit-lens --raw lens.png
    .\StarSolve.exe --test 10000 --seed 12345
    .\StarSolve.exe --test-images 100 --seed 12345

Synthetic mode saves a 16-bit original (synthetic.png unless --raw is supplied), reopens it, detects stars and annotates a copy. It uses an artificial 10,000-star catalog. Its images are not real sky fields. FOV is horizontal in degrees, 15 to 100. Noise is per-axis centroid sigma in pixels. --read-noise is sensor noise sigma in counts, --hot-pixels sets isolated saturated pixels. The two tests exercise direct centroids and rendered PNGs respectively. See tests/benchmark.txt and AGENTS.md for measured outcomes.

## Import or rebuild a catalog

    .\StarSolve.exe --import hygdata_v41.csv --catalog custom.bin --max-mag 7.5

Use [HYG v4.1](https://github.com/astronexus/HYG-Database/tree/main/hyg/CURRENT) or a UTF-8 CSV without BOM with the exact header below. Include at least 12 stars and enough sky coverage for actual solving.

    id,ra_deg,dec_deg,mag,name
    32349,101.287155,-16.716116,-1.46,Sirius

IDs are positive unique 32-bit integers. Use epoch and equinox J2000, decimal degrees, apparent visual magnitude and optional names on a single line. The application assumes HIP IDs for unnamed labels. HYG uses RA hours, converted during import. The bundled index filters for HIP entries through magnitude 7.5 and retains the first record for each HIP ID. Use trusted indexes only. See NOTICE.md for provenance, licenses and source hashes.

## Build from source

Tested with Visual Studio 2022 x64, CMake 3.29, Eigen 3.4.0 and OpenCV 4.10.0. The solver uses C++14, and the executable uses C++17 for filesystem support. Extract the [OpenCV Windows package](https://github.com/opencv/opencv/releases/tag/4.10.0) and point OPENCV_ROOT to its build directory.

    cmake -S . -B build -G "Visual Studio 17 2022" -A x64 -DOPENCV_ROOT=C:/opencv/build
    cmake --build build --config Release
    ctest --test-dir build -C Release --output-on-failure

Without OPENCV_ROOT CMake uses an installed OpenCV 4 package. CMake looks for Eigen, then downloads a hash-pinned archive. For offline configuration add -DEIGEN_DIR=C:/path/to/eigen-3.4.0 containing Eigen/Core. Python 3.9+ is optional for integration tests. Run tests/integration.py with an optional executable path. Use Release for benchmarks. See AGENTS.md for architecture and limitations.


## Optional deep index rebuild

The included deep.bin is ready to use. For a rebuild, download the two AT-HYG 3.2 parts linked in NOTICE.md to a scratch directory as sky1.gz and sky2.gz. Copy prepare_catalog.py, build_patterns.py and pack_deep.py there. With Python 3.12, NumPy, pandas and SciPy installed, run these scripts in that order and put deep.bin beside the executable. Allow several GB of working memory. The normal CMake build uses the packaged indexes. Run tests/auto.py with NumPy and opencv-python to test the executable against simulated catalog fields and two negative controls.


## Developer documentation

Open the generated Doxygen guide at `docs/html/index.html` in a browser from a local checkout. Start with the plate-solving diagram, then follow the call and caller graphs from `main.cpp` into the wide and narrow searches. GitHub displays the HTML source in its file viewer.

To rebuild the guide, install Doxygen and Graphviz, put `dot` on your PATH and run `doxygen Doxyfile` from the repository root. The checked-in HTML and interactive SVG graphs were built with Doxygen 1.18.0 and Graphviz 16.1.2.

## Download

http://ai.awright2009.com has the processed bin files and windows executables
