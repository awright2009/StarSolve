# StarSolve development guide

## Scope and boundaries

Version 0.3 covers the photo pipeline, catalog, navigation and synthetic solver for revision 0.1. Use README.md for build and run commands. The public boundary is sky.h. Keep image libraries, date parsing, I/O and ground truth out of Solver::solve. The core builds with C++14 and Eigen. The app uses C++17 and OpenCV 4. Windows x64 Release was tested with VS 2022. VS 2015 compatibility remains untested.

* A catalog adapter returns Catalog with unique uint32 IDs, finite magnitude and unit directions. Solver owns and sorts a copy. Pattern::ids are internal **indices**, despite the name. Match indices refer to solver.catalog() and the input observations. Only CatalogStar::id is stable across catalog order changes.
* A detector returns Observations and image dimensions. Brightness ranks seed candidates only. Detector order is immaterial. The principal point uses pixel centers ((w-1)/2,(h-1)/2) with origin at top left. No EXIF priors are needed.
* synthetic.cpp uses MT19937, Box-Muller Gaussian samples, uniform sphere directions and normalized Gaussian quaternions. The independent forward projection can perturb the principal point, radial distortion, flux and centroids, drop stars and add clutter. Frame::truth and truthIds stay outside the solver. The demo derives separate camera and catalog seeds. Only the explicit known-focal test passes a true intrinsic.
* main.cpp handles text output. astronomy.h accepts mean-of-date orientations and UT1 Julian dates for local calculations. Only call local functions with external inputs. Tests exercise a known level east-facing attitude, calibrated up, sidereal time, site inversion and singularities. main.cpp sets local validity flags during reporting when the user supplies the external data.

## Geometry invariants

Internal angular units are radians. Celestial axes are RA 0 at X, RA 90 degrees at Y and north at Z. Right-handed camera axes are right, down, forward. A normalized active Hamilton quaternion displayed w,x,y,z rotates camera to sky. Eigen coeffs() has a different storage order. R transpose takes sky to camera. Reject Z <= 0 before projection. Use square pixels and one positive focal length in pixels. Positive celestial roll rotates image up (-R column 1) from projected north toward east. Horizontal roll is measured from projected vertical toward vertical cross forward. RA and celestial roll are undefined at a celestial pole. Azimuth and horizontal roll are undefined at zenith and nadir. Respect validity fields.

## Search and verification

1. Generate overlapping Fibonacci cap centers at five angular scales plus a sixth 5-degree cap radius for imported skies. Index quads of the ten brightest local stars, deduplicated across caps. Use six sorted actual spherical distances computed with atan2(cross norm,dot). The in-memory median split tree uses float keys. Pose calculations are double precision.
2. Progressively enumerate quads of the 11 brightest synthetic detections or 14 brightest photo detections. Search logarithmic focal samples spanning 15 to 100 degrees horizontal on synthetic data, 8 to 100 on photos. A single sample suffices for known focal length. The query half-width includes relative log-step allowance plus 8/f radians of centroid slack. Refine log focal length with scalar numerical Gauss-Newton. Try all vertex permutations with unsorted edge and ray error checks. Fit a proper rotation by determinant-corrected SVD.
3. Reproject the catalog, greedily take shortest one-to-one pixel associations, and require at least 12 matches, including eight outside both seed sets, before refinement and after it. Check spatial scatter and quadrant coverage. The density score uses expected random coincidences from visible star count, detection count and gate area. Require the Poisson upper-tail log estimate below -20. It is a screening heuristic, not a calibrated posterior or a multiple-search false-alarm guarantee.
4. Refine right-multiplied rotation increments and log focal length using Huber-weighted pixel errors and analytic Jacobians. For p=R transpose s the derivative under a right increment is the cross-product matrix of p. Freeze the fourth parameter in calibrated mode. Reassociate with a median-based gate capped at six pixels by default. Stop on convergence or after 12 rounds. Reject final RMS above 3.5 px. Competing distinct attitudes with similar support found for the first successful observed quad cause rejection. This is not exhaustive across different seed quads.
5. Use tests/synthetic_tests.cpp for benchmark and regression work. Quaternion angularDistance uses the sign-invariant relative rotation angle, numerically stable near zero. Precision is correct ID assignments divided by all assignments. Recall divides correct assignments by retained genuine observations including unsolved trials. Pose, absolute relative focal error and radial pixel RMS are averaged over solved trials. Noisy tolerance checks use 360 arcseconds, 1 percent focal error and 95 percent precision per solution. Misses are reported separately. The suite fails below 90 percent noisy recovery, on tolerance failures, clean misses, false accepts or failure to flag the duplicate patch.

## Measured Release results

Run StarSolve.exe --test 10000 --seed 12345. See tests/benchmark.txt for output and unsolved seeds. The complete suite took 56.98 seconds here, including index creation. CTest passed separately. One 10,000-star synthetic catalog, 175,728 patterns.

* Known focal clean 5/5 and blind clean 11/11, perfect ID precision and recall. Maximum blind clean attitude error below 1e-9 arcseconds, effectively floating-point roundoff. Includes 20 through 90 degrees, RA wrap and near both poles.
* Blind noisy 9,945/10,000 solved, 55 misses, zero solved outside tolerance. Horizontal FOV 20 to 90 degrees, Gaussian noise 0.5 to 2 pixels per axis, 20 percent random dropout, log flux sigma 0.18 and ten spurious detections. Mean/max attitude error 26.4304/307.4922 arcseconds. Mean/max absolute relative focal error 0.011032/0.147017 percent. ID precision 99.6032 percent, recall 99.0795 percent. Mean radial RMS 1.73783 pixels.
* 0/74 negative fields accepted. One empty, 40 random, 12 independent sky, ten reflected, ten real seeds with random clutter and one duplicate sky. The duplicate explicitly returned ambiguous. This finite sample cannot establish a true zero false-positive probability.
* Frame 22068 in this sweep is also a separate regression. Reassociating until convergence fixed an early-stop error of 709 arcseconds, reducing it to 51.38 arcseconds at full recall. Keep this test when modifying refinement.

## Image pipeline and index

* catalog.cpp reads HYG 4.1 or the narrow CSV schema documented in README. SSJ20001 is the binary version magic. Little-endian uint32 counts precede stars (uint32 ID, float64 magnitude, three float64 directions, uint32 UTF-8 byte count and name), then implicit tree order patterns (four uint32 sorted catalog indices and six float32 angles). Bump the magic and rebuild if the representation changes. Keep NOTICE.md with bundled data.
* imaging.cpp renders Gaussian PSFs with noisy background, clipping and hot pixels. Both simulation and photo commands decode the actual stored image. Detection subtracts a sigma-15 background, estimates noise by sampled MAD, and uses intensity-weighted moments of threshold-connected components with area and elongation filters. Up to 1000 candidates survive. Only verified associations reach annotation. The preview uses OpenCV Hershey text, with limited non-ASCII support.
* Camera::pixel and ray use x = cx + parity*f*u*(1+k1*r^2), y = cy + f*v*(1+k1*r^2) for u=X/Z and v=Y/Z. Reflections are separate from the rotation. The mirror search flips observations around the raster midpoint, then maps the center back to stored pixels. Do not reflect camera up or change the quaternion convention. FOV uses boundary rays through the principal point. --fit-lens is optional. A seven-parameter robust solve starts only after a verified pinhole proposal with at least 30 matches. It checks conditioning, limits center shift to 10 percent of the sensor dimensions and rejects folding or poorly supported models.
* navigation.h parses civil time with a zone and precesses from J2000 into approximate mean-of-date coordinates. astronomy.h handles equatorial, horizontal and site math. External vertical must be calibrated. No geographic inference is made from stars alone.
* tests/rendered.cpp scores 16-bit PNGs against separate truth after the solve. The nearest simulated centroid within two pixels assigns each detection a truth ID, without reuse. Unresolved pairs can reduce recall. tests/integration.py covers both real photos, a mirrored raster, malformed data, path conflicts, timezone offsets, calibrated up, catalog round-trip, a blank scene and lens fitting.

## Additional measurements

The 100-image sweep used 30 to 90 degree fields, 0.5 to 2 px centroid scatter, 20 percent dropout, ten spurious detections, 40-count sensor noise and 50 hot pixels. All 100 solved. Mean attitude error was 23.8598 arcseconds, mean absolute focal error 0.008939 percent, mean RMS 1.7483 px, precision 99.2911 percent and recall 96.5963 percent. No false accepts on five additional clutter images. Time 27.73 seconds. These are separate populations from the 10,000 direct centroid tests.

The two bundled real images have no ground-truth attitude provided here. Reference solver agreement is not absolute accuracy. tetra3 uses the opposite roll sign. Compare against 360 degrees minus its roll modulo 360. Both programs solved without priors. StarSolve used 25,713 real stars and 459,020 patterns. Results are in examples/.

| Image | Matches | Non-seed | RMS px | Center difference vs tetra3 | Horizontal FOV difference |
|---|---:|---:|---:|---:|---:|
| sky40 | 26 | 22 | 0.1322 | 2.177 arcsec | 0.00399 deg |
| sky60 | 27 | 23 | 0.1450 | 1.532 arcsec | 0.00275 deg |

## Further work

1. Measure performance over independent cameras and skies. Add explicit models for severe distortion, fisheye, trails, dense fields, vignetting and larger crops. Improve deblending and photometry. Preserve negative tests when tuning thresholds.
2. Evaluate ambiguity across disjoint seeds and replace the heuristic chance estimate with empirical calibration. Current verification scans all catalog stars. Narrow-field deep catalogs need spatial indexing. Extend index metadata before using Gaia, proper motion or non-J2000 data.
3. Add high-precision time and Earth orientation corrections before any precision navigation application. Site inference remains approximate. Horizon recognition, automated mount control, autoguiding and derotation are outside this release.


## Unified runtime 0.3

main.cpp first runs the wide search. On a miss with default catalogs it calls detectPeaks and solveDeep. The separate experimental Seestar scripts and field-specific databases are no longer needed at runtime. deep.cpp uses SSDEEP01 with 2,552,164 stars and 10,254,311 quads. It queries four binned normalized chord ratios and filters all five, resolves vertices by incident length sums and corrects focal scale with spherical rays. A seed rotation proposes a declination-limited cone, capped at 2600 bright stars. verifyDeep shares the pose, association and support routines in solver.cpp, with tighter final thresholds of 15 matches and 1.1 px RMS. Only the first supported seed and its competitors are explored. Near-ties in length sums, strong distortion and fields containing too few catalog stars can fail. Wide and narrow ID namespaces differ. Narrow name fields include fallback identifiers even under --named-only.

The same Release executable solved 13 distinct original telescope fields without pointing hints and the five packaged sky images on default settings. Tests/auto.py also checked synthetic horizontal fields at 1.35, 2.5, 4, 6 and 8 degrees and rejected two unrelated fields. The 13 frames were used in development, not a held-out benchmark. tests/narrow-results.txt records original frame number, mode, matches, RMS pixels, center separation from earlier local-catalog solution in arcseconds and runtime seconds. No user photos are required for the shipped tests.
