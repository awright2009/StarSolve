# Data and software notices

## Star catalog

hipparcos.bin contains a transformed subset of [HYG Database v4.1](https://github.com/astronexus/HYG-Database), David Nash / Astronexus and contributors. The [source license](https://github.com/astronexus/HYG-Database/blob/main/LICENSE) and this adapted dataset are [Creative Commons Attribution-ShareAlike 4.0](https://creativecommons.org/licenses/by-sa/4.0/). Retain attribution and share adaptations of the database under the same license. This also applies to catalog-derived star data in the examples. No endorsement is implied.

[Source CSV](https://raw.githubusercontent.com/astronexus/HYG-Database/main/hyg/CURRENT/hygdata_v41.csv) SHA-256 D9F69FD86BBF90A4E4D52B4C5C53EACFA6DFC0BFDEF85BFD94F095E0BEBE4EBD. StarSolve retains HIP identifiers, coordinates, apparent magnitudes and HYG proper names. It filters, deduplicates, converts coordinates to unit vectors, sorts and adds a spherical pattern index. This is not the complete Hipparcos catalog or a separate IAU name list.

## Example images

[ESA tetra3 examples](https://github.com/esa/tetra3/tree/f9fa2eb9a32a5efc529e2d86f0b59f35b1e9028d/examples/data), Copyright 2019 the European Space Agency. See licenses/tetra3.txt for the repository license and earlier notices. The two TIFF files are unchanged apart from filenames. The PNGs are modified with display scaling, telemetry, star labels and markers by StarSolve. The JSON files contain StarSolve results.

* sky40.tiff is 2019-07-29T204726_Alt40_Azi-135_Try1.tiff
* sky60.tiff is 2019-07-29T204726_Alt60_Azi-135_Try1.tiff

The independent comparison used tetra3 at that commit with its default database and solve_from_image on the original TIFFs. A NumPy compatibility alias supplied Python's math module as numpy.math. No results or reference pointings enter the blind search.

## Libraries

OpenCV 4.10.0, including opencv_world4100.dll, is distributed with the Apache 2.0 license and component notices in licenses/. Eigen 3.4.0 is a header-only build dependency under MPL 2.0, see licenses/Eigen.txt and [Eigen sources](https://gitlab.com/libeigen/eigen/-/tree/3.4.0). The approximate J2000 precession model uses IAU 1976 coefficients checked against [ERFA prec76](https://github.com/liberfa/erfa/blob/master/src/prec76.c).

For the additional amateur photographs, see [examples/README.md](examples/README.md) for credits, source links, modifications and licenses.

## Narrow star data

deep.bin is derived from [AT-HYG v3.2](https://github.com/astronexus/ATHYG-Database) by David Nash / Astronexus and contributors. The adapted database is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). Source [part one](https://raw.githubusercontent.com/astronexus/ATHYG-Database/main/data/athyg_v32-1.csv.gz) and [part two](https://raw.githubusercontent.com/astronexus/ATHYG-Database/main/data/athyg_v32-2.csv.gz). The conversion removes the Sun, selects coordinates, magnitudes and identifiers, converts to unit vectors, sorts by declination and adds multiscale pattern descriptors. Retain attribution and share modifications to this database under the same license.

Astronomy Engine v2.1.19 by Don Cross supplies the offline ephemeris. See https://github.com/cosinekitty/astronomy/tree/v2.1.19/source/c and third_party/engine/LICENSE (MIT).
