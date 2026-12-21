# Three amateur sky photographs

Start with Orion for a wide field above a bright horizon. Cassiopeia shows the five stars of the W. Sagittarius shows the Milky Way and has the lowest pixel residual. Each JPEG is an unaltered Wikimedia Commons 1280-pixel rendition. The PNG is StarSolve's annotated copy and the JSON holds its full solution. The earlier sky40 and sky60 examples are credited in ../NOTICE.md.

| Field | Matched / detected | RMS (px) | Input | Annotated | Data |
|---|---:|---:|---|---|---|
| Orion | 254 / 297 | 1.035 | [JPG](orion.jpg) | [PNG](orion_solved.png) | [JSON](orion.json) |
| Cassiopeia | 88 / 91 | 0.737 | [JPG](cassiopeia.jpg) | [PNG](cassiopeia_solved.png) | [JSON](cassiopeia.json) |
| Sagittarius | 141 / 156 | 0.255 | [JPG](sagittarius.jpg) | [PNG](sagittarius_solved.png) | [JSON](sagittarius.json) |

Run these commands from the StarSolve folder to reproduce the annotations.

    .\StarSolve.exe examples/orion.jpg --threshold 24 --named-only --fit-lens --edges examples/asterisms.csv --json examples/orion.json
    .\StarSolve.exe examples/cassiopeia.jpg --threshold 14 --named-only --fit-lens --edges examples/asterisms.csv --json examples/cassiopeia.json
    .\StarSolve.exe examples/sagittarius.jpg --threshold 40 --named-only --fit-lens --edges examples/asterisms.csv --json examples/sagittarius.json

The images also solved at threshold 5 with --fit-lens. Higher detection thresholds reduce clutter. Verification criteria were unchanged. The optional HIP pairs are used after solving, only when both stars are identified. Orion and Cassiopeia show connecting lines. In Sagittarius some of the brightest stars are saturated or missed, so the Teapot outline is absent.

RMS measures reprojection agreement. No independent camera attitude is known here. A fitted optical axis may differ from the raster center, especially in Cassiopeia where the vertical offset is roughly 89 pixels.

## Credits

* [Orion constellation](https://commons.wikimedia.org/wiki/File:Orion_constellation.jpg), Taavi Niittee, March 2019. [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
* [Cassiopeia constellation](https://commons.wikimedia.org/wiki/File:Cassiopeia_constellation.jpg), 4shadoww, October 2020. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
* [Sagittarius constellation detail long exposure](https://commons.wikimedia.org/wiki/File:Sagittarius_constellation_detail_long_exposure.jpg), Scott Roy Atwood, September 2009. [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).
* [Stellarium Western sky figures](https://github.com/Stellarium/stellarium/blob/v0.21.3/skycultures/western/constellationship.fab) served as the reference for selected star pairings. The CSV contains HIP endpoints only.
* The annotated PNGs add marks, names and measurements and are shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). Catalog information is from HYG by David Nash / Astronexus and contributors, CC BY-SA 4.0. See ../NOTICE.md.
