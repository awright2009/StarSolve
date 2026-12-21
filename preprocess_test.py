##
# @file preprocess_test.py
# @brief Regression test for HERO13 preprocessing and original-frame annotation.
# Compare a directly solved photo with an independent remap and verify label
# placement in the original raster.

"""Compare a known good HERO13 solve with the original offline remap."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import cv2
import numpy as np


##
# @brief Run a test solve and load both artifacts from the temporary directory.
# @param[in] image (`pathlib.Path`) Source image path.
# @param[in] name (`str`) Output filename stem.
# @param[in] flags (`str`) Additional command-line options.
# @return (`tuple[dict, numpy.ndarray]`) Parsed JSON dictionary and annotated BGR image array.
def solve(image, name, *flags):
    output = folder / (name + ".json")
    png = output.with_suffix(".png")
    subprocess.run([str(exe), str(image), *flags, "--json", str(output),
                    "--output", str(png), "--labels", "20"], check=True,
                   stdout=subprocess.DEVNULL, cwd=folder)
    return json.loads(output.read_text()), cv2.imread(str(png))


exe, photo = (Path(a).resolve() for a in sys.argv[1:])
with tempfile.TemporaryDirectory() as temp:
    folder = Path(temp)
    src = cv2.imread(str(photo), cv2.IMREAD_UNCHANGED)
    assert src.shape == (4872, 5568, 3)
    yy, xx = (np.indices((1200, 1200), np.float32) - 599.5) * (2200 / 1200)
    scale = 1 + .242 * ((xx / 2276)**2 + (yy / 2276)**2)
    xx, yy = xx * scale + 1.8, yy * scale + 2.25
    r = np.hypot(xx, yy) / 2900
    s = np.arctan(r) / r
    maps = cv2.convertMaps(xx * s + 2783.5, yy * s + 2435.5, cv2.CV_16SC2)
    ref = folder / "reference.bmp"
    assert cv2.imwrite(str(ref), cv2.remap(src, *maps, cv2.INTER_LINEAR))
    baseline, _ = solve(ref, "baseline")
    result, png = solve(photo, "profile", "--center-only")
    assert png.shape == src.shape
    assert [result["source_width"], result["source_height"]] == [5568, 4872]
    assert [result["width"], result["height"]] == [1200, 1200]
    assert np.allclose(result["R"], baseline["R"], atol=1e-5)
    assert {m["id"] for m in result["matches"]} == {m["id"] for m in baseline["matches"]}
    changed = np.any(src != png, axis=2)
    assert not changed[350:1100].any() and not changed[-1100:].any()
    for m in result["matches"]:
        x, y = round(m["source_x"]), round(m["source_y"])
        i, j = round(m["x"]), round(m["y"])
        assert abs(x - (xx[j,i] * s[j,i] + 2783.5)) < 2
        assert abs(y - (yy[j,i] * s[j,i] + 2435.5)) < 2
        assert changed[y-20:y+21,x-20:x+21].any()
    full, overlay = solve(photo, "full", "--preprocess")
    assert full["full_frame"] and full["projection"] == "full frame"
    assert [full["width"], full["height"]] == [5568, 4872]
    assert len(full["matches"]) > len(result["matches"])
    assert full["independent"] >= 12 and full["rms_px"] <= 2
    assert len({m["id"] for m in full["matches"]}) == len(full["matches"])
    changed = np.any(src != overlay, axis=2)
    outer = 0
    for m in full["matches"]:
        assert abs(m["x"] - m["source_x"]) < .001 and abs(m["y"] - m["source_y"]) < .001
        x, y = round(m["x"]), round(m["y"])
        assert changed[max(0,y-25):y+26,max(0,x-25):x+26].any()
        outer += np.hypot(x-2785, y-2438) > 1600
    assert outer >= 12
    # A featureless border cannot support a full-frame fit.
    masked = np.zeros_like(src)
    masked[1280:3592,1628:3940] = src[1280:3592,1628:3940]
    assert cv2.imwrite(str(folder / "masked.bmp"), masked)
    fallback, _ = solve(folder / "masked.bmp", "fallback", "--preprocess")
    assert not fallback["full_frame"] and fallback["width"] == 1200
    print("Center, full-frame, original overlays and unsupported border fallback passed")
