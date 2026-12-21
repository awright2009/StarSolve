##
# @file integration.py
# @brief Offline command-line integration tests for an extracted StarSolve build.
# Run the executable in a temporary directory and verify its exit codes, files and
# reported matches.

"""Run against an extracted build with Python 3.9+. No network needed."""
import hashlib
import json
import math
import pathlib
import subprocess
import sys
import tempfile

root = pathlib.Path(__file__).resolve().parents[1]
exe = pathlib.Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root / "StarSolve.exe"
index = root / "hipparcos.bin"

##
# @brief Invoke StarSolve and assert the expected exit status.
# @param[in] args (`object`) Arguments converted to command-line strings.
# @param[in] code (`int`) Expected process exit status.
# @return (`bytes`) Captured standard output.
def run(*args, code=0):
    p = subprocess.run([str(exe), *map(str, args)], cwd=tmp, capture_output=True, timeout=90)
    assert p.returncode == code, (args, p.returncode, p.stderr, p.stdout[:400])
    return p.stdout

##
# @brief Run a solve and check the PNG signature, solution status and unique IDs.
# @param[in] args (`object`) Solver arguments excluding output paths.
# @param[in] code (`int`) Expected process exit status.
# @return (`dict`) Decoded JSON report.
def result(*args, code=0):
    path=tmp/"result.json"
    path.unlink(missing_ok=True)
    run(*args, "--json", path, "--output", "result.png", code=code)
    assert (tmp/"result.png").read_bytes().startswith(b"\x89PNG")
    data=json.loads(path.read_text(encoding="utf8"))
    assert (data["status"]=="SUCCESS") == (code==0)
    assert len({m["id"] for m in data["matches"]}) == len(data["matches"])
    return data

##
# @brief Compute a file checksum for regression comparisons.
# @param[in] path (`pathlib.Path`) File to read.
# @return (`str`) Hexadecimal SHA-256 digest.
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

with tempfile.TemporaryDirectory() as directory:
    tmp = pathlib.Path(directory)
    synthetic=result("--synthetic","--seed",12345,"--noise",0.5,"--false-stars",10)
    assert len(synthetic["matches"])>340 and abs(synthetic["fov_deg"][0]-60)<.05
    assert synthetic["longitude_deg"] is None and synthetic["azimuth_deg"] is None
    lens=result("--synthetic","--noise",0,"--distortion",.012,"--dx",8,"--dy",-6,"--fit-lens")
    assert abs(lens["k1"]-.012)<.001 and math.dist(lens["center_px"],[967.5,533.5])<.4
    blank=result("--synthetic","--dropout",1,"--false-stars",0,code=1)
    assert not blank["matches"] and "R" not in blank
    run("--synthetic","--utc","2026-12-18T00:00:00",code=2)
    run("--synthetic","--utc","2026-02-29T00:00:00Z",code=2)
    # Independent tetra3 results, not hints to StarSolve.
    for alt,ra,dec,roll,fov in [(40,230.667726292,11.035490769,332.279735023,11.423497087),
                                (60,240.464060268,28.940495932,329.049109197,11.421535772)]:
        photo=root/"examples"/f"sky{alt}.tiff"
        original=digest(photo)
        args=[photo,"--catalog",index]
        sol=result(*args,"--magnitudes","--labels",15)
        separation=3600*math.hypot((sol["ra_deg"]-ra)*math.cos(math.radians(dec)),sol["dec_deg"]-dec)
        print(alt, "center separation arcsec",separation,"FOV difference deg",sol["fov_deg"][0]-fov)
        assert separation<10 and abs(sol["fov_deg"][0]-fov)<.01
        assert abs(sol["roll_deg"]+roll-360)<.02 and sol["rms_px"]<.5
        run(*args,"--output",photo,code=2)
        run(*args,"--json",photo,code=2)
        assert digest(photo)==original
    m=sol["matches"]
    (tmp/"edges.csv").write_text(f"{m[0]['id']},{m[1]['id']}\n")
    a=result(*args,"--utc","2000-01-01T12:00:00Z","--up-camera","0,-1,0","--edges","edges.csv")
    b=result(*args,"--utc","2000-01-01T06:00:00-06:00","--lat",a["latitude_deg"],"--lon",a["longitude_deg"])
    assert abs(a["elevation_deg"])<1e-6 and abs(a["azimuth_deg"]-b["azimuth_deg"])<1e-6
    # Single uncompressed grayscale strip in the fixed 16-bit example.
    raw=photo.read_bytes()
    assert digest(photo)=="f288f6e1fb3a1299626956e3d44740c0260348c65dd9296ac8e07bb27524a5e9"
    with (tmp/"mirror.tiff").open("wb") as out:
        out.write(raw[:320])
        for i in range(320,len(raw),2048):
            row=raw[i:i+2048]
            out.write(b"".join(row[x:x+2] for x in range(2046,-1,-2)))
    mirrored=result("mirror.tiff","--catalog",index,"--try-mirror")
    assert mirrored["parity"]==-1 and abs(mirrored["dec_deg"]-sol["dec_deg"])<1e-6
    (tmp/"broken.bin").write_bytes(index.read_bytes()[:350])
    run(photo,"--catalog","broken.bin",code=3)
    # Round-trip a custom J2000 CSV reconstructed from the identified rays.
    with (tmp/"small.csv").open("w") as out:
        print("id,ra_deg,dec_deg,mag,name",file=out)
        for item in m:
            ray=[item["x"]-511.5,item["y"]-383.5,sol["focal_px"]]
            x,y,z=[sum(i*j for i,j in zip(row,ray)) for row in sol["R"]]
            print(item["id"],math.degrees(math.atan2(y,x))%360,
                  math.degrees(math.atan2(z,math.hypot(x,y))),item["mag"],'"Test, star"',sep=",",file=out)
    run("--import","small.csv","--catalog","small.bin")
    check=result(photo,"--catalog","small.bin")
    assert len(check["matches"])==len(m)
    print("Image, navigation, parity, lens, catalog and failure-path checks passed.")
