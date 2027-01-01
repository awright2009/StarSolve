"""Run with Python, OpenCV and the path to StarSolve.exe."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import cv2

exe = Path(sys.argv[1]).resolve()
base = cv2.imread(str(Path(__file__).resolve().parents[1] / 'examples/orion.jpg'))
with tempfile.TemporaryDirectory() as tmp:
    for name, sign in [('past', 1), ('now', 0), ('still', 0), ('reverse', -1)]:
        img = base.copy()
        cv2.circle(img, (200 + sign * 40, 120), 4, (0, 0, 255), -1)
        cv2.circle(img, (500 - sign * 40, 320), 4, (0, 255, 0), -1)
        assert cv2.imwrite(str(Path(tmp) / (name + '.png')), img)

    def solve(*args):
        subprocess.run([str(exe), 'now.png', '--threshold', '24', '--fit-lens',
                        '--output', 'out.png', '--json', 'out.json', *args],
                       cwd=tmp, check=True, stdout=subprocess.DEVNULL)
        return json.loads((Path(tmp) / 'out.json').read_text())

    default = solve()
    assert default['objects'] == [] and default['planet_time_source'] == 'unavailable'
    data = solve('--no-planets', '--planes', 'past.png', '--unknowns')
    assert data['planet_time_source'] == 'disabled'
    assert any(o['kind'] == 'unknown' for o in data['objects'])
    planes = [o for o in data['objects'] if o['kind'] == 'suspected_plane']
    assert {(o['source_x'], o['source_y']) for o in planes} == {(200, 120), (500, 320)}
    for prior in ['still.png', 'reverse.png']:
        assert solve('--planes', prior)['objects'] == []
    for color in [(0, 0, 190), (0, 190, 0)]:
        img = base.copy()
        cv2.line(img, (80, 140), (650, 140), color, 3)
        cv2.imwrite(str(Path(tmp) / 'now.png'), img)
        assert not solve('--trails')['objects']
        for x in [180, 290, 400]:
            cv2.line(img, (x, 140), (x + 12, 140), (235, 235, 235), 5)
        for name in ['now.png', 'still.png']:
            cv2.imwrite(str(Path(tmp) / name), img)
        assert not solve()['objects']
        assert not solve('--planes', 'still.png')['objects']
        detected = solve('--trails')['objects']
        assert len(detected) == 1 and detected[0]['flash_count'] == 3, detected
    if len(sys.argv)>2:
        # Venus projected into the Orion fixture at 2025-07-10 00:00 UTC.
        img=base.copy()
        cv2.circle(img,(1182,85),4,(250,250,250),-1)
        assert cv2.imwrite(str(Path(tmp)/'venus.png'),img)
        assert cv2.imwrite(str(Path(tmp)/'trail.png'),cv2.imread(str(Path(tmp)/'still.png')))
        img=base.copy()
        cv2.circle(img,(200,120),4,(0,0,255),-1)
        cv2.circle(img,(500,320),4,(0,255,0),-1)
        assert cv2.imwrite(str(Path(tmp)/'now.png'),img)
        subprocess.run(['node',str(Path(__file__).with_name('browser_objects.cjs')),
                        sys.argv[2],str(exe.parent/'hipparcos.bin'),tmp],check=True)
    print('Object and trail controls passed')
