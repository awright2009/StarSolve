##
# @file auto.py
# @brief Test automatic selection of the wide and narrow search paths.
# Generate five fields from deep.bin and two negative controls, then check the
# command-line results.

"""Optional end-to-end test. Requires NumPy and opencv-python."""
import pathlib,sys,subprocess,json,tempfile
import numpy as np
import cv2
exe=pathlib.Path(sys.argv[1]).resolve() if len(sys.argv)>1 else pathlib.Path(__file__).resolve().parents[1]/'StarSolve.exe'
rng=np.random.default_rng(31337)
with (exe.parent/'deep.bin').open('rb') as f:
    assert f.read(8)==b'SSDEEP01'
    n,m=np.fromfile(f,'<u4',count=2)
    stars=np.fromfile(f,dtype=[('xyz','<f4',3),('mag','<f4'),('id','<u4'),('name','S20')],count=n)
with tempfile.TemporaryDirectory() as d:
    for i,fov in enumerate([1.35,2.5,4,6,8,0,0]):
        width,height=1400,1100
        R,_=np.linalg.qr(rng.normal(size=(3,3)))
        if fov:
            f=width/(2*np.tan(np.radians(fov/2)))
            p=stars['xyz']@R
            ix=np.where((p[:,2]>.96)&(np.abs(p[:,0]*f)<width*.49*p[:,2])&(np.abs(p[:,1]*f)<height*.49*p[:,2]))[0]
            ix=ix[stars['mag'][ix].argsort()[:750]]
            points=f*p[ix,:2]/p[ix,2:]+[width/2-.5,height/2-.5]
        else:
            points=rng.uniform([15,15],[width-15,height-15],(300,2))
        im=rng.normal(20,2,(height,width))
        yy,xx=np.mgrid[-6:7,-6:7]
        for k,(x,y) in enumerate(points):
            u,v=round(x),round(y)
            im[v-6:v+7,u-6:u+7]+=(200/(1+k*.018))*np.exp(-((xx+u-x)**2+(yy+v-y)**2)/3)
        cv2.imwrite(str(pathlib.Path(d)/'test.png'),np.clip(im,0,255).astype('uint8'))
        proc=subprocess.run([str(exe),'test.png','--json','out.json'],cwd=d,capture_output=True,timeout=90)
        assert proc.returncode in (0,1),proc.stderr
        s=json.loads((pathlib.Path(d)/'out.json').read_text())
        print(fov,s['status'],s['search'],len(s['matches']),s.get('fov_deg'),flush=True)
        if fov:
            assert s['status']=='SUCCESS' and abs(s['fov_deg'][0]/fov-1)<.01
            assert np.linalg.norm(R-np.array(s['R']))<.002
        else:assert s['status']=='UNSOLVED'
