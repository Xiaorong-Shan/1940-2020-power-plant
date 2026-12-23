"""Legacy only. Unused in the current manuscript. Rebuild the S2–S4 display paths from the original SI PNGs.

Provide the embedded PNGs from the earlier SI, named S2.png, S3.png and
S4.png. Requires ImageMagick. No marker is interpreted as a numeric observation.
"""
import gzip,json,sys,subprocess
from pathlib import Path
import contourpy
import numpy as np

BASE=Path(__file__).resolve().parents[1]

def outlines(field):
    z=np.pad(np.clip(field,0,1),1)
    paths=contourpy.contour_generator(z=z).lines(.5)
    return [(p-1).round(3).tolist() for p in paths if len(p)>3]

def extract(n,pixels):
    height,width=pixels.shape[:2]
    assert (width,height)=={2:(1429,1109),3:(1430,1585),4:(1430,1121)}[n]
    panels=[]
    if n==2: xs,ys,w,h=[147,598,1050],[164,643],355,355
    if n==3: xs,ys,w,h=[130,585,1040],[143,498,852,1207],368,286
    if n==4: xs,ys,w,h=[153,833],[136,629],575,407
    for y in ys:
        for x in xs:
            r,g,b=pixels[y:y+h,x:x+w].astype(float).transpose(2,0,1)
            if n==2:
                layers=[(b-r)/141,(r-b)/162]
            if n==3:
                layers=[(b-r)/90,(r-b)/215]
            if n==4:
                coal=(r-b)/163*((r-g)>.5*(r-b))
                oil=(r-b)/176*((r-g)<=.5*(r-b))
                gas=(b-r)/90*(b>g)
                bio=(g-r)/100*(b<=g)
                other=np.clip((225-r)/118,0,1)*(np.abs(r-b)<30)*(np.abs(r-g)<30)
                other[:4]=0
                other[:,:3]=other[:,-3:]=0
                other[405:]=0
                layers=[coal,gas,oil,bio,other]
            panels.append([outlines(q) for q in layers])
    with gzip.open(BASE/'data'/f'S{n}_paths.json.gz','wt') as f:
        json.dump(panels,f,separators=(',',':'))

if __name__=='__main__':
    for n,w in [(2,1429),(3,1430),(4,1430)]:
        raw=subprocess.check_output(['convert',str(Path(sys.argv[1])/f'S{n}.png'),'-depth','8','rgb:-'])
        extract(n,np.frombuffer(raw,dtype=np.uint8).reshape(-1,w,3))
