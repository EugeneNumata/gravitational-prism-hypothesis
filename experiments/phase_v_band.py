"""Secondary maximin search, fixed physical receiver. Keep new frequencies held out."""
import argparse
import hashlib
import json
import time
from pathlib import Path
import numpy as np
from gph.common.experiment import records
from gph.earth_gw_core.lensing import layers,sections
from gph.earth_gw_core.wavefront import aperture,point,stack_fields
from experiments.phase_v import RE,D,SOLAR,APERTURE

DESIGN=(80,100,120,160,200)
TEST=(90,110,140,180)
RADII=np.arange(30,71)/100


def baseline(hz,angle,n):
    y,wt=aperture(APERTURE,angle,n)
    return wt@abs(point(hz/10,y))**2


def band(out):
    start=time.perf_counter()
    layouts={str(i):sections('annular',a) for i,a in enumerate(RADII)}
    ranking=[]
    exact=[]
    selected=None
    for j in range(40,81):
        q=j/100
        y,wt=aperture(APERTURE/np.sqrt(q),n=12)
        vals=[]
        for hz in DESIGN:
            data=layers(q*hz/10,y,layouts)
            vals.append([wt@abs(data[k])**2/baseline(hz,0.,12) for k in layouts])
        score=np.min(vals,axis=0)
        best=np.argmax(score)
        ranking.append(dict(q=q,mass_solar=q*SOLAR,a=RADII[best],worst_ratio=score[best]))
        if score[best]>=1.01 and selected is None:
            a=RADII[best]
            ratios=[]
            for hz in DESIGN:
                fine=stack_fields(q*hz/10,y,[a],level=2,extent=9.)
                precise=wt@fine[:,0]/baseline(hz,0.,12)
                ratios.append(precise)
                exact.append(dict(q=q,a=a,hz=hz,ratio=precise,ranking_change=abs(vals[DESIGN.index(hz)][best]/precise-1)))
            if min(ratios)>=1.01:
                selected=q,a
                print('design fixed',q,a,flush=True)
    records(out/'maximin.csv',ranking)
    records(out/'maximin_design.csv',exact)
    if selected is None:
        raise ValueError('No feasible candidate')
    q,a=selected
    validation=[]
    for hz in TEST:
        for angle in (0.,.05):
            values=[]
            for level,n,m,e in [(0,10,8,7.),(1,16,12,9.)]:
                y,wt=aperture(APERTURE/np.sqrt(q),n=n)
                intensity=stack_fields(q*hz/10,y,[a],angle/np.sqrt(q),level,e,m)
                assert abs(wt@intensity[:,1]-1)<1e-8
                values.append(wt@intensity[:,0]/baseline(hz,angle,n))
            err=abs(values[0]/values[1]-1)
            assert err<1e-5
            validation.append(dict(q=q,mass_solar=q*SOLAR,a=a,hz=hz,angle_rad=angle*RE/(2*D),
                                   full_point=baseline(hz,angle,16),ratio=values[1],refinement_change=err))
    records(out/'maximin_test.csv',validation)
    (out/'maximin.json').write_text(json.dumps(dict(seconds=time.perf_counter()-start,
            script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            training=DESIGN,test=TEST,min_ratio=1.01),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    band(parser.parse_args().run)

