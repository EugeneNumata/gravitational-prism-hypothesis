"""Post-hoc inverse design. No feedback to the initial five-mass comparison."""
import argparse
import hashlib
import time
import json
from pathlib import Path
import numpy as np
from gph.common.experiment import records
from gph.earth_gw_core.lensing import radial, hop, disk
from gph.earth_gw_core.wavefront import aperture, point, stack_fields, correction
from experiments.phase_v import RE, SOLAR, APERTURE, HOLD, measure
from scipy.special import jv


def broad_search(q, radii):
    # A shared unsplit radial mesh ranks candidate radii. Always rescore
    # the selected candidates on meshes split at every density edge.
    w, end = 10*q, 1.1
    r,area = radial(w,1,7.,spacing=.45)
    phase = np.column_stack([np.exp(-.2j*w*disk(r,a,.72*a)) for a in radii])
    chirp = np.exp(.5j*w*r**2/end)
    kernel = hop(w,.45,r,area)
    wave = phase*chirp[:,None]/end
    for _ in range(4):
        wave = phase*(kernel@wave)
    y,weight = aperture(APERTURE,n=12)
    last = jv(0,2*w/end*np.outer(np.r_[y/np.sqrt(q),y],r))
    I = abs(4*w/end*(last@((area*chirp)[:,None]*wave)))**2
    return np.array([weight@block for block in np.split(I,2)])


def pick(q):
    radii = np.arange(1,151)/100
    gains = broad_search(q,radii)
    best = np.argmax(gains,axis=1)
    sizes = sorted(set(radii[best]))
    y,weight = aperture(APERTURE,n=16)
    both = np.r_[y/np.sqrt(q),y]
    values = []
    for level,extent in [(1,7.),(2,9.)]:
        fields = stack_fields(10*q,both,sizes,level=level,extent=extent)
        values.append([weight@v for v in np.split(fields,2)])
    ans = []
    for i,kind in enumerate(('fixed','scaled')):
        a = radii[best[i]]
        idx = sizes.index(a)
        val = values[1][i][idx]
        err = abs(values[0][i][idx]/val-1)
        assert err<1e-5 and abs(values[1][i][-1]-1)<1e-8
        ans.append(dict(receiver=kind,q=q,solar_mass=q*SOLAR,a=a,outer_m=a*RE*np.sqrt(q),
                        gain=val,total_over_full_vacuum=val*(q if i else 1.),
                        ranking_mesh_change=abs(gains[i,best[i]]/val-1),refinement_change=err))
    return ans


def inverse(out):
    start=time.perf_counter()
    y,weight=aperture(APERTURE,n=16)
    base=point(10.,y)
    targets={'double':2.,'full_point':weight@abs(base)**2,
             'full_disk':weight@abs(base+correction(10.,y,1.,0.,1))**2}
    cache={}
    def get(j):
        if j not in cache:
            cache[j]=pick(j/1000)
        return cache[j]
    for j in range(10,1001,10):
        get(j)
        if j%200==0:
            print('refined grid',j,flush=True)
    hits, extra = [], []
    for name,target in targets.items():
        for i in (0,1):
            for metric in ('gain','total_over_full_vacuum'):
                first=next(j for j in range(10,1001,10) if get(j)[i][metric]>=target)
                assert first>10
                hit=next(j for j in range(first-9,first+1) if get(j)[i][metric]>=target)
                row=get(hit)[i]
                hits.append(dict(target=name,goal=target,metric=metric,**row,
                                 previous_mass=get(hit-1)[i]['solar_mass'],previous_value=get(hit-1)[i][metric]))
                if metric=='total_over_full_vacuum' and name=='full_point':
                    for hz in HOLD:
                        for angle in (0.,.05):
                            design={'disk':[],'ring':[],'array':[row['a']]}
                            data=measure(row['q'],hz,angle,design)
                            ref=measure(1.,hz,angle,design)
                            value=next(r for r in data if r['shape']=='array' and r['receiver']==row['receiver'])
                            goal=next(r for r in ref if r['shape']=='point')
                            extra.append(dict(**value,full_point=goal['gain'],
                                              total_ratio=value['total_over_full_vacuum']/goal['gain']))
    records(out/'fine_grid.csv',[r for j in sorted(cache) for r in cache[j]])
    records(out/'inverse.csv',hits)
    records(out/'target_holdout.csv',extra)
    (out/'refine.json').write_text(json.dumps(dict(seconds=time.perf_counter()-start,
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),targets=targets,
        radius_step=.01,initial_mass_step=.01,bracket_mass_step=.001),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    inverse(parser.parse_args().run)

