"""Run as python -m experiments.phase_v. All output is written to a fresh run."""
import json
from pathlib import Path
import hashlib
import platform
import sys
import time
import numpy as np
import scipy
from scipy.optimize import brentq
from gph.common.constants import SOLAR_MASS_TIME_S, G,c
from gph.common.experiment import RESULTS, ROOT, records
from gph.earth_gw_core.lensing import aligned_point, disk, gauss
from gph.earth_gw_core.wavefront import (aperture, point, correction, stack_fields,
                                          bound, coherence, shell_geometry)
from experiments.phase_iv import M, D, RE, APERTURE, analytic_point

SOLAR = G*M/c**3/SOLAR_MASS_TIME_S
RADII = (.10,.25,.40,.55,.70,.85,1.,1.15,1.30,1.45,1.50)
FROZEN = {'disk':1.,'ring':.85,'array':.7}
FRACTIONS = (1.,.1,.01,.001,.0001)
HOLD = (80,120,160,200)


def evaluate(q, hz, angular, designs, level, extent):
    w = q*hz/10
    shift = angular/np.sqrt(q)
    n = 10+level*6
    widths = np.array([APERTURE/np.sqrt(q),APERTURE])
    y = np.concatenate([aperture(radius,n=n)[0] for radius in widths])
    sizes = designs['array']
    multi = stack_fields(w,y,sizes,shift,level,extent,8+level*4)
    result = {}
    for i,kind in enumerate(('fixed','scaled')):
        r = widths[i]
        yy, weight = aperture(r,shift,n)
        exact = point(w,yy)
        ref = weight@abs(exact)**2
        result[kind,'point',0.] = ref
        intensity = aperture(r,n=n)[1]@multi[i*n:(i+1)*n]
        for a,v in zip(sizes,intensity):
            result[kind,'array',a] = v
        result[kind,'vacuum',0.] = intensity[-1]
        for shape in ('disk','ring'):
            for a in designs[shape]:
                b = 0. if shape=='disk' else .72*a
                delta = correction(w,yy,a,b,level)
                if abs(delta).max()>bound(w,a,b)*(1+1e-9):
                    raise ArithmeticError('compact lens bound')
                result[kind,shape,a] = ref+weight@(2*(exact.conj()*delta).real+abs(delta)**2)
    return result


def measure(q,hz,angle,designs):
    coarse = evaluate(q,hz,angle,designs,0,7.)
    fine = evaluate(q,hz,angle,designs,1,7.)
    wide = evaluate(q,hz,angle,designs,1,9.)
    rows = []
    for (kind,shape,a),val in fine.items():
        k = kind,shape,a
        ref = fine[kind,'point',0.]
        radius = 2*APERTURE*RE*(np.sqrt(q) if kind=='scaled' else 1.)
        vac = abs(fine[kind,'vacuum',0.]-1)
        grid = abs(coarse[k]/val-1)
        tail = abs(wide[k]/val-1)
        rows.append(dict(q=q,solar_mass=SOLAR*q,hz=hz,w=q*hz/10,angle_rad=angle*RE/(2*D),
                         receiver=kind,radius_m=radius,shape=shape,a=a,outer_m=a*RE*np.sqrt(q),
                         gain=val,relative_to_point=val/ref,excess_over_point=val-ref,
                         received_W_per_W_m2=val*np.pi*radius**2,
                         total_over_full_vacuum=val*(q if kind=='scaled' else 1.),
                         grid_change=grid,tail_change=tail,vacuum_error=vac,
                         accepted=max(grid,tail,vac)<1e-5))
    if not all(r['accepted'] for r in rows):
        raise ArithmeticError(str(max(rows,key=lambda r:max(r['grid_change'],r['tail_change'],r['vacuum_error']))))
    return rows


def search(out):
    scan, choices, hold, bounds = [],[],[],[]
    designs = {s:RADII for s in FROZEN}
    for q in FRACTIONS:
        rows = measure(q,100,0.,designs)
        scan.extend(rows)
        print('mass',SOLAR*q,flush=True)
        chosen = {}
        for k in ('fixed','scaled'):
            ref = next(r['gain'] for r in rows if r['shape']=='point' and r['receiver']==k)
            # Minkowski inequality in the aperture-averaged L2 norm.
            limit = (np.sqrt(ref)+(10*q*1.5)**2/4)**2
            bounds.append(dict(q=q,receiver=k,point=ref,thin_gain_upper=limit,
                               thin_ratio_upper=limit/ref))
            for shape,a0 in FROZEN.items():
                matches = [r for r in rows if r['shape']==shape and r['receiver']==k]
                best = max(matches,key=lambda r:r['gain'])
                chosen[k,shape] = best['a']
                frozen = next(r for r in matches if r['a']==a0)
                choices.append(dict(**best,frozen_a=a0,frozen_gain=frozen['gain'],
                                    point_gain=ref,beats_point=best['gain']/ref>1.01,
                                    doubles_vacuum=best['gain']>=2))
        targets = {s:sorted({chosen[k,s] for k in ('fixed','scaled')}) for s in FROZEN}
        for hz in HOLD:
            for angle in (0.,.05):
                hold.extend(r for r in measure(q,hz,angle,targets)
                            if r['shape'] in ('point','vacuum') or r['a']==chosen[r['receiver'],r['shape']])
    for name,table in [('search',scan),('choices',choices),('holdout',hold),('bounds',bounds)]:
        records(out/(name+'.csv'),table)
    band = []
    for row in choices:
        for off in (False,True):
            def avg(s):
                values = [r['gain'] for r in hold if r['q']==row['q'] and r['receiver']==row['receiver']
                          and r['shape']==s and bool(r['angle_rad'])==off]
                assert len(values)==len(HOLD)
                return np.mean(values)
            value = avg(row['shape'])
            band.append(dict(q=row['q'],receiver=row['receiver'],shape=row['shape'],a=row['a'],
                             offset=off,gain=value,ratio=value/avg('point')))
    records(out/'band.csv',band)


def thresholds(out):
    designs = {s:RADII for s in FROZEN}
    rows = []
    # 100 Hz, w steps of 0.1. Include non-monotone and failing points.
    for i in range(1,101):
        q = i/100.
        raw = measure(q,100,0.,designs)
        for k in ('fixed','scaled'):
            for shape in ('point',*FROZEN):
                m = max((r for r in raw if r['receiver']==k and r['shape']==shape),key=lambda r:r['gain'])
                rows.append(m)
        if i%20==0:
            print('threshold grid',i,flush=True)
    records(out/'thresholds.csv',rows)


def run(out):
    out.mkdir(parents=True,exist_ok=False)
    start=time.perf_counter()
    paths = ['experiments/phase_v.py','experiments/phase_iv.py','gph/earth_gw_core/lensing.py',
             'gph/earth_gw_core/wavefront.py','docs/PHASE_V_PROTOCOL.md']
    meta = dict(source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
                python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,
                mass0_kg=M,mass0_solar=SOLAR,einstein0_m=RE,D_m=D,base_radius_y=APERTURE,
                seed=None,design_hz=100,ratios=FRACTIONS,holdout_hz=HOLD,grid=RADII,
                incidence_rad=[0.,.05*RE/(2*D)],max_relative_change=1.e-5)
    (out/'input.json').write_text(json.dumps(meta,indent=2)+'\n')
    search(out)
    thresholds(out)
    print('time_s', time.perf_counter()-start,flush=True)


if __name__=='__main__':
    run(RESULTS/'phase_v_replays'/time.strftime('%Y%m%d-%H%M%S'))

