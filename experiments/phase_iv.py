"""Fixed-mass lens comparison. Run from the repository with python -m experiments.phase_iv."""
from pathlib import Path
import json
import time
import platform
import subprocess
import hashlib
import sys

import mpmath as mp
import numpy as np
import scipy
from scipy.constants import parsec
from gph.common.constants import c, G, SOLAR_MASS_TIME_S
from gph.common.experiment import ROOT, RESULTS, records, json_native
from gph.earth_gw_core.lensing import (aligned_point, thin, sections, layers,
                                      tilted_aperture, gauss, clumps, disk, sphere)

D = 1000*parsec
M = c**3/(80*np.pi*G)
RE = np.sqrt(4*G*M*D/c**2)
APERTURE = .025
PLANAR = ('sphere','disk','ring','binary','u')
DEPTH = ('bay','cylinder','cone','annular')
RADII = (.70,.85,1.,1.15,1.30,1.45)
TRAIN = (10.,30.,60.)
TEST = tuple(range(8,57,4))
PROBE = (16,32,48)


def receiver(n=12, offset=0.):
    x, weights = gauss(n)
    if offset == 0:
        return APERTURE*np.sqrt((1+x)/2), weights/2
    # Annular overlap weight for a disk shifted by offset > its radius.
    a = (1+x)*np.pi/2
    r = offset-APERTURE*np.cos(a)
    fraction = np.arccos(np.clip((r*r+offset**2-APERTURE**2)/(2*r*offset),-1,1))/np.pi
    return r, weights*np.pi*r*fraction*np.sin(a)/APERTURE


def mean_disk(field, weights):
    return weights @ np.mean(abs(field.reshape(len(weights),-1))**2,axis=1)


def stacks(sizes):
    designs = {s:sections(s,sizes[s]) for s in DEPTH}
    designs['bay_reversed'] = designs['bay'][::-1]
    designs['cone_reversed'] = designs['cone'][::-1]
    return designs


def tune(out):
    y, weights = receiver()
    rows = []
    for w in TRAIN:
        for shape in PLANAR:
            for a in ((.25,.40,.55,.70,.85) if shape in ('binary','u') else RADII):
                field = thin(w,y,shape,a)
                rows.append(dict(w=w,shape=shape,size=a,mean=mean_disk(field,weights)))
        designs = {(s,a):sections(s,a) for s in DEPTH for a in RADII}
        # String keys keep the projected controls separate.
        keys = {f'{s}-{a}':v for (s,a),v in designs.items()}
        received = layers(w,y,keys)
        for s,a in designs:
            rows.append(dict(w=w,shape=s,size=a,mean=mean_disk(received[f'{s}-{a}'],weights)))
    records(out/'training.csv', rows)
    sizes = {}
    for s in PLANAR+DEPTH:
        candidates = {}
        for row in rows:
            if row['shape']==s:
                a = row['size']
                candidates[a] = candidates.get(a,0.)+row['mean']
        sizes[s] = max(candidates,key=candidates.get)
    (out/'selected.json').write_text(json.dumps(sizes,indent=2)+'\n')
    return sizes


def analytic_point(w, y):
    with mp.workdps(40):
        return np.array([aligned_point(w)*float(abs(mp.hyp1f1(.5j*w,1,.5j*w*r*r))**2) for r in y])


def evaluate(w,sizes,level,extent,n):
    y, weights = receiver(n)
    y = np.r_[0.,y]
    fields = {s:thin(w,y,s,sizes.get(s,0.),level,extent)
              for s in ('point','vacuum')+PLANAR}
    multi = layers(w,y,stacks(sizes),level,extent)
    fields.update({('vacuum_stack' if s=='vacuum' else s):a for s,a in multi.items()})
    return {s:(mean_disk(a[1:],weights), abs(a.ravel()[0])**2) for s,a in fields.items()}


def compare(out,sizes):
    rows = []
    for w in [*TEST,*np.logspace(-3,2,11)]:
        group = 'test' if w in TEST else 'scan'
        print(group, w, flush=True)
        coarse = evaluate(w,sizes,0,7.,8)
        fine = evaluate(w,sizes,1,7.,12)
        wider = evaluate(w,sizes,1,9.,12)
        # A second radial and angular refinement for the non-axisymmetric lenses.
        y, weights = receiver(16)
        exact = weights @ analytic_point(w,y)
        for s,(mean,central) in fine.items():
            grid = abs(coarse[s][0]/mean-1)
            tail = abs(wider[s][0]/mean-1)
            extra = 0.
            if s in ('u','binary'):
                extra = abs(mean_disk(thin(w,y,s,sizes[s],2),weights)/mean-1)
            residual = max(abs(fine['vacuum'][0]-1),abs(fine['vacuum_stack'][0]-1),
                           abs(fine['point'][1]/aligned_point(w)-1), abs(fine['point'][0]/exact-1))
            passed = max(grid,tail,extra)<.01 and residual<1.e-6
            rows.append(dict(group=group,w=w,frequency_Hz=10*w,shape=s,aperture_mean=mean,
                             point_exact_mean=exact,ratio=mean/exact,axis_intensity=central,
                             axis_point_ratio=central/aligned_point(w),flux_W_m2_for_unit_input=mean,
                             received_W_for_unit_input=mean*np.pi*(2*RE*APERTURE)**2,
                             grid_change=grid,extent_change=tail,extra_refinement=extra,
                             benchmark_error=residual,accepted=passed))
    records(out/'sweep.csv',rows)
    summary = []
    for s in fine:
        subset = [r for r in rows if r['group']=='test' and r['shape']==s]
        mean = np.mean([r['aperture_mean'] for r in subset])
        ratio = mean/np.mean([r['point_exact_mean'] for r in subset])
        ok = all(r['accepted'] for r in subset)
        verdict = 'unresolved' if not ok else 'higher' if ratio>1.01 else 'lower' if ratio<.99 else 'tie'
        summary.append(dict(shape=s,band_mean=mean,band_ratio=ratio,
                            wins=sum(r['ratio']>1.01 and r['accepted'] for r in subset),
                            accepted_lines=sum(bool(r['accepted']) for r in subset),
                            verdict=verdict))
    records(out/'band.csv',summary)
    return rows,summary
