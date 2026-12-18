"""O01: read Phase VI, never overwrite it. All quantities in G=c=M=1."""
import csv
import hashlib
import json
import platform
from datetime import datetime
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import brentq
from gph.common.experiment import ROOT, RESULTS, records
from gph.relativity_mat_core import axial as ax
from gph.relativity_mat_core.confinement import (
    PEAK_X, PEAK_R, TOP, geometry, crossings, edited_mode, localize)

R = 2.26
VI = RESULTS/'phase_vi'


def rows(file):
    with file.open() as handle:
        return list(csv.DictReader(handle))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    orig = json.loads((VI/'input.json').read_text())['source_sha256']
    if any(sha(ROOT/key) != value for key,value in orig.items()):
        raise ValueError('Phase VI sources differ from the archived run')
    paths = [Path(__file__), ROOT/'gph/relativity_mat_core/confinement.py',
             VI/'input.json', VI/'poles.csv', VI/'packets.csv', VI/'potential.csv']
    poles = {r['name']:complex(float(r['omega']),-float(r['gamma']))
             for r in rows(VI/'poles.csv') if r['name']!='bh'}
    packets = {r['tag']:float(r['E_early']) for r in rows(VI/'packets.csv')}
    g = geometry(R)
    threshold = brentq(lambda r: geometry(r)['gap'], 2.50, 2.65, xtol=1e-13)
    scan = sorted(set(np.round(np.arange(2.26,3.281,.002),6)) | {threshold,8/3,4.})
    records(out/'geometry.csv',[geometry(r) for r in scan])
    original = [r for r in rows(VI/'potential.csv') if float(r['R']) == R]
    xx = np.array([float(r['x']) for r in original])
    ref = np.array([float(r['V']) for r in original])
    ins = xx < g['surface']
    calc = np.empty_like(xx)
    calc[ins] = ax.interior(xx[ins]-g['center'], ax.star(R))
    calc[~ins] = ax.exterior(xx[~ins])
    err = np.max(abs(ref-calc)/np.maximum(1.,abs(ref)))
    if err > 1e-9:
        raise ArithmeticError('Profile differs from original')
    meta = dict(base='ccc38855ae43e296a10fc5c068d721ee45fa7079',seed=None,
                units='G=c=M=1',ell=2,star=g,peak_x=PEAK_X,peak_r=PEAK_R,
                top=TOP,threshold=threshold,threshold_pc=geometry(threshold)['pc_over_e'],
                profile_points=len(xx),profile_scaled_error=err,
                phase_vi_sources=orig,hashes={str(f.relative_to(ROOT)):sha(f) for f in paths},
                python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                packet='Phase VI sin^4, T=600, start=70, observer x~30, dt/dx=0.45',
                averaging_M=[100,300],controls='modified V only, no GR source inferred')
    (out/'input.json').write_text(json.dumps(meta,indent=2)+'\n')
    print('Profile',len(xx),'points, max scaled error',err,'gap closes at',threshold)
    turning, tests, local, table = [], [], [], []
    for name, z in poles.items():
        w = z.real
        cross = crossings(R,w)
        turning.append(dict(name=name,omega=w,**cross,tau=-.5/z.imag,Q=-.5*w/z.imag))
        configs = [(.10,110.)]
        if name == 'middle':
            configs += [(.20,110.),(.05,110.),(.10,350.)]
        for dx,pad in configs:
            x,m,vals = localize(w,R,dx,pad)
            use = (x >= cross['inner']) & (x <= cross['inner_end'])
            ratio = m[use].sum()/vals['mean_inside']
            tag = {(.2,110.):'coarse',(.05,110.):'fine',(.1,350.):'wider'}.get((dx,pad),name)
            local.append(dict(name=tag,**vals,well_share_inside=ratio,
                              vi_E100=packets[tag],abs_delta=abs(packets[tag]-vals['E100'])))
            print(tag,'E100',vals['E100'],'well share',ratio,'balance',vals['max_balance'],flush=True)
            if name==tag:
                if not table:
                    table = [dict(x=a) for a in x]
                for row, value in zip(table,m):
                    row[name] = value/vals['dx']
    records(out/'turning.csv',turning)
    records(out/'local.csv',local)
    records(out/'density.csv',table)
    def solve(z,f,s,kind):
        root = edited_mode(z,R,f,s)
        check = edited_mode(root,R,f,s,tol=2e-11)
        tests.append(dict(kind=kind,fraction=f,taper_M=s,omega=check.real,gamma=-check.imag,
                          tau=-.5/check.imag,Q=-.5*check.real/check.imag,
                          gamma_rel_change=abs(root.imag/check.imag-1)))
        print(kind,f,s,check,'tau',-.5/check.imag,flush=True)
        return check
    z = poles['middle']
    for f in np.linspace(1,0,11):
        z = solve(z,round(float(f),2),0.,'hump')
    for s in [.25,.5,1.,2.]:
        solve(poles['middle'],1.,s,'surface')
    # Retrace from the clipped end with a different continuation step.
    for f in np.arange(1,21)/20:
        z = edited_mode(z,R,f)
    if abs(z-poles['middle']) > 1e-7:
        raise ArithmeticError('Pole branch mismatch')
    print('reverse continuation endpoint error',abs(z-poles['middle']))
    records(out/'controls.csv',tests)
    print(out.relative_to(ROOT))


if __name__ == '__main__':
    run(RESULTS/'phase_vii_replays'/datetime.now().strftime('%Y%m%d-%H%M%S-%f'))
