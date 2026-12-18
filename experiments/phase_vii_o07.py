"""O07 constrained inverse search. Run from the repository root, no input edits."""
import argparse
import csv
import hashlib
import json
import platform
from datetime import datetime
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import brentq, minimize_scalar
from gph.common.experiment import ROOT, RESULTS, records
from gph.relativity_mat_core.tov import Star, EOS, PI
from gph.relativity_mat_core.tov_modes import Channel, low_pole, packet, shooting_check
from gph.relativity_mat_core.confinement import edited_mode

TARGET = 684.8
FAMILIES = [(1/3,0.),(.6,0.),(.8,0.),(.9,0.),(.95,0.),(.98,0.),
            (1.,0.),(1.,.05),(1.,.15)]
PRESSURES = sorted(set(np.round(np.arange(.4,2.41,.1),4)) | {1.95,2.025})
ELLS = [2,8,16,24,32,40]


def read(path):
    with path.open() as file:
        return list(csv.DictReader(file))


def source_digest(path):
    """Git stores CSV as LF. Preserve every byte except CRLF line endings."""
    raw = path.read_bytes()
    if path.suffix == '.csv':
        raw = raw.replace(b'\r\n',b'\n')
    return hashlib.sha256(raw).hexdigest()


def benchmark(out):
    table = []
    for ref in read(RESULTS/'phase_vii/controls.csv'):
        f,s = float(ref['fraction']),float(ref['taper_M'])
        if (f,s) not in [(1,0),(1,2),(.5,0),(0,0)]:
            continue
        z = edited_mode(complex(float(ref['omega']),-float(ref['gamma'])),2.26,f,s,2e-11)
        tau = -.5/z.imag
        table.append(dict(fraction=f,taper=s,tau=tau,reference=float(ref['tau']),
                          abs_error=abs(tau-float(ref['tau']))))
    if len(table)!=4 or max(r['abs_error'] for r in table)>1e-5:
        raise ArithmeticError('O01 baseline mismatch')
    records(out/'o01.csv',table)


def describe(t):
    return dict(s=t.eos.s,b=t.eos.b,pc=t.pc,C=t.C,M=t.M,R=t.R,length=t.L,
                **t.checks())


def measure(t,l,n=800):
    ch = Channel(t,l,n)
    z = low_pole(ch)
    g = ch.well
    below = bool(g['peak'] is not None and g['floor'] < z.real**2 < g['peak'])
    return dict(s=t.eos.s,b=t.eos.b,pc=t.pc,C=t.C,**g,omega=z.real,gamma=-z.imag,
                tau=-.5/z.imag,Q=-.5*z.real/z.imag,subbarrier=below,
                target=below and -.5/z.imag>=TARGET)


def profiles(out, models):
    result = []
    for name,t in models.items():
        u = np.linspace(0,1,401)
        m,p,e,a,x = t.profile(u)
        r = t.R*u
        v = []
        for ell in [2,40]:
            j = ell*(ell+1)
            v.append(np.r_[np.inf,t.M**2*a[1:]**2*(
                j/r[1:]**2-6*m[1:]/r[1:]**3+4*PI*(e[1:]-p[1:]))])
        for i in range(len(r)):
            result.append(dict(name=name,r_R=u[i],r_M=r[i]/t.M,x=x[i]-t.L+t.xs,
                m_M=m[i]/t.M,epsilon=e[i],p=p[i],lapse=a[i],cs2=t.eos.cs2(p[i]),
                ricci=8*PI*(e[i]-3*p[i])*t.M**2,
                weyl2=48*t.M**4*(m[i]/r[i]**3-4*PI*e[i]/3)**2 if i else 0.,
                V2=v[0][i] if i else None,V40=v[1][i] if i else None))
    records(out/'profiles.csv',result)


def search(out):
    stars,modes,edges,inv = [],[],[],[]
    for s,b in FAMILIES:
        eos = EOS(s,b)
        pcmax = minimize_scalar(lambda p:-Star(eos,p).M,bounds=(.6,3.),method='bounded',
                                options={'xatol':1e-7}).x
        neutral = brentq(lambda p:Star(eos,p).radial(1024),pcmax-.1,pcmax+.1)
        limit = Star(eos,neutral)
        edges.append(dict(s=s,b=b,mass_peak_pc=pcmax,radial_zero_pc=neutral,
                          C=limit.C,M=limit.M,R=limit.R))
        print('EOS',s,b,'turning',pcmax,'stability edge',neutral,flush=True)
        for pc in PRESSURES:
            t = Star(eos,pc)
            row = describe(t)
            row['gap2'] = t.well(2)['gap']
            row['gap40'] = t.well(40)['gap']
            stars.append(row)
            if row['ok'] and t.C>=1/3:
                for l in ELLS:
                    modes.append(measure(t,l))
        # Invert the first bracketed crossing found along the stable grid.
        family = [r for r in modes if r['s']==s and r['b']==b and r['ell']==40]
        for lo,hi in zip(family,family[1:]):
            if lo['tau'] < TARGET <= hi['tau']:
                def error(p):
                    return measure(Star(eos,p),40,1200)['tau']-TARGET
                p = brentq(error,lo['pc'],hi['pc'],xtol=2e-9)
                t = Star(eos,p)
                info = measure(t,40,2000)
                if not (t.checks()['ok'] and info['subbarrier']):
                    raise ArithmeticError('inverse rejected')
                inv.append(dict(**describe(t),low_pc=lo['pc'],high_pc=hi['pc'],
                                tau=info['tau'],omega=info['omega'],Q=info['Q'],
                                margin_pc=neutral-p))
                break
    for name,data in [('stars',stars),('modes',modes),('limits',edges),('inverse',inv)]:
        records(out/(name+'.csv'),data)
    print(len(stars),'stars',sum(r['ok'] for r in stars),'admissible',
          len(modes),'poles',len(inv),'inverse solutions',flush=True)
    return inv


def verify(out,inv):
    candidate = Star(EOS(.98),2.)
    design = Star(EOS(.98),next(r['pc'] for r in inv if r['s']==.98))
    profiles(out,dict(soft=Star(EOS(1/3),1.),moderate=Star(EOS(.8),1.8),
                      inverse=design,example=candidate))
    checks, pulses, traces = [],[],[]
    for case,t,l in [('quadrupole',candidate,2),('example',candidate,40),
                     ('inverse',design,40),('intermediate',candidate,32),
                     ('lower',candidate,16),('causal_edge',Star(EOS(1.),2.025),40)]:
        ch = Channel(t,l,1200)
        w = low_pole(ch)
        other = shooting_check(t,l,w)
        for n,ang in [(400,.66),(800,.8),(1200,.72),(2000,.88)]:
            z = low_pole(Channel(t,l,n,ang,1.25))
            checks.append(dict(case=case,s=t.eos.s,pc=t.pc,ell=l,n=n,angle=ang,
                radial2=t.radial(n),omega=z.real,gamma=-z.imag,tau=-.5/z.imag,
                ode_re=other.real,ode_gamma=-other.imag,rel_gamma=abs(z.imag/other.imag-1)))
        settings = [('base',{})]
        if case=='example':
            settings.extend([('detuned',dict(detune=.05)),('short',dict(T=300.)),
                             ('long',dict(T=1200.)),('near',dict(port=90.)),
                             ('far',dict(port=160.)),('fine',dict(step=.004,periods=46,side=24))])
        if case=='quadrupole':
            settings.extend([('far',dict(port=160.)),('fine',dict(step=.004,side=28))])
        for tag,opts in settings:
            report,trace = packet(ch,w,volume=(tag in ('base','fine')),**opts)
            pulses.append(dict(case=case,variant=tag,ell=l,omega=w.real,tau=-.5/w.imag,
                               Q=-.5*w.real/w.imag,**report))
            if tag in ('base','detuned'):
                traces.extend(dict(case=case,variant=tag,time=time,inside=E,net=net)
                              for time,E,net in trace)
            print(case,tag,'tau',-.5/w.imag,'E100',report['E100'],flush=True)
    records(out/'checks.csv',checks)
    records(out/'packets.csv',pulses)
    records(out/'traces.csv',traces)


def run(out):
    out.mkdir(parents=True,exist_ok=False)
    benchmark(out)
    inv=search(out)
    verify(out,inv)
    files = ['experiments/phase_vii_o07.py','gph/relativity_mat_core/tov.py',
             'gph/relativity_mat_core/tov_modes.py','results/phase_vii/controls.csv',
             'gph/relativity_mat_core/confinement.py','gph/relativity_mat_core/axial.py']
    meta = dict(parent='1461ca661dd4008a6f3139b847e41c65dd67f88a',python=platform.python_version(),
                numpy=np.__version__,scipy=scipy.__version__,seed=None,
                models=FAMILIES,pressure=PRESSURES,ell=ELLS,target_M=TARGET,
                units='G=c=epsilon_surface=1, perturbations scaled with each M',
                waveform='complex sin^4 packet normalized by incident channel energy',
                pole_selection='stable C>=1/3, low branch near well minimum',
                csv_digest='CRLF normalized to LF per .gitattributes',
                sha256={f:source_digest(ROOT/f) for f in files})
    (out/'input.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(out.name)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=RESULTS/'o07_replays'/datetime.now().strftime('%Y%m%d-%H%M%S-%f'))
    run(parser.parse_args().out)
