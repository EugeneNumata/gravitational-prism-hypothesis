"""Regenerate O07 independently. No input files, original modules, or saved poles."""
import argparse
import csv
import json
import platform
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import brentq
from independent import Fluid, Spectrum

EOS = [(s,0.) for s in (1/3,.6,.8,.9,.95,.98,1.)]+[(1.,.05),(1.,.15)]
GRID = sorted([i/10 for i in range(4,25)]+[1.95,2.025])
CHANNELS = (2,8,16,24,32,40)
GOAL = 684.8
CARRIER = .34103469083200977  # specified O01 quadrupole input, not a pole seed


def save(out,key,data):
    with (out/(key+'.csv')).open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(data)
    print(key,len(data),flush=True)


def evaluate(t,l,tag,emit=False,check=False):
    low,peak = t.gap(l)
    ch=Spectrum(t,l,56,56)
    w=ch.lowest()
    other=Spectrum(t,l,64,64).lowest()
    tau=-.5/w.imag
    trapped=bool(peak is not None and low<w.real**2<peak)
    row=dict(group=tag,s=t.s,b=t.b,pc=t.central,ell=l,C=t.C,floor=low,peak=peak,
             omega=w.real,gamma=-w.imag,tau=tau,Q=tau*w.real,
             subbarrier=trapped,target=trapped and tau>=GOAL,
             rel_tau_grid=abs(other.imag/w.imag-1),delta_re_grid=abs(w.real-other.real))
    packets=[]
    if emit and (trapped or l==2):
        drives=[('own',w.real)]
        if l==2:
            drives.append(('O01',CARRIER))
        for name,carrier in drives:
            a=ch.pulse(carrier,order=14,side=18)
            b=None
            if check:
                b=Spectrum(t,l,64,64).pulse(carrier,order=20,side=24)
            packets.append(dict(group=tag,s=t.s,b=t.b,pc=t.central,ell=l,drive=name,
                                carrier=carrier,E100=a[0],E300=a[1],E1000=a[2],
                                E100_fine=None if b is None else b[0],
                                E300_fine=None if b is None else b[1],
                                E1000_fine=None if b is None else b[2]))
    return row,packets


def lifetime(s,b,pc):
    return -.5/Spectrum(Fluid(s,b,pc),40,56,56).lowest().imag


def run(out):
    out.mkdir(parents=True,exist_ok=False)
    backgrounds, modes, inverses, pulses, limits = [],[],[],[],[]
    for s,b in EOS:
        print('EOS',s,b,flush=True)
        neutral=brentq(lambda p:Fluid(s,b,p).radial(),.7,2.7,xtol=2e-10)
        last=Fluid(s,b,neutral-1e-5)
        limits.append(dict(s=s,b=b,radial_zero_pc=neutral,edge_C=last.C,
                           edge_tau40=lifetime(s,b,last.central) if last.C>1/3 else None))
        values=[]
        for pc in GRID:
            t=Fluid(s,b,pc)
            radial=t.radial()
            p,e,v,alpha,f=t.state(np.linspace(0,1,4097))
            dpde=1/(1/s+b/(1+p)**2)
            ok=bool(np.min(e)>=0 and np.min(e-p)>=0 and np.min(f)>0 and
                    np.min(alpha)>0 and t.C<.5 and np.min(dpde)>0 and
                    np.max(dpde)<=1 and radial>0 and np.min(p)>-1e-10)
            lo,hi=t.gap(2)
            backgrounds.append(dict(s=s,b=b,pc=pc,M=t.M,R=t.R,C=t.C,ok=ok,
                               min_f=min(f),radial2=radial,radial_diff=abs(t.radial(10)-radial),
                               gap2=None if hi is None else hi-lo))
            if not ok or t.C<1/3:
                continue
            for l in CHANNELS:
                row,series=evaluate(t,l,'grid',True,pc in (1.5,2.,2.025) and l in (2,40))
                modes.append(row)
                pulses.extend(series)
                if l==40:
                    values.append((pc,row['tau']))
        for (p0,t0),(p1,t1) in zip(values,values[1:]):
            if t0<GOAL<=t1:
                pc=brentq(lambda p:lifetime(s,b,p)-GOAL,p0,p1,xtol=2e-10)
                t=Fluid(s,b,pc)
                row,series=evaluate(t,40,'inverse',True,True)
                row.pop('target')  # strict >= applies to the grid, not a floating-point root
                row.update(radial2=t.radial(),margin_pc=neutral-pc,
                           goal_error_M=row['tau']-GOAL,within_0p001=abs(row['tau']-GOAL)<.001)
                inverses.append(row)
                pulses.extend(series)
                pulses.extend(evaluate(t,2,'inverse',True,True)[1])
                break
    for key,table in [('stars',backgrounds),('limits',limits),('modes',modes),
                      ('inverse',inverses),('packets',pulses)]:
        save(out,key,table)
    margins=[]
    for r in modes+inverses:
        if r['subbarrier']:
            lower=(r['omega']-np.sqrt(r['floor']))/r['gamma']
            upper=(np.sqrt(r['peak'])-r['omega'])/r['gamma']
            margins.append(dict(group=r['group'],s=r['s'],b=r['b'],pc=r['pc'],ell=r['ell'],
                                lower_gamma=lower,upper_gamma=upper,
                                one_gamma_inside=min(lower,upper)>1))
    save(out,'margins',margins)
    controls=[]
    t=Fluid(.98,0,2.)
    for n in (56,64):
        ch=Spectrum(t,40,n,n)
        w=ch.lowest()
        for name,T,shift in [('base',600,0.),('detuned',600,.05),('short',300,0.),('long',1200,0.)]:
            # Resolve the shifted narrow resonance separately by finer subpanels.
            a=ch.pulse(w.real+shift,T=T,resonance=w.real,order=18 if n==56 else 24,side=20 if n==56 else 28)
            controls.append(dict(n=n,variant=name,T=T,offset=shift,E100=a[0],E300=a[1],E1000=a[2]))
    save(out,'controls',controls)
    (out/'environment.json').write_text(json.dumps(dict(python=platform.python_version(),
        numpy=np.__version__,scipy=scipy.__version__,random_seed=None,radial_orders=[10,16],
        spectral_orders=[56,64],packet_orders=[14,20],packet_sidebands=[18,24],
        target=GOAL,O01_carrier=CARRIER,units='G=c=surface_density=1, waves M=1'),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    run(p.parse_args().out)
