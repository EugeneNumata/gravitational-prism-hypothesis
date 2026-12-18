"""GPH Phase VI: axial perturbations of fixed backgrounds, never a reflecting wall."""
from pathlib import Path
import time
import json
import platform
import sys
import hashlib
import numpy as np
import scipy
from scipy.optimize import minimize_scalar
from gph.common.experiment import ROOT,RESULTS,records
from gph.common.constants import SOLAR_MASS_TIME_S
from gph.relativity_mat_core.axial import (mode,complex_zero,bh_fraction,dimensions,
                                            dwell,width,star,exterior,interior,tortoise)
from gph.relativity_mat_core.axial_time import evolve,decay,ring_energy

REFERENCES={'bh':.37367168-.08896232j,'slow':.3036-.00017234j,
            'middle':.3410-.00073017j,'fast':.3777-.0022982j}
MASS=100.


def spectroscopy(out):
    modes={}
    fits,lines,scale=[],[],[]
    for name,seed in REFERENCES.items():
        if name=='bh':
            w=complex_zero(bh_fraction,.36-.08j)
            alt=complex_zero(lambda z:bh_fraction(z,80),.36-.08j)
        else:
            w=mode(seed)
            alt=mode(seed,tol=2e-11,angle=.80,length=260.)
        modes[name]=w
        fits.append(dict(name=name,reference_re=seed.real,reference_gamma=-seed.imag,
                         omega=w.real,gamma=-w.imag,relative_re=abs(w.real/seed.real-1),
                         relative_gamma=abs(w.imag/seed.imag-1),change_re=abs(alt.real/w.real-1),
                         change_gamma=abs(alt.imag/w.imag-1),energy_time_M=-.5/w.imag,
                         **dimensions(w,MASS)))
        for m in (1.4,100.,371.59378915452,807.81258511852,w.real/(2*np.pi*100*SOLAR_MASS_TIME_S)):
            scale.append(dict(name=name,mass_solar=m,**dimensions(w,m)))
        print(name,w,flush=True)
        if name=='bh':
            continue
        g=-w.imag
        peak=minimize_scalar(lambda x:-dwell(x),bounds=(w.real-g,w.real+g),method='bounded',
                             options={'xatol':1e-11}).x
        lo,hi=width(peak,g,dwell)
        fits[-1].update(peak=peak,lower=lo,upper=hi,fwhm=hi-lo,Q_line=peak/(hi-lo),
                        width_ratio=(hi-lo)/(2*g))
        for x in np.linspace(-4,4,41):
            freq=w.real+x*g
            lines.append(dict(name=name,detuning_in_gamma=x,omega=freq,
                              interior_energy_over_incident_power_M=dwell(freq)))
    for row in fits:
        for key in fits[-1]:
            row.setdefault(key,None)
    records(out/'poles.csv',fits)
    records(out/'spectra.csv',lines)
    records(out/'scales.csv',scale)
    return modes


def potentials(out):
    rows,models=[],[]
    peak=minimize_scalar(lambda x:-exterior(x),bounds=(-4,12),method='bounded')
    for R in (2.26,2.30,2.4,2.6,3.,4.):
        params=star(R)
        a,b,k,scale,L=params
        center=tortoise(R)-L
        low=minimize_scalar(lambda x:interior(x,params),bounds=(1e-3,L),method='bounded')
        models.append(dict(R=R,central_pressure_over_density=(1-a)/(3*a-1),
                           tortoise_length=L,interior_min=low.fun,
                           exterior_barrier=-peak.fun if tortoise(R)<peak.x else None))
        for x in np.arange(-80.,35.001,.1):
            if x<=center:
                continue
            v=interior(x-center,params) if x<tortoise(R) else exterior(x)
            rows.append(dict(R=R,x=x,V=v))
    records(out/'potential.csv',rows)
    records(out/'compactness.csv',models)


def experiments(out,modes):
    traces,results,windows=[],[],[]
    def once(tag,model,carrier,T,step=.10,pad=110.,R=2.26,after=1300.,pole=None):
        d,params=evolve(model,carrier,T,step,after,pad,R)
        is_star=model=='star'
        col=6 if is_star else 2
        row=dict(tag=tag,model=model,R=R if is_star else None,carrier=carrier,T=T,padding=pad,
                 **params,max_balance_error=max(abs(d[:,5])),
                 max_star_balance_error=max(abs(d[:,8])) if is_star else None,
                 E_early=ring_energy(d,100,col),E_end=d[-1,col],last_t=d[-1,0],
                 outer_out_since_100=d[-1,3]-ring_energy(d,100,3),
                 outer_energy_100=ring_energy(d,100,2),outer_energy_end=d[-1,2],
                 left_total=d[-1,4],surface_out_since_100=d[-1,7]-ring_energy(d,100,7) if is_star else None)
        if pole is not None:
            bounds=[(50,110),(60,120),(70,130)] if model=='black_hole' else [(100,850),(150,1100),(240,1200)]
            for lo,hi in bounds:
                fit=decay(d,lo,hi,pole)
                windows.append(dict(tag=tag,**fit))
            row.update(windows[-2])
            if is_star:
                mask=(d[:,0]>=150)&(d[:,0]<=1100)
                slope=np.polyfit(d[mask,0],np.log(d[mask,6]),1)[0]
                row.update(tau_energy_M=-1/slope,Q_from_energy=-pole.real/slope,
                           measured_ratio=ring_energy(d,1000,6)/row['E_early'],
                           expected_ratio=np.exp(2*pole.imag*900))
        results.append(row)
        if tag in ('vacuum','bh','middle','slow','fast','short','long','off','diffuse','fine'):
            for t,v,e,f,h,b,i,s,j in d:
                traces.append(dict(tag=tag,t=t,field=v,E_region=e,net_right=f,left=h,
                                   E_inside=i if is_star else None,
                                   net_surface=s if is_star else None))
        print(tag,row['E_early'],row['E_end'],row.get('fit_Q'),flush=True)
    once('vacuum','vacuum',.37,24,after=200)
    for tag,dx in [('bh_coarse',.2),('bh',.1),('bh_fine',.05)]:
        once(tag,'black_hole',.37,24,dx,after=200,pole=modes['bh'])
    mid=modes['middle']
    for tag,dx,pad in [('coarse',.2,110.),('middle',.1,110.),('fine',.05,110.),('wider',.1,350.)]:
        once(tag,'star',mid.real,600,dx,pad,pole=mid)
    for name in ('slow','fast'):
        once(name,'star',modes[name].real,600,pole=modes[name])
    for name,T in [('short',150),('intermediate',300),('long',1200)]:
        once(name,'star',mid.real,T)
    once('off','star',.322,600)
    once('diffuse','star',mid.real,600,R=4.)
    keys=list(dict.fromkeys(k for row in results for k in row))
    records(out/'packets.csv',[{k:r.get(k) for k in keys} for r in results])
    records(out/'traces.csv',traces)
    records(out/'fits.csv',windows)


def main(out):
    out.mkdir(parents=True,exist_ok=False)
    start=time.perf_counter()
    paths=['experiments/phase_vi.py','gph/relativity_mat_core/axial.py','gph/relativity_mat_core/axial_time.py']
    meta=dict(source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
              python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,
              seed=None,l=2,mass_solar_for_SI=MASS,units='G=c=M=1',time_sign='exp(-i omega t)',
              launch_left=70.,control_surface=30.,reference='Tominaga et al. Table I and Schwarzschild l=2 n=0',
              capture_sample=100.,packet='sin^4 envelope, carrier centered on packet, initially ingoing')
    (out/'input.json').write_text(json.dumps(meta,indent=2)+'\n')
    modes=spectroscopy(out)
    potentials(out)
    experiments(out,modes)
    print('seconds',time.perf_counter()-start,flush=True)


if __name__=='__main__':
    main(RESULTS/'phase_vi_replays'/time.strftime('%Y%m%d-%H%M%S'))
