"""Coherent de-excitation test. Predictions fixed by the pole, not by output fits.
The second pulse is an additional energy input. This is not a switchable mirror.
"""
import argparse
import csv
import hashlib
import json
import time
from pathlib import Path
import numpy as np
from gph.common.experiment import records
from gph.relativity_mat_core.axial_time import evolve,ring_energy


def release(out):
    start=time.perf_counter()
    with (out/'poles.csv').open() as f:
        p=next(row for row in csv.DictReader(f) if row['name']=='middle')
    w,g=float(p['omega']),float(p['gamma'])
    data,trace=[],[]
    for dx,pad,sep,errors in [(.1,110.,900.,(0,30,90,180)),
                              (.05,110.,900.,(0,180)),(.1,350.,900.,(0,)),
                              (.1,110.,1200.,(0,180))]:
        # Same outer boundary even for the no-drive comparison.
        passive,base=evolve('star',w,600,dx,sep+450,pad,second=(sep,0.,0.))
        for err in (None,*errors):
            amp=np.exp(-g*sep) if err is not None else 0.
            phase=w*sep+np.pi+np.deg2rad(err or 0)
            if err is None:
                d,pars=passive,base
            else:
                d,pars=evolve('star',w,600,dx,sep+450,pad,second=(sep,amp,phase))
            scale=pars['initial_energy']/pars['first_energy']
            first=100.
            last=sep+100.
            def at(t,k):
                return scale*ring_energy(d,t,k)
            incoming=scale-1
            F=at(last,3)-at(first,3)
            F0=ring_energy(passive,last,3)-ring_energy(passive,first,3)
            row=dict(dx=pars['dx'],padding=pad,separation=sep,phase_error_deg=err,
                     amplitude=amp,input2_over_input1=incoming,inner_before=at(first,6),
                     inner_after=at(last,6),region_before=at(first,2),region_after=at(last,2),
                     net_outer_flux=F,passive_net_flux=F0,excess_net=F-F0,
                     balance=at(first,2)-at(last,2)-F,
                     remaining_fraction_vs_passive=at(last,6)/ring_energy(passive,last,6),
                     inner_300_later=at(last+300,6),excess_net_300_later=
                     at(last+300,3)-at(first,3)-ring_energy(passive,last+300,3)+ring_energy(passive,first,3))
            data.append(row)
            if dx==.1 and pad==110. and sep==900. and err in (None,0,180):
                for t,v,e,f,h,b,i,s,j in d[::2]:
                    trace.append(dict(phase_error_deg=err,t=t,inner=i*scale,region=e*scale,net_right=f*scale))
            print('phase',dx,pad,sep,err,row['inner_after'],row['excess_net'],flush=True)
    records(out/'release.csv',data)
    records(out/'release_trace.csv',trace)
    (out/'release.json').write_text(json.dumps(dict(seconds=time.perf_counter()-start,
        sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),carrier=w,gamma=g,
        model='two disjoint initial ingoing packets, T=600, net flux positive outward',
        prescription='a=exp(-gamma*separation), phase=omega*separation+pi+error'),indent=2)+'\n')


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('run',type=Path)
    release(arg.parse_args().run)
