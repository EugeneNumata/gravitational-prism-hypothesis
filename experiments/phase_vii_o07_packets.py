"""Excite every sampled sub-barrier candidate and all inverse solutions."""
from pathlib import Path
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad
from gph.relativity_mat_core.tov import exterior, tortoise
import argparse
import numpy as np
from .phase_vii_o07 import read, EOS, Star, Channel, low_pole, packet, records


def run(folder):
    dest = folder/'excitation.csv'
    if dest.exists():
        raise FileExistsError(dest)
    hits = [r for r in read(folder/'modes.csv') if r['subbarrier']=='True']
    solved = read(folder/'inverse.csv')
    table = []
    for i,r in enumerate(hits+solved):
        t = Star(EOS(float(r['s']),float(r['b'])),float(r['pc']))
        ell = int(r.get('ell',40))
        ch = Channel(t,ell,1200)
        w = low_pole(ch)
        if not (t.checks()['ok'] and ch.well['floor'] < w.real**2 < ch.well['peak']):
            raise ArithmeticError('candidate failed refined check')
        stats,_ = packet(ch,w,volume=True)
        # Keep interior and exterior turning points separate at the surface.
        h = t.potential(ell)
        j=ell*(ell+1)
        inside=lambda u: h(u)+j/u**2-w.real**2
        outside=lambda x: exterior(x,ell)-w.real**2
        low=minimize_scalar(inside,bounds=(.01,t.L),method='bounded').x
        inner=brentq(inside,.001,low)
        edge=brentq(inside,low,t.L) if inside(t.L)>0 else t.L
        start=(3*j+9+np.sqrt((3*j+9)**2-96*j))/(2*j)
        left=brentq(outside,1/t.C,start) if outside(1/t.C)<0 else 1/t.C
        right=brentq(outside,start,16.)
        # Sum only the evanescent pieces. No width assigned to the step.
        A1=quad(lambda u:np.sqrt(max(0.,inside(u))),edge,t.L)[0]
        A2=quad(lambda x:np.sqrt(max(0.,outside(x)))/(1-2/x),left,right)[0]
        table.append(dict(kind='grid' if i<len(hits) else 'inverse',s=t.eos.s,b=t.eos.b,
            pc=t.pc,C=t.C,ell=ell,omega=w.real,tau=-.5/w.imag,Q=-.5*w.real/w.imag,
            relative_grid_change=abs(-.5/w.imag/float(r['tau'])-1),
            inside_width=edge-inner,inside_barrier=t.L-edge,
            exterior_width=tortoise(right)-tortoise(left),S_inside=A1,S_outside=A2,**stats))
        if i%10==0 or i>=len(hits):
            print(i+1,ell,'E100',stats['E100'],'tau',-.5/w.imag,flush=True)
    records(dest,table)
    print('Total',len(table))


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('folder',type=Path)
    run(arg.parse_args().folder)
