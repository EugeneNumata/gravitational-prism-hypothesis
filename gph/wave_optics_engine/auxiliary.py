"""Analytic controls and device comparisons, with equal incident cell flux."""
import numpy as np
from gph.common.constants import c,G
from gph.common.experiment import records
from .helmholtz import solve,device
from .shapes import mask

def study(out,f,ppw,turns):
    L=c/100.;h=L/ppw
    x=np.arange(9*ppw)*h;y=(np.arange(8*ppw)-4*ppw)*h
    X,Y=x[:,None],y[None,:]
    basic=mask("prism",X,Y,L)
    gradient=mask("gradient",X,Y,L)
    rows=[]
    for name,m in [("one_prism",basic),("two_prisms",basic|mask("prism",X-2*L,Y,L)),
                   ("graded_guide",gradient),("multilayer",((X>2*L)&(X<5*L)&(np.cos(4*np.pi*X/L)>0))*np.ones_like(Y))]:
        u,s=solve(1+.25*m,h,f)
        power=abs(u)**2
        rows.append(dict(shape=name,axis_exit_intensity=power[-1,len(y)//2],**s))
    records(out/"compound.csv",rows)
    spirals=[]
    for mode in ("golden","archimedean"):
        for count in (.5,1.,turns,2.):
            t=np.linspace(0,2*np.pi*count,1600)
            r=1.5*L*(np.exp(-2*np.log((1+np.sqrt(5))/2)*t/np.pi) if mode=="golden" else (1-.83*t/t[-1]))
            path_length=np.sum(np.hypot(np.diff(r*np.cos(t)),np.diff(r*np.sin(t))))
            spirals.append(dict(shape=mode,turns=count,outer_m=r[0],inner_m=r[-1],length_m=path_length,
                                assumed_index=1.25,unwrapped_phase_rad=2*np.pi*f*1.25*path_length/c))
    records(out/"spirals.csv",spirals)
    search=[]
    for count in (.7,1.15,1.6):
        for width in (.25,.45):
            *_,m=device("arch_spiral",f,ppw,width_L=8,turns=count,width=width)
            search.append(dict(turns=count,strip_width_L=width,efficiency=m["aperture_flux_fraction"]))
    records(out/"spiral_grid.csv",search)
    # Ring single-mode envelope: two coherent input waves at phase separation phi.
    rows=[dict(phase_rad=p,relative_drive_power=abs(1+np.exp(1j*p))**2) for p in np.linspace(0,2*np.pi,65)]
    records(out/"coherent_drive.csv",rows)
    return dict(best_tested_spiral=max(search,key=lambda x:x["efficiency"]),
                assumed_aperture_m=L,slit_first_null_sine=c/f/L,
                return_phase_target_rad=2*np.pi,ring_self_gravity_energy_scale_J=c**4*L/(2*G))
