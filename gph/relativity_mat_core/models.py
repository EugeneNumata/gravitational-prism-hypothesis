"""Tensor GW and proper-time models; no dependency on the scalar optics solver."""
import itertools
import numpy as np
from gph.common.constants import G,c
from gph.common.experiment import records

def clock_link(a,b,k,e,omega,h):
    # exp(+i omega t); reception at b, emission at a. Defined as emitted minus
    # received phase-rate modulation (sign set by the order of the two endpoints).
    d=b-a; dist=np.linalg.norm(d); n=d/dist; mu=np.dot(k,n)
    x=omega*dist/c*(1-mu)
    return .5*(n@e@n)*h*np.exp(-1j*omega*(k@b)/c)*(1j*omega*dist/c)*np.sinc(x/(2*np.pi))*np.exp(-.5j*x)

def evaluate(out,f=100.,h=1e-21):
    w=2*np.pi*f
    # Static Schwarzschild clock at radius r in relation to a far-away clock.
    rows=[]
    for target in (.01,.001,.00001):
        compactness=2*target-target**2
        rows.append(dict(fraction_slower=target,rs_over_r=compactness,
                         mass_per_radius_kg_m=compactness*c*c/(2*G),
                         inertial_beta=np.sqrt(compactness),weak_deltaPhi_m2_s2=target*c*c))
    records(out/"clocks.csv",rows)
    # Four freely falling clocks at rest in TT coordinates, stationary background.
    E=np.diag([1.,-1.,0.]); k=np.array([0.,0.,1.]); points=np.vstack([np.zeros(3),np.eye(3)])*1e6
    links=[]
    for i,j in itertools.combinations(range(4),2):
        response=clock_link(points[i],points[j],k,E,w,h)
        links.append(dict(emitter=i,receiver=j,fractional_frequency_peak=abs(response),
                          timing_residual_peak_s=abs(response)/w))
    records(out/"links.csv",links)
    # TT plane wave, h denotes single-polarization peak amplitude.
    flux=c**3*w*w*h*h/(32*np.pi*G)
    F=np.geomspace(f/10,10*f,301)
    modes=[]
    for fq in F:
        # Tidal forcing of unit effective length: x/L=(omega² h/2)/(ω0²−ω²+iωω0/Q).
        ratio=fq/f
        modes.append(dict(frequency_Hz=fq,displacement_per_length=abs(.5*h*ratio**2/(1-ratio**2+1j*ratio/100))))
    records(out/"elastic.csv",modes)
    return dict(assumed_strain=h,frequency_Hz=f,plane_wave_flux_W_m2=flux,
                max_link_shift=max(r["fractional_frequency_peak"] for r in links),resonant_x_over_L=h*100/2,
                static_clock_rate_at_rs_over_r_00199=np.sqrt(1-.0199))
