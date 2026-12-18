"""Inverse design surrogates for a symmetric scalar slab and a passive ring."""
import numpy as np
from scipy.optimize import brentq
from gph.common.constants import G,c
from gph.common.experiment import records

def inverse(out,f=100.,radius=1e3):
    wavelength=c/f
    dn=G*5513/(2*np.pi*f*f)
    # V = k a sqrt(n_core²-n_clad²); V=1 is a confinement convention.
    NA=wavelength/(2*np.pi*radius)
    need=NA**2/(np.hypot(1,NA)+1)
    required_radius=wavelength/(2*np.pi*np.sqrt(dn*(2+dn)))
    modes=[]
    for V in [.25,1.,2.,3.,5.]:
        for m in range(int(np.ceil(2*V/np.pi))):
            lo=m*np.pi/2; hi=min(V,(m+1)*np.pi/2)
            def relation(u):
                return u*np.tan(u-lo)-np.sqrt(max(0,V*V-u*u))
            u=brentq(relation,lo+1e-10,hi-1e-10)
            modes.append(dict(V=V,order=m,u=u,cladding_decay_per_radius=np.sqrt(V*V-u*u)))
    records(out/"slab_modes.csv",modes)
    # Unit group index, ring circumference exactly one wavelength. Energy retention per trip.
    T=wavelength/c; survival=.99; tau=-T/np.log(survival); Q=2*np.pi*f*tau
    power=1.; capture=.1; volume=1e9
    rows=[dict(time_s=t,stored_J=capture*power*tau*(-np.expm1(-t/tau)),
               steady_density_J_m3=capture*power*tau/volume) for t in np.linspace(0,6*tau,61)]
    records(out/"ring.csv",rows)
    return dict(wavelength_m=wavelength,pi_phase_step_required_delta_n_at_2a=wavelength/(4*radius),assumed_half_width_m=radius,delta_n_for_V1=need,
                peters_comparison_dn=dn,half_width_at_peters_dn_m=required_radius,
                delta_n_ratio=need/dn,critical_angle_rad=np.arcsin(1/(1+need)),
                assumed_trip_energy_survival=survival,roundtrip_s=T,energy_lifetime_s=tau,
                resonance_Hz=1/T,Q=Q,steady_J=capture*power*tau,
                compactness_if_energy_in_radius=2*G*capture*power*tau/(c**4*radius))
