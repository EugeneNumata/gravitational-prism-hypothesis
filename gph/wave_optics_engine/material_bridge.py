"""Projected TT susceptibility in a scalar wave solver, without rounding 1+δn to vacuum."""
import numpy as np
from gph.common.constants import c
from .helmholtz import solve
from .shapes import mask

def projected_device(chi,f,shape,ppw):
    """Solve scattered field for discrete plane-wave incidence; periodic transverse boundary.
    chi is n²−1. Operator uses n; scattered forcing retains sub-epsilon real contrast.
    """
    h=c/f/ppw
    x=np.arange(8*ppw)*h
    y=(np.arange(6*ppw)-3*ppw)*h
    from .capacitor import SHAPES, material
    if shape in SHAPES:
        X,Y=np.meshgrid(x*f/c-4,y*f/c,indexing="ij")
        profile=material(shape,X,Y,1.)
    else:
        profile=mask(shape,x[:,None],y[None,:],c/f)
    potential=chi*profile
    kh=2*np.pi/ppw
    q=2*np.arcsin(kh/2)
    inc=np.exp(1j*q*np.arange(len(x)))[:,None]
    rhs=-(kh/h)**2*potential*inc
    sources=[(i,j,rhs[i,j]) for i,j in zip(*np.nonzero(rhs))]
    scattered,_=solve(np.sqrt(1+potential),h,f,incident=np.zeros(len(y)),sources=sources)
    fourier=np.fft.fft(scattered[0])/len(y)
    cy=1-kh**2/2+2*np.sin(np.pi*np.fft.fftfreq(len(y)))**2
    refl=np.sum(abs(fourier)**2*np.sqrt(np.maximum(0,1-cy**2)))/np.sin(q)
    absorption=kh**2*np.sum(potential.imag*abs(inc+scattered)**2)/(len(y)*np.sin(q))
    return dict(shape=shape,ppw=ppw,reflected_fraction=refl,absorbed_fraction=absorption,
                scattered_peak=float(np.max(abs(scattered))),cell_size_m=h)

def stack_reflection(delta,f,thickness,gap,count):
    """Complex slab amplitude and scattering-matrix composition; vacuum on both sides."""
    k=2*np.pi*f/c
    r=-delta/(2+delta)
    phase=k*thickness*(1+delta)
    den=1-r*r*np.exp(2j*phase)
    rs=-r*np.expm1(2j*phase)/den
    ts=(1-r*r)*np.exp(1j*phase)/den
    back=0j
    for _ in range(count):
        ret=back*np.exp(2j*k*gap)
        back=rs+ts*ts*ret/(1-rs*ret)
    return abs(back)**2

def projected_response(response,f,shape,ppw):
    """Keep independent physical and simulated contrasts at the engine boundary."""
    delta=response.delta_n_sim
    if delta.imag<0 or abs(delta)>.75:
        raise ValueError("require a passive scalar projection with |delta_n_sim| <= 0.75")
    return projected_device(delta*(2+delta),f,shape,ppw)
