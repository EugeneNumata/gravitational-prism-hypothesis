"""Periodic 2D, lossless/Lorentz ADE scalar fields. D=E+P, Dtt=c² ∆E."""
import numpy as np
from gph.common.constants import c

def lorentz_n2(omega,w0,wp,gamma):
    return 1+wp**2/(w0**2-omega**2-1j*omega*gamma)

def advance(E,P,Pold,Dold,dt,h,w0,wp,gamma):
    if not 0<c*dt/h<=1/np.sqrt(2) or dt*np.max(np.hypot(w0,wp))>=2:
        raise ValueError("time step exceeds wave or oscillator bound")
    lap=sum(np.roll(E,s,axis=a)-E for s in (-1,1) for a in (0,1))
    Pnew=(2*P-(1-gamma*dt/2)*Pold+dt**2*(wp**2*E-w0**2*P))/(1+gamma*dt/2)
    D=E+P
    Dnew=2*D-Dold+(c*dt/h)**2*lap
    return Dnew-Pnew,Pnew,P,D

def check_mode(ppw=32,cycles=6):
    # Analytic lower polariton, k² c² = ω² ε(ω).
    L=c/100; k=2*np.pi/L; w0=2*np.pi*180; wp=2*np.pi*65
    b=w0**2+wp**2+(k*c)**2
    w=np.sqrt((b-np.sqrt(b*b-4*(k*c*w0)**2))/2)
    h=L/ppw; dt=.32*h/c
    E=np.broadcast_to(np.exp(1j*k*np.arange(ppw)[:,None]*h),(ppw,8)).copy()
    P=(lorentz_n2(w,w0,wp,0)-1)*E
    state=(E,P,P*np.exp(1j*w*dt),(E+P)*np.exp(1j*w*dt))
    phase=[]
    for _ in range(int(cycles*2*np.pi/(w*dt))):
        phase.append(np.angle(state[0][0,0]))
        state=advance(*state,dt,h,w0,wp,0.)
    fitted=-np.polyfit(np.arange(len(phase))*dt,np.unwrap(phase),1)[0]
    return dict(ppw=ppw,analytic_Hz=w/(2*np.pi),numerical_Hz=fitted/(2*np.pi),relative_error=abs(fitted/w-1))
