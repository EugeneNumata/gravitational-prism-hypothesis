"""Odd-parity l=2 metric perturbations in G=c=M=1, time dependence exp(-i omega t).

Interior Schwarzschild solution (incompressible fluid), exterior Regge-Wheeler
potential. All energies are those of the reduced master equation.
"""
import numpy as np
from scipy.special import wrightomega
from scipy.integrate import solve_ivp
from scipy.optimize import root, brentq
from gph.common.constants import SOLAR_MASS_TIME_S


def tortoise(r):
    return r+2*np.log(r/2-1)


def exterior(x):
    r = 2*(1+wrightomega(x/2-1))
    return (1-2/r)*(6/r**2-6/r**3)


def star(R):
    if R<=2.25:
        raise ValueError('R/M must exceed the Buchdahl limit')
    a = np.sqrt(1-2/R)
    b = np.sqrt(2/R**3)
    k = np.sqrt((3*a+1)/(3*a-1))
    scale = 4/(b*np.sqrt(9*a*a-1))
    length = scale*np.arctan(k*np.tan(.5*np.arcsin(R*b)))
    return a,b,k,scale,length


def interior(x, params):
    a,b,k,scale,_ = params
    theta = 2*np.arctan(np.tan(x/scale)/k)
    u = np.cos(theta)
    r = np.sin(theta)/b
    lapse = (3*a-u)/2
    pressure_over_density = (u-a)/(3*a-u)
    return lapse**2*(6/r**2-3*b*b + 1.5*b*b*(1-pressure_over_density))


def bh_fraction(omega, terms=160):
    """Schwarzschild, Leaver three-term recurrence, 2M units inside recurrence."""
    z = 2j*omega
    tail = 0j
    for n in range(terms,-1,-1):
        alpha = (n+1)*(n+1-2*z)
        beta = -2*n*n+(8*z-2)*n-8*z*z+4*z-3
        gamma_next = (n+1-2*z)**2-4
        tail = beta-alpha*gamma_next/tail if n<terms else beta
    return tail


def complex_zero(fn, seed):
    def residual(pair):
        val=fn(complex(*pair))
        return [val.real,val.imag]
    sol=root(residual,[seed.real,seed.imag],tol=1e-11)
    if not sol.success or np.linalg.norm(sol.fun)>1e-7:
        raise ArithmeticError(str(sol))
    return complex(*sol.x)


def regular(w, R, tol, with_energy=False):
    """Integrate regular center solution psi ~ x³; normalization arbitrary."""
    params = star(R)
    eps = .002
    def rhs(x,y):
        v = interior(x,params)
        z,p = y[:2]
        out = [p,(v-w*w)*z]
        if with_energy:
            out.append(abs(p)**2+(v+w.real**2)*abs(z)**2)
        return out
    init=[complex(eps/3),1.+0j]+([0j] if with_energy else [])
    sol=solve_ivp(rhs,(eps,params[-1]),init,method='DOP853',rtol=tol,atol=tol*1e-3)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y[:,-1]


def outgoing(w,R,tol,angle=1.0,length=180.):
    """Integrate from a complex radial ray; outgoing wave decreases on this ray.
    u=exp(-i omega r*) psi. An overall complex constant cancels in the matching.
    """
    direction = np.exp(1j*angle)
    def rhs(s,y):
        r = R+s*direction
        f = 1-2/r
        u,v = y
        return direction*np.array([v/f,(6/r**2-6/r**3)*u-2j*w*v/f])
    sol=solve_ivp(rhs,(length,0.),[1.+0j,0j],method='DOP853',rtol=tol,atol=tol*1e-3)
    if not sol.success:
        raise ArithmeticError(sol.message)
    u,v=sol.y[:,-1]
    return 1j*w+v/u


def mode(seed,R=2.26,tol=2e-10,angle=1.,length=180.):
    def match(w):
        z,p=regular(w,R,tol)
        return (p-outgoing(w,R,tol,angle,length)*z)/max(abs(z),abs(p))
    return complex_zero(match,seed)


def dwell(w,R=2.26):
    """Cycle-averaged interior master energy divided by incident power at infinity.
    Normalize the outgoing solution to 1 at R. Its conserved current is Im Z.
    """
    z,p,integral=regular(w,R,2e-9,True)
    Z=outgoing(w,R,2e-9)
    incoming_sq=abs(p-Z*z)**2/(4*w*Z.imag)
    return integral.real/(2*w*w*incoming_sq)


def dimensions(omega,mass_solar):
    unit=mass_solar*SOLAR_MASS_TIME_S
    return dict(frequency_hz=omega.real/(2*np.pi*unit),energy_time_s=-unit/(2*omega.imag),
                amplitude_time_s=-unit/omega.imag,Q=-omega.real/(2*omega.imag))


def width(peak, gamma, response):
    half=response(peak)/2
    lo=brentq(lambda w:response(w)-half,peak-3*gamma,peak)
    hi=brentq(lambda w:response(w)-half,peak,peak+3*gamma)
    return lo,hi
