"""Static self-bound perfect fluids. G=c=epsilon_surface=1; wave units M."""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from .axial import tortoise

PI = np.pi


@dataclass(frozen=True)
class EOS:
    s: float
    b: float = 0.

    def __post_init__(self):
        if not 0 < self.s <= 1 or not 0 <= self.b < np.inf:
            raise ValueError('Require 0 < s <= 1 and nonnegative b')

    def epsilon(self, p):
        return 1 + p/self.s + self.b*p/(1+p)

    def cs2(self, p):
        return 1/(1/self.s + self.b/(1+p)**2)


class Star:
    def __init__(self, eos, pc, tol=1e-10):
        if not 0 < pc <= 10:
            raise ValueError('central pressure outside integration range')
        self.eos, self.pc = eos, pc
        r0 = 1e-7
        ec = eos.epsilon(pc)
        def rhs(r, y):
            m, p, nu, _ = y
            f = 1-2*m/r
            if f <= 0:
                raise ValueError('trapped surface')
            e = eos.epsilon(p)
            a = (m+4*PI*r**3*p)/(r*r*f)
            return [4*PI*r*r*e, -(e+p)*a, a, np.exp(-nu)/np.sqrt(f)]
        def surface(r, y):
            return y[1]
        surface.terminal = True
        surface.direction = -1
        dnu = 2*PI*(pc+ec/3)*r0**2
        init = [4*PI*ec*r0**3/3, pc-(pc+ec)*dnu, dnu, r0]
        sol = solve_ivp(rhs, (r0,1.), init, method='DOP853', dense_output=True,
                        events=surface, rtol=tol, atol=tol*1e-3, max_step=.006)
        if not sol.success or not sol.t_events[0].size:
            raise ArithmeticError('surface not located')
        self.sol = sol.sol
        self.R = sol.t[-1]
        self.M, _, nu, x = sol.y[:, -1]
        self.C = self.M/self.R
        self.lapse0 = np.sqrt(1-2*self.C)*np.exp(-nu)
        self.L = x/(self.M*self.lapse0)
        self.xs = tortoise(1/self.C)

    def profile(self, z):
        # z=r/R. Use the center expansion instead of extrapolating the ODE.
        r = np.asarray(z)*self.R
        if np.any((r<0) | (r>self.R)):
            raise ValueError('outside star')
        m, p, nu, x = self.sol(np.maximum(r,1e-7))
        small = r < 1e-7
        m = np.where(small, 4*PI*self.eos.epsilon(self.pc)*r**3/3, m)
        p = np.where(small,self.pc,np.maximum(0.,p))
        x = np.where(small,r,x)
        lapse = np.exp(np.where(small,0.,nu))*self.lapse0
        return m, p, self.eos.epsilon(p), lapse, x/(self.M*self.lapse0)

    def radial(self, n=512):
        """Lowest (M Omega)^2. Flux form for zeta=r^2 exp(-nu) xi.
        Fixed zeta(0)=0, free surface P zeta'=0; mid-edge stiffness.
        """
        h = self.R/n
        z = np.arange(1,n+1)/n
        def terms(u):
            r = self.R*u
            m,p,e,a,_ = self.profile(u)
            B = 1/np.sqrt(1-2*m/r)
            g = (m+4*PI*r**3*p)*B**2/r**2
            k = B*a**3*(e+p)/r**2
            return (k*self.eos.cs2(p),
                    k*(g*g+4*g/r-8*PI*p*B*B),
                    B**3*a*(e+p)/r**2)
        stiff = terms(z-.5/n)[0]/h**2
        _, q, weight = terms(z)
        q[-1] *= .5
        weight[-1] *= .5
        diag = (stiff+np.r_[stiff[1:],0.]-q)/weight
        off = -stiff[1:]/np.sqrt(weight[1:]*weight[:-1])
        return self.M**2*eigh_tridiagonal(diag,off,eigvals_only=True,
                                         select='i',select_range=(0,0))[0]

    def checks(self, n=512):
        z = np.linspace(0,1,2049)
        m,p,e,a,_ = self.profile(z)
        cs = self.eos.cs2(p)
        f = 1-2*m[1:]/(z[1:]*self.R)
        w1,w2 = self.radial(n//2),self.radial(n)
        positive = bool(min(e)>=0 and min(p)>=0)
        dec = bool(min(e-p)>=0)
        causal = bool(min(cs)>0 and max(cs)<=1)
        static = bool(min(f)>0 and min(a)>0 and self.C<.5)
        stable = bool(min(w1,w2)>2*abs(w2-w1))
        return dict(positive=positive,dec=dec,causal=causal,static=static,
                    stable=stable,ok=positive and dec and causal and static and stable,
                    min_f=min(f),max_p_e=max(p/e),max_cs2=max(cs),radial2=w2,
                    radial_change=abs(w2-w1))

    def potential(self, ell, n=2048):
        """Interpolate the regular remainder of V-Lambda/x_centered^2."""
        if ell < 2 or int(ell) != ell:
            raise ValueError('axial radiation requires integer ell >= 2')
        z = np.arange(1,n+1)/n
        m,p,e,a,x = self.profile(z)
        r = self.R*z
        j = ell*(ell+1)
        v = self.M**2*a*a*(j/r**2-6*m/r**3+4*PI*(e-p))
        h = v-j/x**2
        return CubicSpline(np.r_[0.,x],np.r_[(4*h[0]-h[1])/3,h])

    def well(self, ell):
        j = ell*(ell+1)
        h = self.potential(ell,1024)
        def v(x):
            return h(x)+j/x**2
        low = minimize_scalar(v,bounds=(1e-4,self.L),method='bounded')
        floor = min(v(self.L),low.fun)
        peak_r = (3*j+9+np.sqrt((3*j+9)**2-96*j))/(2*j)
        peak = exterior(peak_r,ell) if peak_r>1/self.C else None
        return dict(ell=ell,floor=floor,peak=peak,
                    gap=peak-floor if peak is not None else None,
                    surface_in=v(self.L),surface_out=exterior(1/self.C,ell))


def exterior(r,ell):
    return (1-2/r)*(ell*(ell+1)/r**2-6/r**3)
