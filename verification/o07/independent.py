"""Independent pressure-domain TOV, variational radial modes, spectral axial waves.
This module deliberately has no GPH imports, archive access or fitted frequencies.
"""
from functools import lru_cache
import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline
from scipy.linalg import eigvals, eigvalsh
from scipy.special import roots_legendre
from scipy.optimize import minimize_scalar


@lru_cache(None)
def quadrature(n):
    t,w = roots_legendre(n)
    return (1+t)/2, w/2


class Fluid:
    def __init__(self, s,b,central):
        self.s,self.b,self.central = s,b,central
        if not (0<s<=1 and b>=0 and central>0):
            raise ValueError('EOS or central pressure outside validation domain')
        # Independent coordinate q=pc-p. Evolve r^2, mean density and lapse.
        ec = self.rho(central)
        mean0 = 4*np.pi*ec/3
        def derivative(q,Y):
            y,v,nu = Y
            p = central-q
            e = self.rho(p)
            dy = 2*(1-2*v*y)/((e+p)*(v+4*np.pi*p))
            return dy, (4*np.pi*e-3*v)*dy/(2*y), 1/(e+p)
        q0 = 1e-8*central
        init = [2*q0/((ec+central)*(mean0+4*np.pi*central)),
                mean0-4*np.pi*q0*(1/s+b/(1+central)**2)/5,q0/(ec+central)]
        sol = solve_ivp(derivative,(q0,central),init,method='RK45',rtol=2e-11,
                        atol=3e-14,dense_output=True)
        if not sol.success:
            raise ArithmeticError(sol.message)
        q = np.linspace(0,central,2049)
        y,v,nu = sol.sol(q[1:])
        self.R = np.sqrt(y[-1])
        self.C = y[-1]*v[-1]
        self.M = self.C*self.R
        fields = np.column_stack((central-q,np.r_[mean0,v],np.r_[0.,nu]-nu[-1]))
        self.profile = make_interp_spline(np.r_[0.,y/y[-1]],fields,k=5)

    def rho(self,p):
        return 1+p/self.s+self.b*(1-1/(1+p))

    def state(self,z):
        p,v,nu = self.profile(z*z).T
        return p,self.rho(p),v,np.sqrt(1-2*self.C)*np.exp(nu),1-2*v*(z*self.R)**2

    def radial(self,n=16):
        # Rayleigh-Ritz weak form. The free-end condition is natural.
        z,wt = quadrature(120)
        r = z*self.R
        p,e,v,a,f = self.state(z)
        g = (v+4*np.pi*p)*r/f
        k = (e+p)*a**3/(r*r*np.sqrt(f))
        t = 2*z*z-1
        pol = legvander(t,n-1)
        dpol = (np.roll(pol,1,axis=1)-t[:,None]*pol)*np.arange(n)/(1-t[:,None]**2)
        basis = z[:,None]**3*pol
        db = (3*z[:,None]**2*pol+4*z[:,None]**4*dpol)/self.R
        def gram(u,weight):
            return u.T@((wt*weight)[:,None]*u)
        A = gram(db,k/(1/self.s+self.b/(1+p)**2))
        A -= gram(basis,k*(4*g/r+g*g-8*np.pi*p/f))
        B = gram(basis,k/(a*a*f))
        return eigvalsh(A,B)[0]*self.M**2

    def V(self,z,l):
        p,e,v,a,_ = self.state(z)
        return a*a*(l*(l+1)*self.C**2/z**2 + self.M**2*(4*np.pi*(e-p)-6*v))

    def gap(self,l):
        # Minimize on areal radius, checking the surface and every numerical basin.
        z = np.linspace(1e-4,1,1001)
        v = self.V(z,l)
        candidates = [v[-1]]
        for i in np.flatnonzero((v[1:-1]<=v[:-2]) & (v[1:-1]<v[2:]))+1:
            candidates.append(minimize_scalar(lambda x:self.V(x,l),bounds=(z[i-1],z[i+1]),
                                              method='bounded',options={'xatol':1e-12}).fun)
        def outside(u):
            return (1-2*u)*u*u*(l*(l+1)-6*u)
        peak = minimize_scalar(lambda u:-outside(u),bounds=(0,.45),method='bounded',
                               options={'xatol':1e-12})
        return float(min(candidates)), -peak.fun if peak.x < self.C else None


@lru_cache(None)
def lobatto(n):
    # Points on [0,1], from the center to the surface or infinity to surface.
    j = np.arange(n+1)
    x = (1-np.cos(np.pi*j/n))/2
    b = (-1.)**j
    b[[0,-1]] *= .5
    D = (b[None,:]/b[:,None])/(x[:,None]-x[None,:]+np.eye(n+1))
    D -= np.diag(D.sum(axis=1))
    return x,D


class Spectrum:
    def __init__(self,t,l,n=48,k=40):
        self.n,self.k = n,k
        self.t,self.l = t,l
        z,D = lobatto(n)
        _,_,_,a,f = t.state(z)
        self.g = t.C*a*np.sqrt(f)
        self.dx = self.g[:,None]*D
        self.v = np.r_[0.,t.V(z[1:],l)]
        self.inside = self.dx@self.dx-np.diag(self.v)
        # Exterior compactification u=M/r, remove exp(i omega x).
        q,E = lobatto(k)
        u = q*t.C
        E = E/t.C
        self.ext = ((1-2*u)*u**2)[:,None]*(E@E)+(2*u-6*u*u)[:,None]*E
        self.ext -= np.diag(l*(l+1)-6*u)
        self.linear = 2*E
        self.edge = -t.C**2*(1-2*t.C)*E[-1]

    def spectrum(self):
        # Unknowns: interior nodes 1..n, exterior 0..k, time derivatives
        # at 1..n-1. QZ solves the complete pencil for lambda=-i omega.
        n,k = self.n,self.k
        N = 2*n+k
        A,B = np.zeros((N,N)),np.zeros((N,N))
        ext = slice(n,n+k+1)
        vel = slice(n+k+1,N)
        A[:n-1,:n] = self.inside[1:n,1:]
        B[:n-1,vel] = np.eye(n-1)
        A[vel,vel] = np.eye(n-1)
        B[vel,:n-1] = np.eye(n-1)
        A[n:n+k,ext] = self.ext[:-1]
        B[n:n+k,ext] = -self.linear[:-1]
        A[n-1,n-1],A[n-1,n+k] = 1.,-1.
        A[n+k,:n] = self.dx[-1,1:]
        A[n+k,ext] = -self.edge
        B[n+k,n+k] = -1.
        eig = eigvals(A,B,check_finite=False)
        w = 1j*eig[np.isfinite(eig)]
        return w[(w.real>.05)&(w.imag<0)&(w.imag>-.25)]

    def lowest(self):
        a = self.spectrum()
        if not len(a):
            raise ArithmeticError('empty spectrum')
        return a[np.argmin(a.real)]

    def interior_wave(self,w):
        """Scattering solution with unit incoming wave at infinity.
        Exterior F(0)=1, interior normalized by its surface value, then
        match the conserved Wronskian. No finite-radius wave expansion.
        """
        n,k = self.n,self.k
        L = self.ext[None,:-1,:]-1j*w[:,None,None]*self.linear[None,:-1,:]
        F = np.linalg.solve(L[:,:,1:],-L[:,:,:1])[:,:,0]
        F = np.column_stack((np.ones(len(w)),F))
        B = (self.inside[None,1:n,1:n]+w[:,None,None]**2*np.eye(n-1))
        b = np.broadcast_to(-self.inside[1:n,n,None],(len(w),n-1,1))
        y = np.linalg.solve(B,b)[:,:,0]
        y = np.column_stack((np.zeros(len(w)),y,np.ones(len(w))))
        denom = F@self.edge + F[:,-1]*(1j*w-y@self.dx[-1])
        xs = 1/self.t.C+2*np.log(.5/self.t.C-1)
        amplitude = 2j*w*np.exp(-1j*w*xs)/denom
        return amplitude[:,None]*y

    def pulse(self,carrier,T=600.,times=(100.,300.,1000.),order=12,side=16,resonance=None):
        """Direct nonperiodic Fourier integral of the exact sine^4 window.
        Complex analytic drive, including positive and negative sidebands.
        Gauss integration over y=(omega-carrier) T/(2 pi).
        """
        y0,wt = quadrature(order)
        cuts = np.r_[0.,.01,.03,.1,.3,np.arange(1,side+1)]
        cuts = np.r_[-cuts[:0:-1],cuts]
        if resonance is not None:
            center=(resonance-carrier)*T/(2*np.pi)
            extra=center+np.array([-1.,-.3,-.1,-.03,-.01,0,.01,.03,.1,.3,1.])
            cuts=np.unique(np.r_[cuts,extra[abs(extra)<side]])
        y = (cuts[:-1,None]+np.diff(cuts)[:,None]*y0).ravel()
        weights = (np.diff(cuts)[:,None]*wt).ravel()
        omega = carrier+2*np.pi*y/T
        if np.min(omega)<=0:
            raise ValueError('frequency band reaches zero')
        window = sum(c*np.sinc(y-offset) for offset,c in
                     zip(range(-2,3),[1/16,1/4,3/8,1/4,1/16]))
        flow = np.zeros((len(times),self.n+1),complex)
        rate = flow.copy()
        for group in np.array_split(np.arange(len(y)),int(np.ceil(len(y)/48))):
            w = omega[group]
            shape = self.interior_wave(w)
            phase = np.exp(-1j*np.outer(np.array(times)+T/2-30,w-carrier))
            coef = phase*(weights[group]*window[group])
            flow += coef@shape
            rate += (-1j*coef*w)@shape
        # Clenshaw-Curtis weights (interpolate Legendre polynomials).
        z,_ = lobatto(self.n)
        weights = np.linalg.solve(legvander(2*z-1,self.n).T,np.eye(self.n+1)[0])
        energy = .5*(abs(rate)**2+abs(flow@self.dx.T)**2+abs(flow)**2*self.v)
        total = T*35*carrier**2/128+5*np.pi**2/(8*T)
        return (energy@(weights/self.g))/total
