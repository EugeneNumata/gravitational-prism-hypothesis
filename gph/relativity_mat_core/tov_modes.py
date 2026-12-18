"""Outgoing axial poles and exterior excitation of TOV backgrounds (M=1)."""
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import root
from scipy.special import wrightomega
from .tov import exterior


def logder(v,h,w,profile=False):
    """Numerov solution with y[0]=1 and y[-1]=0, derivative at zero."""
    a = h*h*(v-w*w)/12
    n = len(a)-2
    ab = np.zeros((3,n),dtype=complex)
    ab[0,1:] = 1-a[2:-1]
    ab[2,:-1] = 1-a[1:-2]
    ab[1] = -2-10*a[1:-1]
    rhs = np.zeros(n,dtype=complex)
    rhs[0] = a[0]-1
    u = solve_banded((1,1),ab,rhs,overwrite_ab=True,overwrite_b=True,check_finite=False)
    if profile:
        return np.r_[1.,u,0.]
    return (-25+48*u[0]-36*u[1]+16*u[2]-3*u[3])/(12*h)


class Channel:
    def __init__(self, star, ell, n=1200, angle=.72, extent=1.):
        self.star,self.ell=star,ell
        j = ell*(ell+1)
        h = star.potential(ell,n)
        self.dx = star.L/n
        x = np.arange(n,0,-1)*self.dx
        self.vi = np.r_[h(x)+j/x**2,0.]
        self.dz = self.dx*np.exp(1j*angle)
        length = extent*(12+240/(ell+.5))
        z = star.xs+self.dz*np.arange(int(length/self.dx)+1)
        if star.xs <= 0:
            raise ValueError('Exterior ray requires positive surface tortoise coordinate')
        r = 2*(1+wrightomega(z/2-1))
        self.vo = exterior(r,ell)
        self.well = star.well(ell)

    def inner(self,w):
        return logder(self.vi,-self.dx,w)

    def residual(self,w):
        return self.inner(w)-logder(self.vo,self.dz,w)

    def pole(self,seed):
        def pair(y):
            a=self.residual(complex(*y))
            return [a.real,a.imag]
        sol=root(pair,[seed.real,seed.imag],tol=2e-11)
        w=complex(*sol.x)
        if abs(self.residual(w))>2e-7 or w.real<=0 or w.imag>=0:
            raise ArithmeticError('unresolved pole')
        return w

def low_pole(ch):
    """Search the low-frequency branch near the interior minimum, not all poles."""
    low = np.sqrt(ch.well['floor'])
    for shift, damping in ((.06,.008),(.04,.05),(.09,.025),(.02,.001)):
        try:
            w = ch.pole(low+shift-1j*damping)
        except ArithmeticError:
            continue
        if -.02 < w.real-low < .125 and -w.imag < .2:
            return w
    raise ArithmeticError('no converged low branch')


def asymptotic(w,r,ell,order=18):
    """Outgoing exp(i w [x-x_port]) times its inverse-radius series."""
    j = ell*(ell+1)
    prev, term = 0., np.ones_like(w,dtype=complex)
    u, du = term.copy(), 0.
    for k in range(1,order+1):
        prev,term = term, (((k-1)*k-j)*term/r-2*(k-3)*(k+1)*prev/r**2)/(2j*w*k)
        u += term
        du -= k*term/r
    return u, 1j*w*u+(1-2/r)*du


def transfers(ch,w,port=120.,step=.008):
    """Propagate regular solutions out to an asymptotic matching radius, exp(-iwt).
    Match both field and derivative. No mirror. Normalize incident field to 1.
    """
    Z = np.array([ch.inner(float(f)).real for f in w])
    length = port-ch.star.xs
    n = int(np.ceil(length/step))
    h = length/n
    r = 2*(1+wrightomega((ch.star.xs+h*np.arange(n+1))/2-1))
    v = exterior(r,ch.ell)
    d1 = (-25*v[0]+48*v[1]-36*v[2]+16*v[3]-3*v[4])/(12*h)
    d2 = (35*v[0]-104*v[1]+114*v[2]-56*v[3]+11*v[4])/(12*h*h)
    k = h*h/12
    w2 = w*w
    g = v[0]-w2
    u = np.ones_like(w)
    y = 1+h*Z+h*h*g/2+h**3*(d1+g*Z)/6+h**4*(d2+2*d1*Z+g*g)/24
    last = []
    for i in range(1,n):
        if i >= n-4:
            last.append(y)
        u,y = y,((2+10*k*(v[i]-w2))*y-(1-k*(v[i-1]-w2))*u)/(1-k*(v[i+1]-w2))
    p = (25*y-48*last[-1]+36*last[-2]-16*last[-3]+3*last[-4])/(12*h)
    A,B = asymptotic(w,r[-1],ch.ell)
    incoming = (y*B-p*A)/(A.conj()*B-B.conj()*A)
    return 1/incoming, Z/incoming, incoming.conjugate()/incoming, y/incoming, p/incoming


def packet(ch,pole,T=600.,detune=0.,port=120.,step=.008,periods=34,side=18,volume=False):
    """Complex sin^4 pulse, i.e. the energy sum of both real quadratures.
    Return energy from surface flux and net flux at the injection port.
    """
    from scipy.integrate import cumulative_trapezoid
    tau = -.5/pole.imag
    omega = pole.real + detune
    dt = .5   # demodulated envelopes only, carrier derivative included exactly
    N = int(np.ceil(max(4096.,T+1600.+periods*tau)/dt))
    time = dt*np.arange(N)
    env = np.sin(np.pi*np.minimum(time/T,1.))**4*(time<T)
    freq = omega+2*np.pi*np.fft.fftfreq(N,dt)
    mask = abs(freq-omega)<=side*2*np.pi/T
    if np.min(freq[mask])<=0:
        raise ValueError('extend duration for this carrier')
    w = freq[mask]
    a = np.fft.ifft(env)[mask]
    F,D,S,Y,P = transfers(ch,w,port,step)
    def series(k):
        buf = np.zeros(N,dtype=complex)
        buf[mask] = a*k
        return np.fft.fft(buf)
    def integral(x):
        return cumulative_trapezoid(x,dx=dt,initial=0)
    inc = abs(series(-1j*w))**2
    out = abs(series(-1j*w*S))**2
    total = dt*sum(inc)
    internal = integral((series(-1j*w*F)*series(D).conj()).real)/total
    net = integral((series(-1j*w*Y)*series(P).conj()).real)/total
    clock = time-T-(port-30.)
    def at(t,y):
        return float(np.interp(t,clock,y))
    e100,e300 = at(100,internal),at(300,internal)
    fit = (clock>=100)&(clock<=300)
    fit_tau = None
    if min(internal[fit])>1e-8 and e300<e100:
        fit_tau = -1/np.polyfit(clock[fit],np.log(internal[fit]),1)[0]
    data = dict(T=T,offset=detune,port=port,step=step,periods=periods,side=side,
                bins=len(a),period=N*dt,incident=total,peak_in=max(internal),
                E100=e100,E300=e300,E1000=at(1000,internal),
                net100=at(100,net),tau_fit=fit_tau,final_flux_error=abs(net[-1]),
                min_shell=min(net-internal),min_energy=min(internal),
                pre_echo=max(abs(internal[time>=time[-1]-100.])),
                reflected=dt*sum(out)/total)
    if volume:
        # Independent check of the integrated surface current by direct
        # quadrature of kinetic, gradient and potential energy at two times.
        t = np.array([100.,300.])+T+port-30.
        basis = np.zeros((4,len(ch.vi)),complex)
        for f,weight in zip(w,a*F):
            u = logder(ch.vi,-ch.dx,float(f),profile=True)
            z = weight*np.exp(-1j*(f-omega)*t)
            basis += np.r_[z,-1j*f*z][:,None]*u
        d = np.gradient(basis[:2],ch.dx,axis=1,edge_order=2)
        density = abs(basis[2:])**2+abs(d)**2+ch.vi*abs(basis[:2])**2
        data['volume100'],data['volume300'] = .5*np.trapz(density,dx=ch.dx,axis=1)/total
    else:
        data['volume100'],data['volume300'] = None,None
    take = (clock>=-T)&(clock<=1200.)&(np.arange(N)%4==0)
    return data, np.column_stack((clock[take],internal[take],net[take]))


def shooting_check(star,ell,seed):
    """Independent ODE integration on a complex areal-radius ray."""
    from scipy.integrate import solve_ivp
    from .axial import complex_zero
    h = star.potential(ell,4096)
    j = ell*(ell+1)
    direction = np.exp(.87j)
    def residual(w):
        def interior(x,y):
            return y[1],(j/x**2+h(x)-w*w)*y[0]
        def outside(s,y):
            r = 1/star.C+s*direction
            f = 1-2/r
            return direction/f*np.array([y[1],(exterior(r,ell)-w*w)*y[0]])
        eps=.008
        kwargs = dict(method='DOP853',rtol=3e-10,atol=1e-13)
        inside = solve_ivp(interior,(eps,star.L),[eps/(ell+1)+0j,1.],**kwargs)
        out = solve_ivp(outside,(15+150/(ell+.5),0.),[1.+0j,1j*w],**kwargs)
        if not (inside.success and out.success):
            raise ArithmeticError('ODE integration failed')
        return inside.y[1,-1]/inside.y[0,-1]-out.y[1,-1]/out.y[0,-1]
    return complex_zero(residual,seed)
