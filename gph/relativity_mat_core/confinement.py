"""O01. Dimensionless axial l=2 diagnostics. Only the unmodified profile is GR."""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar
from . import axial as ax
from .axial_time import grid, energy

PEAK_R = (9 + np.sqrt(17.0)) / 4
PEAK_X = ax.tortoise(PEAK_R)
TOP = ax.exterior(PEAK_X)


def geometry(R):
    p = ax.star(R)
    L = p[-1]
    xs = ax.tortoise(R)
    low = minimize_scalar(ax.interior, args=(p,), bounds=(1e-6, L),
                          method='bounded', options={'xatol': 1e-10})
    xm = min((low.x, L), key=lambda u: ax.interior(u, p))
    a = p[0]
    return dict(R=R, compactness=1/R, pc_over_e=(1-a)/(3*a-1),
                center=xs-L, surface=xs, length=L, minimum_x=xs-L+xm,
                floor=ax.interior(xm, p), inner_face=ax.interior(L, p),
                outer_face=ax.exterior(xs), peak=TOP if R < PEAK_R else None,
                gap=TOP-ax.interior(xm, p) if R < PEAK_R else None)


def crossings(R, w):
    """Classical turning points at real carrier w. Preserve the surface jump."""
    g = geometry(R)
    y = w*w
    if not (w > 0 and R < PEAK_R and g['floor'] < y < TOP
            and g['outer_face'] < y):
        raise ValueError('Expected a well and two distinct exterior turning points')
    p = ax.star(R)
    def inside(t):
        return ax.interior(t, p)-y
    def outside(x):
        return ax.exterior(x)-y
    bottom = g['minimum_x']-g['center']
    left = brentq(inside, 1e-6, bottom)
    right = p[-1]
    extra = 0.
    if g['inner_face'] > y:
        right = brentq(inside, bottom, p[-1])
        extra = quad(lambda t: np.sqrt(max(0., inside(t))), right, p[-1])[0]
    b = brentq(outside, g['surface'], PEAK_X)
    c = brentq(outside, PEAK_X, ax.tortoise(max(20., 4/w)))
    action = quad(lambda x: np.sqrt(max(0., outside(x))), b, c)[0]
    return dict(level=y, inner=left+g['center'], inner_end=right+g['center'],
                surface_shoulder=extra, outer_in=b, outer_out=c,
                outer_width=c-b, outer_action=action, interior_allowed=right-left)


def edited_mode(seed, R, fraction, smooth=0., tol=2e-9):
    """Pole continuation. fraction=1 recovers GR. Other profiles are diagnostics.

    Reduce only the part of the exterior hump above its surface value.
    Optional inner taper joins V(R+) continuously without altering the exterior.
    """
    if not (0 <= fraction <= 1 and R < PEAK_R and 0 <= smooth < ax.star(R)[-1]):
        raise ValueError('Unsupported test shape')
    xs = ax.tortoise(R)
    v0 = ax.exterior(xs)
    edge = brentq(lambda r: ax.exterior(ax.tortoise(r))-v0, PEAK_R, 100.)
    end = ax.tortoise(edge)
    p = ax.star(R)
    L = p[-1]

    def propagate(w, fn, a, b, init):
        sol = solve_ivp(lambda x,u: [u[1], (fn(x)-w*w)*u[0]], (a,b), init,
                        method='DOP853', rtol=tol, atol=tol*1e-3)
        if not sol.success:
            raise ArithmeticError(sol.message)
        return sol.y[:, -1]

    def residual(w):
        Z = ax.outgoing(w, edge, tol)
        out, dout = propagate(w, lambda x: v0+fraction*(ax.exterior(x)-v0),
                              end, xs, [1.+0j, Z])
        if smooth:
            def tapered(t):
                u = (L-t)/smooth
                return v0+(ax.interior(t,p)-v0)*u*u*(3-2*u)
            eps = .002
            z = propagate(w, lambda t: ax.interior(t,p), eps, L-smooth, [eps/3+0j, 1.])
            u, du = propagate(w, tapered, L-smooth, L, z)
        else:
            u, du = ax.regular(w,R,tol)
        return (du*out-u*dout)/(max(abs(u),abs(du))*max(abs(out),abs(dout)))
    result = ax.complex_zero(residual, seed)
    if result.imag >= 0:
        raise ArithmeticError('Expected a damped mode')
    return result


def localize(w, R=2.26, dx=.1, padding=110., window=(100.,300.)):
    """Replay Phase VI packet and spatially resolve the half-step invariant.

    Equal shares for internal edges. The regular center contributes a whole
    first edge. Surface falls between two nodes. Keep the first exterior
    shells to distinguish the material surface from the barrier peak.
    """
    x,V,_,H,n,dx = grid('star', dx, 670.+padding, padding, R)
    dt = .45*dx
    stop = 670.-(x[H]+dx/2)
    def packet(z):
        a = (z-70.)/600.
        return (np.sin(np.pi*np.clip(a,0.,1.))**4*np.cos(w*(z-370.))
                *((a>0)&(a<1)))
    u, old = packet(x), packet(x-dt)
    new = np.zeros_like(u)
    norm = energy(old,u,dx,dt,V,1,len(x)-2)
    coeff = 2-2*.45**2-dt**2*V[1:-1]
    factor = (.45-1)/(.45+1)
    samples = 0
    weight = np.zeros(H)
    flux = 0.
    errors, times, saved = [], [], []
    for i in range(int(np.ceil((stop+window[1]+dt)/dt))):
        new[1:-1] = coeff*u[1:-1]+.45**2*(u[:-2]+u[2:])-old[1:-1]
        new[-1] = u[-2]+factor*(new[-2]-u[-1])
        flux -= ((new[n]+new[n+1]-old[n]-old[n+1])*(u[n+1]-u[n])
                 /(4*dx*norm))
        t = (i+.5)*dt-stop
        if t >= window[0]-dt:
            edge = np.diff(new[:H+2])*np.diff(u[:H+2])/dx
            a,b = u[1:H+1],new[1:H+1]
            cell = dx*(((b-a)/dt)**2+V[1:H+1]*a*b)+.5*(edge[:-1]+edge[1:])
            cell[0] += .5*edge[0]
            cell *= .5/norm
            interior = cell[:n].sum()
            errors.append(abs(interior+flux))
            times.append(t)
            saved.append(interior)
            if window[0] <= t <= window[1]:
                samples += 1
                weight += cell
        old,u,new = u,new,old
    return x[1:H+1], weight/samples, dict(dx=dx, padding=padding,
        E100=np.interp(window[0],times,saved), E300=np.interp(window[1],times,saved),
        mean_inside=weight[:n].sum()/samples, max_balance=max(errors))
