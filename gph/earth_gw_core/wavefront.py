"""Phase V. Positive, axisymmetric lenses in the convention of Phase IV.
The only dimensionful quantities here are lengths and frequencies in SI.
"""
import numpy as np
from scipy.special import jv, loggamma
from .lensing import gauss, panels, radial, hop, disk


def point(w, y):
    """Complex point field, no minimum-delay subtraction. Small-argument 1F1."""
    z = .5j*w*np.asarray(y)**2
    if w <= 0 or np.max(abs(z)) > 1:
        raise ValueError('Expected w > 0 and w*y²/2 <= 1')
    b = -.5j*w
    term = np.ones_like(z, dtype=complex)
    value = term.copy()
    for k in range(1,100):
        term *= (k-1-b)*z/k**2
        value += term
        if np.max(abs(term)) < 1e-18:
            break
    else:
        raise ArithmeticError('hypergeometric series')
    return np.exp(loggamma(1+b)-b*np.log(b))*value


def bound(w, outer, inner=0.):
    """Upper bound on |F - F_point| for a uniform lens annulus."""
    return w*w*(outer**2+inner**2)/8


def correction(w, y, a, b=0., level=0):
    """Subtract the point analytically outside a. No large-radius truncation.
    The integrable logarithm at zero is resolved using r=a*exp(-s).
    """
    y = np.asarray(y)
    end = 22+3*level
    edges = np.linspace(0.,end,1+int(np.ceil(end*max(1.,w/10))))
    if b:
        edges = np.unique(np.r_[edges,np.log(a/b)])
    s, ds = panels(edges,14+6*level)
    r = a*np.exp(-s)
    log = np.log(r)
    diff = np.expm1(-1j*w*(disk(r,a,b)-log))
    area = ds*r*r*np.exp(1j*w*(.5*r*r-log))*diff
    return -1j*w*np.exp(.5j*w*y*y)*(jv(0,w*np.outer(y,r))@area)


def aperture(radius, offset=0., n=12):
    x, weights = gauss(n)
    r = radius*np.sqrt((x+1)/2)
    if offset == 0:
        return r, weights/2
    phi = 2*np.pi*np.arange(2*n)/(2*n)
    y = abs(offset+r[:,None]*np.exp(1j*phi))
    return y.ravel(), np.repeat(weights/(4*n),2*n)


def stack_fields(w, y, radii, offset=0., level=0, extent=7., max_mode=10,
                 return_pupil=False):
    """Five planes. Return azimuth-averaged intensity, vacuum as last column.
    r and y are in lens and reduced observation coordinates respectively.
    """
    dz, end = .45, 1.10
    radii = np.asarray(radii)
    breaks = np.unique(np.r_[1.,radii,.72*radii])
    r, area = radial(w,level,extent,spacing=dz,breaks=breaks)
    screens = np.column_stack([disk(r,a,.72*a) for a in radii]+[np.zeros_like(r)])
    factors = np.exp(-1j*w*screens/5)
    chirp = np.exp(.5j*w*r*r/end)
    result = np.zeros((len(y),factors.shape[1]))
    for m in range(max_mode+1 if offset else 1):
        start = chirp*jv(m,2*w*offset*r/end)/end
        fields = factors*start[:,None]
        kernel = hop(w,dz,r,area,m)
        for _ in range(4):
            fields = factors*(kernel@fields)
        exit_wave = fields*chirp[:,None]
        last = jv(m,2*w/end*np.outer(y,r))
        amp = -4j*w/end*np.exp(1j*w*y*y*(2/end-.5))[:,None]*(last@(area[:,None]*exit_wave))
        result += (1 if m==0 else 2)*abs(amp)**2
    if return_pupil:
        if offset:
            raise ValueError('on-axis diagnostic only')
        inside = r.real < 1.
        return amp, r[inside].real, area[inside].real, exit_wave[inside]
    return result


def coherence(values, weight):
    """Magnitude of the pupil sum divided by the sum of its magnitudes."""
    return abs(weight@values)/(weight@abs(values))


def shell_geometry(outer_m, inner_m, thickness_m, mass_kg, count):
    projected = np.pi*(outer_m**2-inner_m**2)
    skin = count*(2*projected+2*np.pi*(outer_m+inner_m)*thickness_m)
    return dict(surface_m2=skin, projected_union_m2=projected,
                summed_faces_one_side_m2=count*projected,
                sigma_total_kg_m2=mass_kg/projected,
                density_kg_m3=mass_kg/(count*projected*thickness_m))

