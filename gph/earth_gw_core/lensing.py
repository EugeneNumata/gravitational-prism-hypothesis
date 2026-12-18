"""Lossless weak-field Fresnel propagation in Einstein-radius units.

Longitudinal unit D = D_ls D_l / D_s, source at -2, observer at +2.
Radial contour rotation starts OUTSIDE all the mass. The continuation there
is analytic; no real-axis hard aperture or artificial material index is used.
"""
from functools import lru_cache
import numpy as np
from scipy.special import jv, jve, roots_legendre


def aligned_point(w):
    return np.pi*w / -np.expm1(-np.pi*w)


def disk(r, outer, inner=0.):
    """Log Green convolution of a uniform unit-mass annulus (disk if inner=0)."""
    def filled(radius):
        near = r.real < radius
        value = np.log(r)
        value[near] = np.log(radius) + .5*((r[near]/radius)**2-1)
        return value
    if not 0 <= inner < outer:
        raise ValueError('radii must give a non-negative density and positive area')
    if inner == 0:
        return filled(outer)
    return (outer**2*filled(outer)-inner**2*filled(inner))/(outer**2-inner**2)


def sphere(r, radius):
    """Projected uniform 3D ball. Enclosed fraction 1-(1-r²/a²)^(3/2)."""
    result = np.log(r)
    inside = r.real < radius
    v = np.sqrt(np.maximum(0., 1-(r[inside].real/radius)**2))
    result[inside] = np.log(radius)+np.log1p(v)-v-v**3/3
    return result


def clumps(shape, radius):
    """Equal mass finite spheres, centered on their common mass centroid."""
    if shape == 'binary':
        return np.array([[-radius, 0.], [radius, 0.]]), .18
    if shape != 'u':
        raise ValueError(shape)
    # A semicircular base at negative x, with two straight arms opening toward +x.
    t = np.linspace(np.pi/2, 3*np.pi/2, 9)
    arc = np.column_stack((np.cos(t), np.sin(t)))
    arms = np.array([(x, y) for x in (.35,.7,1.05) for y in (-1.,1.)])
    centers = np.vstack((arc, arms))
    centers -= centers.mean(axis=0)
    return radius*centers, .19


def clump_delay(r, theta, shape, radius):
    centers, a = clumps(shape, radius)
    if np.linalg.norm(centers, axis=1).max()+a > 1.5:
        raise ValueError('exceeds common envelope')
    x = r[:,None]*np.cos(theta)
    y = r[:,None]*np.sin(theta)
    value = np.zeros_like(x)
    for cx, cy in centers:
        distance = np.sqrt((x-cx)**2+(y-cy)**2)
        value += sphere(distance, a)
    return value/len(centers)


@lru_cache(None)
def gauss(n):
    return roots_legendre(n)


def panels(edges, order):
    nodes, weights = gauss(order)
    lengths = np.diff(edges)[:,None]/2
    points = np.asarray(edges[:-1])[:,None]+lengths*(1+nodes)
    return points.ravel(), (weights*lengths).ravel()


def radial(w, level, extent, spacing=1., breaks=(), point=False):
    # Composite Gauss quadrature. Bound oscillation per panel for both
    # r²/(2d) and exp(±i w r r'/d) in a free propagation step.
    bend = 1.60
    order = 12 + 4*level
    count = int(np.ceil(4 + 4.5*w/(14*spacing)))
    edges = np.unique(np.r_[np.linspace(0.,bend,count+1), list(breaks)])
    if point:
        # Resolve the integrable logarithmic singularity with r=.5 exp(-s).
        s, weight = panels(np.linspace(0,19,2+int(np.ceil(19*w/10))), order)
        small = .5*np.exp(-s)
        u, du = panels(np.r_[.5,edges[edges>.5]], order)
        u, du = np.r_[small, u], np.r_[weight*small, du]
    else:
        u, du = panels(edges, order)
    # Along the exterior ray r=bend+(1+i)t. The tail is Gaussian.
    length = extent/np.sqrt(w)
    count = int(np.ceil(5 + (bend*length+length**2)*w/(10*spacing)))
    t, dt = panels(np.linspace(0., length, count+1), order)
    r = np.r_[u, bend+(1+1j)*t]
    return r, r*np.r_[du, (1+1j)*dt]


def axis_field(w, y, r, area, potential):
    kernel = jv(0, w*np.outer(y,r))
    weights = area*np.exp(1j*w*(.5*r*r-potential))
    return -1j*w*np.exp(.5j*w*y*y)*(kernel@weights)


def thin(w, y, shape, size, level=1, extent=7.):
    """Return complex F at radial source offsets and uniform azimuths."""
    if shape in ('binary','u'):
        n = (128 if shape == 'u' else 192)*2**level
        theta = 2*np.pi*np.arange(n)/n
        r, area = radial(w,level,extent,breaks=np.linspace(0,1.5,19))
        psi = clump_delay(r,theta,shape,size)
        source = np.exp(1j*w*(.5*r[:,None]**2-psi))*area[:,None]
        # Circular convolution of the angular phase screen and Fresnel kernel.
        modes = np.fft.fft(source, axis=1)/n
        angle = w*r[:,None]*np.cos(theta)
        field = []
        for offset in y:
            kernel = np.fft.fft(np.exp(-1j*offset*angle),axis=1)
            field.append(np.fft.ifft(np.sum(modes*kernel,axis=0)))
        return (-1j*w*np.exp(.5j*w*y*y))[:,None]*np.array(field)
    edges = [] if shape in ('point','vacuum') else [size,.72*size]
    r, area = radial(w,level,extent,breaks=edges,point=shape=='point')
    potential = {'point':lambda:np.log(r), 'vacuum':lambda:0.,
                 'sphere':lambda:sphere(r,size), 'disk':lambda:disk(r,size),
                 'ring':lambda:disk(r,size,.72*size)}[shape]()
    return axis_field(w,y,r,area,potential)[:,None]


def sections(shape, radius, count=5):
    """Equal-mass layers, ordered from source toward observer."""
    t = np.linspace(0.,1.,count)
    if shape == 'cylinder':
        outer = np.full(count,radius)
        inner = np.zeros(count)
    elif shape == 'cone':
        outer = radius*(1-.70*t)
        inner = np.zeros(count)
    elif shape == 'bay':
        outer = radius*(.30+.70*(1-t)**2)
        inner = .72*outer
    elif shape == 'annular':
        outer = np.full(count,radius)
        inner = .72*outer
    else:
        raise ValueError(shape)
    return list(zip(outer,inner))


def hop(w, distance, r, area, mode=0):
    """Radial Fresnel step. Scaled Bessel avoids overflow on rotated contours."""
    product = (w/distance)*np.outer(r,r)
    phase = (.5j*w/distance)*r**2
    exponent = phase[:,None]+phase[None,:]+np.abs(product.imag)
    return (-1j)**mode*(-1j*w/distance)*jve(mode,product)*np.exp(exponent)*area[None,:]


def layers(w, y, designs, level=1, extent=7., depth=1.8):
    """Source on axis, detector coordinate 2y. Also evaluate reversed stacks."""
    count = len(next(iter(designs.values())))
    dz = depth/(count-1)
    end = 2-depth/2
    r, area = radial(w,level,extent,spacing=dz)
    propagator = hop(w,dz,r,area)
    potentials = {name:[disk(r,a,b)/count for a,b in seq] for name,seq in designs.items()}
    base = np.exp(.5j*w*r*r/end)/end
    fields = np.tile(base[:,None],(1,len(designs)+1))
    for k in range(count):
        for i, name in enumerate(designs):
            fields[:,i] *= np.exp(-1j*w*potentials[name][k])
        if k < count-1:
            fields = propagator@fields
    # Divide by the free spherical kernel over the full path length 4.
    kernel = jv(0,(2*w/end)*np.outer(y,r))
    prefactor = -4j*w/end*np.exp(1j*w*y*y*(2/end-.5))
    observed = prefactor[:,None]*(kernel@((area*np.exp(.5j*w*r*r/end))[:,None]*fields))
    result = {name:observed[:,i] for i,name in enumerate([*designs,'vacuum'])}
    for name, psi in potentials.items():
        result[name+'_flat'] = axis_field(w,y,r,area,sum(psi))
    return result


def tilted_aperture(w, y, designs, offset, level=1, extent=7., depth=1.8):
    """Angular Fourier propagation with displaced source; incoherent receiver area.

    The products of equal-order harmonics survive receiver azimuth averaging.
    Return the final two modal sums for a truncation diagnostic.
    """
    count = len(next(iter(designs.values())))
    dz, end = depth/(count-1), 2-depth/2
    r, area = radial(w,level,extent,spacing=dz)
    screens = np.array([[np.exp(-1j*w/count*disk(r,a,b)) for a,b in seq]
                        for seq in designs.values()])
    chirp = np.exp(.5j*w*r*r/end)
    intensity = np.zeros((len(y),len(designs)+1))
    for m in range(13):
        start = chirp*jv(m, 2*w*offset*r/end)/end
        fields = np.tile(start[:,None],(1,len(designs)+1))
        matrix = hop(w,dz,r,area,m)
        for k in range(count):
            fields[:,:-1] *= screens[:,k,:].T
            if k < count-1:
                fields = matrix@fields
        end_kernel = jv(m,2*w/end*np.outer(y,r))
        mode = 4*w/end*(end_kernel@((area*chirp)[:,None]*fields))
        intensity += (1 if m == 0 else 2)*abs(mode)**2
        if m == 8:
            partial = intensity.copy()
    return {key:(intensity[:,i],partial[:,i]) for i,key in enumerate([*designs,'vacuum'])}
