"""PREM Table I density on a spherical Earth; straight ray, no refraction feedback."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.polynomial import polyval
from gph.common.constants import G, c, EARTH_RADIUS_M
from gph.common.units import KM, G_CM3
from gph.common.coordinates import altitude_sine, SITES

R = EARTH_RADIUS_M / KM  # input table in km
# Outer shell radius in km, density polynomial in ascending powers of r/R (g/cm³).
SHELLS = [(1221.5, [13.0885, 0, -8.8381]),
          (3480., [12.5815, -1.2638, -3.6426, -5.5281]),
          (5701., [7.9565, -6.4761, 5.5283, -3.0807]),
          (5771., [5.3197, -1.4836]), (5971., [11.2494, -8.0298]),
          (6151., [7.1089, -3.8045]), (6346.6, [2.6910, .6924]),
          (6356., [2.9]), (6368., [2.6]), (R, [1.02])]
NODES, WEIGHTS = leggauss(16)
def path(sin_alt):
    """Return chord km and mass column kg/m² for a source above/below local horizon."""
    depth = np.clip(-np.asarray(sin_alt), 0, 1)
    impact_sq = R**2*(1-depth**2)
    column = np.zeros_like(depth)
    start = np.zeros_like(depth)
    for radius, coefficients in SHELLS:
        # For outer boundary use direct half-chord to retain near-horizon accuracy.
        end = R*depth if radius == R else np.sqrt(np.maximum(0, radius**2-impact_sq))
        mid, half = (end+start)/2, (end-start)/2
        s = mid[..., None] + half[..., None]*NODES
        density = polyval(np.sqrt(impact_sq[..., None]+s*s)/R, coefficients)
        column += (2*KM*G_CM3) * half * (density @ WEIGHTS)  # km to m, g/cm³ to kg/m³
        start = end
    return 2*R*depth, column


def coefficient(column):
    """Phenomenological Peters extrapolation, Hz."""
    return G*column/c


def map_event(output, ra_deg=197.4504, dec_deg=-23.3815, gps=1187008882.43):
    import lal
    import matplotlib.pyplot as plt
    from pathlib import Path
    ra, dec = np.deg2rad([ra_deg, dec_deg])
    gmst = lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(gps))
    angles = np.meshgrid(np.arange(-180., 181.), np.arange(-90., 91.))
    lon, lat = angles
    length, column = path(altitude_sine(ra, dec, gmst, lat, lon))
    sites = {}
    np.savez_compressed(output/"earth_map.npz", longitude_deg=lon[0], latitude_deg=lat[:,0],
                        chord_km=length, column_kg_m2=column, A_Hz=coefficient(column))
    fig, ax = plt.subplots(figsize=(8,4))
    heat = ax.pcolormesh(lon,lat,coefficient(column)*1e9,shading="auto")
    for name, (la,lo) in SITES.items():
        ax.plot(lo,la,'w.')
        ax.text(lo+2,la,name,color='white')
        chord,col = path(altitude_sine(ra,dec,gmst,la,lo))
        sites[name] = dict(chord_km=float(chord),column_kg_m2=float(col),model_A_Hz=float(coefficient(col)))
    fig.colorbar(heat,ax=ax,label="Hypothetical A (nHz)")
    ax.set(xlabel="East longitude (deg)",ylabel="Latitude (deg)",title="Straight rays | spherical PREM")
    fig.tight_layout()
    fig.savefig(output/"earth_map.png",dpi=160)
    plt.close(fig)

    return sites
