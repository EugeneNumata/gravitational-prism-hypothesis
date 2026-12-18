"""Celestial RA/Dec and GMST radians; spherical latitude, east longitude degrees."""
import numpy as np
SITES = {"H1": (46.455, -119.408), "L1": (30.563, -90.774), "V1": (43.63, 10.5)}


def altitude_sine(ra, dec, gmst, lat, lon):
    """RA, Dec, GMST in radians. Site latitude and east longitude in degrees."""
    lat, lon = np.deg2rad(lat), np.deg2rad(lon)
    return np.sin(lat)*np.sin(dec) + np.cos(lat)*np.cos(dec)*np.cos(gmst+lon-ra)
