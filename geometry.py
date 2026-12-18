"""GW170817 straight-ray geometry; not a fit to measured strain."""
from datetime import datetime, timezone
import math
G,c,R,rho=6.67430e-11,299792458.,6371.,5513.
utc=datetime(2017,8,17,12,41,4,430000,tzinfo=timezone.utc)
jd=utc.timestamp()/86400+2440587.5
T=(jd-2451545)/36525
gmst=(280.46061837+360.98564736629*(jd-2451545)+.000387933*T*T-T**3/38710000)%360
ra,dec=197.4504,-23.3815
d=math.radians(dec)
for name,lat,lon in [('H1',46.455,-119.408),('L1',30.563,-90.774),('V1',43.63,10.5)]:
    p,h=math.radians(lat),math.radians(gmst+lon-ra)
    a=math.asin(math.sin(p)*math.sin(d)+math.cos(p)*math.cos(d)*math.cos(h))
    L=max(0.,-2*R*math.sin(a))
    A=G*rho*L*1000/c
    print(f'{name}: altitude={math.degrees(a):+.4f} deg; L={L:.3f} km; A={A:.8e} Hz')
