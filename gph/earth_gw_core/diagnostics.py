"""Weak-field static Euclidean chord integrals and a separate thin phase-screen test."""
import numpy as np
from numpy.polynomial.polynomial import polyval
from scipy.integrate import cumulative_trapezoid, quad
from gph.common.constants import G,c,EARTH_RADIUS_M
from gph.common.coordinates import SITES,altitude_sine
from gph.common.experiment import records
from .prem import SHELLS,path,coefficient
import lal

def diagnostics(out,f=100.):
    R=EARTH_RADIUS_M
    # Continuous potential from radially enclosed PREM mass; tabulate within each shell.
    mass=0.; radius=[0.]; M=[0.]; prev=0.; radial_rows=[]
    for bound,coefs in SHELLS:
        shell=np.linspace(prev,bound*1000,101)
        rho=1000*polyval(shell/R,coefs)
        m=mass+4*np.pi*cumulative_trapezoid(rho*shell**2,shell,initial=0.)
        radial_rows.extend(dict(radius_m=r,density_kg_m3=d,mass_kg=ms) for r,d,ms in zip(shell,rho,m))
        radius.extend(shell[1:]); M.extend(m[1:]); prev=shell[-1];mass=m[-1]
    records(out/"radial.csv",radial_rows)
    radius=np.array(radius);g=G*np.asarray(M)/np.where(radius==0,1,radius**2)
    inc=cumulative_trapezoid(g,radius,initial=0)
    phi=-G*mass/R+inc-inc[-1]
    rows=[];ra,dec=np.deg2rad([197.4504,-23.3815])
    for t in np.arange(0,86400,900):
        gmst=lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(float(1187008882.43+t)))
        for name,(lat,lon) in SITES.items():
            sine=altitude_sine(ra,dec,gmst,lat,lon)
            km,col=path(sine)
            half=km*500; b=np.sqrt(max(0,R*R-half**2))
            s=np.linspace(0,half,801)
            delay=-4/c**3*np.trapz(np.interp(np.hypot(b,s),radius,phi),s)
            core_end=np.sqrt(max(0,(3480000.)**2-b*b))
            core=0.
            if core_end:
                def integrand(q):
                    r=np.hypot(b,q)
                    coeff=SHELLS[0 if r<1221500 else 1][1]
                    return 1000*polyval(r/R,coeff)
                crossing=np.sqrt(max(0,1221500.**2-b*b))
                core=2*quad(integrand,0,core_end,points=[crossing] if 0<crossing<core_end else [])[0]
            rows.append(dict(time_offset_s=t,site=name,chord_km=km,column_kg_m2=col,
                             core_A_Hz=coefficient(core),noncore_A_Hz=coefficient(col-core),
                             weak_coordinate_delay_s=delay,achromatic_phase_rad=2*np.pi*f*delay,
                             dispersive_phase_rad=coefficient(col)/f))
    records(out/"rotation.csv",rows)
    # Normal-incidence Earth phase screen, paraxial curvature only adjacent to the axis.
    b=np.linspace(0,.015*R,50); A=coefficient(path(-np.sqrt(1-(b/R)**2))[1])
    slope=np.polyfit((b/R)**2,(A-A[0])/f,1)[0]/R**2
    focal=-np.pi*f/(c*slope)
    # Far-field first-order scattered amplitude of a circular screen (Hankel transform).
    from scipy.special import j0
    b=np.linspace(0,R,2001); phase=coefficient(path(-np.sqrt(np.maximum(0,1-(b/R)**2)))[1])/f
    scattered=np.expm1(1j*phase)
    angles=np.linspace(0,.25,101)
    records(out/"screen.csv",[dict(angle_rad=th,normalized_scattered_intensity=abs(
        2*np.trapz(b*scattered*j0(2*np.pi*f/c*b*np.sin(th)),b)/R**2)**2) for th in angles])
    return dict(integrated_mass_kg=mass,central_phase_rad=phase[0],geometric_focus_proxy_m=focal,
                wavelength_over_radius=c/(f*R),fresnel_number_at_proxy=R**2/(c/f*focal),
                interpretation="Finite-chord coordinate delay and idealized phase screen; proxy focus is not a resolved spot.")
