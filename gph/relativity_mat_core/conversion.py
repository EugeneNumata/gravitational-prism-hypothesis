"""Weak-field TT bulk response and a distinct finite resonant-bar receiver, SI."""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from gph.common.constants import G,c

@dataclass(frozen=True)
class Solid:
    name: str
    density: float
    shear: float

SOLIDS=(Solid("HPFS silica",2201.,31.4e9),Solid("6061-O aluminum",2700.,26e9))
BAR_MASS=1150.  # effective mass, kg; Marin et al., Table 1
BAR_F=898.85
BAR_L=3.
AREA=BAR_L*.6   # broadside geometric incident area, m²
LEFF=4*BAR_L/np.pi**2  # coordinate = end displacement, free-free fundamental

def shear_response(solid,f,viscosity):
    """e^(ikz-iwt), δT_TT=−(mu−iωη)h_TT. Return chi=n²−1 and n−1 stably."""
    w=2*np.pi*f
    chi=-16*np.pi*G*(solid.shear-1j*w*viscosity)/(c*c*w*w)
    delta=chi/(1+np.sqrt(1+chi))
    return chi,delta

def flux(f,h):
    return c**3*(2*np.pi*f*h)**2/(32*np.pi*G)

def antenna(theta,psi):
    """Plus-polarized plane wave along z; theta is angle between bar and z."""
    return np.sin(theta)**2*np.cos(2*psi)

def cw(f,h,quality,load_ratio,control,theta=np.pi/2,psi=0.,cooling=0.):
    """Resistive velocity transducer, 1 ohm coil plus 1 ohm useful load."""
    w,w0=2*np.pi*f,2*np.pi*BAR_F
    intrinsic=w0/quality
    electrical=intrinsic*load_ratio
    radiative=bar_radiation_gamma()
    gamma=intrinsic+electrical+radiative
    accel=.5*h*LEFF*w*w*antenna(theta,psi)
    vpeak=w*abs(accel)/np.hypot(w0*w0-w*w,w*gamma)
    work=.5*BAR_MASS*gamma*vpeak**2
    heat=.5*BAR_MASS*intrinsic*vpeak**2
    emf_coefficient=np.sqrt(2*BAR_MASS*electrical)
    current_rms=emf_coefficient*vpeak/(2*np.sqrt(2))
    useful=current_rms**2
    incoming=flux(f,h)*AREA
    # Independent plane-wave cross section from quadrupole force and dissipative susceptibility.
    sigma=4*np.pi*G*BAR_MASS*LEFF**2*w**4*(intrinsic+electrical)*antenna(theta,psi)**2 / (
        c**3*((w0*w0-w*w)**2+(w*gamma)**2))
    absorbed=flux(f,h)*sigma
    return dict(drive_Hz=f,incident_W=incoming,mode_input_W=work,
                internal_heat_W=heat,coil_heat_W=useful,load_W=useful,
                control_W=control,cooling_W=cooling,net_W=useful-control-cooling,
                capture_fraction=absorbed/incoming,load_per_mechanical=useful/work if work else 0.,
                load_per_incident=useful/incoming,absorption_cross_section_m2=sigma,absorbed_W=absorbed,reradiated_W=.5*BAR_MASS*radiative*vpeak**2,
                amplitude_rise_s=2/gamma,energy_lifetime_s=1/gamma,
                velocity_peak_m_s=vpeak,emf_V_per_m_s=emf_coefficient,
                control_to_gross=(control+cooling)/useful if useful else None,
                break_even_strain=h*np.sqrt((control+cooling)/useful) if useful else None)

def burst(f,h,quality,load_ratio,control,duration=.1,cooling=0.,sweep_Hz=0.,rtol=2e-10):
    """Finite smooth pulse and subsequent five loaded energy lifetimes. Integrate work independently."""
    w0=2*np.pi*BAR_F
    intrinsic=w0/quality
    electrical=intrinsic*load_ratio
    gamma=intrinsic+electrical+bar_radiation_gamma()
    g=gamma/w0
    # h(t)/h_peak = sin²(pi t/T) cos(2 pi f t); separate harmonics for exact derivatives.
    def rhs(s,v):
        t=s/w0
        envelope=np.sin(np.pi*t/duration)**2
        ed=np.pi/duration*np.sin(2*np.pi*t/duration)
        edd=2*(np.pi/duration)**2*np.cos(2*np.pi*t/duration)
        phase=2*np.pi*((f-sweep_Hz/2)*t+.5*sweep_Hz*t*t/duration)
        w=2*np.pi*(f+sweep_Hz*(t/duration-.5))
        wdot=2*np.pi*sweep_Hz/duration
        strain_rate=(ed*np.cos(phase)-envelope*w*np.sin(phase))/w0
        drive=.5*((edd-envelope*w*w)*np.cos(phase)-(2*ed*w+envelope*wdot)*np.sin(phase))/w0**2
        x,vel=v[:2]
        return [vel,drive-x-g*vel,drive*vel,g*vel**2,strain_rate**2]
    sol=solve_ivp(rhs,(0,w0*duration),np.zeros(5),method="DOP853",rtol=rtol,atol=rtol*.0005,
                  max_step=2*np.pi/(8*max(1.,(f+abs(sweep_Hz)/2+1/duration)/BAR_F)))
    if not sol.success: raise RuntimeError(sol.message)
    x,v,work,diss,fluence=sol.y[:,-1]
    scale=BAR_MASS*(w0*h*LEFF)**2
    stored=.5*(x*x+v*v)
    # Exact zero-force decay, retaining the residual energy at the end of the window.
    tail=5/g
    wd=np.sqrt(1-(g/2)**2)
    phase=wd*tail
    decay=np.exp(-g*tail/2)
    xt=decay*(x*np.cos(phase)+(v+g*x/2)*np.sin(phase)/wd)
    vt=decay*(v*np.cos(phase)-(x+g*v/2)*np.sin(phase)/wd)
    remaining=.5*(xt*xt+vt*vt)*scale
    mechanical=work*scale
    dissipated=(diss+stored)*scale-remaining
    useful=dissipated*.5*electrical/gamma
    incident=AREA*c**3/(16*np.pi*G)*h*h*w0*fluence
    runtime=duration+tail/w0
    return dict(duration_s=duration,readout_s=tail/w0,incident_J=incident,mechanical_work_J=mechanical,
                stored_at_shutoff_J=stored*scale,remaining_J=remaining,
                internal_heat_J=dissipated*intrinsic/gamma,reradiated_J=dissipated*bar_radiation_gamma()/gamma,coil_heat_J=useful,load_J=useful,
                conversion_fraction=useful/incident,control_J=control*runtime,cooling_J=cooling*runtime,net_J=useful-(control+cooling)*runtime,sweep_Hz=sweep_Hz,
                balance_rel=abs(mechanical-remaining-dissipated)/max(abs(mechanical),1e-300))

def relaxing_modulus(omega,relaxed,increment,tau):
    """Standard linear solid; exp(−iωt), pole at −i/τ, loss = −Im(M)."""
    z=-1j*omega*tau
    return relaxed+increment*z/(1+z)

def bar_radiation_gamma():
    # δI_ij=2 m_eff L_eff q (e_i e_j−δ_ij/3); quadrupole radiation averaged over a cycle.
    return (8/15)*G*BAR_MASS*LEFF**2*(2*np.pi*BAR_F)**4/c**5

def piezo(f,h,quality,capacitance,coupling,load_R,dielectric_tangent):
    """Direct piezo charge coefficient in C/m. Reciprocal force = −coupling*voltage."""
    w,w0=2*np.pi*f,2*np.pi*BAR_F
    admittance=1/load_R+w*capacitance*dielectric_tangent-1j*w*capacitance
    impedance=coupling**2/admittance
    intrinsic=BAR_MASS*w0/quality
    Z=intrinsic+BAR_MASS*bar_radiation_gamma()+1j*BAR_MASS*(w0*w0/w-w)+impedance
    force=.5*BAR_MASS*LEFF*h*w*w
    v=force/Z
    volts=coupling*v/admittance
    return dict(coupling_C_m=coupling,capacitance_F=capacitance,load_R_ohm=load_R,
                loss_tangent=dielectric_tangent,load_W=.5*abs(volts)**2/load_R,
                dielectric_W=.5*abs(volts)**2*w*capacitance*dielectric_tangent,
                internal_W=.5*intrinsic*abs(v)**2,radiated_W=.5*BAR_MASS*bar_radiation_gamma()*abs(v)**2,
                drive_W=.5*(force*v.conjugate()).real,voltage_rms_V=abs(volts)/np.sqrt(2),
                electrical_damping_kg_s=impedance.real,reactance_kg_s=impedance.imag)

def sphere_modes(theta,phi,psi,f,h):
    """Schenberg eqs. 9–19,31. Modal mass follows the volume normalization.
    Five split eigenfrequencies given in Table 1; illustrative alignment of m with ordered lines.
    """
    et=np.array([np.cos(theta)*np.cos(phi),np.cos(theta)*np.sin(phi),-np.sin(theta)])
    ep=np.array([-np.sin(phi),np.cos(phi),0.])
    u=np.cos(psi)*et+np.sin(psi)*ep
    v=-np.sin(psi)*et+np.cos(psi)*ep
    tensor=np.outer(u,u)-np.outer(v,v)
    proj=[tensor[0,1],tensor[1,2],np.sqrt(3)*tensor[2,2]/2,tensor[0,2],(tensor[0,0]-tensor[1,1])/2]
    lines=[3172.485,3183.000,3213.623,3222.900,3240.]
    rows=[]
    for m,(factor,f0) in enumerate(zip(proj,lines),-2):
        mass=1124.;leff=-.6004*.32213
        w0=2*np.pi*f0;w=2*np.pi*f;gamma=w0/2e6
        accel=-.5*leff*w*w*h*factor
        speed=w*abs(accel)/np.hypot(w0*w0-w*w,gamma*w)
        power=.5*mass*gamma*speed**2
        rows.append(dict(m=m,f0_Hz=f0,drive_Hz=f,projection=factor,eff_mass_kg=mass,eff_length_m=leff,
                         antenna_force_peak_N=mass*accel,heat_W=power,sigma_abs_m2=power/flux(f,h)))
    return rows
