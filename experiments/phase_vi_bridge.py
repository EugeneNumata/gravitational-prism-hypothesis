"""Diagnostics only. No identification of a scalar Fresnel field with the GR master field."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from gph.common.experiment import records
from gph.earth_gw_core.wavefront import stack_fields
from gph.common.constants import SOLAR_MASS_TIME_S


def bridge(out):
    with (out/'poles.csv').open() as stream:
        modes=list(csv.DictReader(stream))[1:]
    # Phase V candidate M/M0=0.46, a=0.44. Only the *shape* of the on-axis
    # spectrum is passed to an ideal, single-channel, single-pole filter.
    hz=np.arange(80.,201.)
    transfer=np.array([stack_fields(.046*f,np.zeros(1),[.44],level=1,return_pupil=True)[0][0,0]
                       for f in hz])
    records(out/'phase_v_transfer.csv',[dict(hz=f,real=z.real,imag=z.imag) for f,z in zip(hz,transfer)])
    rows=[]
    for step in (2,1):
        f=np.linspace(80,200,12000*(3-step)+1)
        H=CubicSpline(hz[::step],transfer[::step])(f)
        for mode in modes:
            Q=float(mode['Q'])
            # Tune the illustrative stellar mass to place this one pole at 100 Hz.
            m=float(mode['omega'])/(2*np.pi*100*SOLAR_MASS_TIME_S)
            hwhm=100/(2*Q)
            kernel=np.sqrt(hwhm/np.pi)/(hwhm-1j*(f-100))
            for name,s in [('flat',np.ones_like(H)),('phase_v',H)]:
                s=s/np.sqrt(np.trapz(abs(s)**2,f))
                integrand=s*kernel
                aligned=np.trapz(abs(integrand),f)**2
                rows.append(dict(name=mode['name'],source=name,spacing_Hz=step,target_mass_solar=m,
                                 Q=Q,fwhm_Hz=2*hwhm,phase_matched_upper=aligned,
                                 fixed_phase_at_t0=abs(np.trapz(integrand,f))**2,
                                 ideal_band_limit=np.trapz(abs(kernel)**2,f)))
    records(out/'bridge.csv',rows)
    # Hypothetical tunable single-port decay of unit stored energy. No hardware claim.
    hold,emit,keep,fraction=1.,.01,.90,.90
    slow=-np.log(keep)/hold
    fast=-np.log(1-fraction)/emit
    gates=[]
    for label,k1,k2 in [('hold_fixed',slow,slow),('release_fixed',fast,fast),
                        ('hypothetical_switch',slow,fast)]:
        retained=np.exp(-k1*hold)
        remain=retained*np.exp(-k2*emit)
        gates.append(dict(case=label,hold_rate_s=k1,release_rate_s=k2,ratio=k2/k1,
                          Q_hold_100Hz=2*np.pi*100/k1,Q_release_100Hz=2*np.pi*100/k2,
                          lost_while_holding=1-retained,released=retained-remain,remaining=remain))
    records(out/'hypothetical_gate.csv',gates)
    # Delay, multipath and a prescribed damped mode on a common arbitrary time axis.
    t=np.arange(-40.,161.,.1)
    def pulse(t):
        return np.where((t>=-40)&(t<=0),np.sin(np.pi*t/40)**4*np.cos(.34*t),0.)
    direct=pulse(t)
    delay=pulse(t-70.)
    two=(direct+delay)/2
    damped=np.exp(-.01*np.maximum(t,0))*np.cos(.34*t)*(t>=0)
    records(out/'controls.csv',[dict(t=x,source=a,delay=b,two_paths=c,free_mode=d)
                                 for x,a,b,c,d in zip(t,direct,delay,two,damped)])
    (out/'bridge.json').write_text(json.dumps(dict(sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
          assumptions='Flat input energy per Hz, normalized after filtering, perfect spatial matching for upper bound. No GR coupling assumed.',
          hold_s=hold,release_s=emit,hold_fraction=keep,release_fraction=fraction),indent=2)+'\n')


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('run',type=Path)
    bridge(arg.parse_args().run)
