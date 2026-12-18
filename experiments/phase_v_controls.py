"""Phase, area and time controls. Run after phase_v with its output folder."""
from pathlib import Path
import argparse
import json
import hashlib
import time
import numpy as np
from scipy.stats import spearmanr
from gph.common.experiment import records
from gph.earth_gw_core.lensing import disk, thin
from gph.earth_gw_core.wavefront import (point, correction, coherence, shell_geometry,
                                          aperture, stack_fields)
from experiments.phase_v import M, RE, D, SOLAR, FROZEN, RADII, APERTURE


def pupils(out):
    rows, profiles, checks, correlations = [], [], [], []
    # Extra radius gives the same projected area as a unit disk.
    radii = np.r_[RADII,1/np.sqrt(1-.72**2)]
    y, weights = aperture(APERTURE,n=16)
    for w in (1.,10.,16.):
        amps,r,area,exit_wave = stack_fields(w,y,radii,level=1,return_pupil=True)
        for shape in FROZEN:
            for i,a in enumerate(radii):
                b = 0. if shape=='disk' else a*.72
                phi = w*(.5*r**2-disk(r,a,b))
                projected = np.exp(1j*phi)
                face = exit_wave[:,i] if shape=='array' else projected
                field = point(w,y)+correction(w,y,a,b,1)
                actual = amps[:,i] if shape=='array' else field
                coh = coherence(face,area)
                projected_coh = coherence(projected,area)
                for h in (.002,.02):
                    geom = shell_geometry(a*RE,b*RE,h*RE,M,5 if shape=='array' else 1)
                    rows.append(dict(shape=shape,w=w,a=a,b=b,sheet_thickness_RE=h,**geom,
                                     projected_coherence=projected_coh,exit_coherence=coh,
                                     circular_variance=1-coh,mean_pupil_amplitude=area@abs(face)/sum(area),
                                     gain=weights@abs(actual)**2,projected_gain=weights@abs(field)**2))
                if w==10 and (a==FROZEN[shape] or a==1.):
                    for x,wt,p,u in zip(r,area,phi,face):
                        profiles.append(dict(shape=shape,a=a,r_RE=x,weight=wt,
                                             projected_delay_phase_rad=p,exit_phase_rad=np.angle(u),
                                             exit_amplitude=abs(u)))
                if shape=='array':
                    # Compare the same integrated density split into five co-planar
                    # sheets with one ring. Then separate the planes physically.
                    single = np.exp(-1j*w*disk(r,a,b))
                    split = np.exp(-1j*w*disk(r,a,b)/5)**5
                    checks.append(dict(w=w,a=a,split_screen_max_err=max(abs(single-split)),
                                       coplanar_gain=weights@abs(field)**2,
                                       separated_gain=weights@abs(actual)**2))
        for group in ('disk','ring','array','pooled'):
            part = [row for row in rows if row['sheet_thickness_RE']==.002 and
                    row['w']==w and (group=='pooled' or row['shape']==group)]
            for var in ('surface_m2','projected_union_m2','sigma_total_kg_m2','projected_coherence','exit_coherence'):
                val = spearmanr([row[var] for row in part],[row['gain'] for row in part]).statistic
                correlations.append(dict(w=w,shape=group,n=len(part),variable=var,spearman=val))
    for name,table in [('pupils',rows),('phase_profiles',profiles),('equivalence',checks),('rank',correlations)]:
        records(out/(name+'.csv'),table)


def transfer(f):
    # +i omega T is a delay (conjugated before numpy.irfft).
    hz = 100.
    omega_ratio = f/hz
    values = dict(vacuum=1.+0j,delay=np.exp(2j*np.pi*f*.08),
                  two_path=(1+np.exp(2j*np.pi*f*.08))/2,
                  oscillator=1/(1-omega_ratio**2-1j*omega_ratio/30))
    if f==0:
        values.update({s:1.+0j for s in ('point',*FROZEN)})
        return values
    w = f/10
    y = np.array([0.])
    values['point'] = point(w,y)[0]
    for s in ('disk','ring'):
        a = FROZEN[s]
        values[s] = values['point']+correction(w,y,a,0. if s=='disk' else .72*a,1)[0]
    values['array'] = stack_fields(w,y,[FROZEN['array']],level=1,return_pupil=True)[0][0,0]
    return values


def pulse(out):
    # Two FFT lengths share a transfer table. All windows are relative
    # to a common time origin; the secondary test removes local group delay.
    data = [transfer(f) for f in np.arange(401)*.5]
    table, samples, results = [], [], []
    for name in data[0]:
        H = np.array([block[name] for block in data])
        slope = np.angle(H[201]/H[199])/(2*np.pi)
        for j,u in enumerate(H):
            table.append(dict(model=name,hz=j/2,real=u.real,imag=u.imag,gain=abs(u)**2))
        for duration,fs in [(1,1024),(2,1024),(2,2048)]:
            t = np.arange(duration*fs)/fs-.25
            h = np.zeros_like(t)
            inside = (t>=0)&(t<.25)
            h[inside] = np.sin(np.pi*t[inside]/.25)**6*np.cos(2*np.pi*100*t[inside])
            f = np.fft.rfftfreq(len(t),1/fs)
            dh = 2j*np.pi*f*np.fft.rfft(h)
            mask = f<=200
            omitted = np.linalg.norm(dh[~mask])**2/np.linalg.norm(dh)**2
            dh[~mask]=0.
            dh[mask] *= H[::2//duration].conj()
            raw = np.fft.irfft(dh)
            aligned = np.fft.irfft(dh*np.exp(2j*np.pi*f*slope))
            def integrate(trace,lo,hi):
                sel=(t>=lo)&(t<hi)
                return np.sum(trace[sel]**2)/fs
            def fraction(trace):
                return integrate(trace,.275,.375)/integrate(trace,-.2,.65)
            results.append(dict(model=name,seconds=duration,sample_hz=fs,removed_delay_s=slope,
                                omitted_input_fraction=omitted,raw_late_fraction=fraction(raw),
                                aligned_late_fraction=fraction(aligned),
                                internal_retention='unknown' if name!='oscillator' else np.exp(-2*np.pi*100*.025/30),
                                specified_Q=30 if name=='oscillator' else None))
            if (duration,fs)==(2,2048):
                for x,u,v in zip(t,raw,aligned):
                    if -.05<=x<=.45:
                        samples.append(dict(model=name,t_s=x,derivative=u,delay_corrected_derivative=v))
    records(out/'frequency.csv',table)
    records(out/'pulse.csv',samples)
    records(out/'late.csv',results)


def controls(out):
    start=time.perf_counter()
    pupils(out)
    print('pupils complete',flush=True)
    pulse(out)
    elapsed = time.perf_counter()-start
    (out/'controls.json').write_text(json.dumps(dict(seconds=elapsed,script_sha256=hashlib.sha256(
        Path(__file__).read_bytes()).hexdigest(),carrier_Hz=100,cutoff_Hz=200,input_s=.25,
        late_window_s=[.275,.375],denominator_window_s=[-.2,.65],Q_control=30),indent=2)+'\n')
    print('controls seconds',elapsed,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    controls(parser.parse_args().run)

