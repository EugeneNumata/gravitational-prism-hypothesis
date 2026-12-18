"""GWTC-1 candidate screening, not an event likelihood or a detection statistic."""
import itertools
import json
import h5py
import lal
import numpy as np
from gph.common.constants import SOLAR_MASS_TIME_S
from gph.common.coordinates import SITES, altitude_sine
from gph.common.experiment import ROOT, records
from .prem import path, coefficient
CACHE=ROOT/".research-cache"
DETECTORS={d.frDetector.prefix:d for d in lal.CachedDetectors if d.frDetector.prefix in SITES}

def psds(event):
    p=CACHE/f"GWTC1_{event}_PSDs.dat"
    names=[key for key,text in [('H1','Hanford'),('L1','Livingston'),('V1','Virgo')] if text in p.open().readline()]
    data=np.loadtxt(p).T
    assert len(data)==len(names)+1
    return data[0],dict(zip(names,data[1:]))

def sensitivity(f, noise, lo, hi):
    ok=(f>=lo)&(f<=hi)&np.isfinite(noise)&(noise>0)
    f,w=f[ok],f[ok]**(-7/3)/noise[ok]
    if len(f)<4: raise ValueError("insufficient band")
    area=w.sum()
    w=w/area
    X=np.column_stack([np.ones_like(f),f])
    b=np.linalg.lstsq(np.sqrt(w)[:,None]*X,np.sqrt(w)/f,rcond=None)[0]
    return area, np.sqrt(w @ (1/f-X@b)**2)

def rank(out,seed=20261218,n=256):
    rng=np.random.default_rng(seed)
    rows=[]
    for e in sorted(json.loads((CACHE/"catalog.json").read_text())["events"].values(),key=lambda e:e["commonName"]):
        event=e["commonName"]
        gps=lal.LIGOTimeGPS(e["GPS"])
        gmst=lal.GreenwichMeanSiderealTime(gps)
        with h5py.File(CACHE/f"{event}_GWTC-1.hdf5") as h:
            table=h["IMRPhenomPv2NRT_lowSpin_posterior" if event=="GW170817" else "Overall_posterior"][:]
        samples=table[rng.integers(len(table),size=n)]
        ra,dec=samples["right_ascension"],samples["declination"]
        mu=samples["costheta_jn"]
        # psi is absent from the release. Marginal proxy from a uniform polarization angle.
        psi=rng.uniform(0,np.pi,n)
        f,noises=psds(event)
        mass=np.median(table["m1_detector_frame_Msun"]+table["m2_detector_frame_Msun"])
        hi=min(f[-1],1/(6**1.5*np.pi*SOLAR_MASS_TIME_S*mass))
        amp,curvature,A={},{},{}
        for name,noise in noises.items():
            area,curvature[name]=sensitivity(f,noise,max(f[0],30 if name=="H1" and event=="GW170608" else 20),hi)
            fp,fc=np.array([lal.ComputeDetAMResponse(DETECTORS[name].response,r,d,p,gmst)
                            for r,d,p in zip(ra,dec,psi)]).T
            amp[name]=np.sqrt(area)*abs(fp*(1+mu**2)/2+1j*fc*mu)
            A[name]=coefficient(path(altitude_sine(ra,dec,gmst,*SITES[name]))[1])
        norm=np.sqrt(sum(v*v for v in amp.values()))
        snr=e["network_matched_filter_snr"]
        sigma={k:norm/(v*snr*curvature[k]) for k,v in amp.items()}
        for i,j in itertools.combinations(amp,2):
            diff=abs(A[i]-A[j])
            err=np.hypot(sigma[i],sigma[j])
            q=diff/err
            rows.append(dict(event=event,pair=i+"-"+j,snr=snr,band_low_Hz=max(f[0],30 if event=="GW170608" and "H1" in (i,j) else 20),
                             band_high_Hz=hi,delta_A_median_Hz=np.median(diff),sigma_median_Hz=np.median(err),
                             Q_p05=np.quantile(q,.05),Q_median=np.median(q),Q_p95=np.quantile(q,.95)))
    rows.sort(key=lambda r:-r["Q_median"])
    records(out/"pairs.csv",rows)
    best={}
    for row in rows: best.setdefault(row["event"],row)
    records(out/"events.csv",list(best.values()))
    return dict(events=len(best),pairs=len(rows),first=rows[0]["event"],best_pair=rows[0]["pair"],max_median_Q=rows[0]["Q_median"])
