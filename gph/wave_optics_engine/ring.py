"""Loaded resonator diagnostic. Coarse peaks need stability checks before assigning Q."""
import numpy as np
from scipy.signal import find_peaks
from gph.common.constants import c
from gph.common.experiment import records
from .helmholtz import solve
from .shapes import mask

def measure(out, ppw=12):
    rows=[]; peaks=[]
    for res in (ppw,ppw+4):
        h=c/100/res; X=np.arange(8*res)[:,None]*h; Y=(np.arange(6*res)-3*res)[None,:]*h
        region=mask("ring",X,Y,c/100,width=.5)
        spectra=[]
        for f in np.linspace(72,132,61):
            u,m=solve(1+.5*region,h,f)
            level=np.mean(abs(u[region])**2)
            spectra.append(level)
            rows.append(dict(ppw=res,f_Hz=f,ring_mean_intensity=level,R=m["R"],T=m["T"]))
        # Require half absolute peak height ABOVE incident background (1), bounded on both sides.
        s=np.asarray(spectra)-1.
        for peak in find_peaks(s,prominence=.12)[0]:
            left=next((j for j in range(peak-1,-1,-1) if s[j]<s[peak]/2),None)
            right=next((j for j in range(peak+1,len(s)) if s[j]<s[peak]/2),None)
            if left is None or right is None or right-left<4: continue
            center=72+peak
            def cross(j,k): return 72+j+(k-j)*(s[peak]/2-s[j])/(s[k]-s[j])
            width=cross(right,right-1)-cross(left,left+1)
            peaks.append(dict(ppw=res,f_peak_Hz=center,width_Hz=width,apparent_Q=center/width,
                              apparent_tau_s=1/(2*np.pi*width)))
    records(out/"spectrum.csv",rows)
    if peaks: records(out/"peaks.csv",peaks)
    return dict(identified_peak_candidates=len(peaks),samples_per_grid=61,
                interpretation="Driven response; a line width alone cannot establish a unique free-decay mode.")
