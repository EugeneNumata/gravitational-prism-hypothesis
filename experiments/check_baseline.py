"""Independent residualized curvature and inertial-frame ray-sphere intersection."""
from datetime import datetime, timezone
from pathlib import Path
import subprocess
import sys
import erfa
import numpy as np
from scipy.constants import G, c

def sigma(lo, hi, colored):
    f=np.arange(lo, hi+.25, .5)
    w=f**(-7/3)
    if colored:
        x=f/215
        w /= x**(-4.14)-5/x**2+111*(1-x*x+.5*x**4)/(1+.5*x*x)
    w /= w.sum()
    design=np.column_stack((np.ones_like(f), f))
    coef=np.linalg.lstsq(np.sqrt(w[:,None])*design,np.sqrt(w)/f,rcond=None)[0]
    return 1/(20*np.sqrt(w @ (1/f-design@coef)**2))

def main(out=Path("results/reproduction")):
    out.mkdir(parents=True,exist_ok=True)
    for name in ["geometry","gph_01e","gph_01e_colored"]:
        args=[] if name=="geometry" else ["--trials","200","--seed","20261218"]
        log=subprocess.check_output([sys.executable,name+".py",*args])
        (out/(name+".txt")).write_bytes(log)
        print(name, "identical archived stdout:", log==Path(name+"_results.txt").read_bytes())
    narrow,wide,color=sigma(80,120,False),sigma(30,300,False),sigma(30,300,True)
    print("Independent weighted projection: bandwidth ratio, PSD inflation (%)",narrow/wide,100*(color/wide-1))
    assert np.allclose([narrow/wide,color/wide],[35.8,1.454],rtol=.001)
    jd=datetime(2017,8,17,12,41,4,430000,tzinfo=timezone.utc).timestamp()/86400+2440587.5
    gmst=erfa.gmst82(2400000.5,jd-2400000.5)
    ra,dec=np.radians([197.4504,-23.3815])
    source=np.array([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)])
    for name,lat,lon,target in [('H1',46.455,-119.408,11260.677),('L1',30.563,-90.774,9292.854),('V1',43.63,10.5,0)]:
        p,h=np.radians(lat),gmst+np.radians(lon)
        site=6371*np.array([np.cos(p)*np.cos(h),np.cos(p)*np.sin(h),np.sin(p)])
        chord=max(0.,-2*site@source)
        print(name,"independent ray intersection (km)",chord)
        assert abs(chord-target)<.005
if __name__=="__main__":
    main()
