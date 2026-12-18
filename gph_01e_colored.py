"""GPH-01E v0.4: idealized PSD-weighted injection/recovery.
Not real GW data. Design PSD analytic fit: LALSuite LALAdvLIGOPsd.
Uses known leading-order inspiral template, a single effective detector,
stationary Gaussian noise, and fixed total SNR in each band.
"""
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2
from scipy.constants import G,c
import argparse
MSUN_SEC=4.92549095e-6
A_EARTH=G*5513*12714e3/c

def psd(f):
    x=f/215.
    return 1e-49*(x**-4.14-5*x**-2+111*(1-x*x+x**4/2)/(1+x*x/2))

def model(lo,hi,colored):
    f=np.arange(lo,hi+1e-8,.5)
    w=(f/100.)**(-7/6)
    if colored: w/=np.sqrt(psd(f)/psd(100.))
    w/=np.linalg.norm(w)
    X=np.column_stack((np.ones_like(f),2*np.pi*f,1/f))
    _,R=np.linalg.qr(w[:,None]*X)
    Z=np.linalg.solve(R.T,X.T).T
    return f,w,X,R,Z,np.linalg.norm(np.linalg.inv(R)[2])

def trial(lo,hi,colored,mc,snr,trials,rng):
    f,w,X,R,Z,sigma_unit=model(lo,hi,colored)
    sig=sigma_unit/snr
    base=snr*w*np.exp(1j*(3/128*(np.pi*mc*MSUN_SEC*f)**(-5/3)-np.pi/4))
    def fit(d,k):
        B=Z[:,:k]
        def pred(q): return base*np.exp(1j*(B@q))
        def residual(q):
            e=pred(q)-d
            return np.r_[e.real,e.imag]
        def jac(q):
            j=1j*pred(q)[:,None]*B
            return np.vstack((j.real,j.imag))
        sol=least_squares(residual,np.zeros(k),jac=jac,max_nfev=100)
        if not sol.success: raise RuntimeError(sol.message)
        return np.linalg.solve(R,np.pad(sol.x,(0,3-k))),2*sol.cost
    output=[]
    for a in (0,3*sig):
        hits=0; est=[]
        s=base*np.exp(1j*(X@np.array([.25,.00015,a])))
        for _ in range(trials):
            d=s+rng.normal(size=f.size)+1j*rng.normal(size=f.size)
            _,v0=fit(d,2); p,v1=fit(d,3)
            hits+=v0-v1>chi2.ppf(.95,1)
            est.append(p[2])
        output.append((hits/trials,np.std(est,ddof=1)))
    return sig,output

def main(trials,seed):
    rng=np.random.default_rng(seed)
    print(f'Earth illustrative A = {A_EARTH:.9g} Hz')
    print('Fixed SNR; Fisher sigma_A in Hz; inspiral amplitude f^(-7/6)')
    print('band  white@20 colored@20 ratio  colored@100')
    for lo,hi in [(30,300),(50,150),(80,120),(20,1000),(30,1000),(20,109.5),(30,109.5)]:
        a=model(lo,hi,False)[-1]; b=model(lo,hi,True)[-1]
        print(f'{lo}-{hi}: {a/20:.6g} {b/20:.6g} {b/a:.6g} {b/100:.6g}')
    print('ISCO example: 20+20 Msun BBH =',1/(6**1.5*np.pi*40*MSUN_SEC),'Hz; 1.4+1.4 BNS =',1/(6**1.5*np.pi*2.8*MSUN_SEC),'Hz')
    print('Monte Carlo: band 30-300 Hz, design PSD; trials per injection and SNR',trials)
    for snr in [10,20,50,100]:
        sig,res=trial(30,300,True,26,snr,trials,rng)
        print(f'SNR {snr}: sigma={sig:.6g} 3sigma={3*sig:.6g} null_reject={res[0][0]:.3f} detection_3sigma={res[1][0]:.3f} recovered_std={res[1][1]:.6g}')
    print('Design PSD values (relative to 100Hz):')
    for f in [20,30,50,100,200,300,1000]: print(f,psd(float(f))/psd(100.))
    print('Two independent detectors with equal SNR: differential A uncertainty = sqrt(2) times individual sigma (if all else fixed).')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--trials',type=int,default=200);p.add_argument('--seed',type=int,default=20261218);a=p.parse_args();main(a.trials,a.seed)
