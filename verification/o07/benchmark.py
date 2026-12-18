"""O01 benchmark from independent multi-domain collocation in areal radius."""
from pathlib import Path
import argparse
import csv
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvals,block_diag
from scipy.optimize import brentq
from independent import lobatto


def uniform(frac,smooth,n):
    R=2.26
    a=np.sqrt(1-2/R)
    def speed(r):
        b=np.sqrt(1-2*r*r/R**3)
        return b*(3*a-b)/2
    def distance(r):
        return quad(lambda x:1/speed(x),r,R,epsabs=1e-12)[0]
    def vacuum(r):
        return 6*(r-2)*(r-1)/r**4
    face=vacuum(R)
    # Include a separate surface interval even without smoothing.
    cut=brentq(lambda x:distance(x)-2.,.2,R)
    end=brentq(lambda x:vacuum(x)-face,3.5,20.)
    intervals = [(0.,cut,n),(cut,R,n//2),(R,end,n)]
    matrices=[]
    rays=[]
    bounds=[]
    count=0
    for i,(lo,hi,order) in enumerate(intervals):
        z,D=lobatto(order)
        r=lo+z*(hi-lo)
        if i<2:
            b=np.sqrt(1-2*r*r/R**3)
            # Interior Schwarzschild: use the finite-density closed form.
            rr=np.where(r>0,r,1.)
            V=1.5*(3*a-b)**2/rr**2-1.5*a*(3*a-b)/R**3
            if i==1 and smooth:
                u=np.array([distance(y)/2 for y in r])
                V=face+(V-face)*u**2*(3-2*u)
            d=speed(r)
        else:
            d=1-2/r
            V=face+frac*(vacuum(r)-face)
        X=d[:,None]*D/(hi-lo)
        matrices.append(X@X-np.diag(V))
        rays.append(X)
        bounds.append((count,count+order))
        count+=order+1
    # Outgoing exterior, compactified beyond the edited band.
    q,D=lobatto(n)
    D=D*end
    u=q/end
    matrices.append((u*u*(1-2*u))[:,None]*(D@D)+(2*u-6*u*u)[:,None]*D-np.diag(6-6*u))
    A=block_diag(*matrices)
    B=np.zeros_like(A)
    B[count:,count:]=-2*D
    A[0]=0.
    A[0,0]=1.
    for j in (0,1):
        left,mid=bounds[j]
        nxt,right=bounds[j+1]
        A[mid:nxt+1]=0.
        A[mid,mid]=1.
        A[mid,nxt]=-1.
        A[nxt,left:mid+1]=rays[j][-1]
        A[nxt,nxt:right+1]=-rays[j+1][0]
    A[count-1]=0.
    A[count-1,count-1]=1.
    A[count-1,-1]=-1.
    A[-1]=0.
    A[-1,bounds[-1][0]:count]=rays[-1][-1]
    A[-1,count:]=(1-2/end)/end**2*D[-1]
    B[-1]=0.
    B[-1,-1]=-1.
    active=np.concatenate([np.arange(x+1,y) for x,y in bounds])
    I=np.eye(len(A))[:,active]
    P=block_diag(A,np.eye(len(active)))
    Z=np.zeros((len(active),len(active)))
    vals=eigvals(P,np.block([[B,I],[I.T,Z]]))
    w=1j*vals[np.isfinite(vals)]
    return w[(w.real>.25)&(w.real<.41)&(w.imag<0)&(w.imag>-.04)]


def run(out):
    table=[]
    for n in [44,64,84]:
        prev=.341+0j  # O01 carrier identifies which branch to inspect after QZ
        for f in np.linspace(1,0,11):
            roots=uniform(f,False,n)
            z=roots[np.argmin(abs(roots-prev))]
            prev=z
            if f in (1.,.5,0.):
                table.append([n,f,0,z.real,-z.imag,-.5/z.imag])
        roots=uniform(1.,True,n)
        z=roots[np.argmin(abs(roots-.341))]
        table.append([n,1.,2.,z.real,-z.imag,-.5/z.imag])
    for r in table:
        print(*r,flush=True)
    with (out/'o01_convergence.csv').open('w',newline='') as file:
        w=csv.writer(file,lineterminator='\n')
        w.writerow(['order','fraction','taper','omega','gamma','tau'])
        w.writerows(table)
    with (out/'o01.csv').open('w',newline='') as file:
        w=csv.writer(file,lineterminator='\n')
        w.writerow(['order','fraction','taper','omega','gamma','tau'])
        w.writerows(table[-4:])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    run(p.parse_args().out)
