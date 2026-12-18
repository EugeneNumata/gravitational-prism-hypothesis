"""Second-order time-domain cross-check. No reflecting shell or driving after t=0."""
import numpy as np
from scipy.optimize import least_squares
from .axial import exterior, interior, star, tortoise


def energy(u,v,dx,dt,V,L,H):
    """Leapfrog invariant at a half-step for [L,H] nodes plus half-edges.
    A regular center has fixed zero field, so include its entire first edge.
    """
    sl=slice(L,H+1)
    p=(v[sl]-u[sl])/dt
    e=np.dot(p,p)+np.dot(V[sl]*v[sl],u[sl])
    edge=np.diff(u[L-1:H+2])*np.diff(v[L-1:H+2])
    if L>1:
        edge[0]*=.5
    if H<len(u)-2:
        edge[-1]*=.5
    return .5*(dx*e+edge.sum()/dx)


def grid(model,dx,outer,padding,R):
    if model=='star':
        params=star(R)
        n=int(round(params[-1]/dx-.5))
        dx=params[-1]/(n+.5)
        center=tortoise(R)-params[-1]
        x=center+np.arange(int(np.ceil((outer-center)/dx))+1)*dx
        V=np.zeros_like(x)
        V[1:n+1]=interior(dx*np.arange(1,n+1),params)
        V[n+1:]=exterior(x[n+1:])
        L=1
    elif model in ('black_hole','vacuum'):
        x=np.arange(-round(padding/dx),round(outer/dx)+1)*dx
        V=exterior(x) if model=='black_hole' else np.zeros_like(x)
        L=int(np.searchsorted(x,-30.))
        n=None
    else:
        raise ValueError(model)
    return x,V,L,int(np.searchsorted(x,30.)),n,dx


def evolve(model,w,duration,dx=.10,after=1300.,padding=110.,R=2.26,second=None):
    start=70.
    separation,amplitude,phase=(0.,0.,0.) if second is None else second
    if second is not None and separation<=duration+2*dx:
        raise ValueError('packets must be initially disjoint')
    x,V,L,H,surface,dx=grid(model,dx,start+duration+separation+padding,padding,R)
    dt=.45*dx
    stride=max(1,round(.5/dt))
    stop=start+duration-(x[H]+dx/2)
    steps=int(np.ceil((stop+after)/dt))
    def packet(s,angle=0.):
        z=(s-start)/duration
        return np.sin(np.pi*np.clip(z,0.,1.))**4*np.cos(w*(s-start-duration/2)+angle) * ((z>0)&(z<1))
    u=packet(x)
    prev=packet(x-dt)
    initial_first=energy(prev,u,dx,dt,V,1,len(x)-2)
    if second is not None:
        u+=amplitude*packet(x-separation,phase)
        prev+=amplitude*packet(x-dt-separation,phase)
    nxt=np.empty_like(u)
    norm=energy(prev,u,dx,dt,V,1,len(x)-2)
    if norm<=0:
        raise ValueError('empty packet')
    coef=2-2*(dt/dx)**2-dt*dt*V[1:-1]
    ratio=(dt/dx-1)/(dt/dx+1)
    flux_left=flux_right=surface_flux=0.
    star_case=surface is not None
    probe=np.argmin(abs(x-(tortoise(R)-10 if star_case else 10.)))
    rows=[]
    def flux(k):
        return -(nxt[k]+nxt[k+1]-prev[k]-prev[k+1])*(u[k+1]-u[k])/(4*dx*dt)
    for it in range(steps):
        nxt[1:-1]=coef*u[1:-1]+(dt/dx)**2*(u[:-2]+u[2:])-prev[1:-1]
        nxt[0]=0. if star_case else u[1]+ratio*(nxt[1]-u[0])
        nxt[-1]=u[-2]+ratio*(nxt[-2]-u[-1])
        flux_right+=dt*flux(H)/norm
        if star_case:
            surface_flux+=dt*flux(surface)/norm
        else:
            flux_left-=dt*flux(L-1)/norm
        if it%stride==0:
            E=energy(u,nxt,dx,dt,V,L,H)/norm
            inside=energy(u,nxt,dx,dt,V,L,surface)/norm if star_case else np.nan
            rows.append(((it+.5)*dt-stop,u[probe]/np.sqrt(norm),E,flux_right,flux_left,
                         E+flux_right+flux_left,inside,surface_flux,inside+surface_flux))
        prev,u,nxt=u,nxt,prev
    return np.array(rows),dict(dx=dx,dt=dt,stop=stop,x_left=x[0] if star_case else x[L]-dx/2,
                               x_right=x[H]+dx/2,x_probe=x[probe],initial_energy=norm,first_energy=initial_first)


def decay(data,lo,hi,seed):
    """Fit a damped sinusoid by eliminating its two linear coefficients."""
    sub=data[(data[:,0]>=lo)&(data[:,0]<=hi)]
    t=sub[:,0]-lo
    y=sub[:,1]/np.linalg.norm(sub[:,1])
    def residual(p):
        w,g=p
        A=np.column_stack((np.cos(w*t),np.sin(w*t)))*np.exp(-g*t)[:,None]
        return A@np.linalg.lstsq(A,y,rcond=None)[0]-y
    fit=least_squares(residual,[seed.real,-seed.imag],bounds=([.05,0.],[1.,.5]),xtol=1e-13,gtol=1e-13)
    return dict(fit_omega=fit.x[0],fit_gamma=fit.x[1],fit_Q=fit.x[0]/(2*fit.x[1]),
                waveform_residual=np.linalg.norm(fit.fun),fit_lo=lo,fit_hi=hi)


def ring_energy(data,time,column):
    return float(np.interp(time,data[:,0],data[:,column]))
