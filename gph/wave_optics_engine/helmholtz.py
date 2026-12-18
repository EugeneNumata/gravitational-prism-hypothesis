"""2-D scalar Helmholtz in SI. Time factor exp(-iωt); Im(n)>=0 absorbs.
Discrete outgoing modal boundaries in x; periodic computational supercell in y.
"""
import numpy as np
from scipy.sparse import diags, eye, kron, lil_matrix, block_diag
from scipy.sparse.linalg import spsolve
from gph.common.constants import c
from gph.common.units import positive
from .shapes import mask

def solve(index,spacing_m,frequency_Hz,incident=None,sources=(),boundary_y="periodic"):
    """Exterior index must be uniform and real on each end. Sources (ix,iy,complex RHS/m²)."""
    n=np.asarray(index,dtype=complex)
    nx,ny=n.shape
    h=positive(spacing_m,"spacing"); k=2*np.pi*positive(frequency_Hz,"frequency")/c
    if min(nx,ny)<4 or np.any(n.imag < 0) or not np.isfinite(n).all(): raise ValueError("invalid index/grid")
    if boundary_y in ("hard","soft"):
        # Mirror around the two outer half-cell faces. Even parity gives zero
        # normal derivative; odd parity gives a zero field at each face.
        sign=1 if boundary_y=="hard" else -1
        boundary_inc=np.ones(ny,complex) if incident is None else np.asarray(incident,complex)
        if boundary_inc.shape!=(ny,): raise ValueError("one incident value per transverse cell")
        extended_sources=list(sources)+[(ix,2*ny-1-iy,sign*a) for ix,iy,a in sources]
        field,metrics=solve(np.concatenate([n,n[:,::-1]],axis=1),h,frequency_Hz,
                            np.r_[boundary_inc,sign*boundary_inc[::-1]],extended_sources)
        return field[:,:ny],metrics
    if boundary_y!="periodic": raise ValueError("unknown transverse boundary")
    ky=2*np.pi*np.fft.fftfreq(ny)
    def exterior(edge):
        if not np.allclose(edge,edge[0]) or abs(edge[0].imag)>1e-13: raise ValueError("nonuniform exterior")
        q=np.arccos((1-(k*h*edge[0].real)**2/2+2*np.sin(ky/2)**2).astype(complex))
        q=np.where(q.imag<0,-q,q)
        transfer=np.exp(1j*q)
        column=np.fft.ifft(transfer)
        matrix=column[(np.arange(ny)[:,None]-np.arange(ny))%ny]
        return q,matrix
    ql,left=exterior(n[0]); qr,right=exterior(n[-1])
    dy=lil_matrix(diags([np.ones(ny-1),-2*np.ones(ny),np.ones(ny-1)],[-1,0,1]))
    dy[0,-1]=dy[-1,0]=1
    dx=diags([np.ones(nx-1),-2*np.ones(nx),np.ones(nx-1)],[-1,0,1])
    a=kron(dx,eye(ny))+kron(eye(nx),dy)+diags((k*h*n.ravel())**2)
    a+=block_diag((left,diags(np.zeros((nx-2)*ny)),right))
    inc=np.ones(ny,complex) if incident is None else np.asarray(incident,complex)
    rhs=np.zeros((nx,ny),complex)
    rhs[0]=np.fft.ifft(2j*np.sin(ql)*np.fft.fft(inc))
    for ix,iy,amplitude in sources: rhs[ix,iy]+=amplitude*h*h
    field=spsolve(a.tocsc(),rhs.ravel()).reshape(nx,ny)
    def flux(edge,q):
        return np.sum(abs(np.fft.fft(edge)/ny)**2*np.maximum(0,np.sin(q).real))
    norm=flux(inc,ql)
    metrics={}
    if norm>0:
        metrics=dict(R=flux(field[0]-inc,ql)/norm,T=flux(field[-1],qr)/norm,
                     absorption=np.sum((k*h)**2*(n*n).imag*abs(field)**2)/(ny*norm))
        metrics["balance"]=1-sum(metrics.values())
    return field,metrics

def device(shape,f,ppw=12,width_L=6,delta=.25,loss=0.,law="constant",ref=100.,
           turns=1.15,radius=1.5,width=.32,scatter=0.,seed=20261218,source_phase=0.,source_amplitude=1.,source_y_L=0.,beam_width_L=0.,boundary_y="periodic"):
    # Characteristic dimensions are fixed when sweeping frequency.
    L=c/ref; h=L/ppw
    x=np.arange(8*ppw)*h; y=(np.arange(width_L*ppw)-width_L*ppw/2)*h
    profile=mask(shape,x[:,None],y[None,:],L,turns,radius,width)
    if law=="constant": amplitude=delta
    elif law=="inverse_square": amplitude=delta*(ref/f)**2
    elif law=="peters_sheet":
        from gph.common.constants import G
        amplitude=G*5513/(2*np.pi*f*f)
    elif law=="lorentz":
        from .time_domain import lorentz_n2
        amplitude=np.sqrt(lorentz_n2(2*np.pi*f,2*np.pi*180,2*np.pi*65,2*np.pi*2))-1
    else: raise ValueError("unknown material law")
    if scatter:
        profile=profile*(1+scatter*np.random.default_rng(seed).normal(size=profile.shape))
    n=1+(amplitude+1j*loss)*profile
    envelope=np.exp(-.5*((y/L-source_y_L)/beam_width_L)**2) if beam_width_L else np.ones(len(y))
    inc=source_amplitude*np.exp(1j*source_phase)*envelope
    u,m=solve(n,h,f,incident=inc,boundary_y=boundary_y)
    flux=np.imag(np.conj(u[:-1])*u[1:])/h
    plane=int(6*ppw)
    # Signed forward flux through a fixed aperture divided by incident cell power.
    aperture_inc=inc if boundary_y=="periodic" else np.r_[inc,(1 if boundary_y=="hard" else -1)*inc[::-1]]
    harmonics=2*np.pi*np.fft.fftfreq(len(aperture_inc))
    cos_q=1-(2*np.pi*f*h/c)**2/2+2*np.sin(harmonics/2)**2
    sin_q=np.sqrt(np.maximum(0,1-cos_q**2))
    incident_flux=np.sum(abs(np.fft.fft(aperture_inc)/len(aperture_inc))**2*sin_q)/h
    m["aperture_flux_fraction"]=float(flux[plane,abs(y)<=.5*L].sum()/(len(y)*incident_flux))
    m["peak_intensity"]=float(abs(u[plane]).max()**2)
    return x,y,n,u,flux,m
