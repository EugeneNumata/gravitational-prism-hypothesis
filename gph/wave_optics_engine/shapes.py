"""Binary masks; x,y in metres, L is a fixed reference wavelength in metres."""
import numpy as np
from scipy.spatial import cKDTree

NAMES=("vacuum","slab","interface","prism","convex","fresnel","gradient","straight","curved",
       "branch","cone","log_spiral","arch_spiral","ring")

def mask(name,x,y,L,turns=1.15,radius=1.5,width=.32):
    X,Y=np.broadcast_arrays(x/L,y/L)
    s=X-1.5
    span=(s>=0)&(s<=4)
    if name=="vacuum": return np.zeros_like(X,dtype=bool)
    if name=="interface": return X>4
    if name=="slab": return (X>=3)&(X<4)
    if name=="prism": return (s>=0)&(s<1.6)&(Y>=-1.4)&(Y<1.4-1.75*s)
    if name=="convex": return (np.hypot(s-2.7,Y)<2)&(np.hypot(s-.1,Y)<2)
    if name=="fresnel":
        # Binary half-wave zone plate, design focus 2 L beyond screen.
        return (s>.9)&(s<1.2)&(abs(Y)<2.5)&((np.floor(2*(np.hypot(2,Y)-2))%2)==0)
    if name=="gradient": return np.where(span,np.exp(-(Y/1.1)**2),0.)
    if name=="straight": return span&(abs(Y)<width)
    if name=="curved": return span&(abs(Y-.65*np.sin(np.pi*s/4))<width)
    if name=="branch": return span&(np.abs(abs(Y)-np.maximum(0,s-2)*.45)<width)
    if name=="cone": return span&(abs(Y)<width+1.1*(1-s/4))
    if name=="ring": return abs(np.hypot(s-2,Y)-radius)<width/2
    if name not in ("arch_spiral","log_spiral"): raise ValueError(name)
    angle=np.linspace(0,2*np.pi*turns,1200)
    frac=angle/angle[-1]
    r=radius*((1-.83*frac) if name=="arch_spiral" else .17**frac)
    curve=cKDTree(np.column_stack((3.5+r*np.cos(angle),r*np.sin(angle))))
    d,_=curve.query(np.column_stack((X.ravel(),Y.ravel())))
    return d.reshape(X.shape)<width/2
