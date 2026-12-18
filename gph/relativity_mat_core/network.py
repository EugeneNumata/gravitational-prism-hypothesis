"""Known-direction linear clock-link inversion, three-dimensional arrays, conditional ranks."""
import itertools
import numpy as np
from gph.common.constants import c,G
from gph.common.experiment import records
from .models import clock_link

def study(out,f=100.):
    omega=2*np.pi*f; k=np.array([0.,0.,1.])
    plus=np.diag([1.,-1.,0.]);cross=np.array([[0,1.,0],[1.,0,0],[0,0,0]])
    layouts={"line":np.array([[i,0,0] for i in range(4)]),"tetra":np.vstack([np.zeros(3),np.eye(3)]),
             "square":np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0]])}
    rows=[]
    for label,points in layouts.items():
        points=1e6*points
        H=np.array([[clock_link(a,b,k,e,omega,1.) for e in (plus,cross)] for a,b in itertools.combinations(points,2)])
        truth=np.array([1e-21,3e-22j]);rec=np.linalg.lstsq(H,H@truth,rcond=None)[0]
        singular=np.linalg.svd(H,compute_uv=False)
        rows.append(dict(layout=label,rank=np.linalg.matrix_rank(H),smallest_response=singular[-1],
                         noiseless_strain_error=np.linalg.norm(rec-truth)))
    records(out/"network.csv",rows)
    # Conditional material scales. Nominal illustrative densities and elastic constants, not measured GW properties.
    materials=[]
    for name,rho,mod in [("elastic example",7800,2e11),("dense example",19300,4e11),("fluid example",1000,0)]:
        materials.append(dict(label=name,rho_kg_m3=rho,elastic_modulus_Pa=mod,
                              illustrative_sound_speed_m_s=np.sqrt(mod/rho),
                              thin_dust_extrapolation_delta_n=G*rho/(2*np.pi*f*f)))
    records(out/"materials.csv",materials)
    return dict(line_rank=int(rows[0]["rank"]),tetra_rank=int(rows[1]["rank"]),
                weak_plane_TT_tidal_per_strain_s2=omega**2/2)
