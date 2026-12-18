"""Selectable, reproducible runs for the three cores. All outputs go to a fresh run."""
import json
import time
import numpy as np
from matplotlib import pyplot as plt
from gph.common.constants import c
from gph.common.experiment import records
from gph.wave_optics_engine.helmholtz import device,solve
from gph.wave_optics_engine.shapes import NAMES
from gph.wave_optics_engine.time_domain import check_mode
from gph.wave_optics_engine.design import inverse
from gph.earth_gw_core.prem import map_event
from gph.earth_gw_core.catalog import rank
from gph.earth_gw_core.observation import analyze
from gph.relativity_mat_core.models import evaluate

DEFAULTS={
 "orders":{"frequency_Hz":100., "strain_peak":1.e-21},
 "curvature":{"frequency_Hz":100., "strain_peak":1.e-21, "half_angle_deg":5., "max_flux_gain":1.e4, "cycles":32},
 "brill":{"seed_A":-3.5090625},
 "bulk_response":{"frequency_Hz":100.,"loss_tangent":.001,"boost_factor":1.},
 "gw_power":{"drive_Hz":898.85,"strain_peak":1e-21,"intrinsic_Q":1e6,"load_ratio":1.,"control_W":.001,"cooling_W":1.,"burst_s":.1},
 "storage":{"frequency_Hz":100.,"delta_n":.4,"loss_per_L0":.02,"scale":1.,"ppw":12,"boundary":"sponge"},
 "storage_scan":{},"resonance":{"ppw":12},"baseline":{},"population":{"seed":20261218,"samples":256},
 "earth_tests":{"frequency_Hz":100.},"structures":{"frequency_Hz":100.,"ppw":12,"turns":1.15},
 "network":{"frequency_Hz":100.},
 "earth":{"ra_deg":197.4504,"dec_deg":-23.3815,"gps":1187008882.43},
 "ranking":{"seed":20261218,"samples":256},"observed":{"seed":20261218},
 "field":{"shape":"prism","frequency_Hz":100.,"ppw":12,"delta_n":.25,"loss":0.,
          "law":"inverse_square","turns":1.15,"radius_L":1.5,"half_width_L":.32,
          "cell_width_L":6,"boundary_y":"periodic","source_phase_rad":0.,"source_amplitude":1.,
          "source_y_L":0.,"beam_width_L":0.,"scatter":0.,"seed":20261218},
 "bench":{"frequency_Hz":100.},"guide":{"frequency_Hz":100.,"half_width_m":1000.},
 "clocks":{"frequency_Hz":100.,"strain_peak":1e-21},
 "compare":{"frequency_Hz":100.,"ppw":12},"dispersion":{"ppw":32}
}

def validate(kind,changes):
    defaults=DEFAULTS[kind]
    if not isinstance(changes,dict) or set(changes)-set(defaults): raise ValueError("unknown parameter")
    p={**defaults,**changes}
    ranges={"source_phase_rad":(-6.284,6.284),"source_amplitude":(.01,10.),"source_y_L":(-2,2),"beam_width_L":(0.,4.),"frequency_Hz":(40,160),"ppw":(8,32),"cell_width_L":(4,12),"delta_n":(0,1),"loss":(0,.2),
            "samples":(16,2048),"half_width_m":(.01,1e10),"strain_peak":(1e-30,1e-10),"ra_deg":(0,360),
            "dec_deg":(-90,90),"gps":(0,2e9),"turns":(.2,4.),"radius_L":(.3,2.),"half_width_L":(.1,1),
            "scatter":(0,.1),"seed":(0,2**32-1)}
    ranges.update(half_angle_deg=(.1, 45.), max_flux_gain=(2., 1.e6), cycles=(8, 64),
                  seed_A=(-3.51, 4.70))
    ranges.update(boost_factor=(0.,1e19),cooling_W=(0.,1e6),drive_Hz=(40,1500),intrinsic_Q=(1e4,1e8),load_ratio=(0.,100.),control_W=(0.,1e6),burst_s=(.02,1.),loss_tangent=(0.,.1))
    for key,(lo,hi) in ranges.items():
        if key in p and (type(p[key]) not in (int,float) or not lo<=p[key]<=hi or
                         (type(defaults[key]) is int and type(p[key]) is not int)):
            raise ValueError(f"{key} must be within [{lo},{hi}] and match the input type")
    if kind=="storage":
        if not 0<=p["loss_per_L0"]<=.3 or not .5<=p["scale"]<=1.2 or p["ppw"] not in (8,12,16,20,24,28,32):
            raise ValueError("loss in [0,0.3], scale in [0.5,1.2], ppw a multiple of 4")
        if p["boundary"] not in ("sponge","wide_sponge","reflecting"): raise ValueError("unknown outer boundary")
    if kind=="field" and 0<p["beam_width_L"]<1/p["ppw"]: raise ValueError("beam narrower than one cell")
    if "boundary_y" in p and p["boundary_y"] not in ("periodic","hard","soft"): raise ValueError("unknown boundary")
    if "shape" in p and p["shape"] not in NAMES: raise ValueError("unknown shape")
    if "law" in p and p["law"] not in ("constant","inverse_square","lorentz","peters_sheet"): raise ValueError("unknown dispersion law")
    if kind=="field" and p["radius_L"]+p["half_width_L"]>=p["cell_width_L"]/2 and p["shape"] in ("ring","log_spiral","arch_spiral"):
        raise ValueError("increase cell width to contain the shape")
    return p

def field(out,p):
    x,y,n,u,j,m=device(p["shape"],p["frequency_Hz"],p["ppw"],p["cell_width_L"],p["delta_n"],p["loss"],
                        p["law"],turns=p["turns"],radius=p["radius_L"],width=p["half_width_L"],scatter=p["scatter"],seed=p["seed"],
                        source_phase=p["source_phase_rad"],source_amplitude=p["source_amplitude"],source_y_L=p["source_y_L"],
                        beam_width_L=p["beam_width_L"],boundary_y=p["boundary_y"])
    np.savez_compressed(out/"field.npz",x_m=x,y_m=y,index=n,field=u,phase_rad=np.angle(u),flux_x_model=j,
                        flux_y_model=np.imag(u[:,:-1].conj()*u[:,1:])/(x[1]-x[0]))
    fig,axes=plt.subplots(3,1,figsize=(7,7),sharex=True)
    for ax,z,title in zip(axes,[n.real,abs(u),np.angle(u)],["Re(n)","Amplitude","Phase (rad)"]):
        im=ax.pcolormesh(x/1e6,y/1e6,z.T,shading="auto");fig.colorbar(im,ax=ax,label=title)
        ax.set_ylabel("y (Mm)")
    axes[-1].set_xlabel("x (Mm)");fig.tight_layout();fig.savefig(out/"field.png",dpi=130);plt.close(fig)
    return m

def benchmark(out,f):
    rows=[]
    for ppw in [8,12,18,24]:
        # Use 100 Hz as geometry reference so f=100 is exactly one vacuum wavelength per L.
        start=time.perf_counter()
        x,y,n,u,j,m=device("vacuum",f,ppw)
        exact=np.exp(2j*np.pi*f*x/c)
        err=float(np.max(abs(u-exact[:,None])))
        *_,interface=device("interface",f,ppw,delta=.25)
        *_,slab=device("slab",f,ppw,delta=.25,loss=.02)
        rows.append(dict(ppw=ppw,cells=u.size,wall_s_three_solves=time.perf_counter()-start,
                         vacuum_max_abs_error=err,reflection=interface["R"],
                         fresnel_exact=(.25/2.25)**2,slab_loss=slab["absorption"],slab_balance=slab["balance"]))
    records(out/"convergence.csv",rows)
    # Two coherent point sources. Linearity and sign checked at a symmetric position.
    n=np.ones((72,48));h=c/f/12
    u,_=solve(n,h,f,np.zeros(48),[(12,18,1/h**2)])
    v,_=solve(n,h,f,np.zeros(48),[(12,30,1/h**2)])
    fig,ax=plt.subplots(1,2,figsize=(8,3))
    for a,z,title in zip(ax,[u+v,u-v],["In phase","Opposite phase"]):
        im=a.imshow(abs(z.T)**2,origin="lower");a.set_title(title);fig.colorbar(im,ax=a)
    fig.tight_layout();fig.savefig(out/"interference.png",dpi=130);plt.close(fig)
    boundary=[]
    for width in [6,9,12]:
        *_,m=device("cone",f,12,width)
        # Normalize fixed-aperture output by incident flux THROUGH THE SAME aperture.
        ny=width*12; aperture=np.count_nonzero(abs(np.arange(ny)-ny/2)<=6)
        boundary.append(dict(width_L=width,aperture_gain=m["aperture_flux_fraction"]*ny/aperture,R=m["R"]))
    records(out/"boundary.csv",boundary)
    return dict(finest_vacuum_max_error=rows[-1]["vacuum_max_abs_error"],max_abs_energy_residual=max(abs(r["slab_balance"]) for r in rows),
                constructive_intensity_ratio=float(abs((u+v)[50,24]/u[50,24])**2),
                destructive_intensity_ratio=float(abs((u-v)[50,24]/u[50,24])**2))

def compare(out,f,ppw):
    rows=[]
    for shape in NAMES:
        x,y,n,u,j,m=device(shape,f,ppw)
        plane=int(ppw*6)
        centroid=np.average(y,weights=abs(u[plane])**2)
        rows.append(dict(shape=shape,frequency_Hz=f,centroid_m=centroid,**m))
    records(out/"devices.csv",rows)
    scan=[]
    for fq in [70.,85.,100.,115.,130.]:
        for shape in ["prism","convex","fresnel","cone","arch_spiral","log_spiral","ring"]:
            x,y,n,u,j,m=device(shape,fq,ppw,law="inverse_square")
            downstream=x>=5.6*c/100; axis=np.argmin(abs(y)); peak=np.argmax(abs(u[downstream,axis])**2)
            modes=np.fft.fft(u[-1])/len(y)
            ky=2*np.pi*np.fft.fftfreq(len(y),d=x[1]-x[0])
            k=2*np.pi*fq/c; propagating=abs(ky)<k
            weights=abs(modes[propagating])**2*np.sqrt(1-(ky[propagating]/k)**2)
            angle=np.average(np.arcsin(ky[propagating]/k),weights=weights)
            scan.append(dict(shape=shape,frequency_Hz=fq,mean_exit_angle_rad=angle,downstream_axial_peak_m=x[downstream][peak],
                             peak_at_scan_boundary=bool(peak in (0,downstream.sum()-1)),**m))
    records(out/"sweep.csv",scan)
    fig,ax=plt.subplots(figsize=(8,3))
    for name in ["cone","arch_spiral","log_spiral","vacuum"]:
        r=next(r for r in rows if r["shape"]==name)
        ax.bar(name,r["aperture_flux_fraction"])
    ax.set_ylabel("Fixed-aperture / incident cell flux");fig.tight_layout();fig.savefig(out/"aperture.png",dpi=150);plt.close(fig)
    return {r["shape"]:r["aperture_flux_fraction"] for r in rows}

def run_experiment(kind,p,out):
    p=validate(kind,p); f=p.get("frequency_Hz",100.)
    if kind=="orders":
        from experiments.curvature import orders
        return orders(out,**p)
    if kind=="curvature":
        from experiments.curvature import waves
        return waves(out,**p)
    if kind=="brill":
        from experiments.curvature import brill
        return brill(out,**p)
    if kind=="bulk_response":
        from experiments.matter_conversion import propagation
        return propagation(out,**p)
    if kind=="gw_power":
        from experiments.matter_conversion import receiver
        return receiver(out,**p)
    if kind=="storage":
        from gph.wave_optics_engine.capacitor import explore
        return explore(out,**p)
    if kind=="storage_scan":
        from gph.wave_optics_engine.capacitor import sweep
        return sweep(out)
    if kind=="resonance":
        from gph.wave_optics_engine.ring import measure
        return measure(out,p["ppw"])
    if kind=="baseline":
        from contextlib import redirect_stdout
        from .check_baseline import main
        with (out/"validation.txt").open("w") as stream, redirect_stdout(stream):
            main(out)
        return dict(trials=3200, seed=20261218, byte_identical=(out/"validation.txt").read_text().count("stdout: True")==3)
    if kind=="population":
        import csv
        rank(out,p["seed"],p["samples"])
        with (out/"events.csv").open() as stream: events=list(csv.DictReader(stream))
        info=0.; rows=[]
        for e in events:
            q=float(e["Q_median"]); info+=q*q
            delta=float(e["delta_A_median_Hz"])
            rows.append(dict(event=e["event"],target_1sigma_Hz=delta,target_3sigma_Hz=delta/3,conditional_Q=q))
        records(out/"precision.csv",rows)
        return dict(independent_events=len(rows),forecast_Q=float(np.sqrt(info)),target_parameter="common scale on PREM A")
    if kind=="earth_tests":
        from gph.earth_gw_core.diagnostics import diagnostics
        return diagnostics(out,f)
    if kind=="structures":
        from gph.wave_optics_engine.auxiliary import study
        return study(out,f,p["ppw"],p["turns"])
    if kind=="network":
        from gph.relativity_mat_core.network import study
        return study(out,f)
    if kind=="earth": return map_event(out,p["ra_deg"],p["dec_deg"],p["gps"])
    if kind=="ranking": return rank(out,p["seed"],p["samples"])
    if kind=="observed": return analyze(out,p["seed"])
    if kind=="field": return field(out,p)
    if kind=="bench": return benchmark(out,f)
    if kind=="compare": return compare(out,f,p["ppw"])
    if kind=="guide": return inverse(out,f,p["half_width_m"])
    if kind=="clocks": return evaluate(out,f,p["strain_peak"])
    modes=[check_mode(n) for n in sorted(set([8,16,p["ppw"]]))]
    records(out/"lorentz.csv",modes)
    return modes[-1]
