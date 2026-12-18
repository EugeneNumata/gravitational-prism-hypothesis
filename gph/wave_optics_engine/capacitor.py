"""Finite-pulse scalar energy ledger. x/L0, t f0; L0=c/f0, f0=100 Hz.
No interface between scalar field normalization and GR energy/metric is assumed.
"""
from dataclasses import dataclass
import itertools
import numpy as np
from scipy.spatial import cKDTree
from gph.common.constants import c
from gph.common.experiment import records

F0=100.
L0=c/F0
SHAPES=("cone","arch_spiral","ring","closed_square")

@dataclass(frozen=True)
class Case:
    shape:str
    frequency_Hz:float
    delta_n:float
    loss_per_L0:float
    scale:float
    ppw:int
    boundary:str="sponge"

def material(shape,X,Y,scale):
    """Equal number of material cells in a common 2.8 s × 2.8 s design region."""
    x,y=X/scale,Y/scale
    support=(abs(x)<=1.4)&(abs(y)<=1.4)
    if shape=="vacuum": return np.zeros_like(support)
    if shape=="cone":
        score=abs(y)/np.maximum(.20,1.5-.6*(x+1.4))
    elif shape=="ring": score=abs(np.hypot(x,y)-1.02)
    elif shape=="closed_square": score=abs(np.maximum(abs(x),abs(y))-.99)
    elif shape=="arch_spiral":
        t=np.linspace(0,2.3*np.pi,1600)
        r=1.24*(1-.84*t/t[-1])
        tree=cKDTree(np.column_stack((r*np.cos(t),r*np.sin(t))))
        score=tree.query(np.column_stack((x.ravel(),y.ravel())))[0].reshape(x.shape)
    else: raise ValueError("unknown geometry")
    ids=np.flatnonzero(support)
    selected=ids[np.argsort(score.ravel()[ids],kind="stable")[:round(len(ids)*.26)]]
    out=np.zeros_like(support);out.ravel()[selected]=True
    return out

def simulate(case,enable_readout=True):
    """Centered damped wave update with discrete half-step energy and signed face flux."""
    ppw=case.ppw; h=1./ppw
    # Align all grids and the monitor boundaries exactly using cell centers.
    xlim,ylim=(9,6) if case.boundary=="wide_sponge" else (7,4)
    x=(np.arange(2*xlim*ppw)+.5)*h-xlim
    y=(np.arange(2*ylim*ppw)+.5)*h-ylim
    X,Y=np.meshgrid(x,y,indexing="ij")
    mat=material(case.shape,X,Y,case.scale)
    n=1+case.delta_n*mat; eps=n**2
    dt=.6*h
    # Gate and clocks are common in physical time; snap to nearest integrator step.
    capture=round(3.75/dt); switch=round(9./dt); end=round(16./dt)
    if case.boundary not in ("sponge","wide_sponge","reflecting"): raise ValueError("unknown boundary")
    rim=np.maximum(0,1.25-np.minimum(xlim-abs(X),ylim-abs(Y)))/1.25
    wall=9.*rim**2 if case.boundary!="reflecting" else np.zeros_like(X)
    medium=-np.log1p(-case.loss_per_L0)*mat/n
    # A common switched matched-load SURROGATE in the collection box.
    # Its dissipated work is energy delivered to an ideal readout, not a GW emitted in vacuum.
    load=np.where((X>=.5)&(X<1.75)&(abs(Y)<1),2.,0.)
    def pulse(shift):
        z=X+4+shift
        win=np.where(abs(z)<1.5,.5*(1+np.cos(np.pi*z/1.5)),0.)
        return win*np.cos(2*np.pi*case.frequency_Hz/F0*z)*np.exp(-.5*(Y/.75)**2)
    u,prev=pulse(0),pulse(dt)
    region=(abs(X)<1.75)&(abs(Y)<1.75)
    ia,ib=np.where(region.any(axis=1))[0][[0,-1]]
    ja,jb=np.where(region.any(axis=0))[0][[0,-1]]
    # Edge weights average the adjacent cell memberships for local energy.
    wx=.5*(region[1:].astype(float)+region[:-1]); wy=.5*(region[:,1:].astype(float)+region[:,:-1])
    def energies(a,b):
        kin=eps*((b-a)/dt)**2
        gx=np.diff(a,axis=0)*np.diff(b,axis=0)/h**2
        gy=np.diff(a,axis=1)*np.diff(b,axis=1)/h**2
        return (.5*h*h*(kin.sum()+gx.sum()+gy.sum()),
                .5*h*h*(kin[region].sum()+(gx*wx).sum()+(gy*wy).sum()))
    total0,stored0=energies(prev,u)
    norm=h*h*dt/total0
    losses=np.zeros(3);outflow=inflow=0.;local_abs=0.;exit_port=0.
    gamma=wall+medium
    snapshots=[]; stride=max(1,round(ppw/6))
    ledger_max=local_max=0.
    for step in range(end+1):
        if step==switch and enable_readout: gamma=gamma+load
        lap=-4*u
        lap[1:]+=u[:-1];lap[:-1]+=u[1:];lap[:,1:]+=u[:,:-1];lap[:,:-1]+=u[:,1:]
        lap[0]+=u[0];lap[-1]+=u[-1];lap[:,0]+=u[:,0];lap[:,-1]+=u[:,-1]
        nxt=(2*u-(1-.5*dt*gamma)*prev+(.6**2)*lap/eps)/(1+.5*dt*gamma)
        vel=(nxt-prev)/(2*dt)
        # Outward flux -u_t grad(u) at the four faces; sum the two signs separately.
        faces=[]
        for aa,bb,sign in [(ia-1,ia,1),(ib,ib+1,-1)]:
            s=slice(ja,jb+1)
            faces.append(sign*.5*(vel[aa,s]+vel[bb,s])*(u[bb,s]-u[aa,s]))
        for aa,bb,sign in [(ja-1,ja,1),(jb,jb+1,-1)]:
            s=slice(ia,ib+1)
            faces.append(sign*.5*(vel[s,aa]+vel[s,bb])*(u[s,bb]-u[s,aa]))
        exit_port+=np.maximum(faces[1][abs(y[ja:jb+1])<1.],0.).sum()*dt/total0
        flow=np.concatenate(faces)*dt/total0
        outflow+=np.maximum(flow,0).sum(); inflow-=np.minimum(flow,0).sum()
        w=eps*vel**2*norm
        losses[0]+=(medium*w).sum()
        losses[1]+=(wall*w).sum()
        if step>=switch and enable_readout: losses[2]+=(load*w).sum()
        local_abs+=(medium[region]*w[region]).sum()
        if step%stride==0 or step in (capture,switch-1,end):
            total,stored=energies(u,nxt);total/=total0;stored/=total0
            global_err=total+losses.sum()-1
            local_err=stored-stored0/total0+outflow-inflow+local_abs+losses[2]
            ledger_max=max(ledger_max,abs(global_err));local_max=max(local_max,abs(local_err))
            snapshots.append(dict(step=step,time_s=(step+.5)*dt/F0,stored=stored,total=total,
                                  outward=outflow,inward=inflow,outgoing_port=exit_port,absorbed=losses[0],
                                  boundary_sink=losses[1],released=losses[2],
                                  probe=u[ib-ppw, (ja+jb)//2],global_residual=global_err,local_residual=local_err))
        prev,u=u,nxt
    cap=next(r for r in snapshots if r["step"]==capture)
    gate=next(r for r in snapshots if r["step"]==switch-1)
    final=snapshots[-1]
    hold=[r for r in snapshots if capture<=r["step"]<switch]
    times=np.array([r["time_s"] for r in hold]); energy=np.array([r["stored"] for r in hold])
    target=cap["stored"]/np.e
    crossings=np.where((energy[:-1]>=target)&(energy[1:]<target))[0]
    tau=None
    if len(crossings):
        i=crossings[0];tau=times[i]-times[0]+(times[i+1]-times[i])*(energy[i]-target)/(energy[i]-energy[i+1])
    exposure=np.trapz(energy,times)
    incoming_after=final["inward"]-gate["inward"]
    # Exponential fit is an effective Q only when the tail is consistent with a single mode.
    loge=np.log(np.maximum(energy,1e-30));slope,inter=np.polyfit(times,loge,1)
    residual=loge-(inter+slope*times)
    r2=1-np.sum(residual**2)/max(1e-20,np.sum((loge-loge.mean())**2))
    # Nonuniform samples at gate points are interpolated before the probe spectrum.
    regular=np.linspace(times[0],times[-1],len(times))
    probe=np.interp(regular,times,[v["probe"] for v in hold])
    spec=abs(np.fft.rfft((probe-probe.mean())*np.hanning(len(probe))))**2
    ff=np.fft.rfftfreq(len(probe),regular[1]-regular[0])
    i=1+np.argmax(spec[1:]);peak=ff[i]
    near=spec[max(1,i-1):i+2].sum()/max(1e-30,spec[1:].sum())
    incoming_hold=gate["inward"]-cap["inward"]
    accepted=(slope<0 and r2>.98 and near>.9 and peak*(times[-1]-times[0])>=4 and
              -slope*(times[-1]-times[0])>1.5 and incoming_hold<.05*cap["stored"])
    return dict(shape=case.shape,frequency_Hz=case.frequency_Hz,delta_n=case.delta_n,loss_per_L0=case.loss_per_L0,
                scale=case.scale,design_side_m=2.8*case.scale*L0,material_area_m2=mat.sum()*(h*L0)**2,
                ppw=ppw,boundary=case.boundary,capture_time_s=cap["time_s"],gate_time_s=gate["time_s"],
                capture_fraction=cap["stored"],retained_at_gate=gate["stored"],tau_first_e_s=tau,
                hold_outward_rate_s=(gate["outward"]-cap["outward"])/exposure,
                hold_net_leak_rate_s=(gate["outward"]-cap["outward"]-incoming_hold)/exposure,
                release_per_incident=final["released"],
                outgoing_port_after_gate=final["outgoing_port"]-gate["outgoing_port"],
                outgoing_port_efficiency=(final["outgoing_port"]-gate["outgoing_port"])/(gate["stored"]+incoming_after),
                release_efficiency=final["released"]/(gate["stored"]+incoming_after),
                postgate_incoming=incoming_after,ringdown_R2=r2,probe_peak_Hz=peak,
                Q_equivalent=2*np.pi*case.frequency_Hz*tau if tau is not None else None,
                Q_fit=2*np.pi*peak/(-slope) if accepted else None,
                max_global_energy_residual=ledger_max,max_local_energy_residual=local_max),snapshots

def explore(out, frequency_Hz=100., delta_n=.4, loss_per_L0=.02,scale=1.,ppw=12,boundary="sponge"):
    rows=[];curves=[]
    for shape in ("vacuum",*SHAPES):
        obj=Case(shape,frequency_Hz,delta_n,loss_per_L0,scale,ppw,boundary)
        row,trace=simulate(obj)
        passive,_=simulate(obj,enable_readout=False)
        row["passive_outgoing_port_after_gate"]=passive["outgoing_port_after_gate"]
        row["passive_outgoing_port_efficiency"]=passive["outgoing_port_efficiency"]
        rows.append(row)
        curves.extend(dict(shape=shape,**t) for t in trace)
    for row in rows:
        row["capture_excess_at_gate_vs_vacuum"]=row["retained_at_gate"]-rows[0]["retained_at_gate"]
    records(out/"capacitor.csv",rows);records(out/"energy.csv",curves)
    from matplotlib import pyplot as plt
    fig,(a,b)=plt.subplots(2,1,figsize=(7,5),sharex=True)
    for sh in ("vacuum",*SHAPES):
        times=[t for t in curves if t["shape"]==sh];ts=[r["time_s"]*1e3 for r in times]
        a.plot(ts,[r["stored"] for r in times],label=sh);b.plot(ts,[r["released"] for r in times])
    for ax in (a,b): ax.axvline(rows[0]["gate_time_s"]*1e3,ls=":",color=".35")
    a.legend(fontsize=8,ncol=3);a.set_ylabel("Stored / incident");b.set_ylabel("Load / incident");b.set_xlabel("Time (ms)")
    fig.tight_layout();fig.savefig(out/"storage.png",dpi=150);plt.close(fig)
    return {r["shape"]:{k:r[k] for k in ("capture_fraction","tau_first_e_s","retained_at_gate","capture_excess_at_gate_vs_vacuum",
            "hold_net_leak_rate_s","release_efficiency","release_per_incident","outgoing_port_efficiency","passive_outgoing_port_efficiency","Q_equivalent","Q_fit")} for r in rows}

def _one(case):
    return simulate(case)[0]

def sweep(out,workers=2):
    from concurrent.futures import ProcessPoolExecutor
    from gph.common.constants import G
    cases=[Case(shape,f,n,loss,scale,12) for f,n,loss,scale in itertools.product(
        (80.,120.),(.15,.5),(0.,.04),(.85,1.15)) for shape in SHAPES]
    controls=[Case("vacuum",f,0.,0.,1.,12) for f in (80.,120.)]
    checks=[Case(shape,100.,.4,.02,1.,p,b) for shape in ("vacuum",*SHAPES)
            for p,b in [(12,"sponge"),(16,"sponge"),(24,"sponge"),(24,"wide_sponge"),(12,"reflecting")]]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        output=list(pool.map(_one,cases+controls+checks))
    scan,validation=output[:len(cases)],output[len(cases)+len(controls):]
    records(out/"factorial.csv",scan);records(out/"vacuum.csv",output[len(cases):len(cases)+len(controls)])
    records(out/"sensitivity.csv",validation)
    rows=[]
    for r in scan:
        other=[v for v in scan if all(v[k]==r[k] for k in ("frequency_Hz","delta_n","loss_per_L0","scale"))]
        assert len({v["material_area_m2"] for v in other})==1
        criteria=["retained_at_gate","release_per_incident"]
        dominated=any(all(s[k]>=r[k] for k in criteria) and any(s[k]>r[k] for k in criteria) for s in other)
        rows.append(dict(shape=r["shape"],frequency_Hz=r["frequency_Hz"],delta_n=r["delta_n"],
                         loss_per_L0=r["loss_per_L0"],scale=r["scale"],retained=r["retained_at_gate"],
                         useful_output=r["release_per_incident"],pareto_for_these_inputs=not dominated,
                         example_target_met=r["retained_at_gate"]>=.1 and r["release_efficiency"]>=.5,
                         required_index_ratio=r["delta_n"]/(G*5513/(2*np.pi*r["frequency_Hz"]**2))))
    records(out/"conditions.csv",rows)
    # Revisit the coarse-screen winners without claiming a continuous optimum.
    important={tuple(r[k] for k in ("frequency_Hz","delta_n","loss_per_L0","scale"))
               for criterion in ("retained_at_gate","release_per_incident")
               for r in [max(scan,key=lambda x:x[criterion])]}
    fine=[Case(sh,100.,.4,.02,1.,p) for sh in SHAPES for p in (32,48)]
    fine.extend(Case(sh,*args,p,"wide_sponge") for args in sorted(important) for sh in SHAPES for p in (24,32))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        fine_rows=list(pool.map(_one,fine))
    records(out/"fine_grid.csv",fine_rows)
    # Scale-only dust extrapolation held constant across this pulse band; nobody
    # has measured this causal index/loss/readout for terrestrial GW materials.
    tiny=G*5513/(2*np.pi*100**2)
    weak=[_one(Case(sh,100.,tiny,0.,1.,12)) for sh in ("vacuum",*SHAPES)]
    for r in weak: r["excess_gate_vs_vacuum"]=r["retained_at_gate"]-weak[0]["retained_at_gate"]
    records(out/"weak_contrast.csv",weak)
    return dict(factorial_cases=len(scan),numerical_controls=len(checks)+len(controls)+len(fine)+len(weak),
                maximum_retained=max(r["retained_at_gate"] for r in scan),
                maximum_output=max(r["release_per_incident"] for r in scan),
                illustrative_target_passes=int(sum(r["example_target_met"] for r in rows)),
                validated_Q_candidates=sum(r["Q_fit"] is not None for r in scan),
                max_global_residual=max(r["max_global_energy_residual"] for r in output+fine_rows+weak),
                max_local_residual=max(r["max_local_energy_residual"] for r in output+fine_rows+weak))
