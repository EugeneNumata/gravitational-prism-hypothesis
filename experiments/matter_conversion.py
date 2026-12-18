"""Series I. Material-constrained bulk propagation and an independent resonant receiver."""
import csv
from collections import Counter
import numpy as np
from gph.common.constants import G,c
from gph.common.experiment import ROOT,records
from gph.relativity_mat_core.conversion import SOLIDS,BAR_F,BAR_L,AREA,shear_response,cw,burst,antenna
from gph.wave_optics_engine.material_bridge import projected_response,stack_reflection
from gph.common.material_response import MaterialResponse
from gph.wave_optics_engine.capacitor import SHAPES

def propagation(out,frequency_Hz,loss_tangent,boost_factor):
    rows=[]; stacks=[]; fields=[]; gaps=[]
    for solid in SOLIDS:
        # An assumed loss tangent at 100 Hz defines one Kelvin-Voigt viscosity for each sweep.
        eta=solid.shear*loss_tangent/(2*np.pi*100)
        for f in sorted(set([80.,100.,120.,frequency_Hz,BAR_F])):
            w=2*np.pi*f;k=w/c
            chi,d=shear_response(solid,f,eta)
            rows.append(dict(material=solid.name,f_Hz=f,rho_kg_m3=solid.density,mu_Pa=solid.shear,
                             assumed_eta_Pa_s=eta,transverse_sound_m_s=np.sqrt(solid.shear/solid.density),
                             chi_real=chi.real,chi_imag=chi.imag,dn_real=d.real,dn_imag=d.imag,
                             interface_R=abs(d/(2+d))**2,slab_1m_R=stack_reflection(d,f,1.,0.,1),
                             bulk_one_m_energy_loss=-np.expm1(-2*k*d.imag),kL_bar=k*BAR_L))
        f=frequency_Hz
        chi,d=shear_response(solid,f,eta)
        for shape in SHAPES:
            for res in (12,24):
                response=MaterialResponse(d,1.,.15,"homogeneous isotropic TT component; finite mask is a scalar surrogate",
                        solid.name+" nominal shear and assumed Kelvin-Voigt loss")
                fields.append(dict(material=solid.name,f_Hz=f,boost_factor=1.,dn_phys_real=d.real,
                                   dn_phys_imag=d.imag,**projected_response(response,f,shape,res)))
        for count in (1,4,16,64):
            for design,thickness,gap in [("quarter_wave",c/(4*f),c/(4*f)),
                                         ("fixed_one_m",.5/count,.5/count)]:
                stacks.append(dict(material=solid.name,design=design,count=count,f_Hz=f,
                                   thickness_m=thickness,gap_m=gap,length_m=count*thickness+(count-1)*gap,
                                   reflected_fraction=stack_reflection(d,f,thickness,gap,count)))
    records(out/"materials.csv",rows);records(out/"stacks.csv",stacks);records(out/"projected_fields.csv",fields)
    original=ROOT/"results/runs/storage_scan-7e92e40e01cc/conditions.csv"
    with original.open() as stream: settings=list(csv.DictReader(stream))
    conditions=Counter((float(s["frequency_Hz"]),float(s["delta_n"]),float(s["loss_per_L0"])) for s in settings)
    for (f,dn,loss),count in sorted(conditions.items()):
        k=2*np.pi*f/c; ni=-np.log1p(-loss)/(2*k*(c/100))
        required_chi=(2*dn+dn**2-ni**2)+2j*(1+dn)*ni
        scale=c*c*(2*np.pi*f)**2/(16*np.pi*G)
        for solid in SOLIDS:
            eta=solid.shear*loss_tangent/(2*np.pi*100)
            _,d=shear_response(solid,f,eta)
            gaps.append(dict(material=solid.name,f_Hz=f,virtual_dn=dn,loss_per_L0=loss,
                        prior_cases=count,required_shear_real_Pa=-scale*required_chi.real,
                        required_eta_Pa_s=scale*required_chi.imag/(2*np.pi*f),
                        index_magnitude_gap=dn/abs(d.real),required_improvement=abs(complex(dn,ni))/abs(d) if d else None,
                        opposite_real_sign=np.sign(d.real)!=np.sign(dn),
                        source="storage_scan-7e92e40e01cc/conditions.csv"))
    records(out/"inverse.csv",gaps)
    lifetime=[]
    for f in (80.,120.):
        # Previous scan set a candidate goal at 10% of incident energy by the readout gate.
        hold=.09-.0375
        tau=hold/np.log(10.) # optimistic: capture fraction at start = 1
        required=np.exp(-.01/tau) # previous guide example: one 0.01 s round trip
        _,dn=shear_response(SOLIDS[0],f,SOLIDS[0].shear*loss_tangent/(2*np.pi*100))
        R=abs(dn/(2+dn))**2
        lifetime.append(dict(f_Hz=f,minimum_tau_s=tau,trip_s=.01,min_trip_survival=required,
            one_mirror_R_required=required,interface_R_model=R,mirror_R_gap=required/R,
            allowable_total_trip_loss=1-required))
    records(out/"holding_requirements.csv",lifetime)
    mp_error=precision_suite(out,frequency_Hz,SOLIDS[0].shear*loss_tangent/(2*np.pi*100),boost_factor)
    # Two independent theory-level checks; neither coefficient is an authorized material index.
    quantum=[dict(theory="Minter Eq 45",variable="omega_over_rolloff",value=x,
                  output="hypothetical_reflectivity",result=1/(1+x*x)) for x in (.1,1.,10.)]
    quantum.extend(dict(theory="Minter Eq 48",variable="frequency_Hz",value=f,
                        output="minimum_lateral_size_m",result=c/f) for f in (100.,BAR_F,1e10))
    quantum.extend(dict(theory="unitary Fermi gas, natural units",variable="number_density_ratio_fixed_mass",
                        value=x,output="kappa_relative_to_reference",result=x) for x in (.5,1.,2.))
    records(out/"quantum_checks.csv",quantum)
    first=next(r for r in rows if r["f_Hz"]==frequency_Hz)
    return dict(reference_R_relative_error=mp_error,silica_dn_real=first["dn_real"],silica_interface_R=first["interface_R"],
                silica_1m_R=first["slab_1m_R"],prior_cases_accounted_for=sum(conditions.values()),
                min_index_gap=min(g["index_magnitude_gap"] for g in gaps),
                max_index_gap=max(g["index_magnitude_gap"] for g in gaps))

def receiver(out,drive_Hz,strain_peak,intrinsic_Q,load_ratio,control_W,burst_s,cooling_W):
    base=cw(drive_Hz,strain_peak,intrinsic_Q,load_ratio,control_W,cooling=cooling_W)
    pulse=burst(drive_Hz,strain_peak,intrinsic_Q,load_ratio,control_W,burst_s,cooling_W)
    records(out/"steady.csv",[base]);records(out/"burst.csv",[pulse])
    width=BAR_F*(1+load_ratio)/intrinsic_Q
    detuning=[cw(f,strain_peak,intrinsic_Q,load_ratio,control_W,cooling=cooling_W) for f in
              sorted(set([100.,drive_Hz,*[BAR_F+x*width for x in (-10,-1,-.5,0,.5,1,10)]]))]
    records(out/"detuning.csv",detuning)
    records(out/"load_sweep.csv",[dict(load_ratio=r,**cw(drive_Hz,strain_peak,intrinsic_Q,r,control_W,cooling=cooling_W))
                                  for r in (0.,.1,1.,10.,100.)])
    records(out/"tensor_projection.csv",[dict(theta_deg=t,psi_deg=p,projection_plus=antenna(np.radians(t),np.radians(p)))
                                          for t,p in ((0,0),(90,0),(90,45),(90,90),(45,0))])
    _,index=shear_response(SOLIDS[0],drive_Hz,0.)
    direct_R=stack_reflection(index,drive_Hz,1.,0.,1)
    records(out/"pathways.csv",[
        dict(path="direct, one metre of silica (ideal infinite slab)",incident_reference_W=base["incident_W"],
             quantity="reflected_W_scaled_to_same_area",value_W=base["incident_W"]*direct_R,
             interpretation="Plane-wave flux scaled by 1.8 m2; finite-device capture, retention and retrieval undetermined."),
        dict(path="indirect, bar with resistive readout",incident_reference_W=base["incident_W"],
             quantity="gross_load_W",value_W=base["load_W"],interpretation="Coherent steady-state circuit model."),
        dict(path="indirect, after overhead",incident_reference_W=base["incident_W"],
             quantity="net_W",value_W=base["net_W"],interpretation="Subtracts the specified continuous auxiliary power.")])
    checks=engineering(out,drive_Hz,strain_peak,intrinsic_Q,load_ratio,control_W,cooling_W,burst_s)
    return dict(**checks,frequency_Hz=drive_Hz,incident_flux_W_m2=base["incident_W"]/AREA,
                capture_fraction=base["capture_fraction"],mechanical_W=base["mode_input_W"],
                load_W=base["load_W"],net_W=base["net_W"],control_to_gross=base["control_to_gross"],
                break_even_strain=base["break_even_strain"],rise_s=base["amplitude_rise_s"],
                burst_load_J=pulse["load_J"],burst_net_J=pulse["net_J"],burst_balance_rel=pulse["balance_rel"])

def precision_suite(out,f,eta,boost):
    """Uniform material: 80-digit independent transfer matrix, causal relaxation and contrast scan."""
    import json
    import mpmath as mp
    from gph.relativity_mat_core.conversion import relaxing_modulus
    solid=SOLIDS[0];chi,d=shear_response(solid,f,eta)
    validity="flat local background, isotropic TT response, linear strain, normal incidence, homogeneous bulk"
    provenance="Corning HPFS datasheet shear; Thorne eq 5.74; assumed Kelvin-Voigt viscosity"
    response=MaterialResponse(d,boost,.15,validity,provenance)
    (out/"response.json").write_text(json.dumps(response.record(),indent=2)+"\n")
    # Use direct sqrt, exp and interface recursion at 80 digits, even when binary64 rounds n to 1.
    with mp.workdps(80):
        w=2*mp.pi*mp.mpf(str(f));k=w/int(c)
        n=mp.sqrt(1-16*mp.pi*mp.mpf(str(G))*(mp.mpf(str(solid.shear))-1j*w*mp.mpf(str(eta)))/(int(c)**2*w*w))
        def transfer(n,d):
            phase=k*n*d
            return mp.matrix([[mp.cos(phase),1j*mp.sin(phase)/n],[1j*n*mp.sin(phase),mp.cos(phase)]])
        thickness=1.;gap=.25;count=16
        M=transfer(n,thickness)
        for _ in range(count-1): M=transfer(n,thickness)*transfer(1,gap)*M
        # Forward state maps left to right, outgoing right derivative/(ik) equals field.
        rr=(M[1,0]+M[1,1]-M[0,0]-M[0,1])/(M[0,0]-M[0,1]-M[1,0]+M[1,1])
        ref=float(abs(rr)**2)
        prec=dict(dps=80,dn_real=mp.nstr(mp.re(n-1),60),dn_imag=mp.nstr(mp.im(n),60),
                  transfer_R=mp.nstr(abs(rr)**2,60),double_relative_error=abs(stack_reflection(d,f,1,.25,16)/ref-1))
    (out/"precision.json").write_text(json.dumps(prec,indent=2)+"\n")
    scans=[]
    for fac in sorted(set([0.,1.,1e4,1e8,boost,*[amp/abs(d) for amp in (1e-5,.001,.03,.15,.4)]])):
        trial=MaterialResponse(d,fac,.15,validity,provenance)
        sim=trial.delta_n_sim
        r=projected_response(trial,f,"ring",12)
        scans.append(dict(boost=fac,dn_phys_real=d.real,dn_sim_real=sim.real,dn_sim_imag=sim.imag,
                          reflected_fraction=r["reflected_fraction"],scattered_peak=r["scattered_peak"]))
    reference=next(r for r in scans if r["boost"]==1.)
    for row in scans:
        fac=row["boost"]
        mismatch=abs(row["scattered_peak"]/(fac*reference["scattered_peak"])-1) if fac else 0.
        row.update(amplitude_departure=mismatch,within_1pct_perturbation=mismatch<=.01)
    records(out/"boost.csv",scans)
    # Positive viscoelastic relaxation and inverse-frequency loss sum rule.
    tau=1/(2*np.pi*f); increment=.1*solid.shear
    z=np.geomspace(1e-8,1e8,4001)
    M=relaxing_modulus(z/tau,solid.shear,increment,tau)
    ratio=np.trapz(-M.imag,np.log(z))*2/(np.pi*increment)
    # Illustrative anisotropic TT block in a fixed direction. Eigenpolarizations decouple only in their own basis.
    rot=np.array([[np.cos(.3),-np.sin(.3)],[np.sin(.3),np.cos(.3)]])
    projected=rot@np.diag([relaxing_modulus(1/tau,solid.shear,increment,tau),
                            relaxing_modulus(1/tau,1.2*solid.shear,2*increment,tau)])@rot.T
    records(out/"causal_tensor.csv",[dict(KK_integral_over_increment=ratio,passive_loss_eigen_min_Pa=np.linalg.eigvalsh(-projected.imag).min(),
            pole_imag_rad_s=-1/tau,mu_plus_cross_real_Pa=projected[0,1].real,mu_plus_cross_imag_Pa=projected[0,1].imag)])
    return prec["double_relative_error"]

def engineering(out,f,h,Q,load,control,cooling,pulse):
    from scipy.constants import Boltzmann
    from gph.relativity_mat_core.conversion import piezo,sphere_modes,bar_radiation_gamma,BAR_MASS,LEFF
    base=cw(f,h,Q,load,control,cooling=cooling)
    gain=base["load_W"]
    rows=[]
    for net in (1e-12,1e-9,1e-6,1e-3,1.):
        gross=net+control+cooling
        factor=gross/gain if gain else None
        rows.append(dict(target_net_W=net,required_gross_W=gross,gross_gain_needed=factor,
                         gross_only_target_W=net,gross_only_gain=net/gain if gain else None,
                         gross_only_h_required=h*np.sqrt(net/gain) if gain else None,
                         h_required=h*np.sqrt(factor) if factor else None,
                         required_modal_mL2_multiplier=factor,
                         length_fixed_mass_and_tuning_m=BAR_L*np.sqrt(factor) if factor else None,
                         number_independent_receivers_shared_overhead=np.ceil(factor) if factor else None,
                         kL_of_formal_length=(2*np.pi*f/c)*BAR_L*np.sqrt(factor) if factor else None,
                         cross_section_required_m2=gross/(base["incident_W"]/AREA*(gain/base["absorbed_W"])) if gain else None))
    records(out/"targets.csv",rows)
    records(out/"sphere.csv",[r for fr in (f,3213.623) for r in sphere_modes(.7,.4,.2,fr,h)])
    piezos=[piezo(f,h,Q,1e-9,.001,R,1e-3) for R in (1e3,1/(2*np.pi*f*1e-9),1e8)]
    records(out/"piezo.csv",piezos)
    records(out/"noise.csv",[dict(T_K=T,intrinsic_Q=q,one_sided_thermal_force_N_per_sqrtHz=np.sqrt(4*Boltzmann*T*BAR_MASS*2*np.pi*BAR_F/q),
           equilibrium_mode_J=Boltzmann*T,loaded_bandwidth_Hz=BAR_F*(1+load)/q,
           reradiation_gamma_per_s=bar_radiation_gamma(),rise_s=cw(BAR_F,h,q,load,control)["amplitude_rise_s"])
           for T in (4.,300.) for q in (1e4,1e6,1e8)])
    chirp=burst(f,h,Q,load,control,pulse,cooling,sweep_Hz=min(100.,f))
    records(out/"chirp.csv",[chirp])
    return dict(chirp_load_J=chirp["load_J"],chirp_net_J=chirp["net_J"],mode_reradiation_gamma_s=bar_radiation_gamma())
