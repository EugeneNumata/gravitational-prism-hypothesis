"""GW170814 conditional differential-phase diagnostic. No population upper limit."""
import tarfile
import numpy as np
import h5py
import lal
import lalsimulation as ls
from scipy.signal.windows import tukey
from scipy.special import logsumexp
from .catalog import CACHE, psds, DETECTORS
from gph.common.experiment import records

def calibration(event,site,f):
    with tarfile.open(CACHE/f"GWTC1_{event}_CalEnv.tar.gz") as t:
        m=next(m for m in t if m.isfile() and f"_{site[0]}_CalEnv.txt" in m.name)
        env=np.loadtxt(t.extractfile(m)).T
    return [np.interp(f,env[0],val) for val in [env[1],env[2],(env[6]-env[4])/2]]

def analyze(out,seed=20261218):
    event="GW170814"
    f,psd=psds(event)
    duration=round(1/np.diff(f)[0])
    fs=4096; N=duration*fs
    gps=1186741861.5
    with h5py.File(CACHE/f"{event}_GWTC-1.hdf5") as h:
        post=h["IMRPhenomPv2_posterior"][:]
    # Representative JOINT sample nearest median in masses and sky unit-vector space.
    ra,dec=post["right_ascension"],post["declination"]
    coords=np.column_stack((np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec),
                            post["m1_detector_frame_Msun"],post["m2_detector_frame_Msun"]))
    ix=np.argmin(np.sum(((coords-np.median(coords,axis=0))/np.maximum(np.std(coords,axis=0),1e-3))**2,axis=1))
    p=post[ix]; masses=[p[k]*lal.MSUN_SI for k in ("m1_detector_frame_Msun","m2_detector_frame_Msun")]
    hp,hc=ls.SimInspiralChooseFDWaveform(*masses,0,0,p["spin1"]*p["costilt1"],0,0,p["spin2"]*p["costilt2"],
           1e6*lal.PC_SI,np.arccos(p["costheta_jn"]),0,0,0,0,1/duration,20,512,30,None,ls.IMRPhenomD)
    geom=lal.LIGOTimeGPS(gps); gmst=lal.GreenwichMeanSiderealTime(geom)
    bins=np.arange(int(30*duration),int(350*duration)+1)
    freqs=bins/duration
    grid=np.arange(-480.,481.,8.)
    checks=[]; site_curves={}; rng=np.random.default_rng(seed)
    for site in psd:
        with h5py.File(CACHE/f"strain_{site}.hdf5") as data:
            start=data["meta/GPSstart"][()]
            epoch=gps+2-duration
            offset=round((epoch-start)*fs)
            segment=data["strain/Strain"][offset:offset+N]
            seconds=slice(int(np.floor(offset/fs)),int(np.ceil((offset+N)/fs)))
            for prefix,required in [("quality/simple/DQ",["DATA","CBC_CAT1","CBC_CAT2"]),
                                    ("quality/injections/Inj",["NO_CBC_HW_INJ"])]:
                names=list(data[prefix+"Shortnames"].asstr()[:])
                for flag in required:
                    if not np.all(data[prefix+"mask"][seconds] & (1<<names.index(flag))):
                        raise ValueError(f"{site}: {flag} failed")
        assert len(segment)==N and np.isfinite(segment).all()
        d=np.fft.rfft(segment*tukey(N,.125))[bins]/fs
        fp,fc=lal.ComputeDetAMResponse(DETECTORS[site].response,p["right_ascension"],p["declination"],0.,gmst)
        h=(fp*hp.data.data[bins]+fc*hc.data.data[bins])
        noise=np.interp(freqs,f,psd[site])
        mag,phase,sigma=calibration(event,site,freqs)
        # Convention here: envelopes act multiplicatively on the model. Eight smooth
        # surrogate curves + antithetic partners; true correlations are unpublished.
        nodes=np.geomspace(freqs[0],freqs[-1],6)
        draws=rng.normal(size=(8,len(nodes)))
        curves=[]
        delay=lal.TimeDelayFromEarthCenter(DETECTORS[site].location,p["right_ascension"],p["declination"],geom)
        tc=gps-epoch+delay
        times=np.arange(round((tc-.09)*fs),round((tc+.09)*fs)+1)
        # Grid maximization over independent arrival and complex amplitude per site.
        for z in np.vstack([draws,-draws]):
            templ=h*mag*np.exp(1j*(phase+sigma*np.interp(freqs,nodes,z)))
            norm=4/duration*np.sum(abs(templ)**2/noise)
            cross=4/duration*d*np.conj(templ)/noise
            spec=np.zeros((len(grid),N),complex)
            spec[:,bins]=cross[None,:]*np.exp(-1j*grid[:,None]/freqs)
            zt=np.fft.ifft(spec,axis=1)[:,times]*N
            curves.append(.5*np.max(abs(zt)**2,axis=1)/norm)
        # Inject a known arrival and signed curvature in noiseless frequency data.
        # Uses the same measured PSD, grid and independent complex-amplitude fit.
        nominal=h*mag*np.exp(1j*phase)
        injected={"H1":64., "L1":-32., "V1":0.}[site]
        t0=round(tc*fs)/fs
        fake=nominal*np.exp(1j*injected/freqs-2j*np.pi*freqs*t0)
        bank=np.zeros((len(grid),N),complex)
        bank[:,bins]=fake[None,:]*nominal.conj()/noise*np.exp(-1j*grid[:,None]/freqs)
        peak=grid[np.argmax(np.max(abs(np.fft.ifft(bank,axis=1)[:,times]),axis=1))]
        checks.append(dict(site=site,injected_Hz=injected,recovered_Hz=peak))
        assert peak==injected, (site,peak,injected)
        site_curves[site]=logsumexp(curves,axis=0)-np.log(len(curves))
    records(out/"noiseless_injection.csv",checks)
    records(out/"site_profiles.csv",[dict(A_Hz=a,**{k:v[i] for k,v in site_curves.items()}) for i,a in enumerate(grid)])
    # Profile common coefficient for H,L on a finite grid. Truncation is recorded.
    delta=[]; vals=[]; edge=[]
    for shift in range(1-len(grid),len(grid)):
        i=np.arange(max(shift,0),min(len(grid)+shift,len(grid)))
        j=i-shift
        sums=site_curves["H1"][i]+site_curves["L1"][j]
        best=np.argmax(sums)
        delta.append(shift*8.);vals.append(sums[best]);edge.append(i[best] in (0,len(grid)-1) or j[best] in (0,len(grid)-1))
    lr=2*(np.max(vals)-np.asarray(vals)); delta=np.asarray(delta)
    band=delta[lr<=3.84146]
    records(out/"HL_profile.csv",[dict(delta_A_Hz=d,twice_logL_drop=x,nuisance_on_edge=b) for d,x,b in zip(delta,lr,edge)])
    return dict(event=event,sample_index=int(ix),sites=list(site_curves),segment_start_GPS=epoch,
                f_min_Hz=30,f_max_Hz=350,profile_peak_Hz=delta[np.argmin(lr)],
                threshold_grid_min_Hz=band.min(),threshold_grid_max_Hz=band.max(),
                threshold_touches_nuisance_edge=bool(np.any(np.asarray(edge)[lr<=3.84146])),
                interpretation="Conditional profile diagnostic; no coverage-calibrated observational limit.")
