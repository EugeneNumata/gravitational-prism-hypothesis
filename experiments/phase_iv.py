"""Fixed-mass lens comparison. Run from the repository with python -m experiments.phase_iv."""
from pathlib import Path
import json
import time
import platform
import subprocess
import hashlib
import sys

import mpmath as mp
import numpy as np
import scipy
from scipy.constants import parsec
from gph.common.constants import c, G, SOLAR_MASS_TIME_S
from gph.common.experiment import ROOT, RESULTS, records, json_native
from gph.earth_gw_core.lensing import (aligned_point, thin, sections, layers,
                                      tilted_aperture, gauss, clumps, disk, sphere)

D = 1000*parsec
M = c**3/(80*np.pi*G)
RE = np.sqrt(4*G*M*D/c**2)
APERTURE = .025
PLANAR = ('sphere','disk','ring','binary','u')
DEPTH = ('bay','cylinder','cone','annular')
RADII = (.70,.85,1.,1.15,1.30,1.45)
TRAIN = (10.,30.,60.)
TEST = tuple(range(8,57,4))
PROBE = (16,32,48)


def receiver(n=12, offset=0.):
    x, weights = gauss(n)
    if offset == 0:
        return APERTURE*np.sqrt((1+x)/2), weights/2
    # Annular overlap weight for a disk shifted by offset > its radius.
    a = (1+x)*np.pi/2
    r = offset-APERTURE*np.cos(a)
    fraction = np.arccos(np.clip((r*r+offset**2-APERTURE**2)/(2*r*offset),-1,1))/np.pi
    return r, weights*np.pi*r*fraction*np.sin(a)/APERTURE


def mean_disk(field, weights):
    return weights @ np.mean(abs(field.reshape(len(weights),-1))**2,axis=1)


def stacks(sizes):
    designs = {s:sections(s,sizes[s]) for s in DEPTH}
    designs['bay_reversed'] = designs['bay'][::-1]
    designs['cone_reversed'] = designs['cone'][::-1]
    return designs


def tune(out):
    y, weights = receiver()
    rows = []
    for w in TRAIN:
        for shape in PLANAR:
            for a in ((.25,.40,.55,.70,.85) if shape in ('binary','u') else RADII):
                field = thin(w,y,shape,a)
                rows.append(dict(w=w,shape=shape,size=a,mean=mean_disk(field,weights)))
        designs = {(s,a):sections(s,a) for s in DEPTH for a in RADII}
        # String keys keep the projected controls separate.
        keys = {f'{s}-{a}':v for (s,a),v in designs.items()}
        received = layers(w,y,keys)
        for s,a in designs:
            rows.append(dict(w=w,shape=s,size=a,mean=mean_disk(received[f'{s}-{a}'],weights)))
    records(out/'training.csv', rows)
    sizes = {}
    for s in PLANAR+DEPTH:
        candidates = {}
        for row in rows:
            if row['shape']==s:
                a = row['size']
                candidates[a] = candidates.get(a,0.)+row['mean']
        sizes[s] = max(candidates,key=candidates.get)
    (out/'selected.json').write_text(json.dumps(sizes,indent=2)+'\n')
    return sizes


def analytic_point(w, y):
    with mp.workdps(40):
        return np.array([aligned_point(w)*float(abs(mp.hyp1f1(.5j*w,1,.5j*w*r*r))**2) for r in y])


def evaluate(w,sizes,level,extent,n):
    y, weights = receiver(n)
    y = np.r_[0.,y]
    fields = {s:thin(w,y,s,sizes.get(s,0.),level,extent)
              for s in ('point','vacuum')+PLANAR}
    multi = layers(w,y,stacks(sizes),level,extent)
    fields.update({('vacuum_stack' if s=='vacuum' else s):a for s,a in multi.items()})
    return {s:(mean_disk(a[1:],weights), abs(a.ravel()[0])**2) for s,a in fields.items()}


def compare(out,sizes):
    rows = []
    for w in [*TEST,*np.logspace(-3,2,11)]:
        group = 'test' if w in TEST else 'scan'
        print(group, w, flush=True)
        coarse = evaluate(w,sizes,0,7.,8)
        fine = evaluate(w,sizes,1,7.,12)
        wider = evaluate(w,sizes,1,9.,12)
        # A second radial and angular refinement for the non-axisymmetric lenses.
        y, weights = receiver(16)
        exact = weights @ analytic_point(w,y)
        for s,(mean,central) in fine.items():
            grid = abs(coarse[s][0]/mean-1)
            tail = abs(wider[s][0]/mean-1)
            extra = 0.
            if s in ('u','binary'):
                extra = abs(mean_disk(thin(w,y,s,sizes[s],2),weights)/mean-1)
            residual = max(abs(fine['vacuum'][0]-1),abs(fine['vacuum_stack'][0]-1),
                           abs(fine['point'][1]/aligned_point(w)-1), abs(fine['point'][0]/exact-1))
            passed = max(grid,tail,extra)<.01 and residual<1.e-6
            rows.append(dict(group=group,w=w,frequency_Hz=10*w,shape=s,aperture_mean=mean,
                             point_exact_mean=exact,ratio=mean/exact,axis_intensity=central,
                             axis_point_ratio=central/aligned_point(w),flux_W_m2_for_unit_input=mean,
                             received_W_for_unit_input=mean*np.pi*(2*RE*APERTURE)**2,
                             grid_change=grid,extent_change=tail,extra_refinement=extra,
                             benchmark_error=residual,accepted=passed))
    records(out/'sweep.csv',rows)
    summary = []
    for s in fine:
        subset = [r for r in rows if r['group']=='test' and r['shape']==s]
        mean = np.mean([r['aperture_mean'] for r in subset])
        ratio = mean/np.mean([r['point_exact_mean'] for r in subset])
        ok = all(r['accepted'] for r in subset)
        verdict = 'unresolved' if not ok else 'higher' if ratio>1.01 else 'lower' if ratio<.99 else 'tie'
        summary.append(dict(shape=s,band_mean=mean,band_ratio=ratio,
                            wins=sum(r['ratio']>1.01 and r['accepted'] for r in subset),
                            accepted_lines=sum(bool(r['accepted']) for r in subset),
                            verdict=verdict))
    records(out/'band.csv',summary)
    return rows,summary


def peak_metrics(y, intensities):
    image = intensities.reshape(len(y),-1)
    i,j = np.unravel_index(np.argmax(image),image.shape)
    angle = 2*np.pi*j/image.shape[1]
    profile = np.mean(image,axis=1)
    k = np.argmax(profile)
    half = profile[k]/2
    below = np.flatnonzero(profile<half)
    left = below[below<k]
    right = below[below>k]
    def crossing(a,b):
        return y[a]+(y[b]-y[a])*(half-profile[a])/(profile[b]-profile[a])
    lower = crossing(left[-1],left[-1]+1) if left.size else 0.
    upper = crossing(right[0]-1,right[0]) if right.size else None
    width = None if upper is None else upper-lower if left.size else 2*upper
    return dict(peak_amplitude=np.sqrt(image[i,j]),peak_intensity=image[i,j],
                peak_x_yunits=y[i]*np.cos(angle),peak_y_yunits=y[i]*np.sin(angle),
                peak_on_search_boundary=i==len(y)-1,radial_peak_y=y[k],
                half_width_inner_y=lower,half_width_outer_y=upper,
                fwhm_y=width,fwhm_observer_m=None if width is None else 2*RE*width)


def profiles(out,sizes):
    peaks, angles, profiles = [], [], []
    designs = stacks(sizes)
    for w in PROBE:
        y = np.linspace(0.,.30,121)
        fields = layers(w,y,designs)
        for s in PLANAR+('point',):
            fields[s] = thin(w,y,s,sizes.get(s,0.))
        for s,field in fields.items():
            if s=='vacuum':
                continue
            intensity = abs(field)**2
            peak = peak_metrics(y,intensity)
            peaks.append(dict(w=w,shape=s,**peak,
                              peak_over_point=peak['peak_intensity']/aligned_point(w)))
            profiles.extend(dict(w=w,shape=s,y=offset,azimuthal_mean_I=val)
                            for offset,val in zip(y,intensity.reshape(len(y),-1).mean(axis=1)))
        y_shift, weights = receiver(24,.05)
        reference = weights@analytic_point(w,y_shift)
        for s in ('point',)+PLANAR:
            value = mean_disk(thin(w,y_shift,s,sizes.get(s,0.)),weights)
            a, b = receiver(16,.05)
            alt = mean_disk(thin(w,a,s,sizes.get(s,0.),0),b)
            angles.append(dict(w=w,shape=s,offset=.05,mean=value,ratio=value/reference,
                               resolution_change=abs(alt/value-1),mode_change=None))
        y0, weights0 = receiver()
        tilted = tilted_aperture(w,y0,designs,.05)
        coarse = tilted_aperture(w,y0,designs,.05,0)
        for s,(full,partial) in tilted.items():
            value = weights0@full
            angles.append(dict(w=w,shape=s if s!='vacuum' else 'vacuum_stack',offset=.05,
                               mean=value,ratio=value/reference,
                               resolution_change=abs(weights0@coarse[s][0]/value-1),
                               mode_change=abs(weights0@partial/value-1)))
        print('profiles and incident shifts', w, flush=True)
    records(out/'peaks.csv',peaks)
    records(out/'tilted.csv',angles)
    records(out/'profiles.csv',profiles)


def energy_test(out,sizes):
    """Separate finite-power Gaussian test on the real plane. Unitary FFT steps."""
    from scipy.fft import fft2, ifft2, fftfreq
    rows = []
    w = 32.
    for n,half in [(384,6.),(768,6.),(1024,8.)]:
        dx = 2*half/n
        axis = (np.arange(n)-n/2+.5)*dx
        x,y = axis[:,None],axis[None,:]
        r = np.hypot(x,y)
        k = 2*np.pi*fftfreq(n,dx)
        k2 = k[:,None]**2+k[None,:]**2
        for name in ('vacuum','point')+PLANAR+DEPTH:
            if name in DEPTH:
                screens = [(z,disk(r,a,b)/5) for z,(a,b) in
                           zip(np.linspace(-.90,.90,5),sections(name,sizes[name]))]
            else:
                if name in ('binary','u'):
                    centers, a = clumps(name,sizes[name])
                    potential = sum(sphere(np.hypot(x-p,y-q),a) for p,q in centers)/len(centers)
                elif name=='sphere':
                    potential = sphere(r,sizes[name])
                elif name in ('disk','ring'):
                    potential = disk(r,sizes[name],0. if name=='disk' else .72*sizes[name])
                else:
                    potential = np.log(r) if name=='point' else np.zeros_like(r)
                screens = [(0.,potential)]
            field = np.exp(-.5*(r/.80)**2).astype(complex)
            initial = np.sum(abs(field)**2)*dx**2
            residual = 0.
            for j,(z,psi) in enumerate(screens):
                field *= np.exp(-1j*w*psi)
                distance = (screens[j+1][0] if j+1<len(screens) else 2.)-z
                field = ifft2(fft2(field)*np.exp(-.5j*k2*distance/w))
                residual = max(residual,abs(np.sum(abs(field)**2)*dx**2/initial-1))
            rows.append(dict(w=w,shape=name,grid=n,half_width=half,
                             relative_power_residual=residual,
                             outer_strip_fraction=np.sum(abs(field[r>.9*half])**2)*dx**2/initial))
    records(out/'energy.csv',rows)


def depth_controls(out, sizes):
    rows = []
    y, weight = receiver()
    for w in PROBE:
        for count in (3,5,7):
            for depth in (.9,1.8):
                designs = {s:sections(s,sizes[s],count) for s in DEPTH}
                designs['bay_reversed'] = designs['bay'][::-1]
                designs['same_radius_annular'] = sections('annular',sizes['bay'],count)
                designs['same_radius_cylinder'] = sections('cylinder',sizes['bay'],count)
                values = layers(w,y,designs,depth=depth)
                for s in designs:
                    actual = mean_disk(values[s],weight)
                    flat = mean_disk(values[s+'_flat'],weight)
                    rows.append(dict(w=w,shape=s,planes=count,depth_over_D=depth,
                                     aperture_mean=actual,projected=flat,ratio_to_projection=actual/flat,
                                     point_ratio=actual/(weight@analytic_point(w,y)),
                                     vacuum_max_error=max(abs(values['vacuum']-1))))
    records(out/'depth.csv',rows)


def aperture_checks(out, sizes):
    """Post-selection diagnostic, with each shape held fixed."""
    rows = []
    names = ('point','sphere','disk','ring')
    for w in PROBE:
        nodes, weights = gauss(32)
        apertures = (.005,.025,.050,.10,.20)
        y = np.concatenate([radius*np.sqrt((1+nodes)/2) for radius in apertures])
        fields = layers(w,y,stacks(sizes))
        for s in names:
            fields[s] = thin(w,y,s,sizes.get(s,0.)).ravel()
        values = {s:abs(a.reshape(len(apertures),-1))**2@(weights/2) for s,a in fields.items()}
        for s,val in values.items():
            for i,radius in enumerate(apertures):
                rows.append(dict(shape=s,w=w,radius_y=radius,mean=val[i],
                                 ratio_to_point=val[i]/values['point'][i]))
    records(out/'apertures.csv',rows)


def potentials(out,sizes):
    """On-axis Poisson Green integral for the finite mass layers, Phi(infinity)=0.

    For a slice at distance d, integrate 2R dR/sqrt(R²+d²) analytically.
    Keep the rationalized form at large separation. Slabs are symmetric about
    the lens planes; their column densities generate the log phase screens.
    """
    thickness = .01*RE
    nodes, weights = gauss(32)
    rows, configs = [], []
    for name, stack in stacks(sizes).items():
        z = np.linspace(-.90,.90,len(stack))*D
        probe = np.unique(np.r_[np.linspace(-1.,1.,201)*D, z, z+RE, z-RE])
        phi = np.zeros(len(probe))
        bound = 0.
        for center,(a,b) in zip(z,stack):
            surface_density = M/len(stack)/(np.pi*RE**2*(a**2-b**2))
            configs.append(dict(shape=name,z_D=center/D,outer_RE=a,inner_RE=b,
                                mass_kg=M/len(stack),rho_kg_m3=surface_density/thickness,
                                thickness_m=thickness))
            # Split at the center to resolve the |d| cusp of a filled cylinder.
            for sign in (-1.,1.):
                d = (probe-center)[:,None]+sign*thickness*(nodes+1)/4
                average = 1/(np.hypot(a*RE,d)+np.hypot(b*RE,d))
                phi -= 2*G*M/len(stack)*(average@(weights/4))
            # Rearrange each sheet into a filled disk of equal area at the probe.
            bound += 2*G*M/len(stack)/(RE*np.sqrt(a*a-b*b)*c**2)
        rows.extend(dict(shape=name,z_D=position/D,Phi_m2_s2=value,
                         n_eff_minus_one=-2*value/c**2,upper_bound_abs_Phi_over_c2=bound)
                    for position,value in zip(probe,phi))
    records(out/'geometry.csv',configs)
    records(out/'potential.csv',rows)


def manifest(out):
    files = [Path(__file__),ROOT/'gph/earth_gw_core/lensing.py',ROOT/'docs/PHASE_IV_PROTOCOL.md']
    data = dict(source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in files},
                git_head=(subprocess.check_output(['git','rev-parse','HEAD'],text=True,cwd=ROOT).strip()
                          if (ROOT/'.git').exists() else None),
                python=sys.version, platform=platform.platform(), scipy=scipy.__version__,
                numpy=np.__version__, mpmath=mp.__version__, seed=None,
                source_z_m=-2*D, observer_z_m=2*D, total_mass_kg=M,
                mass_solar=G*M/c**3/SOLAR_MASS_TIME_S, einstein_radius_m=RE,
                aperture_radius_m=2*APERTURE*RE, training_w=TRAIN, evaluation_w=TEST,
                probe_w=PROBE, initial_w=list(np.logspace(-3,2,11)), no_lens_flux_W_m2=1.,
                waveform='Equal incident fluence per frequency, time-integrated or beat averaged',
                approximation='static weak-field paraxial propagation, no cosmological redshift')
    (out/'input.json').write_text(json.dumps(data,indent=2,default=json_native)+'\n')


def main():
    out = RESULTS/'phase_iv_replays'/time.strftime('%Y%m%d-%H%M%S')
    out.mkdir(parents=True,exist_ok=False)
    manifest(out)
    sizes = tune(out)
    compare(out,sizes)
    profiles(out,sizes)
    depth_controls(out,sizes)
    energy_test(out,sizes)
    aperture_checks(out,sizes)
    potentials(out,sizes)
    print(out.relative_to(ROOT), flush=True)


if __name__ == '__main__':
    main()
