"""Category L. Run three independent diagnostics with explicit validity boundaries."""
from matplotlib import pyplot as plt
import numpy as np
from gph.common.constants import c, G
from gph.common.experiment import records
from gph.relativity_mat_core.curvature import crossed_waves, gain_scan, sandwich
from gph.relativity_mat_core.brill import initial_slice


def waves(out, frequency_Hz, strain_peak, half_angle_deg, max_flux_gain, cycles):
    f, h = frequency_Hz, strain_peak
    stress, pattern = crossed_waves(f, h, half_angle_deg)
    records(out/'interference.csv', pattern)
    records(out/'isaacson.csv', [
        dict(mu=i, nu=j, T_upper_J_m3=stress[i,j],
             effective_R_upper_m2_inv=8*np.pi*G*stress[i,j]/c**4)
        for i in range(4) for j in range(4)])
    area = (1.e4*c/f)**2
    gains = gain_scan(f, h, area, max_flux_gain)
    records(out/'ray_tubes.csv', gains)
    pulses = [sandwich(peak, f, cycles, step) for peak in (h, 1.e-6, 1.e-4, 1.e-3)
              for step in (12, 24, 48)]
    records(out/'pulse.csv', pulses)
    figure, axes = plt.subplots(1, 2, figsize=(10, 3.8), layout='constrained')
    x = np.array([r['x_m'] for r in pattern])/1.e6
    axes[0].plot(x, [r['strain_rate_squared_over_single'] for r in pattern], color='#006b67')
    axes[0].axhline(2, color='#9a4327', linestyle='--', label='Fringe mean')
    axes[0].set(xlabel='Transverse coordinate (1000 km)', ylabel='Relative squared strain rate',
                title='Two coherent TT waves')
    axes[0].legend()
    factors = [r['flux_gain'] for r in gains]
    for key, label in [('tidal_peak_per_s2','Peak tidal acceleration per length'),
                       ('effective_R00_m2_inv','Averaged Ricci component')]:
        axes[1].loglog(factors, [r[key]/gains[0][key] for r in gains], label=label)
    axes[1].set(xlabel='Assumed flux gain', ylabel='Ratio to incident value',
                title='Fixed-power ray tube')
    axes[1].legend(fontsize=8)
    figure.savefig(out/'curvature.png', dpi=150)
    plt.close(figure)
    power = np.array([r['power_W'] for r in gains])
    return dict(single_wave_flux_W_m2=gains[0]['mean_flux_W_m2'],
                single_wave_tidal_peak_per_s2=gains[0]['tidal_peak_per_s2'],
                single_wave_effective_R00_m2_inv=gains[0]['effective_R00_m2_inv'],
                mean_axial_flux_W_m2=c*stress[0,3],
                fringe_flux_relative_error=abs(np.mean([r['tt_axial_flux_proxy_W_m2']
                                                        for r in pattern])/(c*stress[0,3])-1),
                max_power_relative_error=np.max(abs(power/power[0]-1)),
                exit_expansion_per_s=pulses[2]['expansion_exit_per_s'],
                outgoing_tidal_per_s2=pulses[2]['post_pulse_tidal_per_s2'])


def brill(out, seed_A):
    rows = [initial_slice(seed_A, extent, resolution)
            for extent, resolution in [(8,8), (8,16), (8,32), (12,16)]]
    records(out/'initial_slice.csv', rows)
    # The negative-A oblate thresholds are published values, independent of seed_A.
    published = dict(prague=-3.509144, bamps=-3.509091, sphGR=-3.5088)
    records(out/'literature.csv', [dict(code=k, published_A_star=v, source='arXiv:2305.17171 Fig. 1 text')
                                  for k,v in published.items()])
    return dict(initial_ADM_GM_over_c2_sigma=rows[2]['ADM_GM_over_c2_sigma'],
                initial_center_Kretschmann_sigma4=rows[2]['central_Kretschmann_sigma4'],
                published_threshold_spread=np.ptp(list(published.values())),
                collapse_evolution_performed=False)


def orders(out, frequency_Hz, strain_peak):
    """Single monochromatic plus polarization. No scalar-wave or pulse data."""
    from gph.relativity_mat_core.curvature import perturbation_orders, ray_stress
    f, h = frequency_Hz, strain_peak
    omega = 2*np.pi*f
    stress = ray_stress(f, h, [0., 0., 1.])
    density = stress[0, 0]
    tidal = omega**2*h/2
    ricci = 8*np.pi*G*density/c**4
    rows = [perturbation_orders(f, h*factor, 4096) for factor in np.logspace(-3, 3, 25)]
    rows_grid = []
    for samples in (64, 128, 256, 512, 1024, 2048, 4096):
        row = perturbation_orders(f, h, samples)
        rows_grid.append(dict(**row, tidal_relative_error=abs(row['tidal_peak_per_s2']/tidal-1),
                             ricci_relative_error=abs(row['effective_R00_m2_inv']/ricci-1)))
    records(out/'amplitude.csv', rows)
    records(out/'convergence.csv', rows_grid)
    records(out/'single_tensor.csv', [dict(mu=i, nu=j, T_upper_J_m3=stress[i,j],
            effective_R_upper_m2_inv=8*np.pi*G*stress[i,j]/c**4)
            for i in range(4) for j in range(4)])
    frames = []
    for beta in (-.5, 0., .5):
        lower_velocity = np.array([-1.,0.,0.,beta])/np.sqrt(1-beta**2)
        measured = lower_velocity @ stress @ lower_velocity
        frames.append(dict(beta_z=beta, measured_density_J_m3=measured,
                           energy_ratio=measured/density, doppler_squared=(1-beta)/(1+beta)))
    records(out/'observers.csv', frames)
    def slope(key):
        log_h = np.log([r['peak_strain']/h for r in rows])
        return np.polyfit(log_h, np.log([r[key]/rows[12][key] for r in rows]), 1)[0]
    return dict(frequency_Hz=f, peak_plus_strain=h, wavelength_m=c/f,
                flux_W_m2=c*density, density_J_m3=density, equivalent_kg_m3=density/c**2,
                tidal_peak_per_s2=tidal, first_order_peak_m2_inv=tidal/c**2,
                effective_R00_m2_inv=ricci, tidal_exponent=slope('first_order_peak_m2_inv'),
                averaged_R00_exponent=slope('effective_R00_m2_inv'),
                exact_vacuum_Ricci_m2_inv=0.)
