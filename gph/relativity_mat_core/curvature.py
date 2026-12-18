"""Local TT observables, short-wave averages and a vacuum sandwich plane wave."""
import numpy as np
from scipy.integrate import solve_ivp
from gph.common.constants import c, G
from .conversion import flux
from .models import clock_link


def ray_stress(frequency, peak, direction):
    """Contravariant orthonormal components, signature -+++, x^0 = ct."""
    n = np.asarray(direction, dtype=float)
    if n.shape != (3,) or not np.isclose(n @ n, 1., rtol=1e-12):
        raise ValueError("Expected a unit spatial direction")
    ray = np.r_[1., n]
    return flux(frequency, peak) / c * np.outer(ray, ray)


def crossed_waves(frequency, peak, half_angle_deg, samples=256):
    """Time averaged TT strain-rate diagnostic across one complete fringe."""
    angle = np.deg2rad(half_angle_deg)
    sine, cosine = np.sin(angle), np.cos(angle)
    wavelength = c / frequency
    period = wavelength / (2*sine)
    phase = 2*np.pi*np.arange(samples)/samples
    fields = []
    stress = np.zeros((4, 4))
    for sign in (-1, 1):
        n = np.array([sign*sine, 0., cosine])
        p = np.array([cosine, 0., -sign*sine])
        polarization = np.outer(p, p) - np.diag([0., 1., 0.])
        fields.append(np.exp(.5j*sign*phase[:, None, None]) * polarization)
        stress += ray_stress(frequency, peak, n)
    total = fields[0] + fields[1]
    weight = np.sum(abs(total)**2, axis=(1, 2))/2
    omega = 2*np.pi*frequency
    rows = [dict(x_m=x, phase_rad=d, strain_rate_squared_over_single=w,
                 tidal_yy_peak_per_s2=.5*omega**2*peak*abs(t[1, 1]),
                 tt_axial_flux_proxy_W_m2=flux(frequency, peak)*cosine*w)
            for x, d, w, t in zip(period*phase/(2*np.pi), phase, weight, total)]
    return stress, rows


def gain_scan(frequency, peak, area, max_gain):
    """Prescribed equal-power ray tubes. Does not solve for a lens."""
    omega = 2*np.pi*frequency
    wave = np.array([0., 0., 1.])
    plus = np.diag([1., -1., 0.])
    rows = []
    for gain in np.geomspace(1., max_gain, 25):
        local_peak = peak*np.sqrt(gain)
        power_density = flux(frequency, local_peak)
        density = power_density/c
        response = clock_link(np.zeros(3), np.array([1.e6, 0., 0.]), wave, plus, omega, local_peak)
        rows.append(dict(flux_gain=gain, area_m2=area/gain, peak_strain=local_peak,
                         mean_flux_W_m2=power_density, mean_density_J_m3=density,
                         power_W=power_density*area/gain, tidal_peak_per_s2=.5*omega**2*local_peak,
                         wave_R0x0x_peak_m2_inv=.5*(omega/c)**2*local_peak,
                         effective_R00_m2_inv=8*np.pi*G*density/c**4,
                         transverse_width_wavelengths=np.sqrt(area/gain)*frequency/c,
                         clock_link_peak_fraction=abs(response),
                         clock_link_peak_residual_s=abs(response)/omega))
    return rows


def sandwich(peak, frequency, cycles, steps_per_cycle=20):
    """Jacobi map for trace-free Brinkmann tidal profile along a central observer.

    Normalized duration s in [0,1]. Evolve the second-order remainder exactly:
    X_± = 1 ± h F/2 + h² y_±. This resolves the outgoing velocity at tiny h.
    """
    duration = cycles/frequency
    rate = 2*np.pi*cycles
    def rhs(s, state):
        envelope = np.sin(np.pi*s)**2
        carrier = np.cos(rate*s)
        profile = envelope*carrier
        curvature = ((2*np.pi**2*np.cos(2*np.pi*s) - rate**2*envelope)*carrier
                     - 2*rate*np.pi*np.sin(2*np.pi*s)*np.sin(rate*s))
        x, vx, y, vy = state
        common = .25*curvature*profile
        return vx, common+.5*peak*curvature*x, vy, common-.5*peak*curvature*y

    result = solve_ivp(rhs, (0., 1.), np.zeros(4), method='DOP853',
                       rtol=1e-10, atol=1e-12, max_step=1/(cycles*steps_per_cycle))
    if not result.success:
        raise RuntimeError(result.message)
    x, vx, y, vy = result.y[:, -1]*peak**2
    expansion = (vx/(1+x) + vy/(1+y))/duration
    # Integral of (F')² from the three orthogonal harmonics, integer N >= 2.
    integral = (2*np.pi)**2*(3*cycles**2+1)/16
    weak = -.5*peak**2*integral/duration
    return dict(peak_parameter=peak, cycles=cycles, duration_s=duration,
                steps_per_cycle=steps_per_cycle, delta_X=x, delta_Y=y,
                outgoing_X_rate_per_s=vx/duration, outgoing_Y_rate_per_s=vy/duration,
                expansion_exit_per_s=expansion, second_order_per_s=weak,
                relative_departure=abs(expansion/weak-1),
                fluence_weak_J_m2=c**3*peak**2*integral/(16*np.pi*G*duration),
                post_pulse_tidal_per_s2=0.)


def perturbation_orders(frequency, peak, samples):
    """Evaluate local TT observables by periodic second-order differences."""
    dt = 1/(frequency*samples)
    phase = np.arange(samples)*2*np.pi/samples
    strain = peak*np.cos(phase)
    previous = np.roll(strain, 1)
    following = np.roll(strain, -1)
    rate = (following-previous)/(2*dt)
    second = (following+previous-2*strain)/dt**2
    # A freely falling orthonormal tetrad, e_+ : e_+ = 2.
    density = c**2*np.mean(rate**2)/(16*np.pi*G)
    tidal = np.max(abs(second))/2
    return dict(peak_strain=peak, samples_per_cycle=samples,
                tidal_peak_per_s2=tidal, first_order_peak_m2_inv=tidal/c**2,
                mean_flux_W_m2=c*density, density_J_m3=density,
                equivalent_kg_m3=density/c**2,
                effective_R00_m2_inv=8*np.pi*G*density/c**4)
