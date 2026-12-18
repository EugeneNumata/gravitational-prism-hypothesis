import unittest
import numpy as np
from scipy.integrate import quad
from gph.common.constants import G, c
from gph.relativity_mat_core.brill import initial_slice
from gph.relativity_mat_core.curvature import crossed_waves, gain_scan, sandwich
from experiments.suite import validate


class Curvature(unittest.TestCase):
    def test_interference_and_stress(self):
        h, f = 1e-21, 100.
        for angle in (.1, 5, 45):
            stress, rows = crossed_waves(f, h, angle)
            self.assertLess(abs(np.trace(np.diag([-1.,1.,1.,1.]) @ stress))/stress[0,0], 1e-14)
            axial = np.mean([r['tt_axial_flux_proxy_W_m2'] for r in rows])
            self.assertAlmostEqual(axial/(c*stress[0,3]), 1.)
            self.assertEqual(stress[0,1], 0.)
            integral = quad(lambda x: (2*np.pi*f*h*np.sin(x))**2, 0, 2*np.pi)[0]/(2*np.pi)
            self.assertAlmostEqual(stress[0,0]/(2*c**2*integral/(16*np.pi*G)), 1.)

    def test_energy_and_clocks(self):
        first, *_, last = gain_scan(100., 1e-21, 1e20, 1e4)
        self.assertAlmostEqual(last['power_W']/first['power_W'], 1.)
        self.assertAlmostEqual(last['tidal_peak_per_s2']/first['tidal_peak_per_s2'], 100.)
        self.assertAlmostEqual(last['effective_R00_m2_inv']/first['effective_R00_m2_inv'], 1e4)
        self.assertAlmostEqual(first['clock_link_peak_fraction']/1e-21, np.sin(np.pi*100*1e6/c))

    def test_pulse_and_weak_limit(self):
        for h in (1.e-21, 1.e-3):
            a, b = [sandwich(h,100.,16,n) for n in (12,48)]
            self.assertLess(abs(a['expansion_exit_per_s']/b['expansion_exit_per_s']-1), 1e-8)
            self.assertAlmostEqual(-b['second_order_per_s']*c**3/(8*np.pi*G*b['fluence_weak_J_m2']),1.)
            self.assertLess(b['expansion_exit_per_s'],0.)
        self.assertLess(sandwich(1e-21,100.,16)['relative_departure'],1.e-9)

    def test_envelope_normalization(self):
        for cycles in (8, 16, 32, 64):
            def squared_derivative(s):
                phase = 2*np.pi*cycles*s
                return (np.pi*np.sin(2*np.pi*s)*np.cos(phase)
                        - 2*np.pi*cycles*np.sin(np.pi*s)**2*np.sin(phase))**2
            integral = quad(squared_derivative, 0, 1, limit=300, epsrel=1e-11)[0]
            row = sandwich(1.e-21, 100., cycles)
            expected = c**3*1.e-42*integral/(16*np.pi*G*row['duration_s'])
            self.assertAlmostEqual(row['fluence_weak_J_m2']/expected, 1., places=10)

    def test_brill_vacuum_and_convergence(self):
        vacuum = initial_slice(0, 6, 8)
        self.assertEqual(vacuum['psi_origin'],1.)
        self.assertEqual(vacuum['central_Kretschmann_sigma4'],0.)
        rows = [initial_slice(-3.5090625,8,n) for n in (6,12,24)]
        for key in ('psi_origin','central_Kretschmann_sigma4','ADM_GM_over_c2_sigma'):
            a,b,d = [row[key] for row in rows]
            self.assertGreater(d,0.)
            self.assertLess(abs(d-b),.4*abs(b-a))
        self.assertLess(rows[-1]['max_discrete_residual_sigma2'],1e-10)

    def test_validation(self):
        for change in ({'cycles':8.5}, {'half_angle_deg':0}, {'strain_peak':1}):
            with self.assertRaises(ValueError):
                validate('curvature', change)

    def test_orders_and_frame_dependence(self):
        from gph.relativity_mat_core.curvature import perturbation_orders, ray_stress
        f, h = 100., 1.e-21
        a, b = [perturbation_orders(f, peak, 4096) for peak in (h, 10*h)]
        self.assertAlmostEqual(b['first_order_peak_m2_inv']/a['first_order_peak_m2_inv'], 10.)
        self.assertAlmostEqual(b['effective_R00_m2_inv']/a['effective_R00_m2_inv'], 100.)
        self.assertLess(abs(a['equivalent_kg_m3']/5.88e-29-1), .001)
        tensor = ray_stress(f, h, [0., 0., 1.])
        self.assertLess(abs(a['density_J_m3']/tensor[0,0]-1), 1.e-6)
        for beta in (-.5,.5):
            u = np.array([-1.,0.,0.,beta])/np.sqrt(1-beta**2)
            self.assertAlmostEqual((u @ tensor @ u)/tensor[0,0], (1-beta)/(1+beta))
