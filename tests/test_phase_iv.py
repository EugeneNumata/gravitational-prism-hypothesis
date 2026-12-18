import unittest
import numpy as np
from gph.earth_gw_core.lensing import (aligned_point, clumps, thin, sphere, disk,
                                      layers, sections, tilted_aperture)
from experiments.phase_iv import analytic_point, receiver, mean_disk


class Lensing(unittest.TestCase):
    def test_exterior_and_mass(self):
        r = np.linspace(.001,1.45,1301)
        for psi, enclosed in [(sphere(r,1.),1-np.maximum(1-r*r,0.)**1.5),
                              (disk(r,1.,.5), np.clip((r*r-.25)/.75,0.,1.))]:
            interior = (r>.003)&(abs(r-1)>.005)&(abs(r-.5)>.005)&(r<1.44)
            np.testing.assert_allclose((r*np.gradient(psi,r))[interior],enclosed[interior],atol=1.e-5)
        for name in ('u','binary'):
            points, radius = clumps(name,.85)
            np.testing.assert_allclose(points.mean(axis=0),0.,atol=1.e-14)
            self.assertLessEqual(np.linalg.norm(points,axis=1).max()+radius,1.5)

    def test_point_and_vacuum(self):
        y = np.array([0.,.025,.08,.2])
        for w in (.001,1.,16.,100.):
            np.testing.assert_allclose(thin(w,y,'vacuum',0.).ravel(),1.,atol=1.e-9)
            intensity = abs(thin(w,y,'point',0.).ravel())**2
            self.assertAlmostEqual(intensity[0]/aligned_point(w),1.,places=9)
            np.testing.assert_allclose(intensity,analytic_point(w,y),rtol=1.e-8)

    def test_reciprocity_projection_and_tilt(self):
        y, weights = receiver(10)
        designs = {'bay':sections('bay',1.25)}
        designs['out'] = designs['bay'][::-1]
        field = layers(16.,np.r_[0.,y],designs)
        self.assertLess(abs(field['bay'][0]-field['out'][0]),1.e-10)
        np.testing.assert_allclose(field['bay_flat'],field['out_flat'],atol=1.e-10)
        np.testing.assert_allclose(field['vacuum'],1.,atol=1.e-10)
        tilted = tilted_aperture(16.,y,designs,.05)
        np.testing.assert_allclose(tilted['vacuum'][0],1.,atol=1.e-10)
        zero = tilted_aperture(16.,y,designs,0.)
        np.testing.assert_allclose(zero['bay'][0],abs(field['bay'][1:])**2,rtol=1.e-10)
        self.assertAlmostEqual(weights.sum(),1.)
        self.assertAlmostEqual(sum(receiver(24,.05)[1]),1.)

    def test_equal_power_alignment(self):
        y,weights = receiver(16)
        for w in (16.,48.):
            aligned = mean_disk(thin(w,y,'disk',1.),weights)
            self.assertGreater(aligned,weights@analytic_point(w,y))
            self.assertAlmostEqual(mean_disk(thin(w,y,'vacuum',0),weights),1.)

    def test_critical_disk_independent_integral(self):
        # For a=1 the inner delay is constant. Substitute t=r² in the exterior.
        import mpmath as mp
        with mp.workdps(45):
            for w in (.001, 8, 32, 56, 100):
                b = mp.mpc(0, -w/2)
                expected = b*mp.exp(-b) + b**(-b)*mp.gammainc(1+b,b,mp.inf)
                measured = thin(w,np.array([0.]),'disk',1.)[0,0]
                self.assertLess(abs(measured/complex(expected)-1),1.e-10)
