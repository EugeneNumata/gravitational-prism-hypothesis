import unittest
import numpy as np
from gph.earth_gw_core.wavefront import (point, correction, bound, stack_fields, coherence,
                                         shell_geometry, aperture)
from gph.earth_gw_core.lensing import thin, disk, layers, sections
from experiments.phase_iv import analytic_point
from experiments.phase_v_controls import transfer


class Wavefront(unittest.TestCase):
    def test_point_independent(self):
        for w in (.001,.01,.1,1.,10.,20.):
            y=np.array([0.,.025,.075])/np.sqrt(w/10)
            np.testing.assert_allclose(abs(point(w,y))**2,analytic_point(w,y),rtol=1e-12)
            actual=thin(w,y,'point',0.).ravel()
            np.testing.assert_allclose(point(w,y),actual,rtol=1e-10,atol=1e-12)

    def test_bound_and_compact_subtraction(self):
        for w in (.001,.1,1.,10.,20.):
            y=np.array([0.,.025,.075])
            for shape,a,b in [('disk',1.,0.),('ring',.7,.72*.7)]:
                d=correction(w,y,a,b,1)
                self.assertLess(max(abs(d)),bound(w,a,b))
                np.testing.assert_allclose(point(w,y)+d,thin(w,y,shape,a).ravel(),rtol=2e-10)
                if w==.001:
                    self.assertAlmostEqual(d[0].real/bound(w,a,b),-1,places=4)

    def test_phase_and_geometry(self):
        r,weight=aperture(1.,n=24)
        tau=.5*r*r-disk(r,1.)
        np.testing.assert_allclose(tau,.5,atol=1e-15)
        self.assertAlmostEqual(coherence(np.exp(10j*tau),weight),1.)
        a=shell_geometry(1.,0.,.01,1.,1)
        b=shell_geometry(1.,0.,.1,1.,1)
        self.assertNotEqual(a['surface_m2'],b['surface_m2'])
        self.assertEqual(a['sigma_total_kg_m2'],b['sigma_total_kg_m2'])
        self.assertAlmostEqual(aperture(.075,.05)[1].sum(),1.)

    def test_array_with_legacy_solver(self):
        y,weight=aperture(.025,n=12)
        r=stack_fields(10.,y,[.55,.7],level=1)
        old=layers(10.,y,{'test':sections('annular',.55)},level=2)
        self.assertLess(abs(weight@r[:,0]/(weight@abs(old['test'])**2)-1),2e-5)
        np.testing.assert_allclose(r[:,-1],1.,atol=1e-10)
        z=stack_fields(.001,100*y,[.1],offset=5.,level=1)
        np.testing.assert_allclose(z[:,-1],1.,atol=1e-10)

    def test_mode_control_and_delay(self):
        t=transfer(100)
        self.assertAlmostEqual(abs(t['oscillator']),30.)
        self.assertAlmostEqual(abs(t['delay']),1.)
        self.assertAlmostEqual(abs(t['two_path']),1.)
        self.assertLess(abs(transfer(93.75)['two_path']),1e-12)


    def test_selected_band_with_phase_iv_propagator(self):
        from gph.earth_gw_core.lensing import tilted_aperture
        q=.46
        y,weight=aperture(.025/np.sqrt(q),n=12)
        designs={'array':sections('annular',.44)}
        for hz in (90,110,140,180):
            for angle in (0.,.05):
                w=hz*q/10
                offset=angle/np.sqrt(q)
                calculated=weight@stack_fields(w,y,[.44],offset,1,max_mode=12)[:,0]
                if angle:
                    check=weight@tilted_aperture(w,y,designs,offset)['array'][0]
                else:
                    check=weight@abs(layers(w,y,designs)['array'])**2
                self.assertLess(abs(check/calculated-1),1e-5)
                coords,wt=aperture(.025,angle,12)
                self.assertGreater(calculated/(wt@analytic_point(hz/10,coords)),1.10)
