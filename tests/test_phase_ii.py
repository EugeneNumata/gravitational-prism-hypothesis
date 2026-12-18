import tempfile
import unittest
from pathlib import Path
import numpy as np
import mpmath as mp
from astropy import units as u
from scipy.integrate import quad
from gph.common.constants import c,G
from gph.common.material_response import MaterialResponse
from gph.relativity_mat_core.conversion import (AREA,BAR_F,BAR_L,BAR_MASS,LEFF,SOLIDS,
        cw,burst,flux,piezo,antenna,shear_response,sphere_modes,relaxing_modulus)
from gph.wave_optics_engine.material_bridge import stack_reflection,projected_response

class CouplingTests(unittest.TestCase):
    def test_dimensions(self):
        grav=u.m**3/(u.kg*u.s**2); speed=u.m/u.s; w=1/u.s
        self.assertTrue((grav*u.Pa/(speed**2*w**2)).unit.is_equivalent(u.one))
        self.assertTrue((speed**3*w**2/grav).unit.is_equivalent(u.W/u.m**2))
        self.assertTrue((grav*u.kg*u.m**2*w**4*w/(speed**3*w**4)).unit.is_equivalent(u.m**2))
        self.assertTrue(((u.C/u.m)**2*u.ohm).is_equivalent(u.kg/u.s))

    def test_weak_stack(self):
        chi,d=shear_response(SOLIDS[0],100.,3e4)
        self.assertEqual((1+d.real),1.)
        with mp.workdps(80):
            n=mp.sqrt(1+mp.mpc(chi)); self.assertLess(abs(complex(n-1)/d-1),1e-14)
            r=(1-n)/(1+n); phase=mp.exp(4j*mp.pi*100*n/c)
            exact=abs(r*(1-phase)/(1-r*r*phase))**2
            self.assertAlmostEqual(stack_reflection(d,100,1,0,1)/float(exact),1,places=13)
        quarter=c/400
        single=stack_reflection(d,100,quarter,quarter,1)
        self.assertAlmostEqual(stack_reflection(d,100,quarter,quarter,8)/single,64.,places=10)

    def test_scattered_field_and_boost(self):
        _,d=shear_response(SOLIDS[0],100.,1.)
        base=MaterialResponse(d,1.,.15,"test","test")
        self.assertIsNone(MaterialResponse(0j,1.,.15,"","").required_improvement)
        r=projected_response(base,100,"ring",12)
        amplified=projected_response(MaterialResponse(d,1e4,.15,"test","test"),100,"ring",12)
        self.assertGreater(r["reflected_fraction"],0.)
        self.assertAlmostEqual(amplified["reflected_fraction"]/r["reflected_fraction"]/1e8,1.,places=10)
        # A full vacuum wavelength of infinitesimal contrast has zero real Born reflection
        # in the continuum. Check convergence to the discrete Born amplitude, away from the null.
        for ppw in [12,24]:
            got=projected_response(base,100,"slab",ppw)
            q=2*np.arcsin(np.pi/ppw); j=np.arange(8*ppw)
            # Construct the identical mask through the public shape routine.
            from gph.wave_optics_engine.shapes import mask
            m=mask("slab",j[:,None]*(c/100/ppw),np.zeros((1,1)),c/100)[:,0]
            born=(2*np.pi/ppw)**2*(2*d)*sum(np.exp(2j*q*j[m]))/(2*np.sin(q))
            self.assertAlmostEqual(got["reflected_fraction"]/abs(born)**2,1.,places=9)

    def test_projection_and_causal_response(self):
        self.assertEqual(antenna(0,0),0.)
        for angle in (0,.3,1.3):
            self.assertAlmostEqual(sum(r["projection"]**2 for r in sphere_modes(angle,.8,.2,3200,1e-21)),1.)
        integ=quad(lambda x:-relaxing_modulus(np.exp(x),1,3,1).imag,-25,25)[0]*2/np.pi
        self.assertAlmostEqual(integ,3.,places=8)
        self.assertAlmostEqual(quad(lambda x:x*np.sin(np.pi*x/BAR_L),-BAR_L/2,BAR_L/2)[0]*2/BAR_L,LEFF)

    def test_resonance_and_load(self):
        r=cw(BAR_F,1e-21,1e6,1.,0.)
        self.assertAlmostEqual(r["absorbed_W"]/(r["internal_heat_W"]+r["load_W"]+r["coil_heat_W"]),1.)
        self.assertAlmostEqual(r["load_per_mechanical"],.25)
        self.assertLess(cw(BAR_F,1e-21,1e6,2.,0.)["load_W"],r["load_W"])
        self.assertEqual(cw(BAR_F,1e-21,1e6,0.,0.)["load_W"],0.)
        self.assertAlmostEqual(r["absorbed_W"]/(flux(BAR_F,1e-21)*r["absorption_cross_section_m2"]),1.)
        p=piezo(BAR_F,1e-21,1e6,1e-9,.001,1e5,.02)
        self.assertAlmostEqual((p["internal_W"]+p["radiated_W"]+p["load_W"]+p["dielectric_W"])/p["drive_W"],1.)

    def test_chirp_convergence_and_balance(self):
        args=(BAR_F,1e-21,1e6,1.,0.,.03)
        a=burst(*args,sweep_Hz=100.,rtol=1e-9)
        b=burst(*args,sweep_Hz=100.,rtol=1e-11)
        self.assertLess(abs(a["load_J"]/b["load_J"]-1),2e-7)
        self.assertLess(b["balance_rel"],1e-8)
        counted=sum(b[k] for k in ("internal_heat_J","remaining_J","coil_heat_J","load_J","reradiated_J"))
        self.assertAlmostEqual(counted/b["mechanical_work_J"],1.,places=7)
        self.assertGreater(b["incident_J"],b["mechanical_work_J"])
