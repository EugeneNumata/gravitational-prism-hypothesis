import unittest
import numpy as np
from scipy.integrate import quad
from scipy.constants import G,c
from dashboard.catalog import items
from experiments.suite import DEFAULTS,validate
from gph.earth_gw_core.prem import SHELLS,R,path
from gph.wave_optics_engine.helmholtz import device,solve
from gph.wave_optics_engine.time_domain import check_mode
from gph.wave_optics_engine.design import inverse
from gph.relativity_mat_core.models import clock_link,evaluate
from tempfile import TemporaryDirectory
from pathlib import Path

class Laboratory(unittest.TestCase):
    def test_backlog(self):
        data=items()
        for core,n in [('Earth GW',20),('Wave Optics',36),('Relativity & Materials',42)]:
            self.assertEqual(sum(i['core']==core for i in data),n)
        self.assertTrue(all(i['kind'] in DEFAULTS for i in data))
        self.assertEqual(len({i['id'] for i in data}),98)

    def test_chords(self):
        for sine in (1.,0.,-1e-7,-.8,-1.):
            chord,col=path(sine)
            self.assertAlmostEqual(chord,2*R*max(0,-sine))
            if sine>=0: self.assertEqual(col,0);continue
            b=R*np.sqrt(1-sine*sine)
            bounds=sorted([0]+[np.sqrt(bound**2-b*b) for bound,_ in SHELLS[:-1] if bound>b]+[chord/2])
            total=0.
            for a,z in zip(bounds,bounds[1:]):
                coef=next(co for r,co in SHELLS if np.hypot(b,(a+z)/2)<=r)
                total+=quad(lambda s:np.polynomial.polynomial.polyval(np.hypot(b,s)/R,coef),a,z)[0]*2e6
            np.testing.assert_allclose(col,total,rtol=1e-9)

    def test_flux_and_convergence(self):
        ref=(.25/2.25)**2
        coarse=device("interface",100.,8)[-1];fine=device("interface",100.,16)[-1]
        self.assertLess(abs(fine['R']-ref),abs(coarse['R']-ref)/3)
        slab=device("slab",100.,12,loss=.02)[-1]
        self.assertGreater(slab['absorption'],0);self.assertLess(abs(slab['balance']),1e-10)
        self.assertAlmostEqual(device("vacuum",100.,12)[-1]['T'],1.,places=10)

    def test_total_internal_reflection(self):
        # Transverse wave number 1.25 k0 is propagating in n=1.5, evanescent in n=1.
        h=c/100/16; ny=64
        inc=np.exp(2j*np.pi*5*np.arange(ny)/ny)
        index=np.ones((96,ny));index[:32]=1.5
        _,m=solve(index,h,100.,inc)
        self.assertAlmostEqual(m["R"],1.,places=9)
        self.assertLess(m["T"],1e-12)

    def test_reflecting_boundaries_and_source(self):
        n=np.ones((50,32)); h=c/100/16
        for boundary,inc in [("soft",np.sin(np.pi*(np.arange(32)+.5)/32)),("hard",np.ones(32))]:
            u,m=solve(n,h,100,inc,boundary_y=boundary)
            np.testing.assert_allclose(m['T'],1.,rtol=1e-9)
            self.assertLess(m['R'],1e-12)
            a,_=solve(n,h,100,2j*inc,boundary_y=boundary)
            np.testing.assert_allclose(a,2j*u,atol=1e-10)

    def test_dispersive_time_mode(self):
        a,b=check_mode(16),check_mode(32)
        self.assertLess(b['relative_error'],a['relative_error']/3)
        self.assertLess(b['relative_error'],.002)

    def test_inverse_and_clocks(self):
        import csv
        with TemporaryDirectory() as tmp:
            p=Path(tmp);res=inverse(p)
            with (p/'slab_modes.csv').open() as f: modes=list(csv.DictReader(f))
            self.assertEqual(sum(float(m['V'])==2 for m in modes),2)
            self.assertAlmostEqual(res['Q'],2*np.pi*100*res['energy_lifetime_s'])
            self.assertAlmostEqual(res['steady_J'],.1*res['energy_lifetime_s'])
            clock=evaluate(p)
            self.assertAlmostEqual(clock['resonant_x_over_L']/1e-21,50)
            self.assertAlmostEqual(clock['static_clock_rate_at_rs_over_r_00199'],.99)
        v=np.array([0.,0.,1.])
        self.assertEqual(clock_link(np.zeros(3),v,v,np.diag([1.,-1.,0.]),2*np.pi,1.),0j)

    def test_validation(self):
        for bad in [{"ppw":1},{"frequency_Hz":float('nan')},{"seed":-1},{"shape":"bad"}]:
            with self.assertRaises(ValueError):validate('field',bad)

if __name__=='__main__': unittest.main()
