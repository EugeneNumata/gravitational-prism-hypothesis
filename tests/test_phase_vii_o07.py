import unittest
import json
import numpy as np
from experiments.phase_vii_o07 import ROOT, RESULTS, read, Star, EOS, Channel, low_pole, packet, source_digest
from gph.relativity_mat_core.tov_modes import shooting_check, asymptotic


D = RESULTS/'phase_vii_o07'


class InverseDesign(unittest.TestCase):
    def test_o01_reproduction_and_history(self):
        rows = read(D/'o01.csv')
        self.assertEqual(sorted(round(float(r['tau']),1) for r in rows),
                         [36.4,179.8,662.2,684.8])
        self.assertLess(max(float(r['abs_error']) for r in rows),1e-6)
        self.assertEqual(len(read(RESULTS/'research_index.csv')),98)
        for f,expected in json.loads((D/'input.json').read_text())['sha256'].items():
            self.assertEqual(source_digest(ROOT/f),expected)

        from tempfile import TemporaryDirectory
        from pathlib import Path
        with TemporaryDirectory() as folder:
            probe=Path(folder)/'probe.csv'
            probe.write_bytes(b'x,y\r\n1,2\r\n')
            crlf=source_digest(probe)
            probe.write_bytes(b'x,y\n1,2\n')
            self.assertEqual(source_digest(probe),crlf)
            probe.write_bytes(b'x,y\n1,3\n')
            self.assertNotEqual(source_digest(probe),crlf)

    def test_eos_and_tov(self):
        for s,b in [(.98,0.),(1.,.15),(1/3,0.)]:
            t = Star(EOS(s,b),1.2)
            z = np.linspace(0.,1.,2001)
            m,p,e,a,x = t.profile(z)
            self.assertTrue(np.all(np.diff(p)<=1e-12))
            self.assertTrue(np.all(e>=p))
            self.assertTrue(np.all(np.diff(x)>0))
            self.assertAlmostEqual(a[-1]**2,1-2*t.C,places=11)
            self.assertAlmostEqual(m[-1],t.M)
            self.assertAlmostEqual(p[-1],0.)
            self.assertAlmostEqual(m[0],0.)
            self.assertAlmostEqual(p[0],1.2)
            self.assertLess(np.max(t.eos.cs2(p)),1.0000001)
            r=t.R*z
            u=slice(5,-5)
            grav=(m[u]+4*np.pi*r[u]**3*p[u])/(r[u]*(r[u]-2*m[u]))
            for value,analytic in [(p,-(e[u]+p[u])*grav),(m,4*np.pi*r[u]**2*e[u]),
                                   (np.log(a),grav)]:
                self.assertLess(max(abs(np.gradient(value,r)[u]-analytic)),3e-5)
        for s in (0,1.01):
            with self.assertRaises(ValueError):
                EOS(s)
        with self.assertRaises(ValueError):
            Star(EOS(1.),-1.)

    def test_maximum_mass_and_stability(self):
        t=Star(EOS(1.),2.034)
        self.assertAlmostEqual(t.M,.08513,delta=1e-5)
        self.assertAlmostEqual(t.R,.2404,delta=5e-5)
        self.assertAlmostEqual(t.C,.354,delta=2e-4)
        self.assertGreater(Star(EOS(.98),2.).radial(),0)
        self.assertLess(Star(EOS(.98),2.025).radial(),0)
        for r in read(D/'limits.csv'):
            self.assertLess(abs(float(r['mass_peak_pc'])-float(r['radial_zero_pc'])),4e-6)

    def test_surface_and_multipole(self):
        t=Star(EOS(.98),2.)
        for l in (2,40):
            g=t.well(l)
            self.assertAlmostEqual(g['surface_in']-g['surface_out'],
                                   4*np.pi*t.M**2*(1-2*t.C),places=10)
        self.assertLess(t.well(2)['gap'],0.)
        self.assertGreater(t.well(40)['gap'],0.)
        with self.assertRaises(ValueError):
            t.potential(1)

    def test_poles_and_independent_shooting(self):
        t=Star(EOS(.98),2.)
        for ell,expected in [(2,7.50052),(40,940.031)]:
            w=low_pole(Channel(t,ell))
            alt=shooting_check(t,ell,w)
            self.assertLess(abs(alt.imag/w.imag-1),2e-6)
            self.assertLess(abs(-.5/w.imag/expected-1),2e-5)
        w=np.array([7.5,7.8])
        a,b=asymptotic(w,110.,40)
        np.testing.assert_allclose((a.conj()*b).imag,w,rtol=1e-10)

    def test_physical_inverse(self):
        designs=read(D/'inverse.csv')
        self.assertEqual(len(designs),3)
        for d in designs:
            t=Star(EOS(float(d['s']),float(d['b'])),float(d['pc']))
            self.assertTrue(t.checks(1024)['ok'])
            ch=Channel(t,40,1400,.85)
            w=low_pole(ch)
            self.assertLess(ch.well['floor'],w.real**2)
            self.assertLess(w.real**2,ch.well['peak'])
            self.assertAlmostEqual(-.5/w.imag,684.8,delta=.005)
        self.assertTrue(all(float(r['gap2'])<0 for r in read(D/'stars.csv')
                            if r['ok']=='True' and r['gap2']))

    def test_finite_excitation(self):
        ch=Channel(Star(EOS(.98),2.),40)
        w=low_pole(ch)
        p,_=packet(ch,w,volume=True)
        self.assertAlmostEqual(p['E100'],.214008,delta=1e-5)
        self.assertLess(abs(p['volume100']-p['E100']),2e-6)
        self.assertLess(abs((-2*w.imag)*p['tau_fit']-1),2e-5)
        self.assertLess(packet(ch,w,detune=.05)[0]['E100'],1e-6)
        self.assertLess(p['final_flux_error'],1e-10)
        self.assertGreater(p['min_shell'],-1e-8)

    def test_complete_excitation_grid(self):
        rows=read(D/'excitation.csv')
        modes=read(D/'modes.csv')
        self.assertEqual(len(rows),sum(m['subbarrier']=='True' for m in modes)+3)
        for r in rows:
            self.assertTrue(0<float(r['E100'])<1)
            self.assertLess(abs(float(r['E100'])-float(r['volume100'])),1e-5)
            self.assertLess(abs(float(r['reflected'])-1),1e-9)
            self.assertLess(float(r['relative_grid_change']),1e-4)
            self.assertGreater(float(r['S_outside']),0)

    def test_quadrupole_controls(self):
        rows=read(D/'quadrupoles.csv')
        self.assertEqual(len(rows),134)
        for drive in ('own','O01'):
            selected=[r for r in rows if r['drive']==drive]
            self.assertEqual(sum(r['kind']=='grid' for r in selected),64)
            self.assertEqual(sum(r['kind']=='inverse' for r in selected),3)
            self.assertLess(max(float(r['volume100']) for r in selected),1e-9)
            if drive=='O01':
                self.assertTrue(all(abs(float(r['carrier'])-.341034690832)<1e-9
                                    for r in selected))
