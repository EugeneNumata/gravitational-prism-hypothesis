import unittest
import json
import numpy as np
from scipy.optimize import brentq
from experiments.phase_vii import rows, sha, ROOT, RESULTS
from gph.relativity_mat_core import axial as ax
from gph.relativity_mat_core.confinement import (
    geometry, crossings, edited_mode, localize, PEAK_X, TOP)


class Confinement(unittest.TestCase):
    def test_profile_is_phase_vi(self):
        meta = json.loads((RESULTS/'phase_vii/input.json').read_text())
        for name, expected in {**meta['phase_vi_sources'], **meta['hashes']}.items():
            self.assertEqual(sha(ROOT/name),expected)
        self.assertLess(meta['profile_scaled_error'],1e-10)
        self.assertGreater(meta['profile_points'],1000)

    def test_turning_intervals_and_surface(self):
        g=geometry(2.26)
        self.assertLess(ax.exterior(PEAK_X+.01), TOP)
        self.assertLess(ax.exterior(PEAK_X-.01), TOP)
        self.assertAlmostEqual(g['inner_face']-g['outer_face'],(1-2/2.26)*3/2.26**3)
        for w in (.303625,.341035,.377714):
            t=crossings(2.26,w)
            for key in ('outer_in','outer_out'):
                self.assertAlmostEqual(ax.exterior(t[key]),w**2,places=10)
            self.assertEqual(t['surface_shoulder']>0,w==.303625)
            self.assertAlmostEqual(ax.interior(t['inner']-g['center'],ax.star(2.26)),w*w)
        with self.assertRaises(ValueError):
            crossings(4.,.34)

    def test_geometric_cutoff(self):
        r=brentq(lambda x:geometry(x)['gap'],2.5,2.65)
        self.assertAlmostEqual(r,2.59401079,places=7)
        self.assertGreater(geometry(r)['pc_over_e'],1)
        self.assertAlmostEqual(geometry(8/3)['pc_over_e'],1)
        self.assertLess(geometry(8/3)['gap'],0)
        self.assertIsNone(geometry(4.)['peak'])

    def test_outgoing_and_controls(self):
        ref=ax.mode(.341-.00073j)
        self.assertLess(abs(edited_mode(ref,2.26,1.)-ref),1e-8)
        flat=edited_mode(.328-.014j,2.26,0.)
        self.assertGreater(flat.imag/ref.imag,15)
        smooth=edited_mode(ref,2.26,1.,1.)
        self.assertLess(abs(smooth.imag/ref.imag-1),.05)
        data=rows(RESULTS/'phase_vii/controls.csv')
        self.assertTrue(np.all(np.diff([float(r['tau']) for r in data if r['kind']=='hump'])<0))
        self.assertLess(max(float(r['gamma_rel_change']) for r in data),1e-7)

    def test_packet_density_and_balance(self):
        x,e,r=localize(.34103469083200977,dx=.2)
        self.assertAlmostEqual(e[x<ax.tortoise(2.26)].sum(),r['mean_inside'],places=12)
        self.assertLess(r['max_balance'],1e-10)
        data=rows(RESULTS/'phase_vii/local.csv')
        self.assertLess(max(float(d['abs_delta']) for d in data),3e-5)
        self.assertTrue(all(.96<float(d['well_share_inside'])<.99 for d in data))
        vals={d['name']:float(d['mean_inside']) for d in data}
        self.assertLess(abs(vals['coarse']-vals['fine']),.0002)
        self.assertLess(abs(vals['middle']-vals['wider']),1e-8)
