import unittest
import numpy as np
from gph.wave_optics_engine.capacitor import Case,material,simulate,SHAPES

class Capacitor(unittest.TestCase):
    def test_area_and_conservation(self):
        axis=(np.arange(64)+.5)/12-2.5
        x,y=np.meshgrid(axis,axis,indexing="ij")
        self.assertEqual(len({material(s,x,y,1.).sum() for s in SHAPES}),1)
        result,trace=simulate(Case("ring",100.,.4,.02,1.,12))
        self.assertLess(result["max_global_energy_residual"],1e-10)
        self.assertLess(result["max_local_energy_residual"],1e-10)
        self.assertTrue(0<=result["release_efficiency"]<=1)
        self.assertTrue(all(r["released"]==0 for r in trace if r["time_s"]<=result["gate_time_s"]))
        self.assertGreater(result["release_per_incident"],0)
