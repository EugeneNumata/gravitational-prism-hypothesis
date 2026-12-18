"""Regression checks for the independent O07 verification. No GPH imports."""
import ast
import tempfile
import unittest
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
import shutil
import numpy as np
from verification.o07.independent import Fluid, Spectrum, lobatto
from verification.o07.compare import compare, load

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/'results/o07_independent'
SRC=ROOT/'results/phase_vii_o07'


class CrossCheck(unittest.TestCase):
    def test_separate_implementation(self):
        for name in ('independent','regenerate','benchmark'):
            tree=ast.parse((ROOT/'verification/o07'/(name+'.py')).read_text())
            for node in ast.walk(tree):
                roots=[]
                if isinstance(node,ast.Import):
                    roots=[a.name for a in node.names]
                if isinstance(node,ast.ImportFrom):
                    roots=[node.module]
                for module in roots:
                    self.assertIn(module.split('.')[0],{'numpy','scipy','independent','argparse',
                                  'csv','json','pathlib','platform','functools'})

    def test_pressure_coordinate_and_ritz(self):
        high=Fluid(1,0,2.034)
        self.assertAlmostEqual(high.M,.08513,delta=.00001)
        self.assertAlmostEqual(high.R,.2404,delta=.00005)
        self.assertGreater(Fluid(.98,0,2.).radial(),0)
        self.assertLess(Fluid(.98,0,2.025).radial(),0)
        rows=load(RAW,'stars')
        self.assertEqual(len(rows),207)
        self.assertEqual(sum(r['ok']=='True' for r in rows),145)
        self.assertLess(max(float(r['radial_diff']) for r in rows),1e-9)

    def test_collocation_and_outgoing(self):
        x,D=lobatto(48)
        np.testing.assert_allclose(D@(x**7),7*x**6,atol=1e-10)
        fluid=Fluid(.98,0,2.)
        lo=Spectrum(fluid,40,56,56)
        pole=lo.lowest()
        self.assertAlmostEqual(-.5/pole.imag,940.031,delta=.002)
        residual=lo.pulse(pole.real,order=14,side=18)
        np.testing.assert_allclose(residual,[.214007,.172993,.082154],atol=2e-6)
        q=Spectrum(fluid,2,56,56)
        self.assertLess(max(q.pulse(.341034690832)),1e-9)

    def test_comparisons_and_all_keys(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)
            for f in RAW.glob('*.csv'):
                shutil.copy(f,out/f.name)
            with redirect_stdout(StringIO()):
                data=compare(SRC,out)
            self.assertEqual(len(data),len(load(RAW,'comparison')))
            for r in data:
                d=r['discrepancy']
                if r['comparison']=='mismatches':
                    self.assertEqual(d,0)
                elif r['comparison']=='relative':
                    self.assertLess(d,2e-6)
                elif r['sample']=='inverse' and r['metric']=='tau':
                    self.assertLess(d,.001)
                else:
                    self.assertLess(d,3e-6)
            # Deliberate missing-row control must fail rather than silently zip.
            p=out/'stars.csv'
            p.write_text('\n'.join(p.read_text().splitlines()[:-1])+'\n')
            with self.assertRaises(ValueError):
                compare(SRC,out)

    def test_stability_of_classification(self):
        self.assertEqual(len(load(RAW,'modes')),384)
        self.assertEqual(len(load(RAW,'packets')),221)
        self.assertTrue(all(r['within_0p001']=='True' for r in load(RAW,'inverse')))
        margins=load(RAW,'margins')
        grid=[r for r in margins if r['group']=='grid']
        self.assertEqual(len(grid),84)
        self.assertEqual(sum(r['one_gamma_inside']=='True' for r in grid),68)
        self.assertEqual(sum(r['group']=='inverse' and r['one_gamma_inside']=='True'
                             for r in margins),3)
        for row in load(RAW,'packets'):
            if row['E100_fine']:
                self.assertLess(abs(float(row['E100_fine'])-float(row['E100'])),1e-6)
