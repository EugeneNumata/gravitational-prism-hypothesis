import unittest
import csv
from pathlib import Path
import numpy as np
from gph.relativity_mat_core.axial import (star,interior,tortoise,exterior,
    mode,dwell,width,bh_fraction,complex_zero,dimensions)
from gph.relativity_mat_core.axial_time import evolve,decay,ring_energy


class AxialPerturbations(unittest.TestCase):
    def test_surface_jump_and_center(self):
        for R in (2.26,2.6,4.):
            p=star(R)
            self.assertAlmostEqual(interior(p[-1],p)-exterior(tortoise(R)),
                                   (1-2/R)*3/R**3,places=11)
            self.assertAlmostEqual(interior(1e-5,p)*1e-10,6.,places=8)
        self.assertRaises(ValueError,star,2.25)

    def test_reference_poles_and_width(self):
        z=complex_zero(bh_fraction,.36-.08j)
        self.assertLess(abs(z-(.37367168-.08896232j)),1.e-8)
        z=mode(.341-.00073j)
        self.assertLess(abs(z.real/.341-1),2e-4)
        self.assertLess(abs(z.imag/(-.00073017)-1),1e-4)
        a,b=width(z.real,-z.imag,dwell)
        self.assertLess(abs((b-a)/(-2*z.imag)-1),.005)
        q=dimensions(z,100.)
        self.assertAlmostEqual(2*np.pi*q['frequency_hz']*q['energy_time_s'],q['Q'])

    def test_vacuum_passes_and_horizon_is_not_storage(self):
        d,_=evolve('vacuum',.37,24,after=160)
        self.assertLess(abs(d[-1,4]-1),1.e-6)
        self.assertLess(max(abs(d[:,5])),1.e-10)
        h,_=evolve('black_hole',.37,24,after=160)
        self.assertTrue(.79<h[-1,4]<.81)
        self.assertLess(h[-1,2],1.e-6)
        self.assertLess(abs(decay(h,60,120,.37-.089j)['fit_Q']/2.10017-1),.003)

    def test_outward_flux_after_excitation(self):
        d,_=evolve('star',.34103469,600,.2,after=1100.)
        self.assertLess(np.max(np.abs(d[:,[5,8]])),1.e-10)
        self.assertGreater(ring_energy(d,100,6),.2)
        self.assertGreater(ring_energy(d,1000,7)-ring_energy(d,100,7),.15)
        self.assertLess(abs(decay(d,150,1050,.341-.00073j)['fit_Q']/233.53-1),.01)

    def test_phase_control_and_regression_tables(self):
        folder=Path(__file__).resolve().parents[1]/'results'/'phase_vi'
        def read(name):
            with (folder/(name+'.csv')).open() as f:
                return list(csv.DictReader(f))
        rows=read('release')
        self.assertLess(max(abs(float(r['balance'])) for r in rows),1.e-10)
        for r in rows:
            if r['phase_error_deg']=='0':
                self.assertGreater(float(r['excess_net']),.04)
                self.assertLess(float(r['remaining_fraction_vs_passive']),.001)
            if r['phase_error_deg']=='180':
                self.assertLess(float(r['excess_net']),0.)
        for r in read('bridge'):
            self.assertLessEqual(float(r['phase_matched_upper']),float(r['ideal_band_limit'])+1e-9)
            self.assertLessEqual(float(r['fixed_phase_at_t0']),float(r['phase_matched_upper'])+1e-9)
        for r in read('hypothetical_gate'):
            self.assertAlmostEqual(sum(float(r[k]) for k in ['released','remaining','lost_while_holding']),1.)
        for r in read('packets'):
            self.assertLess(float(r['max_balance_error']),1.e-9)
