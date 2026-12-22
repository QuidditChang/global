"""Exercise production EBA work/NPZ code on a manufactured element.

Geometry and the stiffness action are small deterministic fixtures; actual
get_elt_f, gradient/divergence assembly, power bookkeeping and NPZ writing run.
This is a diagnostic regression, not a full spherical MPI solver validation.
"""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[2]

def function(source, signature):
    start = source.index(signature)
    opening = source.index('{', start)
    end, depth = opening + 1, 1
    while depth:
        depth += (source[end] == '{') - (source[end] == '}')
        end += 1
    return source[start:end]

class MechanicalPowerTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.path = Path(cls.tmp.name)
        drive = (ROOT/'lib/Drive_solvers.c').read_text()
        element = (ROOT/'lib/Element_calculations.c').read_text()
        profile = (ROOT/'lib/Profile_output.c').read_text()
        phase = (ROOT/'lib/Phase_change.c').read_text()
        sources = ['#include "fixture.h"', '#include "w85_stokes.h"', '#include "pices_gp4.h"',
                   function((ROOT/'lib/Global_operations.c').read_text(), 'double global_vdot(E,A,B,lev)')]
        sources += [function(phase, 'int phase_change_count('),
                    function(phase, 'double phase_change_density_fraction(')]
        for signature in ['static double **allocate_nodal_field(',
                          'static double **allocate_element_field(',
                          'static double **allocate_equation_field(',
                          'static void free_nodal_field(',
                          'static void free_equation_field(',
                          'static void free_element_field(',
                          'static void assemble_grad_p_unstripped(',
                          'static void add_element_force_to(']:
            sources.append(function(drive, signature))
        sources += [function(element,'void assemble_div_u(struct'),
                    function(element,'void get_elt_f(E,el')]
        sources.append(drive[drive.index('const char *const eba_power_names'):])
        sources += [function(profile,'static int add_f64('),
                    function(profile,'static int write_eba_power_npz('),
                    (ROOT/'tests/mechanical_power/fixture_main.c').read_text()]
        (cls.path/'test.c').write_text('\n'.join(sources))
        subprocess.run([os.environ.get('MPICC','mpicc'),'-std=gnu99',
                        '-Wno-deprecated-non-prototype','-I'+str(ROOT/'lib'),
                        '-I'+str(ROOT/'tests/mechanical_power'),str(cls.path/'test.c'),
                        str(ROOT/'lib/Npz_writer.c'),'-lz','-lm','-o',str(cls.path/'test')],
                       check=True,text=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def run_case(self, mode, ranks=1):
        p = self.path/f'{mode}.npz'
        command = [str(self.path/'test'),str(p),str(mode)]
        if ranks>1: command = ['mpiexec','-n',str(ranks)]+command
        run = subprocess.run(command,
                             check=False,capture_output=True,text=True,timeout=45,
                             env={**os.environ,'OMPI_MCA_btl':'self,sm'})
        if run.returncode: raise RuntimeError(run.stderr)
        return np.load(p),run.stdout

    def test_closed_budget_and_serialized_snapshot(self):
        a, log = self.run_case(0)
        self.assertEqual(a['mechanical_valid'],1)
        self.assertEqual(a['mechanical_step'],12)
        self.assertEqual(a['mechanical_elapsed_time'],0.125)
        self.assertNotIn('mechanical_Wphase_pPv',a.files)
        self.assertNotIn('Wphase_pPv',log)
        self.assertAlmostEqual(float(a['mechanical_Roperator']),0,places=11)
        self.assertAlmostEqual(float(a['mechanical_Rbody_split']),0,places=11)
        self.assertGreater(abs(float(a['mechanical_Wpressure'])),0)
        self.assertGreater(abs(float(a['mechanical_Pother'])),0)
        self.assertGreater(abs(float(a['mechanical_Wtraction'])),0)
        self.assertAlmostEqual(float(a['mechanical_Rmechanical']),
                               float(a['mechanical_Rheating_operator']),places=11)
        for key in a.files:
            if key.endswith('_shell_integral'):
                self.assertAlmostEqual(float(a[key].sum()),float(a[key[:-15]]),places=11)
        for line in log.splitlines():
            fields=line.split()
            if len(fields)==2 and 'mechanical_'+fields[0] in a:
                self.assertEqual(float(fields[1]),float(a['mechanical_'+fields[0]]))
        # The producer intentionally advances the state before NPZ output.
        self.assertEqual(a['mechanical_pre_rigid_rotation'],1)

    def test_pPv_work_is_in_phase_total_and_body_closure(self):
        a,log=self.run_case(10)
        self.assertIn('Wphase_pPv',log)
        self.assertGreater(abs(float(a['mechanical_Wphase_pPv'])),1e-6)
        phase_sum=sum(float(a['mechanical_Wphase_'+p])
                      for p in ('410','520','660','pPv'))
        self.assertAlmostEqual(float(a['mechanical_Wphase_total']),phase_sum,places=11)
        self.assertAlmostEqual(float(a['mechanical_Rbody_split']),0,places=11)
        self.assertAlmostEqual(float(a['mechanical_Wphase_pPv_shell_integral'].sum()),
                               float(a['mechanical_Wphase_pPv']),places=11)

    def test_gp4_force_work_and_nodal_background(self):
        # Three independent loads enter get_elt_f in addition to the nodal
        # thermal, chemical and optional pPv background. Di/Atemp = 1/2.
        unit_work = 0.5 * sum((2*i-23)*(0.2+i*0.01) for i in range(24)) / 256
        for legacy, gp4 in ((0, 11), (10, 12)):
            with self.subTest(gp4=gp4):
                baseline, _ = self.run_case(legacy)
                data, _ = self.run_case(gp4)
                for key in ('mechanical_Wthermal', 'mechanical_Wchemical'):
                    self.assertAlmostEqual(float(data[key]), float(baseline[key]), places=12)
                expected = 0.0
                for k, phase in enumerate(('410', '520', '660'), 1):
                    key = 'mechanical_Wphase_' + phase
                    self.assertAlmostEqual(float(data[key]), k*unit_work, places=12)
                    self.assertAlmostEqual(float(data[key+'_shell_integral'].sum()),
                                           k*unit_work, places=12)
                    expected += k*unit_work
                key = 'mechanical_Wphase_pPv'
                if gp4 == 12:
                    self.assertAlmostEqual(float(data[key]), float(baseline[key]), places=12)
                    expected += float(baseline[key])
                else:
                    self.assertNotIn(key, data.files)
                self.assertAlmostEqual(float(data['mechanical_Wphase_total']), expected, places=12)
                self.assertAlmostEqual(float(data['mechanical_Rbody_split']), 0, places=11)
                self.assertAlmostEqual(float(data['mechanical_Roperator']), 0, places=11)

    def test_free_dof_residual_is_visible(self):
        a,_=self.run_case(1)
        self.assertGreater(abs(float(a['mechanical_Roperator'])),1e-6)
        self.assertAlmostEqual(float(a['mechanical_Rbody_split']),0,places=11)

    def test_coupled_prescribed_and_free_row(self):
        a,log=self.run_case(8)
        self.assertAlmostEqual(float(a['mechanical_Roperator']),0,places=11)
        self.assertIn('EBA_FULL_K_AUDIT version=2',log)
        self.assertGreater(float(a['mechanical_Dvisc_operator']),0)

    def test_augmented_work_is_separated_from_physical_heat(self):
        a,_=self.run_case(9)
        self.assertAlmostEqual(float(a['mechanical_Raug_operator']),0,places=11)
        self.assertGreater(float(a['mechanical_Daug_operator']),0)
        self.assertGreater(abs(float(a['mechanical_Roperator'])),1e-8)
        self.assertAlmostEqual(float(a['mechanical_Roperator']),
            float(a['mechanical_Daug_operator']-a['mechanical_Pplate_aug_correction']
                -a['mechanical_Pother_aug_correction']),places=11)

    def test_two_rank_shared_node_ownership(self):
        for mode in (8, 12):
            with self.subTest(mode=mode):
                serial,_=self.run_case(mode)
                expected={k:serial[k].copy() for k in serial.files}
                parallel,_=self.run_case(mode,ranks=2)
                for k in expected:
                    np.testing.assert_allclose(parallel[k],expected[k],rtol=1e-12,atol=1e-12,err_msg=k)

    def test_missing_snapshot_is_not_zero_power(self):
        a,_=self.run_case(2)
        self.assertEqual(a.files,['mechanical_valid'])
        self.assertEqual(a['mechanical_valid'],0)

    def test_zero_dissipation_number(self):
        a,_=self.run_case(3)
        self.assertEqual(a['mechanical_scale_Di_over_Atemp'],0)
        for key in a.files:
            if key.startswith('mechanical_R') or key.endswith('_shell_integral'):
                self.assertTrue(np.all(a[key]==0))

    def test_pressure_gauge_preserves_closed_budget(self):
        a,_=self.run_case(4)
        self.assertAlmostEqual(float(a['mechanical_Roperator']),0,places=10)

    def test_stationary_state_has_no_work(self):
        a,_=self.run_case(5)
        for key in a.files:
            if key.startswith(('mechanical_P','mechanical_W','mechanical_Q',
                               'mechanical_Dvisc','mechanical_R')):
                self.assertTrue(np.all(a[key]==0),key)

    def test_qvis_diagnose_and_apply_keep_mechanical_balance(self):
        base,_ = self.run_case(0)
        diag,_ = self.run_case(6)
        applied,_ = self.run_case(7)
        for data in (diag,applied):
            for name in ('Qvisc','Pplate','Dvisc_operator','Roperator','Rmechanical'):
                self.assertEqual(data['mechanical_'+name],base['mechanical_'+name])
            self.assertGreater(data['mechanical_Qvisc'],data['mechanical_Qvisc_capped'])
            self.assertEqual(data['mechanical_Qvisc_limited_volume'],1.0)
            for name in ('Qvisc_capped','Qvisc_used','Qvisc_removed','Qvisc_potential_removed','Qvisc_limited_volume'):
                self.assertAlmostEqual(float(data['mechanical_'+name]),
                    float(data['mechanical_'+name+'_shell_integral'].sum()),places=12)
        self.assertEqual(diag['mechanical_Qvisc_removed'],0.0)
        self.assertEqual(diag['mechanical_Qvisc_used'],diag['mechanical_Qvisc'])
        self.assertEqual(applied['mechanical_Qvisc_used'],applied['mechanical_Qvisc_capped'])
        self.assertAlmostEqual(float(applied['mechanical_Qvisc_removed']),
                              float(diag['mechanical_Qvisc_potential_removed']),places=12)

if __name__ == '__main__':
    unittest.main()
