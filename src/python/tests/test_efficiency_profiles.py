"""Planner-only checks of new opt-in profiles; never launches registration."""
import json
import unittest
import mplus

class EfficiencyProfiles(unittest.TestCase):
    def test_bounded_explicit_profiles(self):
        config={'backend':'cpu','stages':[{'transform':'bspline','metric':{'mi':{'weight':1}},
                'optimizer':{'type':'lbfgsb'}}]}
        resources={'cpu_threads':1,'ram_available_bytes':1024*1048576,'cuda_available':False}
        plan=json.loads(mplus._mplus.calibration_plan(json.dumps(config),5,256,3,0,
            json.dumps(resources),False,False,True,True))
        self.assertEqual([p['name'] for p in plan['candidates']],
                         ['requested','experimental_frozen_sampling','experimental_motion_stop'])
        sample=plan['candidates'][1]['screen']['stages'][0]['metric']
        self.assertEqual(sample['sampler'],'anatomical')
        self.assertEqual(sample['sampler_boundary_fraction'],0)
        self.assertLessEqual(sample['sampler_memory_limit_bytes'],32*1048576)
        self.assertTrue(plan['candidates'][2]['screen']['stages'][0]['convergence']['early_stop'])
        self.assertFalse(plan['candidates'][0]['screen']['stages'][0]['convergence']['enabled'])
        self.assertEqual(plan['budget_seconds'],5)
        self.assertEqual(plan['maximum_refinements'],0)
        self.assertEqual(plan['memory_limit_mb'],256)
        self.assertEqual(plan['candidates'][1]['screen']['backend'],'cpu')

    def test_candidate_cap_provenance(self):
        c={'backend':'cpu','stages':[{'transform':'bspline'}]}
        hardware={'cpu_threads':1,'ram_available_bytes':1024*1048576,'cuda_available':False}
        plan=json.loads(mplus._mplus.calibration_plan(json.dumps(c),5,256,2,0,json.dumps(hardware),False,False,True,True))
        self.assertEqual(len(plan['candidates']),2)
        skipped={p['profile']:p['reason'] for p in plan['skipped_profiles']}
        self.assertIn('candidate cap',skipped['experimental_motion_stop'])

    def test_auxiliary_budget_validation(self):
        for budget in (-1,0,1,16383,1.5):
            with self.assertRaises((mplus.ConfigError,ValueError)):
                mplus.resolve_config({'stages':[{'transform':'bspline','metric':{'sampler_memory_limit_bytes':budget}}]})

    def test_hybrid_context_validation(self):
        c={'backend':'hybrid','stages':[{'transform':'bspline',
           'metric':{'mi':{'weight':1},'backends':{'mi':'cpu'}}}]}
        self.assertEqual(mplus.resolve_config(c)['stages'][0]['metric']['backends']['mi'],'cpu')
        c['backend']='cpu'
        with self.assertRaises((mplus.ConfigError,ValueError)):mplus.resolve_config(c)

if __name__=='__main__':unittest.main()
