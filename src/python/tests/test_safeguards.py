"""Configuration-only usability checks; requires matching current native extension."""
import copy
import unittest
import mplus


class Safeguards(unittest.TestCase):
    def test_recurrence_uses_shared_native_rules_and_bounds(self):
        request = mplus.configure_sequence(['rigid', 'similarity', 'rigid', 'similarity', 'bspline'])
        result = mplus.configure_safeguards(request, stopping={'mode': 'stability',
            'rules': ['recurrence'], 'recurrence_window': 16,
            'recurrence_minimum_lag': 3, 'recurrence_mm': .05})
        self.assertFalse(request['stages'][0]['convergence']['early_stop'])
        for stage in result['stages']:
            self.assertEqual(stage['convergence']['rules'], ['recurrence'])
            self.assertEqual(stage['convergence']['recurrence_minimum_lag'], 3)
            self.assertTrue(stage['convergence']['early_stop'])
        for invalid in ({'recurrence_window': 65}, {'recurrence_minimum_lag': 1},
                        {'recurrence_minimum_lag': 1.5}, {'recurrence_mm': -1}):
            with self.assertRaises(ValueError):
                mplus.configure_safeguards(request, stopping={'mode': 'stability', **invalid})

    def test_native_anatomical_recovery_and_stability_configuration(self):
        config=mplus.configure_anatomical({'stages':[{'name':'deform','transform':'bspline'}]},labels=True)
        self.assertTrue(config['registration']['initialization']['roi_surface_seed'])
        config=mplus.configure_recovery(config,[{'sampling':.5,'optimizer':'rsgd'}],labels=True)
        original=copy.deepcopy(config)
        result=mplus.configure_safeguards(config,labels=True,stopping={'mode':'stability',
            'rules':['objective','gradient'],'window':4,'combine':'all','action':'advance_stage'})
        self.assertEqual(config,original)
        self.assertEqual(result['stages'][0]['recovery']['retries'][0]['sampling'],.5)
        self.assertEqual(result['stages'][0]['convergence']['rules'],['objective','gradient'])
        with self.assertRaises(Exception):
            mplus.configure_anatomical({'registration':{'bidirectional':True}},labels=True)


    def test_repeated_sequence_preserves_explicit_options(self):
        sequence = ['similarity', 'rigid', 'similarity', 'rigid', 'scale', 'similarity', 'affine',
                    {'transform': 'bspline', 'grid': {'spacing_mm': 30}}, {'transform': 'svf'}]
        original = copy.deepcopy(sequence)
        result = mplus.configure_sequence(sequence, iterations=8)
        self.assertEqual(sequence, original)
        self.assertEqual(len(result['stages']), 9)
        self.assertEqual(len(set(s['name'] for s in result['stages'])), 9)
        self.assertTrue(all(s['linear_handoff'] == 'compose' for s in result['stages'][:7]))
        self.assertEqual(result['stages'][4]['transform'], 'scale')
        self.assertEqual(result['stages'][7]['grid']['spacing_mm'], 30)
        self.assertTrue(all(s['optimizer']['iterations'] == 8 for s in result['stages']))
        self.assertEqual(mplus.configure_sequence([{'transform': 'rigid', 'optimizer': {'iterations': 2}}],
                                                iterations=8)['stages'][0]['optimizer']['iterations'], 2)

    def test_sequence_errors_are_explicit(self):
        for sequence in ([], 'rigid', [False], [{}]):
            with self.assertRaises(ValueError):mplus.configure_sequence(sequence)
        with self.assertRaisesRegex(Exception, 'linear stage after'):
            mplus.configure_sequence(['bspline', 'rigid'])
        with self.assertRaisesRegex(Exception, 'single final stage'):
            mplus.configure_sequence(['svf', 'bspline'])
        for iterations in (True, 1.5, -1):
            with self.assertRaises(ValueError):mplus.configure_sequence(['rigid'], iterations=iterations)

    def test_monitor_preserves_request_and_native_defaults(self):
        request = {'preset': 'similarity+bspline'}
        original = copy.deepcopy(request)
        before = mplus.resolve_config(request)
        result = mplus.configure_safeguards(request, stopping={'mode': 'monitor'})
        self.assertEqual(request, original)
        for prior, stage in zip(before['stages'], result['stages']):
            self.assertEqual(prior['optimizer'], stage['optimizer'])
            self.assertEqual(prior['metric'], stage['metric'])
            self.assertTrue(stage['convergence']['enabled'])
            self.assertFalse(stage['convergence']['early_stop'])
        self.assertEqual(before['registration'], result['registration'])

    def test_selected_forward_and_backward_stopping(self):
        stages = [{'name': 'rigid', 'transform': 'rigid'}, {'name': 'deform', 'transform': 'bspline'}]
        result = mplus.configure_safeguards({'stages': stages, 'backward_stages': stages},
            stopping={'mode': 'motion', 'minimum_iterations': 12, 'patience': 4, 'motion_mm': .02}, stage_indices=[1])
        for key in ('stages', 'backward_stages'):
            self.assertFalse(result[key][0]['convergence']['enabled'])
            self.assertTrue(result[key][1]['convergence']['early_stop'])
            self.assertEqual(result[key][1]['convergence']['patience'], 4)

    def test_stage_pairs_and_roi_paths(self):
        request = {'preset': 'similarity+bspline', 'inputs': {'fixed_labels': 'f.nii', 'moving_labels': 'm.nii'}}
        result = mplus.configure_safeguards(request, checkpoint_scope='stage_pairs',
            tissues={'1': {'minimum_dice': .8}}, preserve_roi_quality=True, continue_after_rejection=True)
        self.assertTrue(result['registration']['bidirectional'])
        quality = result['registration']['deformation_quality']
        self.assertEqual(quality['checkpoint_scope'], 'stage_pairs')
        self.assertTrue(quality['enabled'] and quality['reject'] and quality['rollback'])
        self.assertEqual(result['inputs']['fixed_labels'], 'f.nii')
        self.assertEqual(quality['tissues']['1']['minimum_dice'], .8)
        self.assertNotIn('registration', request)

    def test_explanation_is_serializable_and_scope_is_explicit(self):
        import json
        result = mplus.explain_config({'preset': 'similarity+bspline'})
        json.dumps(result, allow_nan=False)
        self.assertEqual(result['effective_checkpoint_scope'], 'stages')
        self.assertFalse(result['rollback_enabled'])
        self.assertEqual(result['stages'][1]['monitoring_scope'], 'accepted_steps')
        self.assertEqual(result['stages'][1]['optimizer_settings']['projected_gradient_tolerance'], 1e-5)

    def test_unsupported_motion_rejected_before_execution(self):
        for request in ({'preset': 'svf'}, {'preset': 'bspline', 'registration': {'symmetric': True}},
                        {'stages': [{'transform': 'rigid', 'optimizer': {'type': 'lbfgs'}}]}):
            with self.assertRaisesRegex(Exception, 'early_stop'):
                mplus.configure_safeguards(request, stopping={'mode': 'motion'})

    def test_invalid_options_do_not_silently_change_settings(self):
        for stopping in ({'mode': 'lyapunov'}, {'mode': 'motion', 'dice_change': .001},
                         {'mode': 'motion', 'patience': 1.5}, {'mode': 'monitor', 'probes': True}):
            with self.assertRaises(ValueError):
                mplus.configure_safeguards(stopping=stopping)
        for indices in ([], [True], [-1], [0, 0], [99]):
            with self.assertRaises(ValueError):
                mplus.configure_safeguards(stopping={'mode': 'monitor'}, stage_indices=indices)

    def test_incompatible_pairing_rejected(self):
        request = {'stages': [{'name': 'a', 'transform': 'bspline'}],
                   'backward_stages': [{'name': 'b', 'transform': 'bspline'}]}
        with self.assertRaisesRegex(Exception, 'matching.*names'):
            mplus.configure_safeguards(request, checkpoint_scope='stage_pairs')
        with self.assertRaisesRegex(Exception, 'independent bidirectional'):
            mplus.configure_safeguards({'preset': 'bspline', 'registration': {'symmetric': True}},
                                      checkpoint_scope='stage_pairs')


if __name__ == '__main__':
    unittest.main()
