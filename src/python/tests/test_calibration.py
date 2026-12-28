"""Short orchestration tests: mocked registration, actual watchdog and native planner."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import unittest
from unittest.mock import patch
import numpy as np
import mplus
from mplus import calibration as workflow

class Calibration(unittest.TestCase):
    def test_sparse_mapping_probes_match_dense_rotated_reference(self):
        import SimpleITK as sitk
        reference = sitk.Image([23, 19, 17], sitk.sitkFloat32)
        reference.SetSpacing((1.3, 2.1, .8))
        reference.SetOrigin((12., -5., 8.))
        angle = .2
        reference.SetDirection((np.cos(angle), -np.sin(angle), 0.,
                                np.sin(angle), np.cos(angle), 0., 0., 0., 1.))
        affine = sitk.AffineTransform(3)
        affine.SetMatrix((1.02, .03, 0., 0., .98, .02, .01, 0., 1.))
        affine.SetTranslation((2., -3., .5))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'affine.h5'
            sitk.WriteTransform(affine, str(path))
            transform = mplus.read_transform(str(path))
            dense = mplus.displacement_field(transform, reference).reshape(-1, 3)
            expected = dense[::max(1, int(np.ceil(len(dense)/512)))]
            sparse = workflow._mapping_probes(transform, reference)
            self.assertLessEqual(len(sparse), 512)
            np.testing.assert_allclose(sparse, expected, atol=5e-13, rtol=0)

    def test_native_optimizer_stop_classification(self):
        for code in (-1, 0, 6, 7, 8, 9, 10):
            self.assertTrue(workflow._optimizer_failures([{'stop':f'ITK conjugate_gradient: VNL termination code {code}'}]))
        for code in (1, 2, 3, 4, 5):
            self.assertFalse(workflow._optimizer_failures([{'stop':f'ITK conjugate_gradient: VNL termination code {code}'}]))
        self.assertTrue(workflow._optimizer_failures([{'stop':'LBFGS: Failure'}]))
        self.assertTrue(workflow._optimizer_failures([{'stop':'LBFGSBOptimizer: Unspecified Failure'}]))
        self.assertTrue(workflow._optimizer_failures([{'stop':'LBFGSOptimizer: User requested'}]))
        self.assertFalse(workflow._optimizer_failures([{'stop':'LBFGS: configured derivative exactly zero at initialization'}]))

    def test_optimizer_balancing_plan(self):
        c={'backend':'cpu','stages':[{'transform':'bspline','metric':{'mi':{'weight':0},'mse':{'weight':1}},'optimizer':{'type':'lbfgsb'}}]}
        resources={'cpu_threads':1,'ram_available_bytes':1024*1048576,'cuda_available':False}
        plan=json.loads(mplus._mplus.calibration_plan(json.dumps(c),5,256,3,0,json.dumps(resources),True,True))
        self.assertEqual([x['name'] for x in plan['candidates']],['requested','alternate_optimizer','fixed_balance'])
        self.assertEqual(plan['candidates'][1]['screen']['stages'][0]['optimizer']['type'],'lbfgs')
        self.assertTrue(plan['candidates'][2]['screen']['stages'][0]['metric']['balancing']['enabled'])

    def test_protocol_resume_and_provenance(self):
        f=mplus.Image(np.ones((4,4,4),dtype='float32'))
        resources={'cpu_threads':2,'ram_available_bytes':1024*1048576,'cuda_available':False}
        def execute(job_path,deadline,memory,state,state_path):
            job=json.loads(Path(job_path).read_text())
            Path(job['result']).with_suffix('.h5').write_bytes(b'mock accepted map')
            # Deliberately bad Dice winner is rejected before ranking.
            bad='smooth_screen' in str(job_path)
            result={'acceptable':not bad,'image_score':.5,'overlap_score':1 if bad else .7,
                    'elapsed_seconds':.01,'peak_rss_mb':100,'strain':.1,'fold_fraction':.1 if bad else 0}
            workflow._json(job['result'],result)
            return {'returncode':0,'rejection':None,'sampled_peak_rss_mb':100,'log':'mock'}
        c={'registration':{'initialization':'legacy'},'calibration':{'budget_seconds':5,'maximum_candidates':2,'maximum_refinements':1}}  # preserve this legacy coordinator fixture
        with tempfile.TemporaryDirectory() as directory, patch.object(mplus._mplus,'calibration_hardware',return_value=json.dumps(resources)),patch.object(workflow,'_execute',side_effect=execute) as worker:
            result=mplus.calibrate(f,f,c,output=directory)
            self.assertEqual(result['status'],'completed')
            self.assertNotEqual(result['selected_job'],'smooth_screen')
            self.assertTrue(Path(result['selected_config']).exists())
            count=worker.call_count
            self.assertEqual(mplus.calibrate(f,f,c,output=directory,resume=True)['selected_job'],result['selected_job'])
            self.assertEqual(worker.call_count,count)
            changed=mplus.Image(np.zeros((4,4,4),dtype='float32'))
            with self.assertRaisesRegex(ValueError,'immutable'):
                mplus.calibrate(changed,f,c,output=directory,resume=True)
            self.assertEqual(worker.call_count,count)

    def test_auto_gpu_probe_rejects_trajectory_mismatch(self):
        f=mplus.Image(np.ones((4,4,4),dtype='float32'))
        resources={'cpu_threads':2,'ram_available_bytes':1024*1048576,'cuda_available':True,'cuda':{'free_bytes':1024*1048576}}
        native_plan = mplus._mplus.calibration_plan
        def hypothetical_probe_plan(*args):
            # Exercise coordinator policy on CPU-only builds too; no CUDA work
            # is performed by the mocked workers in this orchestration test.
            args = list(args)
            hardware = json.loads(args[5]); hardware['cuda_available'] = False
            args[5] = json.dumps(hardware)
            plan = json.loads(native_plan(*args))
            plan['candidates'][1]['name'] = 'cuda_probe'
            return json.dumps(plan)
        def execute(job_path,deadline,memory,state,state_path):
            job=json.loads(Path(job_path).read_text());gpu='cuda_probe' in str(job_path)
            Path(job['result']).with_suffix('.h5').write_bytes(b'mock accepted map')
            workflow._json(job['result'],{'acceptable':True,'image_score':.9 if gpu else .5,
                'elapsed_seconds':.01 if gpu else .1,'mapping_probe_mm':[[0,0,0]],'gpu_objective_executed':gpu,
                'backward_mapping_probe_mm':[[1 if gpu else 0,0,0]],'fold_fraction':0})
            return {'returncode':0,'rejection':None,'sampled_peak_rss_mb':100,'log':'mock'}
        c={'registration':{'initialization':'legacy'},'backend':'auto','calibration':{'budget_seconds':5,'maximum_candidates':2,'maximum_refinements':0}}
        with tempfile.TemporaryDirectory() as directory,patch.object(mplus._mplus,'calibration_hardware',return_value=json.dumps(resources)),patch.object(workflow,'_execute',side_effect=execute),patch.object(mplus._mplus,'calibration_plan',side_effect=hypothetical_probe_plan):
            result=mplus.calibrate(f,f,c,output=directory)
            self.assertEqual(result['selected_job'],'requested_screen')
            gpu=next(j for j in result['jobs'] if j['name']=='cuda_probe_screen')
            self.assertFalse(gpu['acceptable'])
            self.assertEqual(gpu['cpu_cuda_mapping_max_mm'],1)
        def cpu_fallback(job_path,deadline,memory,state,state_path):
            record=execute(job_path,deadline,memory,state,state_path)
            job=json.loads(Path(job_path).read_text());path=Path(job['result'])
            result=json.loads(path.read_text());result['gpu_objective_executed']=False
            result['backward_mapping_probe_mm']=[[0,0,0]];workflow._json(path,result)
            return record
        with tempfile.TemporaryDirectory() as directory,patch.object(mplus._mplus,'calibration_hardware',return_value=json.dumps(resources)),patch.object(workflow,'_execute',side_effect=cpu_fallback),patch.object(mplus._mplus,'calibration_plan',side_effect=hypothetical_probe_plan):
            result=mplus.calibrate(f,f,c,output=directory)
            gpu=next(j for j in result['jobs'] if j['name']=='cuda_probe_screen')
            self.assertFalse(gpu['acceptable'])
            self.assertEqual(gpu['automatic_backend_rejection'],'no measured GPU objective execution')
        def failed_reference(job_path,deadline,memory,state,state_path):
            if 'cuda_probe' in str(job_path): raise AssertionError('invalid CPU trajectory was accelerated')
            job=json.loads(Path(job_path).read_text());workflow._json(job['result'],{'acceptable':False,'elapsed_seconds':.1})
            return {'returncode':0,'rejection':None,'sampled_peak_rss_mb':100,'log':'mock'}
        with tempfile.TemporaryDirectory() as directory,patch.object(mplus._mplus,'calibration_hardware',return_value=json.dumps(resources)),patch.object(workflow,'_execute',side_effect=failed_reference) as worker,patch.object(mplus._mplus,'calibration_plan',side_effect=hypothetical_probe_plan):
            result=mplus.calibrate(f,f,c,output=directory)
            self.assertEqual(worker.call_count,1)
            gpu=next(j for j in result['jobs'] if j['name']=='cuda_probe_screen')
            self.assertTrue(gpu['execution']['skipped'])

    @unittest.skipUnless(mplus.capabilities()['cuda_built'], 'owner GPU build planner check')
    def test_gpu_plan_places_only_supported_stage_components(self):
        # Planner only: no CUDA context, image IO or optimization.
        resources={'cpu_threads':2,'ram_available_bytes':1024*1048576,'cuda_available':True,
                   'cuda':{'free_bytes':1024*1048576}}
        stages=[{'transform':kind,'metric':{'mi':{'weight':0},'mse':{'weight':1}}}
                for kind in ('rigid','bspline')]
        c={'backend':'auto','stages':stages,'calibration':{'automatic':True}}
        plan=json.loads(mplus._mplus.calibration_plan(json.dumps(c),5,256,2,0,json.dumps(resources)))
        probe=next(x for x in plan['candidates'] if x['name']=='hybrid_probe')
        self.assertNotIn('mse',probe['screen']['stages'][0]['metric']['backends'])
        self.assertEqual(probe['screen']['stages'][1]['metric']['backends']['mse'],'cuda')
        self.assertEqual(probe['refine']['backend'],'cpu')


    def test_recover_completed_worker_without_repeating(self):
        f=mplus.Image(np.ones((4,4,4),dtype='float32'))
        roi=mplus.Image(np.ones((4,4,4),dtype='int16'))
        resources={'cpu_threads':1,'ram_available_bytes':1024*1048576,'cuda_available':False}
        def interrupted(job_path,deadline,memory,state,state_path):
            job=json.loads(Path(job_path).read_text())
            workflow._json(job['result'],{'acceptable':True,'image_score':.5,'elapsed_seconds':.1,
                'peak_rss_mb':100,'fingerprint':workflow._fingerprint()})
            Path(job['result']).with_suffix('.h5').write_bytes(b'mock completed map')
            state['running']={'pid':99999999,'job':str(job_path)}
            workflow._json(state_path,state)
            raise RuntimeError('simulated coordinator interruption')
        c={'registration':{'initialization':'legacy'},'calibration':{'budget_seconds':5,'maximum_candidates':1,'maximum_refinements':0}}
        with tempfile.TemporaryDirectory() as directory,patch.object(mplus._mplus,'calibration_hardware',return_value=json.dumps(resources)),patch.object(workflow,'_execute',side_effect=interrupted) as worker:
            with self.assertRaisesRegex(RuntimeError,'interruption'):
                mplus.calibrate(f,f,c,output=directory,fixed_labels=roi,moving_labels=roi)
            result=mplus.calibrate(f,f,c,output=directory,resume=True,fixed_labels=roi,moving_labels=roi)
            selected=json.loads(Path(result['selected_config']).read_text())
            self.assertTrue(Path(selected['inputs']['fixed_labels']).is_file())
            self.assertEqual(selected['outputs'],{})
            self.assertEqual(worker.call_count,1)
            self.assertEqual(result['selected_job'],'requested_screen')
            self.assertTrue(result['jobs'][0]['execution']['recovered_completed_worker'])

    def test_orphan_transform_is_not_registered_again(self):
        f=mplus.Image(np.ones((4,4,4),dtype='float32'))
        resources={'cpu_threads':1,'ram_available_bytes':1024*1048576,'cuda_available':False}
        def interrupted(job_path,deadline,memory,state,state_path):
            job=json.loads(Path(job_path).read_text())
            Path(job['result']).with_suffix('.h5').write_bytes(b'retained transform')
            state['running']={'pid':99999999,'job':str(job_path)}
            workflow._json(state_path,state)
            raise RuntimeError('simulated interruption')
        c={'registration':{'initialization':'legacy'},'calibration':{'budget_seconds':5,'maximum_candidates':1,'maximum_refinements':0}}
        with tempfile.TemporaryDirectory() as directory,patch.object(mplus._mplus,'calibration_hardware',return_value=json.dumps(resources)),patch.object(workflow,'_execute',side_effect=interrupted) as worker:
            with self.assertRaisesRegex(RuntimeError,'interruption'):mplus.calibrate(f,f,c,output=directory)
            result=mplus.calibrate(f,f,c,output=directory,resume=True)
            self.assertEqual(worker.call_count,1)
            self.assertEqual(result['status'],'no_acceptable_configuration')
            self.assertIn('saved_transform_without_complete_report',result['jobs'][0]['execution']['rejection'])

    def test_quality_report_without_map_cannot_win(self):
        image = mplus.Image(np.ones((4,4,4), dtype='float32'))
        resources = {'cpu_threads': 1, 'ram_available_bytes': 1024*1048576, 'cuda_available': False}
        config = {'registration': {'initialization': 'legacy'}, 'calibration': {
            'budget_seconds': 5, 'maximum_candidates': 1, 'maximum_refinements': 0}}
        def execute(job_path, deadline, memory, state, state_path):
            job = json.loads(Path(job_path).read_text())
            workflow._json(job['result'], {'acceptable': True, 'image_score': .9,
                'elapsed_seconds': .01, 'peak_rss_mb': 1, 'fold_fraction': 0})
            return {'returncode': 0, 'rejection': None, 'sampled_peak_rss_mb': 1, 'log': 'mock'}
        with tempfile.TemporaryDirectory() as directory, patch.object(mplus._mplus,
                'calibration_hardware', return_value=json.dumps(resources)), patch.object(
                workflow, '_execute', side_effect=execute):
            result = mplus.calibrate(image, image, config, output=directory)
            self.assertEqual(result['status'], 'no_acceptable_configuration')
            self.assertEqual(result['jobs'][0]['rejection'], 'missing_registration_transform')
            self.assertNotIn('selected_config', result)

    def test_explicit_dice_guidance_is_required(self):
        self.assertTrue(workflow._explicit_primary_guidance({'stages': [
            {'metric': {'dice': {'weight': 1}}}]}))
        self.assertTrue(workflow._explicit_primary_guidance({'backward_stages': [
            {'metric': {'dice': {'weight': 1}}}]}))
        self.assertFalse(workflow._explicit_primary_guidance({'stages': [
            {'metric': {'sampler': 'random', 'sampler_boundary_fraction': .25}}]}))

    def test_fractional_candidate_limit_is_not_truncated(self):
        image = mplus.Image(np.ones((4,4,4), dtype='float32'))
        config = {'registration': {'initialization': 'legacy'},
                  'calibration': {'maximum_candidates': 1.5}}
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, 'maximum_candidates must be an integer'):
                mplus.calibrate(image, image, config, output=directory)

    def test_initializer_probe_does_not_ignore_explicit_landmarks(self):
        image = mplus.Image(np.ones((4,4,4), dtype='float32'))
        config = {'inputs': {'initial_landmarks': 'landmarks.json'}, 'stages': [
            {'transform': 'rigid'}], 'registration': {'initialization': {'strategy': 'auto'}}}
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, 'initializer probes do not support initial_landmarks'):
                mplus.calibrate(image, image, config, output=directory)

    def test_changed_worker_map_cannot_be_selected(self):
        image = mplus.Image(np.ones((4,4,4), dtype='float32'))
        resources = {'cpu_threads': 1, 'ram_available_bytes': 1024*1048576, 'cuda_available': False}
        config = {'registration': {'initialization': 'legacy'}, 'calibration': {
            'budget_seconds': 5, 'maximum_candidates': 1, 'maximum_refinements': 0}}
        def execute(job_path, deadline, memory, state, state_path):
            job = json.loads(Path(job_path).read_text())
            artifact = Path(job['result']).with_suffix('.h5')
            artifact.write_bytes(b'original fixture map')
            workflow._json(job['result'], {'acceptable': True, 'image_score': .9,
                'elapsed_seconds': .01, 'peak_rss_mb': 1, 'fold_fraction': 0,
                'transform': {'path': str(artifact), 'sha256': workflow._hash(artifact)}})
            artifact.write_bytes(b'changed fixture map')
            return {'returncode': 0, 'rejection': None, 'sampled_peak_rss_mb': 1, 'log': 'mock'}
        with tempfile.TemporaryDirectory() as directory, patch.object(mplus._mplus,
                'calibration_hardware', return_value=json.dumps(resources)), patch.object(
                workflow, '_execute', side_effect=execute):
            with self.assertRaisesRegex(ValueError, 'immutable accepted registration transform'):
                mplus.calibrate(image, image, config, output=directory)
            self.assertFalse((Path(directory)/'selected_config.json').exists())

    def test_worker_deadline(self):
        original=subprocess.Popen
        with tempfile.TemporaryDirectory() as directory:
            job=Path(directory)/'job.json';job.write_text('{}')
            def launch(*args,**kw):return original([sys.executable,'-c','import time;time.sleep(2)'],**kw)
            with patch.object(workflow.subprocess,'Popen',side_effect=launch):
                start=time.monotonic()
                result=workflow._execute(job,start+.1,1024,{},Path(directory)/'status.json')
                self.assertEqual(result['rejection'],'time_budget_exhausted')
                self.assertLess(time.monotonic()-start,1)
                result=workflow._execute(job,time.monotonic()+1,.01,{},Path(directory)/'memory.json')
                self.assertEqual(result['rejection'],'memory_budget_exceeded')

if __name__=='__main__':unittest.main()
