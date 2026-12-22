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
        def execute(job_path,deadline,memory,state,state_path):
            job=json.loads(Path(job_path).read_text());gpu='cuda_probe' in str(job_path)
            workflow._json(job['result'],{'acceptable':True,'image_score':.9 if gpu else .5,
                'elapsed_seconds':.01 if gpu else .1,'mapping_probe_mm':[[1 if gpu else 0,0,0]],'fold_fraction':0})
            return {'returncode':0,'rejection':None,'sampled_peak_rss_mb':100,'log':'mock'}
        c={'registration':{'initialization':'legacy'},'backend':'auto','calibration':{'budget_seconds':5,'maximum_candidates':2,'maximum_refinements':0}}
        with tempfile.TemporaryDirectory() as directory,patch.object(mplus._mplus,'calibration_hardware',return_value=json.dumps(resources)),patch.object(workflow,'_execute',side_effect=execute):
            result=mplus.calibrate(f,f,c,output=directory)
            self.assertEqual(result['selected_job'],'requested_screen')
            gpu=next(j for j in result['jobs'] if j['name']=='cuda_probe_screen')
            self.assertFalse(gpu['acceptable'])
            self.assertEqual(gpu['cpu_cuda_mapping_max_mm'],1)
        def failed_reference(job_path,deadline,memory,state,state_path):
            if 'cuda_probe' in str(job_path): raise AssertionError('invalid CPU trajectory was accelerated')
            job=json.loads(Path(job_path).read_text());workflow._json(job['result'],{'acceptable':False,'elapsed_seconds':.1})
            return {'returncode':0,'rejection':None,'sampled_peak_rss_mb':100,'log':'mock'}
        with tempfile.TemporaryDirectory() as directory,patch.object(mplus._mplus,'calibration_hardware',return_value=json.dumps(resources)),patch.object(workflow,'_execute',side_effect=failed_reference) as worker:
            result=mplus.calibrate(f,f,c,output=directory)
            self.assertEqual(worker.call_count,1)
            gpu=next(j for j in result['jobs'] if j['name']=='cuda_probe_screen')
            self.assertTrue(gpu['execution']['skipped'])


    def test_recover_completed_worker_without_repeating(self):
        f=mplus.Image(np.ones((4,4,4),dtype='float32'))
        roi=mplus.Image(np.ones((4,4,4),dtype='int16'))
        resources={'cpu_threads':1,'ram_available_bytes':1024*1048576,'cuda_available':False}
        def interrupted(job_path,deadline,memory,state,state_path):
            job=json.loads(Path(job_path).read_text())
            workflow._json(job['result'],{'acceptable':True,'image_score':.5,'elapsed_seconds':.1,
                'peak_rss_mb':100,'fingerprint':workflow._fingerprint()})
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
