"""Small native interface checks and mocked budget orchestration; no patient runs."""
import json
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch
import numpy as np
import mplus
from mplus import calibration as workflow

class ROIAutoconfiguration(unittest.TestCase):
    def test_profiles_and_expert_precedence(self):
        hardware={'cpu_threads':1,'ram_available_bytes':1024*1048576,'cuda_available':False}
        c=workflow._automatic_configuration({},'accurate')
        self.assertEqual(c['registration']['initialization']['strategy'],'auto')
        self.assertEqual(c['stages'][-1]['grid']['geometry'],'exact_spacing')
        self.assertEqual(c['stages'][-1]['initializer'],'approximate')
        plan=json.loads(mplus._mplus.calibration_plan(json.dumps(c),3,256,3,0,json.dumps(hardware)))
        self.assertEqual([x['name'] for x in plan['candidates']],['requested','correlation_native','mixed_fixed_balance'])
        self.assertTrue(plan['candidates'][0]['screen']['registration']['deformation_quality']['rollback'])
        self.assertEqual(plan['candidates'][1]['screen']['stages'][-1]['optimizer']['type'],'rsgd')
        self.assertTrue(plan['candidates'][2]['screen']['stages'][0]['metric']['balancing']['enabled'])
        explicit={'stages':[{'transform':'rigid','initializer':'identity'}]}
        self.assertEqual(workflow._automatic_configuration(explicit),explicit)
        with self.assertRaises(ValueError):workflow._automatic_configuration(explicit,'fast')
        self.assertFalse(workflow._optimizer_failures([{'stop':'Too many iterations. Iterations = 11\nLBFGSBOptimizer: Failed user requeset'}]))
        self.assertTrue(workflow._optimizer_failures([{'stop':'LBFGSB: abnormal termination in line search'}]))

    def test_automatic_regularized_bspline_accepts_scaled_similarity(self):
        import SimpleITK as sitk
        z,y,x=np.mgrid[-1:1:8j,-1:1:8j,-1:1:8j]
        f=mplus.Image(np.exp(-3*(x*x+y*y+z*z)).astype('float32'),(2,)*3,(-7,)*3)
        with tempfile.TemporaryDirectory() as directory:
            initial=sitk.Similarity3DTransform();initial.SetScale(1.05)
            path=str(Path(directory)/'scaled.h5');sitk.WriteTransform(initial,path)
            c=workflow._automatic_configuration({},'fast');c['backend']='cpu';c['threads']=1
            c['inputs']={'initial_transform':path};c['registration']['initialization']={'strategy':'legacy'}
            c['registration']['deformation_quality']['enabled']=False;c['registration']['deformation_quality']['rollback']=False
            for stage in c['stages']:
                stage['levels']=[{'shrink':1,'smoothing_mm':0}];stage['optimizer']['iterations']=0
                stage['metric']={'mi':{'weight':0},'mse':{'weight':1,'sampling':1}}
            result=mplus.register(f,f,c)
            self.assertTrue(np.isfinite(result.transform.transform_points(np.array([[1.,2.,3.]]))).all())
            self.assertTrue(any(report.get('stage')=='bspline' for report in result.reports),result.reports)

    def test_one_initializer_budget_resume_and_replay_assets(self):
        f=mplus.Image(np.ones((8,8,8),dtype='float32'))
        labels=mplus.Image(np.ones((8,8,8),dtype='int16'))
        hardware={'cpu_threads':1,'ram_available_bytes':1024*1048576,'cuda_available':False}
        calls=[]
        def execute(job_path,deadline,memory,state,state_path):
            self.assertGreater(deadline,time.monotonic());calls.append(str(job_path))
            job=json.loads(Path(job_path).read_text());result=Path(job['result'])
            if job.get('workflow')=='initialization':
                artifact=result.with_suffix('.h5');artifact.write_bytes(b'initializer fixture')
                payload={'initialization':{'guidance_usable':True,'selected':'roi_centroids_translation'},
                    'transform':{'path':str(artifact),'sha256':workflow._hash(artifact)},
                    'guidance':{k:job['inputs'][k] for k in ('fixed_labels','moving_labels')},'fingerprint':workflow._fingerprint()}
            else:
                c=job['config'];self.assertIn('initial_transform',c['inputs']);self.assertTrue(c['registration']['deformation_quality']['preserve_roi_quality'])
                self.assertEqual(c['registration']['initialization']['strategy'],'legacy')
                result.with_suffix('.h5').write_bytes(b'accepted fixture')
                payload={'acceptable':True,'image_score':.5,'overlap_score':.8,'elapsed_seconds':.01,'peak_rss_mb':10,'fold_fraction':0,'minimum_jacobian':1}
            workflow._json(result,payload)
            return {'returncode':0,'rejection':None,'sampled_peak_rss_mb':10,'log':'mock'}
        c={'calibration':{'profile':'fast','budget_seconds':5,'maximum_candidates':1,'maximum_refinements':0}}
        with tempfile.TemporaryDirectory() as directory,patch.object(mplus._mplus,'calibration_hardware',return_value=json.dumps(hardware)),patch.object(workflow,'_execute',side_effect=execute):
            result=mplus.calibrate(f,f,c,output=directory,fixed_labels=labels,moving_labels=labels)
            self.assertEqual(result['status'],'completed');self.assertEqual(len(calls),2)
            self.assertIn('selected_transform',result);self.assertTrue(Path(result['selected_config']).is_file())
            resumed=mplus.calibrate(f,f,c,output=directory,fixed_labels=labels,moving_labels=labels,resume=True)
            self.assertEqual(resumed['selected_job'],result['selected_job']);self.assertEqual(len(calls),2)
            Path(result['initialization']['transform']['path']).write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError,'immutable selected/initialization'):
                mplus.calibrate(f,f,c,output=directory,fixed_labels=labels,moving_labels=labels,resume=True)


class ROIInterfaces(unittest.TestCase):
    def test_shared_pyable_history_and_label_path_replay(self):
        from pyable import Imaginable
        import SimpleITK as sitk
        z,y,x=np.mgrid[-1:1:8j,-1:1:8j,-1:1:8j]
        fixed=mplus.Image(np.exp(-3*(x*x+2*y*y+z*z)).astype('float32'),(2,)*3,(-7,)*3)
        moving=mplus.Image(fixed.array,fixed.spacing,(-5,-8,-6))
        labels=mplus.Image(((x*x+y*y+z*z)<.6).astype('int16'),fixed.spacing,fixed.origin)
        ml=mplus.Image(labels.array,moving.spacing,moving.origin)
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            c={'threads':1,'backend':'cpu','registration':{'initialization':{'strategy':'auto','iterations':0},
                'deformation_quality':{'enabled':True,'rollback':True,'preserve_roi_quality':True,'tissues':{'1':{'minimum_dice':.9}}},
                'debug':{'enabled':True,'directory':str(root/'history'),'snapshot_inputs':True,'maximum_frames':12}},
               'stages':[{'transform':'rigid','levels':[{'shrink':1,'smoothing_mm':0}],
                'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},'optimizer':{'iterations':0}}]}
            _,_,result=Imaginable(image=moving.to_sitk()).registerTo(Imaginable(image=fixed.to_sitk()),backend='mplus',config=c,labels=ml.to_sitk(),other_labels=labels.to_sitk(),return_result=True)
            self.assertTrue(result.pair_report['initialization']['selected'].startswith('roi_'))
            self.assertTrue(all(x['accepted'] for x in result.pair_report['returned_deformation_quality']))
            index=json.loads((root/'history/index.json').read_text());self.assertEqual(index['status'],'completed')
            self.assertTrue(any(f['event']=='initialization_selected' for f in index['frames']))
            result.transform.write(str(root/'initial.h5'));sitk.WriteImage(labels.to_sitk(),str(root/'fixed_labels.nii.gz'));sitk.WriteImage(ml.to_sitk(),str(root/'moving_labels.nii.gz'))
            replay=json.loads(json.dumps(c));replay['registration']['debug'].update(directory=str(root/'replay_history'),snapshot_inputs=True);replay['inputs']={'initial_transform':str(root/'initial.h5'),'fixed_labels':str(root/'fixed_labels.nii.gz'),'moving_labels':str(root/'moving_labels.nii.gz')}
            again=mplus.register(fixed,moving,replay)
            points=np.array([[0.,0,0],[2.,-2,1.]])
            np.testing.assert_allclose(again.transform.transform_points(points),result.transform.transform_points(points),atol=1e-12)
            self.assertEqual(again.pair_report['initialization']['selected'],'explicit_transform')
            self.assertEqual(again.config['registration']['debug']['inputs']['fixed_labels'],str(root/'fixed_labels.nii.gz'))

if __name__=='__main__':unittest.main()
