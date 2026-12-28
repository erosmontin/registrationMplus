"""One capped Pyable call exercises mixed CPU metric / CUDA spatial priors."""
import sys
import unittest
from pathlib import Path
import numpy as np
import mplus
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'examples/validation'))
from flow_phantom import fixture
from cuda_spatial_benchmark import config


class SpatialInterface(unittest.TestCase):
    def test_explicit_placement_matches_build(self):
        c=config('hybrid')
        if mplus.capabilities()['cuda_built']:
            self.assertEqual(mplus.resolve_config(c)['stages'][0]['metric']['backends']['regularization'],'cuda')
        else:
            with self.assertRaisesRegex(mplus.ConfigError,'CPU-only'):
                mplus.resolve_config(c)

    @unittest.skipUnless(mplus.capabilities()['cuda_built'], 'CUDA spatial execution requires a CUDA build; CPU rejection checked separately')
    def test_config_and_pyable(self):
        from pyable import Imaginable
        f,m=fixture();c=config('hybrid')
        c['stages'][0]['optimizer']={'iterations':1,'evaluations':3}
        labels=np.ones(f.array.shape,dtype=np.int16);labels[:,:,8:]=2
        labels=mplus.Image(labels,f.spacing,f.origin,f.direction)
        _,_,r=Imaginable(image=m.to_sitk()).registerTo(
            Imaginable(image=f.to_sitk()),backend='mplus',config=c,
            regularization_labels=labels.to_sitk(),return_result=True)
        report=r.reports[0]
        self.assertIn('CPU MSE',report['execution'])
        self.assertIn('CUDA spatial',report['execution'])
        self.assertEqual(report['cuda']['evaluations'],0)
        self.assertGreater(report['regularization_cuda']['evaluations'],0)
        self.assertEqual(report['regularizer_cached_bytes'],0)
        self.assertIn('regularization',report['metric_diagnostics']['terms'])
        self.assertEqual(r.config['backend'],'hybrid')

    def test_quality_missing_bone_labels(self):
        f,m=fixture();c=config('cpu')
        c['stages'][0]['regularization']['label_weights']={}
        c['registration']={'deformation_quality':{'enabled':True,'maximum_bone_mean_strain':.1}}
        with self.assertRaisesRegex(Exception,'requires fixed-space bone labels'):
            mplus.register(f,m,c)


if __name__=='__main__':unittest.main()
