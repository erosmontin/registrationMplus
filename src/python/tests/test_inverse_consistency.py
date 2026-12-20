import copy
import json
import os
import subprocess
import tempfile
import unittest
import numpy as np
import SimpleITK as sitk
import mplus

class SymmetricInterfaces(unittest.TestCase):
    def test_defaults_and_weight_validation(self):
        c=mplus.resolve_config({'preset':'bspline'})
        self.assertFalse(c['registration']['symmetric'])
        self.assertEqual(c['registration']['inverse_consistency_weight'],0)
        with self.assertRaises(ValueError):
            mplus.resolve_config({'registration':{'inverse_consistency_weight':1}})

    def test_symmetric_priors_and_cli(self):
        z,y,x=np.meshgrid(*[np.arange(6)]*3,indexing='ij')
        f=mplus.Image(np.exp(-((x-2.5)**2+(y-2.5)**2+(z-2.5)**2)/3).astype('float32'),(2,)*3,(-5,)*3)
        weights=mplus.Image(np.ones((6,)*3,'float32'),f.spacing,f.origin)
        labels=mplus.Image(np.ones((6,)*3,'int16'),f.spacing,f.origin)
        c={'threads':1,'registration':{'symmetric':True,'inverse_consistency_weight':.1},'stages':[{
           'transform':'bspline','levels':[{'shrink':1,'smoothing_mm':0}],
           'grid':{'spacing_mm':6,'border_knots':1,'geometry':'exact_spacing'},
           'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},'optimizer':{'iterations':1,'evaluations':3},
           'regularization':{'bending':.01,'rigidity':.02,'label_weights':{'1':{'bending':2,'rigidity':3}}}}]}
        with self.assertRaisesRegex(ValueError,'backward-space'):
            mplus.register(f,f,c,regularization_weights=weights,regularization_labels=labels)
        r=mplus.register(f,f,c,regularization_weights=weights,regularization_labels=labels,
                         backward_regularization_weights=weights,backward_regularization_labels=labels)
        self.assertEqual(r.pair_report['backward_kind'],'symmetric_jointly_optimized')
        self.assertLess(r.pair_report['consistency'][0]['fixed_rms_mm'],1e-10)
        self.assertLess(r.pair_report['consistency'][0]['moving_rms_mm'],1e-10)
        self.assertIsNotNone(r.backward_transform)
        cli=os.environ.get('MPLUS_CLI')
        if cli:
            with tempfile.TemporaryDirectory() as d:
                for name,img in [('f',f),('w',weights),('l',labels)]:sitk.WriteImage(img.to_sitk(),os.path.join(d,name+'.mha'))
                cfg=copy.deepcopy(c);cfg['stages'][0]['regularization'].update(weight_image=os.path.join(d,'w.mha'),label_image=os.path.join(d,'l.mha'))
                cfg['backward_stages']=copy.deepcopy(cfg['stages'])
                config=os.path.join(d,'config.json');open(config,'w').write(json.dumps(cfg))
                out=subprocess.run([cli,'register',os.path.join(d,'f.mha'),os.path.join(d,'f.mha'),'-c',config,'-t',os.path.join(d,'f.h5')],check=True,capture_output=True,text=True)
                self.assertIn('inverse consistency fixed/moving RMS',out.stdout)
                np.testing.assert_allclose(mplus.read_transform(os.path.join(d,'f.h5')).transform_points(np.array([[1.,1.,1.]])),[[1,1,1]],atol=1e-10)

if __name__=='__main__':unittest.main()
