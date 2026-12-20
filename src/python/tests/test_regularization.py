"""Small interface checks; numerical derivatives live in native CTest."""
import copy
import json
import os
import subprocess
import tempfile
import unittest

import numpy as np
import SimpleITK as sitk
import mplus


class RegularizationInterfaces(unittest.TestCase):
    def setUp(self):
        z,y,x=np.meshgrid(*[np.arange(8)]*3,indexing='ij')
        self.fixed=mplus.Image(np.exp(-((x-3.)**2+(y-3.)**2+(z-3.)**2)/5).astype('float32'),
                               (1.2,1.5,1.8), (3.,-7.,2.))
        self.moving=mplus.Image(np.exp(-((x-3.3)**2+(y-3.)**2+(z-3.)**2)/5).astype('float32'),
                                self.fixed.spacing,self.fixed.origin)
        self.weights=mplus.Image(np.ones((10,)*3,'float32'),(2.,2.,2.), (2.,-8.,1.))
        self.labels=mplus.Image(np.where(x<4,1,2).astype('int16'),self.fixed.spacing,self.fixed.origin)
        self.config={'threads':1,'stages':[{'transform':'bspline',
            'grid':{'spacing_mm':5,'border_knots':1,'geometry':'exact_spacing'},
            'levels':[{'shrink':1,'smoothing_mm':0}],
            'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},
            'optimizer':{'iterations':2,'evaluations':5},
            'regularization':{'bending':.3,'rigidity':.2,'sample_spacing_mm':2,
                              'label_weights':{'1':{'rigidity':10},'2':{'rigidity':.1}}}}]}

    def test_arrays_files_cli_parity(self):
        result=mplus.register(self.fixed,self.moving,self.config,
                              regularization_weights=self.weights,regularization_labels=self.labels)
        report=result.reports[0]
        np.testing.assert_allclose(report['knot_spacing_mm'],[5]*3)
        np.testing.assert_array_equal(np.array(report['mesh_size'])+3, report['coefficient_size'])
        self.assertGreater(report['regularization_samples'],0)
        self.assertGreater(report['regularization_value'],0)
        p=np.array([[6.,-3.,6.],[8.,-1.,8.]])
        with tempfile.TemporaryDirectory() as d:
            for name,img in [('f',self.fixed),('m',self.moving),('w',self.weights),('l',self.labels)]:
                sitk.WriteImage(img.to_sitk(),os.path.join(d,name+'.mha'))
            c=copy.deepcopy(self.config)
            c['stages'][0]['regularization'].update(weight_image=os.path.join(d,'w.mha'),label_image=os.path.join(d,'l.mha'))
            files=mplus.register(self.fixed,self.moving,c)
            np.testing.assert_allclose(result.transform.transform_points(p),files.transform.transform_points(p),atol=1e-10)
            with self.assertRaisesRegex(ValueError,'not both'):
                mplus.register(self.fixed,self.moving,c,regularization_weights=self.weights)
            cli=os.environ.get('MPLUS_CLI')
            if cli:
                config_path=os.path.join(d,'config.json')
                with open(config_path,'w') as f: json.dump(c,f)
                output=subprocess.run([cli,'register',os.path.join(d,'f.mha'),os.path.join(d,'m.mha'),
                    '-c',config_path,'-t',os.path.join(d,'out.tfm')],text=True,capture_output=True,check=True)
                self.assertIn('knot spacing',output.stdout)
                actual=mplus.read_transform(os.path.join(d,'out.tfm'))
                np.testing.assert_allclose(result.transform.transform_points(p),actual.transform_points(p),atol=1e-10)

    def test_disabled_defaults_and_errors(self):
        resolved=mplus.resolve_config({'preset':'bspline'})['stages'][0]
        self.assertEqual(resolved['grid']['geometry'],'legacy')
        self.assertEqual(resolved['regularization']['bending'],0)
        self.assertEqual(resolved['regularization']['rigidity'],0)
        with self.assertRaisesRegex(ValueError,'label image'):
            mplus.register(self.fixed,self.moving,self.config)
        bad=copy.deepcopy(self.config)
        bad['stages'][0]['regularization']['bending']=-1
        with self.assertRaises(ValueError): mplus.resolve_config(bad)
        bad=copy.deepcopy(self.config)
        bad['stages'][0]['metric']['derivative_mode']=2
        with self.assertRaisesRegex(ValueError,'derivative_mode=0'):
            mplus.register(self.fixed,self.moving,bad,regularization_labels=self.labels)
        weights=mplus.Image(-self.weights.array,self.weights.spacing,self.weights.origin)
        with self.assertRaisesRegex(ValueError,'nonnegative'):
            mplus.register(self.fixed,self.moving,self.config,regularization_weights=weights,regularization_labels=self.labels)
        tiny=mplus.Image(np.ones((2,)*3,'float32'))
        with self.assertRaisesRegex(ValueError,'cover fixed'):
            mplus.register(self.fixed,self.moving,self.config,regularization_weights=tiny,regularization_labels=self.labels)
        affine=sitk.AffineTransform(3);affine.Scale(1.1)
        with tempfile.TemporaryDirectory() as d:
            path=os.path.join(d,'a.tfm');sitk.WriteTransform(affine,path)
            with self.assertRaisesRegex(ValueError,'absorb nonrigid'):
                mplus.register(self.fixed,self.moving,self.config,initial=mplus.read_transform(path),regularization_labels=self.labels)

if __name__=='__main__': unittest.main()
