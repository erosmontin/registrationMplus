import copy
import json
import os
import subprocess
import tempfile
import unittest
import numpy as np
import SimpleITK as sitk
import mplus


def fixture():
    z,y,x=np.meshgrid(*[np.arange(6)]*3,indexing='ij')
    return mplus.Image(np.exp(-((x-2.5)**2+(y-2.5)**2+(z-2.5)**2)/3).astype('float32'),(2,)*3,(-5,)*3)


def config():
    return {'threads':1,'registration':{'symmetric':True,'inverse_consistency_weight':.1},'stages':[{
        'transform':'svf','levels':[{'shrink':1,'smoothing_mm':0}],
        'grid':{'spacing_mm':6,'border_knots':1,'geometry':'exact_spacing'},
        'svf':{'squaring_steps':3,'padding_mm':4},
        'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},
        'regularization':{'bending':.01,'rigidity':.02},
        'optimizer':{'iterations':1,'evaluations':3}}]}


class SVFInterfaces(unittest.TestCase):
    def test_config_and_rejections(self):
        self.assertIn('svf',mplus.preset_names())
        self.assertEqual(mplus.resolve_config({'preset':'affine+svf'})['stages'][-1]['transform'],'svf')
        c=config();c['stages'][0]['svf']['squaring_steps']=13
        with self.assertRaises((ValueError,RuntimeError)):mplus.resolve_config(c)
        c=config();c['stages'][0]['initializer']='approximate'
        with self.assertRaises((ValueError,RuntimeError)):mplus.resolve_config(c)
        c=config();c['stages']+=copy.deepcopy(c['stages'])
        with self.assertRaises((ValueError,RuntimeError)):mplus.resolve_config(c)
        v=np.zeros((6,6,6,3));v[...,0]=-2*np.arange(6)[None,None,:]
        with self.assertRaisesRegex(RuntimeError,'Jacobian'):
            mplus.integrate_velocity(mplus.VectorField(v),squaring_steps=0)
        with self.assertRaises((ValueError,RuntimeError)):
            mplus.integrate_velocity(mplus.VectorField(np.full((3,3,3,3),np.nan)))

    def test_result_fields_and_cli(self):
        f=fixture();r=mplus.register(f,f,config())
        self.assertEqual(r.pair_report['inverse_method'],'integrated_negative_velocity')
        self.assertEqual(r.pair_report['backward_kind'],'symmetric_jointly_optimized')
        self.assertIsNotNone(r.velocity_field);self.assertIsNotNone(r.backward_velocity_field)
        self.assertEqual(r.velocity_field.array.shape,(10,10,10,3))
        self.assertEqual(r.velocity_field.origin,(-9.,)*3)
        self.assertEqual(r.velocity_field.to_sitk().GetNumberOfComponentsPerPixel(),3)
        np.testing.assert_allclose(r.velocity_field.array,0,atol=1e-12)
        np.testing.assert_allclose(mplus.jacobian_determinants(r.transform,f).array,1,atol=1e-10)
        np.testing.assert_allclose(mplus.round_trip_errors(r.transform,r.inverse_transform,f).array,0,atol=1e-10)
        sitk_transform=mplus.to_sitk_transform(r.transform)
        np.testing.assert_allclose(sitk_transform.TransformPoint((1,2,3)),(1,2,3),atol=1e-10)
        cli=os.environ.get('MPLUS_CLI')
        if cli:
            with tempfile.TemporaryDirectory() as d:
                image=os.path.join(d,'f.mha');sitk.WriteImage(f.to_sitk(),image)
                outputs={name:os.path.join(d,name+ext) for name,ext in [('transform','.h5'),('inverse_transform','.h5'),('backward_transform','.h5'),('velocity','.mha'),('backward_velocity','.mha'),('displacement','.mha'),('inverse_displacement','.mha'),('backward_displacement','.mha'),('jacobian','.mha'),('inverse_jacobian','.mha'),('backward_jacobian','.mha')]}
                cfg=config();cfg['outputs']=outputs;path=os.path.join(d,'config.json');open(path,'w').write(json.dumps(cfg))
                done=subprocess.run([cli,'register',image,image,'-c',path],capture_output=True,text=True,check=True)
                self.assertIn('SVF sampled Jacobian',done.stdout)
                for p in outputs.values():self.assertTrue(os.path.isfile(p),p)
                np.testing.assert_allclose(sitk.GetArrayFromImage(sitk.ReadImage(outputs['inverse_jacobian'])),1,atol=1e-10)
                np.testing.assert_allclose(mplus.read_transform(outputs['transform']).transform_points(np.array([[1.,2.,3.]])),[[1,2,3]],atol=1e-10)

    def test_integrate_translation_and_composition(self):
        v=mplus.VectorField(np.ones((6,6,6,3))*.1,origin=(-2.,)*3)
        f,b,report=mplus.integrate_velocity(v)
        p=np.array([[0.,.2,.7]])
        np.testing.assert_allclose(f.transform_points(p),p+.1,atol=1e-12)
        np.testing.assert_allclose(b.transform_points(p),p-.1,atol=1e-12)
        np.testing.assert_allclose(f.compose(b).transform_points(p),p,atol=1e-12)
        self.assertAlmostEqual(report['forward_min_jacobian'],1)
        nested=f.compose(f.compose(b))
        np.testing.assert_allclose(nested.transform_points(p),p+.1,atol=1e-12)
        np.testing.assert_allclose(mplus.to_sitk_transform(nested).TransformPoint(tuple(p[0])),p[0]+.1,atol=1e-12)

    def test_initial_residual_and_independent_default(self):
        f=fixture();c=config();c['registration']={'bidirectional':True}
        # Finite field initial transform, with independently supplied padded support.
        ref=mplus.Image(np.zeros((10,)*3),(2,)*3,(-9,)*3)
        u=np.zeros((10,10,10,3))
        initial=mplus.displacement_transform(u,ref)
        r=mplus.register(f,f,c,initial=initial)
        self.assertEqual(r.pair_report['backward_kind'],'independently_optimized')
        self.assertEqual(r.pair_report['inverse_method'],'integrated_negative_velocity')
        c['registration']={};r=mplus.register(f,f,c)
        self.assertIsNone(r.backward_transform)
        self.assertIsNotNone(r.inverse_transform)
        c['stages'].insert(0,{'transform':'rigid','initializer':'geometry','levels':[{'shrink':1,'smoothing_mm':0}],
                             'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},'optimizer':{'iterations':1}})
        chained=mplus.register(f,f,c)
        with tempfile.TemporaryDirectory() as d:
            path=os.path.join(d,'chained.h5');chained.transform.write(path)
            np.testing.assert_allclose(mplus.read_transform(path).transform_points(np.array([[0.,0.,0.]])),[[0,0,0]],atol=1e-10)
        np.testing.assert_allclose(mplus.to_sitk_transform(chained.transform).TransformPoint((0.,0.,0.)),(0,0,0),atol=1e-10)

if __name__=='__main__':unittest.main()
