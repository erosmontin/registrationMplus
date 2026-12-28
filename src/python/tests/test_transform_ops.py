import unittest
import os
import tempfile
import subprocess
import SimpleITK as sitk
import numpy as np
import mplus


class TransformOperations(unittest.TestCase):
    def test_inverse_fields_and_composition(self):
        z,y,x=np.meshgrid(*[np.linspace(-15,15,16)]*3,indexing='ij')
        p=np.stack([x,y,z],-1)
        k=np.pi/15
        q=2/k*np.arctan(np.exp(np.array([.8,-.5,.35])*k)*np.tan(k*p/2))
        ref=mplus.Image(np.zeros((16,)*3,'float32'),(2,)*3,(-15,)*3)
        transform=mplus.displacement_transform(q-p,ref)
        inverse,report=mplus.invert_transform(transform,ref,ref)
        self.assertIsNotNone(inverse,report)
        self.assertEqual(report['method'],'numerical_newton')
        self.assertLess(report['max_residual_mm'],1e-5)
        errors=mplus.round_trip_errors(transform,inverse,ref).array
        self.assertTrue(np.isfinite(errors).all())
        self.assertLess(errors.max(),.03)
        jac=mplus.jacobian_determinants(transform,ref).array
        self.assertGreater(jac.min(),.6)
        pts=np.array([[1.,2.,3.],[-3.,-5.,7.]])
        np.testing.assert_allclose(inverse.compose(transform).transform_points(pts),
                                   inverse.transform_points(transform.transform_points(pts)),atol=1e-12)
        sitk_inverse=mplus.to_sitk_transform(inverse)
        np.testing.assert_allclose(inverse.transform_points(pts),[sitk_inverse.TransformPoint(p.tolist()) for p in pts])
        cli=os.environ.get('MPLUS_CLI')
        if cli:
            with tempfile.TemporaryDirectory() as directory:
                fpath=os.path.join(directory,'field.h5');ipath=os.path.join(directory,'inverse.h5')
                refpath=os.path.join(directory,'reference.mha');cpath=os.path.join(directory,'composed.h5')
                transform.write(fpath);sitk.WriteImage(ref.to_sitk(),refpath)
                subprocess.run([cli,'transform','invert',fpath,'--source',refpath,'-r',refpath,'-t',ipath],check=True,capture_output=True)
                subprocess.run([cli,'transform','compose',ipath,fpath,'-t',cpath],check=True,capture_output=True)
                np.testing.assert_allclose(mplus.read_transform(cpath).transform_points(pts),inverse.compose(transform).transform_points(pts),atol=1e-10)
        bad=q-p;bad[...,0]=p[...,0]**2/15-p[...,0]
        inverse,report=mplus.invert_transform(mplus.displacement_transform(bad,ref),ref,ref)
        self.assertIsNone(inverse)
        self.assertIn('nonpositive',report['status'])

    def test_pair_returns_separate_directions(self):
        x=np.zeros((6,)*3,'float32');x[2:4,2:4,2:4]=1
        ref=mplus.Image(x,(2,)*3,(-5,)*3)
        c={'threads':1,'registration':{'bidirectional':True,'compute_inverse':True},'stages':[{
            'transform':'rigid','initializer':'geometry','levels':[{'shrink':1,'smoothing_mm':0}],
            'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},'optimizer':{'iterations':1}}]}
        result=mplus.register(ref,ref,c)
        self.assertIsNotNone(result.backward_transform)
        self.assertIsNotNone(result.inverse_transform)
        self.assertEqual(result.pair_report['backward_kind'],'independently_optimized')
        self.assertEqual(result.pair_report['inverse_method'],'analytic')
        self.assertEqual(len(result.pair_report['backward_reports']),1)

if __name__=='__main__':unittest.main()
