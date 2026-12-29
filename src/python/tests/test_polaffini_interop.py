"""Tiny optional external interoperability; no patient data or dependency requirement."""
import importlib.util
import tempfile
from pathlib import Path
import unittest
import numpy as np
import SimpleITK as sitk
import mplus
from mplus.external import load_polaffini_displacement

DECLARATIONS=dict(representation='full_displacement',point_direction='fixed_to_moving',coordinates='LPS',units='mm')


def geometry():
    ref=sitk.Image([16]*3,sitk.sitkFloat32)
    a=.35;ref.SetDirection((np.cos(a),-np.sin(a),0,np.sin(a),np.cos(a),0,0,0,1))
    ref.SetOrigin((-10.,7.,19.));ref.SetSpacing((1.3,.9,1.7))
    return ref


def full_field(transform,reference):
    return sitk.TransformToDisplacementField(transform,sitk.sitkVectorFloat64,reference.GetSize(),reference.GetOrigin(),reference.GetSpacing(),reference.GetDirection())


class ExternalImport(unittest.TestCase):
    def test_optional_full_export_and_rejections(self):
        ref=geometry();aff=sitk.AffineTransform(3);aff.SetTranslation((.7,-.4,.2))
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'complete.mha';sitk.WriteImage(full_field(aff,ref),str(path))
            native,report=load_polaffini_displacement(path,ref,**DECLARATIONS)
            points=np.array([ref.TransformContinuousIndexToPhysicalPoint((4.2,6.3,7.1))])
            np.testing.assert_allclose(native.transform_points(points),points+[.7,-.4,.2],atol=1e-12)
            self.assertFalse(report['approximation']);self.assertGreater(report['minimum_sampled_jacobian'],.999)
            # Zero-step native dispatch verifies complete-map handoff exactly once;
            # this is composition evidence, not optimization/recovery acceptance.
            config={'threads':1,'stages':[{'transform':'bspline','initializer':'residual',
                'levels':[{'shrink':1,'smoothing_mm':0}],
                'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},
                'optimizer':{'iterations':0,'evaluations':1}}]}
            result=mplus.register(ref,ref,config,initial=native)
            np.testing.assert_allclose(result.transform.transform_points(points),points+[.7,-.4,.2],atol=1e-12)
            for option,value in [('representation','svf'),('representation','affine'),('point_direction','moving_to_fixed'),('coordinates','RAS'),('units','voxel')]:
                with self.assertRaises(ValueError):load_polaffini_displacement(path,ref,**dict(DECLARATIONS,**{option:value}))
            big=sitk.Image(ref);big.SetOrigin(tuple(np.array(ref.GetOrigin())+20))
            with self.assertRaisesRegex(ValueError,'cover'):load_polaffini_displacement(path,big,**DECLARATIONS)
            bad=full_field(aff,ref);bad[3,3,3]=(float('nan'),0,0);sitk.WriteImage(bad,str(path))
            with self.assertRaisesRegex(ValueError,'nonfinite'):load_polaffini_displacement(path,ref,**DECLARATIONS)
            fold=sitk.AffineTransform(3);fold.SetMatrix((-1,0,0,0,1,0,0,0,1));sitk.WriteImage(full_field(fold,ref),str(path))
            with self.assertRaisesRegex(ValueError,'Jacobian'):load_polaffini_displacement(path,ref,**DECLARATIONS)

    @unittest.skipUnless(importlib.util.find_spec('polaffini'),'Optional upstream Polaffini unavailable')
    def test_upstream_physical_translation_composition_and_two_labels(self):
        from polaffini import polaffini as external
        from scipy.spatial import QhullError
        sitk.ProcessObject.SetGlobalDefaultNumberOfThreads(1)
        ref=geometry();z,y,x=np.mgrid[:16,:16,:16];labels=np.zeros((16,)*3,np.int16)
        for label,c in enumerate(((3,3,3),(12,3,3),(3,12,3),(3,3,12),(11,11,11)),1):
            labels[(x-c[0])**2+(y-c[1])**2+(z-c[2])**2<=2]=label
        fixed=sitk.GetImageFromArray(labels);fixed.CopyInformation(ref)
        moving=sitk.Image(fixed);delta=np.array([1.1,-.7,.5]);moving.SetOrigin(tuple(np.array(ref.GetOrigin())+delta))
        aff,velocity=external.estimateTransfo(moving,fixed,transfos_type='rigid',bg_transfo_type='rigid',sigma=5,down_factor=1)
        full=external.get_full_transfo(aff,velocity)
        points=np.array([ref.TransformContinuousIndexToPhysicalPoint(p) for p in ((4.2,5.3,6.1),(7.1,8.2,9.3),(11.2,4.1,5.8))])
        np.testing.assert_allclose(np.array([full.TransformPoint(p) for p in points]),points+delta,atol=1e-10)
        np.testing.assert_array_equal(sitk.GetArrayFromImage(sitk.Resample(moving,ref,full,sitk.sitkNearestNeighbor)),labels)
        two=sitk.GetImageFromArray(np.where(labels<=2,labels,0));two.CopyInformation(ref)
        two_m=sitk.Image(two);two_m.SetOrigin(moving.GetOrigin())
        with self.assertRaises(QhullError):external.estimateTransfo(two_m,two,transfos_type='rigid',bg_transfo_type='rigid',sigma=5,down_factor=1)
        # Noncommuting components exercise full order, not just affine translation.
        aff=sitk.AffineTransform(3);aff.SetCenter(ref.TransformContinuousIndexToPhysicalPoint((7.5,7.5,7.5)));aff.Rotate(0,1,.12);aff.SetTranslation((.3,-.4,.2))
        v=np.array([.25,.15,-.1]);velocity=sitk.GetImageFromArray(np.broadcast_to(v,(16,16,16,3)).copy(),isVector=True);velocity.CopyInformation(ref)
        full=external.get_full_transfo(aff,velocity);expected=np.array([aff.TransformPoint(p+v) for p in points])
        inverse=external.get_full_transfo(aff,velocity,invert=True)
        np.testing.assert_allclose(np.array([inverse.TransformPoint(p) for p in expected]),points,atol=1e-10)
        intensity=sitk.GetImageFromArray((x+2*y+3*z).astype('float32'));intensity.CopyInformation(ref)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'complete.mha';sitk.WriteImage(full_field(full,ref),str(path))
            native,report=load_polaffini_displacement(path,ref,**DECLARATIONS)
            np.testing.assert_allclose(native.transform_points(points),expected,atol=1e-10)
            for interpolation in ('linear','nearest'):
                source=intensity if interpolation=='linear' else fixed
                a=mplus.warp(source,native,ref,interpolation=interpolation).array
                b=sitk.GetArrayFromImage(sitk.Resample(source,ref,full,sitk.sitkLinear if interpolation=='linear' else sitk.sitkNearestNeighbor,0,sitk.sitkFloat32))
                np.testing.assert_allclose(a,b,atol=3e-5)
            h5=Path(tmp)/'complete.h5';native.write(str(h5));np.testing.assert_allclose(mplus.read_transform(h5).transform_points(points),expected,atol=1e-10)
            # NIfTI stores a rounded header: use that actual exported domain and
            # compare to the analytic physical map, never reinterpret vectors as RAS.
            nii=Path(tmp)/'complete.nii.gz';sitk.WriteImage(full_field(full,ref),str(nii));actual=sitk.ReadImage(str(nii))
            nii_native,_=load_polaffini_displacement(nii,sitk.VectorIndexSelectionCast(actual,0),**DECLARATIONS)
            np.testing.assert_allclose(nii_native.transform_points(points),expected,atol=1e-6)


if __name__=='__main__':unittest.main()
