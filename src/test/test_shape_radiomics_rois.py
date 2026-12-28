"""Bounded synthetic checks; no patient intensity data or registration runs."""
import csv
import importlib.metadata
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import SimpleITK as sitk

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import cp_shape_model as shape
import run_cp_shape_model as study
import export_shape_radiomics_rois as roi


class ShapeRoiTests(unittest.TestCase):
    def test_largest_component_sign_support_and_absent_signal(self):
        effect = np.zeros((12, 12, 12)); support = np.ones(effect.shape, bool)
        effect[1:4, 1:4, 1:4] = 2.  # largest eligible same-sign region
        effect[4:6, 1:4, 1:4] = -3. # touching opposite sign must remain separate
        effect[8:10, 8:10, 8:10] = 5.
        support[8:10, 8:10, 8:10] = False
        mask, record = roi.connected_region(effect, support, percentile=0, minimum_voxels=8)
        self.assertEqual(int(mask.sum()), 27)
        self.assertEqual(record['effect_sign'], 1)
        self.assertFalse(np.any(mask & ~support))
        self.assertFalse(record['local_significance_tested'])
        with self.assertRaisesRegex(ValueError, 'No nonzero'):
            roi.connected_region(effect*0, support)
        with self.assertRaisesRegex(ValueError, 'No connected'):
            roi.connected_region(effect, support, minimum_effect_mm=100)

    def test_physical_forward_transform_bone_clipping_and_native_connectivity(self):
        data = np.zeros((24, 32, 32), np.uint8); data[7:18, 10:23, 20:29] = 2
        native = sitk.GetImageFromArray(data); native.SetSpacing((1., 1.5, 2.))
        native.SetOrigin((-16., -24., -24.))
        angle = np.deg2rad(20)
        direction = np.array([[1,0,0],[0,np.cos(angle),-np.sin(angle)],[0,np.sin(angle),np.cos(angle)]])
        native.SetDirection(direction.ravel().tolist())
        grid = sitk.Image(native.GetSize(),sitk.sitkUInt8); grid.CopyInformation(native)
        mask = np.zeros(data.shape,np.uint8); mask[10:13,14:17,23:26] = 1
        template = sitk.GetImageFromArray(mask)
        rotation = np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
        translation = np.array([3.,-5.,7.]); matrix=np.eye(4); matrix[:3,:3]=rotation; matrix[:3,3]=translation
        template.SetSpacing(native.GetSpacing()); template.SetOrigin((rotation@native.GetOrigin()+translation).tolist())
        template.SetDirection((rotation@direction).ravel().tolist())
        result, qc, _ = roi.project_to_bone(template,native,grid,matrix,2,'L')
        np.testing.assert_array_equal(sitk.GetArrayFromImage(result),mask)
        self.assertEqual(result.GetDirection(),grid.GetDirection())
        self.assertEqual(result.GetSpacing(),grid.GetSpacing())
        self.assertEqual(qc['native_volume_mm3'],81.)
        # Radiomics and annotation grids can differ while sharing physical space.
        fine=sitk.Image([v*2 for v in native.GetSize()],sitk.sitkUInt8)
        fine.SetOrigin(native.GetOrigin()); fine.SetDirection(native.GetDirection())
        fine.SetSpacing((np.array(native.GetSpacing())/2).tolist())
        result,fine_qc,_=roi.project_to_bone(template,native,fine,matrix,2,'L')
        self.assertEqual(result.GetSize(),fine.GetSize())
        self.assertEqual(result.GetSpacing(),fine.GetSpacing())
        self.assertEqual(fine_qc['native_voxels'],216)
        self.assertEqual(fine_qc['native_volume_mm3'],81.)
        narrow=sitk.Image([25,32,24],sitk.sitkUInt8)
        narrow.SetOrigin(native.GetOrigin()); narrow.SetSpacing(native.GetSpacing()); narrow.SetDirection(native.GetDirection())
        with self.assertRaisesRegex(ValueError,'field of view'):
            roi.project_to_bone(template,native,narrow,matrix,2,'L')
        # Cutting through the bone leaves two components; retain one and disclose it.
        split = data.copy(); split[11,14:17,23:26]=0
        labels=sitk.GetImageFromArray(split); labels.CopyInformation(native)
        result,qc,_=roi.project_to_bone(template,labels,grid,matrix,2,'L',minimum_retained_fraction=.3)
        self.assertEqual(qc['native_components_before_largest'],2)
        self.assertEqual(qc['native_voxels'],9)
        self.assertEqual(qc['discarded_disconnected_voxels'],9)
        self.assertFalse(np.any((sitk.GetArrayFromImage(result)>0)&(split!=2)))
        with self.assertRaisesRegex(ValueError,'QC rejected'):
            roi.project_to_bone(template,labels,grid,matrix,2,'L',minimum_retained_fraction=.5)
        with self.assertRaises(ValueError):
            roi.project_to_bone(template,native,grid,np.linalg.inv(matrix),2,'L')

    def test_frozen_preparation_worker_resume_csv_and_artifact_tampering(self):
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp); data=base/'data'; source=base/'shape'; source.mkdir()
            jobs=[]
            image_data=np.zeros((32,40,64),np.int16); image_data[8:24,12:28,42:58]=2
            grid=sitk.Image([16]*3,sitk.sitkFloat32); grid.SetOrigin((10.,-8.,-8.))
            field=np.full((16,16,16),-1.,np.float32); mask=np.ones(field.shape,bool)
            reference={'template_sdf':field,'feature_mask':mask,'region_mask':mask,
                'origin':np.array(grid.GetOrigin()),'spacing':np.array(grid.GetSpacing())}
            (source/'references').mkdir(); np.savez_compressed(source/'references/L_femur.npz',**reference)
            atlas=base/'atlas.nii.gz'; sitk.WriteImage(grid,str(atlas))
            for i,subject in enumerate(('C-1','C-2','P01-1','P02-1','P03-1','P04-1')):
                folder=data/subject/'data'; folder.mkdir(parents=True)
                image=sitk.GetImageFromArray(image_data); image.SetOrigin((-32.,-20.+i*.01,-16.))
                sitk.WriteImage(image,str(folder/'roi.nii.gz')); sitk.WriteImage(sitk.Cast(image,sitk.sitkFloat32),str(folder/'wo.nii'))
                jobs.append({'subject':subject,'person_id':subject if subject.startswith('C') else subject.split('-')[0],
                    'group':'C' if subject.startswith('C') else 'P','roi':str(folder/'roi.nii.gz'),
                    'roi_sha256':shape.sha(folder/'roi.nii.gz'),'blocked':''})
            for src,dst in [('run_cp_shape_model.py','run.py'),('cp_shape_model.py','cp_shape_model.py')]:
                (source/dst).write_bytes((ROOT/src).read_bytes())
            manifest={'jobs':jobs,'atlas':{'L':str(atlas)},'sha256':{str(atlas):shape.sha(atlas),
                str(source/'run.py'):shape.sha(source/'run.py'),str(source/'cp_shape_model.py'):shape.sha(source/'cp_shape_model.py')},
                'python':sys.executable,'environment':{'hostname':'synthetic','packages':{k:importlib.metadata.version(k) for k in
                    ('numpy','scipy','SimpleITK','matplotlib')}},'settings':{}}
            shape.save(source/'manifest.json',manifest); (source/'manifest.sha256').write_text(shape.sha(source/'manifest.json'))
            study._complete(source/'references',{str(atlas):shape.sha(atlas)})
            for i,job in enumerate(jobs):
                folder=source/'subjects'/job['subject']; folder.mkdir(parents=True)
                value=field.copy()
                if job['group']=='P': value[4:8,4:8,4:8]+=.8
                if job['subject'] in ('P03-1','P04-1'): value[10:15,10:15,10:15]+=10.
                np.savez_compressed(folder/'features.npz',L_femur=value[mask])
                matrix=np.eye(4); matrix[1,3]=-i*.01
                shape.save(folder/'qc.json',[{'model':'L_femur','state':'included','patient_to_atlas_matrix':matrix.tolist()}])
                study._complete(folder,{job['roi']:job['roi_sha256'],'references':shape.sha(source/'references/completed.json')})
            (source/'models').mkdir()
            shape.save(source/'summary.json',{'models':{'L_femur':{'state':'completed_research_analysis',
                'participants':[{k:j[k] for k in ('subject','person_id','group')} for j in jobs]}}})
            (source/'report.html').write_text('frozen synthetic source')
            study._complete(source/'models',{'references':shape.sha(source/'references/completed.json'),
                **{j['subject']:shape.sha(source/'subjects'/j['subject']/'completed.json') for j in jobs}},
                [source/'summary.json',source/'report.html'])
            out=base/'export'
            discovery=base/'discovery.csv'
            discovery.write_text('person_id\nC-1\nC-2\nP01\nP02\n')
            process=subprocess.run([sys.executable,str(ROOT/'export_shape_radiomics_rois.py'),'--study',str(source),
                '--out',str(out),'--models','L_femur','--discovery-csv',str(discovery)],text=True,capture_output=True,timeout=10)
            self.assertEqual(process.returncode,0,process.stdout+process.stderr)
            self.assertFalse((out/'subjects').exists())
            frozen=roi.load_export(out)
            self.assertEqual(frozen['models']['L_femur']['voxel_count'],64)
            self.assertEqual(len(frozen['models']['L_femur']['discovery_people']),4)
            process=subprocess.run([sys.executable,str(out/'run.py'),'--execute'],text=True,capture_output=True,timeout=25)
            self.assertEqual(process.returncode,0,process.stdout+process.stderr)
            with (out/'radiomics_input.csv').open() as stream: rows=list(csv.DictReader(stream))
            self.assertEqual(len(rows),6)
            self.assertEqual(sum(row['discovery_participant']=='False' for row in rows),2)
            for row in rows:
                exported=sitk.ReadImage(row['Mask']); original=sitk.ReadImage(row['Image'])
                self.assertEqual(exported.GetSize(),original.GetSize())
                self.assertEqual(exported.GetOrigin(),original.GetOrigin())
                self.assertEqual(set(np.unique(sitk.GetArrayFromImage(exported))),{0,1})
            self.assertEqual(roi.execute(out),0)
            (out/'radiomics_input.csv').write_text('corrupted')
            with self.assertRaisesRegex(RuntimeError,'Completed output changed'):
                roi.execute(out)
            # Frozen shared mask tampering rejects before any mapping.
            (out/'templates/L_femur_roi.nii.gz').write_bytes(b'changed')
            with self.assertRaisesRegex(RuntimeError,'Frozen ROI source'):
                roi.load_export(out)


if __name__=='__main__':
    unittest.main()
