"""Small geometry/configuration checks; never discover or register patient data."""
import importlib.util
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
import subprocess
import sys
import json

import numpy as np
import SimpleITK as sitk

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('atlas_cohort', ROOT / 'run_atlas_cohort.py')
batch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(batch)


class AtlasCohortTests(unittest.TestCase):
    def test_discovery_excludes_unrelated_folders_and_keeps_sessions(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ('C-1', 'P08-1', 'P08-2', '2024-10-16-001', 'Processed'):
                (root / name).mkdir()
            self.assertEqual([x.name for x in batch.discover(root, group='patients')], ['P08-1', 'P08-2'])
            self.assertEqual([x.name for x in batch.discover(root, group='controls')], ['C-1'])
            with self.assertRaisesRegex(ValueError, 'Unknown'):
                batch.discover(root, ['missing'])

    def test_side_crop_preserves_physical_locations_after_orientation(self):
        image = sitk.Image([8, 10, 12], sitk.sitkFloat32)
        image.SetSpacing([1, 2, 3])
        image.SetOrigin([4, 10, -8])
        image.SetDirection([-1, 0, 0, 0, -1, 0, 0, 0, 1])
        oriented = sitk.DICOMOrient(image, 'LPS')
        right = batch.crop_side(image, 'R')
        left = batch.crop_side(image, 'L')
        self.assertEqual(right.GetOrigin(), oriented.GetOrigin())
        self.assertEqual(left.GetOrigin(), oriented.TransformIndexToPhysicalPoint((4, 0, 0)))
        self.assertEqual(left.GetSize(), (4, 10, 12))
        self.assertGreater(left.GetOrigin()[0], right.GetOrigin()[0])

    def test_anisotropic_downsampling_preserves_center_and_never_upsamples(self):
        image = sitk.Image([15, 17, 19], sitk.sitkFloat32) + 1
        image.SetSpacing([3, 1, 2])
        image.SetOrigin([-10, 2, 7])
        result = batch.resample_working(image, 2)
        self.assertEqual(result.GetSpacing(), (3, 2, 2))
        def center(im):
            return im.TransformContinuousIndexToPhysicalPoint(tuple((n-1)/2 for n in im.GetSize()))
        np.testing.assert_allclose(center(result), center(image), atol=1e-12)
        self.assertTrue(np.isfinite(sitk.GetArrayFromImage(result)).all())

    def test_cartilage_is_not_misclassified_as_bone(self):
        image = sitk.GetImageFromArray(np.array([[[0, 1, 2, 3, 4]]], dtype=np.int16))
        result = sitk.GetArrayFromImage(batch.bone_guidance(image))
        np.testing.assert_array_equal(result, [[[0, 0, 2, 0, 1]]])
        with self.assertRaisesRegex(ValueError, 'Label IDs'):
            batch.inspect_labels(image, [1, 2])

    def test_imported_settings_survive_and_each_job_has_private_paths(self):
        args = SimpleNamespace(threads=4, seed=42, history=True)
        template = {'stages': [{'transform': 'rigid', 'metric': {'mse': {'weight': 1}}}],
                    'inputs': {'fixed': 'wrong_subject'}, 'registration': {'debug': {'enabled': True, 'directory': 'shared'}}}
        before = __import__('copy').deepcopy(template)
        a = batch.job_config(template, Path('/jobs/P08-1_L'), {}, args)
        b = batch.job_config(template, Path('/jobs/C-1_R'), {}, args)
        self.assertEqual(a['stages'], template['stages'])
        self.assertNotEqual(a['registration']['debug']['directory'], b['registration']['debug']['directory'])
        self.assertNotEqual(a['inputs']['fixed'], b['inputs']['fixed'])
        self.assertEqual(template, before)
        with self.assertRaisesRegex(ValueError, 'additional channels'):
            batch.job_config({'channels': [{'fixed': 'subject1'}]}, Path('/jobs/x'), {}, args)
        with self.assertRaisesRegex(ValueError, 'initial inputs'):
            batch.job_config({'inputs': {'initial_transform': 'subject1.tfm'}}, Path('/jobs/x'), {}, args)

    def test_fine_stage_keeps_metrics_regularization_and_global_safeguards(self):
        args = SimpleNamespace(sampling=.1, label_weight=.2, grid_mm=30, bending=500,
            linear_iterations=20, bspline_iterations=15, bspline_evaluations=45,
            fine_grid_mm=None, fine_iterations=20, fine_evaluations=60)
        original = batch.default_template(args)
        args.fine_grid_mm = 15
        fine = batch.default_template(args)
        self.assertEqual(fine['stages'][:-1], original['stages'])
        self.assertEqual(fine['registration'], original['registration'])
        last, coarse = fine['stages'][-1], fine['stages'][-2]
        self.assertEqual(last['grid']['spacing_mm'], 15)
        self.assertEqual(last['initializer'], 'approximate')
        self.assertEqual(last['levels'], [{'shrink': 1, 'smoothing_mm': 0}])
        self.assertEqual(last['metric'], coarse['metric'])
        self.assertEqual(last['regularization'], coarse['regularization'])
        self.assertIsNot(last['metric'], coarse['metric'])
        self.assertEqual(len({s['name'] for s in fine['stages']}), 4)

    @unittest.skipUnless(batch.DEFAULT_BINARY.is_file(), 'Needs the existing verified native CPU CLI')
    def test_tiny_native_identity_workflow_exports_four_labels_and_resumes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = root / 'data/C-1/data'
            data.mkdir(parents=True)
            z, y, x = np.indices((16, 16, 24))
            labels = np.zeros(x.shape, np.int16)
            for center in (5, 18):
                pelvis = (x-center)**2 + (y-8)**2 + (z-11)**2 < 10
                femur = (x-center)**2 + (y-8)**2 + (z-4)**2 < 10
                labels[pelvis] = 4
                labels[femur] = 2
                labels[11, 8, center+3] = 1
                labels[4, 8, center+3] = 3
            atlas = sitk.GetImageFromArray(labels)
            image = sitk.GetImageFromArray((10 + np.exp(-((x-12)**2+(y-8)**2+(z-8)**2)/30)*100).astype(np.float32))
            for obj in (atlas, image): obj.SetOrigin([-12, -8, -8])
            sitk.WriteImage(image, str(data / 'wo.nii'))
            sitk.WriteImage(batch.bone_guidance(atlas), str(data / 'roi.nii.gz'))
            sitk.WriteImage(image, str(root / 'atlas.nii'))
            sitk.WriteImage(atlas, str(root / 'combinedL.nii.gz'))
            template = {'stages': [{'name': 'identity', 'transform': 'rigid', 'initializer': 'identity',
                'linear_handoff': 'compose', 'levels': [{'shrink': 1, 'smoothing_mm': 0}],
                'metric': {'mi': {'weight': 0}, 'mse': {'weight': 1, 'sampling': 1}},
                'optimizer': {'iterations': 0, 'scales': 'physical_shift'}}],
                'registration': {'initialization': {'strategy': 'image', 'iterations': 0}}}
            (root / 'config.json').write_text(json.dumps(template))
            out = root / 'batch'
            cmd = [sys.executable, str(ROOT / 'run_atlas_cohort.py'), '--out', str(out),
                   '--data-root', str(root / 'data'), '--template-image', str(root / 'atlas.nii'),
                   '--template-label-pattern', str(root / 'combined{side}.nii.gz'), '--sides', 'L',
                   '--spacing-mm', '1', '--config', str(root / 'config.json')]
            subprocess.run(cmd, check=True, capture_output=True, timeout=10)
            run = [sys.executable, str(out / 'run.py'), '--execute']
            subprocess.run(run, check=True, capture_output=True, timeout=15)
            expected = sitk.GetArrayFromImage(batch.crop_side(atlas, 'L'))
            actual = sitk.GetArrayFromImage(sitk.ReadImage(str(out / 'C-1_L/atlas_labels_native.nii.gz')))
            np.testing.assert_array_equal(actual, expected)
            finished = (out / 'C-1_L/completed.json').read_bytes()
            resumed = subprocess.run(run, check=True, capture_output=True, timeout=10)
            self.assertIn('Reusing C-1_L', resumed.stdout.decode())
            self.assertEqual((out / 'C-1_L/completed.json').read_bytes(), finished)
            # Mutating an accepted artifact must reject resume, not rerun registration.
            with (out / 'C-1_L/transform.h5').open('ab') as stream: stream.write(b'changed')
            rejected = subprocess.run(run, capture_output=True, timeout=10)
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn('Completed provenance changed', rejected.stderr.decode())


if __name__ == '__main__':
    unittest.main()
