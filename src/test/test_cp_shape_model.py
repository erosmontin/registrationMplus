"""Small synthetic checks only; never read or fit the C/P cohort."""
from pathlib import Path
import csv
import importlib.util
import json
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


def toy(atlas=False):
    z, y, x = np.mgrid[:44, :44, :44]
    data = np.zeros(x.shape, dtype=np.int16)
    data[((x-16)/4)**2+((y-22)/6)**2+((z-22)/5)**2 < 1] = 4 if atlas else 1
    data[((x-27)/4)**2+((y-22)/5)**2+((z-22)/5)**2 < 1] = 2
    image = sitk.GetImageFromArray(data)
    image.SetSpacing((1., 1.1, 1.2)); image.SetOrigin((-22., -24.2, -26.4))
    image.SetDirection((0., -1., 0., 1., 0., 0., 0., 0., 1.))
    return image


SETTINGS = {'bones': ['femur', 'acetabulum'], 'spacing_mm': 1.5, 'radius_mm': 8.,
            'band_mm': 2., 'points': 128, 'icp_iterations': 20,
            'maximum_rms_mm': 1., 'maximum_hd95_mm': 2., 'maximum_rotation_degrees': 45.}


class CPShapeTests(unittest.TestCase):
    def test_physical_geometry_rigid_invariance_and_original_shape_preservation(self):
        atlas, native = toy(True), toy()
        points = np.array([[2.5, 3.1, 4.2], [30., 20., 10.]])
        np.testing.assert_allclose(shape.continuous_indices(native, shape.physical_points(native, points)), points, atol=1e-10)
        reference = shape.make_references(atlas, SETTINGS)['femur']
        baseline, volume, qc = shape.extract_shape(native, 'femur', reference, SETTINGS)
        translated = sitk.Image(native); translated.SetOrigin((np.array(native.GetOrigin())+[3., -2., 1.]).tolist())
        vector, moved_volume, moved_qc = shape.extract_shape(translated, 'femur', reference, SETTINGS)
        np.testing.assert_allclose(vector, baseline, atol=2e-4)
        self.assertAlmostEqual(volume, moved_volume, places=3)
        self.assertLess(moved_qc['symmetric_surface_rms_mm'], 1e-5)
        self.assertTrue(qc['analysis_region_coverage'] == 1)
        outside = shape.grid_points(shape.reference_grid(reference)) + 1000
        self.assertFalse(shape.inside_with_margin(native, outside, 2).any())
        # A thicker bone remains different after rigid pose removal.
        larger = sitk.GetArrayFromImage(native)
        z, y, x = np.mgrid[:44, :44, :44]
        larger[((x-27)/4.7)**2+((y-22)/5.7)**2+((z-22)/5.7)**2 < 1] = 2
        changed = sitk.GetImageFromArray(larger); changed.CopyInformation(native)
        changed_vector, _, _ = shape.extract_shape(changed, 'femur', reference,
                                                   {**SETTINGS, 'maximum_rms_mm': 2., 'maximum_hd95_mm': 3.})
        self.assertGreater(np.mean(np.abs(changed_vector-baseline)), .05)
        # Exercise saved statistical/mesh artifacts on synthetic fields only.
        labels = np.repeat([0, 1], 4)
        x = np.array([baseline+(changed_vector-baseline)*value for value in np.linspace(0, 1, 8)])
        x += np.random.default_rng(2).normal(0, .005, x.shape)
        people = [f'toy_{i}' for i in range(8)]
        analysis, estimator = shape.evaluate_cp(x, labels, people, np.linspace(100, 200, 8),
            components=2, folds=2, permutations=0, bootstraps=0)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            shape.export_model(out, x, labels, people, reference, analysis, estimator)
            self.assertTrue((out/'mean_control.ply').is_file())
            self.assertTrue((out/'comparison.png').is_file())
            field = sitk.ReadImage(str(out/'mean_patient.nii.gz'))
            np.testing.assert_allclose(field.GetOrigin(), reference['origin'])
            with np.load(out/'model.npz', allow_pickle=False) as saved:
                scores = (x-saved['mean']) @ saved['components'].T
                score = ((scores-saved['pc_scaler_mean'])/saved['pc_scaler_scale']) @ saved['classifier_coef'].T+saved['classifier_intercept']
                np.testing.assert_allclose(1/(1+np.exp(-score[:, 0])), estimator.predict_proba(x)[:, 1], atol=1e-10)
            np.testing.assert_allclose(shape.predict_cp(out/'model.npz', x), estimator.predict_proba(x)[:, 1], atol=1e-10)
            self.assertTrue((out/'shape_surfaces.png').is_file())

    def test_held_out_training_isolation_permutations_and_identity_guard(self):
        rng = np.random.default_rng(4)
        labels = np.repeat([0, 1], 12)
        x = rng.normal(0, .3, (24, 12))
        x[:, :3] += labels[:, None]*1.4
        people = [f'id_{i}' for i in range(24)]
        volumes = rng.uniform(1000, 2000, 24)
        report, estimator = shape.evaluate_cp(x, labels, people, volumes, components=2,
            folds=3, permutations=3, bootstraps=10, seed=42)
        self.assertGreater(report['held_out']['auc'], .9)
        self.assertEqual(len(report['folds']), 3)
        self.assertEqual(len(report['held_out_probabilities']), 24)
        for fold in report['folds']:
            self.assertFalse(set(fold['train_people']) & set(fold['test_people']))
        self.assertTrue(0 < report['auc_permutation_p'] <= 1)
        self.assertEqual(estimator['pca'].n_components_, 2)
        with self.assertRaisesRegex(ValueError, 'repeated people'):
            shape.cross_validated_predictions(x, labels, ['same']*24)
        np.testing.assert_allclose(shape.holm_adjust([.01, .04, .03]), [.03, .06, .06])

    def test_one_session_selection_and_frozen_prepare_without_fitting(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); data = root/'data'; data.mkdir()
            for subject in ('C-1', 'C-2', 'P08-2', 'P08-1', 'P09-1', 'P10-2'):
                (data/subject/'data').mkdir(parents=True)
                # Preparation records metadata only; this is deliberately not an image.
                (data/subject/'data/roi.nii.gz').write_bytes(b'not read during preparation')
            rows = study.inventory(data)
            self.assertEqual({r['subject'] for r in rows if r['selected']}, {'C-1', 'C-2', 'P08-1', 'P09-1'})
            self.assertFalse(next(r for r in rows if r['subject'] == 'P10-2')['selected'])
            metadata = root/'reviewed.csv'
            reviewed = [dict(r) for r in rows]
            next(r for r in reviewed if r['subject'] == 'P10-2')['selected'] = True
            study._write_csv(metadata, reviewed)
            with self.assertRaisesRegex(ValueError, 'Only -1 pretreatment'):
                study.inventory(data, metadata)
            atlas = root/'atlas.nii.gz'; sitk.WriteImage(toy(True), str(atlas))
            out = root/'study'
            process = subprocess.run([sys.executable, ROOT/'run_cp_shape_model.py', '--data-root', data,
                '--atlas-l', atlas, '--bones', 'femur', '--sides', 'L', '--out', out],
                text=True, capture_output=True, timeout=10)
            self.assertEqual(process.returncode, 0, process.stderr)
            manifest = study.load_manifest(out)
            self.assertEqual(len(manifest['jobs']), 4)
            self.assertTrue(all(j['group']=='C' or j['subject'].endswith('-1') for j in manifest['jobs']))
            self.assertIn('pretreatment', manifest['session_selection'])
            self.assertIn('pretreatment', (out/'report.html').read_text())
            self.assertFalse((out/'subjects').exists())
            self.assertFalse((out/'models').exists())
            self.assertEqual(json.loads((out/'status.json').read_text())['state'], 'prepared')
            self.assertEqual(shape.sha(out/'run.py'), shape.sha(ROOT/'run_cp_shape_model.py'))
            job = manifest['jobs'][0]
            self.assertEqual(job['roi_sha256'], shape.sha(job['roi']))
            Path(job['roi']).write_bytes(b'changed original ROI bytes')
            with self.assertRaisesRegex(RuntimeError, 'Original ROI bytes changed'):
                study.worker(out, job['subject'])
            with (out/'participants.csv').open('a') as stream:
                stream.write('\nchanged')
            with self.assertRaisesRegex(RuntimeError, 'Frozen source'):
                study.load_manifest(out)

    def test_synthetic_worker_artifacts_and_insufficient_sample_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); data = root/'data'
            z, y, x = np.mgrid[:64, :64, :128]
            labels = np.zeros(x.shape, dtype=np.int16)
            for sign in (-1, 1):
                labels[((x-(64+sign*25))/4)**2+((y-32)/6)**2+((z-32)/5)**2 < 1] = 1
                labels[((x-(64+sign*36))/4)**2+((y-32)/5)**2+((z-32)/5)**2 < 1] = 2
            image = sitk.GetImageFromArray(labels); image.SetOrigin((-64., -32., -32.))
            atlas = shape.side_image(image, 'L')
            atlas_values = sitk.GetArrayFromImage(atlas); atlas_values[atlas_values == 1] = 4
            reference = sitk.GetImageFromArray(atlas_values); reference.CopyInformation(atlas)
            atlas_path = root/'atlas.nii.gz'; sitk.WriteImage(reference, str(atlas_path))
            for index, subject in enumerate(('C-1', 'P01-1')):
                path = data/subject/'data'; path.mkdir(parents=True)
                original = sitk.Image(image); original.SetOrigin((-64., -32.+index, -32.))
                sitk.WriteImage(original, str(path/'roi.nii.gz'))
            out = root/'study'
            process = subprocess.run([sys.executable, ROOT/'run_cp_shape_model.py', '--data-root', data,
                '--atlas-l', atlas_path, '--bones', 'femur', '--sides', 'L', '--out', out,
                '--identity-confirmed', '--joint-radius-mm', '8', '--distance-band-mm', '2',
                '--spacing-mm', '1.5', '--points', '128', '--permutations', '0', '--bootstraps', '0'],
                text=True, capture_output=True, timeout=10)
            self.assertEqual(process.returncode, 0, process.stderr)
            manifest = study.load_manifest(out)
            self.assertTrue(manifest['identity_mapping_confirmed'])
            process = subprocess.run([sys.executable, out/'run.py', '--execute'],
                text=True, capture_output=True, timeout=20)
            self.assertEqual(process.returncode, 2, process.stdout+process.stderr)
            self.assertEqual(json.loads((out/'status.json').read_text())['state'], 'review_required')
            self.assertTrue((out/'analysis.log').is_file())
            self.assertEqual(study.execute(out), 2)  # Verify completed stages resume without refitting.
            for job in manifest['jobs']:
                record = json.loads((out/'subjects'/job['subject']/'qc.json').read_text())[0]
                self.assertEqual(record['state'], 'included', record)
            report = json.loads((out/'summary.json').read_text())
            self.assertEqual(report['models']['L_femur']['state'], 'unavailable')
            self.assertNotIn('held_out', report['models']['L_femur'])
            inputs = json.loads((out/'models/completed.json').read_text())['inputs']
            study.verify_completed(out/'models', inputs)
            (out/'summary.json').write_text('{}')
            with self.assertRaisesRegex(RuntimeError, 'Completed output changed'):
                study.verify_completed(out/'models', inputs)


if __name__ == '__main__':
    unittest.main()
