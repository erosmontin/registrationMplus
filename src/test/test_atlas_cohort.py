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
    def test_sampling_retries_restart_same_map_and_stop_on_acceptance(self):
        import copy
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seed = root / 'seed.h5'
            seed.write_bytes(b'accepted baseline')
            config = {'inputs': {'initial_transform': str(seed)},
                'outputs': {k: str(root / name) for k,name in {'transform': 'final.h5', 'image': 'final.nii'}.items()},
                'stages': [{'name': 'local', 'transform': 'bspline', 'metric': {
                    'mi': {'weight': 1, 'sampling': .1}, 'label': {'weight': .2, 'sampling': .1},
                    'ngf': {'weight': .3, 'sampling': .1}, 'nmi': {'weight': 0, 'sampling': .1}},
                    'regularization': {'bending': 500}, 'optimizer': {'iterations': 20, 'evaluations': 60}}],
                'registration': {'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True,
                    'minimum_jacobian': .1, 'maximum_fold_fraction': 0}}}
            original = copy.deepcopy(config)
            calls = []
            def fake(attempt, directory):
                calls.append(attempt)
                self.assertEqual(attempt['inputs']['initial_transform'], str(seed))
                self.assertEqual(attempt['stages'][0]['regularization'], {'bending': 500})
                self.assertEqual(attempt['registration'], config['registration'])
                self.assertEqual(attempt['stages'][0]['metric']['ngf']['sampling'], .1)
                self.assertEqual(attempt['stages'][0]['metric']['nmi']['sampling'], .1)
                accepted = len(calls) == 2
                for value in attempt['outputs'].values(): Path(value).write_bytes(b'refined' if accepted else b'fallback')
                q = {'direction': 'forward', 'checkpoint': 'stage_0:local', 'accepted': accepted,
                     'reason': '' if accepted else 'ROI regression'}
                return 0, ['deformation_quality: ' + json.dumps(q)]
            report = batch.run_sampling_recovery(None, config, root, [.25, .5, 1], run=fake)
            self.assertEqual([c['stages'][0]['metric']['mi']['sampling'] for c in calls], [.1, .25])
            self.assertEqual([a['state'] for a in report['attempts']], ['rejected', 'accepted'])
            self.assertEqual((root / 'final.h5').read_bytes(), b'refined')
            self.assertEqual(config, original)

    def test_sampling_recovery_exhaustion_dense_dedup_and_fatal_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seed = root / 'seed.h5'
            seed.write_bytes(b'safe')
            config = {'inputs': {'initial_transform': str(seed)}, 'outputs': {'transform': str(root / 'out.h5')},
                'stages': [{'name': 'local', 'transform': 'bspline', 'metric': {'mi': {'weight': 1, 'sampling': .1}}}],
                'registration': {'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True}}}
            def reject(attempt, directory):
                Path(attempt['outputs']['transform']).write_bytes(b'safe')
                return 0, ['deformation_quality: ' + json.dumps({'direction': 'forward',
                    'checkpoint': 'stage_0:local', 'accepted': False, 'reason': 'folding'})]
            report = batch.run_sampling_recovery(None, config, root, [.25, .5, 1], run=reject)
            self.assertEqual(len(report['attempts']), 4)
            self.assertFalse(report['accepted_new_bspline'])
            self.assertEqual(report['returned_checkpoint'], 'initialization')
            self.assertEqual((root / 'out.h5').read_bytes(), b'safe')
            config['stages'][0]['metric']['mi']['sampling'] = 1
            self.assertEqual(len(batch.sampling_attempts(config['stages'][0], [.25, .5, 1])), 1)
            fatal = root / 'fatal'
            fatal.mkdir()
            with self.assertRaisesRegex(RuntimeError, 'unexpected process failure'):
                batch.run_sampling_recovery(None, config, fatal, [.25, .5, 1], run=lambda *_: (1, ['allocation failed']))
            audit = json.loads((fatal / 'attempts/index.json').read_text())
            self.assertEqual(audit['state'], 'failed')
            self.assertEqual(len(audit['attempts']), 1)
            config['registration']['symmetric'] = True
            with self.assertRaisesRegex(ValueError, 'independent forward'):
                batch.validate_sampling_recovery(config, [.25])
            with self.assertRaisesRegex(ValueError, 'strictly increasing'):
                batch.validate_sampling_recovery(config, [.5, .25])
            config['stages'][0]['method'] = 'roi_surface'
            self.assertEqual(len(batch.sampling_attempts(config['stages'][0], [.25, .5, 1])), 1)
            with self.assertRaisesRegex(ValueError, 'require image stages'):
                batch.validate_sampling_recovery(config, [.25])

    def test_retry_later_stage_keeps_prior_accepted_bspline_when_exhausted(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seed = root / 'seed.h5'
            seed.write_bytes(b'initial')
            stages = [{'name': name, 'transform': 'bspline', 'metric': {'mi': {'weight': 1, 'sampling': .1}}}
                      for name in ('coarse', 'fine')]
            config = {'inputs': {'initial_transform': str(seed)}, 'outputs': {'transform': str(root / 'out.h5')},
                      'stages': stages, 'registration': {'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True}}}
            def fake(attempt, directory):
                coarse = attempt['stages'][0]['name'] == 'coarse'
                if not coarse:
                    self.assertEqual(Path(attempt['inputs']['initial_transform']).read_bytes(), b'accepted coarse')
                Path(attempt['outputs']['transform']).write_bytes(b'accepted coarse')
                return 0, ['deformation_quality: ' + json.dumps({'direction': 'forward',
                    'checkpoint': 'stage_0:' + attempt['stages'][0]['name'], 'accepted': coarse})]
            report = batch.run_sampling_recovery(None, config, root, [.25, .5, 1], run=fake)
            self.assertEqual(len(report['attempts']), 5)
            self.assertEqual(report['returned_checkpoint'], 'stage_0:coarse')
            self.assertEqual((root / 'out.h5').read_bytes(), b'accepted coarse')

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

    def test_cached_map_association_and_custom_stage_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = root / 'C-1_L'
            folder.mkdir()
            config = {'stages': [{'name': 'local_shape', 'transform': 'bspline',
                'grid': {'spacing_mm': 30}, 'optimizer': {'type': 'lbfgsb'},
                'metric': {'mse': {'weight': 1, 'sampling': .1}}}]}
            batch.save(folder / 'config.json', config)
            batch.save(folder / 'summary.json', {'returned_checkpoint': 'stage_0:local_shape',
                'guidance_dice': {'1': .8, '2': .7}, 'jacobian': {'minimum': 1}})
            (folder / 'transform.h5').write_bytes(b'fixture metadata only; never passed to ITK')
            batch.save(folder / 'completed.json', {'inputs_sha256': {}, 'artifacts': {
                str(folder / name): batch.sha(folder / name) for name in ('summary.json', 'transform.h5')}})
            inputs = {k: str(root / k) for k in ('fixed', 'moving', 'fixed_labels', 'atlas_labels')}
            job = {'id': 'C-1_L', 'inputs': inputs}
            args = SimpleNamespace(fine_grid_mm=15, fine_iterations=20, fine_evaluations=60,
                                   minimum_cached_dice=.1, include_cached_fallbacks=False)
            fine, parent, reason = batch.cached_job(root, job, {'state': 'completed'}, dict(inputs), args)
            self.assertFalse(reason)
            self.assertEqual(fine['stages'][0]['metric'], config['stages'][0]['metric'])
            self.assertEqual(parent['returned_checkpoint'], 'stage_0:local_shape')
            with self.assertRaisesRegex(ValueError, 'association differs'):
                batch.cached_job(root, job, {'state': 'completed'}, dict(inputs, fixed='/wrong_subject'), args)
            summary = json.loads((folder / 'summary.json').read_text())
            summary['returned_checkpoint'] = 'initialization'
            batch.save(folder / 'summary.json', summary)
            completion = json.loads((folder / 'completed.json').read_text())
            completion['artifacts'][str(folder / 'summary.json')] = batch.sha(folder / 'summary.json')
            batch.save(folder / 'completed.json', completion)
            args.include_cached_fallbacks = True
            args.retry_sampling = [.25, .5, 1]
            recovery, _, reason = batch.cached_job(root, job, {'state': 'completed'}, dict(inputs), args)
            self.assertFalse(reason)
            self.assertEqual(len(recovery['stages']), 2)
            self.assertEqual(recovery['stages'][0]['metric']['mse']['sampling'], .25)
            self.assertEqual(recovery['stages'][0]['grid']['spacing_mm'], 30)
            self.assertEqual(recovery['stages'][1]['grid']['spacing_mm'], 15)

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
                'optimizer': {'iterations': 0, 'scales': 'physical_shift'}},
                {'name': 'bspline_30mm', 'transform': 'bspline', 'initializer': 'approximate',
                 'grid': {'spacing_mm': 30, 'geometry': 'exact_spacing', 'border_knots': 1},
                 'levels': [{'shrink': 1, 'smoothing_mm': 0}],
                 'metric': {'mi': {'weight': 0}, 'mse': {'weight': 1, 'sampling': 1}},
                 'regularization': {'bending': .05},
                 'optimizer': {'type': 'lbfgsb', 'iterations': 1, 'evaluations': 3}}],
                'registration': {'initialization': {'strategy': 'image', 'iterations': 0},
                    'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True,
                        'preserve_roi_quality': True, 'maximum_fold_fraction': 0,
                        'tissues': {'1': {}, '2': {}}}}}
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
            fine_out = root / 'fine'
            prepare_fine = [sys.executable, str(ROOT / 'run_atlas_cohort.py'), '--out', str(fine_out),
                '--refine-cached', str(out), '--data-root', str(root / 'data'),
                '--template-image', str(root / 'atlas.nii'),
                '--template-label-pattern', str(root / 'combined{side}.nii.gz'), '--sides', 'L',
                '--fine-iterations', '1', '--fine-evaluations', '3', '--retry-sampling', '.25', '.5', '1']
            subprocess.run(prepare_fine, check=True, capture_output=True, timeout=10)
            cfg = json.loads((fine_out / 'C-1_L/config.json').read_text())
            self.assertEqual(len(cfg['stages']), 1)
            self.assertEqual(cfg['stages'][0]['grid']['spacing_mm'], 15)
            self.assertEqual(cfg['inputs']['initial_transform'], str(out / 'C-1_L/transform.h5'))
            subprocess.run([sys.executable, str(fine_out / 'run.py'), '--execute'], check=True,
                           capture_output=True, timeout=15)
            refined = json.loads((fine_out / 'C-1_L/summary.json').read_text())
            self.assertEqual(refined['guidance_dice_change'], {'1': 0.0, '2': 0.0})
            self.assertEqual(refined['cached_baseline']['guidance_dice'], {'1': 1.0, '2': 1.0})
            self.assertEqual(refined['sampling_recovery']['attempts_used'], 1)
            self.assertEqual(refined['sampling_recovery']['attempts'][0]['state'], 'accepted')
            self.assertEqual((out / 'C-1_L/completed.json').read_bytes(), finished)
            # The baseline eligibility decision is separate from native QC.
            parent_summary = out / 'C-1_L/summary.json'
            source_summary = json.loads(parent_summary.read_text())
            source_summary['guidance_dice']['1'] = 0
            batch.save(parent_summary, source_summary)
            completion = json.loads((out / 'C-1_L/completed.json').read_text())
            completion['artifacts'][str(parent_summary)] = batch.sha(parent_summary)
            batch.save(out / 'C-1_L/completed.json', completion)
            args = SimpleNamespace(fine_grid_mm=15, fine_iterations=1, fine_evaluations=3,
                                   minimum_cached_dice=.1, include_cached_fallbacks=False)
            parent_job = json.loads((out / 'manifest.json').read_text())['jobs'][0]
            _, _, reason = batch.cached_job(out, parent_job, {'state': 'completed'},
                                            dict(parent_job['inputs']), args)
            self.assertIn('guidance Dice below', reason)
            # Mutating an accepted artifact must reject resume, not rerun registration.
            with (out / 'C-1_L/transform.h5').open('ab') as stream: stream.write(b'changed')
            rejected = subprocess.run(run, capture_output=True, timeout=10)
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn('Completed provenance changed', rejected.stderr.decode())


if __name__ == '__main__':
    unittest.main()
