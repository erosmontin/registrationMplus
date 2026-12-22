from _optional import current_pyable
"""Short shared-interface gate; no patient registration or parameter tuning."""
import copy
import sys
import os
import json
import subprocess
import tempfile
import unittest
from pathlib import Path
import numpy as np
import mplus
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'examples/validation'))
from flow_phantom import fixture


class DeformationQuality(unittest.TestCase):
    def test_config(self):
        self.assertFalse(mplus.resolve_config({})['registration']['deformation_quality']['enabled'])
        for options in ({'maximum_fold_fraction': -1}, {'spacing_mm': 0}, {'unknown': 1}):
            with self.assertRaises(Exception):
                mplus.resolve_config({'registration': {'deformation_quality': options}})

    @unittest.skipUnless(current_pyable(), "matching optional Pyable integration unavailable")
    def test_tissue_rollback(self):
        from pyable import Imaginable
        f, _ = fixture()
        labels = np.zeros(f.array.shape, dtype='int16')
        labels[5:10, 5:10, 5:10] = 1
        roi = mplus.Image(labels, f.spacing, f.origin, f.direction)
        stage = {'transform': 'bspline', 'grid': {'geometry': 'exact_spacing', 'spacing_mm': 12, 'border_knots': 1},
                 'metric': {'mi': {'weight': 0}, 'mse': {'weight': 1, 'sampling': 1}},
                 'optimizer': {'iterations': 1, 'evaluations': 3, 'bounds_mm': [0, 1e-12]}}
        bad = copy.deepcopy(stage)
        bad['optimizer']['bounds_mm'] = [2, 2.000001]
        c = {'threads': 1, 'backend': 'cpu', 'stages': [stage, bad],
             'registration': {'deformation_quality': {'enabled': True, 'rollback': True, 'spacing_mm': 2,
                            'tissues': {'1': {'minimum_dice': .9}}}}}
        resolved = mplus.resolve_config(c)
        self.assertTrue(resolved['registration']['deformation_quality']['rollback'])
        self.assertEqual(resolved['registration']['deformation_quality']['tissues']['1']['minimum_dice'], .9)
        with self.assertWarnsRegex(RuntimeWarning, 'Mplus fallback'):
            _, _, result = Imaginable(image=f.to_sitk()).registerTo(
                Imaginable(image=f.to_sitk()), backend='mplus', config=c, labels=roi.to_sitk(),
                other_labels=roi.to_sitk(), return_result=True)
        self.assertEqual(len(result.pair_report['fallbacks']), 1)
        self.assertEqual([q['accepted'] for q in result.pair_report['deformation_quality']], [True, True, False])
        self.assertTrue(result.reports[-1]['checkpoint_rejected'])
        cli = os.environ.get('MPLUS_CLI')
        if cli:
            import SimpleITK as sitk
            with tempfile.TemporaryDirectory() as temp:
                path = Path(temp)
                sitk.WriteImage(f.to_sitk(), str(path / 'image.nii.gz'))
                sitk.WriteImage(roi.to_sitk(), str(path / 'roi.nii.gz'))
                c['inputs'] = {'fixed_labels': str(path / 'roi.nii.gz'), 'moving_labels': str(path / 'roi.nii.gz')}
                (path / 'config.json').write_text(json.dumps(c))
                run = subprocess.run([cli, 'register', str(path / 'image.nii.gz'), str(path / 'image.nii.gz'),
                    '--config', str(path / 'config.json'), '--transform', str(path / 'result.tfm'), '--quiet'],
                    capture_output=True, text=True, timeout=15)
                self.assertEqual(run.returncode, 0, run.stderr)
                self.assertIn('Mplus fallback: rollback from stage_1', run.stderr)
                self.assertTrue((path / 'result.tfm').exists())
        np.testing.assert_allclose(result.transform.transform_points(np.zeros((1, 3))), 0, atol=1e-10)
        for bad_quality in ({'rollback': True}, {'tissues': {'0': {}}}, {'tissues': {'1': {'minimum_dice': 2}}}):
            with self.assertRaises(Exception):
                mplus.resolve_config({'registration': {'deformation_quality': bad_quality}})

    @unittest.skipUnless(current_pyable(), "matching optional Pyable integration unavailable")
    def test_pyable_gate_preserves_trajectory(self):
        from pyable import Imaginable
        f, m = fixture()
        c = {'threads': 1, 'backend': 'cpu', 'stages': [{
            'transform': 'bspline', 'grid': {'spacing_mm': 12, 'border_knots': 1},
            'metric': {'mi': {'weight': 0}, 'mse': {'weight': 1, 'sampling': 1}},
            'optimizer': {'iterations': 1, 'evaluations': 3}}]}
        off = mplus.register(f, m, c)
        c = copy.deepcopy(c)
        c['registration'] = {'deformation_quality': {'enabled': True, 'reject': False, 'spacing_mm': 4}}
        _, _, on = Imaginable(image=m.to_sitk()).registerTo(
            Imaginable(image=f.to_sitk()), backend='mplus', config=c, return_result=True)
        p = np.array([[0., 0., 0.], [2., -3., 1.]])
        np.testing.assert_array_equal(off.transform.transform_points(p), on.transform.transform_points(p))
        q = on.pair_report['deformation_quality'][0]
        self.assertEqual(q['direction'], 'forward')
        self.assertEqual(q['domain']['samples'], 512)
        self.assertTrue(q['accepted'])
        self.assertEqual(off.reports[0]['evaluations'], on.reports[0]['evaluations'])


if __name__ == '__main__':
    unittest.main()
