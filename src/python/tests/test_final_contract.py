"""Current public contracts using saved/generated maps only; no registrations."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import SimpleITK as sitk
import mplus

ROOT = Path(__file__).resolve().parents[3]


class FinalContracts(unittest.TestCase):
    def test_native_catalog_transform_and_cached_automatic_output(self):
        catalog = mplus.capabilities()
        self.assertEqual(catalog, mplus.configuration_schema()['x-capabilities'])
        resolved = mplus.resolve_config({'defaults': {'optimizer': {'iterations': 7}},
            'stages': [{'transform': 'rigid'}, {'transform': 'similarity', 'optimizer': {'iterations': 3}}]})
        self.assertEqual([s['optimizer']['iterations'] for s in resolved['stages']], [7, 3])
        for old in [{'weight_mode': 'consistent'}, {'derivative_mode': 0}, {'huber': {'weight': 1, 'radius_voxels': 2}}]:
            with self.assertRaises(ValueError):
                mplus.resolve_config({'stages': [{'transform': 'rigid', 'metric': old}]})
        (ROOT/'workspace/runs').mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=ROOT/'workspace/runs', prefix='contract-') as temporary:
            root = Path(temporary)
            z, y, x = np.mgrid[:8, :8, :8]
            image = mplus.Image((x+2*y+z).astype('float32'), (2, 2, 2), (-7, -7, -7))
            labels = mplus.Image(np.where((x-3)**2+(y-3)**2+(z-3)**2 < 6, 1, 0).astype('int16'), image.spacing, image.origin)
            native = sitk.AffineTransform(3)
            path = root/'identity.h5';sitk.WriteTransform(native, str(path))
            transform = mplus.read_transform(path)
            self.assertEqual(mplus.inspect_transform(transform, 'fixed-to-moving')['direction_declared'], 'fixed-to-moving')
            fitted, fit = mplus.regrid_transform(transform, image, grid_mm=10, tolerance_mm=.001)
            self.assertLess(fit['validation_max_mm'], .001)
            np.testing.assert_allclose(fitted.transform_points(np.array([[0., 0., 0.]])), [[0, 0, 0]], atol=1e-8)
            qc = mplus.assess_transform(transform, image, image, fixed_labels=labels, moving_labels=labels,
                settings={'enabled': True, 'reject': False, 'tissues': {'1': {}}})
            self.assertEqual(qc['tissues']['1']['dice'], 1)
            self.assertTrue(qc['tissues']['1']['defined'])
            from mplus import calibration
            result = {'selected_transform': {'path': str(path), 'sha256': calibration._hash(path)},
                      'selected_backward_transform': {'path': str(path), 'sha256': calibration._hash(path)},
                      'selected_config_sha256': 'protocol-fixture', 'selected_result_kind': 'accepted_deformable_stage'}
            # This is orchestration evidence only: no native optimization is mocked as quality evidence.
            with patch.object(calibration, 'calibrate', return_value=result):
                report = mplus.auto_register(image, image, output=root/'automatic')
                self.assertEqual(report['status'], 'accepted_deformable')
                self.assertIn('backward_image', report['artifacts'])
                self.assertEqual(report['scientific_usefulness'], 'not independently established')
                np.testing.assert_array_equal(sitk.GetArrayFromImage(sitk.ReadImage(report['artifacts']['image']['path'])), image.array)
                again = mplus.auto_register(image, image, output=root/'automatic', resume=True)
                self.assertEqual(report, again)
            self.assertIn('dataset_sha256', calibration._fingerprint())
    def test_optional_pyable_config_contract(self):
        try:
            from pyable import mplus_backend
        except ImportError:
            self.skipTest('Optional Pyable unavailable')
        if not hasattr(mplus_backend, 'capabilities'):
            self.skipTest('Matching F1–F5 Pyable source required')
        self.assertEqual(mplus.capabilities(), mplus_backend.capabilities())
        self.assertEqual(mplus_backend.label_config('rigid')['stages'][0]['metric']['label']['weight'], 1)


if __name__ == '__main__':
    unittest.main()
