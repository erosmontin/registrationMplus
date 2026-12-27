"""Affected-only surface-stage schema, NumPy ROI and handoff checks."""
import unittest
import numpy as np
import mplus


class ROISurfaceStage(unittest.TestCase):
    def test_surface_config_and_numpy_registration(self):
        z, y, x = np.mgrid[:20, :20, :20]
        labels = np.zeros(x.shape, dtype=np.int16)
        labels[((x-6)/3)**2 + ((y-10)/4)**2 + ((z-10)/3)**2 < 1] = 1
        labels[((x-14)/3)**2 + ((y-10)/4)**2 + ((z-10)/3)**2 < 1] = 2
        fixed = mplus.Image(np.exp(-((x-10)**2+(y-10)**2+(z-10)**2)/30).astype('float32'))
        moving = mplus.Image(fixed.array, origin=(.4, -.2, .1))
        stage = mplus.roi_surface_stage(label_ids=[1, 2], grid_spacing_mm=8,
                                        anchor_grid=3, points_per_label=96)
        config = {'threads': 1, 'backend': 'cpu', 'stages': [stage], 'registration': {
            'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True}}}
        resolved = mplus.resolve_config(config, labels=True)
        self.assertEqual(resolved['stages'][0]['method'], 'roi_surface')
        self.assertNotIn('optimizer', resolved['stages'][0])
        self.assertEqual(mplus.resolve_config(resolved, labels=True)['stages'], resolved['stages'])
        result = mplus.register(fixed, moving, config, fixed_labels=mplus.Image(labels),
                                moving_labels=mplus.Image(labels, origin=moving.origin))
        surface = result.reports[0]['roi_surface']
        self.assertEqual(surface['status'], 'candidate')
        self.assertEqual(len(surface['labels']), 2)
        self.assertFalse(result.reports[0]['checkpoint_rejected'])
        points = np.array([[6., 10., 10.], [14., 10., 10.]])
        np.testing.assert_allclose(result.transform.transform_points(points), points+moving.origin, atol=.2)
        explanation = mplus.explain_config(config, labels=True)
        self.assertEqual(explanation['stages'][0]['method'], 'roi_surface')
        with self.assertRaises(Exception):
            mplus.resolve_config({**config, 'registration': {}} , labels=True)

    def test_missing_skip_and_bounded_failure_preserve_map(self):
        image = mplus.Image(np.ones((8, 8, 8), dtype=np.float32))
        config = {'threads': 1, 'stages': [mplus.roi_surface_stage(on_missing='skip')],
                  'registration': {'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True}}}
        result = mplus.register(image, image, config)
        self.assertEqual(result.reports[0]['roi_surface']['status'], 'skipped')
        points = np.array([[1., 2., 3.], [4., 5., 6.]])
        np.testing.assert_allclose(result.transform.transform_points(points), points, atol=1e-12)


if __name__ == '__main__':
    unittest.main()
