"""Targeted CUDA interface checks; selected explicitly, no GPU claim from skips."""
import json
import unittest
import numpy as np
import mplus


class CudaConfiguration(unittest.TestCase):
    def test_options(self):
        c = mplus.resolve_config({'backend': 'auto', 'gpu': {'device': 0, 'memory_limit_mb': 32}})
        self.assertEqual(c['gpu'], {'device': 0, 'memory_limit_mb': 32})
        for gpu in ({'device': -1}, {'memory_limit_mb': -1}, {'unknown': 1}):
            with self.assertRaises(mplus.ConfigError):
                mplus.resolve_config({'gpu': gpu})

    def test_pyable_passes_gpu_configuration_and_reports(self):
        # Explicitly executed against the CUDA build on hardware at this gate.
        try:
            mplus.resolve_config({'backend': 'cuda'})
        except mplus.ConfigError:
            self.skipTest('CPU-only build; CUDA execution test not applicable')
        from pyable import Imaginable
        import SimpleITK as sitk
        import sys
        from pathlib import Path
        sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'examples' / 'validation'))
        from flow_phantom import fixture
        fixed, moving = fixture()
        config = {'backend': 'hybrid', 'gpu': {'memory_limit_mb': 32}, 'threads': 1,
                  'stages': [{'transform': 'bspline', 'grid': {'spacing_mm': 12, 'border_knots': 1},
                    'levels': [{'shrink': 1, 'smoothing_mm': 0}],
                    'metric': {'mi': {'weight': .7, 'sampling': .25}, 'mse': {'weight': .4, 'sampling': 1}, 'weight_mode': 'consistent', 'diagnostics': True, 'backends': {'mi': 'cpu', 'mse': 'cuda'}},
                    'optimizer': {'iterations': 1, 'evaluations': 4}}]}
        initial = sitk.AffineTransform(3)
        initial.SetTranslation((.2, -.1, .15))
        registered, transform, result = Imaginable(image=moving.to_sitk()).registerTo(
            Imaginable(image=fixed.to_sitk()), backend='mplus', config=config,
            initial=initial, return_result=True)
        self.assertIn('CUDA B-spline', result.reports[0]['execution'])
        self.assertIn('CPU MI', result.reports[0]['execution'])
        self.assertIn('metric_diagnostics', result.reports[0])
        self.assertIn('regularization', result.reports[0]['metric_diagnostics']['terms'])
        self.assertGreater(result.reports[0]['cuda']['compute_capability'][0], 0)
        self.assertGreater(result.reports[0]['cuda']['evaluations'], 0)
        self.assertEqual(result.reports[0]['cuda']['device'], 0)
        self.assertEqual(result.config['gpu']['memory_limit_mb'], 32)
        self.assertEqual(registered.getImage().GetSize(), fixed.to_sitk().GetSize())
        p = (0., 0., 0.)
        np.testing.assert_allclose(transform.TransformPoint(p), result.transform.transform_points(np.array([p]))[0], atol=1e-10)
        # Independent physical composition: upstream affine acts after residual B.
        parts = result.transform.components()
        self.assertEqual(len(parts), 2)
        residual = sitk.BSplineTransform(3, 3)
        residual.SetFixedParameters(parts[-1]['fixed_parameters'])
        residual.SetParameters(parts[-1]['parameters'])
        np.testing.assert_allclose(transform.TransformPoint(p),
                                   initial.TransformPoint(residual.TransformPoint(p)), atol=1e-10)


if __name__ == '__main__':
    unittest.main()
