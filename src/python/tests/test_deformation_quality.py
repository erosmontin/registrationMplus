"""Short shared-interface gate; no patient registration or parameter tuning."""
import copy
import sys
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
