#!/usr/bin/env python3
"""Small end-to-end checks for mplus-debug (requires SimpleITK and NumPy)."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np
import SimpleITK as sitk

ROOT = Path(__file__).resolve().parents[2]
MPLUS = Path(os.environ.get('MPLUS_BINARY', ROOT / 'build-v21-cpu-gate/bin/mplus'))
DEBUG = Path(os.environ.get('MPLUS_DEBUG_BINARY', ROOT / 'build-v21-cpu-gate/bin/mplus-debug'))


class DebugRendererWorkflow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory(prefix="mplus debug's ")
        cls.root = Path(cls.temporary.name)
        z, y, x = np.indices((24, 24, 24))
        intensity = np.exp(-((x-12)**2 + (y-12)**2 + (z-12)**2) / 40).astype(np.float32)
        def labels(offset):
            first = ((x-(7+offset))**2 + (y-8)**2 + (z-12)**2) < 16
            second = ((x-(15+offset))**2 + (y-16)**2 + (z-12)**2) < 16
            return first.astype(np.int16) + 2 * second.astype(np.int16)
        for name, array in [('fixed', intensity), ('moving', intensity),
                            ('fixed_labels', labels(0)), ('moving_labels', labels(2))]:
            sitk.WriteImage(sitk.GetImageFromArray(array), str(cls.root / (name + '.nii.gz')))
        cfg = {'schema':'mplus.config','version':1,
               'inputs': {key: str(cls.root / (key+'.nii.gz')) for key in ('fixed','moving','fixed_labels','moving_labels')},
               'outputs': {'transform':str(cls.root/'transform.h5')},
               'registration': {'bidirectional':True, 'debug':{'enabled':True, 'directory':str(cls.root/'history'),
                                    'maximum_frames':20, 'maximum_bytes':20000000, 'every_iterations':1}},
               'stages':[{'name':'rigid','transform':'rigid','initializer':'identity',
                          'levels':[{'shrink':1,'smoothing_mm':0}],
                          'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},
                          'optimizer':{'type':'rsgd','iterations':2}}]}
        path = cls.root/'config.json'; path.write_text(json.dumps(cfg))
        subprocess.run([str(MPLUS), 'register', '-c', str(path)], check=True, capture_output=True, text=True)

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def render(self, name, *options, check=True):
        output = self.root/name
        result = subprocess.run([str(DEBUG), str(self.root/'history'), '--out', str(output), *options],
                                check=check, capture_output=True, text=True)
        return output, result

    def test_contours_both_directions_and_slice(self):
        output, _ = self.render('contours', '--direction', 'all', '--axis', '2', '--slice-index', '12',
                                '--spacing-mm', '1', '--window', '-5', '125', '--roi-contours', '--annotate', '--nifti', '--fields')
        index = json.loads((output/'index.json').read_text())
        self.assertEqual({r['direction'] for r in index['frames']}, {'forward','backward'})
        self.assertIn('cyan', index['roi_overlay'])
        first = next(r for r in index['frames'] if r['direction'] == 'forward')
        self.assertEqual(first['panel_count'], 6)
        self.assertEqual(first['deformation_view'], 'warped_regular_grid')
        self.assertEqual(first['slice_geometry']['size'][2], 1)
        self.assertEqual(first['slice_geometry']['origin'][2], 12)
        for direction in ('forward', 'backward'):
            frame = next(r for r in index['frames'] if r['direction'] == direction)
            image = sitk.GetArrayFromImage(sitk.ReadImage(str(output/frame['png'])))
            self.assertEqual(image.shape[:2], (144, 96))  # 24-pixel image plus 12-pixel margins
            grid = image[48:96, 48:96]
            self.assertNotIn((255, 0, 255), {tuple(int(v) for v in c) for c in grid.reshape(-1, 3)})
            colors = {tuple(int(v) for v in color) for color in image[96:].reshape(-1,3)}
            for expected in ((0,220,255), (255,220,0), (255,100,30), (60,240,70)):
                self.assertIn(expected, colors, f'{direction} missing color {expected}')
        plain, _ = self.render('without_roi_panels', '--axis', '2', '--slice-index', '12',
                               '--spacing-mm', '1', '--window', '-5', '125', '--no-roi-panels')
        plain_index = json.loads((plain/'index.json').read_text())
        plain_image = sitk.GetArrayFromImage(sitk.ReadImage(str(plain/plain_index['frames'][0]['png'])))
        roi_image = sitk.GetArrayFromImage(sitk.ReadImage(str(output/first['png'])))
        np.testing.assert_array_equal(roi_image[:96], plain_image)
        self.assertTrue((output / first['annotated_png']).is_file())
        for suffix in ('_warped.nii.gz','_labels.nii.gz','_displacement.nii.gz','_jacobian.nii.gz'):
            self.assertTrue((output / (first['stem'] + suffix)).is_file())
        _, again = self.render('contours', '--roi-contours', check=False)
        self.assertNotEqual(again.returncode, 0)
        self.assertIn('already contains index.json', again.stderr)

    def test_conflicting_label_contours_are_distinct(self):
        cfg = json.loads((self.root/'config.json').read_text())
        moving = sitk.ReadImage(str(self.root/'fixed_labels.nii.gz'))
        labels = sitk.GetArrayFromImage(moving)
        swapped = np.where(labels == 1, 2, np.where(labels == 2, 1, 0)).astype(np.int16)
        image = sitk.GetImageFromArray(swapped); image.CopyInformation(moving)
        path = self.root/'swapped_labels.nii.gz'; sitk.WriteImage(image, str(path))
        cfg['inputs']['moving_labels'] = str(path)
        cfg['registration']['bidirectional'] = False
        cfg['registration']['debug']['directory'] = str(self.root/'history_conflict')
        cfgpath = self.root/'conflict.json'; cfgpath.write_text(json.dumps(cfg))
        subprocess.run([str(MPLUS), 'register', '-c', str(cfgpath)], check=True, capture_output=True, text=True)
        out = self.root/'conflict_frames'
        subprocess.run([str(DEBUG), str(self.root/'history_conflict'), '--out', str(out), '--axis', '2',
                        '--slice-index', '12', '--spacing-mm', '1', '--window', '-5', '125', '--roi-contours'],
                       check=True, capture_output=True, text=True)
        index = json.loads((out/'index.json').read_text())
        frame = sitk.GetArrayFromImage(sitk.ReadImage(str(out/index['frames'][0]['png'])))
        colors = {tuple(int(v) for v in color) for color in frame.reshape(-1,3)}
        self.assertIn((255,0,255), colors)

    def test_legacy_and_out_of_range(self):
        output, _ = self.render('legacy', '--no-roi-panels')
        index = json.loads((output/'index.json').read_text())
        self.assertNotIn('roi_overlay', index)
        self.assertTrue(index['frames'])
        self.assertEqual(index['frames'][0]['panel_count'], 4)
        _, bad = self.render('invalid_slice', '--axis', '2', '--slice-index', '999', check=False)
        self.assertNotEqual(bad.returncode, 0)
        self.assertIn('slice-index outside', bad.stderr)

    def test_bspline_lattice_is_separate_from_roi_panels(self):
        cfg = json.loads((self.root/'config.json').read_text())
        cfg['registration']['bidirectional'] = False
        cfg['registration']['debug']['directory'] = str(self.root/'history_bspline')
        stage = cfg['stages'][0]
        stage.update(name='spline', transform='bspline', initializer='residual', grid={'spacing_mm': 12, 'border_knots': 1})
        stage['optimizer']['iterations'] = 1
        path = self.root/'bspline.json'; path.write_text(json.dumps(cfg))
        registration = subprocess.run([str(MPLUS), 'register', '-c', str(path)], capture_output=True, text=True)
        self.assertEqual(registration.returncode, 0, registration.stderr)
        out = self.root/'bspline_frames'
        subprocess.run([str(DEBUG), str(self.root/'history_bspline'), '--out', str(out), '--axis', '2',
                        '--slice-index', '12', '--spacing-mm', '1'], check=True, capture_output=True, text=True)
        index = json.loads((out/'index.json').read_text())
        frame = next(r for r in index['frames'] if r['deformation_view'] == 'local_bspline_control_lattice')
        self.assertEqual(frame['panel_count'], 6)
        image = sitk.GetArrayFromImage(sitk.ReadImage(str(out/frame['png'])))
        grid = image[48:96, 48:96]
        self.assertTrue(np.any((grid[:,:,1] > grid[:,:,0]+10) & (grid[:,:,1] > grid[:,:,2]+10)))
        self.assertTrue(np.any(np.all(grid == [110,110,0], axis=2)))
        self.assertFalse(np.any(np.all(grid == [255,0,255], axis=2)))

    def test_original_image_fingerprint_is_checked(self):
        wrong = sitk.ReadImage(str(self.root/'moving.nii.gz')) + 1
        path = self.root/'wrong.nii.gz'; sitk.WriteImage(wrong, str(path))
        _, result = self.render('wrong_input', '--moving', str(path), check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('fingerprint mismatch', result.stderr)

    def test_missing_roi_is_explicit(self):
        cfg = json.loads((self.root/'config.json').read_text())
        del cfg['inputs']['fixed_labels']; del cfg['inputs']['moving_labels']
        cfg['registration']['bidirectional'] = False
        cfg['registration']['debug']['directory'] = str(self.root/'history_no_labels')
        path = self.root/'no_labels.json'; path.write_text(json.dumps(cfg))
        subprocess.run([str(MPLUS), 'register', '-c', str(path)], check=True, capture_output=True, text=True)
        out = self.root/'no_label_frames'
        result = subprocess.run([str(DEBUG), str(self.root/'history_no_labels'), '--out', str(out), '--roi-contours'],
                                check=True, capture_output=True, text=True)
        index = json.loads((out/'index.json').read_text())
        self.assertEqual(index['frames'][0]['panel_count'], 4)
        self.assertIn('ROI contour unavailable', result.stderr)
        self.assertTrue(any('ROI contour unavailable' in x for x in index['warnings']))


if __name__ == '__main__':
    unittest.main()
