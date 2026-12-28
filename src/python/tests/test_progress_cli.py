"""Tiny CLI presentation checks; no patient data or owner validation jobs."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np
import SimpleITK as sitk


@unittest.skipUnless(os.environ.get('MPLUS_CLI'), 'matching native CLI required')
class ProgressCli(unittest.TestCase):
    def test_live_output_quiet_default_and_invalid_interval(self):
        cli = os.environ['MPLUS_CLI']
        cache = Path(__file__).resolve().parents[3]/'workspace/cache'
        cache.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=cache, prefix='progress-cli-') as directory:
            root = Path(directory)
            z, y, x = np.indices((8, 8, 8))
            array = np.exp(-((x-3)**2+(y-4)**2+(z-3)**2)/8)+.01*x
            fixed, moving = root/'fixed.mha', root/'moving.mha'
            sitk.WriteImage(sitk.GetImageFromArray(array.astype('float32')), str(fixed))
            sitk.WriteImage(sitk.GetImageFromArray(np.roll(array, 1, axis=2).astype('float32')), str(moving))
            config = root/'config.json'
            config.write_text(json.dumps({'threads': 1, 'inputs': {'fixed': str(fixed), 'moving': str(moving)},
                'stages': [{'name': 'live fixture', 'transform': 'rigid', 'initializer': 'identity',
                            'levels': [{'shrink': 1, 'smoothing_mm': 0}],
                            'metric': {'mi': {'weight': 0}, 'mse': {'weight': 1, 'sampling': 1}},
                            'optimizer': {'iterations': 2}}]}))
            for mode, flags in [('live', ['--progress-seconds', '.05']),
                                ('default', []), ('quiet', ['--progress', '--quiet'])]:
                result = subprocess.run([cli, 'register', '-c', str(config), '-t', str(root/(mode+'.h5'))]+flags,
                                        capture_output=True, text=True, timeout=20)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertTrue((root/(mode+'.h5')).is_file())
                if mode == 'live':
                    lines = [line for line in result.stderr.splitlines() if line.startswith('[progress]')]
                    self.assertIn('phase=starting', lines[0])
                    self.assertIn('phase=completed', lines[-1])
                    self.assertTrue(any('phase=level_start' in line for line in lines))
                    self.assertTrue(any('phase=iteration' in line for line in lines))
                    self.assertTrue(all('elapsed_s=' in line and 'objective_scope=' in line for line in lines))
                    self.assertNotIn('[progress]', result.stdout)
                else:
                    self.assertNotIn('[progress]', result.stderr)
            for invalid in ['nan', '0', '.01', 'abc', '1second']:
                result = subprocess.run([cli, 'register', '--progress-seconds', invalid],
                                        capture_output=True, text=True, timeout=5)
                self.assertEqual(result.returncode, 2)
                self.assertIn('--progress-seconds', result.stderr)


if __name__ == '__main__':
    unittest.main()
