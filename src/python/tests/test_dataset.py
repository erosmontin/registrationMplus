"""Protocol-only split, budget, ranking and resume checks; no registrations."""
import copy
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

SOURCE = Path(__file__).resolve().parents[1]/'mplus/dataset.py'
spec = importlib.util.spec_from_file_location('dataset_protocol', SOURCE)
dataset = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dataset)


class Engine:
    def __init__(self):
        self.calls = []
    @staticmethod
    def _hash(path):
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    @staticmethod
    def _fingerprint():
        return {'scope': 'protocol fixture, no native registration'}
    @staticmethod
    def _json(path, value):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(value))
    def result(self, config, path):
        path.write_text('simulated artifact')
        return {'name': 'requested_refine', 'config': config, 'acceptable': True,
                'returned_deformable': True, 'score': float(config['seed']),
                'elapsed_seconds': .01, 'peak_rss_mb': 1,
                'transform': {'path': str(path), 'sha256': self._hash(path)}}
    def calibrate(self, fixed, moving, config, **options):
        self.calls.append(('calibration', config['seed']))
        root = Path(options['output']);root.mkdir(parents=True)
        return {'selected_job': 'requested_refine', 'jobs': [self.result(config, root/'map.h5')]}
    def _execute(self, jobpath, deadline, memory, state, status):
        job = json.loads(jobpath.read_text())
        self.calls.append(('held_out', job['config']['seed']))
        self._json(Path(job['result']), self.result(job['config'], jobpath.parent/'map.h5'))
        return {'returncode': 0, 'rejection': None}


class DatasetProtocol(unittest.TestCase):
    def test_selection_split_resume_and_artifact_integrity(self):
        workspace = Path(__file__).resolve().parents[3]/'workspace/runs'
        workspace.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=workspace, prefix='dataset-protocol-') as temp:
            root = Path(temp)
            paths = []
            for index in range(4):
                p = root/f'input_{index}.fixture';p.write_text(str(index));paths.append(str(p))
            manifest = {'schema': 'mplus.dataset.v1', 'budget': {'seconds': 30},
                'cases': [{'id': 'train', 'subject': 'A', 'split': 'calibration', 'fixed': paths[0], 'moving': paths[1]},
                          {'id': 'test', 'subject': 'B', 'split': 'held_out', 'fixed': paths[2], 'moving': paths[3]}],
                'profiles': [{'name': 'first', 'config': {'seed': 1}}, {'name': 'second', 'config': {'seed': 2}}]}
            native = Engine();output = root/'results';output.mkdir()
            validated = dataset.read_manifest(manifest)
            result = dataset._run_locked(validated, output, False, native)
            self.assertEqual(result['selected_profile'], 'second')
            self.assertEqual(native.calls, [('calibration', 1), ('calibration', 2), ('held_out', 2)])
            self.assertTrue(result['held_out_complete'])
            self.assertFalse(result['held_out_selection'])
            dataset._run_locked(validated, output, True, native)
            self.assertEqual(len(native.calls), 3)
            bad = copy.deepcopy(manifest);bad['cases'][1]['subject'] = 'A'
            with self.assertRaisesRegex(ValueError, 'subject groups'):
                dataset.read_manifest(bad)
            selected = output/'selected_profile.json';selected.write_text('{}')
            with self.assertRaisesRegex(ValueError, 'Selected profile changed'):
                dataset._run_locked(validated, output, True, native)
            rejected = dataset._aggregate([{'acceptable': False}, None], 2)
            self.assertEqual(rejected['failed_or_missing'], 2)
            self.assertIsNone(rejected['score'])


if __name__ == '__main__':
    unittest.main()
