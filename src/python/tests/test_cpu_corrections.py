"""Affected continuation protocol only; never runs an owner command."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[3]
spec=importlib.util.spec_from_file_location('cpu_corrections',ROOT/'examples/validation/prepare_cpu_corrections.py')
runner=importlib.util.module_from_spec(spec);spec.loader.exec_module(runner)


class CpuCorrections(unittest.TestCase):
    def test_completed_steps_skip_and_changed_reused_artifact_rejects(self):
        cache=ROOT/'workspace/cache';cache.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=cache,prefix='cpu-corrections-') as temp:
            root=Path(temp);original=root/'original';original.write_text('preserved source')
            artifact=root/'binary';artifact.write_bytes(b'cached successful artifact')
            manifest={'baseline':str(root),'baseline_sha256':{str(original):runner.sha(original)},
                      'continuation_sha256':{},'memory_limit_mb_per_process':8192,
                      'jobs':[{'name':'cached','command':['never-execute'],'seconds':1,'outputs':[str(artifact)]}]}
            runner.save(root/'manifest.json',manifest)
            (root/'manifest.sha256').write_text(runner.sha(root/'manifest.json')+'\n')
            runner.save(root/'status.json',{'jobs':{'cached':{'status':'passed','artifacts':{str(artifact):runner.sha(artifact)}}}})
            with patch.object(runner.subprocess,'Popen',side_effect=AssertionError('completed owner step repeated')):
                runner.execute(root)
                self.assertEqual(json.loads((root/'summary.json').read_text())['patient_registrations_run'],0)
                original.write_text('changed fixture')
                with self.assertRaisesRegex(RuntimeError,'Frozen artifact changed'):
                    runner.execute(root)


if __name__=='__main__':unittest.main()
