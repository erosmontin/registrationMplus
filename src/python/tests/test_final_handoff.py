"""Protocol-only checks: never execute a build, registration or owner job."""
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
spec=importlib.util.spec_from_file_location('mplus_final_handoff',ROOT/'run_final_validation.py')
handoff=importlib.util.module_from_spec(spec)
spec.loader.exec_module(handoff)


class FinalHandoff(unittest.TestCase):
    def test_completed_jobs_skip_and_changed_artifacts_reject(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/'source').mkdir();(root/'wheels').mkdir()
            wheel=root/'wheels/mplus-fixture.whl';wheel.write_bytes(b'fixture')
            (root/'wheels/pyable-fixture.whl').write_bytes(b'fixture')
            manifest={'immutable_sha256':{},'python':sys.executable,'gpu':False,'itk_dir':'unused',
                      'jobs':1,'memory_mb':1024,'case_seconds':30,'cases':[{'name':'dixon_image','optional':False}],'revision':'fixture','pyable_revision':'fixture'}
            handoff.save(root/'manifest.json',manifest)
            (root/'manifest.sha256').write_text(handoff.sha(root/'manifest.json')+'\n')
            names=['isolated_build_dependencies','cpu_configure','cpu_build','cpu_ctest','wheel',
                   'install_isolated','pyable_wheel','install_pyable_isolated','install_native',
                   'packaged_cli','packaged_renderer','installed_interfaces','html_native_defaults','installed_python','installed_pyable']
            jobs={name:{'status':'passed','artifacts':{}} for name in names}
            jobs['dixon_image']={'status':'failed','artifacts':{}}
            jobs['wheel']['artifacts']={str(wheel):handoff.sha(wheel)}
            handoff.save(root/'status.json',{'jobs':jobs})
            with patch.object(handoff,'ROOT',root),patch.object(handoff.subprocess,'Popen',side_effect=AssertionError('Completed jobs must never execute')):
                with self.assertRaises(SystemExit) as result:handoff.execute()
                self.assertEqual(result.exception.code,2)  # No real-image quality evidence.
                summary=json.loads((root/'summary.json').read_text())
                self.assertFalse(summary['release_approved'])
                self.assertIn('failure',summary['real_image_quality']['dixon_image'])
                self.assertEqual(summary['jobs']['dixon_image']['status'],'failed')
                wheel.write_bytes(b'changed')
                with self.assertRaisesRegex(RuntimeError,'Completed job artifact changed: wheel'):handoff.execute()
