"""Computational handoff reporting/resume only; no registration subprocess."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np

path=Path(__file__).resolve().parents[3]/'examples/validation/v21_framework_handoff.py'
spec=importlib.util.spec_from_file_location('compute_runner',path)
runner=importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)

class ComputeHandoff(unittest.TestCase):
    def test_report_completed_jobs_without_rerun(self):
        names=('compute_reference','compute_monitor')
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            for name in names:
                job=root/'jobs'/name;job.mkdir(parents=True)
                runner.write(job/'status.json',dict(name=name,status='finished',returncode=0,wall_seconds=.1))
                runner.write(job/'result.json',dict(mapping_rms_mm=.2,fold_fraction=0,config={'profile':name},reports=[{'stop':'evaluation cap'}]))
                np.save(job/'mapped.npy',np.zeros((2,3)))
            runner.write(root/'plan.json',dict(protocol='computational_efficiency',files={},jobs=[{'name':n} for n in names],paired_jobs=[names]))
            with patch.object(runner.subprocess,'Popen',side_effect=AssertionError('completed job repeated')):
                runner.run(root)
            comparison=json.loads((root/'comparison.json').read_text())
            pair=comparison[' / '.join(names)]
            self.assertEqual(pair['mapping']['mapping_max_mm'],0)
            self.assertEqual(pair['candidate']['termination'],['evaluation cap'])
            self.assertEqual(pair['candidate']['configuration']['profile'],names[1])
            self.assertTrue((root/'summary.csv').is_file())
            self.assertTrue((root/'report.md').is_file())

if __name__=='__main__':unittest.main()
