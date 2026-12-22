"""No registration: verify affected-only planning and completed-job report/resume."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np

source=Path(__file__).resolve().parents[3]/'examples/validation/v21_framework_handoff.py'
spec=importlib.util.spec_from_file_location('interop_handoff',source)
runner=importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


class InteropHandoff(unittest.TestCase):
    def test_finite_plan_and_completed_resume(self):
        configurations=runner.interoperability_configurations(True)
        self.assertEqual(len(configurations),14)
        self.assertNotIn('bspline_gd_cpu',configurations)
        self.assertEqual(configurations['calibration_optimizer_balance']['budget_seconds'],15)
        self.assertEqual(configurations['mixed_fixed_lbfgs']['stages'][0]['metric']['balancing']['maximum_factor'],5)
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory);jobs=[]
            for name in ('mixed_unbalanced_lbfgsb','mixed_fixed_lbfgsb'):
                job=out/'jobs'/name;job.mkdir(parents=True)
                runner.write(job/'status.json',{'name':name,'status':'finished','returncode':0,'wall_seconds':1})
                runner.write(job/'result.json',{'mapping_rms_mm':.1,'fold_fraction':0,'reports':[{'stop':'evaluation cap'}]})
                np.save(job/'mapped.npy',np.ones((2,3)))
                jobs.append({'name':name})
            frozen=out/'input';frozen.write_text('immutable')
            runner.write(out/'plan.json',{'protocol':'metric_optimizer_interoperability','jobs':jobs,'files':{'input':runner.sha(frozen)},'paired_jobs':[[j['name'] for j in jobs]]})
            with patch.object(runner.subprocess,'Popen',side_effect=AssertionError('completed registration repeated')):
                runner.run(out);runner.run(out)
                summary=json.loads((out/'summary.json').read_text())
                self.assertEqual(next(iter(summary['paired_mapping_comparisons'].values()))['mapping_max_mm'],0)
                self.assertTrue((out/'summary.csv').exists())
                self.assertIn('Mapping RMS mm',(out/'report.md').read_text())
                frozen.write_text('changed')
                with self.assertRaisesRegex(ValueError,'immutable artifact changed'):runner.run(out)


if __name__=='__main__':unittest.main()
