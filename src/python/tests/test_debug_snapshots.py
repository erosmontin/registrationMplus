from _optional import current_pyable
"""Bounded native snapshot integration; one existing small phantom, no patients."""
import copy
import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
import mplus

class DebugSnapshots(unittest.TestCase):
    @unittest.skipUnless(current_pyable(), "matching optional Pyable integration unavailable")
    def test_shared_drivers(self):
        from pyable import Imaginable
        from mplus.animate import animate
        z,y,x = np.mgrid[-1:1:16j,-1:1:16j,-1:1:16j]
        image = mplus.Image(np.exp(-3*(x*x+2*y*y+z*z)).astype('float32'), (2,)*3, (-15,)*3)
        labels = mplus.Image((image.array > .3).astype('int16'), image.spacing, image.origin)
        for kind, symmetric in [('bspline',False),('bspline',True),('svf',False)]:
            stage={'transform':kind,'grid':{'geometry':'exact_spacing','spacing_mm':12,'border_knots':1},
                   'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},
                   'optimizer':{'iterations':1,'evaluations':3}}
            c={'threads':1,'backend':'cpu','stages':[stage], 'registration':{'symmetric':symmetric}}
            baseline=mplus.register(image,image,c)
            with tempfile.TemporaryDirectory() as temp:
                c['registration']['debug']={'enabled':True,'directory':temp,'maximum_frames':6,'every_iterations':1}
                _,_,result=Imaginable(image=image.to_sitk()).registerTo(Imaginable(image=image.to_sitk()),
                    backend='mplus',config=c,labels=labels.to_sitk(),other_labels=labels.to_sitk(),return_result=True)
                p=np.array([[.1,.2,.3],[2.1,-3.2,1.7]])
                np.testing.assert_array_equal(baseline.transform.transform_points(p),result.transform.transform_points(p))
                self.assertEqual(baseline.reports[0]['evaluations'],result.reports[0]['evaluations'])
                index=json.loads((Path(temp)/'index.json').read_text())
                self.assertLessEqual(len(index['frames']),6)
                self.assertEqual(index['frames'][-1]['event'],'termination')
                self.assertEqual(index['warnings'],[])
                for frame in index['frames']:
                    for suffix in ('warped','labels','displacement','jacobian','grid'):
                        self.assertTrue((Path(temp)/(frame['stem']+'_'+suffix+'.nii.gz')).exists())
                self.assertGreater(animate(temp,str(Path(temp)/'movie.gif')),0)
                self.assertTrue((Path(temp)/'movie.gif').exists())
                resolved=mplus.resolve_config(c)
                self.assertTrue(resolved['registration']['debug']['enabled'])

if __name__=='__main__':unittest.main()
