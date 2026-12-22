"""Tiny offline-history interface smoke test; native replay has separate evidence."""
from _optional import current_pyable
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
import numpy as np
import mplus

class DebugSnapshots(unittest.TestCase):
    @unittest.skipUnless(current_pyable(), 'matching optional Pyable integration unavailable')
    def test_shared_drivers(self):
        from pyable import Imaginable
        z,y,x=np.mgrid[-1:1:8j,-1:1:8j,-1:1:8j]
        image=mplus.Image(np.exp(-3*(x*x+2*y*y+z*z)).astype('float32'),(2,)*3,(-7,)*3)
        stage={'transform':'bspline','grid':{'geometry':'exact_spacing','spacing_mm':12,'border_knots':1},
               'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},
               'convergence':{'enabled':True},'optimizer':{'iterations':1,'evaluations':3}}
        with tempfile.TemporaryDirectory() as directory:
            history=Path(directory)/'history'
            c={'threads':1,'backend':'cpu','stages':[stage], 'registration':{'debug':{
                'enabled':True,'directory':str(history),'snapshot_inputs':True,'maximum_frames':8}}}
            _,_,result=Imaginable(image=image.to_sitk()).registerTo(Imaginable(image=image.to_sitk()),
                backend='mplus',config=c,return_result=True)
            index=json.loads((history/'index.json').read_text())
            self.assertEqual(index['schema'],'mplus.history.v1')
            self.assertEqual(index['status'],'completed')
            self.assertEqual(index['frames'][-1]['event'],'termination')
            self.assertEqual(index['warnings'],[])
            self.assertTrue((history/index['inputs']['fixed']['snapshot']).is_file())
            self.assertIn('convergence',result.reports[0])
            self.assertFalse(list(history.glob('*warped*')))
            self.assertFalse(list(history.glob('*jacobian*')))
            binary=os.environ.get('MPLUS_DEBUG_EXECUTABLE')
            if binary:
                frames=Path(directory)/'frames'
                subprocess.run([binary,str(history),'--out',str(frames),'--annotate'],check=True,timeout=15)
                rendered=json.loads((frames/'index.json').read_text())
                self.assertTrue(rendered['frames'])
                self.assertTrue((frames/rendered['frames'][-1]['bmp']).is_file())
                from mplus.animate import animate
                self.assertGreater(animate(frames,str(Path(directory)/'movie.gif')),0)
            resolved=mplus.resolve_config(c)
            self.assertTrue(resolved['registration']['debug']['snapshot_inputs'])
            self.assertTrue(resolved['stages'][0]['convergence']['enabled'])

    def test_rsgd_objective_provenance(self):
        z,y,x=np.mgrid[-1:1:8j,-1:1:8j,-1:1:8j]
        fixed=mplus.Image(np.exp(-3*(x*x+2*y*y+z*z)).astype('float32'),(2,)*3,(-7,)*3)
        moving=mplus.Image(np.roll(fixed.array,1,axis=2),fixed.spacing,fixed.origin)
        with tempfile.TemporaryDirectory() as directory:
            c={'threads':1,'backend':'cpu','stages':[{'transform':'rigid','initializer':'geometry',
                'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},
                'optimizer':{'type':'rsgd','iterations':1}}],
                'registration':{'debug':{'enabled':True,'directory':directory,'maximum_frames':8}}}
            result=mplus.register(fixed,moving,c)
            history=json.loads((Path(directory)/'index.json').read_text())
            self.assertFalse(result.reports[0]['objective_at_returned_parameters'])
            self.assertIsNone(history['frames'][-1]['objective'])
            for frame in history['frames']:
                if frame['event']=='level_end':self.assertIsNone(frame['objective'])

if __name__=='__main__':unittest.main()
