from _optional import current_pyable
"""One tiny phantom, independent secondary geometry and shared transforms."""
import copy
import unittest
import numpy as np
import mplus

class Channels(unittest.TestCase):
    @unittest.skipUnless(current_pyable(), "matching optional Pyable integration unavailable")
    def test_pyable_arrays(self):
        from pyable import Imaginable
        z,y,x=np.mgrid[-1:1:16j,-1:1:16j,-1:1:16j]
        values=np.exp(-3*(x*x+2*y*y+z*z)).astype('float32')
        f=mplus.Image(values,(2,)*3,(-15,)*3)
        secondary=mplus.Image(values,(1.5,)*3,(-11.25,)*3)
        mask=mplus.Image((values>.1).astype('float32'),secondary.spacing,secondary.origin)
        weights=mplus.Image(np.ascontiguousarray(.5+values),secondary.spacing,secondary.origin)
        channel={'name':'T2','fixed':Imaginable(image=secondary.to_sitk()),'moving':secondary,'fixed_mask':mask,'moving_mask':mask,
                 'spatial_weights':weights,'weight':.5,'metric':{'mi':{'weight':0},'huber':{'weight':1,'delta':.1}}}
        stage={'transform':'bspline','grid':{'geometry':'exact_spacing','spacing_mm':12,'border_knots':1},
               'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},'optimizer':{'iterations':1,'evaluations':3}}
        c={'backend':'hybrid','threads':1,'stages':[stage]}
        _,_,r=Imaginable(image=f.to_sitk()).registerTo(Imaginable(image=f.to_sitk()),backend='mplus',config=c,channels=[channel],return_result=True)
        self.assertIn('channel T2: ',r.reports[0]['execution'])
        self.assertIn('CPU huber',r.reports[0]['execution'])
        self.assertEqual(len(r.pair_report['channel_provenance']),5)
        self.assertEqual(r.config['channels'][0]['name'],'T2')
        self.assertEqual(mplus.resolve_config(r.config)['channels'],r.config['channels'])
        bad=copy.copy(channel);bad['metric']={'mi':{'weight':1}}
        with self.assertRaisesRegex(Exception,'spatial channel contributions'):
            mplus.register(f,f,c,channels=[bad])
        consistent=copy.deepcopy(c);consistent['stages'][0]['metric']['weight_mode']='consistent'
        mismatched=copy.copy(channel);mismatched['metric']={'mi':{'weight':0},'huber':{'weight':1,'derivative':.5}}
        with self.assertRaisesRegex(Exception,'matching'):
            mplus.register(f,f,consistent,channels=[mismatched])
        symmetric=copy.deepcopy(c);symmetric['registration']={'symmetric':True}
        with self.assertRaisesRegex(Exception,'backward_weights'):
            mplus.register(f,f,symmetric,channels=[channel])

if __name__=='__main__':unittest.main()
