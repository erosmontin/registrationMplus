from _optional import current_pyable
"""Short configuration and combined native-objective checks, one small phantom."""
import unittest
import numpy as np
import mplus

class PhysicalMetrics(unittest.TestCase):
    @unittest.skipUnless(current_pyable(), "matching optional Pyable integration unavailable")
    def test_balanced_native_optimizer_through_pyable(self):
        from pyable import Imaginable
        z,y,x=np.mgrid[-1:1:8j,-1:1:8j,-1:1:8j]
        f=mplus.Image(np.exp(-3*(x*x+2*y*y+z*z)).astype('float32'),(2,)*3,(-7,)*3)
        c={'threads':1,'backend':'cpu','stages':[{'transform':'bspline',
           'grid':{'geometry':'exact_spacing','spacing_mm':12,'border_knots':1},
           'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1},
                     'huber':{'weight':.5,'sampling':1},'weight_mode':'consistent',
                     'derivative_mode':mplus.DerivativeComposition.WEIGHTED_SUM,
                     'balancing':{'enabled':True},'diagnostics':True},
           'optimizer':{'type':'lbfgs','iterations':1,'evaluations':3},
           'regularization':{'bending':.01}}]}
        resolved=mplus.resolve_config(c)
        self.assertEqual(resolved['stages'][0]['metric']['derivative_mode'],'weighted_sum')
        _,_,r=Imaginable(image=f.to_sitk()).registerTo(Imaginable(image=f.to_sitk()),backend='mplus',config=c,return_result=True)
        self.assertTrue(np.isfinite(r.reports[0]['value']))
        report=r.reports[0]['composition']
        self.assertTrue(report['balancing_enabled'])
        self.assertEqual(report['weights']['huber']['fixed_factor'],1)
        self.assertTrue(any(not x['defined'] and x['cosine'] is None for x in report['pairwise_gradient_cosines'].values()))

    @unittest.skipUnless(current_pyable(), "matching optional Pyable integration unavailable")
    def test_native_and_pyable(self):
        from pyable import Imaginable
        z,y,x=np.mgrid[-1:1:16j,-1:1:16j,-1:1:16j]
        f=mplus.Image(np.exp(-3*(x*x+2*y*y+z*z)).astype('float32'),(2,)*3,(-15,)*3)
        metric={'mi':{'weight':0},'weight_mode':'consistent','diagnostics':True}
        for kind in ('huber','charbonnier','lncc','mind','landmark'):
            term={'weight':.2,'sampling':.125}
            if kind=='landmark':term.update(fixed_points_mm=[[0,0,0]],moving_points_mm=[[0,0,0]])
            metric[kind]=term
        c={'threads':1,'backend':'hybrid','stages':[{'transform':'bspline',
           'grid':{'geometry':'exact_spacing','spacing_mm':12,'border_knots':1},
           'metric':metric,'optimizer':{'iterations':1,'evaluations':3},
           'regularization':{'bending':.01}}]}
        resolved=mplus.resolve_config(c)
        self.assertEqual(mplus.resolve_config(resolved)['stages'],resolved['stages'])
        _,_,r=Imaginable(image=f.to_sitk()).registerTo(Imaginable(image=f.to_sitk()),backend='mplus',config=c,return_result=True)
        self.assertTrue(np.isfinite(r.reports[0]['value']))
        for kind in metric:
            if kind in ('mi','weight_mode','diagnostics'):continue
            self.assertIn('CPU '+kind,r.reports[0]['execution'])
        bad={'stages':[{'transform':'bspline','metric':{'lncc':{'weight':1,'step_mm':0}}}]}
        with self.assertRaises(Exception):mplus.resolve_config(bad)

if __name__=='__main__':unittest.main()
