"""One common 16^3 invertible phantom for milestone 10. No tuning or patients."""
import argparse
import hashlib
import json
import time
from pathlib import Path
import numpy as np
import mplus


def flow(p,sign=1):
    k=np.pi/15
    return 2/k*np.arctan(np.exp(sign*np.array([.8,-.5,.35])*k)*np.tan(k*p/2))


def intensity(p):
    x,y,z=p[...,0],p[...,1],p[...,2]
    e=(x/18)**2+(y/12)**2+(z/9)**2
    b=(x-9)**2+(y+6)**2+(z-4)**2
    return (100/(1+np.exp((e-1)*12))+80*np.exp(-b/50)+.6*x+.3*y)/180


def fixture():
    z,y,x=np.meshgrid(*[np.linspace(-15,15,16)]*3,indexing='ij')
    p=np.stack([x,y,z],-1)
    return (mplus.Image(intensity(flow(p)).astype('float32'),(2,)*3,(-15,)*3),
            mplus.Image(intensity(p).astype('float32'),(2,)*3,(-15,)*3))


def config():
    return {'threads':1,'seed':42,'registration':{'bidirectional':True},'stages':[{
        'transform':'bspline','grid':{'geometry':'exact_spacing','spacing_mm':12,'border_knots':1},
        'levels':[{'shrink':1,'smoothing_mm':0}],
        'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1},'overlap_padding_mm':2},
        'regularization':{'bending':.05,'rigidity':.01,'sample_spacing_mm':4},
        'optimizer':{'iterations':40,'evaluations':80,'cost_convergence_factor':1e5,'projected_gradient_tolerance':1e-7}}]}


def measures(result):
    # Common off-lattice central cube, retained for B-spline and SVF comparison.
    z,y,x=np.meshgrid(*[np.arange(-11.5,12,1.)]*3,indexing='ij')
    p=np.stack([x,y,z],-1).reshape(-1,3)
    out={}
    for name,t,sign in [('forward',result.transform,1),('backward',result.backward_transform,-1)]:
        if t is None:continue
        e=np.linalg.norm(t.transform_points(p)-flow(p,sign),axis=1)
        h=.05
        j=np.stack([(t.transform_points(p+np.eye(3)[a]*h)-t.transform_points(p-np.eye(3)[a]*h))/(2*h) for a in range(3)],-1)
        det=np.linalg.det(j)
        reverse=result.backward_transform if sign==1 else result.transform
        roundtrip=np.linalg.norm(reverse.transform_points(t.transform_points(p))-p,axis=1)
        out[name]={'identity_mapping_mean_mm':float(np.linalg.norm(p-flow(p,sign),axis=1).mean()),
            'mean_motion_mm':float(np.linalg.norm(t.transform_points(p)-p,axis=1).mean()),'mapping_mean_mm':float(e.mean()),'mapping_p95_mm':float(np.quantile(e,.95)),
            'jacobian_min':float(det.min()),'jacobian_max':float(det.max()),'fold_fraction':float(np.mean(det<=0)),
            'round_trip_rms_mm':float(np.sqrt(np.mean(roundtrip**2))),'round_trip_max_mm':float(roundtrip.max())}
    return out


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args()
    f,m=fixture();c=config();start=time.perf_counter();result=mplus.register(f,m,c);seconds=time.perf_counter()-start
    out={'config':result.config,'reports':result.reports,'pair_report':result.pair_report,
         'measurements':measures(result),'seconds':seconds,'domain':'24^3 off-lattice points in [-11.5,11.5]^3 mm',
         'native_sha256':hashlib.sha256(Path(mplus._mplus.__file__).read_bytes()).hexdigest()}
    out['acceptance']={}
    for direction in ('forward','backward'):
        d=out['measurements'][direction]
        out['acceptance'][direction]=(d['fold_fraction']==0 and d['mapping_mean_mm']<d['identity_mapping_mean_mm'] and d['mean_motion_mm']>.05)
    out['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result.transform.write(str(Path(args.output).with_suffix('.forward.tfm')))
    result.backward_transform.write(str(Path(args.output).with_suffix('.backward.tfm')))
    Path(args.output).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out['measurements'],indent=2))
    if not all(out['acceptance'].values()):raise SystemExit('phantom quality gate failed')
if __name__=='__main__':main()
