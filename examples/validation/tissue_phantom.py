"""One bounded 24^3 phantom: rigid bone core and smoothly deforming surroundings.

Run with the able Python and PYTHONPATH=build-itk5/python. No patient inputs.
Writes JSON measurements; all thresholds/configuration are fixed before execution.
"""
import argparse
import hashlib
import json
import platform
import resource
import time
from pathlib import Path

import numpy as np
import mplus


def truth(p):
    r = np.linalg.norm(p, axis=-1)
    t = np.clip((r - 6) / 9, 0, 1)
    blend = t*t*(3-2*t)
    angle = .10
    rotation = np.array([[np.cos(angle), -np.sin(angle), 0],
                         [np.sin(angle), np.cos(angle), 0], [0, 0, 1]])
    rigid = p @ rotation.T + [1.2, -.7, .4]
    soft = np.stack([1.4*np.sin(p[..., 1]/9), .8*np.sin(p[..., 2]/8),
                     .6*np.sin(p[..., 0]/10)], axis=-1)
    return rigid + blend[..., None]*soft


def intensity(p):
    x, y, z = p[..., 0], p[..., 1], p[..., 2]
    r = np.sqrt((x/7)**2 + (y/5.5)**2 + (z/5)**2)
    bone = 1/(1+np.exp(np.clip(12*(r-1), -60, 60)))
    soft = .5*np.exp(-((x-10)**2/50+(y+5)**2/90+z*z/100))
    soft += .35*np.exp(-((x+9)**2/90+(y-8)**2/60+(z-3)**2/80))
    return bone*(1+.12*np.sin(x)+.08*np.cos(y*1.3)) + soft


def quality(transform, p, bone):
    mapped = transform.transform_points(p)
    error = np.linalg.norm(mapped-truth(p), axis=1)
    h = .05
    columns = []
    for a in range(3):
        v = np.eye(3)[a]*h
        columns.append((transform.transform_points(p+v)-transform.transform_points(p-v))/(2*h))
    jac = np.stack(columns, axis=-1)
    det = np.linalg.det(jac)
    strain = np.sum((np.swapaxes(jac, -1, -2)@jac-np.eye(3))**2, axis=(-1, -2))/4
    hessian_norm = np.zeros(len(p))
    for a in range(3):
        va = np.eye(3)[a]*h
        for b in range(3):
            vb = np.eye(3)[b]*h
            dd = (transform.transform_points(p+va+vb)-transform.transform_points(p+va-vb)
                  -transform.transform_points(p-va+vb)+transform.transform_points(p-va-vb))/(4*h*h)
            hessian_norm += np.sum(dd*dd, axis=1)
    return dict(mapping_mean_mm=float(error.mean()), mapping_p95_mm=float(np.quantile(error,.95)),
                bone_mapping_mean_mm=float(error[bone].mean()), soft_mapping_mean_mm=float(error[~bone].mean()),
                bone_strain_mean=float(strain[bone].mean()), bending_mean_mm_minus2=float(hessian_norm.mean()),
                bone_motion_mean_mm=float(np.linalg.norm(mapped[bone]-p[bone],axis=1).mean()),
                jacobian_min=float(det.min()), jacobian_max=float(det.max()),
                jacobian_mean=float(det.mean()), folding_fraction=float(np.mean(det<=0)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    n, spacing = 24, 2.
    origin = (-23.,)*3
    z,y,x = np.meshgrid(*[np.arange(n)*spacing-23]*3,indexing='ij')
    p = np.stack([x,y,z],axis=-1)
    fixed = mplus.Image(intensity(truth(p)).astype(np.float32), (spacing,)*3, origin)
    moving = mplus.Image(intensity(p).astype(np.float32), (spacing,)*3, origin)
    labels = mplus.Image(np.where(np.linalg.norm(p,axis=-1)<=6,1,2).astype(np.int16), (spacing,)*3, origin)
    weights = mplus.Image(np.ones((n,)*3,np.float32), (spacing,)*3, origin)
    # Dense validation in the central 32 mm cube, independent of 4 mm quadrature.
    vz,vy,vx = np.meshgrid(*[np.arange(-15.5,16,1.)]*3,indexing='ij')
    vp = np.stack([vx,vy,vz],axis=-1).reshape(-1,3)
    bone = np.linalg.norm(vp,axis=1)<5
    config = {'threads':1,'seed':42,'stages':[{
        'transform':'bspline','grid':{'spacing_mm':8,'border_knots':1,'geometry':'exact_spacing'},
        'levels':[{'shrink':1,'smoothing_mm':0}],
        'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},
        'optimizer':{'iterations':60,'evaluations':100,'projected_gradient_tolerance':1e-7,
                     'cost_convergence_factor':1e5}}]}
    measurements = {'fixture':'24^3, 2 mm; rigid r<=6 mm; smooth deformable shell',
                    'validation':'32^3 independent physical points; bone r<5 mm; FD h=.05 mm',
                    'python':platform.python_version(),'numpy':np.__version__,'mplus':mplus.__version__,
                    'native_module_sha256':hashlib.sha256(Path(mplus._mplus.__file__).read_bytes()).hexdigest(),
                    'input_sha256':{name:hashlib.sha256(img.array.tobytes()).hexdigest()
                                    for name,img in [('fixed',fixed),('moving',moving),('labels',labels),('weights',weights)]},
                    'results':{}}
    for enabled in [False,True]:
        c = json.loads(json.dumps(config))
        if enabled:
            c['stages'][0]['regularization'] = {
                'bending':1.,'rigidity':1.,'sample_spacing_mm':4.,
                'label_weights':{'1':{'bending':20.,'rigidity':20.},
                                 '2':{'bending':.02,'rigidity':.02}}}
        start=time.perf_counter()
        result=mplus.register(fixed,moving,c,regularization_labels=labels,regularization_weights=weights)
        elapsed=time.perf_counter()-start
        metrics=quality(result.transform,vp,bone)
        metrics.update(wall_seconds=elapsed,reports=result.reports,config=result.config,
                       process_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        measurements['results']['tissue' if enabled else 'disabled']=metrics
    a,b=measurements['results']['disabled'],measurements['results']['tissue']
    measurements['acceptance'] = {
        'bone_shape_improves': b['bone_strain_mean'] < a['bone_strain_mean'],
        'bone_moves':b['bone_motion_mean_mm']>.2,
        'mapping_not_materially_degraded':b['mapping_mean_mm']<a['mapping_mean_mm']+.5,
        'no_folds_on_validation_domain':b['folding_fraction']==0,
        'accepted_nonzero_step':all(r['bone_motion_mean_mm']>.2 and r['reports'][0]['iterations']>0
                                    for r in (a,b))}
    measurements['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    Path(args.output).write_text(json.dumps(measurements,indent=2)+'\n')
    print(json.dumps({k:{m:v for m,v in r.items() if m not in ('reports','config')}
                      for k,r in measurements['results'].items()},indent=2))
    print(measurements['acceptance'])
    if not all(measurements['acceptance'].values()): raise SystemExit(1)

if __name__=='__main__': main()
