#!/usr/bin/env python3
"""Original-resolution Dixon registration through optional Pyable Mplus backend.

No resampling/preprocessing outside the explicitly supplied registration plan.
Use --preflight to inspect headers and resolve JSON without registration.
"""
import argparse
import json
from pathlib import Path
import resource
import time


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fixed',type=Path,required=True);p.add_argument('--moving',type=Path,required=True)
    p.add_argument('--config',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--preflight',action='store_true')
    a=p.parse_args()
    import SimpleITK as sitk
    import mplus
    from pyable.imaginable import Imaginable
    config=mplus.resolve_config(a.config)
    headers={}
    for key,path in [('fixed',a.fixed),('moving',a.moving)]:
        r=sitk.ImageFileReader();r.SetFileName(str(path));r.ReadImageInformation()
        if r.GetDimension()!=3 or r.GetNumberOfComponents()!=1:raise ValueError('Require scalar 3D Dixon images')
        headers[key]={'path':str(path.resolve()),'size':r.GetSize(),'spacing':r.GetSpacing(),
                      'origin':r.GetOrigin(),'direction':r.GetDirection()}
    if a.preflight:
        print(json.dumps({'mode':'preflight; registration not executed','inputs':headers,'config':config},indent=2))
        return
    a.out.mkdir(parents=True,exist_ok=False)
    fixed=sitk.ReadImage(str(a.fixed),sitk.sitkFloat32);moving=sitk.ReadImage(str(a.moving),sitk.sitkFloat32)
    start=time.monotonic()
    registered, transform, result=Imaginable(image=moving).registerTo(
        Imaginable(image=fixed),backend='mplus',config=config,return_result=True)
    seconds=time.monotonic()-start
    sitk.WriteImage(registered.getImage(),str(a.out/'registered.nii.gz'))
    sitk.WriteTransform(transform,str(a.out/'forward.h5'))
    sitk.WriteImage(mplus.jacobian_determinants(result.transform,fixed).to_sitk(),str(a.out/'jacobian.nii.gz'))
    for name,tx in [('backward',result.backward_transform),('inverse',result.inverse_transform)]:
        if tx is not None:tx.write(str(a.out/(name+'.h5')))
    for name,field in [('velocity',result.velocity_field),('backward_velocity',result.backward_velocity_field)]:
        if field is not None:sitk.WriteImage(field.to_sitk(),str(a.out/(name+'.nii.gz')))
    reverse=result.backward_transform if result.backward_transform is not None else result.inverse_transform
    if reverse is not None:
        for name,outer,inner,ref in [('fixed',result.transform,reverse,fixed),('moving',reverse,result.transform,moving)]:
            sitk.WriteImage(mplus.round_trip_errors(outer,inner,ref).to_sitk(),str(a.out/('round_trip_'+name+'_mm.nii.gz')))
    (a.out/'resolved.json').write_text(json.dumps(result.config,indent=2)+'\n')
    (a.out/'result.json').write_text(json.dumps({'registration_seconds':seconds,
        'process_peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
        'inputs':headers,'reports':result.reports,'fits':result.fits,'pair_report':result.pair_report,
        'inverse_consistency':'available in round-trip maps' if reverse is not None else 'unavailable: forward-only plan',
        'note':'Optimizer reports retain budget caps; a produced transform is not convergence.'},indent=2)+'\n')


if __name__=='__main__':main()
