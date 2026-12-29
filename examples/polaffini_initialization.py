#!/usr/bin/env python3
"""Validate an optional Polaffini full export and prepare native replay; no registration."""
import argparse
import json
from pathlib import Path
import SimpleITK as sitk
import mplus
from mplus.external import load_polaffini_displacement


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--displacement',type=Path,required=True,help='Polaffini -ot complete map; never -otp velocity')
    p.add_argument('--fixed',type=Path,required=True);p.add_argument('--moving',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True,help='New output directory; existing files are preserved')
    p.add_argument('--fit-grid-mm',type=float);p.add_argument('--fit-tolerance-mm',type=float)
    a=p.parse_args()
    if a.out.exists():p.error('Choose a new output directory')
    if (a.fit_grid_mm is None)!=(a.fit_tolerance_mm is None):p.error('Fitting needs explicit grid and maximum sampled error in mm')
    fixed=sitk.ReadImage(str(a.fixed))
    transform,report=load_polaffini_displacement(a.displacement,fixed,representation='full_displacement',
        point_direction='fixed_to_moving',coordinates='LPS',units='mm')
    initializer='residual'
    if a.fit_grid_mm is not None:
        transform,report['spline_fit']=mplus.regrid_transform(transform,fixed,grid_mm=a.fit_grid_mm,tolerance_mm=a.fit_tolerance_mm)
        initializer='refine'
    config={'inputs':{'fixed':str(a.fixed.resolve()),'moving':str(a.moving.resolve()),
        'initial_transform':str(a.out.resolve()/'initial.h5')},
        'outputs':{'transform':str(a.out.resolve()/'final.h5'),'image':str(a.out.resolve()/'registered.nii.gz')},
        'registration':{'deformation_quality':{'enabled':True,'reject':True,'rollback':True,
            'minimum_jacobian':.1,'maximum_fold_fraction':0}},
        'stages':[{'transform':'bspline','initializer':initializer,
            'grid':{'geometry':'exact_spacing','spacing_mm':a.fit_grid_mm or 30,'border_knots':1}}]}
    # Validate through the normal resolver. No optimizer is run here.
    config=mplus.resolve_config(config)
    a.out.mkdir(parents=True);transform.write(str(a.out/'initial.h5'))
    (a.out/'import_report.json').write_text(json.dumps(report,indent=2)+'\n')
    (a.out/'config.json').write_text(json.dumps(config,indent=2)+'\n')
    print('Prepared native config:',a.out/'config.json')


if __name__=='__main__':main()
