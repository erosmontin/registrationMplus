"""One SVF comparison against the frozen B-spline run, on identical physical samples."""
import argparse
import hashlib
import json
import resource
import time
from pathlib import Path
import mplus
from flow_phantom import fixture, config, measures


def main():
    p=argparse.ArgumentParser();p.add_argument('--reference',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    reference=json.loads(Path(a.reference).read_text())
    assert reference['script_sha256']==hashlib.sha256(Path(__file__).with_name('flow_phantom.py').read_bytes()).hexdigest()
    fixed,moving=fixture();c=config();c['stages'][0]['transform']='svf'
    c['stages'][0]['svf']={'squaring_steps':6,'padding_mm':4,'minimum_jacobian':1e-6,'inverse_tolerance_mm':.1}
    stage=mplus.resolve_config(c)['stages'][0].copy();stage.pop('svf');stage.update(name='bspline',transform='bspline')
    assert stage==reference['config']['stages'][0], 'shared settings changed'
    start=time.perf_counter();r=mplus.register(fixed,moving,c);seconds=time.perf_counter()-start
    out={'config':r.config,'reports':r.reports,'pair_report':r.pair_report,'seconds':seconds,
         'peak_process_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
         'measurements':measures(r),'reference_sha256':hashlib.sha256(Path(a.reference).read_bytes()).hexdigest(),
         'native_sha256':hashlib.sha256(Path(mplus._mplus.__file__).read_bytes()).hexdigest(),
         'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'domain':'24^3 off-lattice points in [-11.5,11.5]^3 mm','acceptance':{}}
    for direction in ('forward','backward'):
        q=out['measurements'][direction]
        out['acceptance'][direction]=(q['fold_fraction']==0 and q['mapping_mean_mm']<q['identity_mapping_mean_mm'] and q['mean_motion_mm']>.05)
    out['comparison_to_bspline']={d:{key:out['measurements'][d][key]-reference['measurements'][d][key] for key in ('mapping_mean_mm','round_trip_rms_mm')} for d in ('forward','backward')}
    out['comparison_to_bspline']['wall_seconds_difference']=seconds-reference['seconds']
    r.transform.write(str(Path(a.output).with_suffix('.forward.h5')));r.inverse_transform.write(str(Path(a.output).with_suffix('.inverse.h5')))
    Path(a.output).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out['measurements'],indent=2));print(out['acceptance'])
    if not all(out['acceptance'].values()):raise SystemExit('SVF phantom gate failed')
if __name__=='__main__':main()
