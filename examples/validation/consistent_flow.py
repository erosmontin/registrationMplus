"""One symmetric run on the frozen milestone 10 flow fixture; no parameter search."""
import argparse
import hashlib
import json
import time
from pathlib import Path
import mplus
from flow_phantom import fixture, config, measures


def main():
    p=argparse.ArgumentParser();p.add_argument('--reference',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    reference=json.loads(Path(a.reference).read_text())
    assert reference['script_sha256']==hashlib.sha256(Path(__file__).with_name('flow_phantom.py').read_bytes()).hexdigest()
    fixed,moving=fixture();c=config();c['registration'].update(symmetric=True,inverse_consistency_weight=.1,consistency_spacing_mm=4)
    assert mplus.resolve_config(c)['stages']==reference['config']['stages'], 'comparison stage settings changed'
    start=time.perf_counter();r=mplus.register(fixed,moving,c);seconds=time.perf_counter()-start
    out={'config':r.config,'reports':r.reports,'pair_report':r.pair_report,'seconds':seconds,
         'measurements':measures(r),'reference_sha256':hashlib.sha256(Path(a.reference).read_bytes()).hexdigest(),
         'native_sha256':hashlib.sha256(Path(mplus._mplus.__file__).read_bytes()).hexdigest(),
         'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'acceptance':{}}
    for direction in ('forward','backward'):
        q=out['measurements'][direction];old=reference['measurements'][direction]
        out['acceptance'][direction]=(q['round_trip_rms_mm']<.8*old['round_trip_rms_mm'] and q['fold_fraction']==0
             and q['mapping_mean_mm']<q['identity_mapping_mean_mm'] and q['mean_motion_mm']>.05)
    Path(a.output).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out['measurements'],indent=2));print(out['acceptance'])
    if not all(out['acceptance'].values()):raise SystemExit('symmetric phantom gate failed')
if __name__=='__main__':main()
