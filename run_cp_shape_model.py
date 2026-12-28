#!/usr/bin/env python3
"""Prepare an owner-run control/patient hip shape comparison; default never fits.

One prespecified session per person, separate bone/side models, native ROI fields,
external-atlas rigid alignment, training-fold PCA and participant-level tests.
"""
import argparse
import csv
import html
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import socket
import subprocess
import sys
import time

from cp_shape_model import BONES, save, sha

ROOT = Path(__file__).resolve().parent


def inventory(data_root, metadata=None):
    subjects = sorted(p.name for p in Path(data_root).iterdir() if p.is_dir() and re.fullmatch(r'C-\d+|P\d+-\d+', p.name))
    if not subjects:
        raise ValueError('No C-<id> or P<id>-<session> directories found')
    if metadata:
        with Path(metadata).open(newline='') as stream:
            rows = list(csv.DictReader(stream))
        if not rows or not {'subject', 'person_id', 'group', 'selected'} <= rows[0].keys():
            raise ValueError('Metadata needs subject, person_id, group (C/P), selected (true/false) columns')
        if len({r['subject'] for r in rows}) != len(rows) or set(r['subject'] for r in rows) - set(subjects):
            raise ValueError('Duplicate/unknown metadata subjects')
        for row in rows:
            if row['selected'].lower() not in ('true', 'false'):
                raise ValueError('selected must be true or false')
            row['selected'] = row['selected'].lower() == 'true'
    else:
        rows = [{'subject': s, 'person_id': s if s.startswith('C-') else s.split('-')[0],
                 'group': 'C' if s.startswith('C-') else 'P', 'selected': False,
                 'age': '', 'sex': '', 'scanner': ''} for s in subjects]
        for row in rows:
            # Owner confirmed that exactly -1 is pretreatment. Never substitute -2+.
            row['selected'] = row['group'] == 'C' or row['subject'].endswith('-1')
            row['selection_reason'] = ('Control scan' if row['group'] == 'C' else
                'Pretreatment -1 scan' if row['selected'] else
                'Excluded: only -1 pretreatment patient scans are eligible')
    groups, selected = {}, set()
    for row in rows:
        if row['group'] not in ('C', 'P') or not row['person_id'].strip():
            raise ValueError('Each participant needs a nonempty ID and C/P group')
        if row['person_id'] in groups and groups[row['person_id']] != row['group']:
            raise ValueError('One person cannot belong to both groups')
        groups[row['person_id']] = row['group']
        if row['selected']:
            if row['group'] == 'P' and not re.fullmatch(r'P\d+-1', row['subject']):
                raise ValueError('Only -1 pretreatment patient scans may be selected: '+row['subject'])
            if row['person_id'] in selected:
                raise ValueError('Select exactly one session per included person; repeated visits are not independent observations')
            selected.add(row['person_id'])
    if not selected:
        raise ValueError('No selected participants')
    return rows


def _write_csv(path, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader(); writer.writerows(rows)


def prepare(args):
    import numpy as np
    if args.out.exists():
        raise ValueError('Use a new --out; existing frozen runs resume via their run.py')
    if not args.python.is_file():
        raise ValueError('--python must be an existing Python executable')
    if Path(args.roi_relative).is_absolute() or '..' in Path(args.roi_relative).parts:
        raise ValueError('--roi-relative must stay within each session directory')
    rows = inventory(args.data_root, args.metadata)
    out = args.out.absolute()
    settings = {'bones': args.bones, 'sides': args.sides, 'spacing_mm': args.spacing_mm,
        'radius_mm': args.joint_radius_mm, 'band_mm': args.distance_band_mm, 'points': args.points,
        'icp_iterations': args.icp_iterations, 'maximum_rms_mm': args.maximum_rms_mm,
        'maximum_hd95_mm': args.maximum_hd95_mm, 'maximum_rotation_degrees': args.maximum_rotation_degrees,
        'components': args.components, 'folds': args.folds, 'permutations': args.permutations,
        'bootstraps': args.bootstraps, 'seed': args.seed,
        'worker_seconds': args.worker_seconds, 'analysis_seconds': args.analysis_seconds}
    if not (0 < args.spacing_mm <= args.joint_radius_mm and 0 < args.distance_band_mm < args.joint_radius_mm):
        raise ValueError('Need positive spacing <= radius and 0 < distance band < radius')
    if any(not np.isfinite(value) for value in (args.spacing_mm, args.joint_radius_mm, args.distance_band_mm,
            args.maximum_rms_mm, args.maximum_hd95_mm, args.maximum_rotation_degrees)):
        raise ValueError('All distances and angles must be finite')
    if (int(np.ceil(2*args.joint_radius_mm/args.spacing_mm))+1)**3 > 2000000:
        raise ValueError('Analysis grid exceeds two million voxels; increase spacing/reduce radius')
    if not (32 <= args.points <= 10000 and 1 <= args.icp_iterations <= 200 and 1 <= args.components <= 20 and
            2 <= args.folds <= 10 and 0 <= args.permutations <= 9999 and 0 <= args.bootstraps <= 10000 and
            0 <= args.seed < 2**32 and
            args.maximum_rms_mm > 0 and args.maximum_hd95_mm > 0 and 0 < args.maximum_rotation_degrees <= 180 and
            args.worker_seconds > 0 and args.analysis_seconds > 0):
        raise ValueError('Invalid bounded points/iterations/components/folds/permutation/bootstrap/QC/deadline setting')
    atlas = {side: str(getattr(args, 'atlas_'+side.lower()).absolute()) for side in args.sides}
    if not all(Path(p).is_file() for p in atlas.values()):
        raise ValueError('Missing external atlas side ROI')
    selected = [row for row in rows if row['selected']]
    out.mkdir(parents=True)
    jobs = []
    for row in selected:
        roi = args.data_root / row['subject'] / args.roi_relative
        job = {**row, 'roi': str(roi.absolute()), 'blocked': '' if roi.is_file() else 'Missing original ROI file'}
        if roi.is_file():
            stat = roi.stat(); job['input_stat'] = [stat.st_size, stat.st_mtime_ns]
            job['roi_sha256'] = sha(roi)
            after = roi.stat()
            if [after.st_size, after.st_mtime_ns] != job['input_stat']:
                raise ValueError('ROI changed during study preparation: '+str(roi))
        jobs.append(job)
    _write_csv(out/'participants.csv', rows)
    for name in ('run_cp_shape_model.py', 'cp_shape_model.py'):
        shutil.copy2(ROOT/name, out/('run.py' if name.startswith('run_') else name))
    fingerprints = {str(p): sha(p) for p in (out/'run.py', out/'cp_shape_model.py', out/'participants.csv')}
    fingerprints.update({p: sha(p) for p in atlas.values()})
    if args.metadata:
        fingerprints[str(args.metadata.absolute())] = sha(args.metadata)
    packages = {name: importlib.metadata.version(name) for name in
                ('numpy', 'scipy', 'SimpleITK', 'scikit-learn', 'scikit-image', 'matplotlib', 'vtk', 'threadpoolctl')}
    manifest = {'schema': 'mplus.cp_shape_study.v1', 'settings': settings, 'jobs': jobs,
        'atlas': atlas, 'sha256': fingerprints, 'python': str(args.python.absolute()),
        'environment': {'hostname': socket.gethostname(), 'platform': platform.platform(),
                        'packages': packages, 'python': sys.version},
        'identity_mapping': 'user_metadata' if args.metadata else (
            'C folder IDs / P prefix before hyphen; repeated-scan grouping confirmed by owner'
            if args.identity_confirmed else 'inferred C folder IDs / P prefix before hyphen; verify before scientific interpretation'),
        'identity_mapping_confirmed': bool(args.identity_confirmed),
        'session_selection': 'One scan per person; patients use only -1 (pretreatment, confirmed by owner); no substitute if -1 is absent',
        'labels': BONES, 'covariate_adjustment': 'none; age/sex/scanner columns retained for review only',
        'scope': 'Research association of native near-joint bone shape/size with C/P cohort labels; no clinical diagnosis'}
    save(out/'manifest.json', manifest)
    (out/'manifest.sha256').write_text(sha(out/'manifest.json')+'\n')
    save(out/'status.json', {'state': 'prepared', 'jobs': {j['subject']: {'state': 'blocked' if j['blocked'] else 'pending',
          'reason': j['blocked']} for j in jobs}})
    _report(out, manifest, {}, [])
    print(f'Prepared {len(jobs)} selected people: {sum(j["group"]=="C" for j in jobs)} C / {sum(j["group"]=="P" for j in jobs)} P; {len(rows)-len(jobs)} other sessions not selected. No model fitted.')
    print('Owner command:\n'+manifest['python']+' '+str(out/'run.py')+' --execute')
    return out


def load_manifest(root):
    if sha(root/'manifest.json') != (root/'manifest.sha256').read_text().strip():
        raise RuntimeError('Frozen manifest seal differs')
    manifest = json.loads((root/'manifest.json').read_text())
    for name, digest in manifest['sha256'].items():
        if not Path(name).is_file() or sha(name) != digest:
            raise RuntimeError('Frozen source/atlas/metadata changed: '+name)
    for name, version in manifest['environment']['packages'].items():
        if importlib.metadata.version(name) != version:
            raise RuntimeError('Python package version changed: '+name+'; prepare a new study')
    return manifest


def _reference(root, side, bone):
    import numpy as np
    with np.load(root/'references'/(side+'_'+bone+'.npz'), allow_pickle=False) as arrays:
        return {key: arrays[key].copy() for key in arrays.files}


def _complete(folder, inputs, extra=()):
    artifacts = {str(p): sha(p) for p in folder.rglob('*') if p.is_file() and p.name != 'completed.json'}
    artifacts.update({str(path): sha(path) for path in extra})
    save(folder/'completed.json', {'inputs': inputs, 'artifacts': artifacts})


def verify_completed(folder, inputs):
    completed = json.loads((folder/'completed.json').read_text())
    if completed['inputs'] != inputs:
        raise RuntimeError('Completed input provenance changed: '+str(folder))
    for name, digest in completed['artifacts'].items():
        if not Path(name).is_file() or sha(name) != digest:
            raise RuntimeError('Completed output changed: '+name)


def worker(root, subject):
    import numpy as np
    import SimpleITK as sitk
    from cp_shape_model import side_image, boundary_points, joint_centre, extract_shape
    manifest = load_manifest(root)
    settings = manifest['settings']
    job = next(j for j in manifest['jobs'] if j['subject'] == subject)
    folder = root/'subjects'/subject
    folder.mkdir(parents=True, exist_ok=False)
    path = Path(job['roi'])
    digest = sha(path)
    if digest != job['roi_sha256']:
        raise RuntimeError('Original ROI bytes changed since preparation')
    inputs = {str(path): digest, 'references': sha(root/'references/completed.json')}
    sitk.ProcessObject.SetGlobalDefaultNumberOfThreads(1)
    image = sitk.ReadImage(str(path))
    array = sitk.GetArrayViewFromImage(image)
    if image.GetDimension() != 3 or image.GetNumberOfComponentsPerPixel() != 1 or not np.issubdtype(array.dtype, np.integer) or array.min() < 0 or array.max() > 2:
        raise ValueError('Original C/P ROI must be a scalar 3D integer label map: 0 background, 1 acetabulum, 2 femur')
    values, qc = {}, []
    for side in settings['sides']:
        try:
            roi = side_image(image, side)
            surfaces = {bone: boundary_points(roi, ids['patient']) for bone, ids in BONES.items()}
            centre, gap = joint_centre(surfaces)
        except Exception as error:
            qc.extend({'model': side+'_'+bone, 'state': 'excluded', 'reason': str(error)} for bone in settings['bones'])
            continue
        for bone in settings['bones']:
            name = side+'_'+bone
            try:
                vector, volume, record = extract_shape(roi, bone, _reference(root, side, bone), settings, surfaces, centre)
                values[name], values[name+'_volume_mm3'] = vector, np.array(volume)
                record.update(model=name, joint_centre_mm=centre.tolist(), joint_gap_mm=gap)
                qc.append(record)
            except Exception as error:
                qc.append({'model': name, 'state': 'excluded', 'reason': str(error)})
    if sha(path) != digest:
        raise RuntimeError('ROI changed during extraction')
    np.savez_compressed(folder/'features.npz', **values)
    save(folder/'qc.json', qc)
    _complete(folder, inputs)


def _templates(root, manifest):
    import numpy as np
    import SimpleITK as sitk
    from cp_shape_model import make_references
    folder = root/'references'
    inputs = {path: manifest['sha256'][path] for path in manifest['atlas'].values()}
    if (folder/'completed.json').is_file():
        verify_completed(folder, inputs); return
    if folder.exists():
        raise RuntimeError('Preserving incomplete reference extraction; use a new study output')
    folder.mkdir()
    for side, path in manifest['atlas'].items():
        atlas = sitk.DICOMOrient(sitk.ReadImage(path), 'LPS')
        for bone, reference in make_references(atlas, manifest['settings']).items():
            if int(reference['feature_mask'].sum()) > 100000:
                raise ValueError('External mask exceeds 100000 features; use coarser spacing/smaller band')
            np.savez_compressed(folder/(side+'_'+bone+'.npz'), **reference)
    _complete(folder, inputs)


def analyze(root):
    import numpy as np
    from cp_shape_model import evaluate_cp, export_model, holm_adjust
    manifest = load_manifest(root)
    settings = manifest['settings']
    _templates(root, manifest)
    seen_rois = {}
    for job in manifest['jobs']:
        folder = root/'subjects'/job['subject']
        if (folder/'completed.json').is_file():
            digest = sha(job['roi'])
            if digest != job['roi_sha256']:
                raise RuntimeError('Original ROI bytes changed since preparation')
            if digest in seen_rois and seen_rois[digest] != job['person_id']:
                raise ValueError('Identical original ROI file assigned to different people; review participant identities')
            seen_rois[digest] = job['person_id']
            verify_completed(folder, {job['roi']: digest, 'references': sha(root/'references/completed.json')})
    models, exclusions = {}, []
    for side in settings['sides']:
        for bone in settings['bones']:
            name = side+'_'+bone
            rows, vectors, volumes = [], [], []
            for job in manifest['jobs']:
                folder = root/'subjects'/job['subject']
                if not (folder/'completed.json').is_file():
                    exclusions.append({'model': name, 'subject': job['subject'], 'group': job['group'], 'reason': 'Extraction unavailable'})
                    continue
                record = next(q for q in json.loads((folder/'qc.json').read_text()) if q['model'] == name)
                if record['state'] != 'included':
                    exclusions.append({'model': name, 'subject': job['subject'], 'group': job['group'], 'reason': record['reason']})
                    continue
                with np.load(folder/'features.npz', allow_pickle=False) as features:
                    vectors.append(features[name]); volumes.append(float(features[name+'_volume_mm3']))
                rows.append(job)
            folder = root/'models'/name
            folder.mkdir(parents=True, exist_ok=False)
            try:
                if not vectors:
                    raise ValueError('No QC-passing shapes')
                x = np.asarray(vectors); labels = np.array([int(j['group']=='P') for j in rows])
                people = [j['person_id'] for j in rows]
                result, estimator = evaluate_cp(x, labels, people, volumes,
                    **{key: settings[key] for key in ('components', 'folds', 'permutations', 'bootstraps', 'seed')})
                result.update(model=name, participants=[{'subject': j['subject'], 'person_id': j['person_id'], 'group': j['group']} for j in rows])
                export_model(folder, x, labels, people, _reference(root, side, bone), result, estimator)
                models[name] = result
            except Exception as error:
                models[name] = {'state': 'unavailable', 'reason': str(error), 'included_rows': len(rows),
                                'controls': sum(j['group']=='C' for j in rows), 'patients': sum(j['group']=='P' for j in rows)}
    tested = [(name, key, record.get(key)) for name, record in models.items()
              for key in ('auc_permutation_p', 'group_difference_permutation_p')] if settings['permutations'] else []
    for (name, key, raw), value in zip(tested, holm_adjust([item[2] if item[2] is not None else 1. for item in tested])):
        if raw is not None:
            models[name][key+'_holm'] = value
    for name, record in models.items():
        save(root/'models'/name/'analysis.json', record)
    save(root/'summary.json', {'state': 'research_analysis_completed', 'models': models, 'exclusions': exclusions,
        'multiplicity': 'Holm adjustment over all planned bone/side AUC and mean-shape permutation tests; unavailable tests enter as p=1',
        'planned_permutation_tests': len(tested),
        'identity_mapping': manifest['identity_mapping'], 'covariate_adjustment': manifest['covariate_adjustment'],
        'clinical_validation': False, 'evidence_of_separation': 'Inspect held-out metrics, uncertainty, adjusted tests and QC; no guaranteed separation'})
    _report(root, manifest, models, exclusions)
    _complete(root/'models', {'references': sha(root/'references/completed.json'),
        **{j['subject']: sha(root/'subjects'/j['subject']/'completed.json') for j in manifest['jobs']
           if (root/'subjects'/j['subject']/'completed.json').is_file()}},
           [root/'summary.json', root/'report.html'])


def _report(root, manifest, models, exclusions):
    rows = ''
    for name, result in models.items():
        held = result.get('held_out', {})
        def score(key):
            if key not in held:
                return ''
            value = f'{held[key]:.3f}'
            interval = (result.get('bootstrap_95') or {}).get(key)
            return value+(f' [{interval[0]:.3f}, {interval[1]:.3f}]' if interval else '')
        values = [name, result['state'], str(result.get('controls', 0))+'/'+str(sum(j['group']=='C' for j in manifest['jobs'])),
                  str(result.get('patients', 0))+'/'+str(sum(j['group']=='P' for j in manifest['jobs'])),
                  score('auc'), score('balanced_accuracy'), result.get('volume_only_held_out', {}).get('auc', ''), result.get('auc_permutation_p_holm', ''),
                  result.get('reason', '')]
        rows += '<tr>'+''.join('<td>'+html.escape(str(value))+'</td>' for value in values)+'</tr>'
        if held:
            rows += '<tr><td colspan="9"><a href="models/'+name+'/analysis.json">Full statistics and folds</a> · <a href="models/'+name+'/scores_and_predictions.csv">Participant predictions</a> · <a href="models/'+name+'/mean_control.ply">Control mean patch</a> · <a href="models/'+name+'/mean_patient.ply">Patient mean patch</a><br><img alt="Mean and mode surfaces" src="models/'+name+'/shape_surfaces.png"><br><img alt="Shape comparison" src="models/'+name+'/comparison.png"></td></tr>'
    exclusions_html = ''.join('<tr>'+''.join('<td>'+html.escape(str(record.get(key, '')))+'</td>' for key in ('model', 'subject', 'group', 'reason'))+'</tr>' for record in exclusions)
    if not models:
        rows = '<tr><td colspan="9">Prepared only. The frozen runner has not fitted a model.</td></tr>'
    template = '''<!doctype html><meta charset="utf-8"><title>C/P bone shape study</title>
<style>body{font:16px system-ui;max-width:1400px;margin:30px auto;padding:20px}td,th{border:1px solid #ddd;padding:8px}table{border-collapse:collapse}img{max-width:100%}p{line-height:1.5}.note{background:#fff3d5;padding:16px}</style>
<h1>Control / patient bone shape comparison</h1>
<p class="note">Research association study. Balanced-class scores are not calibrated disease risks. C/P labels do not establish disease status or a diagnosis. Native ROI shape/size, age, sex, scanner and segmentation can contribute. Covariates are not adjusted. Selected controls: @@CONTROLS@@. Review identity mapping, QC and uncertainty.</p>
<p>Separate femur and acetabulum models per side. Native ROIs → rigid alignment to a fixed pre-existing atlas → clipped signed-distance shape model. This workflow does not learn the atlas from the C/P data; verify its original independence before interpreting validation. No nonrigid normalization or atlas-propagated patient ROIs. One prespecified session per person. PCA and score scaling are fitted inside training folds. Full-cohort PCA plots and mean meshes are descriptive.</p>
<p>@@ENV@@</p><p>@@IDENTITY@@</p><p>@@SESSION@@</p><p>Analysis region: near-joint patch, radius @@RADIUS@@ mm; grid @@SPACING@@ mm; clipped distance band @@BAND@@ mm. Size is retained. Cropped mean/mode PLY surfaces and NIfTI fields are in each model folder; they are not whole-bone reconstructions.</p>
<table><tr><th>Model</th><th>Status</th><th>C included/selected</th><th>P included/selected</th><th>Held-out AUC [95% interval]</th><th>Balanced accuracy [95% interval]</th><th>Volume-only AUC</th><th>AUC permutation p, Holm</th><th>Reason</th></tr>@@ROWS@@</table>
<p>Bootstrap intervals in analysis.json are conditional on held-out predictions. Permutation tests refit training-fold PCA and classification. All planned bone/side AUC and mean-shape tests share Holm correction; unavailable tests enter the family as p=1. A volume-only baseline uses the same participant folds. No settings were selected by the held-out results.</p>
<h2>QC exclusions</h2><table><tr><th>Model</th><th>Session</th><th>Group</th><th>Reason</th></tr>@@EXCLUSIONS@@</table>
<p><a href="participants.csv">Session/participant selection</a> · <a href="manifest.json">Frozen settings and environment</a> · <a href="status.json">Execution status</a> · <a href="summary.json">Summary when completed</a></p>'''
    values = {'ENV': html.escape(manifest['environment']['hostname']+' · '+manifest['python']),
        'IDENTITY': html.escape(manifest['identity_mapping']),
        'SESSION': html.escape(manifest['session_selection']), 'RADIUS': manifest['settings']['radius_mm'],
        'SPACING': manifest['settings']['spacing_mm'], 'BAND': manifest['settings']['band_mm'],
        'ROWS': rows, 'EXCLUSIONS': exclusions_html,
        'CONTROLS': sum(j['group']=='C' for j in manifest['jobs'])}
    for key, value in values.items():
        template = template.replace('@@'+key+'@@', str(value))
    (root/'report.html').write_text(template, encoding='utf-8')


def execute(root):
    import fcntl
    with (root/'execution.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError('This study is already running') from None
        manifest = load_manifest(root)
        status = json.loads((root/'status.json').read_text())
        environment = {**os.environ, 'ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS': '1',
                       'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'}

        def run(name, command, seconds):
            log = root/(name+'.log')
            with log.open('x') as stream:
                process = subprocess.Popen(list(map(str, command)), stdout=stream, stderr=subprocess.STDOUT,
                    env=environment, start_new_session=True, cwd=root)
                try:
                    code = process.wait(timeout=seconds)
                except BaseException:
                    os.killpg(process.pid, signal.SIGKILL); process.wait(); raise
            if code:
                raise RuntimeError(name+' failed; inspect '+str(log))

        status['state'] = 'preparing_reference'; save(root/'status.json', status)
        try:
            if not (root/'references/completed.json').is_file():
                run('references', [manifest['python'], root/'run.py', '--templates'], manifest['settings']['worker_seconds'])
            else:
                _templates(root, manifest)
        except Exception as error:
            status.update(state='failed', reason=str(error)); save(root/'status.json', status); raise
        for job in manifest['jobs']:
            subject = job['subject']; folder = root/'subjects'/subject
            if job['blocked']:
                continue
            if (folder/'completed.json').is_file():
                digest = sha(job['roi'])
                if digest != job['roi_sha256']:
                    raise RuntimeError('Original ROI bytes changed since preparation')
                verify_completed(folder, {job['roi']: digest, 'references': sha(root/'references/completed.json')})
                status['jobs'][subject] = {'state': 'completed_QC_required', 'resumed': True}
                save(root/'status.json', status)
                continue
            if folder.exists() or (root/(subject+'.log')).exists():
                raise RuntimeError('Preserving incomplete extraction '+subject+'; use a new study output')
            status['state'] = 'extracting'; status['jobs'][subject] = {'state': 'running'}; save(root/'status.json', status)
            print('Extracting original ROIs: '+subject, flush=True)
            try:
                run(subject, [manifest['python'], root/'run.py', '--worker', subject], manifest['settings']['worker_seconds'])
                status['jobs'][subject] = {'state': 'completed_QC_required'}
            except Exception as error:
                status['jobs'][subject] = {'state': 'failed', 'reason': str(error)}
                status['state'] = 'failed'; save(root/'status.json', status); raise
            save(root/'status.json', status)
        inputs = {'references': sha(root/'references/completed.json'),
            **{j['subject']: sha(root/'subjects'/j['subject']/'completed.json') for j in manifest['jobs']
               if (root/'subjects'/j['subject']/'completed.json').is_file()}}
        if (root/'models/completed.json').is_file():
            verify_completed(root/'models', inputs)
            summary = json.loads((root/'summary.json').read_text())
            _report(root, manifest, summary['models'], summary['exclusions'])
        else:
            if (root/'models').exists() or (root/'analysis.log').exists():
                raise RuntimeError('Preserving incomplete analysis; prepare a new study output')
            status['state'] = 'modelling'; save(root/'status.json', status)
            try:
                run('analysis', [manifest['python'], root/'run.py', '--analyze'], manifest['settings']['analysis_seconds'])
            except Exception as error:
                status.update(state='failed', reason=str(error)); save(root/'status.json', status); raise
        summary = json.loads((root/'summary.json').read_text())
        unavailable = any(r['state'] != 'completed_research_analysis' for r in summary['models'].values())
        status['state'] = 'review_required' if unavailable or summary['exclusions'] else 'completed_research_analysis'
        save(root/'status.json', status)
        print('Review '+str(root/'report.html'))
        return 2 if status['state'] == 'review_required' else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute', action='store_true')
    parser.add_argument('--data-root', type=Path, default=Path('/data/MYDATA/fulldixon-images'))
    parser.add_argument('--roi-relative', default='data/roi.nii.gz')
    parser.add_argument('--atlas-l', type=Path, default=Path('/data/MYDATA/CARTILAGE_HIP/images/segmentations/parts/combinedL.nii.gz'))
    parser.add_argument('--atlas-r', type=Path, default=Path('/data/MYDATA/CARTILAGE_HIP/images/segmentations/parts/combinedR.nii.gz'))
    parser.add_argument('--metadata', type=Path, help='Reviewed participant/selection CSV; patient selections must be pretreatment P<id>-1 scans')
    parser.add_argument('--identity-confirmed', action='store_true', help='Record owner confirmation that P-prefixes identify people and suffixes repeated scans')
    parser.add_argument('--bones', nargs='+', choices=tuple(BONES), default=['femur', 'acetabulum'])
    parser.add_argument('--sides', nargs='+', choices=('L', 'R'), default=['L', 'R'])
    parser.add_argument('--spacing-mm', type=float, default=2)
    parser.add_argument('--joint-radius-mm', type=float, default=25)
    parser.add_argument('--distance-band-mm', type=float, default=6)
    parser.add_argument('--points', type=int, default=2000)
    parser.add_argument('--icp-iterations', type=int, default=50)
    parser.add_argument('--maximum-rms-mm', type=float, default=5)
    parser.add_argument('--maximum-hd95-mm', type=float, default=10)
    parser.add_argument('--maximum-rotation-degrees', type=float, default=45)
    parser.add_argument('--components', type=int, default=5)
    parser.add_argument('--folds', type=int, default=5)
    parser.add_argument('--permutations', type=int, default=199)
    parser.add_argument('--bootstraps', type=int, default=1000)
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--worker-seconds', type=int, default=240)
    parser.add_argument('--analysis-seconds', type=int, default=1800)
    parser.add_argument('--out', type=Path, default=ROOT/'runs/cp_bone_shape_pretreatment_v2')
    parser.add_argument('--python', type=Path, default=Path(sys.executable))
    parser.add_argument('--worker', help=argparse.SUPPRESS)
    parser.add_argument('--templates', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--analyze', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args()
    if len(set(args.bones)) != len(args.bones) or len(set(args.sides)) != len(args.sides):
        parser.error('Bone/side choices must be unique')
    if args.worker or args.templates or args.analyze:
        if not (ROOT/'manifest.json').is_file():
            parser.error('Internal workers require a frozen prepared study')
        if args.worker:
            worker(ROOT, args.worker)
        elif args.templates:
            _templates(ROOT, load_manifest(ROOT))
        else:
            analyze(ROOT)
        return
    root = ROOT if (ROOT/'manifest.json').is_file() else prepare(args)
    if args.execute:
        if os.name != 'posix':
            parser.error('Owner execution currently requires Linux/WSL process controls')
        return execute(root)


if __name__ == '__main__':
    raise SystemExit(main())
