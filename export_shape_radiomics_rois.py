#!/usr/bin/env python3
"""Prepare exploratory connected C/P shape ROIs and an owner-run native export.

Masks are selected from discovery labels. They are not significant voxel clusters
or independent validation ROIs. Never evaluate radiomics on these discovery people
as though the region had been selected independently.
"""
import argparse
import csv
import html
import importlib.metadata
import itertools
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys

import numpy as np
from cp_shape_model import BONES, continuous_indices, physical_points, reference_grid, save, sha
import run_cp_shape_model as study

ROOT = Path(__file__).resolve().parent
MODELS = tuple(side+'_'+bone for side in ('L', 'R') for bone in ('femur', 'acetabulum'))
NOTICE = ('Exploratory label-selected ROI, not a statistically significant local cluster. '
          'Radiomics validation must select the ROI inside each training fold or use an '
          'independent discovery cohort. Full-cohort discovery followed by C/P evaluation '
          'on the same people leaks labels. Bone size, segmentation and QC exclusions may confound results.')


def connected_region(effect, support, percentile=90., minimum_effect_mm=0., minimum_voxels=8):
    """Largest 6-connected same-sign component above a fixed magnitude quantile."""
    from scipy import ndimage
    effect, support = np.asarray(effect, float), np.asarray(support, bool)
    if effect.shape != support.shape or effect.ndim != 3 or not np.isfinite(effect).all():
        raise ValueError('Finite 3D effect and matching support required')
    if not 0 <= percentile < 100 or not np.isfinite(minimum_effect_mm) or minimum_effect_mm < 0 or minimum_voxels < 1:
        raise ValueError('Invalid percentile/effect/minimum component size')
    magnitudes = np.abs(effect[support])
    if not len(magnitudes) or magnitudes.max() <= 1e-12:
        raise ValueError('No nonzero mean-shape contrast in the fixed bone support')
    threshold = max(float(np.percentile(magnitudes, percentile)), minimum_effect_mm)
    eligible = support & (np.abs(effect) >= threshold) & (np.abs(effect) > 1e-12)
    structure = ndimage.generate_binary_structure(3, 1)
    choices = []
    for sign in (-1, 1):
        components, count = ndimage.label(eligible & (effect*sign > 0), structure)
        for index in range(1, count+1):
            mask = components == index
            size = int(mask.sum())
            choices.append((size, float(np.abs(effect[mask]).mean()), -int(np.flatnonzero(mask)[0]), sign, mask))
    if not choices:
        raise ValueError('No connected component reaches the specified effect threshold')
    size, magnitude, _, sign, mask = max(choices, key=lambda x: x[:3])
    if size < minimum_voxels:
        raise ValueError(f'Largest shared component has {size} voxels; minimum is {minimum_voxels}')
    return mask, {'voxel_count': size, 'threshold_absolute_mean_sdf_mm': threshold,
        'percentile': percentile, 'mean_absolute_sdf_difference_mm': magnitude,
        'effect_sign': sign, 'connectivity': 6, 'candidate_components': len(choices),
        'selection': 'Largest same-sign component; ties: mean magnitude, then first voxel',
        'local_significance_tested': False}


def image_header(path):
    import SimpleITK as sitk
    reader = sitk.ImageFileReader(); reader.SetFileName(str(path)); reader.ReadImageInformation()
    if reader.GetDimension() != 3 or reader.GetNumberOfComponents() != 1:
        raise ValueError('Radiomics image must be scalar 3D')
    geometry = {'size': list(reader.GetSize()), 'spacing': list(reader.GetSpacing()),
                'origin': list(reader.GetOrigin()), 'direction': list(reader.GetDirection())}
    if not np.isfinite(geometry['spacing']+geometry['origin']+geometry['direction']).all() or min(geometry['spacing']) <= 0:
        raise ValueError('Invalid radiomics image geometry')
    return geometry


def blank_image(geometry):
    import SimpleITK as sitk
    image = sitk.Image(geometry['size'], sitk.sitkUInt8)
    image.SetSpacing(geometry['spacing']); image.SetOrigin(geometry['origin']); image.SetDirection(geometry['direction'])
    return image


def project_to_bone(template_mask, native_labels, target_grid, patient_to_atlas, native_label,
                    side, minimum_voxels=8, minimum_retained_fraction=.5):
    """Output-native -> input-atlas transform is the SAVED forward rigid matrix.

    Resample only a physical bounding crop, then paste into the unchanged target
    image grid. No new registration, field inversion or intensity interpolation.
    """
    import SimpleITK as sitk
    from scipy import ndimage
    from cp_shape_model import side_image
    matrix = np.asarray(patient_to_atlas, dtype=float)
    if (matrix.shape != (4, 4) or not np.isfinite(matrix).all() or
        not np.allclose(matrix[3], [0, 0, 0, 1]) or
        not np.allclose(matrix[:3, :3].T@matrix[:3, :3], np.eye(3), atol=1e-5) or np.linalg.det(matrix[:3, :3]) < .999):
        raise ValueError('Finite proper patient-to-atlas rigid matrix required')
    indices = np.argwhere(sitk.GetArrayViewFromImage(template_mask) > 0)[:, ::-1]
    if not len(indices):
        raise ValueError('Shared ROI is empty')
    # All cell corners, not just voxel centres, account for rotated NN support.
    corners = np.array(list(itertools.product(*zip(indices.min(0)-.5, indices.max(0)+.5))))
    atlas_points = physical_points(template_mask, corners)
    inverse = np.linalg.inv(matrix)
    native_points = atlas_points @ inverse[:3, :3].T + inverse[:3, 3]
    target_indices = continuous_indices(target_grid, native_points)
    if np.any(target_indices < -.5-1e-6) or np.any(target_indices > np.asarray(target_grid.GetSize())-.5+1e-6):
        raise ValueError('Radiomics image field of view does not cover the full shared ROI')
    lower = np.maximum(0, np.floor(target_indices.min(0)).astype(int)-1)
    upper = np.minimum(np.array(target_grid.GetSize())-1, np.ceil(target_indices.max(0)).astype(int)+1)
    if np.any(upper < lower):
        raise ValueError('Shared ROI lies outside the radiomics image field of view')
    crop = sitk.RegionOfInterest(target_grid, (upper-lower+1).tolist(), lower.tolist())
    transform = sitk.AffineTransform(3); transform.SetMatrix(matrix[:3, :3].ravel().tolist())
    transform.SetTranslation(matrix[:3, 3].tolist())
    mapped = sitk.Resample(template_mask, crop, transform, sitk.sitkNearestNeighbor, 0, sitk.sitkUInt8)
    raw = sitk.GetArrayFromImage(mapped) > 0
    # Restrict to both the requested bone AND the original cohort's side split.
    bone = sitk.Resample(side_image(native_labels, side), crop, sitk.Transform(), sitk.sitkNearestNeighbor, 0)
    bone_array = sitk.GetArrayFromImage(bone) == native_label
    clipped = raw & bone_array
    labels, count = ndimage.label(clipped, ndimage.generate_binary_structure(3, 1))
    if not count:
        raise ValueError('Mapped region has no intersection with the original bone on this side')
    sizes = np.bincount(labels.ravel()); sizes[0] = 0
    kept = labels == int(np.argmax(sizes))
    n_raw, n_clipped, n_kept = int(raw.sum()), int(clipped.sum()), int(kept.sum())
    retained = n_kept/n_raw if n_raw else 0.
    if n_kept < minimum_voxels or retained < minimum_retained_fraction:
        raise ValueError(f'Native ROI QC rejected: {n_kept} voxels, {retained:.1%} retained after bone clipping/connectivity')
    small = sitk.GetImageFromArray(kept.astype(np.uint8)); small.CopyInformation(crop)
    output = sitk.Paste(sitk.Image(target_grid), small, small.GetSize(), [0]*3, lower.tolist())
    return output, {'state': 'included', 'native_voxels': n_kept,
        'native_volume_mm3': float(n_kept*np.prod(target_grid.GetSpacing())),
        'mapped_voxels': n_raw, 'inside_bone_voxels': n_clipped, 'retained_fraction': retained,
        'native_components_before_largest': count, 'discarded_disconnected_voxels': n_clipped-n_kept,
        'output_geometry': {'size': list(output.GetSize()), 'spacing': list(output.GetSpacing()),
                            'origin': list(output.GetOrigin()), 'direction': list(output.GetDirection())}}, (bone_array, kept, crop.GetSpacing())


def plot_region(path, background, mask, spacing, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    centre = np.rint(np.argwhere(mask).mean(0)).astype(int)
    fig, axes = plt.subplots(1, 3, figsize=(11, 4))
    for axis, ax in enumerate(axes):
        base, roi = np.take(background, centre[axis], axis=axis), np.take(mask, centre[axis], axis=axis)
        remaining = [i for i in range(3) if i != axis]
        step = np.array(spacing)[::-1][remaining]
        ax.imshow(base, cmap='gray', origin='lower', aspect=step[0]/step[1])
        ax.imshow(np.ma.masked_where(~roi, roi), cmap='autumn', vmin=0, vmax=1, alpha=.65, origin='lower', aspect=step[0]/step[1])
        ax.set_title(('z', 'y', 'x')[axis]+' slice through ROI centre'); ax.axis('off')
    fig.suptitle(title); fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


def verify_source(root):
    manifest = study.load_manifest(root)
    if not (root/'summary.json').is_file() or not (root/'models/completed.json').is_file():
        raise ValueError('Completed shape study required; do not run extraction again')
    reference_inputs = {p: manifest['sha256'][p] for p in manifest['atlas'].values()}
    study.verify_completed(root/'references', reference_inputs)
    inputs = {'references': sha(root/'references/completed.json')}
    consumed = [root/'manifest.json', root/'manifest.sha256', root/'summary.json',
                root/'references/completed.json', root/'models/completed.json']
    for job in manifest['jobs']:
        folder = root/'subjects'/job['subject']
        if not (folder/'completed.json').is_file():
            raise ValueError('Source extraction is not complete: '+job['subject'])
        if sha(job['roi']) != job['roi_sha256']:
            raise ValueError('Original ROI changed since shape preparation: '+job['subject'])
        study.verify_completed(folder, {job['roi']: job['roi_sha256'], 'references': inputs['references']})
        inputs[job['subject']] = sha(folder/'completed.json')
        consumed.extend(folder/name for name in ('qc.json', 'features.npz', 'completed.json'))
    study.verify_completed(root/'models', inputs)
    return manifest, json.loads((root/'summary.json').read_text()), consumed


def write_csv(path, rows, fields=None):
    fields = fields or list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields); writer.writeheader(); writer.writerows(rows)


def prepare(args):
    import SimpleITK as sitk
    if args.out.exists():
        raise ValueError('Use a new output directory; frozen exports resume through their run.py')
    if not (0 <= args.percentile < 100 and np.isfinite(args.minimum_effect_mm) and args.minimum_effect_mm >= 0 and
            args.minimum_template_voxels >= 1 and args.minimum_native_voxels >= 1 and
            0 <= args.minimum_retained_fraction <= 1 and args.worker_seconds > 0):
        raise ValueError('Invalid threshold/size/retention/deadline setting')
    relative = Path(args.image_relative)
    if relative.is_absolute() or '..' in relative.parts:
        raise ValueError('--image-relative must stay within the original session directory')
    source = args.study.resolve(); manifest, summary, consumed = verify_source(source)
    discovery = None
    if args.discovery_csv:
        with args.discovery_csv.open(newline='') as stream:
            entries = list(csv.DictReader(stream))
        if not entries or any(not r.get('person_id', '').strip() for r in entries):
            raise ValueError('Discovery CSV requires a person_id column')
        discovery = [r['person_id'] for r in entries]
        if len(set(discovery)) != len(discovery) or set(discovery)-{j['person_id'] for j in manifest['jobs']}:
            raise ValueError('Duplicate or unknown discovery person IDs')
        consumed.append(args.discovery_csv.resolve())
    out = args.out.resolve(); out.mkdir(parents=True); (out/'templates').mkdir()
    settings = {k: getattr(args, k) for k in ('percentile', 'minimum_effect_mm', 'minimum_template_voxels',
                'minimum_native_voxels', 'minimum_retained_fraction', 'worker_seconds', 'image_relative')}
    models = {}
    for name in args.models:
        record = summary['models'].get(name, {})
        if record.get('state') != 'completed_research_analysis':
            models[name] = {'state': 'unavailable', 'reason': 'Source shape model unavailable'}; continue
        side, bone = name.split('_', 1)
        reference_file = source/'references'/(name+'.npz'); consumed.append(reference_file)
        with np.load(reference_file, allow_pickle=False) as arrays:
            reference = {k: arrays[k].copy() for k in arrays.files}
        people = [p for p in record['participants'] if discovery is None or p['person_id'] in discovery]
        labels, vectors = [], []
        for person in people:
            with np.load(source/'subjects'/person['subject']/'features.npz', allow_pickle=False) as arrays:
                vectors.append(arrays[name].copy())
            labels.append(person['group']=='P')
        try:
            y = np.asarray(labels, int); x = np.asarray(vectors)
            if min(int((y==0).sum()), int((y==1).sum())) < 2:
                raise ValueError('Discovery requires at least two QC-passing people per class for this bone/side')
            difference = np.zeros(reference['feature_mask'].shape, dtype=np.float32)
            difference[reference['feature_mask']] = x[y==1].mean(0)-x[y==0].mean(0)
            support = reference['feature_mask'] & reference['region_mask'] & (reference['template_sdf'] <= 0)
            mask, selection = connected_region(difference, support, args.percentile,
                args.minimum_effect_mm, args.minimum_template_voxels)
            image = sitk.GetImageFromArray(mask.astype(np.uint8)); image.CopyInformation(reference_grid(reference))
            sitk.WriteImage(image, str(out/'templates'/(name+'_roi.nii.gz')))
            effect = sitk.GetImageFromArray(difference); effect.CopyInformation(image)
            sitk.WriteImage(effect, str(out/'templates'/(name+'_mean_difference_mm.nii.gz')))
            plot_region(out/'templates'/(name+'.png'), reference['template_sdf'], mask, image.GetSpacing(), name+' shared discovery ROI (bone only)')
            models[name] = {'state': 'selected', **selection, 'volume_mm3': float(mask.sum()*np.prod(image.GetSpacing())),
                'discovery_controls': int((y==0).sum()), 'discovery_patients': int((y==1).sum()),
                'discovery_people': [p['person_id'] for p in people],
                'source_global_group_difference_p_holm': record.get('group_difference_permutation_p_holm'),
                'source_global_auc_p_holm': record.get('auc_permutation_p_holm'),
                'source_global_tests_do_not_localize_the_roi': True}
        except ValueError as error:
            models[name] = {'state': 'unavailable', 'reason': str(error)}
    jobs = []
    for original in manifest['jobs']:
        if original['group']=='P' and not original['subject'].endswith('-1'):
            raise ValueError('Patient targets must be -1 pretreatment scans')
        folder = source/'subjects'/original['subject']
        qc = {r['model']: r for r in json.loads((folder/'qc.json').read_text())}
        job = {k: original[k] for k in ('subject', 'person_id', 'group', 'roi', 'roi_sha256')}
        job['models'] = {}
        for name in args.models:
            if models[name]['state'] != 'selected':
                job['models'][name] = {'state': 'excluded', 'reason': models[name]['reason']}
            elif qc[name]['state'] != 'included':
                job['models'][name] = {'state': 'excluded', 'reason': 'Source alignment excluded: '+qc[name]['reason']}
            else:
                if not any(p['subject']==original['subject'] for p in summary['models'][name]['participants']):
                    raise ValueError('QC/analysis participant mismatch: '+original['subject']+'/'+name)
                job['models'][name] = {'state': 'eligible', 'patient_to_atlas_matrix': qc[name]['patient_to_atlas_matrix']}
        image = Path(original['roi']).parent.parent/relative
        job['image'] = str(image)
        try:
            job['image_geometry'] = image_header(image)
            stat = image.stat(); job['image_stat'] = [stat.st_size, stat.st_mtime_ns]
        except Exception as error:
            for name in job['models']:
                if job['models'][name]['state']=='eligible':
                    job['models'][name] = {'state': 'excluded', 'reason': 'Radiomics image unavailable: '+str(error)}
        jobs.append(job)
    for src, dest in (('export_shape_radiomics_rois.py', 'run.py'), ('cp_shape_model.py', 'cp_shape_model.py'),
                      ('run_cp_shape_model.py', 'run_cp_shape_model.py')):
        shutil.copy2(ROOT/src, out/dest)
    consumed.extend(Path(p) for p in manifest['sha256'])
    frozen = {str(p): sha(p) for p in consumed}
    frozen.update({str(p): sha(p) for p in out.rglob('*') if p.is_file()})
    result = {'schema': 'mplus.shape_radiomics_roi.v1', 'source_study': str(source), 'models': models,
        'jobs': jobs, 'settings': settings, 'sha256': frozen, 'python': manifest['python'],
        'environment': manifest['environment'], 'discovery_csv': str(args.discovery_csv.resolve()) if args.discovery_csv else None,
        'discovery_scope': 'Specified discovery people only' if discovery is not None else 'Full C/P cohort; exploratory',
        'notice': NOTICE, 'source_preserved': True, 'native_masks_created': False}
    save(out/'roi_manifest.json', result); (out/'roi_manifest.sha256').write_text(sha(out/'roi_manifest.json')+'\n')
    save(out/'status.json', {'state': 'prepared', 'native_masks_created': False})
    report(out, result, [])
    eligible = sum(v['state']=='eligible' for j in jobs for v in j['models'].values())
    print(f'Prepared shared regions; {eligible} eligible native masks, {len(jobs)*len(args.models)-eligible} excluded bone/side targets. No native patient masks created.')
    print('Owner command: '+manifest['python']+' '+str(out/'run.py')+' --execute')
    return out


def load_export(root):
    if sha(root/'roi_manifest.json') != (root/'roi_manifest.sha256').read_text().strip():
        raise RuntimeError('ROI manifest seal changed')
    manifest = json.loads((root/'roi_manifest.json').read_text())
    for name, version in manifest['environment']['packages'].items():
        if importlib.metadata.version(name) != version:
            raise RuntimeError('Python package version changed: '+name)
    for path, digest in manifest['sha256'].items():
        if not Path(path).is_file() or sha(path) != digest:
            raise RuntimeError('Frozen ROI source/template changed: '+path)
    return manifest


def worker(root, subject):
    import SimpleITK as sitk
    sitk.ProcessObject.SetGlobalDefaultNumberOfThreads(1)
    manifest = load_export(root); settings = manifest['settings']
    job = next(j for j in manifest['jobs'] if j['subject']==subject)
    if sha(job['roi']) != job['roi_sha256']:
        raise RuntimeError('Original native ROI changed')
    stat = Path(job['image']).stat()
    if [stat.st_size, stat.st_mtime_ns] != job['image_stat'] or image_header(job['image']) != job['image_geometry']:
        raise RuntimeError('Radiomics image geometry/stat changed')
    native = sitk.ReadImage(job['roi']); target = blank_image(job['image_geometry'])
    folder = root/'subjects'/subject; folder.mkdir(parents=True, exist_ok=False)
    records = []
    for name, qc in job['models'].items():
        record = {'subject': subject, 'person_id': job['person_id'], 'group': job['group'],
                  'model': name, 'image': job['image'], 'mask': '', 'label': 1,
                  'discovery_participant': job['person_id'] in manifest['models'][name].get('discovery_people', [])}
        if qc['state'] != 'eligible':
            records.append({**record, 'state': 'excluded', 'reason': qc['reason']}); continue
        side, bone = name.split('_', 1)
        template = sitk.ReadImage(str(root/'templates'/(name+'_roi.nii.gz')))
        try:
            output, statistics, preview = project_to_bone(template, native, target, qc['patient_to_atlas_matrix'],
                BONES[bone]['patient'], side, settings['minimum_native_voxels'], settings['minimum_retained_fraction'])
        except ValueError as error:
            records.append({**record, 'state': 'excluded', 'reason': str(error)}); continue
        path = folder/(name+'_roi.nii.gz'); sitk.WriteImage(output, str(path))
        plot_region(folder/(name+'.png'), *preview[:2], preview[2], subject+' '+name+' native bone / radiomics ROI')
        records.append({**record, **statistics, 'mask': str(path), 'reason': ''})
    if sha(job['roi']) != job['roi_sha256']:
        raise RuntimeError('Original ROI changed during mapping')
    after = Path(job['image']).stat()
    if [after.st_size, after.st_mtime_ns] != job['image_stat']:
        raise RuntimeError('Radiomics image changed during mapping')
    save(folder/'qc.json', records)
    study._complete(folder, {'roi_manifest': sha(root/'roi_manifest.json'), 'original_roi': job['roi_sha256']})


def report(root, manifest, records):
    sections = ''
    for name, selection in manifest['models'].items():
        sections += '<h2>'+html.escape(name)+'</h2><pre>'+html.escape(json.dumps(selection, indent=2))+'</pre>'
        if selection['state']=='selected':
            sections += '<a href="templates/'+name+'_roi.nii.gz">Shared template ROI</a><br><img src="templates/'+name+'.png" alt="Shared bone region">'
    rows = ''.join('<tr>'+''.join('<td>'+html.escape(str(r.get(k,'')))+'</td>' for k in
        ('subject','group','model','state','native_volume_mm3','retained_fraction','reason'))+
        ('<td><a href="subjects/'+r['subject']+'/'+r['model']+'.png">Preview</a></td>' if r['state']=='included' else '<td></td>')+'</tr>' for r in records)
    message = (f'Native export reviewed: {sum(r["state"]=="included" for r in records)} masks created; inspect QC and exclusions.' if records else
               'Prepared only: shared template ROIs exist. Native masks require owner execution.')
    text = '<!doctype html><meta charset="utf-8"><title>Shape-selected radiomics ROIs</title><style>body{font:16px system-ui;max-width:1200px;margin:30px auto;padding:20px}p{line-height:1.5}td,th{padding:8px;border:1px solid #ddd}table{border-collapse:collapse}img{max-width:100%}pre{white-space:pre-wrap}.note{background:#fff0d0;padding:18px}</style>'
    text += '<h1>Shared connected bone regions for radiomics</h1><p class="note">'+html.escape(NOTICE)+'</p><p>'+message+'</p>'
    text += '<p>One ROI per bone and side, reused across C/P targets. Default: top 10% absolute mean signed-distance contrast inside the reference bone band; largest same-sign 6-connected component. This is an effect threshold, not a local significance test. Native outputs use nearest-neighbour mapping, original bone intersection and largest-component filtering; heavily clipped or empty masks are excluded. Image intensities are not changed.</p>'
    text += '<p>Environment: '+html.escape(manifest['environment']['hostname']+' / '+manifest['python'])+'</p>'
    text += '<p><a href="roi_manifest.json">Frozen inputs/settings</a> · <a href="status.json">Status</a> · <a href="radiomics_input.csv">Included image/mask pairs after execution</a> · <a href="roi_qc.csv">All QC after execution</a></p>'+sections
    text += '<h2>Native exports</h2><table><tr><th>Subject</th><th>Group</th><th>Bone/side</th><th>Status</th><th>mm³</th><th>Retained fraction</th><th>Reason</th><th>Preview</th></tr>'+rows+'</table>'
    (root/'report.html').write_text(text, encoding='utf-8')


def execute(root):
    import fcntl
    with (root/'execution.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        manifest = load_export(root); records = []
        environment = {**os.environ, 'ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS':'1', 'OMP_NUM_THREADS':'1', 'OPENBLAS_NUM_THREADS':'1', 'MKL_NUM_THREADS':'1'}
        for job in manifest['jobs']:
            subject = job['subject']; folder = root/'subjects'/subject
            if not any(r['state']=='eligible' for r in job['models'].values()):
                records.extend({'subject':subject,'person_id':job['person_id'],'group':job['group'],'model':name,
                    'image':job['image'],'mask':'','label':1,'state':'excluded','reason':qc['reason']} for name,qc in job['models'].items()); continue
            if (folder/'completed.json').is_file():
                if sha(job['roi']) != job['roi_sha256']:
                    raise RuntimeError('Original native ROI changed: '+subject)
                stat = Path(job['image']).stat()
                if [stat.st_size,stat.st_mtime_ns] != job['image_stat'] or image_header(job['image']) != job['image_geometry']:
                    raise RuntimeError('Radiomics image changed: '+subject)
                study.verify_completed(folder, {'roi_manifest':sha(root/'roi_manifest.json'),'original_roi':job['roi_sha256']})
            else:
                if folder.exists() or (root/(subject+'.log')).exists():
                    raise RuntimeError('Preserving incomplete export; prepare a new output: '+subject)
                save(root/'status.json', {'state':'mapping','subject':subject})
                print('Mapping saved region: '+subject, flush=True)
                try:
                    with (root/(subject+'.log')).open('x') as stream:
                        process = subprocess.Popen([manifest['python'],str(root/'run.py'),'--worker',subject],
                            stdout=stream,stderr=subprocess.STDOUT,cwd=root,env=environment,start_new_session=True)
                        try:
                            code = process.wait(timeout=manifest['settings']['worker_seconds'])
                        except BaseException:
                            os.killpg(process.pid,signal.SIGKILL); process.wait(); raise
                    if code:
                        raise RuntimeError('Worker failed; inspect '+str(root/(subject+'.log')))
                except Exception as error:
                    save(root/'status.json',{'state':'failed','subject':subject,'reason':str(error)}); raise
            records.extend(json.loads((folder/'qc.json').read_text()))
        completion_inputs = {'roi_manifest': sha(root/'roi_manifest.json'),
            **{j['subject']: sha(root/'subjects'/j['subject']/'completed.json') for j in manifest['jobs']
               if (root/'subjects'/j['subject']/'completed.json').is_file()}}
        if (root/'export/completed.json').is_file():
            study.verify_completed(root/'export', completion_inputs)
            return 2 if json.loads((root/'status.json').read_text())['state']=='review_required' else 0
        write_csv(root/'roi_qc.csv',records)
        included = [r for r in records if r['state']=='included']
        write_csv(root/'radiomics_input.csv', [{'Image':r['image'],'Mask':r['mask'],'Label':1,
            'subject':r['subject'],'person_id':r['person_id'],'group':r['group'],'model':r['model'],
            'discovery_participant':r['discovery_participant']} for r in included],
            fields=['Image','Mask','Label','subject','person_id','group','model','discovery_participant'])
        report(root,manifest,records)
        status = {'state':'review_required' if len(included)!=len(records) else 'completed_exploratory_export',
                  'native_masks_created':bool(included),'native_export_attempted':True,'included_masks':len(included),'excluded_masks':len(records)-len(included),
                  'notice':NOTICE}
        save(root/'status.json',status)
        (root/'export').mkdir(exist_ok=True)
        study._complete(root/'export', completion_inputs, [root/name for name in
            ('roi_qc.csv', 'radiomics_input.csv', 'report.html', 'status.json')])
        print(json.dumps(status,indent=2)); print('Review '+str(root/'report.html'))
        return 2 if status['state']=='review_required' else 0


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study',type=Path,default=ROOT/'runs/cp_bone_shape_pretreatment_v2')
    parser.add_argument('--out',type=Path,default=ROOT/'runs/cp_shape_radiomics_roi_v2')
    parser.add_argument('--models',nargs='+',choices=MODELS,default=list(MODELS))
    parser.add_argument('--discovery-csv',type=Path,help='Optional person_id CSV; learn regions on these discovery people only')
    parser.add_argument('--image-relative',default='data/wo.nii',help='Radiomics image within each original session; header/grid only, no intensity processing')
    parser.add_argument('--percentile',type=float,default=90.,help='Absolute mean-SDF contrast percentile in fixed bone support; 90 keeps top 10%% before connectivity')
    parser.add_argument('--minimum-effect-mm',type=float,default=0.)
    parser.add_argument('--minimum-template-voxels',type=int,default=8)
    parser.add_argument('--minimum-native-voxels',type=int,default=8)
    parser.add_argument('--minimum-retained-fraction',type=float,default=.5)
    parser.add_argument('--worker-seconds',type=int,default=120)
    parser.add_argument('--execute',action='store_true')
    parser.add_argument('--worker',help=argparse.SUPPRESS)
    args=parser.parse_args()
    if len(set(args.models)) != len(args.models):
        parser.error('Model choices must be unique')
    if args.worker:
        if not (ROOT/'roi_manifest.json').is_file():
            parser.error('Workers require a frozen prepared export')
        worker(ROOT,args.worker); return
    root=ROOT if (ROOT/'roi_manifest.json').is_file() else prepare(args)
    if args.execute:
        if os.name!='posix':
            parser.error('Execution supervisor requires Linux/WSL')
        return execute(root)


if __name__=='__main__':
    raise SystemExit(main())
