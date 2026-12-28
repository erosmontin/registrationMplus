"""Research shape modelling of native hip ROIs; no registration-engine changes.

An implicit SSM uses clipped signed-distance fields in an external atlas frame.
Only rigid per-bone alignment removes pose. Learned PCA and scaling are fitted
inside each training fold. C/P denotes supplied cohort labels, not a diagnosis.
"""
from pathlib import Path
import hashlib
import json

import numpy as np

BONES = {'acetabulum': {'patient': 1, 'atlas': 4},
         'femur': {'patient': 2, 'atlas': 2}}


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1048576), b''):
            digest.update(block)
    return digest.hexdigest()


def save(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    temporary.replace(path)


def physical_points(image, indices_xyz):
    return np.asarray(image.GetOrigin()) + (np.asarray(indices_xyz) * image.GetSpacing()) @ np.asarray(image.GetDirection()).reshape(3, 3).T


def continuous_indices(image, points):
    return ((np.asarray(points) - image.GetOrigin()) @ np.linalg.inv(np.asarray(image.GetDirection()).reshape(3, 3)).T) / image.GetSpacing()


def side_image(image, side):
    """Same bilateral LPS x-index split as the atlas cohort runner."""
    import SimpleITK as sitk
    image = sitk.DICOMOrient(image, 'LPS')
    start = [0, 0, 0]
    size = list(image.GetSize())
    middle = size[0] // 2
    if side == 'L':
        start[0] = middle
        size[0] -= middle
    elif side == 'R':
        size[0] = middle
    else:
        raise ValueError('side must be L or R')
    return sitk.RegionOfInterest(image, size, start)


def boundary_points(image, label, maximum=6000):
    import SimpleITK as sitk
    from scipy import ndimage
    mask = sitk.GetArrayViewFromImage(image) == label
    boundary = mask & ~ndimage.binary_erosion(mask, border_value=0)
    indices = np.argwhere(boundary)[:, ::-1]
    # Ignore artificial cuts at volume/half-volume faces when finding the joint.
    keep = np.all((indices >= 2) & (indices <= np.asarray(image.GetSize()) - 3), axis=1)
    indices = indices[keep]
    if len(indices) < 32:
        raise ValueError(f'Insufficient interior boundary support for label {label}')
    indices = indices[np.linspace(0, len(indices)-1, min(maximum, len(indices)), dtype=int)]
    return physical_points(image, indices)


def joint_centre(surfaces):
    """Label-blind geometric reference from nearest paired bone boundaries."""
    from scipy.spatial import cKDTree
    a, b = surfaces['acetabulum'], surfaces['femur']
    midpoints, distances = [], []
    for source, target in ((a, b), (b, a)):
        distance, nearest = cKDTree(target).query(source)
        ids = np.argsort(distance, kind='stable')[:max(16, int(np.ceil(.05*len(source))))]
        midpoints.append((source[ids] + target[nearest[ids]])/2)
        distances.extend(distance[ids])
    gap = float(np.median(distances))
    if gap > 20:
        raise ValueError('Paired bone boundaries are too far apart to locate the joint (>20 mm)')
    return np.median(np.concatenate(midpoints), axis=0), gap


def signed_distance(image, label):
    import SimpleITK as sitk
    mask = sitk.Cast(image == label, sitk.sitkUInt8)
    if not np.any(sitk.GetArrayViewFromImage(mask)):
        raise ValueError(f'Label {label} absent')
    return sitk.SignedMaurerDistanceMap(mask, insideIsPositive=False,
                                      squaredDistance=False, useImageSpacing=True)


def _grid_image(centre, radius, spacing):
    import SimpleITK as sitk
    count = int(np.ceil(2*radius/spacing)) + 1
    grid = sitk.Image([count]*3, sitk.sitkFloat32)
    grid.SetSpacing([spacing]*3)
    grid.SetOrigin((np.asarray(centre) - (count-1)*spacing/2).tolist())
    return grid


def grid_points(grid):
    z, y, x = np.indices(tuple(reversed(grid.GetSize())))
    return physical_points(grid, np.stack((x, y, z), axis=-1).reshape(-1, 3))


def inside_with_margin(image, points, margin_mm):
    indices = continuous_indices(image, points)
    margin = margin_mm / np.asarray(image.GetSpacing())
    return np.all((indices >= margin) & (indices <= np.asarray(image.GetSize()) - 1 - margin), axis=1)


def make_references(atlas, settings):
    """External per-side atlas defines coordinates/masks, never the C/P cohort."""
    import SimpleITK as sitk
    surfaces = {bone: boundary_points(atlas, ids['atlas']) for bone, ids in BONES.items()}
    centre, gap = joint_centre(surfaces)
    grid = _grid_image(centre, settings['radius_mm'], settings['spacing_mm'])
    points = grid_points(grid)
    shape = tuple(reversed(grid.GetSize()))
    margin = settings['band_mm'] + max(atlas.GetSpacing())
    region = ((np.linalg.norm(points-centre, axis=1) <= settings['radius_mm']) &
              inside_with_margin(atlas, points, margin)).reshape(shape)
    if region.sum() < 128:
        raise ValueError('External atlas has insufficient joint-region coverage')
    references = {}
    for bone in settings['bones']:
        sdf = sitk.Resample(signed_distance(atlas, BONES[bone]['atlas']), grid,
                            sitk.Transform(), sitk.sitkLinear, settings['band_mm'], sitk.sitkFloat32)
        values = sitk.GetArrayFromImage(sdf)
        mask = region & (np.abs(values) <= settings['band_mm'])
        patch = surfaces[bone][np.linalg.norm(surfaces[bone]-centre, axis=1) <= settings['radius_mm']]
        if len(patch) < 32 or mask.sum() < 64:
            raise ValueError(f'Insufficient external atlas joint patch for {bone}')
        patch = patch[np.linspace(0, len(patch)-1, min(len(patch), settings['points']), dtype=int)]
        references[bone] = {'surface': patch, 'centre': centre, 'joint_gap_mm': gap,
            'origin': np.array(grid.GetOrigin()), 'spacing': np.array(grid.GetSpacing()),
            'template_sdf': np.clip(values, -settings['band_mm'], settings['band_mm']),
            'feature_mask': mask, 'region_mask': region}
    return references


def reference_grid(reference):
    import SimpleITK as sitk
    grid = sitk.GetImageFromArray(reference['template_sdf'].astype(np.float32))
    grid.SetOrigin(reference['origin'].tolist())
    grid.SetSpacing(reference['spacing'].tolist())
    return grid


def rigid_icp(source, target, settings):
    """Use VTK's existing rigid ICP implementation, with explicit numerical QC."""
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    from scipy.spatial import cKDTree

    def cloud(points):
        data = vtk.vtkPolyData()
        vertices = vtk.vtkPoints()
        vertices.SetData(numpy_to_vtk(np.ascontiguousarray(points, dtype=np.float64), deep=True))
        data.SetPoints(vertices)
        cells = vtk.vtkCellArray()
        for index in range(len(points)):
            cells.InsertNextCell(1)
            cells.InsertCellPoint(index)
        data.SetVerts(cells)
        return data

    icp = vtk.vtkIterativeClosestPointTransform()
    icp.SetSource(cloud(source))
    icp.SetTarget(cloud(target))
    icp.GetLandmarkTransform().SetModeToRigidBody()
    icp.SetMaximumNumberOfIterations(settings['icp_iterations'])
    icp.SetMaximumNumberOfLandmarks(settings['points'])
    icp.StartByMatchingCentroidsOn()
    icp.CheckMeanDistanceOn()
    icp.SetMeanDistanceModeToRMS()
    icp.SetMaximumMeanDistance(.05)
    icp.Update()
    matrix = np.array([[icp.GetMatrix().GetElement(i, j) for j in range(4)] for i in range(4)])
    rotation = matrix[:3, :3]
    if not np.isfinite(matrix).all() or not np.allclose(rotation.T@rotation, np.eye(3), atol=1e-5) or np.linalg.det(rotation) < .999:
        raise ValueError('ICP did not return a finite proper rigid transform')
    aligned = source @ rotation.T + matrix[:3, 3]
    distances = np.concatenate((cKDTree(target).query(aligned)[0], cKDTree(aligned).query(target)[0]))
    rms = float(np.sqrt(np.mean(distances**2)))
    hd95 = float(np.percentile(distances, 95))
    angle = float(np.degrees(np.arccos(np.clip((np.trace(rotation)-1)/2, -1, 1))))
    if rms > settings['maximum_rms_mm'] or hd95 > settings['maximum_hd95_mm'] or angle > settings['maximum_rotation_degrees']:
        raise ValueError(f'Rigid alignment QC rejected: RMS {rms:.3f} mm, HD95 {hd95:.3f} mm, rotation {angle:.2f} degrees')
    return matrix, {'symmetric_surface_rms_mm': rms, 'surface_hd95_mm': hd95,
                    'rotation_degrees': angle, 'iterations': int(icp.GetNumberOfIterations()),
                    'patient_to_atlas_matrix': matrix.tolist()}


def extract_shape(roi, bone, reference, settings, surfaces=None, centre=None):
    """Native manual ROI -> rigidly aligned clipped-SDF vector; no nonrigid warp."""
    import SimpleITK as sitk
    if surfaces is None:
        surfaces = {name: boundary_points(roi, ids['patient']) for name, ids in BONES.items()}
    if centre is None:
        centre, _ = joint_centre(surfaces)
    patch = surfaces[bone][np.linalg.norm(surfaces[bone]-centre, axis=1) <= settings['radius_mm']]
    if len(patch) < 32:
        raise ValueError('Insufficient native joint-patch boundary support')
    patch = patch[np.linspace(0, len(patch)-1, min(len(patch), settings['points']), dtype=int)]
    matrix, qc = rigid_icp(patch, reference['surface'], settings)
    inverse = np.linalg.inv(matrix)
    grid = reference_grid(reference)
    points = grid_points(grid)[reference['region_mask'].ravel()]
    native = points @ inverse[:3, :3].T + inverse[:3, 3]
    margin = settings['band_mm'] + max(roi.GetSpacing())
    coverage = inside_with_margin(roi, native, margin)
    qc['analysis_region_coverage'] = float(coverage.mean())
    if not coverage.all():
        raise ValueError(f'Native field of view/margin does not cover the fixed analysis region ({coverage.mean():.3%}); no missing voxels imputed')
    # Compute the SDF in a bounded crop containing the full distance band.
    indices = continuous_indices(roi, native)
    padding = np.ceil(margin / np.array(roi.GetSpacing())).astype(int) + 1
    lower = np.maximum(0, np.floor(indices.min(axis=0)).astype(int)-padding)
    upper = np.minimum(np.array(roi.GetSize())-1, np.ceil(indices.max(axis=0)).astype(int)+padding)
    crop = sitk.RegionOfInterest(roi, (upper-lower+1).tolist(), lower.tolist())
    transform = sitk.AffineTransform(3)
    transform.SetMatrix(inverse[:3, :3].ravel().tolist())
    transform.SetTranslation(inverse[:3, 3].tolist())
    sdf = sitk.Resample(signed_distance(crop, BONES[bone]['patient']), grid,
                        transform, sitk.sitkLinear, settings['band_mm'], sitk.sitkFloat32)
    field = np.clip(sitk.GetArrayFromImage(sdf), -settings['band_mm'], settings['band_mm'])
    vector = field[reference['feature_mask']].astype(np.float32)
    if not np.isfinite(vector).all():
        raise ValueError('Nonfinite shape features')
    volume = float(np.count_nonzero((field <= 0) & reference['region_mask']) * np.prod(reference['spacing']))
    qc.update(state='included', native_label=BONES[bone]['patient'], feature_count=len(vector),
              joint_patch_volume_mm3=volume, source_patch_points=len(patch))
    return vector, volume, qc


def _pipeline(components, seed, training_count, features):
    from sklearn.decomposition import PCA
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler
    steps = []
    if components:
        k = min(components, training_count-2, features)
        if k < 1:
            raise ValueError('Insufficient training participants for PCA')
        steps.append(('pca', PCA(n_components=k, svd_solver='randomized',
                                random_state=seed, n_oversamples=5, iterated_power=3)))
    steps += [('scale', StandardScaler()), ('classifier', LogisticRegression(
        C=1., solver='liblinear', class_weight='balanced', random_state=seed, max_iter=1000))]
    return Pipeline(steps)


def cross_validated_predictions(x, labels, people, *, components=5, folds=5, seed=42):
    from sklearn.model_selection import StratifiedKFold
    x = np.asarray(x, dtype=np.float64)
    labels, people = np.asarray(labels, dtype=int), np.asarray(people, dtype=str)
    if x.ndim != 2 or len(x) != len(labels) or len(people) != len(labels) or not np.isfinite(x).all():
        raise ValueError('Finite sample x feature matrix and matching labels/person IDs required')
    if len(set(people)) != len(people):
        raise ValueError('One prespecified session per person per bone/side is required; repeated people cannot enter CV as independent samples')
    if set(labels) != {0, 1}:
        raise ValueError('Both control (0) and patient (1) labels required')
    actual_folds = min(folds, int(np.bincount(labels).min()))
    if actual_folds < 2:
        raise ValueError('At least two independent participants per class required')
    prediction = np.full(len(labels), np.nan)
    audit = []
    cv = StratifiedKFold(n_splits=actual_folds, shuffle=True, random_state=seed)
    for index, (train, test) in enumerate(cv.split(x, labels)):
        estimator = _pipeline(components, seed, len(train), x.shape[1])
        estimator.fit(x[train], labels[train])
        prediction[test] = estimator.predict_proba(x[test])[:, 1]
        record = {'fold': index, 'train_people': people[train].tolist(), 'test_people': people[test].tolist(),
                  'components': int(estimator['pca'].n_components_) if components else 0}
        if components:
            # This assertion catches accidental fitting of preprocessing on held-out data.
            if not np.allclose(estimator['pca'].mean_, x[train].mean(axis=0)):
                raise RuntimeError('PCA training-fold isolation failed')
        audit.append(record)
    if not np.isfinite(prediction).all():
        raise RuntimeError('Incomplete held-out predictions')
    return prediction, audit


def metrics(labels, probabilities):
    from sklearn.metrics import balanced_accuracy_score, confusion_matrix, roc_auc_score
    classification = probabilities >= .5
    tn, fp, fn, tp = confusion_matrix(labels, classification, labels=[0, 1]).ravel()
    return {'auc': float(roc_auc_score(labels, probabilities)),
            'balanced_accuracy': float(balanced_accuracy_score(labels, classification)),
            'sensitivity': float(tp/(tp+fn)), 'specificity': float(tn/(tn+fp)),
            'confusion_matrix': [[int(tn), int(fp)], [int(fn), int(tp)]]}


def holm_adjust(values):
    values = np.asarray(values, dtype=float)
    order = np.argsort(values)
    adjusted = np.empty(len(values))
    adjusted[order] = np.minimum(1., np.maximum.accumulate(values[order] * np.arange(len(values), 0, -1)))
    return adjusted.tolist()


def evaluate_cp(x, labels, people, volumes, *, components=5, folds=5,
                permutations=199, bootstraps=1000, seed=42):
    """Participant-level held-out association analysis with fixed model settings.

    No hyperparameter tuning. Permutations repeat training-fold PCA/scaling and
    classifier fitting. Bootstrap CIs are conditional on these held-out scores.
    """
    from threadpoolctl import threadpool_limits
    x, labels = np.asarray(x, dtype=float), np.asarray(labels, dtype=int)
    volumes = np.asarray(volumes, dtype=float).reshape(-1, 1)
    if len(volumes) != len(labels) or not np.isfinite(volumes).all() or np.any(volumes <= 0):
        raise ValueError('Finite positive joint-region volume required per participant')
    if np.var(x, axis=0).sum() <= 1e-12:
        raise ValueError('No measurable shape variation; do not fit a shape classifier')
    rng = np.random.default_rng(seed)
    with threadpool_limits(limits=1):
        prediction, audit = cross_validated_predictions(x, labels, people, components=components, folds=folds, seed=seed)
        volume_prediction, _ = cross_validated_predictions(volumes, labels, people, components=0, folds=folds, seed=seed)
        observed = metrics(labels, prediction)
        group_difference = float(np.sqrt(np.mean((x[labels == 1].mean(0)-x[labels == 0].mean(0))**2)))
        null_auc, null_difference = [], []
        for _ in range(permutations):
            shuffled = rng.permutation(labels)
            null, _ = cross_validated_predictions(x, shuffled, people, components=components, folds=folds, seed=seed)
            null_auc.append(metrics(shuffled, null)['auc'])
            null_difference.append(float(np.sqrt(np.mean((x[shuffled == 1].mean(0)-x[shuffled == 0].mean(0))**2))))
        intervals = []
        class_indices = [np.flatnonzero(labels == value) for value in (0, 1)]
        for _ in range(bootstraps):
            indices = np.concatenate([rng.choice(ids, len(ids), replace=True) for ids in class_indices])
            value = metrics(labels[indices], prediction[indices])
            intervals.append([value['auc'], value['balanced_accuracy']])
        final = _pipeline(components, seed, len(x), x.shape[1]).fit(x, labels)
    result = {'state': 'completed_research_analysis', 'controls': int((labels == 0).sum()),
        'patients': int((labels == 1).sum()), 'independent_people': len(set(people)),
        'held_out': observed, 'volume_only_held_out': metrics(labels, volume_prediction),
        'held_out_probabilities': prediction.tolist(), 'volume_only_probabilities': volume_prediction.tolist(),
        'folds': audit, 'group_difference_rms_clipped_sdf_mm': group_difference,
        'permutations': permutations, 'seed': seed,
        'auc_permutation_p': (1+int(np.count_nonzero(np.array(null_auc) >= observed['auc']-1e-12)))/(permutations+1) if permutations else None,
        'group_difference_permutation_p': (1+int(np.count_nonzero(np.array(null_difference) >= group_difference-1e-12)))/(permutations+1) if permutations else None,
        'uncertainty_scope': 'Stratified participant bootstrap conditional on held-out predictions; no full refit/external-validation interval',
        'bootstrap_95': {name: np.percentile(np.asarray(intervals)[:, i], [2.5, 97.5]).tolist()
                         for i, name in enumerate(('auc', 'balanced_accuracy'))} if intervals else None,
        'interpretation': 'C/P cohort association only. Balanced-class model scores are not calibrated disease risks. Shape/size, age, sex, scanner, coverage and segmentation differences can contribute. No diagnostic or causal claim.'}
    return result, final


def field_from_vector(vector, reference):
    field = reference['template_sdf'].copy()
    field[reference['feature_mask']] = vector
    return field


def predict_cp(model_file, features):
    """Return P-class model scores, not calibrated clinical risks.

    This is not held-out validation. Supply vectors from the study's reference
    mask and extraction settings; dimension equality alone cannot verify anatomy.
    Numeric NPZ loading deliberately avoids executable pickle models.
    """
    from scipy.special import expit
    values = np.atleast_2d(np.asarray(features, dtype=float))
    with np.load(model_file, allow_pickle=False) as model:
        if values.shape[1] != len(model['mean']) or not np.isfinite(values).all():
            raise ValueError('Finite features matching the frozen model reference required')
        scores = (values-model['mean']) @ model['components'].T
        normalized = (scores-model['pc_scaler_mean']) / model['pc_scaler_scale']
        return expit((normalized @ model['classifier_coef'].T + model['classifier_intercept'])[:, 0])


def export_model(out, x, labels, people, reference, analysis, estimator):
    """Save numeric model, descriptive means/modes and scientific PNG/PLY assets."""
    import csv
    import SimpleITK as sitk
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from skimage.measure import marching_cubes
    from sklearn.metrics import roc_curve
    out = Path(out)
    out.mkdir(exist_ok=True)
    pca, scale, classifier = estimator['pca'], estimator['scale'], estimator['classifier']
    np.savez_compressed(out/'model.npz', mean=pca.mean_, components=pca.components_,
        explained_variance=pca.explained_variance_, explained_variance_ratio=pca.explained_variance_ratio_,
        pc_scaler_mean=scale.mean_, pc_scaler_scale=scale.scale_,
        classifier_coef=classifier.coef_, classifier_intercept=classifier.intercept_, classes=classifier.classes_)
    scores = pca.transform(x)
    with (out/'scores_and_predictions.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['person_id', 'group', 'held_out_P_score', 'volume_only_held_out_P_score',
                         *[f'descriptive_PC{i+1}' for i in range(scores.shape[1])]])
        writer.writerows([person, 'P' if label else 'C', probability, volume_probability, *score]
            for person, label, probability, volume_probability, score in zip(people, labels,
                analysis['held_out_probabilities'], analysis['volume_only_probabilities'], scores))
    geometry = reference_grid(reference)
    meshes = {}
    def output_field(name, vector):
        field = field_from_vector(vector, reference)
        image = sitk.GetImageFromArray(field.astype(np.float32)); image.CopyInformation(geometry)
        sitk.WriteImage(image, str(out/(name+'.nii.gz')))
        if field.min() >= 0 or field.max() <= 0:
            return
        vertices, faces, _, _ = marching_cubes(field, level=0)
        nearest = np.rint(vertices[faces].mean(axis=1)).astype(int)
        keep = reference['region_mask'][tuple(nearest.T)]
        faces = faces[keep]
        points = physical_points(geometry, vertices[:, ::-1])
        meshes[name] = (points, faces)
        with (out/(name+'.ply')).open('w') as stream:
            stream.write('ply\nformat ascii 1.0\nelement vertex '+str(len(points))+'\nproperty float x\nproperty float y\nproperty float z\nelement face '+str(len(faces))+'\nproperty list uchar int vertex_indices\nend_header\n')
            np.savetxt(stream, points, fmt='%.5f')
            np.savetxt(stream, np.column_stack((np.full(len(faces), 3), faces)), fmt='%d')
    output_field('mean_all', pca.mean_)
    for value, name in ((0, 'mean_control'), (1, 'mean_patient')):
        output_field(name, x[labels == value].mean(0))
    for index in range(min(3, len(pca.components_))):
        for sign, suffix in ((-1, 'minus2sd'), (1, 'plus2sd')):
            output_field(f'mode{index+1}_{suffix}', pca.mean_ + sign*2*np.sqrt(pca.explained_variance_[index])*pca.components_[index])
    difference = x[labels == 1].mean(0)-x[labels == 0].mean(0)
    difference_field = np.zeros(reference['feature_mask'].shape, dtype=np.float32)
    difference_field[reference['feature_mask']] = difference
    image = sitk.GetImageFromArray(difference_field); image.CopyInformation(geometry)
    sitk.WriteImage(image, str(out/'patient_minus_control_sdf_mm.nii.gz'))
    fig, axes = plt.subplots(1, 4, figsize=(17, 4))
    for value, name, color in ((0, 'Control', '#1478b8'), (1, 'Patient', '#dc7621')):
        sel = labels == value
        axes[0].scatter(scores[sel, 0], scores[sel, 1] if scores.shape[1] > 1 else np.zeros(sel.sum()), label=name, c=color)
    axes[0].set(title='Descriptive full-cohort PCA', xlabel='PC1 (clipped-SDF units)', ylabel='PC2'); axes[0].legend()
    for name, probabilities in (('Shape', analysis['held_out_probabilities']), ('Joint-region volume', analysis['volume_only_probabilities'])):
        fpr, tpr, _ = roc_curve(labels, probabilities); axes[1].plot(fpr, tpr, label=name)
    axes[1].plot([0, 1], [0, 1], '--', color='gray'); axes[1].set(title='Held-out participant ROC', xlabel='False positive rate', ylabel='Sensitivity'); axes[1].legend()
    axes[2].bar(np.arange(1, len(pca.explained_variance_ratio_)+1), 100*pca.explained_variance_ratio_)
    axes[2].set(title='Descriptive shape modes', xlabel='Mode', ylabel='Explained variance (%)')
    index = difference_field.shape[0]//2
    limit = max(.1, float(np.max(np.abs(difference_field))))
    heat = axes[3].imshow(np.ma.masked_where(~reference['feature_mask'][index], difference_field[index]),
        cmap='coolwarm', vmin=-limit, vmax=limit, origin='lower')
    axes[3].set(title='Patient − control SDF; central slice'); fig.colorbar(heat, ax=axes[3], label='mm; descriptive')
    fig.tight_layout(); fig.savefig(out/'comparison.png', dpi=140); plt.close(fig)
    figure = plt.figure(figsize=(14, 5))
    panels = [('Mean patches: C blue / P orange', [('mean_control', '#1478b8'), ('mean_patient', '#dc7621')]),
              ('Mode 1: −2 SD purple / +2 SD green', [('mode1_minus2sd', '#8256ad'), ('mode1_plus2sd', '#249b76')]),
              ('Mode 2: −2 SD purple / +2 SD green', [('mode2_minus2sd', '#8256ad'), ('mode2_plus2sd', '#249b76')])]
    centre = reference['origin'] + (np.asarray(geometry.GetSize())-1)*reference['spacing']/2
    extent = max(np.asarray(geometry.GetSize())*reference['spacing'])/2
    for index, (title, items) in enumerate(panels):
        axes3d = figure.add_subplot(1, 3, index+1, projection='3d')
        for name, color in items:
            if name in meshes and len(meshes[name][1]):
                points, faces = meshes[name]
                axes3d.plot_trisurf(points[:, 0], points[:, 1], points[:, 2], triangles=faces,
                                    color=color, alpha=.5, linewidth=0, antialiased=True)
        axes3d.set(title=title, xlabel='LPS x (mm)', ylabel='y (mm)', zlabel='z (mm)',
                   xlim=(centre[0]-extent, centre[0]+extent), ylim=(centre[1]-extent, centre[1]+extent),
                   zlim=(centre[2]-extent, centre[2]+extent))
        axes3d.set_box_aspect((1, 1, 1)); axes3d.view_init(elev=22, azim=35)
    figure.suptitle('Descriptive implicit shape surfaces; no vertex-wise significance or topology guarantee')
    figure.tight_layout(); figure.savefig(out/'shape_surfaces.png', dpi=140); plt.close(figure)
