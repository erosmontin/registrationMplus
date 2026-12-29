"""Optional external-map checks. No external registration package is imported."""
import itertools
import numpy as np


def load_polaffini_displacement(path, reference, *, representation, point_direction,
                               coordinates, units):
    """Check a Polaffini ``-ot`` full displacement export, then use native I/O.

    Required declarations are caller assertions, not properties inferred from a
    vector image header. ``-otp`` is velocity and ``-ota`` is only one component;
    neither is accepted. The returned exact map has not been fitted to a spline.
    Polaffini is neither imported nor a required installation dependency.
    """
    if (representation, point_direction, coordinates, units) != (
            'full_displacement', 'fixed_to_moving', 'LPS', 'mm'):
        raise ValueError('Require full_displacement, fixed_to_moving, LPS, mm; '
                         'partial affine/SVF, reverse maps and undeclared conventions reject')
    import SimpleITK as sitk
    from . import _image, read_transform, jacobian_determinants
    field = sitk.ReadImage(str(path))
    if field.GetDimension() != 3 or field.GetNumberOfComponentsPerPixel() != 3:
        raise ValueError('Full displacement must be a 3-D image of three world-vector components')
    if not np.isfinite(sitk.GetArrayViewFromImage(field)).all():
        raise ValueError('Displacement contains nonfinite values')
    fixed = _image(reference).to_sitk()
    if any(n < 2 for n in fixed.GetSize() + field.GetSize()):
        raise ValueError('External displacement requires nondegenerate 3-D domains')
    # Both domains are convex physical parallelepipeds; corner containment checks
    # the complete reference domain, not just its center. Vector units are world mm.
    for index in itertools.product(*[(0, n-1) for n in fixed.GetSize()]):
        point = fixed.TransformIndexToPhysicalPoint(index)
        q = field.TransformPhysicalPointToContinuousIndex(point)
        if any(v < -1e-8 or v > n-1+1e-8 for v, n in zip(q, field.GetSize())):
            raise ValueError('Displacement does not cover the complete fixed reference domain')
    transform = read_transform(path)
    size = tuple(min(4, n) for n in fixed.GetSize())
    grid = sitk.Image(size, sitk.sitkFloat32)
    grid.SetOrigin(fixed.GetOrigin()); grid.SetDirection(fixed.GetDirection())
    grid.SetSpacing(tuple(s*(n-1)/(m-1) for s,n,m in zip(fixed.GetSpacing(),fixed.GetSize(),size)))
    points = np.array([grid.TransformIndexToPhysicalPoint(i) for i in itertools.product(*[range(n) for n in size])])
    oracle = sitk.DisplacementFieldTransform(sitk.Cast(field, sitk.sitkVectorFloat64))
    errors = np.linalg.norm(transform.transform_points(points) - np.array([oracle.TransformPoint(p) for p in points]), axis=1)
    if not np.isfinite(errors).all() or errors.max() > 1e-6:
        raise ValueError('Native/SimpleITK physical-map parity exceeds 1e-6 mm')
    jacobian = jacobian_determinants(transform, grid).array
    if not np.isfinite(jacobian).all() or np.any(jacobian <= 0):
        raise ValueError('Full displacement has undefined/nonpositive sampled physical Jacobians')
    return transform, {'representation': representation, 'point_direction': point_direction,
        'coordinates': coordinates, 'units': units, 'conventions_are_caller_declarations': True,
        'complete_reference_covered': True, 'validation_probes': len(points),
        'native_sitk_max_mm': float(errors.max()), 'minimum_sampled_jacobian': float(jacobian.min()),
        'approximation': False, 'scope': 'Finite field coverage and sampled import checks; '
        'not anatomical acceptance, a verified inverse, or global topology. Preserve normal native QC.'}
