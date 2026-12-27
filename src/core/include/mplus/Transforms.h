#pragma once

#include "itkAffineTransform.h"
#include "itkBSplineTransform.h"
#include "itkCenteredTransformInitializer.h"
#include "itkMatrixOffsetTransformBase.h"
#include "itkSimilarity3DTransform.h"
#include "itkScaleLogarithmicTransform.h"
#include "itkVersorRigid3DTransform.h"

#include <cmath>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace mplus
{

enum class TransformKind
{
  Rigid,      // itk::VersorRigid3DTransform
  Similarity, // itk::Similarity3DTransform
  Affine,     // itk::AffineTransform
  SVF,        // cubic stationary velocity, scaling and squaring
  BSpline,    // itk::BSplineTransform, cubic
  Scale       // positive per-axis logarithmic scale correction; appended to preserve existing enum values
};

enum class Initializer
{
  Moments,  // CenteredTransformInitializer with moments (CLI default)
  Geometry, // CenteredTransformInitializer with image centres
  Identity
};

inline std::string ToString(TransformKind kind)
{
  switch (kind)
  {
    case TransformKind::Rigid: return "rigid";
    case TransformKind::Similarity: return "similarity";
    case TransformKind::Affine: return "affine";
    case TransformKind::Scale: return "scale";
    case TransformKind::BSpline: return "bspline";
    case TransformKind::SVF: return "svf";
  }
  return "unknown";
}

using LinearTransform = itk::MatrixOffsetTransformBase<double, 3, 3>;
using BSplineTransform = itk::BSplineTransform<double, 3, 3>;

inline LinearTransform::Pointer MakeLinearTransform(TransformKind kind)
{
  switch (kind)
  {
    case TransformKind::Rigid: return itk::VersorRigid3DTransform<double>::New().GetPointer();
    case TransformKind::Similarity: return itk::Similarity3DTransform<double>::New().GetPointer();
    case TransformKind::Affine: return itk::AffineTransform<double, 3>::New().GetPointer();
    case TransformKind::Scale: case TransformKind::BSpline: case TransformKind::SVF: break;
  }
  if(kind==TransformKind::Scale)throw std::invalid_argument("MakeLinearTransform: scale uses its dedicated stage implementation");
  throw std::invalid_argument("MakeLinearTransform: not a linear transform kind");
}

// Copies centre, matrix and offset; throws when the target cannot represent the source.
inline void CopyLinearTransform(const LinearTransform * source, LinearTransform * target)
{
  target->SetIdentity();
  target->SetCenter(source->GetCenter());
  try
  {
    target->SetMatrix(source->GetMatrix());
  }
  catch (const itk::ExceptionObject &)
  {
    throw std::invalid_argument(std::string("Cannot represent ") + source->GetNameOfClass() + " as " +
                                target->GetNameOfClass());
  }
  target->SetOffset(source->GetOffset());
}

template <typename TImage>
void InitializeLinearTransform(LinearTransform * transform, Initializer initializer, const TImage * fixed,
                               const TImage * moving)
{
  transform->SetIdentity();
  if (initializer == Initializer::Identity)
    return;
  const auto run = [&](auto * typed) {
    using T = std::remove_pointer_t<decltype(typed)>;
    auto init = itk::CenteredTransformInitializer<T, TImage, TImage>::New();
    init->SetTransform(typed);
    init->SetFixedImage(fixed);
    init->SetMovingImage(moving);
    if (initializer == Initializer::Moments)
      init->MomentsOn();
    else
      init->GeometryOn();
    init->InitializeTransform();
  };
  if (auto * t = dynamic_cast<itk::Similarity3DTransform<double> *>(transform))
    run(t);
  else if (auto * t = dynamic_cast<itk::VersorRigid3DTransform<double> *>(transform))
    run(t);
  else if (auto * t = dynamic_cast<itk::AffineTransform<double, 3> *>(transform))
    run(t);
  else
    throw std::invalid_argument("InitializeLinearTransform: unsupported transform");
}

// Optimizer scales as in the linear CLIs: translations use translationScale, others 1.
inline itk::OptimizerParameters<double> LinearScales(const LinearTransform * transform, double translationScale)
{
  itk::OptimizerParameters<double> scales(transform->GetNumberOfParameters());
  scales.Fill(1.0);
  const unsigned int n = transform->GetNumberOfParameters();
  const unsigned int first = dynamic_cast<const itk::Similarity3DTransform<double> *>(transform) ? 3 : n - 3;
  for (unsigned int i = first; i < first + 3; ++i)
    scales[i] = translationScale;
  return scales;
}

// Max physical displacement (mm) over the fixed-image corners and centre per unit change of each
// parameter, raised to `power` (2 for RSGD, which divides the gradient by the scale; 1 for
// vnl optimizers, which optimize parameter * scale). Same idea as ITK v4
// RegistrationParameterScalesFromPhysicalShift.
template <typename TImage>
itk::OptimizerParameters<double> PhysicalShiftScales(const itk::Transform<double,3,3> * transform, const TImage * fixed,
                                                     unsigned int power)
{
  const auto region = fixed->GetLargestPossibleRegion();
  std::vector<itk::Point<double, 3>> points;
  for (unsigned int corner = 0; corner <= 8; ++corner)
  {
    itk::ContinuousIndex<double, 3> index;
    for (unsigned int d = 0; d < 3; ++d)
      index[d] = region.GetIndex()[d] + (corner == 8 ? 0.5 * (region.GetSize()[d] - 1)
                                                      : ((corner >> d) & 1u) * (region.GetSize()[d] - 1.0));
    itk::Point<double, 3> p;
    fixed->TransformContinuousIndexToPhysicalPoint(index, p);
    points.push_back(p);
  }
  const auto base = transform->GetParameters();
  const double delta = 1e-3;
  itk::OptimizerParameters<double> scales(base.size());
  auto moved = transform->Clone();
  for (unsigned int i = 0; i < base.size(); ++i)
  {
    auto p = base;
    p[i] += delta;
    moved->SetParameters(p);
    double shift = 0.0;
    for (const auto & x : points)
      shift = std::max(shift, (moved->TransformPoint(x) - transform->TransformPoint(x)).GetNorm() / delta);
    if (!(shift > 0.0))
      throw std::runtime_error("PhysicalShiftScales: parameter " + std::to_string(i) + " has no effect");
    scales[i] = std::pow(shift, static_cast<double>(power));
  }
  return scales;
}

// Legacy preserves the historical coefficient-count/domain mismatch. ExactSpacing uses
// mesh intervals (not coefficient count) to obtain the requested physical knot spacing.
enum class BSplineGridGeometry { Legacy, ExactSpacing };
template <typename TImage>
BSplineTransform::Pointer MakeBSplineTransform(const TImage * image, double gridSpacing, unsigned int borderKnots,
                                               double marginMM = 0.0, BSplineGridGeometry geometry = BSplineGridGeometry::Legacy)
{
  if (!std::isfinite(gridSpacing) || !(gridSpacing > 0.0) || !std::isfinite(marginMM) || marginMM < 0)
    throw std::invalid_argument("MakeBSplineTransform: grid spacing must be positive");
  constexpr unsigned int Dim = 3;
  constexpr unsigned int SplineOrder = 3;
  const auto spacing = image->GetSpacing();
  const auto origin = image->GetOrigin();
  const auto direction = image->GetDirection();
  const auto size = image->GetLargestPossibleRegion().GetSize();

  BSplineTransform::PhysicalDimensionsType dimensions;
  BSplineTransform::MeshSizeType meshSize;
  for (unsigned int i = 0; i < Dim; ++i)
  {
    const double extent = spacing[i] * (size[i] - 1) + 2.0 * marginMM;
    const unsigned int imageKnots = static_cast<unsigned int>(std::ceil(extent / gridSpacing)) + 1;
    const unsigned int knots = imageKnots + 2 * borderKnots;
    dimensions[i] = (knots - 1) * gridSpacing;
    meshSize[i] = geometry == BSplineGridGeometry::Legacy
                    ? (knots > SplineOrder ? knots - SplineOrder : 1)
                    : std::max(1u, knots - 1);
    if (geometry == BSplineGridGeometry::ExactSpacing)
      dimensions[i] = meshSize[i] * gridSpacing;
  }

  BSplineTransform::OriginType centre, domainOrigin;
  for (unsigned int j = 0; j < Dim; ++j)
  {
    centre[j] = origin[j];
    for (unsigned int i = 0; i < Dim; ++i)
      centre[j] += direction[j][i] * spacing[i] *
                   ((geometry == BSplineGridGeometry::ExactSpacing ? image->GetLargestPossibleRegion().GetIndex()[i] : 0) + (size[i] - 1) * 0.5);
  }
  for (unsigned int j = 0; j < Dim; ++j)
  {
    domainOrigin[j] = centre[j];
    for (unsigned int i = 0; i < Dim; ++i)
      domainOrigin[j] -= direction[j][i] * dimensions[i] * 0.5;
  }

  auto transform = BSplineTransform::New();
  transform->SetTransformDomainOrigin(domainOrigin);
  transform->SetTransformDomainPhysicalDimensions(dimensions);
  transform->SetTransformDomainMeshSize(meshSize);
  transform->SetTransformDomainDirection(direction);
  transform->SetIdentity();
  return transform;
}

} // namespace mplus
