// Fast NGF warp-then-gradient adjoint accumulation must reproduce the serial
// reference derivative (rounding-level) and be bitwise thread-count invariant.
#include "../Metrics/NGF/NGFImageMetric/NGFImageToImageMetric/Code/itkNormalizedGradientFieldImageToImageMetric.h"
#include <itkAffineTransform.h>
#include <itkBSplineTransform.h>
#include <itkImageRegionIterator.h>
#include <itkLinearInterpolateImageFunction.h>
#include <itkSimilarity3DTransform.h>
#include <itkVersorRigid3DTransform.h>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

namespace
{
using Image = itk::Image<float, 3>;
using NGFMetric = itk::NormalizedGradientFieldImageToImageMetric<Image, Image>;
using BSpline = itk::BSplineTransform<double, 3, 3>;

Image::DirectionType Oblique(double angle)
{
    auto rotation = itk::VersorRigid3DTransform<double>::New();
    itk::Versor<double> versor;
    itk::Vector<double, 3> axis;
    axis[0] = 0.3;
    axis[1] = 1.0;
    axis[2] = 0.2;
    versor.Set(axis, angle);
    rotation->SetRotation(versor);
    return rotation->GetMatrix();
}

Image::Pointer MakeImage(unsigned int n, const Image::SpacingType &spacing,
                         const Image::DirectionType &direction, double shift)
{
    auto image = Image::New();
    Image::SizeType size;
    size.Fill(n);
    image->SetRegions(size);
    image->SetSpacing(spacing);
    Image::PointType origin;
    origin[0] = -0.5 * n * spacing[0] + shift;
    origin[1] = -0.5 * n * spacing[1];
    origin[2] = -0.5 * n * spacing[2];
    image->SetOrigin(origin);
    image->SetDirection(direction);
    image->Allocate();
    itk::ImageRegionIterator<Image> it(image, image->GetLargestPossibleRegion());
    for (it.GoToBegin(); !it.IsAtEnd(); ++it)
    {
        Image::PointType p;
        image->TransformIndexToPhysicalPoint(it.GetIndex(), p);
        const double r2 = (p[0] - 2) * (p[0] - 2) / 64.0 + p[1] * p[1] / 100.0 + (p[2] + 1) * (p[2] + 1) / 49.0;
        it.Set(static_cast<float>((r2 < 1.0 ? 100.0 : 20.0) + 10.0 * std::sin(0.3 * p[0]) +
                                  5.0 * std::cos(0.21 * p[1] + 0.1 * p[2])));
    }
    return image;
}

BSpline::Pointer MakeBSpline(const Image *fixed)
{
    auto transform = BSpline::New();
    BSpline::PhysicalDimensionsType dimensions;
    for (unsigned int a = 0; a < 3; ++a)
        dimensions[a] = fixed->GetSpacing()[a] * (fixed->GetLargestPossibleRegion().GetSize()[a] - 1);
    BSpline::MeshSizeType mesh;
    mesh.Fill(4);
    transform->SetTransformDomainOrigin(fixed->GetOrigin());
    transform->SetTransformDomainPhysicalDimensions(dimensions);
    transform->SetTransformDomainMeshSize(mesh);
    transform->SetTransformDomainDirection(fixed->GetDirection());
    auto parameters = transform->GetParameters();
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> uniform(-1.5, 1.5);
    for (unsigned int i = 0; i < parameters.Size(); ++i)
        parameters[i] = uniform(rng);
    transform->SetParametersByValue(parameters);
    return transform;
}

NGFMetric::DerivativeType Derivative(const Image *fixed, const Image *moving,
                                     itk::Transform<double, 3, 3> *transform,
                                     bool reference, unsigned int threads,
                                     double *valueOut = nullptr)
{
    auto metric = NGFMetric::New();
    metric->SetFixedImage(fixed);
    metric->SetMovingImage(moving);
    metric->SetFixedImageRegion(fixed->GetLargestPossibleRegion());
    metric->SetTransform(transform);
    metric->SetInterpolator(itk::LinearInterpolateImageFunction<Image, double>::New());
    metric->SetFixedNoise(0.5);
    metric->SetMovingNoise(0.5);
    metric->SetNumberOfWorkUnits(threads);
    metric->SetReferenceAdjoint(reference);
    metric->SetUseBSplineGridCache(!reference);
    metric->Initialize();
    NGFMetric::MeasureType value;
    NGFMetric::DerivativeType derivative;
    metric->GetValueAndDerivative(transform->GetParameters(), value, derivative);
    if (!std::isfinite(value))
        throw std::runtime_error("non-finite NGF value");
    if (valueOut)
        *valueOut = value;
    return derivative;
}

void Check(const std::string &name, const Image *fixed, const Image *moving,
           itk::Transform<double, 3, 3> *transform)
{
    double referenceValue = 0.0, fastValue = 0.0;
    const auto reference = Derivative(fixed, moving, transform, true, 1, &referenceValue);
    const auto fast1 = Derivative(fixed, moving, transform, false, 1, &fastValue);
    const auto fast4 = Derivative(fixed, moving, transform, false, 4);
    // Cached B-spline warp is bitwise identical to ResampleImageFilter.
    if (referenceValue != fastValue)
        throw std::runtime_error(name + ": value differs from ITK resampler path");
    double maxReference = 0.0, maxError = 0.0;
    for (unsigned int i = 0; i < reference.Size(); ++i)
    {
        if (!std::isfinite(fast1[i]))
            throw std::runtime_error(name + ": non-finite fast derivative");
        if (fast1[i] != fast4[i])
            throw std::runtime_error(name + ": fast derivative depends on thread count at " +
                                     std::to_string(i));
        maxReference = std::max(maxReference, std::abs(reference[i]));
        maxError = std::max(maxError, std::abs(reference[i] - fast1[i]));
    }
    const double relative = maxError / std::max(1e-300, maxReference);
    std::cout << name << ": params=" << reference.Size() << " max|ref|=" << maxReference
              << " max relative diff=" << relative << std::endl;
    if (!(maxReference > 0.0) || relative > 1e-10)
        throw std::runtime_error(name + ": fast adjoint differs from reference");
}
// Grid cache reproduces BSplineTransform::TransformPoint bitwise at every grid voxel.
void CheckGridCache(const Image *grid, BSpline *transform)
{
    itk::BSplineGridPointCache<3> cache;
    cache.Update(transform, grid, 4);
    std::size_t inside = 0;
    for (std::size_t k = 0; k < cache.Size(); ++k)
    {
        BSpline::OutputPointType a, b;
        BSpline::WeightsType wa, wb;
        BSpline::ParameterIndexArrayType ia, ib;
        bool insideA, insideB;
        Image::PointType point;
        grid->TransformIndexToPhysicalPoint(grid->ComputeIndex(static_cast<Image::OffsetValueType>(k)), point);
        if (point != cache.Point(k))
            throw std::runtime_error("grid cache point mismatch");
        transform->TransformPoint(point, a, wa, ia, insideA);
        cache.TransformPoint(transform, k, b, wb, ib, insideB);
        if (insideA != insideB || a != b || (insideA && (wa != wb || ia != ib)))
            throw std::runtime_error("grid cache TransformPoint mismatch at " + std::to_string(k));
        inside += insideA;
    }
    if (inside == 0)
        throw std::runtime_error("grid cache test has no inside points");
    std::cout << "grid cache: " << inside << "/" << cache.Size() << " inside points bitwise equal" << std::endl;
}
} // namespace

int main()
{
    try
    {
        Image::SpacingType iso;
        iso.Fill(1.0);
        Image::SpacingType aniso;
        aniso[0] = 0.8;
        aniso[1] = 1.3;
        aniso[2] = 1.9;
        Image::DirectionType identity;
        identity.SetIdentity();

        // Same grid + identity-like transform: points on voxel knots.
        const auto fixedGrid = MakeImage(24, iso, identity, 0.0);
        const auto movingGrid = MakeImage(24, iso, identity, 1.0);
        auto affineIdentity = itk::AffineTransform<double, 3>::New();
        Check("affine identity (knots)", fixedGrid, movingGrid, affineIdentity);
        auto bsplineGrid = BSpline::New();
        {
            auto tmp = MakeBSpline(fixedGrid);
            bsplineGrid->SetFixedParameters(tmp->GetFixedParameters());
            bsplineGrid->SetIdentity();
        }
        Check("bspline identity (knots)", fixedGrid, movingGrid, bsplineGrid);

        // Oblique, anisotropic, different moving grid.
        const auto fixed = MakeImage(22, aniso, Oblique(0.35), 0.0);
        const auto moving = MakeImage(26, iso, Oblique(-0.2), 0.7);
        auto similarity = itk::Similarity3DTransform<double>::New();
        {
            auto p = similarity->GetParameters();
            p[0] = 0.03; p[1] = -0.05; p[2] = 0.02; p[3] = 1.2; p[4] = -0.8; p[5] = 0.5; p[6] = 1.04;
            similarity->SetParameters(p);
        }
        Check("similarity oblique", fixed, moving, similarity);
        auto affine = itk::AffineTransform<double, 3>::New();
        {
            auto p = affine->GetParameters();
            p[0] = 1.05; p[1] = 0.04; p[2] = -0.03; p[3] = 0.02; p[4] = 0.97; p[5] = 0.05;
            p[6] = -0.04; p[7] = 0.03; p[8] = 1.02; p[9] = 0.9; p[10] = -1.1; p[11] = 0.4;
            affine->SetParameters(p);
        }
        Check("affine oblique", fixed, moving, affine);
        auto bspline = MakeBSpline(fixed);
        CheckGridCache(fixed, bspline);
        CheckGridCache(moving, bspline); // partly outside the B-spline domain
        Check("bspline oblique", fixed, moving, bspline);
    }
    catch (const std::exception &e)
    {
        std::cerr << "FAILED: " << e.what() << std::endl;
        return 1;
    }
    std::cout << "ngf_adjoint_fast_regression passed" << std::endl;
    return 0;
}
