#include "../Metrics/Mplus/itkMplus.h"
#include <itkAffineTransform.h>
#include <itkBSplineTransform.h>
#include <itkCentralDifferenceImageFunction.h>
#include <itkImageRegionIterator.h>
#include <itkBSplineInterpolateImageFunction.h>
#include <itkImageMaskSpatialObject.h>
#include <itkSimilarity3DTransform.h>
#include <itkTranslationTransform.h>
#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace
{
using Image = itk::Image<float, 3>;
using MaskImage = itk::Image<unsigned char, 3>;
using Metric = itk::Mplus<Image, Image>;
using MaskObject = itk::ImageMaskSpatialObject<3>;

void CheckPhysicalRampGradient()
{
    auto image = Image::New();
    Image::SizeType size;
    size.Fill(9);
    image->SetRegions(size);
    Image::SpacingType spacing;
    spacing[0] = 0.7;
    spacing[1] = 1.4;
    spacing[2] = 2.2;
    image->SetSpacing(spacing);
    Image::PointType origin;
    origin[0] = 3.0;
    origin[1] = -8.0;
    origin[2] = 5.0;
    image->SetOrigin(origin);
    Image::DirectionType direction;
    direction.SetIdentity();
    direction[0][0] = std::cos(0.31);
    direction[0][1] = -std::sin(0.31);
    direction[1][0] = std::sin(0.31);
    direction[1][1] = std::cos(0.31);
    image->SetDirection(direction);
    image->Allocate();

    itk::ImageRegionIterator<Image> it(image, image->GetLargestPossibleRegion());
    for (it.GoToBegin(); !it.IsAtEnd(); ++it)
    {
        Image::PointType point;
        image->TransformIndexToPhysicalPoint(it.GetIndex(), point);
        it.Set(static_cast<float>(point[0] + 2.0 * point[1] - 0.5 * point[2]));
    }

    using Derivative = itk::CentralDifferenceImageFunction<Image, double>;
    auto derivative = Derivative::New();
    derivative->UseImageDirectionOn();
    derivative->SetInputImage(image);
    Image::IndexType index;
    index.Fill(4);
    Image::PointType point;
    image->TransformIndexToPhysicalPoint(index, point);
    const auto gradient = derivative->Evaluate(point);
    const double expected[3] = {1.0, 2.0, -0.5};
    for (unsigned int axis = 0; axis < 3; ++axis)
        if (std::abs(gradient[axis] - expected[axis]) > 1e-5)
            throw std::runtime_error("Physical-ramp gradient orientation mismatch");
}

Image::Pointer MakeImage(bool moving, bool physicalGeometry = true)
{
    auto image = Image::New();
    Image::SizeType size;
    size.Fill(24);
    image->SetRegions(size);
    if (physicalGeometry)
    {
        Image::SpacingType spacing;
        spacing[0] = 0.8;
        spacing[1] = 1.3;
        spacing[2] = 1.9;
        image->SetSpacing(spacing);
        Image::PointType origin;
        origin[0] = 11.0;
        origin[1] = -7.0;
        origin[2] = 4.0;
        image->SetOrigin(origin);
        Image::DirectionType direction;
        direction.SetIdentity();
        direction[0][0] = std::cos(0.2);
        direction[0][1] = -std::sin(0.2);
        direction[1][0] = std::sin(0.2);
        direction[1][1] = std::cos(0.2);
        image->SetDirection(direction);
    }
    image->Allocate();

    itk::ImageRegionIterator<Image> it(image, image->GetLargestPossibleRegion());
    for (it.GoToBegin(); !it.IsAtEnd(); ++it)
    {
        Image::PointType point;
        image->TransformIndexToPhysicalPoint(it.GetIndex(), point);
        const double offset = moving ? 0.4 : 0.0;
        it.Set(static_cast<float>(
            std::sin(0.11 * (point[0] - offset)) +
            std::cos(0.07 * (point[1] + offset)) +
            0.3 * std::sin(0.13 * (point[2] - offset))));
    }
    return image;
}

MaskObject::Pointer MakeMask(const Image *reference)
{
    auto image = MaskImage::New();
    image->CopyInformation(reference);
    image->SetRegions(reference->GetLargestPossibleRegion());
    image->Allocate();
    image->FillBuffer(0);

    itk::ImageRegionIterator<MaskImage> it(image, image->GetLargestPossibleRegion());
    for (it.GoToBegin(); !it.IsAtEnd(); ++it)
    {
        const auto index = it.GetIndex();
        if (index[0] >= 3 && index[0] < 21 &&
            index[1] >= 3 && index[1] < 21 &&
            index[2] >= 3 && index[2] < 21)
            it.Set(1);
    }

    auto mask = MaskObject::New();
    mask->SetImage(image);
    return mask;
}

template <typename Transform>
void CheckDerivative(const std::string &name,
                     const Image *fixed,
                     const Image *moving,
                     typename Transform::Pointer transform,
                     unsigned int parameterIndex,
                     unsigned int numberOfThreads,
                     bool cacheBSplineWeights,
                     bool useMask)
{
    auto metric = Metric::New();
    auto interpolator = itk::BSplineInterpolateImageFunction<Image, double>::New();
    metric->SetFixedImage(fixed);
    metric->SetMovingImage(moving);
    metric->SetFixedImageRegion(fixed->GetLargestPossibleRegion());
    metric->SetTransform(transform);
    metric->SetInterpolator(interpolator);
    metric->SetNumberOfThreads(numberOfThreads);
    metric->SetUseCachingOfBSplineWeights(cacheBSplineWeights);
    if (useMask)
        metric->SetFixedImageMask(MakeMask(fixed));
    metric->SetSamplingSeed(42);
    metric->SetAlpha(0.0);
    metric->SetAlphaDerivative(0.0);
    metric->SetLambda(0.0);
    metric->SetLambdaDerivative(0.0);
    metric->SetNu(1.0);
    metric->SetNuDerivative(1.0);
    metric->SetMSENumberOfSamples(5000);
    metric->SetNGFNumberOfSamples(0);
    metric->SetNCNumberOfSamples(0);
    metric->SetGDNumberOfSamples(0);
    metric->SetNMINumberOfSamples(0);
    metric->Initialize();

    const auto parameters = transform->GetParameters();
    if (parameterIndex >= parameters.Size())
        throw std::runtime_error(name + " test parameter is out of range");
    Metric::MeasureType value;
    Metric::DerivativeType derivative;
    metric->GetValueAndDerivative(parameters, value, derivative);

    const double analytic = derivative[parameterIndex];
    double bestRelativeError = std::numeric_limits<double>::infinity();
    for (double step : {1e-2, 1e-3, 1e-4, 1e-5, 1e-6})
    {
        auto plus = parameters;
        auto minus = parameters;
        plus[parameterIndex] += step;
        minus[parameterIndex] -= step;
        const double numerical =
            (metric->GetValue(plus) - metric->GetValue(minus)) / (2.0 * step);
        const double scale = std::max({1e-8, std::abs(numerical), std::abs(analytic)});
        bestRelativeError = std::min(bestRelativeError, std::abs(analytic - numerical) / scale);
    }
    if (!std::isfinite(value) || !std::isfinite(analytic) || bestRelativeError > 2e-2)
        throw std::runtime_error(name + " Mplus MSE derivative step sweep mismatch"
                                 " (threads=" + std::to_string(numberOfThreads) +
                                 ", cached=" + std::to_string(cacheBSplineWeights) +
                                 ", masked=" + std::to_string(useMask) + ")");
}

template <typename Transform>
double CheckNGFDerivative(const Image *fixed,
                          const Image *moving,
                          double ngfSpacing,
                          double noiseCoefficient,
                          typename Transform::Pointer transform,
                          unsigned int parameterIndex,
                          bool checkFiniteDifference = true,
                          bool precomputeGradient = false)
{
    auto metric = Metric::New();
    auto interpolator = itk::BSplineInterpolateImageFunction<Image, double>::New();
    metric->SetFixedImage(fixed);
    metric->SetMovingImage(moving);
    metric->SetFixedImageRegion(fixed->GetLargestPossibleRegion());
    // The zero-filled vector resampler is nondifferentiable at its outer
    // support boundary, so precompute checks use interior points. Mplus derives
    // the NGF region from its overlap, so the inset must go through it.
    if (precomputeGradient)
        metric->SetOverlapPaddingMM(3.0);
    metric->SetTransform(transform);
    metric->SetInterpolator(interpolator);
    metric->SetNumberOfThreads(1);
    metric->SetSamplingSeed(42);
    metric->SetAlpha(0.0);
    metric->SetAlphaDerivative(0.0);
    metric->SetLambda(1.0);
    metric->SetLambdaDerivative(1.0);
    metric->SetNu(0.0);
    metric->SetNuDerivative(0.0);
    metric->SetRho(0.0);
    metric->SetRhoDerivative(0.0);
    metric->SetYota(0.0);
    metric->SetYotaDerivative(0.0);
    metric->SetSigma(0.0);
    metric->SetSigmaDerivative(0.0);
    metric->SetNGFNumberOfSamples(1000);
    metric->SetNGFPrecomputeGradient(precomputeGradient);
    metric->SetFixedEta(noiseCoefficient);
    metric->SetMovingEta(noiseCoefficient);
    auto spacing = Image::SpacingType{};
    spacing.Fill(ngfSpacing);
    metric->SetNGFSpacing(spacing);
    metric->Initialize();

    const auto parameters = transform->GetParameters();
    if (parameterIndex >= parameters.Size())
        throw std::runtime_error("NGF test parameter is out of range");
    Metric::MeasureType value;
    Metric::DerivativeType derivative;
    metric->GetValueAndDerivative(parameters, value, derivative);
    const double analytic = derivative[parameterIndex];
    for (unsigned int parameter = 0; parameter < derivative.Size(); ++parameter)
        if (!std::isfinite(derivative[parameter]))
            throw std::runtime_error("NGF transform derivative returned a non-finite value");
    if (!std::isfinite(value) || !std::isfinite(analytic))
        throw std::runtime_error("NGF transform derivative returned a non-finite value");
    if (!checkFiniteDifference && std::abs(analytic) <= 1e-12)
        throw std::runtime_error("B-spline eta derivative smoke test had no active coefficient");
    auto cacheProbe = parameters;
    cacheProbe[parameterIndex] += 0.1;
    Metric::MeasureType probeValue;
    Metric::DerivativeType probeDerivative;
    metric->GetValueAndDerivative(cacheProbe, probeValue, probeDerivative);
    Metric::MeasureType restoredValue;
    Metric::DerivativeType restoredDerivative;
    metric->GetValueAndDerivative(parameters, restoredValue, restoredDerivative);
    if (std::abs(restoredDerivative[parameterIndex] - analytic) >
        0.05 * std::max(1e-8, std::abs(analytic)))
        throw std::runtime_error("NGF derivative cache changes after one parameter round trip: " +
                                 std::to_string(analytic) + " vs " +
                                 std::to_string(restoredDerivative[parameterIndex]));
    double bestRelativeError = std::numeric_limits<double>::infinity();
    double bestNumerical = std::numeric_limits<double>::quiet_NaN();
    if (checkFiniteDifference)
    {
        for (double step : {1e-1, 1e-2, 1e-3, 1e-4, 1e-5})
        {
            auto plus = parameters;
            auto minus = parameters;
            plus[parameterIndex] += step;
            minus[parameterIndex] -= step;
            const double numerical =
                (metric->GetValue(plus) - metric->GetValue(minus)) / (2.0 * step);
            const double scale = std::max({1e-8, std::abs(numerical), std::abs(analytic)});
            const double relativeError = std::abs(analytic - numerical) / scale;
            if (relativeError < bestRelativeError)
            {
                bestRelativeError = relativeError;
                bestNumerical = numerical;
            }
        }
    }
    if (checkFiniteDifference)
    {
        constexpr double derivativeTolerance = 0.12;
        if (bestRelativeError > derivativeTolerance)
            throw std::runtime_error("NGF physical-coordinate derivative step sweep mismatch"
                                     " (noise=" + std::to_string(noiseCoefficient) +
                                     ", best relative error=" +
                                     std::to_string(bestRelativeError) +
                                     ", analytic=" + std::to_string(analytic) +
                                     ", numerical=" + std::to_string(bestNumerical) + ")");
    }

    auto shifted = parameters;
    shifted[parameterIndex] += 0.1;
    Metric::MeasureType shiftedValue;
    Metric::DerivativeType shiftedDerivative;
    metric->GetValueAndDerivative(shifted, shiftedValue, shiftedDerivative);

    Metric::MeasureType repeatedValue;
    Metric::DerivativeType repeatedDerivative;
    metric->GetValueAndDerivative(parameters, repeatedValue, repeatedDerivative);
    if (std::abs(repeatedValue - value) > 1e-6 ||
        repeatedDerivative.Size() != derivative.Size())
        throw std::runtime_error("NGF caches did not recover after a transform change: value " +
                                 std::to_string(value) + " vs " +
                                 std::to_string(repeatedValue));
    if (std::abs(repeatedDerivative[parameterIndex] - derivative[parameterIndex]) >
        0.05 * std::max(1e-8, std::abs(derivative[parameterIndex])))
        throw std::runtime_error("NGF derivative cache did not recover after a transform change: " +
                                 std::to_string(derivative[parameterIndex]) + " vs " +
                                 std::to_string(repeatedDerivative[parameterIndex]));
    return bestRelativeError;
}

template <typename Transform>
void CheckNamedNGFDerivative(const std::string &name,
                             const Image *fixed,
                             const Image *moving,
                             typename Transform::Pointer transform,
                             unsigned int parameterIndex,
                             bool precomputeGradient)
{
    const std::string label = "NGF " + name + " parameter " + std::to_string(parameterIndex) +
        (precomputeGradient ? " precompute" : " warp-then-gradient");
    try
    {
        const double error = CheckNGFDerivative<Transform>(
            fixed, moving, 1.0, 0.02, transform, parameterIndex, true, precomputeGradient);
        std::cout << label << ": best relative error " << error << std::endl;
    }
    catch (const std::exception &error)
    {
        throw std::runtime_error(label + ": " + error.what());
    }
}

Image::PointType ImageCenter(const Image *image)
{
    const auto region = image->GetLargestPossibleRegion();
    itk::ContinuousIndex<double, Image::ImageDimension> centerIndex;
    for (unsigned int axis = 0; axis < Image::ImageDimension; ++axis)
        centerIndex[axis] = region.GetIndex()[axis] +
            0.5 * (static_cast<double>(region.GetSize()[axis]) - 1.0);
    Image::PointType center;
    image->TransformContinuousIndexToPhysicalPoint(centerIndex, center);
    return center;
}

// Mplus gives the moving NGF grid the fixed grid's geometry, and the warped
// field (including its global eta) covers every fixed NGF voxel. Perturbations
// therefore keep every mapped voxel inside the linear interpolator buffer
// (+/-0.5 voxel); crossing that edge makes the objective discontinuous, and a
// finite difference across a jump does not measure the derivative. These values
// leave a margin of about 0.24 (similarity) and 0.34 (affine) NGF voxels.
itk::Similarity3DTransform<double>::Pointer MakeSimilarity(const Image *reference, bool perturbed)
{
    auto transform = itk::Similarity3DTransform<double>::New();
    transform->SetCenter(ImageCenter(reference));
    if (perturbed)
    {
        auto parameters = transform->GetParameters();
        parameters[0] = 0.002;
        parameters[1] = -0.0015;
        parameters[2] = 0.0025;
        parameters[3] = 0.08;
        parameters[4] = -0.06;
        parameters[5] = 0.05;
        parameters[6] = 1.004;
        transform->SetParameters(parameters);
    }
    return transform;
}

itk::AffineTransform<double, 3>::Pointer MakeAffine(const Image *reference, bool perturbed)
{
    auto transform = itk::AffineTransform<double, 3>::New();
    transform->SetCenter(ImageCenter(reference));
    if (perturbed)
    {
        auto parameters = transform->GetParameters();
        const double values[12] = {1.004, 0.003, -0.002,
                                   -0.0025, 0.996, 0.0015,
                                   0.002, -0.001, 1.002,
                                   0.08, -0.06, 0.05};
        for (unsigned int parameter = 0; parameter < 12; ++parameter)
            parameters[parameter] = values[parameter];
        transform->SetParameters(parameters);
    }
    return transform;
}

template <typename Transform>
double CheckDirectSmoothNGFDerivative(const std::string &name,
                                      const Image *fixed,
                                      const Image *moving,
                                      typename Transform::Pointer transform,
                                      unsigned int parameterIndex)
{
    using NGFMetric = itk::NormalizedGradientFieldImageToImageMetric<Image, Image>;
    auto metric = NGFMetric::New();
    metric->SetFixedImage(fixed);
    metric->SetMovingImage(moving);
    metric->SetFixedImageRegion(fixed->GetLargestPossibleRegion());
    metric->SetTransform(transform);
    metric->SetInterpolator(itk::BSplineInterpolateImageFunction<Image, double>::New());
    metric->SetFixedNoise(0.02);
    metric->SetMovingNoise(0.02);
    metric->Initialize();

    const auto parameters = transform->GetParameters();
    NGFMetric::MeasureType value;
    NGFMetric::DerivativeType derivative;
    metric->GetValueAndDerivative(parameters, value, derivative);
    const double analytic = derivative[parameterIndex];
    double bestRelativeError = std::numeric_limits<double>::infinity();
    double bestNumerical = std::numeric_limits<double>::quiet_NaN();
    for (double step : {1e-1, 1e-2, 1e-3, 1e-4, 1e-5})
    {
        auto plus = parameters;
        auto minus = parameters;
        plus[parameterIndex] += step;
        minus[parameterIndex] -= step;
        const double numerical =
            (metric->GetValue(plus) - metric->GetValue(minus)) / (2.0 * step);
        const double scale = std::max({1e-8, std::abs(numerical), std::abs(analytic)});
        const double relativeError = std::abs(analytic - numerical) / scale;
        if (relativeError < bestRelativeError)
        {
            bestRelativeError = relativeError;
            bestNumerical = numerical;
        }
    }
    const std::string label = "Direct NGF cubic-interpolator " + name + " parameter " +
        std::to_string(parameterIndex);
    if (!std::isfinite(value) || !std::isfinite(analytic) || std::abs(analytic) <= 1e-12 ||
        bestRelativeError > 0.12)
        throw std::runtime_error(label + " derivative mismatch (best relative error=" +
                                 std::to_string(bestRelativeError) + ", analytic=" +
                                 std::to_string(analytic) + ", numerical=" +
                                 std::to_string(bestNumerical) + ")");
    std::cout << label << ": best relative error " << bestRelativeError << std::endl;
    return bestRelativeError;
}

void CheckNGFDerivative(const Image *fixed,
                        const Image *moving,
                        double ngfSpacing,
                        double noiseCoefficient = 0.02,
                        bool precomputeGradient = false)
{
    using Transform = itk::TranslationTransform<double, 3>;
    CheckNGFDerivative<Transform>(
        fixed, moving, ngfSpacing, noiseCoefficient, Transform::New(), 0,
        true, precomputeGradient);
}

void CheckNMIDerivative(const Image *fixed, const Image *moving)
{
    using Transform = itk::TranslationTransform<double, 3>;
    auto metric = Metric::New();
    auto transform = Transform::New();
    auto interpolator = itk::BSplineInterpolateImageFunction<Image, double>::New();
    metric->SetFixedImage(fixed);
    metric->SetMovingImage(moving);
    metric->SetFixedImageRegion(fixed->GetLargestPossibleRegion());
    metric->SetTransform(transform);
    metric->SetInterpolator(interpolator);
    metric->SetNumberOfThreads(1);
    metric->SetSamplingSeed(42);
    metric->SetAlpha(0.0);
    metric->SetAlphaDerivative(0.0);
    metric->SetLambda(0.0);
    metric->SetLambdaDerivative(0.0);
    metric->SetNu(0.0);
    metric->SetNuDerivative(0.0);
    metric->SetRho(0.0);
    metric->SetRhoDerivative(0.0);
    metric->SetYota(0.0);
    metric->SetYotaDerivative(0.0);
    metric->SetSigma(1.0);
    metric->SetSigmaDerivative(1.0);
    metric->SetNMINumberOfSamples(2000);
    metric->SetNMIBinNumbers(32);
    metric->Initialize();

    const auto parameters = transform->GetParameters();
    Metric::MeasureType value;
    Metric::DerivativeType derivative;
    metric->GetValueAndDerivative(parameters, value, derivative);

    double bestRelativeError = std::numeric_limits<double>::infinity();
    for (double step : {1e-1, 1e-2, 1e-3, 1e-4})
    {
        auto plus = parameters;
        auto minus = parameters;
        plus[0] += step;
        minus[0] -= step;
        const double numerical =
            (metric->GetValue(plus) - metric->GetValue(minus)) / (2.0 * step);
        const double scale = std::max({1e-8, std::abs(numerical), std::abs(derivative[0])});
        bestRelativeError =
            std::min(bestRelativeError, std::abs(derivative[0] - numerical) / scale);
    }
    if (!std::isfinite(value) || !std::isfinite(derivative[0]) ||
        bestRelativeError > 5e-2)
        throw std::runtime_error("Mplus NMI derivative step sweep mismatch");
}

template <typename Transform>
void CheckMIDerivative(const std::string &name,
                       const Image *fixed,
                       const Image *moving,
                       typename Transform::Pointer transform,
                       unsigned int parameterIndex,
                       unsigned int numberOfThreads,
                       bool explicitPDFDerivatives)
{
    auto metric = Metric::New();
    auto interpolator = itk::BSplineInterpolateImageFunction<Image, double>::New();
    metric->SetFixedImage(fixed);
    metric->SetMovingImage(moving);
    metric->SetFixedImageRegion(fixed->GetLargestPossibleRegion());
    metric->SetTransform(transform);
    metric->SetInterpolator(interpolator);
    metric->SetNumberOfThreads(numberOfThreads);
    metric->SetSamplingSeed(42);
    metric->SetAlpha(1.0);
    metric->SetAlphaDerivative(1.0);
    metric->SetLambda(0.0);
    metric->SetLambdaDerivative(0.0);
    metric->SetNu(0.0);
    metric->SetNuDerivative(0.0);
    metric->SetRho(0.0);
    metric->SetRhoDerivative(0.0);
    metric->SetYota(0.0);
    metric->SetYotaDerivative(0.0);
    metric->SetSigma(0.0);
    metric->SetSigmaDerivative(0.0);
    metric->SetMANumberOfSamples(5000);
    metric->SetBinNumbers(32);
    metric->SetUseExplicitPDFDerivatives(explicitPDFDerivatives);
    metric->SetMSENumberOfSamples(0);
    metric->SetNGFNumberOfSamples(0);
    metric->SetNCNumberOfSamples(0);
    metric->SetGDNumberOfSamples(0);
    metric->SetNMINumberOfSamples(0);
    metric->Initialize();

    const auto parameters = transform->GetParameters();
    if (parameterIndex >= parameters.Size())
        throw std::runtime_error(name + " MI test parameter is out of range");
    Metric::MeasureType value;
    Metric::DerivativeType derivative;
    metric->GetValueAndDerivative(parameters, value, derivative);

    const double analytic = derivative[parameterIndex];
    double bestRelativeError = std::numeric_limits<double>::infinity();
    double bestNumerical = 0.0;
    for (double step : {1e-2, 1e-3, 1e-4, 1e-5})
    {
        auto plus = parameters;
        auto minus = parameters;
        plus[parameterIndex] += step;
        minus[parameterIndex] -= step;
        const double numerical =
            (metric->GetValue(plus) - metric->GetValue(minus)) / (2.0 * step);
        const double scale = std::max({1e-8, std::abs(numerical), std::abs(analytic)});
        const double relativeError = std::abs(analytic - numerical) / scale;
        if (relativeError < bestRelativeError)
        {
            bestRelativeError = relativeError;
            bestNumerical = numerical;
        }
    }
    const std::string label = "Mattes MI " + name + " parameter " +
        std::to_string(parameterIndex) + " (threads=" + std::to_string(numberOfThreads) +
        ", explicitPDF=" + std::to_string(explicitPDFDerivatives) + ")";
    if (!std::isfinite(value) || !std::isfinite(analytic) || std::abs(analytic) <= 1e-12 ||
        bestRelativeError > 2e-2)
        throw std::runtime_error(label + " derivative mismatch (best relative error=" +
                                 std::to_string(bestRelativeError) + ", analytic=" +
                                 std::to_string(analytic) + ", numerical=" +
                                 std::to_string(bestNumerical) + ")");
    std::cout << label << ": best relative error " << bestRelativeError << std::endl;
}

void CheckLinearMSEDerivative(const Image *fixed,
                              const Image *moving,
                              unsigned int numberOfThreads)
{
    using Transform = itk::TranslationTransform<double, 3>;
    auto metric = Metric::New();
    auto transform = Transform::New();
    auto interpolator = itk::LinearInterpolateImageFunction<Image, double>::New();
    Image::RegionType region;
    Image::IndexType start;
    start.Fill(3);
    Image::SizeType size;
    size.Fill(18);
    region.SetIndex(start);
    region.SetSize(size);
    metric->SetFixedImage(fixed);
    metric->SetMovingImage(moving);
    metric->SetFixedImageRegion(region);
    metric->SetTransform(transform);
    metric->SetInterpolator(interpolator);
    metric->SetNumberOfThreads(numberOfThreads);
    metric->SetSamplingSeed(42);
    metric->SetAlpha(0.0);
    metric->SetAlphaDerivative(0.0);
    metric->SetLambda(0.0);
    metric->SetLambdaDerivative(0.0);
    metric->SetNu(1.0);
    metric->SetNuDerivative(1.0);
    metric->SetRho(0.0);
    metric->SetRhoDerivative(0.0);
    metric->SetYota(0.0);
    metric->SetYotaDerivative(0.0);
    metric->SetSigma(0.0);
    metric->SetSigmaDerivative(0.0);
    metric->SetMSENumberOfSamples(5000);
    metric->SetMANumberOfSamples(0);
    metric->SetNGFNumberOfSamples(0);
    metric->SetNCNumberOfSamples(0);
    metric->SetGDNumberOfSamples(0);
    metric->SetNMINumberOfSamples(0);
    metric->Initialize();

    const auto parameters = transform->GetParameters();
    Metric::MeasureType value;
    Metric::DerivativeType derivative;
    metric->GetValueAndDerivative(parameters, value, derivative);
    for (unsigned int parameter = 0; parameter < parameters.Size(); ++parameter)
    {
        double bestRelativeError = std::numeric_limits<double>::infinity();
        for (double step : {1e-1, 1e-2, 1e-3, 1e-4})
        {
            auto plus = parameters;
            auto minus = parameters;
            plus[parameter] += step;
            minus[parameter] -= step;
            const double numerical =
                (metric->GetValue(plus) - metric->GetValue(minus)) / (2.0 * step);
            const double scale = std::max(
                {1e-8, std::abs(numerical), std::abs(derivative[parameter])});
            bestRelativeError = std::min(
                bestRelativeError,
                std::abs(derivative[parameter] - numerical) / scale);
        }
        if (bestRelativeError > 2e-2)
            throw std::runtime_error("Linear-interpolator MSE derivative mismatch for translation parameter " +
                                     std::to_string(parameter) + " (threads=" +
                                     std::to_string(numberOfThreads) + ")");
    }
}

itk::BSplineTransform<double, 3, 3>::Pointer MakeBSpline();

// Linear-interpolator MSE derivative for a nonidentity B-spline (sparse support path).
void CheckLinearMSEBSplineDerivative(const Image *fixed,
                                     const Image *moving,
                                     itk::BSplineTransform<double, 3, 3> *transform,
                                     unsigned int numberOfThreads)
{
    auto metric = Metric::New();
    metric->SetFixedImage(fixed);
    metric->SetMovingImage(moving);
    metric->SetFixedImageRegion(fixed->GetLargestPossibleRegion());
    metric->SetTransform(transform);
    metric->SetInterpolator(itk::LinearInterpolateImageFunction<Image, double>::New());
    metric->SetNumberOfThreads(numberOfThreads);
    metric->SetSamplingSeed(42);
    metric->SetAlpha(0.0);
    metric->SetAlphaDerivative(0.0);
    metric->SetLambda(0.0);
    metric->SetLambdaDerivative(0.0);
    metric->SetNu(1.0);
    metric->SetNuDerivative(1.0);
    metric->SetMSENumberOfSamples(5000);
    metric->SetMANumberOfSamples(0);
    metric->SetNGFNumberOfSamples(0);
    metric->SetNCNumberOfSamples(0);
    metric->SetGDNumberOfSamples(0);
    metric->SetNMINumberOfSamples(0);
    metric->Initialize();

    const auto parameters = transform->GetParameters();
    Metric::MeasureType value;
    Metric::DerivativeType derivative;
    metric->GetValueAndDerivative(parameters, value, derivative);
    const unsigned int perAxis = transform->GetNumberOfParametersPerDimension();
    for (unsigned int parameter : {129u, perAxis + 129u, 2 * perAxis + 129u, perAxis / 2, perAxis + perAxis / 2})
    {
        double bestRelativeError = std::numeric_limits<double>::infinity();
        for (double step : {1e-2, 1e-3, 1e-4})
        {
            auto plus = parameters;
            auto minus = parameters;
            plus[parameter] += step;
            minus[parameter] -= step;
            const double numerical =
                (metric->GetValue(plus) - metric->GetValue(minus)) / (2.0 * step);
            const double scale = std::max(
                {1e-8, std::abs(numerical), std::abs(derivative[parameter])});
            bestRelativeError = std::min(
                bestRelativeError,
                std::abs(derivative[parameter] - numerical) / scale);
        }
        std::cout << "Linear MSE B-spline parameter " << parameter << " (threads=" << numberOfThreads
                  << "): best relative error " << bestRelativeError << std::endl;
        if (bestRelativeError > 2e-2)
            throw std::runtime_error("Linear-interpolator MSE derivative mismatch for B-spline parameter " +
                                     std::to_string(parameter) + " (threads=" +
                                     std::to_string(numberOfThreads) + ")");
    }
}

itk::BSplineTransform<double, 3, 3>::Pointer MakeBSpline()
{
    using Transform = itk::BSplineTransform<double, 3, 3>;
    auto transform = Transform::New();
    Transform::PhysicalDimensionsType dimensions;
    dimensions[0] = 18.4;
    dimensions[1] = 29.9;
    dimensions[2] = 43.7;
    Transform::MeshSizeType mesh;
    mesh.Fill(3);
    Transform::OriginType origin;
    origin.Fill(0.0);
    Transform::DirectionType direction;
    direction.SetIdentity();
    transform->SetTransformDomainOrigin(origin);
    transform->SetTransformDomainPhysicalDimensions(dimensions);
    transform->SetTransformDomainMeshSize(mesh);
    transform->SetTransformDomainDirection(direction);
    transform->SetIdentity();
    return transform;
}
}

int main()
{
    CheckPhysicalRampGradient();
    const auto fixed = MakeImage(false);
    const auto moving = MakeImage(true);
    CheckNGFDerivative(fixed, moving, 1.0);
    CheckNGFDerivative(fixed, moving, 2.0);
    CheckNGFDerivative(MakeImage(false, false), MakeImage(true, false), 1.0);
    CheckNGFDerivative(MakeImage(false, false), MakeImage(true, false), 2.0);
    CheckNGFDerivative(fixed, moving, 1.0, 1.0);
    CheckNGFDerivative(fixed, moving, 1.0, 0.02, true);
    auto bspline = MakeBSpline();
    CheckNGFDerivative<itk::BSplineTransform<double, 3, 3>>(
        fixed, moving, 1.0, 0.02, bspline, 129);
    auto precomputedBSpline = MakeBSpline();
    CheckNGFDerivative<itk::BSplineTransform<double, 3, 3>>(
        fixed, moving, 1.0, 0.02, precomputedBSpline, 129, true, true);
    auto precomputedBSplineParameters = precomputedBSpline->GetParameters();
    precomputedBSplineParameters[129] = 0.2;
    precomputedBSpline->SetParameters(precomputedBSplineParameters);
    CheckNGFDerivative<itk::BSplineTransform<double, 3, 3>>(
        fixed, moving, 1.0, 0.02, precomputedBSpline, 129, true, true);

    auto precomputedTranslation = itk::TranslationTransform<double, 3>::New();
    auto translationParameters = precomputedTranslation->GetParameters();
    translationParameters[0] = 0.35;
    translationParameters[1] = -0.2;
    translationParameters[2] = 0.15;
    precomputedTranslation->SetParameters(translationParameters);
    CheckNGFDerivative<itk::TranslationTransform<double, 3>>(
        fixed, moving, 1.0, 0.02, precomputedTranslation, 0, true, true);

    using BSpline = itk::BSplineTransform<double, 3, 3>;
    using Similarity = itk::Similarity3DTransform<double>;
    using Affine = itk::AffineTransform<double, 3>;
    for (bool precompute : {false, true})
    {
        for (bool perturbed : {false, true})
        {
            const std::string state = perturbed ? "nonidentity" : "identity";
            for (unsigned int parameter : {0u, 3u, 6u})
                CheckNamedNGFDerivative<Similarity>(
                    "similarity " + state, fixed, moving,
                    MakeSimilarity(fixed, perturbed), parameter, precompute);
            for (unsigned int parameter : {1u, 4u, 9u})
                CheckNamedNGFDerivative<Affine>(
                    "affine " + state, fixed, moving,
                    MakeAffine(fixed, perturbed), parameter, precompute);

            const unsigned int perAxis = MakeBSpline()->GetNumberOfParametersPerDimension();
            const unsigned int bsplineParameters[3] = {129u, 129u + perAxis, 129u + 2u * perAxis};
            for (unsigned int parameter : bsplineParameters)
            {
                auto bsplineTransform = MakeBSpline();
                if (perturbed)
                {
                    auto parameters = bsplineTransform->GetParameters();
                    parameters[bsplineParameters[0]] = 0.2;
                    parameters[bsplineParameters[1]] = -0.15;
                    parameters[bsplineParameters[2]] = 0.1;
                    bsplineTransform->SetParameters(parameters);
                }
                CheckNamedNGFDerivative<BSpline>(
                    "B-spline " + state, fixed, moving, bsplineTransform, parameter, precompute);
            }
        }
    }

    CheckDirectSmoothNGFDerivative<itk::TranslationTransform<double, 3>>(
        "translation", fixed, moving, itk::TranslationTransform<double, 3>::New(), 0);
    auto smoothBSpline = MakeBSpline();
    auto smoothBSplineParameters = smoothBSpline->GetParameters();
    smoothBSplineParameters[129] = 0.2;
    smoothBSpline->SetParameters(smoothBSplineParameters);
    CheckDirectSmoothNGFDerivative<BSpline>("B-spline", fixed, moving, smoothBSpline, 129);
    CheckNMIDerivative(fixed, moving);
    // Mattes MI is checked away from grid-aligned identity only. At identity,
    // samples land on moving voxels; ITK 4.13 drops samples whose B-spline
    // interpolant exceeds the moving voxel range, so the legacy objective is
    // discontinuous there (documented in the milestone 01 report).
    for (bool explicitPDF : {true, false})
    {
        for (unsigned int threads : {1u, 2u})
        {
            auto translation = itk::TranslationTransform<double, 3>::New();
            auto translationParameters = translation->GetParameters();
            translationParameters[0] = 0.35;
            translationParameters[1] = -0.2;
            translationParameters[2] = 0.15;
            translation->SetParameters(translationParameters);
            CheckMIDerivative<itk::TranslationTransform<double, 3>>(
                "translation nonidentity", fixed, moving, translation, 0, threads, explicitPDF);
            for (unsigned int parameter : {0u, 3u, 6u})
                CheckMIDerivative<Similarity>(
                    "similarity nonidentity", fixed, moving,
                    MakeSimilarity(fixed, true), parameter, threads, explicitPDF);
            for (unsigned int parameter : {1u, 4u, 9u})
                CheckMIDerivative<Affine>(
                    "affine nonidentity", fixed, moving,
                    MakeAffine(fixed, true), parameter, threads, explicitPDF);
            const unsigned int perAxis = MakeBSpline()->GetNumberOfParametersPerDimension();
            const unsigned int bsplineParameters[3] = {129u, 129u + perAxis, 129u + 2u * perAxis};
            for (unsigned int parameter : bsplineParameters)
            {
                auto bsplineTransform = MakeBSpline();
                auto parameters = bsplineTransform->GetParameters();
                parameters[bsplineParameters[0]] = 0.2;
                parameters[bsplineParameters[1]] = -0.15;
                parameters[bsplineParameters[2]] = 0.1;
                bsplineTransform->SetParameters(parameters);
                CheckMIDerivative<BSpline>(
                    "B-spline nonidentity", fixed, moving, bsplineTransform, parameter,
                    threads, explicitPDF);
            }
        }
    }
    CheckLinearMSEDerivative(fixed, moving, 1);
    CheckLinearMSEDerivative(fixed, moving, 2);
    CheckLinearMSEDerivative(MakeImage(false, false), MakeImage(true, false), 1);
    for (unsigned int threads : {1u, 2u})
    {
        auto bsplineMSE = MakeBSpline();
        auto bsplineMSEParameters = bsplineMSE->GetParameters();
        for (unsigned int i = 0; i < bsplineMSEParameters.Size(); ++i)
            bsplineMSEParameters[i] = 0.3 * std::sin(0.7 * i);
        bsplineMSE->SetParameters(bsplineMSEParameters);
        CheckLinearMSEBSplineDerivative(fixed, moving, bsplineMSE, threads);
    }

    for (unsigned int threads : {1u, 2u})
    {
        for (bool cache : {false, true})
        {
            const bool useMask = threads == 2 && cache;
            auto translation = itk::TranslationTransform<double, 3>::New();
            translation->SetIdentity();
            CheckDerivative<itk::TranslationTransform<double, 3>>(
                "translation", fixed, moving, translation, 0, threads, cache, useMask);

            auto similarity = itk::Similarity3DTransform<double>::New();
            similarity->SetIdentity();
            CheckDerivative<itk::Similarity3DTransform<double>>(
                "similarity", fixed, moving, similarity, 3, threads, cache, useMask);

            auto affine = itk::AffineTransform<double, 3>::New();
            affine->SetIdentity();
            CheckDerivative<itk::AffineTransform<double, 3>>(
                "affine", fixed, moving, affine, 9, threads, cache, useMask);

            auto bspline = MakeBSpline();
            CheckDerivative<itk::BSplineTransform<double, 3, 3>>(
                "B-spline", fixed, moving, bspline,
                bspline->GetParameters().Size() / 2, threads, cache, useMask);
        }
    }
}
