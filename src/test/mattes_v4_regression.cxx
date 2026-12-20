#include "mplus/Config.h"
#include "mplus/Registration.h"
#include "core_phantom.h"
#include <itkImageMaskSpatialObject.h>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <sys/resource.h>

namespace
{
using Image = itk::Image<double, 3>;
using Metric = itk::Mplus<Image, Image>;

void Require(bool condition, const std::string & message)
{
  if (!condition)
    throw std::runtime_error(message);
}

Image::Pointer Polynomial(bool moving, bool oblique = false)
{
  auto image = phantom::Allocate<Image>(28, 1.0, itk::Matrix<double, 3, 3>::GetIdentity());
  Image::SpacingType spacing{ { 1.0, 2.0, 4.0 } };
  image->SetSpacing(spacing);
  Image::DirectionType direction;
  direction.SetIdentity();
  if (oblique)
  {
    direction[0][0] = direction[1][1] = std::cos(0.2);
    direction[1][0] = std::sin(0.2);
    direction[0][1] = -std::sin(0.2);
  }
  image->SetDirection(direction);
  for (itk::ImageRegionIterator<Image> it(image, image->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
  {
    const auto i = it.GetIndex();
    const double x = i[0] + (moving ? 0.35 : 0), y = i[1], z = i[2];
    it.Set(x + 0.7 * y + 0.3 * z + 0.02 * x * y + 0.01 * y * z);
  }
  return image;
}

Metric::Pointer MakeMetric(Image * fixed, Image * moving, itk::Transform<double, 3, 3> * transform,
                           bool v4, unsigned int threads)
{
  auto metric = Metric::New();
  mplus::MetricSettings settings;
  settings.mattesV4 = v4;
  settings.miBins = 24;
  settings.threads = threads;
  settings.computeOverlap = false;
  settings.mi = { 0.7, 0.7, 0.12 };
  mplus::ConfigureMetric(metric.GetPointer(), settings, fixed->GetBufferedRegion().GetNumberOfPixels(),
                         fixed->GetSpacing());
  // Keep all sampled points away from interpolation and support boundaries.
  using Mask = itk::Image<unsigned char, 3>;
  auto maskImage = Mask::New();
  maskImage->CopyInformation(fixed);
  maskImage->SetRegions(fixed->GetBufferedRegion());
  maskImage->Allocate();
  for (itk::ImageRegionIterator<Mask> it(maskImage, maskImage->GetBufferedRegion()); !it.IsAtEnd(); ++it)
  {
    const auto i = it.GetIndex();
    it.Set(i[0] >= 4 && i[0] < 24 && i[1] >= 4 && i[1] < 24 && i[2] >= 4 && i[2] < 24);
  }
  auto mask = itk::ImageMaskSpatialObject<3>::New();
  mask->SetImage(maskImage);
  metric->SetFixedImageMask(mask);
  metric->SetFocusROISamplingBoost(1.0);
  metric->SetFixedImage(fixed);
  metric->SetMovingImage(moving);
  metric->SetTransform(transform);
  metric->SetInterpolator(itk::LinearInterpolateImageFunction<Image, double>::New());
  metric->SetFixedImageRegion(fixed->GetBufferedRegion());
  metric->Initialize();
  return metric;
}

void Numerical(const std::string & name, Image * fixed, Image * moving,
               itk::Transform<double, 3, 3> * transform, unsigned int parameter, bool exactPointParity = true)
{
  auto p = transform->GetParameters();
  p[parameter] += parameter == 0 ? 0.001 : 0.27;
  Metric::DerivativeType reference;
  double referenceValue = 0;
  for (bool v4 : { false, true })
  {
    auto metric = MakeMetric(fixed, moving, transform, v4, 2);
    double value;
    Metric::DerivativeType derivative;
    metric->GetValueAndDerivative(p, value, derivative);
    const double step = parameter == 0 ? 1e-5 : 1e-3;
    for (double h : { step, step / 10 })
    {
      auto plus = p, minus = p;
      plus[parameter] += h;
      minus[parameter] -= h;
      const double fd = (metric->GetValue(plus) - metric->GetValue(minus)) / (2 * h);
      const double error = std::abs(fd - derivative[parameter]);
      std::cout << name << " v4=" << v4 << " h=" << h << " fd=" << fd
                << " analytic=" << derivative[parameter] << " abs_error=" << error << '\n';
      Require(error < 2e-6, name + ": derivative sign/scale mismatch");
      Require(std::abs(fd) > 1e-8, name + ": inactive finite-difference probe");
    }
    if (!v4)
    {
      reference = derivative;
      referenceValue = value;
    }
    else
    {
      std::cout << name << " value_delta=" << value - referenceValue
                << " derivative_delta=" << (derivative - reference).two_norm() << '\n';
      // ITK v4 sparse PointSet stores float coordinates. Exact parity is only
      // expected on exactly representable sample points, not on oblique grids.
      if (exactPointParity)
      {
        Require(std::abs(value - referenceValue) < 1e-9, name + ": changed sampled objective");
        Require((derivative - reference).two_norm() < 1e-8, name + ": changed derivative");
      }
      auto serial = MakeMetric(fixed, moving, transform, true, 1);
      Metric::DerivativeType d1;
      double v1;
      serial->GetValueAndDerivative(p, v1, d1);
      Require(std::abs(value - v1) < 1e-10 && (d1 - derivative).two_norm() < 1e-8,
              "v4 thread/seed reproducibility");
      metric->SetAlphaDerivative(0.2);
      metric->GetValueAndDerivative(p, v1, d1);
      Require(std::abs(value - v1) < 1e-10 && (d1 - derivative * (0.2 / 0.7)).two_norm() < 1e-8,
              "independent derivative weight");
    }
  }
}

phantom::Point Deformation(const phantom::Point & p)
{
  auto q = p;
  q[0] += 2.0 + 0.8 * std::exp(-(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) / 128.0);
  return q;
}

double Recovery(const itk::Transform<double, 3, 3> * transform)
{
  double error = 0;
  unsigned int count = 0;
  for (double x = -12; x <= 12; x += 4)
    for (double y = -8; y <= 8; y += 4)
      for (double z = -8; z <= 8; z += 4)
      {
        phantom::Point p{ { x, y, z } };
        error += transform->TransformPoint(p).EuclideanDistanceTo(Deformation(p));
        ++count;
      }
  return error / count;
}

void RegistrationComparison(bool v4, unsigned int threads)
{
  using FloatImage = phantom::ImageType;
  auto fixed = phantom::Sample<FloatImage, double>(32, 2.0, Deformation, phantom::Intensity);
  auto moving = phantom::Sample<FloatImage, double>(32, 2.0, phantom::Identity, phantom::Intensity);
  mplus::Registration<> registration;
  registration.SetFixedImage(fixed);
  registration.SetMovingImage(moving);
  mplus::Stage similarity;
  similarity.initializer = mplus::Initializer::Geometry;
  similarity.metric.mattesV4 = v4;
  similarity.metric.threads = threads;
  similarity.metric.mi = { 1, 1, 0.2 };
  similarity.metric.miBins = 32;
  similarity.linear.iterations = 80;
  similarity.linear.minimumStep = 0.02;
  registration.AddStage(similarity);
  mplus::Stage bspline = similarity;
  bspline.kind = mplus::TransformKind::BSpline;
  bspline.bspline.gridSpacingMM = 32;
  bspline.bspline.borderKnots = 3;
  bspline.bspline.iterations = 40;
  bspline.bspline.evaluations = 70;
  registration.AddStage(bspline);
  const auto begin = std::chrono::steady_clock::now();
  auto result = registration.Run();
  const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
  rusage usage{};
  getrusage(RUSAGE_SELF, &usage);
  mplus::Json levels = mplus::Json::array();
  for (const auto & r : result.reports)
    levels.push_back({ { "stage", r.stage }, { "seconds", r.seconds }, { "value", r.value },
                       { "evaluations", r.evaluations }, { "iterations", r.iterations },
                       { "stop", r.stopCondition } });
  const double error = Recovery(result.transform), linearError = Recovery(result.linear);
  std::cout << mplus::Json{ { "implementation", v4 ? "v4" : "legacy" }, { "threads", threads },
                            { "seconds", seconds }, { "peak_rss_mb", usage.ru_maxrss / 1024.0 },
                            { "mean_error_mm", error }, { "linear_error_mm", linearError },
                            { "levels", levels } }.dump() << '\n';
  Require(error < 1.0 && linearError < 1.0, "known-deformation recovery exceeded 1 mm");
}
} // namespace

int main(int argc, char ** argv)
{
  try
  {
    if (argc == 4 && std::string(argv[1]) == "registration")
    {
      const std::string implementation = argv[2];
      Require(implementation == "legacy" || implementation == "v4", "expected legacy or v4");
      RegistrationComparison(implementation == "v4", std::stoul(argv[3]));
      return 0;
    }
    auto config = mplus::ParseConfig(mplus::Json{
      { "stages", { { { "transform", "similarity" }, { "metric", { { "mi_implementation", "v4" } } } } } } });
    mplus::ResolveConfig(config);
    Require(mplus::ParseConfig(mplus::ConfigJson(config)).stages[0].metric.mattesV4, "config round trip");
    auto fixed = Polynomial(false), moving = Polynomial(true);
    auto similarity = itk::Similarity3DTransform<double>::New();
    similarity->SetIdentity();
    Numerical("similarity", fixed, moving, similarity, 3);
    similarity->SetIdentity();
    Numerical("similarity rotation", fixed, moving, similarity, 0);
    auto affine = itk::AffineTransform<double, 3>::New();
    affine->SetIdentity();
    Numerical("affine", fixed, moving, affine, 9);
    affine->SetIdentity();
    Numerical("affine scale", fixed, moving, affine, 0);
    auto bspline = mplus::MakeBSplineTransform(fixed.GetPointer(), 16.0, 3, 0.0);
    Image::PointType centre;
    fixed->TransformIndexToPhysicalPoint(Image::IndexType{ { 14, 14, 14 } }, centre);
    itk::Transform<double, 3, 3>::JacobianType jacobian;
    bspline->ComputeJacobianWithRespectToParameters(centre, jacobian);
    unsigned int active = 0;
    for (unsigned int i = 1; i < bspline->GetNumberOfParametersPerDimension(); ++i)
      if (jacobian(0, i) > jacobian(0, active))
        active = i;
    Numerical("bspline", fixed, moving, bspline, active);
    fixed = Polynomial(false, true);
    moving = Polynomial(true, true);
    similarity->SetIdentity();
    Numerical("oblique", fixed, moving, similarity, 3, false);
  }
  catch (const std::exception & e)
  {
    std::cerr << e.what() << '\n';
    return 1;
  }
  return 0;
}
