#include "mplus/Config.h"
#include "itkMplus.h"
#include "itkImageToNGFFilter.h"
#include "core_phantom.h"
#include <itkTranslationTransform.h>
#include <iostream>
#include <stdexcept>

namespace
{
using Image = itk::Image<float, 3>;
void Require(bool ok, const char * message)
{
  if (!ok)
    throw std::runtime_error(message);
}

Image::Pointer ImageWithPadding(unsigned int padding, bool reverse = false, double spacing = 1.0)
{
  auto image = Image::New();
  Image::SizeType size{ { 48 + 2 * padding, 48 + 2 * padding, 48 + 2 * padding } };
  image->SetRegions(size);
  Image::SpacingType sp;
  sp.Fill(spacing);
  image->SetSpacing(sp);
  image->Allocate();
  image->FillBuffer(0);
  for (unsigned int z = 2; z < 46; ++z)
    for (unsigned int y = 2; y < 46; ++y)
      for (unsigned int x = 2; x < 46; ++x)
      {
        Image::IndexType i{ { x + padding, y + padding, z + padding } };
        const double v = 0.1 + 0.8 * std::pow((reverse ? 47 - z : z) / 47.0, 3);
        image->SetPixel(i, v);
      }
  return image;
}

void Estimator()
{
  const auto original = ImageWithPadding(0), padded = ImageWithPadding(8), reversed = ImageWithPadding(0, true);
  const auto legacy = mplus::EstimateNGFNoise(original.GetPointer());
  const auto legacyReversed = mplus::EstimateNGFNoise(reversed.GetPointer());
  const auto uniform = mplus::EstimateNGFNoise(original.GetPointer(), true);
  const auto uniformReversed = mplus::EstimateNGFNoise(reversed.GetPointer(), true);
  const auto uniformPadded = mplus::EstimateNGFNoise(padded.GetPointer(), true);
  std::cout << "legacy coefficient " << legacy.coefficient << " reversed " << legacyReversed.coefficient
            << "; foreground coefficient " << uniform.coefficient << " reversed " << uniformReversed.coefficient
            << " padded " << uniformPadded.coefficient << "; sampled=" << uniform.sampled
            << " foreground=" << uniform.foreground << " total=" << uniform.total << '\n';
  Require(uniform.sampled == 20000 && uniform.foreground == 44 * 44 * 44 &&
            uniform.total == 48 * 48 * 48, "population diagnostics");
  Require(std::abs(uniform.coefficient - uniformPadded.coefficient) < 1e-10, "background padding changed estimate");
  Require(std::abs(uniform.coefficient - uniformReversed.coefficient) < 1e-6, "foreground rank sampling bias");
  Require(std::abs(legacy.coefficient - legacyReversed.coefficient) > 1e-3, "fixture must expose raster bias");
  Require(mplus::EstimateNGFNoise(original.GetPointer(), true).coefficient == uniform.coefficient,
          "deterministic estimator");
  auto widerSpacing = ImageWithPadding(0, false, 2.0);
  Require(std::abs(mplus::EstimateNGFNoise(widerSpacing.GetPointer(), true).coefficient * 2 -
                   uniform.coefficient) < 1e-8, "gradient must use physical spacing");

  auto filter = itk::ImageToNGFFilter<Image>::New();
  Require(filter->GetNoise() == -1.0, "noise must be initialized");
  filter->SetInput(original);
  filter->SetNoise(uniform.coefficient);
  filter->SetPreserveRawGradient(true);
  filter->Update();
  double sum = 0;
  for (itk::ImageRegionConstIterator<itk::ImageToNGFFilter<Image>::OutputImageType>
         it(filter->GetRawGradient(), original->GetBufferedRegion()); !it.IsAtEnd(); ++it)
    sum += it.Get().GetNorm();
  const double effective = uniform.coefficient * sum / uniform.total;
  Require(std::abs(filter->GetEffectiveEta() - effective) < 1e-12, "effective eta definition");
  std::cout << "coefficient=" << uniform.coefficient << " effective_eta=" << effective << '\n';

  original->FillBuffer(0);
  Require(mplus::EstimateNGFNoise(original.GetPointer(), true).atFloor, "empty foreground floor");
}

void Integration()
{
  auto image = ImageWithPadding(0);
  using Metric = itk::Mplus<Image, Image>;
  auto metric = Metric::New();
  auto transform = itk::TranslationTransform<double, 3>::New();
  mplus::MetricSettings settings;
  settings.mi = { 0, 0, 0 };
  settings.ngf = { 1, 1, 0.1 };
  settings.fixedEta = 0.12;
  settings.movingEta = -1;
  settings.uniformForegroundEta = true;
  settings.computeOverlap = false;
  mplus::ConfigureMetric(metric.GetPointer(), settings, image->GetBufferedRegion().GetNumberOfPixels(),
                         image->GetSpacing());
  metric->SetFixedImage(image);
  metric->SetMovingImage(image);
  metric->SetTransform(transform);
  metric->SetFixedImageRegion(image->GetBufferedRegion());
  metric->SetInterpolator(itk::LinearInterpolateImageFunction<Image, double>::New());
  metric->Initialize();
  const auto estimate = metric->GetMovingNoiseEstimate();
  Require(metric->GetFixedEta() == 0.12 && metric->GetMovingEta() == -1, "initialization mutated configuration");
  Require(estimate.sampled > 0 && metric->GetFixedNoiseEstimate().sampled == 0, "estimated explicit coefficient");
  auto p = transform->GetParameters();
  p[0] = 0.25;
  const double value = metric->GetValue(p);
  Metric::DerivativeType derivative;
  double repeated;
  metric->GetValueAndDerivative(p, repeated, derivative);
  Require(value == repeated && metric->GetMovingNoiseEstimate().coefficient == estimate.coefficient,
          "iteration re-estimated noise or changed objective");
  Require(derivative.GetSize() == 3 && std::isfinite(derivative[0]), "invalid dynamic eta derivative");
  metric->Initialize();
  Require(metric->GetMovingNoiseEstimate().coefficient == estimate.coefficient, "reinitialization changed estimate");
}
} // namespace

int main()
{
  try
  {
    Estimator();
    Integration();
    return 0;
  }
  catch (const std::exception & e)
  {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
