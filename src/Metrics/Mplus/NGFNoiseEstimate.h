#pragma once

#include "itkGradientMagnitudeImageFilter.h"
#include "itkImageRegionConstIterator.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace mplus
{
struct NGFNoiseEstimate
{
  double coefficient = 1e-8;
  double threshold = 0.0;
  std::size_t total = 0;
  std::size_t foreground = 0;
  std::size_t sampled = 0;
  bool atFloor = true;
};

// Input is the existing [0,1] NGF working image. The legacy estimator takes the
// first foreground voxels; uniformForeground spans the entire foreground by rank.
template <typename TImage>
NGFNoiseEstimate EstimateNGFNoise(const TImage * image, bool uniformForeground = false)
{
  NGFNoiseEstimate result;
  const auto region = image->GetLargestPossibleRegion();
  result.total = region.GetNumberOfPixels();
  if (!result.total)
    throw std::invalid_argument("EstimateNGFNoise: empty image");
  double minimum = std::numeric_limits<double>::max();
  double maximum = std::numeric_limits<double>::lowest();
  for (itk::ImageRegionConstIterator<TImage> it(image, region); !it.IsAtEnd(); ++it)
  {
    const double value = it.Get();
    if (!std::isfinite(value))
      throw std::invalid_argument("EstimateNGFNoise: non-finite intensity");
    minimum = std::min(minimum, value);
    maximum = std::max(maximum, value);
  }
  result.threshold = minimum + 0.05 * (maximum - minimum);
  for (itk::ImageRegionConstIterator<TImage> it(image, region); !it.IsAtEnd(); ++it)
    result.foreground += it.Get() > result.threshold;

  const std::size_t budget = std::min(result.foreground,
    std::max<std::size_t>(20000, static_cast<std::size_t>(result.total * 0.05)));
  if (!budget)
    return result;
  auto gradient = itk::GradientMagnitudeImageFilter<TImage, TImage>::New();
  gradient->SetInput(image);
  gradient->Update();
  std::vector<double> magnitudes;
  magnitudes.reserve(budget);
  itk::ImageRegionConstIterator<TImage> g(gradient->GetOutput(), region);
  std::size_t rank = 0;
  for (itk::ImageRegionConstIterator<TImage> it(image, region);
       !it.IsAtEnd() && magnitudes.size() < budget; ++it, ++g)
  {
    if (it.Get() <= result.threshold)
      continue;
    const std::size_t target = uniformForeground
      ? static_cast<std::size_t>((magnitudes.size() + 0.5) * result.foreground / budget)
      : magnitudes.size();
    if (rank++ == target)
      magnitudes.push_back(g.Get());
  }
  result.sampled = magnitudes.size();
  auto median = magnitudes.begin() + magnitudes.size() / 2;
  std::nth_element(magnitudes.begin(), median, magnitudes.end());
  result.coefficient = std::max(1e-8, *median);
  result.atFloor = *median <= 1e-8;
  return result;
}
} // namespace mplus
