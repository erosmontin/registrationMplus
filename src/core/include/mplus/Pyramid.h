#pragma once

#include "itkShrinkImageFilter.h"
#include "itkSmoothingRecursiveGaussianImageFilter.h"

#include <algorithm>
#include <stdexcept>

namespace mplus
{

// One multiresolution level: integer shrink factor and Gaussian smoothing sigma in mm.
struct Level
{
  unsigned int shrinkFactor = 1;
  double smoothingSigmaMM = 0.0;
};

// Shrink factor per axis, limited so that no axis drops below minimumSize voxels.
template <typename TImage>
itk::FixedArray<unsigned int, TImage::ImageDimension> LevelShrinkFactors(const TImage * image, unsigned int shrink, unsigned int minimumSize = 4)
{
  if (shrink < 1)
    throw std::invalid_argument("Level shrink factor must be >= 1");
  itk::FixedArray<unsigned int, TImage::ImageDimension> factors;
  const auto size = image->GetLargestPossibleRegion().GetSize();
  for (unsigned int i = 0; i < TImage::ImageDimension; ++i)
    factors[i] = std::max<unsigned int>(1, std::min<unsigned int>(shrink, static_cast<unsigned int>(size[i] / minimumSize)));
  return factors;
}

// Intensity image at a level: Gaussian smoothing in physical units, then ITK shrinking, which keeps
// the physical centre and direction and only coarsens the spacing (never upsamples).
// Level {1, 0} returns the input image itself.
template <typename TImage>
typename TImage::ConstPointer MakeLevelImage(const TImage * image, const Level & level)
{
  typename TImage::ConstPointer current = image;
  if (level.smoothingSigmaMM > 0.0)
  {
    auto smooth = itk::SmoothingRecursiveGaussianImageFilter<TImage, TImage>::New();
    smooth->SetInput(current);
    smooth->SetSigma(level.smoothingSigmaMM);
    smooth->Update();
    current = smooth->GetOutput();
  }
  const auto factors = LevelShrinkFactors(image, level.shrinkFactor);
  bool shrink = false;
  for (unsigned int i = 0; i < TImage::ImageDimension; ++i)
    shrink = shrink || factors[i] > 1;
  if (shrink)
  {
    auto filter = itk::ShrinkImageFilter<TImage, TImage>::New();
    filter->SetInput(current);
    filter->SetShrinkFactors(factors);
    filter->Update();
    current = filter->GetOutput();
  }
  return current;
}

// Label image at a level: shrinking subsamples voxels (nearest-neighbour), no smoothing.
template <typename TLabelImage>
typename TLabelImage::ConstPointer MakeLevelLabels(const TLabelImage * labels, const Level & level)
{
  const auto factors = LevelShrinkFactors(labels, level.shrinkFactor);
  bool shrink = false;
  for (unsigned int i = 0; i < TLabelImage::ImageDimension; ++i)
    shrink = shrink || factors[i] > 1;
  if (!shrink)
    return labels;
  auto filter = itk::ShrinkImageFilter<TLabelImage, TLabelImage>::New();
  filter->SetInput(labels);
  filter->SetShrinkFactors(factors);
  filter->Update();
  return filter->GetOutput();
}

} // namespace mplus
