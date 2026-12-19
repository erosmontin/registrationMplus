#pragma once

// Small analytical phantom shared by the registration core tests.
#include "itkImage.h"
#include "itkImageRegionIteratorWithIndex.h"
#include "itkTransform.h"

#include <cmath>
#include <functional>

namespace phantom
{
using ImageType = itk::Image<float, 3>;
using LabelType = itk::Image<short, 3>;
using Point = itk::Point<double, 3>;

// Asymmetric smooth body with a sharp-edged ellipsoid and an off-centre blob.
inline double Intensity(const Point & p)
{
  const double e = std::pow(p[0] / 18.0, 2) + std::pow(p[1] / 12.0, 2) + std::pow(p[2] / 9.0, 2);
  const double ellipsoid = 1.0 / (1.0 + std::exp((e - 1.0) * 12.0));
  const double b = std::pow(p[0] - 9.0, 2) + std::pow(p[1] + 6.0, 2) + std::pow(p[2] - 4.0, 2);
  const double blob = std::exp(-b / (2.0 * 5.0 * 5.0));
  return 100.0 * ellipsoid + 80.0 * blob + 0.6 * p[0] + 0.3 * p[1];
}

inline short Label(const Point & p)
{
  const double e = std::pow(p[0] / 18.0, 2) + std::pow(p[1] / 12.0, 2) + std::pow(p[2] / 9.0, 2);
  const double b = std::pow(p[0] - 9.0, 2) + std::pow(p[1] + 6.0, 2) + std::pow(p[2] - 4.0, 2);
  if (b < 25.0)
    return 2;
  return e < 1.0 ? 1 : 0;
}

template <typename TImage>
typename TImage::Pointer Allocate(unsigned int n, double spacing, const typename TImage::DirectionType & direction)
{
  auto image = TImage::New();
  typename TImage::SizeType size;
  size.Fill(n);
  typename TImage::SpacingType sp;
  sp.Fill(spacing);
  image->SetRegions(size);
  image->SetSpacing(sp);
  image->SetDirection(direction);
  // Centre the image on the physical origin.
  typename TImage::PointType origin;
  origin.Fill(0.0);
  for (unsigned int j = 0; j < 3; ++j)
    for (unsigned int i = 0; i < 3; ++i)
      origin[j] -= direction[j][i] * spacing * (n - 1) * 0.5;
  image->SetOrigin(origin);
  image->Allocate();
  return image;
}

// Fixed image: phantom sampled at T(x), so registration should recover x_m = T(x_f).
template <typename TImage, typename TValue>
typename TImage::Pointer Sample(unsigned int n, double spacing, const std::function<Point(const Point &)> & T,
                                TValue (*value)(const Point &),
                                typename TImage::DirectionType direction = typename TImage::DirectionType())
{
  if (direction[0][0] == 0.0 && direction[1][1] == 0.0)
    direction.SetIdentity();
  auto image = Allocate<TImage>(n, spacing, direction);
  itk::ImageRegionIteratorWithIndex<TImage> it(image, image->GetLargestPossibleRegion());
  for (; !it.IsAtEnd(); ++it)
  {
    Point p;
    image->TransformIndexToPhysicalPoint(it.GetIndex(), p);
    it.Set(static_cast<typename TImage::PixelType>(value(T(p))));
  }
  return image;
}

inline Point Identity(const Point & p) { return p; }
} // namespace phantom
