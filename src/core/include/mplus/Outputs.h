#pragma once

// Reusable registration outputs built on maintained ITK filters: warped images and labels,
// displacement fields and transform/image file I/O.

#include "itkBSplineInterpolateImageFunction.h"
#include "itkCompositeTransform.h"
#include "itkImageFileReader.h"
#include "itkImageFileWriter.h"
#include "itkLinearInterpolateImageFunction.h"
#include "itkNearestNeighborInterpolateImageFunction.h"
#include "itkResampleImageFilter.h"
#include "itkTransformFactory.h"
#include "itkTransformFileReader.h"
#include "itkTransformFileWriter.h"
#include "itkTransformToDisplacementFieldFilter.h"

#include <stdexcept>
#include <mutex>
#include <string>

namespace mplus
{

using TransformType = itk::Transform<double, 3, 3>;
using DisplacementFieldType = itk::Image<itk::Vector<float, 3>, 3>;

enum class Interpolation
{
  Linear,
  BSpline, // cubic
  NearestNeighbor
};

// Resamples moving onto the reference grid: out(x_f) = moving(T(x_f)).
template <typename TImage>
typename TImage::Pointer WarpImage(const TImage * moving, const TransformType * transform,
                                   const itk::ImageBase<3> * reference,
                                   Interpolation interpolation = Interpolation::Linear, double defaultValue = 0.0)
{
  if (!moving || !transform || !reference)
    throw std::invalid_argument("WarpImage: moving image, transform and reference are required");
  auto resample = itk::ResampleImageFilter<TImage, TImage, double>::New();
  resample->SetInput(moving);
  resample->SetTransform(transform);
  switch (interpolation)
  {
    case Interpolation::Linear:
      resample->SetInterpolator(itk::LinearInterpolateImageFunction<TImage, double>::New());
      break;
    case Interpolation::BSpline:
      resample->SetInterpolator(itk::BSplineInterpolateImageFunction<TImage, double, double>::New());
      break;
    case Interpolation::NearestNeighbor:
      resample->SetInterpolator(itk::NearestNeighborInterpolateImageFunction<TImage, double>::New());
      break;
  }
  resample->SetOutputParametersFromImage(reference);
  resample->SetDefaultPixelValue(static_cast<typename TImage::PixelType>(defaultValue));
  resample->Update();
  return resample->GetOutput();
}

// Labels are always resampled with nearest neighbour and background 0.
template <typename TLabelImage>
typename TLabelImage::Pointer WarpLabels(const TLabelImage * labels, const TransformType * transform,
                                         const itk::ImageBase<3> * reference)
{
  return WarpImage<TLabelImage>(labels, transform, reference, Interpolation::NearestNeighbor, 0.0);
}

// u(x_f) = T(x_f) - x_f on the reference grid, in physical (mm) coordinates.
inline DisplacementFieldType::Pointer DisplacementField(const TransformType * transform,
                                                        const itk::ImageBase<3> * reference)
{
  if (!transform || !reference)
    throw std::invalid_argument("DisplacementField: transform and reference are required");
  auto filter = itk::TransformToDisplacementFieldFilter<DisplacementFieldType, double>::New();
  filter->SetTransform(transform);
  filter->SetReferenceImage(reference);
  filter->UseReferenceImageOn();
  filter->Update();
  return filter->GetOutput();
}

// Writes any ITK transform, including composites, in ITK text (.tfm/.txt) or HDF5 (.h5) format.
inline std::recursive_mutex & TransformIOMutex(){static std::recursive_mutex mutex;return mutex;}
inline void WriteTransform(const std::string & path, const TransformType * transform)
{
  std::lock_guard<std::recursive_mutex> lock(TransformIOMutex());
  if (!transform)
    throw std::invalid_argument("WriteTransform: null transform");
  auto writer = itk::TransformFileWriterTemplate<double>::New();
  writer->SetInput(transform);
  writer->SetFileName(path);
  writer->Update();
}

// Reads a transform file. Several independent transforms are returned as a composite added in
// file order (ITK applies the last added first).
inline TransformType::Pointer ReadTransform(const std::string & path)
{
  std::lock_guard<std::recursive_mutex> lock(TransformIOMutex());
  itk::TransformFactoryBase::RegisterDefaultTransforms();
  auto reader = itk::TransformFileReaderTemplate<double>::New();
  reader->SetFileName(path);
  reader->Update();
  const auto * list = reader->GetTransformList();
  if (list->empty())
    throw std::runtime_error("ReadTransform: no transform in " + path);
  // A written composite is read back as the composite followed by its components.
  if (list->size() == 1 || std::string(list->front()->GetNameOfClass()) == "CompositeTransform")
  {
    auto * t = dynamic_cast<TransformType *>(list->front().GetPointer());
    if (!t)
      throw std::runtime_error("ReadTransform: unsupported transform type in " + path);
    return t;
  }
  auto composite = itk::CompositeTransform<double, 3>::New();
  for (const auto & item : *list)
  {
    auto * t = dynamic_cast<TransformType *>(item.GetPointer());
    if (!t)
      throw std::runtime_error("ReadTransform: unsupported transform type in " + path);
    composite->AddTransform(t);
  }
  return composite.GetPointer();
}

template <typename TImage>
typename TImage::Pointer ReadImage(const std::string & path)
{
  auto reader = itk::ImageFileReader<TImage>::New();
  reader->SetFileName(path);
  reader->Update();
  return reader->GetOutput();
}

template <typename TImage>
void WriteImage(const std::string & path, const TImage * image)
{
  auto writer = itk::ImageFileWriter<TImage>::New();
  writer->SetInput(image);
  writer->SetFileName(path);
  writer->UseCompressionOn();
  writer->Update();
}

} // namespace mplus
