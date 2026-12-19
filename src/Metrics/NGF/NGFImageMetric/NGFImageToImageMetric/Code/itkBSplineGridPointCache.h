#ifndef itkBSplineGridPointCache_h
#define itkBSplineGridPointCache_h

// Per-point cache for evaluating a cubic BSplineTransform at the voxels of a
// fixed grid (milestone 07). The grid points and their continuous indices in the
// coefficient grid do not depend on the transform parameters, so they are
// computed once; each evaluation then rebuilds the separable kernel weights and
// sums the coefficients directly from the coefficient buffers. The arithmetic
// mirrors BSplineTransform::TransformPoint (weights/indices overload), so the
// results are bitwise identical. The cache is keyed on the grid geometry and
// the transform fixed parameters.

#include "itkBSplineKernelFunction.h"
#include "itkBSplineTransform.h"
#include "itkMath.h"
#include <vector>

namespace itk
{
template <unsigned int VDimension = 3>
class BSplineGridPointCache
{
public:
  static constexpr unsigned int SplineOrder = 3;
  static constexpr unsigned int Support = SplineOrder + 1;
  using TransformType = BSplineTransform<double, VDimension, SplineOrder>;
  using PointType = typename TransformType::InputPointType;
  using ContinuousIndexType = typename TransformType::ContinuousIndexType;
  using FixedParametersType = typename TransformType::FixedParametersType;
  using WeightsType = typename TransformType::WeightsType;
  using ParameterIndexArrayType = typename TransformType::ParameterIndexArrayType;

  /** Rebuild if the grid geometry or the transform grid changed. */
  template <class TImage>
  void
  Update(const TransformType * transform, const TImage * grid, int threads)
  {
    const auto & region = grid->GetLargestPossibleRegion();
    if (m_Valid && transform->GetFixedParameters() == m_FixedParameters && region == m_Region &&
        grid->GetOrigin() == m_Origin && grid->GetSpacing() == m_Spacing && grid->GetDirection() == m_Direction)
      return;

    m_FixedParameters = transform->GetFixedParameters();
    m_Region = region;
    m_Origin = grid->GetOrigin();
    m_Spacing = grid->GetSpacing();
    m_Direction = grid->GetDirection();
    const auto * coefficients = transform->GetCoefficientImages()[0].GetPointer();
    const auto   gridSize = coefficients->GetLargestPossibleRegion().GetSize();
    const std::size_t count = region.GetNumberOfPixels();
    m_Points.resize(count);
    m_Indices.resize(count);
    m_Inside.assign(count, 0);

#pragma omp parallel for schedule(static) num_threads(threads)
    for (long long k = 0; k < static_cast<long long>(count); ++k)
    {
      typename TImage::IndexType index;
      std::size_t                rest = static_cast<std::size_t>(k);
      for (unsigned int j = 0; j < VDimension; ++j)
      {
        index[j] = region.GetIndex()[j] + static_cast<IndexValueType>(rest % region.GetSize()[j]);
        rest /= region.GetSize()[j];
      }
      grid->TransformIndexToPhysicalPoint(index, m_Points[k]);
      auto cindex = coefficients->template TransformPhysicalPointToContinuousIndex<double>(m_Points[k]);
      m_Inside[k] = InsideValidRegion(cindex, gridSize) ? 1 : 0;
      m_Indices[k] = cindex;
    }
    m_Valid = true;
  }

  void
  Invalidate()
  {
    m_Valid = false;
  }

  std::size_t
  Size() const
  {
    return m_Points.size();
  }

  const PointType &
  Point(std::size_t k) const
  {
    return m_Points[k];
  }

  /** Raw coefficient buffers of a transform; bind once per evaluation, not per
   *  point (GetCoefficientImages() copies smart pointers, which serializes threads). */
  struct Coefficients
  {
    const double *       data[VDimension];
    const OffsetValueType * offsets;
    typename TransformType::IndexType start;
  };

  static Coefficients
  Bind(const TransformType * transform)
  {
    Coefficients c;
    const auto & images = transform->GetCoefficientImages();
    for (unsigned int j = 0; j < VDimension; ++j)
      c.data[j] = images[j]->GetBufferPointer();
    c.offsets = images[0]->GetOffsetTable();
    c.start = images[0]->GetBufferedRegion().GetIndex();
    return c;
  }

  void
  TransformPoint(const TransformType * transform, std::size_t k, PointType & out, WeightsType & weights,
                 ParameterIndexArrayType & indices, bool & inside) const
  {
    TransformPoint(Bind(transform), k, out, weights, indices, inside);
  }

  /** Same contract as BSplineTransform::TransformPoint(point, out, weights, indices, inside). */
  void
  TransformPoint(const Coefficients & c, std::size_t k, PointType & out, WeightsType & weights,
                 ParameterIndexArrayType & indices, bool & inside) const
  {
    inside = m_Inside[k] != 0;
    if (!inside)
    {
      out = m_Points[k];
      return;
    }
    const auto & cindex = m_Indices[k];
    const auto * offsets = c.offsets;
    const auto & start = c.start;
    const double * const * coefficient = c.data;

    IndexValueType supportIndex[VDimension];
    double         weights1D[VDimension][Support];
    std::size_t    base = 0;
    for (unsigned int j = 0; j < VDimension; ++j)
    {
      supportIndex[j] = Math::Floor<IndexValueType>(cindex[j] + 0.5 - SplineOrder / 2.0);
      double x = cindex[j] - static_cast<double>(supportIndex[j]);
      for (unsigned int s = 0; s < Support; ++s)
      {
        weights1D[j][s] = BSplineKernelFunction<SplineOrder>::FastEvaluate(x);
        x -= 1.0;
      }
      base += static_cast<std::size_t>(supportIndex[j] - start[j]) * static_cast<std::size_t>(offsets[j]);
    }

    out.Fill(0.0);
    unsigned int counter = 0;
    int          position[VDimension] = {};
    for (;;)
    {
      std::size_t offset = base;
      double      w = 1.0;
      for (unsigned int j = 0; j < VDimension; ++j)
      {
        w *= weights1D[j][position[j]];
        offset += static_cast<std::size_t>(position[j]) * static_cast<std::size_t>(offsets[j]);
      }
      weights[counter] = w;
      for (unsigned int j = 0; j < VDimension; ++j)
        out[j] += static_cast<double>(w * coefficient[j][offset]);
      indices[counter] = static_cast<typename ParameterIndexArrayType::ValueType>(offset);
      ++counter;
      unsigned int j = 0;
      for (; j < VDimension; ++j)
      {
        if (++position[j] < static_cast<int>(Support))
          break;
        position[j] = 0;
      }
      if (j == VDimension)
        break;
    }
    for (unsigned int j = 0; j < VDimension; ++j)
      out[j] += m_Points[k][j];
  }

private:
  // Mirror of the protected BSplineTransform::InsideValidRegion (ITK 5.4).
  static bool
  InsideValidRegion(ContinuousIndexType & index, const typename TransformType::SizeType & gridSize)
  {
    const double minLimit = 0.5 * static_cast<double>(SplineOrder - 1);
    for (unsigned int j = 0; j < VDimension; ++j)
    {
      const double maxLimit = static_cast<double>(gridSize[j]) - 0.5 * static_cast<double>(SplineOrder - 1) - 1.0;
      if (Math::FloatAlmostEqual(index[j], maxLimit, 4))
        index[j] = Math::FloatAddULP(maxLimit, -6);
      else if (index[j] >= maxLimit)
        return false;
      else if (index[j] < minLimit)
        return false;
    }
    return true;
  }

  bool                                     m_Valid{ false };
  FixedParametersType                      m_FixedParameters;
  ImageRegion<VDimension>                  m_Region;
  typename TransformType::OriginType       m_Origin;
  typename TransformType::SpacingType      m_Spacing;
  typename TransformType::DirectionType    m_Direction;
  std::vector<PointType>                   m_Points;
  std::vector<ContinuousIndexType>         m_Indices;
  std::vector<unsigned char>               m_Inside;
};
} // namespace itk

#endif
