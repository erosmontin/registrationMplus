#ifndef itkMplusMeanSquaresImageToImageMetric_hxx
#define itkMplusMeanSquaresImageToImageMetric_hxx

#include "itkBSplineBaseTransform.h"
#include "itkSparseTransformJacobian.h"

#include <algorithm>
#include <cmath>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace itk
{
template <typename TFixedImage, typename TMovingImage>
void MplusMeanSquaresImageToImageMetric<TFixedImage, TMovingImage>
::GetValueAndDerivative(const ParametersType &parameters,
                        MeasureType &value,
                        DerivativeType &derivative) const
{
    if (!dynamic_cast<const LinearInterpolatorType *>(this->m_Interpolator.GetPointer()))
    {
        Superclass::GetValueAndDerivative(parameters, value, derivative);
        return;
    }

    if (this->m_NumberOfFixedImageSamples == 0)
        itkExceptionMacro("Linear MSE derivative requires at least one fixed-image sample");

    value = Superclass::GetValue(parameters);
    if (this->m_NumberOfPixelsCounted == 0)
        itkExceptionMacro("Linear MSE value has no valid moving-image samples");

    const unsigned int numberOfParameters = parameters.Size();
    if (derivative.GetSize() != numberOfParameters)
        derivative = DerivativeType(numberOfParameters);
    derivative.Fill(0.0);

    this->m_Transform->SetParameters(parameters);
    this->SynchronizeTransforms();

    unsigned int numberOfThreads = std::max(1u, this->m_NumberOfWorkUnits);
#ifndef _OPENMP
    numberOfThreads = 1;
#endif
    std::vector<std::vector<double>> threadDerivatives(
        numberOfThreads, std::vector<double>(numberOfParameters, 0.0));
    std::vector<std::size_t> threadSampleCounts(numberOfThreads, 0);

    const auto &movingRegion = this->m_MovingImage->GetBufferedRegion();
    const auto regionStart = movingRegion.GetIndex();
    const auto regionSize = movingRegion.GetSize();
    IndexType regionEnd;
    for (unsigned int axis = 0; axis < MovingImageType::ImageDimension; ++axis)
        regionEnd[axis] = regionStart[axis] + static_cast<typename IndexType::IndexValueType>(
            regionSize[axis]) - 1;

    const auto inverseDirection = this->m_MovingImage->GetInverseDirection();
    const auto spacing = this->m_MovingImage->GetSpacing();

#ifdef _OPENMP
#pragma omp parallel num_threads(numberOfThreads)
#endif
    {
#ifdef _OPENMP
        const unsigned int threadId = static_cast<unsigned int>(omp_get_thread_num());
#else
        const unsigned int threadId = 0;
#endif
        TransformType *transform = threadId == 0
                                       ? this->m_Transform.GetPointer()
                                       : this->m_ThreaderTransform[threadId - 1].GetPointer();
        TransformJacobianType jacobian;
        // Cubic B-splines: only the 64 support coefficients per axis have nonzero Jacobian columns.
        using BSplineType = BSplineBaseTransform<typename TransformType::ScalarType,
                                                 MovingImageType::ImageDimension, 3>;
        const auto *bspline = dynamic_cast<const BSplineType *>(transform);
        const auto *sparse = dynamic_cast<const SparseTransformJacobian *>(transform);
        std::vector<SparseTransformJacobian::Column> sparseColumns;
        typename BSplineType::WeightsType bsplineWeights;
        typename BSplineType::ParameterIndexArrayType bsplineIndices;
        std::vector<unsigned int> knotAxes;
        knotAxes.reserve(MovingImageType::ImageDimension);
        std::vector<IndexGradientType> cellGradients(
            std::size_t{1} << MovingImageType::ImageDimension);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (long long sample = 0;
             sample < static_cast<long long>(this->m_FixedImageSamples.size());
             ++sample)
        {
            MovingImagePointType mappedPoint;
            bool sampleIsValid = false;
            double movingValue = 0.0;
            this->TransformPoint(static_cast<unsigned int>(sample),
                                 mappedPoint,
                                 sampleIsValid,
                                 movingValue,
                                 threadId);
            if (!sampleIsValid)
                continue;

            const FixedImagePointType fixedPoint =
                this->m_FixedImageSamples[static_cast<std::size_t>(sample)].point;
            const double difference =
                movingValue - this->m_FixedImageSamples[static_cast<std::size_t>(sample)].value;
            bool insideSupport = true;
            if (bspline)
            {
                typename BSplineType::OutputPointType unused;
                bspline->TransformPoint(fixedPoint, unused, bsplineWeights, bsplineIndices, insideSupport);
            }
            else if (sparse) sparse->SparseJacobian(fixedPoint, sparseColumns);
            else
            {
                transform->ComputeJacobianWithRespectToParameters(fixedPoint, jacobian);
            }

            ContinuousIndexType continuousIndex;
            this->m_MovingImage->TransformPhysicalPointToContinuousIndex(
                mappedPoint, continuousIndex);

            std::array<typename IndexType::IndexValueType, MovingImageType::ImageDimension>
                lowerIndex;
            std::array<bool, MovingImageType::ImageDimension> isKnot;
            std::array<unsigned int, MovingImageType::ImageDimension> knotBit;
            knotAxes.clear();
            for (unsigned int axis = 0; axis < MovingImageType::ImageDimension; ++axis)
            {
                const double coordinate = continuousIndex[axis];
                const double nearestInteger = std::round(coordinate);
                const double tolerance =
                    1e-10 * std::max(1.0, std::abs(coordinate));
                isKnot[axis] = std::abs(coordinate - nearestInteger) <= tolerance;
                // A knot can be represented as n - epsilon; anchor both
                // adjacent cells at n rather than at floor(n - epsilon).
                lowerIndex[axis] = static_cast<typename IndexType::IndexValueType>(
                    isKnot[axis] ? nearestInteger : std::floor(coordinate));
                if (isKnot[axis])
                {
                    knotBit[axis] = static_cast<unsigned int>(knotAxes.size());
                    knotAxes.push_back(axis);
                }
            }

            // Linear interpolation has different one-sided slopes at voxel knots.
            const std::size_t patternCount = std::size_t{1} << knotAxes.size();
            cellGradients.resize(patternCount);
            for (std::size_t pattern = 0; pattern < patternCount; ++pattern)
            {
                IndexType cellIndex;
                for (unsigned int axis = 0; axis < MovingImageType::ImageDimension; ++axis)
                {
                    cellIndex[axis] = lowerIndex[axis];
                    if (isKnot[axis] && (pattern & (std::size_t{1} << knotBit[axis])) == 0)
                        --cellIndex[axis];
                }
                ComputeCellGradient(continuousIndex,
                                    cellIndex,
                                    regionStart,
                                    regionEnd,
                                    cellGradients[pattern]);
            }

            // Adds the derivative contribution of one parameter whose Jacobian column is
            // column(physicalAxis).
            const auto accumulate = [&](unsigned int parameter, const auto &column) {
                IndexGradientType indexVelocity{};
                for (unsigned int axis = 0; axis < MovingImageType::ImageDimension; ++axis)
                {
                    for (unsigned int physicalAxis = 0;
                         physicalAxis < MovingImageType::ImageDimension;
                         ++physicalAxis)
                    {
                        indexVelocity[axis] +=
                            inverseDirection[axis][physicalAxis] *
                            column(physicalAxis) / spacing[axis];
                    }
                }

                std::size_t plusPattern = 0;
                std::size_t minusPattern = 0;
                for (unsigned int axis : knotAxes)
                {
                    const std::size_t bit = std::size_t{1} << knotBit[axis];
                    if (indexVelocity[axis] >= 0.0)
                        plusPattern |= bit;
                    else
                        minusPattern |= bit;
                }

                double plusDirectionalDerivative = 0.0;
                double minusDirectionalDerivative = 0.0;
                for (unsigned int axis = 0; axis < MovingImageType::ImageDimension; ++axis)
                {
                    plusDirectionalDerivative +=
                        cellGradients[plusPattern][axis] * indexVelocity[axis];
                    minusDirectionalDerivative +=
                        cellGradients[minusPattern][axis] * indexVelocity[axis];
                }
                threadDerivatives[threadId][parameter] +=
                    difference * (plusDirectionalDerivative + minusDirectionalDerivative);
            };

            if (bspline)
            {
                if (insideSupport)
                {
                    const unsigned int perDimension = bspline->GetNumberOfParametersPerDimension();
                    for (unsigned int d = 0; d < MovingImageType::ImageDimension; ++d)
                        for (unsigned int k = 0; k < bsplineWeights.Size(); ++k)
                        {
                            const double weight = bsplineWeights[k];
                            accumulate(static_cast<unsigned int>(bsplineIndices[k]) + d * perDimension,
                                       [&](unsigned int axis) { return axis == d ? weight : 0.0; });
                        }
                }
            }
            else if (sparse)
            {
                for (const auto & col : sparseColumns)
                    accumulate(col.index, [&](unsigned int axis) { return col.value[axis]; });
            }
            else
            {
                for (unsigned int parameter = 0; parameter < numberOfParameters; ++parameter)
                    accumulate(parameter, [&](unsigned int axis) { return jacobian(axis, parameter); });
            }
            ++threadSampleCounts[threadId];
        }
    }

    std::size_t sampleCount = 0;
    for (unsigned int thread = 0; thread < numberOfThreads; ++thread)
        sampleCount += threadSampleCounts[thread];
    if (sampleCount != this->m_NumberOfPixelsCounted)
        itkExceptionMacro("Linear MSE derivative sample count differs from value sample count");

    for (unsigned int parameter = 0; parameter < numberOfParameters; ++parameter)
    {
        double sum = 0.0;
        for (unsigned int thread = 0; thread < numberOfThreads; ++thread)
            sum += threadDerivatives[thread][parameter];
        derivative[parameter] =
            sum / static_cast<double>(this->m_NumberOfPixelsCounted);
    }
}

template <typename TFixedImage, typename TMovingImage>
void MplusMeanSquaresImageToImageMetric<TFixedImage, TMovingImage>
::ComputeCellGradient(const ContinuousIndexType &continuousIndex,
                      const IndexType &cellIndex,
                      const IndexType &regionStart,
                      const IndexType &regionEnd,
                      IndexGradientType &gradient) const
{
    gradient.fill(0.0);

    std::array<double, MovingImageType::ImageDimension> fraction;
    for (unsigned int axis = 0; axis < MovingImageType::ImageDimension; ++axis)
        fraction[axis] = continuousIndex[axis] - static_cast<double>(cellIndex[axis]);

    const std::size_t cornerCount =
        std::size_t{1} << MovingImageType::ImageDimension;
    for (std::size_t corner = 0; corner < cornerCount; ++corner)
    {
        IndexType pixelIndex;
        double weight = 1.0;
        for (unsigned int axis = 0; axis < MovingImageType::ImageDimension; ++axis)
        {
            const bool upper = (corner & (std::size_t{1} << axis)) != 0;
            pixelIndex[axis] = cellIndex[axis] + (upper ? 1 : 0);
            pixelIndex[axis] = std::max(regionStart[axis],
                                        std::min(regionEnd[axis], pixelIndex[axis]));
            weight *= upper ? fraction[axis] : 1.0 - fraction[axis];
        }

        const double pixelValue = static_cast<double>(this->m_MovingImage->GetPixel(pixelIndex));
        for (unsigned int derivativeAxis = 0;
             derivativeAxis < MovingImageType::ImageDimension;
             ++derivativeAxis)
        {
            double derivativeWeight =
                (corner & (std::size_t{1} << derivativeAxis)) != 0 ? 1.0 : -1.0;
            for (unsigned int axis = 0; axis < MovingImageType::ImageDimension; ++axis)
            {
                if (axis == derivativeAxis)
                    continue;
                const bool upper = (corner & (std::size_t{1} << axis)) != 0;
                derivativeWeight *= upper ? fraction[axis] : 1.0 - fraction[axis];
            }
            gradient[derivativeAxis] += pixelValue * derivativeWeight;
        }
    }
}
}

#endif
