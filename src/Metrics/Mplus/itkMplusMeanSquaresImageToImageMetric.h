#ifndef itkMplusMeanSquaresImageToImageMetric_h
#define itkMplusMeanSquaresImageToImageMetric_h

#include "itkMeanSquaresImageToImageMetric.h"
#include "itkLinearInterpolateImageFunction.h"
#include "itkContinuousIndex.h"

#include <array>
#include <vector>

namespace itk
{
template <typename TFixedImage, typename TMovingImage>
class ITK_TEMPLATE_EXPORT MplusMeanSquaresImageToImageMetric
    : public MeanSquaresImageToImageMetric<TFixedImage, TMovingImage>
{
public:
    typedef MplusMeanSquaresImageToImageMetric Self;
    typedef MeanSquaresImageToImageMetric<TFixedImage, TMovingImage> Superclass;
    typedef SmartPointer<Self> Pointer;

    itkNewMacro(Self);
    itkTypeMacro(MplusMeanSquaresImageToImageMetric, MeanSquaresImageToImageMetric);

    typedef typename Superclass::ParametersType ParametersType;
    typedef typename Superclass::MeasureType MeasureType;
    typedef typename Superclass::DerivativeType DerivativeType;
    typedef typename Superclass::TransformType TransformType;
    typedef typename Superclass::TransformJacobianType TransformJacobianType;
    typedef typename Superclass::MovingImageType MovingImageType;
    typedef typename Superclass::MovingImagePointType MovingImagePointType;
    typedef typename Superclass::FixedImagePointType FixedImagePointType;
    typedef typename Superclass::CoordinateRepresentationType CoordinateRepresentationType;
    typedef ContinuousIndex<CoordinateRepresentationType,
                            MovingImageType::ImageDimension> ContinuousIndexType;
    typedef typename MovingImageType::IndexType IndexType;

    void GetValueAndDerivative(const ParametersType &parameters,
                               MeasureType &value,
                               DerivativeType &derivative) const ITK_OVERRIDE;

protected:
    MplusMeanSquaresImageToImageMetric() = default;
    ~MplusMeanSquaresImageToImageMetric() ITK_OVERRIDE = default;

private:
    typedef LinearInterpolateImageFunction<MovingImageType,
                                           CoordinateRepresentationType>
        LinearInterpolatorType;
    typedef std::array<double, MovingImageType::ImageDimension> IndexGradientType;

    void ComputeCellGradient(const ContinuousIndexType &continuousIndex,
                             const IndexType &cellIndex,
                             const IndexType &regionStart,
                             const IndexType &regionEnd,
                             IndexGradientType &gradient) const;
};
}

#ifndef ITK_MANUAL_INSTANTIATION
#include "itkMplusMeanSquaresImageToImageMetric.hxx"
#endif

#endif
