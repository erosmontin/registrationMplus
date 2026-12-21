#ifndef itkMplusMeanSquaresImageToImageMetric_h
#define itkMplusMeanSquaresImageToImageMetric_h

#include "itkMeanSquaresImageToImageMetric.h"
#include "itkLinearInterpolateImageFunction.h"
#include "itkContinuousIndex.h"

#include <array>
#include <vector>
#include "cuda/Execution.h"
#ifdef MPLUS_WITH_CUDA
#include "cuda/BSplineMSE.h"
#endif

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

    void SetCudaExecution(bool enabled, bool automatic, mplus::cuda::Options options)
    {
#ifdef MPLUS_WITH_CUDA
      m_Cuda.reset();
#endif
      m_CudaUnavailable=false;m_Execution="CPU MSE";
      m_CudaRequested=enabled; m_CudaAutomatic=automatic; m_CudaOptions=options;
    }
    void Initialize() override;
    MeasureType GetValue(const ParametersType & parameters) const override;
    void GetDerivative(const ParametersType & parameters, DerivativeType & derivative) const override
    { MeasureType value; GetValueAndDerivative(parameters,value,derivative); }
    std::string ExecutionDescription() const { return m_Execution; }
    mplus::cuda::Statistics CudaStatistics() const
    {
#ifdef MPLUS_WITH_CUDA
      if(m_Cuda) return m_Cuda->Stats();
#endif
      return {};
    }

    void GetValueAndDerivative(const ParametersType &parameters,
                               MeasureType &value,
                               DerivativeType &derivative) const ITK_OVERRIDE;

protected:
    MplusMeanSquaresImageToImageMetric() = default;
    ~MplusMeanSquaresImageToImageMetric() ITK_OVERRIDE = default;

private:
    bool m_CudaRequested=false, m_CudaAutomatic=false;
    mplus::cuda::Options m_CudaOptions;
    mutable std::string m_Execution="CPU MSE";
    mutable bool m_CudaUnavailable=false;
    bool PrepareCuda() const;
#ifdef MPLUS_WITH_CUDA
    mutable std::unique_ptr<mplus::cuda::BSplineMSE> m_Cuda;
    mutable ModifiedTimeType m_CudaMovingTime=0;
    mutable ParametersType m_CudaFixedParameters;
    mutable const TransformType * m_CudaTransform=nullptr;
#endif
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
