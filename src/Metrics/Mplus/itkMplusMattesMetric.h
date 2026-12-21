#pragma once

#include "itkCudaMattesAdapter.h"
#include "itkMattesMutualInformationImageToImageMetricv4.h"
#include "itkLinearInterpolateImageFunction.h"

namespace itk
{
// Bridges the maintained v4 metric to Mplus's existing cost-function contract.
// Sampling stays in ITK's legacy sampler so ROI, seeds and biased index lists agree.
template <typename TFixedImage, typename TMovingImage>
class MplusMattesMetric : public CudaMattesAdapter<TFixedImage, TMovingImage>
{
public:
  using Self = MplusMattesMetric;
  using Superclass = CudaMattesAdapter<TFixedImage, TMovingImage>;
  using ImageMetric = ImageToImageMetric<TFixedImage, TMovingImage>;
  using V4Metric = MattesMutualInformationImageToImageMetricv4<TFixedImage, TMovingImage>;
  using Pointer = SmartPointer<Self>;
  using typename Superclass::ParametersType;
  using typename Superclass::MeasureType;
  using typename Superclass::DerivativeType;
  itkNewMacro(Self);
  itkTypeMacro(MplusMattesMetric, MattesMutualInformationImageToImageMetric);
  itkSetMacro(UseV4, bool);
  itkGetConstMacro(UseV4, bool);

  void Initialize() override
  {
    this->m_Disabled=m_UseV4;
    if (!m_UseV4)
    {
      Superclass::Initialize();
      return;
    }
    this->DisableCuda("CPU MI (ITK v4; CUDA unsupported)");
    if (!dynamic_cast<LinearInterpolateImageFunction<TMovingImage, double> *>(this->m_Interpolator.GetPointer()))
      itkExceptionMacro("Mattes v4 currently requires a linear moving-image interpolator; use legacy otherwise");
    ImageMetric::Initialize();
    this->m_FixedImageSamples.resize(this->m_NumberOfFixedImageSamples);
    if (this->m_UseSequentialSampling)
      this->SampleFullFixedImageRegion(this->m_FixedImageSamples);
    else if (this->m_UseFixedImageIndexes)
      this->SampleFixedImageIndexes(this->m_FixedImageSamples);
    else
      this->SampleFixedImageRegion(this->m_FixedImageSamples);

    auto points = V4Metric::FixedSampledPointSetType::New();
    for (SizeValueType i = 0; i < this->m_FixedImageSamples.size(); ++i)
      points->SetPoint(i, this->m_FixedImageSamples[i].point);
    m_V4 = V4Metric::New();
    m_V4->SetFixedImage(this->m_FixedImage);
    m_V4->SetMovingImage(this->m_MovingImage);
    m_V4->SetMovingTransform(this->m_Transform);
    m_V4->SetMovingInterpolator(this->m_Interpolator);
    m_V4->SetVirtualDomainFromImage(this->m_FixedImage);
    m_V4->SetFixedSampledPointSet(points);
    m_V4->UseSampledPointSetOn();
    m_V4->SetMovingImageMask(this->GetMovingImageMask());
    // The sampler already applies the hard/soft fixed ROI policy. Applying a
    // fixed mask again here would discard the soft-ROI background samples.
    m_V4->SetNumberOfHistogramBins(this->GetNumberOfHistogramBins());
    m_V4->SetMaximumNumberOfWorkUnits(this->GetNumberOfWorkUnits());
    m_V4->SetUseFixedImageGradientFilter(false);
    m_V4->SetUseMovingImageGradientFilter(false);
    m_V4->Initialize();
  }

  MeasureType GetValue(const ParametersType & parameters) const override
  {
    MeasureType gpuValue;
    if (!m_UseV4 && this->TryCuda(parameters,gpuValue,nullptr)) return gpuValue;
    if (!m_UseV4)
      return Superclass::GetValue(parameters);
    this->m_Transform->SetParameters(parameters);
    return m_V4->GetValue();
  }

  void GetDerivative(const ParametersType & parameters, DerivativeType & derivative) const override
  {
    MeasureType value;
    this->GetValueAndDerivative(parameters, value, derivative);
  }

  void GetValueAndDerivative(const ParametersType & parameters, MeasureType & value,
                            DerivativeType & derivative) const override
  {
    if (!m_UseV4 && this->TryCuda(parameters,value,&derivative)) return;
    if (!m_UseV4)
    {
      Superclass::GetValueAndDerivative(parameters, value, derivative);
      return;
    }
    this->m_Transform->SetParameters(parameters);
    m_V4->GetValueAndDerivative(value, derivative);
    // v4 returns a descent direction; Mplus/RSGD/LBFGS(B) expect dE/dp.
    derivative *= -1.0;
  }

protected:
  MplusMattesMetric() = default;

private:
  bool m_UseV4 = false;
  typename V4Metric::Pointer m_V4;
};
} // namespace itk
