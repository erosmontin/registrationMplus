#pragma once
#include "itkMattesMutualInformationImageToImageMetric.h"
#include "itkBSplineTransform.h"
#include "itkLinearInterpolateImageFunction.h"
#include "cuda/Execution.h"
#include <type_traits>
#include <algorithm>
#include <limits>
#include <stdexcept>
#ifdef MPLUS_WITH_CUDA
#include "cuda/BSplineMSE.h"
#endif

namespace itk {
// Shared legacy Mattes CUDA bridge. CPU estimation, fixed sampling and public
// contracts remain ITK's. GPU initialization avoids the dense PDF/parameter
// tensor even when the CPU NMI implementation requires explicit derivatives.
template<class F,class M>
class CudaMattesAdapter : public MattesMutualInformationImageToImageMetric<F,M>
{
public:
  using Superclass=MattesMutualInformationImageToImageMetric<F,M>;
  using typename Superclass::ParametersType;
  using typename Superclass::DerivativeType;
  using typename Superclass::MeasureType;
  void SetCudaExecution(bool enabled,bool automatic,mplus::cuda::Options options)
  { m_Requested=enabled;m_Automatic=automatic;m_Options=options; }
  std::string ExecutionDescription() const { return m_Execution; }
  mplus::cuda::Statistics CudaStatistics() const
  {
#ifdef MPLUS_WITH_CUDA
    if(m_Cuda)return m_Cuda->Stats();
#endif
    return {};
  }
  const typename Superclass::JointPDFType::Pointer GetJointPDF() const
  {
    auto pdf=Superclass::GetJointPDF();
#ifdef MPLUS_WITH_CUDA
    if(m_Cuda){auto data=m_Cuda->HistogramPDF();std::copy(data.begin(),data.end(),pdf->GetBufferPointer());}
#endif
    return pdf;
  }
  const typename Superclass::JointPDFDerivativesType::Pointer GetJointPDFDerivatives() const
  {
#ifdef MPLUS_WITH_CUDA
    if(m_Cuda)throw std::logic_error("CUDA Mattes uses sparse derivatives; dense PDF-parameter tensor export requires CPU execution");
#endif
    return Superclass::GetJointPDFDerivatives();
  }
  void Initialize() override
  {
    m_Execution=m_Normalized?"CPU NMI":"CPU MI";
#ifdef MPLUS_WITH_CUDA
    m_Cuda.reset();
#endif
    bool eligible=false;
    if(m_Automatic && !m_Requested)m_Execution+=" (auto: CPU; CUDA speed/RAM benefit unproven for MI/NMI)";
    if(m_Requested)
    {
      if constexpr(F::ImageDimension==3 && M::ImageDimension==3 && std::is_same_v<typename M::PixelType,float>)
        eligible=dynamic_cast<BSplineTransform<double,3,3> *>(this->m_Transform.GetPointer()) &&
          dynamic_cast<LinearInterpolateImageFunction<M,double> *>(this->m_Interpolator.GetPointer()) &&
          !this->GetMovingImageMask() && !this->GetComputeGradient() && !m_Disabled;
      if(!eligible)m_Execution+=" (CUDA unsupported transform/interpolator/moving mask/gradient mode or v4)";
#ifndef MPLUS_WITH_CUDA
      if(eligible && m_Requested)itkExceptionMacro("CUDA Mattes requires MPLUS_ENABLE_CUDA=ON");
      if(eligible)m_Execution+=" (auto: CPU-only build)";
      eligible=false;
#endif
    }
    const bool explicitPDF=this->GetUseExplicitPDFDerivatives();
    const auto seed=this->m_RandomSeed;
    if(eligible)this->SetUseExplicitPDFDerivatives(false);
    Superclass::Initialize(); // unchanged ITK sampling, threshold/mask/index list
    this->SetUseExplicitPDFDerivatives(explicitPDF);
#ifdef MPLUS_WITH_CUDA
    if(eligible)
    {
      try
      {
        if constexpr(F::ImageDimension==3 && M::ImageDimension==3 && std::is_same_v<typename M::PixelType,float>)
        {
          m_Histogram.bins=this->GetNumberOfHistogramBins();m_Histogram.normalized=m_Normalized;
          auto image=this->m_MovingImage.GetPointer();
          const auto n=image->GetBufferedRegion().GetNumberOfPixels();
          const auto * data=image->GetBufferPointer();
          m_Histogram.minimum=*std::min_element(data,data+n);m_Histogram.maximum=*std::max_element(data,data+n);
          BuildCuda();
        }
      }
      catch(const std::exception & error)
      {
        m_Cuda.reset();
        if(!m_Automatic)throw;
        // Failed setup has not evaluated an objective. Restore the exact sampler
        // seed before rebuilding the original CPU explicit-PDF state.
        this->m_RandomSeed=seed;Superclass::Initialize();
        m_Execution+=std::string(" (auto CUDA unavailable: ")+error.what()+")";
      }
    }
#endif
  }
protected:
  bool m_Normalized=false,m_Disabled=false;
  void DisableCuda(const std::string & description)
  {
#ifdef MPLUS_WITH_CUDA
    m_Cuda.reset();
#endif
    m_Execution=description;
  }
  bool TryCuda(const ParametersType & parameters,MeasureType & value,DerivativeType * derivative) const
  {
#ifdef MPLUS_WITH_CUDA
    if(m_Cuda)
    {
      auto bs=dynamic_cast<const BSplineTransform<double,3,3> *>(this->m_Transform.GetPointer());
      if(this->m_MovingImage->GetMTime()!=m_MovingTime || bs!=m_CachedTransform || bs->GetFixedParameters()!=m_FixedParameters)
        BuildCuda();
      this->m_Transform->SetParameters(parameters);
      if(derivative)derivative->SetSize(parameters.Size());
      value=m_Cuda->EvaluateHistogram(parameters.data_block(),derivative?derivative->data_block():nullptr);
      return true;
    }
#endif
    return false;
  }
private:
  bool m_Requested=false,m_Automatic=false;
  mplus::cuda::Options m_Options;
  mutable std::string m_Execution="CPU MI";
#ifdef MPLUS_WITH_CUDA
  mutable std::unique_ptr<mplus::cuda::BSplineMSE> m_Cuda;
  mplus::cuda::Histogram m_Histogram;
  mutable ModifiedTimeType m_MovingTime=0;
  mutable const BSplineTransform<double,3,3> * m_CachedTransform=nullptr;
  mutable ParametersType m_FixedParameters;
  void BuildCuda() const
  {
    if constexpr(F::ImageDimension==3 && M::ImageDimension==3 && std::is_same_v<typename M::PixelType,float>)
    {
      m_Cuda.reset();
      auto bs=dynamic_cast<const BSplineTransform<double,3,3> *>(this->m_Transform.GetPointer());
      if(!bs)throw std::runtime_error("CUDA Mattes changed transform: Initialize required");
      const auto image=this->m_MovingImage.GetPointer();const auto region=image->GetBufferedRegion();
      mplus::cuda::Geometry g;
      auto indexToPhysical=image->GetDirection();
      for(int a=0;a<3;++a)for(int d=0;d<3;++d)indexToPhysical[a][d]*=image->GetSpacing()[d];
      const auto physicalToIndex=indexToPhysical.GetInverse();
      for(int a=0;a<3;++a)
      {
        if(region.GetSize()[a]>static_cast<std::size_t>(std::numeric_limits<int>::max()))throw std::invalid_argument("CUDA image dimension exceeds integer limit");
        g.size[a]=region.GetSize()[a];g.start[a]=region.GetIndex()[a];g.origin[a]=image->GetOrigin()[a];g.spacing[a]=image->GetSpacing()[a];
        for(int d=0;d<3;++d)g.physicalToIndex[3*a+d]=physicalToIndex[a][d];
      }
      std::vector<mplus::cuda::Sample> samples(this->m_FixedImageSamples.size());std::vector<int> bins(samples.size());
      for(std::size_t i=0;i<samples.size();++i)
      {
        const auto & source=this->m_FixedImageSamples[i];auto & s=samples[i];
        for(int a=0;a<3;++a)s.point[a]=source.point[a];s.fixedValue=source.value;bins[i]=source.valueIndex;
        typename BSplineTransform<double,3,3>::WeightsType w;
        typename BSplineTransform<double,3,3>::ParameterIndexArrayType indices;
        typename BSplineTransform<double,3,3>::OutputPointType mapped;bool inside;
        bs->TransformPoint(source.point,mapped,w,indices,inside);
        for(int k=0;k<64;++k){s.index[k]=inside?static_cast<int>(indices[k]):-1;s.weight[k]=inside?w[k]:0;}
      }
      auto pipeline=std::make_unique<mplus::cuda::BSplineMSE>(image->GetBufferPointer(),g,samples,bs->GetNumberOfParametersPerDimension(),m_Options);
      pipeline->ConfigureHistogram(m_Histogram,bins);m_Cuda=std::move(pipeline);
      m_MovingTime=image->GetMTime();m_CachedTransform=bs;m_FixedParameters=bs->GetFixedParameters();
      m_Execution=std::string("CUDA B-spline / interpolation / ")+(m_Normalized?"NMI":"MI")+" histogram / sparse derivative on "+m_Cuda->Stats().deviceName;
    }
  }
#endif
};
}
