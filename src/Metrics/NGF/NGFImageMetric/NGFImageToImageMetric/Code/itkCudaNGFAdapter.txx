// Included inside namespace itk by the NGF implementation. CPU initialization
// retains noise estimation and fixed/native precomputed fields unchanged.
template<class F,class M>
void NormalizedGradientFieldImageToImageMetric<F,M>::InitializeCuda()
{
  m_CudaExecution="CPU NGF";
#ifdef MPLUS_WITH_CUDA
  m_Cuda.reset();m_CudaParameters.SetSize(0);m_CudaDerivative.SetSize(0);
#endif
  if(!m_CudaRequested)
  {
    if(m_CudaAutomatic)m_CudaExecution+=" (auto: CPU; CUDA performance unproven for NGF)";
    return;
  }
  if constexpr(F::ImageDimension==3 && M::ImageDimension==3 &&
               std::is_same_v<typename F::PixelType,float> && std::is_same_v<typename M::PixelType,float>)
  {
    using BSpline=BSplineTransform<double,3,3>;
    auto bs=dynamic_cast<BSpline *>(this->m_Transform.GetPointer());
    const auto region=this->m_FixedImage->GetBufferedRegion();
    bool zeroStart=true;for(int d=0;d<3;++d)zeroStart&=region.GetIndex()[d]==0;
    int evaluator=-1;
    if(dynamic_cast<NGFScalarKernel<MovingNGFType,FixedNGFType>*>(m_Evaluator.get()))evaluator=0;
    if(dynamic_cast<NGFCrossKernel<MovingNGFType,FixedNGFType>*>(m_Evaluator.get()))evaluator=1;
    if(dynamic_cast<NGFScaledDeltaKernel<MovingNGFType,FixedNGFType>*>(m_Evaluator.get()))evaluator=2;
    if(dynamic_cast<NGFDeltaKernel<MovingNGFType,FixedNGFType>*>(m_Evaluator.get()))evaluator=3;
    if(dynamic_cast<NGFDelta2Kernel<MovingNGFType,FixedNGFType>*>(m_Evaluator.get()))evaluator=4;
    if(!bs || !dynamic_cast<LinearInterpolateImageFunction<M,double>*>(this->m_Interpolator.GetPointer()) ||
       !zeroStart || region!=this->m_FixedImage->GetLargestPossibleRegion() || m_ReferenceAdjoint || evaluator<0)
    {
      m_CudaExecution+=" (CUDA requires float3 cubic B-spline, linear interpolation, full zero-start fixed buffer, built-in kernel, non-reference adjoint)";
      return;
    }
#ifdef MPLUS_WITH_CUDA
    try
    {
      const auto geometry=[](const auto * image) {
        mplus::cuda::Geometry g;
        auto matrix=image->GetDirection();
        for(int a=0;a<3;++a)for(int d=0;d<3;++d)matrix[a][d]*=image->GetSpacing()[d];
        const auto inverse=matrix.GetInverse();
        for(int a=0;a<3;++a)
        {
          if(image->GetBufferedRegion().GetSize()[a]>static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw std::invalid_argument("CUDA NGF image dimension exceeds integer limit");
          g.size[a]=image->GetBufferedRegion().GetSize()[a];g.start[a]=image->GetBufferedRegion().GetIndex()[a];
          g.origin[a]=image->GetOrigin()[a];g.spacing[a]=image->GetSpacing()[a];
          for(int d=0;d<3;++d)g.physicalToIndex[a*3+d]=inverse[a][d];
        }
        return g;
      };
      const auto n=region.GetNumberOfPixels();
      std::vector<mplus::cuda::Sample> samples(n);
      std::vector<float> fixed(3*n),moving;
      std::vector<unsigned char> membership(n);
      std::size_t i=0;
      for(ImageRegionConstIteratorWithIndex<F> it(this->m_FixedImage,region);!it.IsAtEnd();++it,++i)
      {
        typename F::PointType point;this->m_FixedImage->TransformIndexToPhysicalPoint(it.GetIndex(),point);
        auto & s=samples[i];for(int d=0;d<3;++d){s.point[d]=point[d];fixed[3*i+d]=m_FixedNGF->GetBufferPointer()[i][d];}
        membership[i]=this->GetFixedImageRegion().IsInside(it.GetIndex());
        typename BSpline::WeightsType weights;typename BSpline::ParameterIndexArrayType indices;
        typename BSpline::OutputPointType mapped;bool inside;
        bs->TransformPoint(point,mapped,weights,indices,inside);
        for(int k=0;k<64;++k){s.index[k]=inside?static_cast<int>(indices[k]):-1;s.weight[k]=inside?weights[k]:0;}
      }
      mplus::cuda::NGFSettings settings;settings.grid=geometry(this->m_FixedImage.GetPointer());
      settings.noise=m_MovingNGFEvaluator->GetNoise();settings.evaluator=evaluator;settings.precomputed=m_PrecomputeGradient;
      for(int a=0;a<3;++a)for(int d=0;d<3;++d)settings.direction[a*3+d]=this->m_FixedImage->GetDirection()[a][d];
      if(m_PrecomputeGradient)
      {
        moving.resize(3*m_PrecomputedMovingNGF->GetBufferedRegion().GetNumberOfPixels());
        for(std::size_t j=0;j<moving.size();++j)moving[j]=m_PrecomputedMovingNGF->GetBufferPointer()[j/3][j%3];
      }
      auto pipeline=std::make_unique<mplus::cuda::BSplineMSE>(this->m_MovingImage->GetBufferPointer(),
        geometry(this->m_MovingImage.GetPointer()),samples,bs->GetNumberOfParametersPerDimension(),m_CudaOptions);
      pipeline->ConfigureNGF(settings,fixed,membership,moving);
      m_Cuda=std::move(pipeline);m_CudaMovingTime=this->m_MovingImage->GetMTime();m_CudaFixedTime=this->m_FixedImage->GetMTime();
      m_CudaGrid=bs->GetFixedParameters();
      m_CudaExecution=std::string("CUDA NGF ")+(m_PrecomputeGradient?"precomputed vector interpolation":"warp / physical gradient / dynamic eta adjoint")+
        " / sparse transpose on "+m_Cuda->Stats().deviceName+" (CPU noise estimation and initialization)";
    }
    catch(const std::exception & error)
    {
      m_Cuda.reset();if(!m_CudaAutomatic)throw;
      m_CudaExecution=std::string("CPU NGF (auto CUDA unavailable: ")+error.what()+")";
    }
#else
    if(!m_CudaAutomatic)itkExceptionMacro("CUDA NGF requires MPLUS_ENABLE_CUDA=ON");
    m_CudaExecution+=" (auto: CPU-only build)";
#endif
  }
  else m_CudaExecution+=" (unsupported CUDA pixel type/dimension)";
}

template<class F,class M>
bool NormalizedGradientFieldImageToImageMetric<F,M>::TryCuda(
    const TransformParametersType & parameters,MeasureType & value,DerivativeType * derivative) const
{
#ifdef MPLUS_WITH_CUDA
  if(m_Cuda)
  {
    if(this->m_MovingImage->GetMTime()!=m_CudaMovingTime || this->m_FixedImage->GetMTime()!=m_CudaFixedTime ||
       this->m_Transform->GetFixedParameters()!=m_CudaGrid)
      itkExceptionMacro("CUDA NGF image/grid changed; call Initialize before evaluation");
    this->m_Transform->SetParameters(parameters);
    if(m_CudaParameters!=parameters || (derivative && m_CudaDerivative.Size()==0))
    {
      m_CudaDerivative.SetSize(derivative?parameters.Size():0);
      m_CudaValue=m_Cuda->EvaluateNGF(parameters.data_block(),derivative?m_CudaDerivative.data_block():nullptr);
      m_CudaParameters=parameters;
    }
    value=m_CudaValue;if(derivative)*derivative=m_CudaDerivative;
    return true;
  }
#endif
  return false;
}
