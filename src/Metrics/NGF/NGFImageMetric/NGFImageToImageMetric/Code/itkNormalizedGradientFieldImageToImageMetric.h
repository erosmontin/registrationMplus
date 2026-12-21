/*=========================================================================

  Program:   Insight Segmentation & Registration Toolkit
  Module:    $RCSfile: itkNormalizedGradientFieldsImageToImageMetric.h,v $
  Language:  C++
  Date:      $Date: 2008-06-29 01:24:10 $
  Version:   $Revision: 1.9 $

  Copyright (c) Insight Software Consortium. All rights reserved.
  See ITKCopyright.txt or http://www.itk.org/HTML/Copyright.htm for details.

     This software is distributed WITHOUT ANY WARRANTY; without even
     the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
     PURPOSE.  See the above copyright notices for more information.

=========================================================================*/
#ifndef __itkNormalizedGradientFieldsImageToImageMetric_h
#define __itkNormalizedGradientFieldsImageToImageMetric_h

#include <itkImageToImageMetric.h>
#include <itkResampleImageFilter.h>
#include <itkSobelOperator.h>
#include <itkDerivativeOperator.h>
#include <itkVectorNeighborhoodOperatorImageFilter.h>
#include <itkVectorLinearInterpolateImageFunction.h>
#include <itkLinearInterpolateImageFunction.h>
#include <itkZeroFluxNeumannBoundaryCondition.h>

#include "../../../../Mplus/cuda/Execution.h"
#include "../../../../Mplus/cuda/BSplineMSE.h"
#include "itkMyDefines.h"
#include "itkImageToNGFFilter.h" 
#include "itkNGFMetricKernel.h" 
#include "itkBSplineGridPointCache.h"

NS_BEGIN(itk)

/** 
 * \class NormalizedGradientFieldsImageToImageMetric
 * \brief Computes similarity between two objects to be registered base on 
 * Normalized Gradient Fields.  
 *
 * E. Haber and J. Modersitzki, "Beyond Mutual Information: A Simple and Robust
 * Alternative", in Bildverarbeitung für die Medizin 2005, eds. Meinzer, Handels, 
 * Horsch and Tolxdorff, 2005, pp. 350-354
 * and 
 * G. Wollny, M. J. Ledesma-Carbayo, P. Kellman, and A. Santos, "Exploiting 
 * Periodicity in Motion Compensation of Free-Breathing Myocardial Perfusion MRI", 
 * submitted to IEEE Trans. Med. Imag.   
 *
 * This Class is templated over the type of the images to be compared 
 * The code requires that both images create the same type of vector. 
 * \todo TheMetric doesn't support masking yet
 *
 * \ingroup RegistrationMetrics
 *
 */

template < class TFixedImage, class TMovingImage >
class ITK_EXPORT NormalizedGradientFieldImageToImageMetric :
public ImageToImageMetric< TFixedImage, TMovingImage>
{
public:

  /** Standard class typedefs. */
  typedef NormalizedGradientFieldImageToImageMetric           Self;
  typedef ImageToImageMetric<TFixedImage, TMovingImage > Superclass;

  typedef SmartPointer<Self>         Pointer;
  typedef SmartPointer<const Self>   ConstPointer;

  /** Method for creation through the object factory. */
  itkNewMacro(Self);

  /** Run-time type information (and related methods). */
  itkTypeMacro(NormalizedGradientFieldImageToImageMetric, ImageToImageMetric);


  /** Types transferred from the base class */
// Work around a Visual Studio .NET bug
#if defined(_MSC_VER) && (_MSC_VER == 1300)
  typedef double RealType;
#else
  typedef typename Superclass::RealType                 RealType;
#endif
  typedef typename Superclass::TransformType            TransformType;
  typedef typename Superclass::TransformPointer         TransformPointer;
  typedef typename Superclass::TransformParametersType  TransformParametersType;
  typedef typename Superclass::TransformJacobianType    TransformJacobianType;

  typedef typename Superclass::MeasureType              MeasureType;
  typedef typename Superclass::DerivativeType           DerivativeType;
  typedef typename Superclass::FixedImageType           FixedImageType;
  typedef typename Superclass::MovingImageType          MovingImageType;
  typedef typename Superclass::FixedImageConstPointer   FixedImageConstPointer;
  typedef typename Superclass::MovingImageConstPointer  MovingImageConstPointer;
  typedef typename Superclass::InterpolatorType         InterpolatorType;
  typedef typename FixedImageType::RegionType           RegionType; 


  typedef typename TFixedImage::PixelType               FixedImagePixelType;
  typedef typename TMovingImage::PixelType              MovedImagePixelType;
  typedef typename TMovingImage::RegionType::SizeType   SizeType;

  itkStaticConstMacro(FixedImageDimension, unsigned int, TFixedImage::ImageDimension);

  /** Types for transforming the moving image */
  typedef Image< FixedImagePixelType,
	  itkGetStaticConstMacro( FixedImageDimension ) >
	  TransformedMovingImageType;

  typedef typename ImageToNGFFilter<TransformedMovingImageType>::OutputImageType  MovingNGFType; 
  typedef typename ImageToNGFFilter<FixedImageType>::OutputImageType              FixedNGFType; 

  typedef NGFKernel<MovingNGFType,FixedNGFType> EvaluatorKernelType; 

  /** Get the derivatives of the match measure. */
  void GetDerivative( const TransformParametersType& parameters, DerivativeType& derivative ) const;

  /**  Get the value for single valued optimizers. */
  MeasureType GetValue( const TransformParametersType& parameters ) const;

  /**  Get value and derivatives for multiple valued optimizers. */
  void GetValueAndDerivative( const TransformParametersType & parameters,
                              MeasureType& Value, DerivativeType& derivative ) const;

  /** Initialize the Metric by making sure that all the components
   *  are present and plugged together correctly     */
  virtual void Initialize(void);

  /** Initialize the Metric by setting all the required components 
      \param fixed 
      \param moving
      \param transform
      \param interp
      \param fixedRegion
   */
  virtual void Initialize(const FixedImageType *fixed, 
			  const MovingImageType *moving, 
			  TransformType   *transform, 
			  InterpolatorType   *interp, 
			  const RegionType&         fixedRegion); 
  
  /**
    The the gradint of the cost function, public for testing purpouses
  */
  typename MovingNGFType::Pointer GetGradient(const TransformParametersType & parameters) const; 

  /**
     Sets the actual kernel evaluator to something else then the standard \a NGFScaledDeltaKernel
     \param evaluator
   */

  void SetEvaluator(EvaluatorKernelType *evaluator); 

	itkGetMacro( FixedNoise, double);
	itkSetMacro( FixedNoise, double);

	itkGetMacro( MovingNoise, double);
	itkSetMacro( MovingNoise, double);

	/** When true, the gradient of the moving image is computed once during
	 *  Initialize() and the resulting NGF vector field is resampled by the
	 *  current transform at every iteration instead of resampling the scalar
	 *  image and recomputing the gradient from scratch.  The derivative is
	 *  exact at differentiable interior points of this interpolated-vector-
	 *  field objective; vector components retain the existing untransformed
	 *  semantics. */
	itkGetMacro( PrecomputeGradient, bool);
	itkSetMacro( PrecomputeGradient, bool);
	itkBooleanMacro( PrecomputeGradient);

	/** When true, the warp-then-gradient derivative uses the original serial
	 *  transform/parameter accumulation (validation reference).  The default
	 *  fast path computes the same discrete derivative with factored B-spline
	 *  accumulation and a deterministic, thread-count-invariant reduction. */
	itkGetMacro( ReferenceAdjoint, bool);
	itkSetMacro( ReferenceAdjoint, bool);
	itkBooleanMacro( ReferenceAdjoint);

	/** Warp-then-gradient mode with a cubic BSplineTransform and a linear
	 *  interpolator: evaluate the transform at the NGF grid through a cached
	 *  per-point continuous index (bitwise identical to ITK) instead of
	 *  ResampleImageFilter, and reuse it in the adjoint. Default on. */
	itkGetMacro( UseBSplineGridCache, bool);
	itkSetMacro( UseBSplineGridCache, bool);
	itkBooleanMacro( UseBSplineGridCache);


  void SetCudaExecution(bool requested, bool automatic, mplus::cuda::Options options)
  { m_CudaRequested=requested; m_CudaAutomatic=automatic; m_CudaOptions=options; }
  std::string ExecutionDescription() const { return m_CudaExecution; }
  mplus::cuda::Statistics CudaStatistics() const
  {
#ifdef MPLUS_WITH_CUDA
    if(m_Cuda) return m_Cuda->Stats();
#endif
    return {};
  }

  // Explicit developer diagnostics after a joint evaluation; never optimizer work.
  mplus::cuda::NGFInspection InspectDynamicNGF() const
  {
#ifdef MPLUS_WITH_CUDA
    if(m_Cuda)return m_Cuda->InspectNGF();
#endif
    if(m_PrecomputeGradient)throw std::invalid_argument("inspection requires dynamic NGF");
    mplus::cuda::NGFInspection out;out.noise=m_MovingNGFEvaluator->GetNoise();
    out.effectiveEta=m_MovingNGFEvaluator->GetEffectiveEta();
    const auto input=m_MovingNGFEvaluator->GetInput();
    const auto raw=m_MovingNGFEvaluator->GetRawGradient();
    const auto n=input->GetBufferedRegion().GetNumberOfPixels();
    out.warped.assign(input->GetBufferPointer(),input->GetBufferPointer()+n);
    out.raw.resize(3*n);
    for(std::size_t i=0;i<n;++i)for(int d=0;d<3;++d)out.raw[3*i+d]=raw->GetBufferPointer()[i][d];
    return out;
  }

protected:
  NormalizedGradientFieldImageToImageMetric();
  virtual ~NormalizedGradientFieldImageToImageMetric() {};

private:
  
  NormalizedGradientFieldImageToImageMetric(const Self&); //purposely not implemented
  void operator=(const Self&); //purposely not implemented

  bool m_CudaRequested=false, m_CudaAutomatic=false;
  mplus::cuda::Options m_CudaOptions;
  std::string m_CudaExecution="CPU NGF";
  void InitializeCuda();
  bool TryCuda(const TransformParametersType&, MeasureType&, DerivativeType*) const;
#ifdef MPLUS_WITH_CUDA
  std::unique_ptr<mplus::cuda::BSplineMSE> m_Cuda;
  unsigned long m_CudaMovingTime=0, m_CudaFixedTime=0;
  TransformParametersType m_CudaGrid;
  mutable TransformParametersType m_CudaParameters;
  mutable DerivativeType m_CudaDerivative;
  mutable MeasureType m_CudaValue=0;
#endif

  // evaluate the cost value 
  MeasureType DoGetValue() const; 
  void ComputeWarpThenGradientDerivative(DerivativeType& derivative) const;
  void ComputePrecomputedFieldDerivative(DerivativeType& derivative) const;

  typedef ResampleImageFilter< MovingImageType, TransformedMovingImageType >
	  TransformMovingImageFilterType;

  typename TransformMovingImageFilterType::Pointer m_TransformMovingImageFilter;
  
  typename ImageToNGFFilter<TransformedMovingImageType>::Pointer m_MovingNGFEvaluator; 
  typename MovingNGFType::Pointer m_MovingNGF; 
  typename FixedNGFType::Pointer m_FixedNGF; 

  typename EvaluatorKernelType::Pointer m_Evaluator; 
  typedef VectorNeighborhoodOperatorImageFilter<MovingNGFType, MovingNGFType > GradientFilter;

  ZeroFluxNeumannBoundaryCondition<MovingNGFType>            m_MovedBoundCond;
  DerivativeOperator<float, TMovingImage::ImageDimension>    m_GradientOperators[TMovingImage::ImageDimension];
  
  typename GradientFilter::Pointer            m_GradientFilters[TMovingImage::ImageDimension]; 
  typename GradientFilter::OutputImagePointer m_GradientComponent[TMovingImage::ImageDimension];

	double m_FixedNoise;
	double m_MovingNoise;
	bool m_PrecomputeGradient;
	bool m_ReferenceAdjoint;
	bool m_UseBSplineGridCache;
	mutable bool m_BSplineGridCacheActive;
	mutable BSplineGridPointCache<TFixedImage::ImageDimension> m_BSplineGridCache;
	mutable typename TransformedMovingImageType::Pointer m_WarpedMovingImage;

  /** Warp the moving image onto the NGF grid with the B-spline grid cache.
   *  Returns false when the cache does not apply (caller uses the resampler). */
  bool WarpMovingWithBSplineGridCache() const;

  /** Parallel transform/parameter accumulation of the warp-then-gradient adjoint. */
  template <class TScalarAdjointImage>
  void AccumulateWarpThenGradientDerivative(const TScalarAdjointImage * scalarAdjoint,
                                            DerivativeType & derivative) const;

  /** Precomputed NGF of the moving image in its native space. */
  typename MovingNGFType::Pointer m_PrecomputedMovingNGF;

  /** Vector resampler used when m_PrecomputeGradient is true. */
  typedef ResampleImageFilter<MovingNGFType, MovingNGFType, double> VectorResampleType;
  typename VectorResampleType::Pointer m_VectorResampler;

  /** Update m_MovingNGF by resampling the precomputed NGF. */
  void UpdatePrecomputedMovingNGF() const;
  void UpdateMovingField(const TransformParametersType& parameters) const;

  mutable TransformParametersType m_CachedMovingFieldParameters;
  mutable TransformParametersType m_CachedValueParameters;
  mutable MeasureType m_CachedValue;

  
};

NS_END(itk)

#ifndef ITK_MANUAL_INSTANTIATION
#include "itkNormalizedGradientFieldImageToImageMetric.txx"
#endif

#endif
