/*=========================================================================

Program:   Insight Segmentation & Registration Toolkit
Module:    $RCSfile: itkNormalizedGradientFieldImageToImageMetric.txx,v $
Language:  C++
Date:      $Date: 2008-07-03 22:26:16 $
Version:   $Revision: 1.20 $

Copyright (c) 2002 Insight Consortium. All rights reserved.
See ITKCopyright.txt or http://www.itk.org/HTML/Copyright.htm for details.

This software is distributed WITHOUT ANY WARRANTY; without even 
the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR 
PURPOSE.  See the above copyright notices for more information.

=========================================================================*/
#ifndef __itkNormalizedGradientFieldImageToImageMetric_txx
#define __itkNormalizedGradientFieldImageToImageMetric_txx

#include "itkNormalizedGradientFieldImageToImageMetric.h"
#include "itkNumericTraits.h"
#include "itkImageRegionConstIteratorWithIndex.h"
//#include "itkVectorBSplineInterpolateImageFunction.h"
#include <itkScaleTransform.h>
#include <iostream>
#include <iomanip>
#include <cstdio>

NS_BEGIN(itk)

/**
 * Constructor
 */
template <class TFixedImage, class TMovingImage> 
NormalizedGradientFieldImageToImageMetric<TFixedImage,TMovingImage>
::NormalizedGradientFieldImageToImageMetric()
{m_FixedNoise=1;
	m_MovingNoise=1;
	m_PrecomputeGradient=false;
}


/**
 * Initialize
 */
template <class TFixedImage, class TMovingImage> 
void
NormalizedGradientFieldImageToImageMetric<TFixedImage,TMovingImage>
::Initialize(void)
{

	Superclass::Initialize();
	
	m_MovingNGFEvaluator =  ImageToNGFFilter<TransformedMovingImageType>::New(); 
	
	m_TransformMovingImageFilter = TransformMovingImageFilterType::New();
	
	m_TransformMovingImageFilter->SetTransform(    this->m_Transform );
	m_TransformMovingImageFilter->SetInterpolator( this->m_Interpolator );
	m_TransformMovingImageFilter->SetInput( this->m_MovingImage );
	
	m_TransformMovingImageFilter->SetDefaultPixelValue( 0 );
	
	
	
	m_TransformMovingImageFilter->SetSize( this->m_FixedImage->GetLargestPossibleRegion().GetSize() );
	m_TransformMovingImageFilter->SetOutputOrigin( this->m_FixedImage->GetOrigin() );
	m_TransformMovingImageFilter->SetOutputSpacing( this->m_FixedImage->GetSpacing() );
	m_TransformMovingImageFilter->SetOutputDirection( this->m_FixedImage->GetDirection() );
	
	m_MovingNGFEvaluator->SetInput(m_TransformMovingImageFilter->GetOutput()); 
	m_MovingNGFEvaluator->SetNoise( m_MovingNoise );
	typename  ImageToNGFFilter<FixedImageType>::Pointer ngf_eval = ImageToNGFFilter<FixedImageType>::New(); 
	ngf_eval->SetInput(this->m_FixedImage); 
	ngf_eval->SetNoise( m_FixedNoise );
	ngf_eval->Update(); 
	m_FixedNGF = ngf_eval->GetOutput(); 
	
	m_MovingNGFEvaluator->Update(); 
	m_MovingNGF = m_MovingNGFEvaluator->GetOutput(); 

	for (unsigned int i=0; i<TMovingImage::ImageDimension; i++) {
		m_GradientOperators[i].SetDirection( i );
		m_GradientOperators[i].CreateDirectional();
		
		m_GradientFilters[i] = GradientFilter::New();
		
		m_GradientFilters[i]->OverrideBoundaryCondition( &m_MovedBoundCond );
		m_GradientFilters[i]->SetOperator( m_GradientOperators[i] );
		
		m_GradientFilters[i]->SetInput( m_MovingNGF );
		
		m_GradientFilters[i]->UpdateLargestPossibleRegion();
		m_GradientComponent[i] = m_GradientFilters[i]->GetOutput(); 
	}

	if (!m_Evaluator.get())
		m_Evaluator.reset(new NGFScaledDeltaKernel<MovingNGFType,FixedNGFType>); 

	// ── precompute moving-image NGF once, resample each iteration ──────────
	if (m_PrecomputeGradient)
	{
		typename ImageToNGFFilter<TMovingImage>::Pointer nativeNGF =
		    ImageToNGFFilter<TMovingImage>::New();
		nativeNGF->SetInput(this->m_MovingImage);
		nativeNGF->SetNoise(m_MovingNoise);
		nativeNGF->Update();
		m_PrecomputedMovingNGF = nativeNGF->GetOutput();
		m_PrecomputedMovingNGF->DisconnectPipeline();

		// set up the vector resampler
		m_VectorResampler = VectorResampleType::New();
		m_VectorResampler->SetInput(m_PrecomputedMovingNGF);
		m_VectorResampler->SetTransform(this->m_Transform);
		m_VectorResampler->SetSize(
		    this->m_FixedImage->GetLargestPossibleRegion().GetSize());
		m_VectorResampler->SetOutputOrigin(this->m_FixedImage->GetOrigin());
		m_VectorResampler->SetOutputSpacing(this->m_FixedImage->GetSpacing());
		m_VectorResampler->SetOutputDirection(this->m_FixedImage->GetDirection());

		typedef VectorLinearInterpolateImageFunction<MovingNGFType, double>
		    VectorInterpolatorType;
		typename VectorInterpolatorType::Pointer vecInterp =
		    VectorInterpolatorType::New();
		m_VectorResampler->SetInterpolator(vecInterp);

		// initial resample so m_MovingNGF is valid
		m_VectorResampler->Update();
		m_MovingNGF = m_VectorResampler->GetOutput();

		// reconnect gradient-of-NGF filters to the resampled field
		for (unsigned int i = 0; i < TMovingImage::ImageDimension; ++i)
		{
			m_GradientFilters[i]->SetInput(m_MovingNGF);
			m_GradientFilters[i]->UpdateLargestPossibleRegion();
			m_GradientComponent[i] = m_GradientFilters[i]->GetOutput();
		}

		std::cout << "[NGF] Precompute-gradient mode enabled: moving NGF "
		             "computed once and will be resampled each iteration."
		          << std::endl;
	}

    m_CachedValueParameters.SetSize(0);
    m_CachedParameters = this->m_Transform->GetParameters();
    m_CachedGradient = this->GetGradient(m_CachedParameters);
}

template <class TFixedImage, class TMovingImage> 
void 
NormalizedGradientFieldImageToImageMetric<TFixedImage,TMovingImage>
::Initialize(const FixedImageType *fixed, 
	     const MovingImageType *moving, 
	     TransformType   *transform, 
	     InterpolatorType *interp, 
	     const RegionType&      fixedRegion)
{
	this->SetFixedImage(fixed); 
	this->SetMovingImage(moving); 
	this->SetTransform(transform); 
	this->SetInterpolator(interp); 
	this->SetFixedImageRegion(fixedRegion); 
	Initialize(); 
}

template <class FI, class MI> 
void NormalizedGradientFieldImageToImageMetric<FI,MI>::SetEvaluator(EvaluatorKernelType *evaluator)
{
	m_Evaluator.reset(evaluator);
}

/**
 * Update m_MovingNGF from the precomputed NGF via vector resampling.
 */
template <class FI, class MI>
void
NormalizedGradientFieldImageToImageMetric<FI,MI>::UpdatePrecomputedMovingNGF() const
{
	m_VectorResampler->Modified();
	m_VectorResampler->Update();
	// m_MovingNGF already points to the resampler output
}

/**
 * Get the value of the similarity measure
 */
/** Get the derivatives of the match measure. */
template <class FI, class MI> 
void NormalizedGradientFieldImageToImageMetric<FI,MI>::GetDerivative(
    const TransformParametersType & parameters,
    DerivativeType  & derivative ) const
{
    if (!m_CachedGradient || parameters != m_CachedParameters) {
        m_CachedGradient = this->GetGradient(parameters);
        m_CachedParameters = parameters;
    }
    typename MovingNGFType::Pointer gradient = m_CachedGradient;
    const unsigned int ParametersDimension = this->GetNumberOfParameters();
    derivative = DerivativeType( ParametersDimension );
    derivative.Fill( NumericTraits<ITK_TYPENAME DerivativeType::ValueType>::Zero );

    // Get region and size
    const RegionType& region = this->GetFixedImageRegion();
    const size_t numPixels = region.GetNumberOfPixels();

    // Use raw buffer pointers for cache-friendly access
    const auto* gradientBuffer = gradient->GetBufferPointer();

    int numThreads = 1;
    #ifdef _OPENMP
    numThreads = omp_get_max_threads();
    #endif
    std::vector<DerivativeType> threadDerivatives(numThreads, DerivativeType(ParametersDimension));
    for (int t = 0; t < numThreads; ++t)
        threadDerivatives[t].Fill(NumericTraits<typename DerivativeType::ValueType>::Zero);

    #pragma omp parallel
    {
        int tid = 0;
        #ifdef _OPENMP
        tid = omp_get_thread_num();
        #endif

        itk::ImageRegionConstIteratorWithIndex<FixedNGFType> ifi(m_FixedNGF, region);
        // Advance iterator to the correct starting point for this thread
        size_t idx = 0;
        size_t start = 0, end = numPixels;
        #ifdef _OPENMP
        size_t chunk = (numPixels + omp_get_num_threads() - 1) / omp_get_num_threads();
        start = tid * chunk;
        end = std::min(numPixels, (tid + 1) * chunk);
        #endif
        TransformJacobianType jacobian(FI::ImageDimension,ParametersDimension);
        for (; idx < start && !ifi.IsAtEnd(); ++idx, ++ifi) {}

        for (; idx < end && !ifi.IsAtEnd(); ++idx, ++ifi) {
            typename FixedImageType::IndexType index = ifi.GetIndex();
            typename FixedImageType::PointType inputPoint;
            this->m_FixedImage->TransformIndexToPhysicalPoint(index, inputPoint);
            this->m_Transform->ComputeJacobianWithRespectToParameters(inputPoint,jacobian);
            const auto& gradVec = gradientBuffer[idx];

            for (unsigned int par = 0; par < ParametersDimension; ++par) {
                bool allZero = true;
                for (unsigned int dim = 0; dim < FI::ImageDimension; ++dim) {
                    if (jacobian(dim, par) != 0.0) {
                        allZero = false;
                        break;
                    }
                }
                if (allZero) continue;

                RealType sum = NumericTraits<RealType>::ZeroValue();
                for (unsigned int dim = 0; dim < FI::ImageDimension; ++dim) {
                    auto jacobianValue = jacobian(dim, par);
                    auto gradientValue = gradVec[dim];
                    if (jacobianValue != 0.0 && gradientValue != 0.0) {
                        sum += jacobianValue * gradientValue;
                    }
                }
                threadDerivatives[tid][par] += sum;
            }
        }
    }

    // Reduce
    for (int t = 0; t < numThreads; ++t)
        derivative += threadDerivatives[t];
    if(numPixels) for(unsigned p=0;p<ParametersDimension;++p) derivative[p]/=double(numPixels);
}

// GetValue: cache value
template <class FI, class MI> 
typename NormalizedGradientFieldImageToImageMetric<FI,MI>::MeasureType
NormalizedGradientFieldImageToImageMetric<FI,MI>::GetValue( const TransformParametersType & parameters ) const
{
    if (m_CachedValueParameters != parameters) {
        this->m_Transform->SetParameters(parameters); 
        if (m_PrecomputeGradient)
            UpdatePrecomputedMovingNGF();
        else
            m_MovingNGFEvaluator->Update(); 
        m_CachedValueParameters = parameters;
        m_CachedValue = DoGetValue();
    }
    return m_CachedValue; 
}

template <class FI, class MI> 
typename NormalizedGradientFieldImageToImageMetric<FI,MI>::MeasureType
NormalizedGradientFieldImageToImageMetric<FI,MI>::DoGetValue(  ) const
{
	ImageRegionConstIterator<MovingNGFType> iti(m_MovingNGF, this->GetFixedImageRegion()); 
	ImageRegionConstIterator<FixedNGFType> ifi(m_FixedNGF, this->GetFixedImageRegion());
	
	MeasureType value = MeasureType();
	
	while (!iti.IsAtEnd())  {
		value += m_Evaluator->Value(iti.Value(), ifi.Value()); 
		++iti; 
		++ifi; 
	}
	return value / this->GetFixedImageRegion().GetNumberOfPixels(); 
}

// GetValueAndDerivative: update both caches
template <class FI, class MI> 
void	
NormalizedGradientFieldImageToImageMetric<FI,MI>::GetValueAndDerivative( const TransformParametersType & parameters, 
									  MeasureType& Value, DerivativeType& derivative ) const
{
    // Update derivative (which may update m_MovingNGF etc.)
    GetDerivative(parameters, derivative);

    // Use cached value if available
    if (m_CachedValueParameters != parameters) {
        this->m_Transform->SetParameters(parameters); 
        if (m_PrecomputeGradient)
            UpdatePrecomputedMovingNGF();
        else
            m_MovingNGFEvaluator->Update(); 
        m_CachedValueParameters = parameters;
        m_CachedValue = DoGetValue();
    }
    Value = m_CachedValue;
}

template <class FI, class MI> 
typename NormalizedGradientFieldImageToImageMetric<FI,MI>::MovingNGFType::Pointer
NormalizedGradientFieldImageToImageMetric<FI,MI>::GetGradient(const TransformParametersType & parameters) const
{
	// transform moving image 
	this->m_Transform->SetParameters(parameters); 
	if (m_PrecomputeGradient)
		UpdatePrecomputedMovingNGF();
	else
		m_MovingNGFEvaluator->Update(); 

	ImageRegionConstIterator<MovingNGFType> iti(m_MovingNGF, this->GetFixedImageRegion()); 
	ImageRegionConstIterator<FixedNGFType> ifi(m_FixedNGF, this->GetFixedImageRegion());

	typename MovingNGFType::Pointer gradient = MovingNGFType::New(); 
	gradient->SetRegions(this->GetFixedImageRegion()); 
	gradient->Allocate(); 
	
	ImageRegionIterator<MovingNGFType> iout( gradient, this->GetFixedImageRegion());
	
	ImageRegionConstIterator<MovingNGFType> igrad[MI::ImageDimension]; 
	
	// evaluate the gradient NGF 
	for (size_t i = 0; i < MI::ImageDimension; ++i) {
		m_GradientFilters[i]->Update(); 
		igrad[i] = ImageRegionConstIterator<MovingNGFType>(m_GradientComponent[i], 
								   this->GetFixedImageRegion()); 
	}

	while (!iti.IsAtEnd())  {
		
		m_Evaluator->Gradient(iout.Value(),iti.Value(),igrad,ifi.Value()); 
		iout.Value() *= -1; // flip sign to match optimizer convention (RSGD maximizer)

		++iti; 
		++ifi; 
		++iout; 
		for (size_t i = 0; i < MI::ImageDimension; ++i) {
			++igrad[i]; 
		}
	}
	return gradient; 
}

NS_END(itk)


#endif

