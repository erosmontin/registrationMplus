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
#include "itkImageRegionIteratorWithIndex.h"
#include "itkBSplineTransform.h"
#include "itkContinuousIndex.h"
#include "itkLinearInterpolateImageFunction.h"
//#include "itkVectorBSplineInterpolateImageFunction.h"
#include <itkScaleTransform.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <cstdio>
#include <limits>
#include <vector>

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
	m_ReferenceAdjoint=false;
	m_UseBSplineGridCache=true;
	m_BSplineGridCacheActive=false;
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
	m_MovingNGFEvaluator->SetPreserveRawGradient(!m_PrecomputeGradient);
	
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

		typedef LinearInterpolateImageFunction<MovingNGFType, double>
		    VectorInterpolatorType;
		typename VectorInterpolatorType::Pointer vecInterp =
		    VectorInterpolatorType::New();
		m_VectorResampler->SetInterpolator(vecInterp);

		// initial resample so m_MovingNGF is valid
		m_VectorResampler->Update();
		m_MovingNGF = m_VectorResampler->GetOutput();

		// reconnect gradient-of-NGF filters to the resampled field
		for (unsigned int i = 0; i < TMovingImage::ImageDimension; ++i)
			m_GradientFilters[i]->SetInput(m_MovingNGF);

		std::cout << "[NGF] Precompute-gradient mode enabled: moving NGF "
		             "computed once and will be resampled each iteration."
		          << std::endl;
	}

    m_CachedMovingFieldParameters = this->m_Transform->GetParameters();
    m_CachedValueParameters.SetSize(0);
    m_WarpedMovingImage = nullptr;
    m_BSplineGridCache.Invalidate();
    m_BSplineGridCacheActive = false;
    InitializeCuda();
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

template <class FI, class MI>
void
NormalizedGradientFieldImageToImageMetric<FI,MI>::UpdateMovingField(
	const TransformParametersType& parameters) const
{
	if (parameters == m_CachedMovingFieldParameters)
	    return;

	this->m_Transform->SetParameters(parameters);
	if (m_PrecomputeGradient)
	    UpdatePrecomputedMovingNGF();
	else
	{
	    if (WarpMovingWithBSplineGridCache())
	    {
	        if (m_MovingNGFEvaluator->GetInput() != m_WarpedMovingImage.GetPointer())
	            m_MovingNGFEvaluator->SetInput(m_WarpedMovingImage);
	    }
	    else
	    {
	        if (m_MovingNGFEvaluator->GetInput() != m_TransformMovingImageFilter->GetOutput())
	            m_MovingNGFEvaluator->SetInput(m_TransformMovingImageFilter->GetOutput());
	        m_TransformMovingImageFilter->Modified();
	    }
	    m_MovingNGFEvaluator->Modified();
	    m_MovingNGFEvaluator->Update();
	}
	m_CachedMovingFieldParameters = parameters;
}

template <class FI, class MI>
bool
NormalizedGradientFieldImageToImageMetric<FI,MI>::WarpMovingWithBSplineGridCache() const
{
	typedef typename BSplineGridPointCache<FI::ImageDimension>::TransformType BSplineTransformType;
	const auto* bspline = dynamic_cast<const BSplineTransformType*>(this->m_Transform.GetPointer());
	m_BSplineGridCacheActive = m_UseBSplineGridCache && !m_PrecomputeGradient && bspline &&
	    dynamic_cast<const LinearInterpolateImageFunction<MovingImageType, double>*>(
	        this->m_Interpolator.GetPointer());
	if (!m_BSplineGridCacheActive)
	    return false;

	if (!m_WarpedMovingImage)
	{
	    // Same output geometry as m_TransformMovingImageFilter.
	    m_WarpedMovingImage = TransformedMovingImageType::New();
	    typename TransformedMovingImageType::RegionType region;
	    region.SetSize(this->m_FixedImage->GetLargestPossibleRegion().GetSize());
	    m_WarpedMovingImage->SetRegions(region);
	    m_WarpedMovingImage->SetOrigin(this->m_FixedImage->GetOrigin());
	    m_WarpedMovingImage->SetSpacing(this->m_FixedImage->GetSpacing());
	    m_WarpedMovingImage->SetDirection(this->m_FixedImage->GetDirection());
	    m_WarpedMovingImage->Allocate();
	}
	const int threads = std::max<int>(1, static_cast<int>(this->GetNumberOfWorkUnits()));
	m_BSplineGridCache.Update(bspline, m_WarpedMovingImage.GetPointer(), threads);

	// Mirrors ResampleImageFilter's nonlinear path (default value 0, bounds-checked cast).
	typedef typename TransformedMovingImageType::PixelType OutputPixelType;
	const double lowest = static_cast<double>(NumericTraits<OutputPixelType>::NonpositiveMin());
	const double highest = static_cast<double>(NumericTraits<OutputPixelType>::max());
	OutputPixelType* output = m_WarpedMovingImage->GetBufferPointer();
	// The interpolator may be shared (Mplus); bind it as ResampleImageFilter does.
	this->m_Interpolator->SetInputImage(this->m_MovingImage);
	const auto* interpolator = this->m_Interpolator.GetPointer();
	const auto* moving = this->m_MovingImage.GetPointer();
	const long long count = static_cast<long long>(m_BSplineGridCache.Size());
	const auto coefficients = m_BSplineGridCache.Bind(bspline);
#pragma omp parallel for schedule(static) num_threads(threads)
	for (long long k = 0; k < count; ++k)
	{
	    typename BSplineTransformType::OutputPointType mapped;
	    typename BSplineTransformType::WeightsType weights;
	    typename BSplineTransformType::ParameterIndexArrayType indices;
	    bool inside;
	    m_BSplineGridCache.TransformPoint(coefficients, static_cast<std::size_t>(k), mapped, weights, indices, inside);
	    const auto cindex = moving->template TransformPhysicalPointToContinuousIndex<double, double>(mapped);
	    if (interpolator->IsInsideBuffer(cindex))
	    {
	        const double value = interpolator->EvaluateAtContinuousIndex(cindex);
	        output[k] = value < lowest ? static_cast<OutputPixelType>(lowest)
	                  : value > highest ? static_cast<OutputPixelType>(highest)
	                  : static_cast<OutputPixelType>(value);
	    }
	    else
	        output[k] = OutputPixelType{};
	}
	m_WarpedMovingImage->Modified();
	return true;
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
    MeasureType cudaValue;
    if(TryCuda(parameters,cudaValue,&derivative)) return;
    UpdateMovingField(parameters);
    const unsigned int ParametersDimension = this->GetNumberOfParameters();
    derivative = DerivativeType( ParametersDimension );
    derivative.Fill( NumericTraits<typename DerivativeType::ValueType>::Zero );
    if (!m_PrecomputeGradient)
    {
        ComputeWarpThenGradientDerivative(derivative);
        return;
    }
    ComputePrecomputedFieldDerivative(derivative);
}

template <class FI, class MI>
void
NormalizedGradientFieldImageToImageMetric<FI,MI>::ComputePrecomputedFieldDerivative(
    DerivativeType& derivative) const
{
    const RegionType& region = this->GetFixedImageRegion();
    const size_t pixelCount = region.GetNumberOfPixels();
    if (pixelCount == 0)
        return;

    const auto& movingRegion = m_PrecomputedMovingNGF->GetBufferedRegion();
    const auto movingStart = movingRegion.GetIndex();
    const auto movingSize = movingRegion.GetSize();
    typename MovingNGFType::IndexType movingEnd;
    for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
        movingEnd[axis] = movingStart[axis] +
            static_cast<typename MovingNGFType::IndexType::IndexValueType>(movingSize[axis]) - 1;

    const auto inverseDirection = m_PrecomputedMovingNGF->GetInverseDirection();
    const auto movingSpacing = m_PrecomputedMovingNGF->GetSpacing();
    typedef std::array<double, MI::ImageDimension> VectorComponentType;
    typedef std::array<VectorComponentType, MI::ImageDimension> IndexGradientType;
    TransformJacobianType jacobian(FI::ImageDimension, this->GetNumberOfParameters());
    typedef BSplineTransform<double, MI::ImageDimension, 3> BSplineTransformType;
    const auto* bsplineTransform =
        dynamic_cast<const BSplineTransformType*>(this->m_Transform.GetPointer());
    typename BSplineTransformType::WeightsType bsplineWeights;
    typename BSplineTransformType::ParameterIndexArrayType bsplineIndices;

    ImageRegionConstIteratorWithIndex<FixedNGFType> fixedIt(m_FixedNGF, region);
    for (fixedIt.GoToBegin(); !fixedIt.IsAtEnd(); ++fixedIt)
    {
        typename FixedImageType::PointType fixedPoint;
        this->m_FixedImage->TransformIndexToPhysicalPoint(fixedIt.GetIndex(), fixedPoint);
        typename MovingImageType::PointType mappedPoint;
        if (bsplineTransform)
        {
            bool insideBSplineDomain = true;
            bsplineTransform->TransformPoint(
                fixedPoint, mappedPoint, bsplineWeights, bsplineIndices, insideBSplineDomain);
            // Outside its domain the B-spline has a zero Jacobian.
            if (!insideBSplineDomain)
                continue;
        }
        else
            mappedPoint = this->m_Transform->TransformPoint(fixedPoint);

        ContinuousIndex<double, MI::ImageDimension> continuousIndex;
        if (!m_PrecomputedMovingNGF->TransformPhysicalPointToContinuousIndex(
                mappedPoint, continuousIndex))
            continue;

        std::array<typename MovingNGFType::IndexType::IndexValueType, MI::ImageDimension>
            lowerIndex;
        std::array<bool, MI::ImageDimension> isKnot;
        std::array<unsigned int, MI::ImageDimension> knotBit;
        std::array<unsigned int, MI::ImageDimension> knotAxes;
        unsigned int knotCount = 0;
        bool insideBuffer = true;
        for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
        {
            const double coordinate = continuousIndex[axis];
            if (coordinate < static_cast<double>(movingStart[axis]) - 0.5 ||
                coordinate >= static_cast<double>(movingEnd[axis]) + 0.5)
            {
                insideBuffer = false;
                break;
            }

            const double nearestInteger = std::round(coordinate);
            const double tolerance = 1e-10 * std::max(1.0, std::abs(coordinate));
            isKnot[axis] = std::abs(coordinate - nearestInteger) <= tolerance;
            // A knot can be represented as n - epsilon; anchor both adjacent
            // cells at n rather than at floor(n - epsilon).
            lowerIndex[axis] =
                static_cast<typename MovingNGFType::IndexType::IndexValueType>(
                    isKnot[axis] ? nearestInteger : std::floor(coordinate));
            if (isKnot[axis])
            {
                knotBit[axis] = knotCount;
                knotAxes[knotCount++] = axis;
            }
        }
        if (!insideBuffer)
            continue;

        const std::size_t patternCount = std::size_t{1} << knotCount;
        std::array<IndexGradientType, std::size_t{1} << MI::ImageDimension>
            cellGradients;
        for (std::size_t pattern = 0; pattern < patternCount; ++pattern)
        {
            typename MovingNGFType::IndexType cellIndex;
            for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
            {
                cellIndex[axis] = lowerIndex[axis];
                if (isKnot[axis] &&
                    (pattern & (std::size_t{1} << knotBit[axis])) == 0)
                    --cellIndex[axis];
            }

            auto& cellGradient = cellGradients[pattern];
            for (auto& axisGradient : cellGradient)
                axisGradient.fill(0.0);
            for (std::size_t corner = 0;
                 corner < (std::size_t{1} << MI::ImageDimension);
                 ++corner)
            {
                typename MovingNGFType::IndexType pixelIndex;
                for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
                    pixelIndex[axis] = std::max(movingStart[axis],
                        std::min(movingEnd[axis], cellIndex[axis] +
                            ((corner & (std::size_t{1} << axis)) != 0 ? 1 : 0)));

                const auto& pixel = m_PrecomputedMovingNGF->GetPixel(pixelIndex);
                for (unsigned int derivativeAxis = 0;
                     derivativeAxis < MI::ImageDimension;
                     ++derivativeAxis)
                {
                    double derivativeWeight =
                        (corner & (std::size_t{1} << derivativeAxis)) != 0 ? 1.0 : -1.0;
                    for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
                    {
                        if (axis == derivativeAxis)
                            continue;
                        const bool upper = (corner & (std::size_t{1} << axis)) != 0;
                        const double fraction = continuousIndex[axis] -
                            static_cast<double>(cellIndex[axis]);
                        derivativeWeight *= upper ? fraction : 1.0 - fraction;
                    }
                    for (unsigned int component = 0;
                         component < MI::ImageDimension;
                         ++component)
                        cellGradient[derivativeAxis][component] +=
                            static_cast<double>(pixel[component]) * derivativeWeight;
                }
            }
        }

        typename MovingNGFType::PixelType movingDerivative;
        m_Evaluator->MovingDerivative(
            movingDerivative, m_MovingNGF->GetPixel(fixedIt.GetIndex()), fixedIt.Get());

        const auto accumulateParameterDerivative =
            [&](unsigned int parameter, const VectorComponentType& indexVelocity)
        {
            std::size_t plusPattern = 0;
            std::size_t minusPattern = 0;
            for (unsigned int knot = 0; knot < knotCount; ++knot)
            {
                const unsigned int axis = knotAxes[knot];
                const std::size_t bit = std::size_t{1} << knotBit[axis];
                if (indexVelocity[axis] >= 0.0)
                    plusPattern |= bit;
                else
                    minusPattern |= bit;
            }

            double plusDerivative = 0.0;
            double minusDerivative = 0.0;
            for (unsigned int indexAxis = 0;
                 indexAxis < MI::ImageDimension;
                 ++indexAxis)
                for (unsigned int component = 0;
                     component < MI::ImageDimension;
                     ++component)
                {
                    plusDerivative += movingDerivative[component] *
                        cellGradients[plusPattern][indexAxis][component] *
                        indexVelocity[indexAxis];
                    minusDerivative += movingDerivative[component] *
                        cellGradients[minusPattern][indexAxis][component] *
                        indexVelocity[indexAxis];
                }
            derivative[parameter] +=
                0.5 * (plusDerivative + minusDerivative) /
                static_cast<double>(pixelCount);
        };

        if (bsplineTransform)
        {
            const auto parametersPerDimension =
                bsplineTransform->GetNumberOfParametersPerDimension();
            for (unsigned int weightIndex = 0; weightIndex < bsplineWeights.Size(); ++weightIndex)
                for (unsigned int physicalAxis = 0;
                     physicalAxis < MI::ImageDimension;
                     ++physicalAxis)
                {
                    VectorComponentType indexVelocity{};
                    for (unsigned int indexAxis = 0; indexAxis < MI::ImageDimension; ++indexAxis)
                        indexVelocity[indexAxis] =
                            inverseDirection[indexAxis][physicalAxis] *
                            bsplineWeights[weightIndex] / movingSpacing[indexAxis];
                    accumulateParameterDerivative(static_cast<unsigned int>(
                        bsplineIndices[weightIndex] + physicalAxis * parametersPerDimension),
                        indexVelocity);
                }
        }
        else
        {
            this->m_Transform->ComputeJacobianWithRespectToParameters(fixedPoint, jacobian);
            for (unsigned int parameter = 0;
                 parameter < this->GetNumberOfParameters();
                 ++parameter)
            {
                VectorComponentType indexVelocity{};
                for (unsigned int indexAxis = 0; indexAxis < MI::ImageDimension; ++indexAxis)
                    for (unsigned int physicalAxis = 0;
                         physicalAxis < MI::ImageDimension;
                         ++physicalAxis)
                        indexVelocity[indexAxis] +=
                            inverseDirection[indexAxis][physicalAxis] *
                            jacobian(physicalAxis, parameter) / movingSpacing[indexAxis];
                accumulateParameterDerivative(parameter, indexVelocity);
            }
        }
    }
}

template <class FI, class MI>
void
NormalizedGradientFieldImageToImageMetric<FI,MI>::ComputeWarpThenGradientDerivative(
    DerivativeType& derivative) const
{
    const double eta = m_MovingNGFEvaluator->GetEffectiveEta();
    const double noise = m_MovingNGFEvaluator->GetNoise();
    const RegionType& metricRegion = this->GetFixedImageRegion();
    const size_t metricPixelCount = metricRegion.GetNumberOfPixels();
    if (metricPixelCount == 0)
        return;

    const auto rawGradient = m_MovingNGFEvaluator->GetRawGradient();
    if (!rawGradient)
        itkExceptionMacro("NGF raw gradient is unavailable for warp-then-gradient derivative");

    typedef CovariantVector<double, FI::ImageDimension> AdjointVectorPixelType;
    typedef Image<AdjointVectorPixelType, FI::ImageDimension> AdjointVectorImageType;
    typename AdjointVectorImageType::Pointer gradientAdjoint = AdjointVectorImageType::New();
    gradientAdjoint->CopyInformation(rawGradient);
    gradientAdjoint->SetRegions(rawGradient->GetLargestPossibleRegion());
    gradientAdjoint->Allocate();
    AdjointVectorPixelType zero;
    zero.Fill(0.0);
    gradientAdjoint->FillBuffer(zero);

    double valueDerivativeByEta = 0.0;
    ImageRegionConstIterator<MovingNGFType> movingNGF(m_MovingNGF, metricRegion);
    ImageRegionConstIterator<FixedNGFType> fixedNGF(m_FixedNGF, metricRegion);
    ImageRegionConstIterator<MovingNGFType> rawGradientIt(rawGradient, metricRegion);
    for (; !movingNGF.IsAtEnd(); ++movingNGF, ++fixedNGF, ++rawGradientIt)
    {
        const auto& moving = movingNGF.Get();
        const auto& raw = rawGradientIt.Get();
        typename MovingNGFType::PixelType movingDerivative;
        m_Evaluator->MovingDerivative(movingDerivative, moving, fixedNGF.Get());
        double rawNormSquared = 0.0;
        double derivativeDotRaw = 0.0;
        for (unsigned int axis = 0; axis < FI::ImageDimension; ++axis)
        {
            rawNormSquared += static_cast<double>(raw[axis]) * raw[axis];
            derivativeDotRaw +=
                static_cast<double>(movingDerivative[axis]) * raw[axis];
        }

        const double denominatorSquared = rawNormSquared + eta * eta;
        if (!(denominatorSquared > 0.0))
            continue;
        const double denominator = std::sqrt(denominatorSquared);
        const double denominatorCubed = denominatorSquared * denominator;
        valueDerivativeByEta -= eta * derivativeDotRaw / denominatorCubed;

        AdjointVectorPixelType localAdjoint;
        for (unsigned int axis = 0; axis < FI::ImageDimension; ++axis)
            localAdjoint[axis] =
                (static_cast<double>(movingDerivative[axis]) / denominator -
                 static_cast<double>(raw[axis]) * derivativeDotRaw /
                     denominatorCubed) /
                static_cast<double>(metricPixelCount);
        gradientAdjoint->SetPixel(movingNGF.GetIndex(), localAdjoint);
    }
    valueDerivativeByEta /= static_cast<double>(metricPixelCount);

    const auto& fullRegion = rawGradient->GetLargestPossibleRegion();
    const auto& spacing = rawGradient->GetSpacing();
    const auto& direction = rawGradient->GetDirection();
    const auto fullStart = fullRegion.GetIndex();
    const auto fullSize = fullRegion.GetSize();
    typename MovingNGFType::IndexType fullEnd;
    for (unsigned int axis = 0; axis < FI::ImageDimension; ++axis)
        fullEnd[axis] = fullStart[axis] +
            static_cast<typename MovingNGFType::IndexType::IndexValueType>(fullSize[axis]) - 1;

    if (eta > std::numeric_limits<double>::epsilon() && noise != 0.0)
    {
        ImageRegionConstIteratorWithIndex<MovingNGFType> rawIt(rawGradient, fullRegion);
        for (rawIt.GoToBegin(); !rawIt.IsAtEnd(); ++rawIt)
        {
            const auto& raw = rawIt.Get();
            double rawNormSquared = 0.0;
            for (unsigned int axis = 0; axis < FI::ImageDimension; ++axis)
                rawNormSquared += static_cast<double>(raw[axis]) * raw[axis];
            if (!(rawNormSquared > 0.0))
                continue;

            const double scale = valueDerivativeByEta * noise /
                (static_cast<double>(fullRegion.GetNumberOfPixels()) *
                 std::sqrt(rawNormSquared));
            auto adjoint = gradientAdjoint->GetPixel(rawIt.GetIndex());
            for (unsigned int axis = 0; axis < FI::ImageDimension; ++axis)
                adjoint[axis] += scale * raw[axis];
            gradientAdjoint->SetPixel(rawIt.GetIndex(), adjoint);
        }
    }

    typedef Image<double, FI::ImageDimension> ScalarAdjointImageType;
    typename ScalarAdjointImageType::Pointer scalarAdjoint = ScalarAdjointImageType::New();
    scalarAdjoint->CopyInformation(rawGradient);
    scalarAdjoint->SetRegions(fullRegion);
    scalarAdjoint->Allocate();
    scalarAdjoint->FillBuffer(0.0);
    ImageRegionConstIteratorWithIndex<AdjointVectorImageType> gradientAdjointIt(
        gradientAdjoint, fullRegion);
    for (gradientAdjointIt.GoToBegin(); !gradientAdjointIt.IsAtEnd(); ++gradientAdjointIt)
    {
        const auto& pixel = gradientAdjointIt.Get();
        const auto index = gradientAdjointIt.GetIndex();
        for (unsigned int indexAxis = 0; indexAxis < FI::ImageDimension; ++indexAxis)
        {
            double indexWeight = 0.0;
            for (unsigned int physicalAxis = 0; physicalAxis < FI::ImageDimension; ++physicalAxis)
                indexWeight += direction[physicalAxis][indexAxis] * pixel[physicalAxis];
            indexWeight /= spacing[indexAxis];

            auto lower = index;
            auto upper = index;
            if (lower[indexAxis] > fullStart[indexAxis])
                --lower[indexAxis];
            if (upper[indexAxis] < fullEnd[indexAxis])
                ++upper[indexAxis];

            scalarAdjoint->SetPixel(
                lower, scalarAdjoint->GetPixel(lower) - 0.5 * indexWeight);
            scalarAdjoint->SetPixel(
                upper, scalarAdjoint->GetPixel(upper) + 0.5 * indexWeight);
        }
    }

    if (!m_ReferenceAdjoint &&
        dynamic_cast<const LinearInterpolateImageFunction<MovingImageType, double>*>(
            this->m_Interpolator.GetPointer()))
    {
        this->m_Interpolator->SetInputImage(this->m_MovingImage);
        this->AccumulateWarpThenGradientDerivative(scalarAdjoint.GetPointer(), derivative);
        return;
    }

    const auto& movingRegion = this->m_MovingImage->GetBufferedRegion();
    const auto movingStart = movingRegion.GetIndex();
    const auto movingSize = movingRegion.GetSize();
    typename MovingImageType::IndexType movingEnd;
    for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
        movingEnd[axis] = movingStart[axis] +
            static_cast<typename MovingImageType::IndexType::IndexValueType>(movingSize[axis]) - 1;
    const auto inverseDirection = this->m_MovingImage->GetInverseDirection();
    const auto movingSpacing = this->m_MovingImage->GetSpacing();
    typedef std::array<double, MI::ImageDimension> IndexGradientType;

    TransformJacobianType jacobian;
    std::vector<unsigned int> knotAxes;
    knotAxes.reserve(MI::ImageDimension);
    std::vector<IndexGradientType> cellGradients(std::size_t{1} << MI::ImageDimension);
    typedef BSplineTransform<double, MI::ImageDimension, 3> BSplineTransformType;
    const auto* bsplineTransform =
        dynamic_cast<const BSplineTransformType*>(this->m_Transform.GetPointer());
    const auto* linearInterpolator =
        dynamic_cast<const LinearInterpolateImageFunction<MovingImageType, double>*>(
                this->m_Interpolator.GetPointer());
    this->m_Interpolator->SetInputImage(this->m_MovingImage);

    ImageRegionConstIteratorWithIndex<ScalarAdjointImageType> adjointIt(
        scalarAdjoint, fullRegion);
    for (adjointIt.GoToBegin(); !adjointIt.IsAtEnd(); ++adjointIt)
    {
        const double imageWeight = adjointIt.Get();
        if (imageWeight == 0.0)
            continue;

        typename FixedImageType::PointType fixedPoint;
        m_MovingNGF->TransformIndexToPhysicalPoint(adjointIt.GetIndex(), fixedPoint);
        typename MovingImageType::PointType mappedPoint;
        typename BSplineTransformType::WeightsType bsplineWeights;
        typename BSplineTransformType::ParameterIndexArrayType bsplineIndices;
        bool insideBSplineDomain = true;
        if (bsplineTransform)
        {
            bsplineTransform->TransformPoint(
                fixedPoint, mappedPoint, bsplineWeights, bsplineIndices, insideBSplineDomain);
        }
        else
            mappedPoint = this->m_Transform->TransformPoint(fixedPoint);

        if (bsplineTransform && !insideBSplineDomain)
            continue;
        ContinuousIndex<double, MI::ImageDimension> continuousIndex;
        this->m_MovingImage->TransformPhysicalPointToContinuousIndex(
            mappedPoint, continuousIndex);
        if (!this->m_Interpolator->IsInsideBuffer(mappedPoint))
            continue;

        if (!bsplineTransform)
            this->m_Transform->ComputeJacobianWithRespectToParameters(fixedPoint, jacobian);

        if (!linearInterpolator)
        {
            // Smooth/custom interpolators expose no derivative API, so take one
            // centered physical gradient per point and contract it with the
            // transform velocity of every active parameter.
            constexpr double gradientStep = 1e-4;
            std::array<double, MI::ImageDimension> physicalGradient{};
            for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
            {
                auto plusPoint = mappedPoint;
                auto minusPoint = mappedPoint;
                plusPoint[axis] += gradientStep;
                minusPoint[axis] -= gradientStep;
                if (this->m_Interpolator->IsInsideBuffer(plusPoint) &&
                    this->m_Interpolator->IsInsideBuffer(minusPoint))
                    physicalGradient[axis] =
                        (this->m_Interpolator->Evaluate(plusPoint) -
                         this->m_Interpolator->Evaluate(minusPoint)) /
                        (2.0 * gradientStep);
            }

            if (bsplineTransform)
            {
                const auto parametersPerDimension =
                    bsplineTransform->GetNumberOfParametersPerDimension();
                for (unsigned int weightIndex = 0; weightIndex < bsplineWeights.Size(); ++weightIndex)
                    for (unsigned int physicalAxis = 0;
                         physicalAxis < MI::ImageDimension;
                         ++physicalAxis)
                        derivative[bsplineIndices[weightIndex] +
                                   physicalAxis * parametersPerDimension] +=
                            imageWeight * bsplineWeights[weightIndex] *
                            physicalGradient[physicalAxis];
            }
            else
            {
                for (unsigned int parameter = 0;
                     parameter < this->GetNumberOfParameters();
                     ++parameter)
                {
                    double directional = 0.0;
                    for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
                        directional += jacobian(axis, parameter) * physicalGradient[axis];
                    derivative[parameter] += imageWeight * directional;
                }
            }
            continue;
        }

        std::array<typename MovingImageType::IndexType::IndexValueType, MI::ImageDimension>
            lowerIndex;
        std::array<bool, MI::ImageDimension> isKnot;
        std::array<unsigned int, MI::ImageDimension> knotBit;
        knotAxes.clear();
        for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
        {
            const double coordinate = continuousIndex[axis];
            const double nearestInteger = std::round(coordinate);
            const double tolerance = 1e-10 * std::max(1.0, std::abs(coordinate));
            isKnot[axis] = std::abs(coordinate - nearestInteger) <= tolerance;
            // A knot can be represented as n - epsilon; anchor both adjacent
            // cells at n rather than at floor(n - epsilon).
            lowerIndex[axis] = static_cast<typename MovingImageType::IndexType::IndexValueType>(
                isKnot[axis] ? nearestInteger : std::floor(coordinate));
            if (isKnot[axis])
            {
                knotBit[axis] = static_cast<unsigned int>(knotAxes.size());
                knotAxes.push_back(axis);
            }
        }

        const std::size_t patternCount = std::size_t{1} << knotAxes.size();
        cellGradients.resize(patternCount);
        for (std::size_t pattern = 0; pattern < patternCount; ++pattern)
        {
            typename MovingImageType::IndexType cellIndex;
            for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
            {
                cellIndex[axis] = lowerIndex[axis];
                if (isKnot[axis] &&
                    (pattern & (std::size_t{1} << knotBit[axis])) == 0)
                    --cellIndex[axis];
            }

            auto& gradient = cellGradients[pattern];
            gradient.fill(0.0);
            const std::size_t cornerCount = std::size_t{1} << MI::ImageDimension;
            for (std::size_t corner = 0; corner < cornerCount; ++corner)
            {
                typename MovingImageType::IndexType pixelIndex;
                for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
                {
                    const bool upper = (corner & (std::size_t{1} << axis)) != 0;
                    pixelIndex[axis] = cellIndex[axis] + (upper ? 1 : 0);
                    pixelIndex[axis] = std::max(movingStart[axis],
                        std::min(movingEnd[axis], pixelIndex[axis]));
                }

                const double pixelValue =
                    static_cast<double>(this->m_MovingImage->GetPixel(pixelIndex));
                for (unsigned int derivativeAxis = 0;
                     derivativeAxis < MI::ImageDimension; ++derivativeAxis)
                {
                    double derivativeWeight =
                        (corner & (std::size_t{1} << derivativeAxis)) != 0 ? 1.0 : -1.0;
                    for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
                    {
                        if (axis == derivativeAxis)
                            continue;
                        const bool upper = (corner & (std::size_t{1} << axis)) != 0;
                        const double fraction = continuousIndex[axis] -
                            static_cast<double>(cellIndex[axis]);
                        derivativeWeight *= upper ? fraction : 1.0 - fraction;
                    }
                    gradient[derivativeAxis] += pixelValue * derivativeWeight;
                }
            }
        }

        // Use the two adjacent cell slopes to form a symmetric directional
        // derivative at voxel knots.
        auto accumulateParameterDerivative =
            [&](unsigned int parameter, const IndexGradientType& indexVelocity)
        {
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

            double plusDerivative = 0.0;
            double minusDerivative = 0.0;
            for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
            {
                plusDerivative += cellGradients[plusPattern][axis] * indexVelocity[axis];
                minusDerivative += cellGradients[minusPattern][axis] * indexVelocity[axis];
            }
            derivative[parameter] +=
                imageWeight * 0.5 * (plusDerivative + minusDerivative);
        };

        if (bsplineTransform)
        {
            const auto parametersPerDimension =
                bsplineTransform->GetNumberOfParametersPerDimension();
            for (unsigned int weightIndex = 0; weightIndex < bsplineWeights.Size(); ++weightIndex)
            {
                // ITK gives component-zero coefficient indices; each physical
                // component occupies a separate parameter block.
                for (unsigned int physicalAxis = 0;
                     physicalAxis < MI::ImageDimension;
                     ++physicalAxis)
                {
                    IndexGradientType indexVelocity{};
                    for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
                        indexVelocity[axis] = inverseDirection[axis][physicalAxis] *
                            bsplineWeights[weightIndex] / movingSpacing[axis];
                    const unsigned int parameter = static_cast<unsigned int>(
                        bsplineIndices[weightIndex] +
                        physicalAxis * parametersPerDimension);
                    accumulateParameterDerivative(parameter, indexVelocity);
                }
            }
        }
        else
        {
            for (unsigned int parameter = 0;
                 parameter < this->GetNumberOfParameters();
                 ++parameter)
            {
                IndexGradientType indexVelocity{};
                for (unsigned int axis = 0; axis < MI::ImageDimension; ++axis)
                    for (unsigned int physicalAxis = 0;
                         physicalAxis < MI::ImageDimension;
                         ++physicalAxis)
                        indexVelocity[axis] += inverseDirection[axis][physicalAxis] *
                            jacobian(physicalAxis, parameter) / movingSpacing[axis];
                accumulateParameterDerivative(parameter, indexVelocity);
            }
        }
    }

}

// Fast transform/parameter accumulation of the warp-then-gradient adjoint.
// Same discrete derivative as the reference loop in
// ComputeWarpThenGradientDerivative (linear interpolator only):
//  - cubic B-spline: the knot-pattern choice depends only on sign(w * v_p), so
//    the directional slope is computed once per physical axis and point and
//    scaled by each weight (exact up to rounding);
//  - points are split into a fixed number of chunks that depends only on the
//    problem size, each accumulated into its own buffer and reduced in chunk
//    order, so the result is deterministic and independent of the thread count.
template <class FI, class MI>
template <class TScalarAdjointImage>
void
NormalizedGradientFieldImageToImageMetric<FI,MI>::AccumulateWarpThenGradientDerivative(
    const TScalarAdjointImage* scalarAdjoint, DerivativeType& derivative) const
{
    constexpr unsigned int Dim = MI::ImageDimension;
    typedef typename MovingImageType::IndexType::IndexValueType IndexValueType;
    typedef std::array<double, Dim> IndexGradientType;
    typedef BSplineTransform<double, Dim, 3> BSplineTransformType;
    const auto* bsplineTransform =
        dynamic_cast<const BSplineTransformType*>(this->m_Transform.GetPointer());

    const double* adjointBuffer = scalarAdjoint->GetBufferPointer();
    const std::size_t adjointCount = scalarAdjoint->GetBufferedRegion().GetNumberOfPixels();
    std::vector<std::size_t> active;
    for (std::size_t offset = 0; offset < adjointCount; ++offset)
        if (adjointBuffer[offset] != 0.0)
            active.push_back(offset);
    if (active.empty())
        return;

    const std::size_t numberOfParameters = this->GetNumberOfParameters();
    const std::size_t maxChunksByMemory = std::max<std::size_t>(
        1, (std::size_t{64} << 20) / std::max<std::size_t>(1, numberOfParameters * sizeof(double)));
    const std::size_t chunkCount = std::max<std::size_t>(1, std::min<std::size_t>(
        {std::size_t{32}, (active.size() + 1023) / 1024, maxChunksByMemory}));
    std::vector<double> partial(chunkCount * numberOfParameters, 0.0);

    const auto& movingRegion = this->m_MovingImage->GetBufferedRegion();
    const auto movingStart = movingRegion.GetIndex();
    const auto movingSize = movingRegion.GetSize();
    std::array<IndexValueType, Dim> movingEnd;
    for (unsigned int axis = 0; axis < Dim; ++axis)
        movingEnd[axis] = movingStart[axis] + static_cast<IndexValueType>(movingSize[axis]) - 1;
    const auto* movingBuffer = this->m_MovingImage->GetBufferPointer();
    const auto* movingOffsets = this->m_MovingImage->GetOffsetTable();
    const auto inverseDirection = this->m_MovingImage->GetInverseDirection();
    const auto movingSpacing = this->m_MovingImage->GetSpacing();

    // Index-space velocity of a unit physical displacement along each axis.
    std::array<IndexGradientType, Dim> unitVelocity;
    for (unsigned int physicalAxis = 0; physicalAxis < Dim; ++physicalAxis)
        for (unsigned int axis = 0; axis < Dim; ++axis)
            unitVelocity[physicalAxis][axis] =
                inverseDirection[axis][physicalAxis] / movingSpacing[axis];
    const std::size_t parametersPerDimension =
        bsplineTransform ? bsplineTransform->GetNumberOfParametersPerDimension() : 0;
    const int threads = std::max<int>(1, static_cast<int>(this->GetNumberOfWorkUnits()));
    const bool useGridCache = bsplineTransform && m_BSplineGridCacheActive &&
        m_BSplineGridCache.Size() == adjointCount;
    typename BSplineGridPointCache<Dim>::Coefficients coefficients{};
    if (useGridCache)
        coefficients = m_BSplineGridCache.Bind(bsplineTransform);

#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (long long chunk = 0; chunk < static_cast<long long>(chunkCount); ++chunk)
    {
        double* out = partial.data() + static_cast<std::size_t>(chunk) * numberOfParameters;
        TransformJacobianType jacobian;
        typename BSplineTransformType::WeightsType bsplineWeights;
        typename BSplineTransformType::ParameterIndexArrayType bsplineIndices;
        std::array<IndexGradientType, std::size_t{1} << Dim> cellGradients;
        std::array<unsigned int, Dim> knotAxes;
        const std::size_t begin = active.size() * static_cast<std::size_t>(chunk) / chunkCount;
        const std::size_t end = active.size() * static_cast<std::size_t>(chunk + 1) / chunkCount;
        for (std::size_t k = begin; k < end; ++k)
        {
            const double imageWeight = adjointBuffer[active[k]];
            const auto index = scalarAdjoint->ComputeIndex(
                static_cast<typename TScalarAdjointImage::OffsetValueType>(active[k]));
            typename FixedImageType::PointType fixedPoint;
            typename MovingImageType::PointType mappedPoint;
            bool insideBSplineDomain = true;
            if (useGridCache)
            {
                fixedPoint = m_BSplineGridCache.Point(active[k]);
                m_BSplineGridCache.TransformPoint(coefficients, active[k], mappedPoint,
                                                  bsplineWeights, bsplineIndices, insideBSplineDomain);
                if (!insideBSplineDomain)
                    continue;
            }
            else if (bsplineTransform)
            {
                m_MovingNGF->TransformIndexToPhysicalPoint(index, fixedPoint);
                bsplineTransform->TransformPoint(
                    fixedPoint, mappedPoint, bsplineWeights, bsplineIndices, insideBSplineDomain);
                if (!insideBSplineDomain)
                    continue;
            }
            else
            {
                m_MovingNGF->TransformIndexToPhysicalPoint(index, fixedPoint);
                mappedPoint = this->m_Transform->TransformPoint(fixedPoint);
            }

            ContinuousIndex<double, Dim> continuousIndex;
            this->m_MovingImage->TransformPhysicalPointToContinuousIndex(mappedPoint, continuousIndex);
            if (!this->m_Interpolator->IsInsideBuffer(mappedPoint))
                continue;

            std::array<IndexValueType, Dim> lowerIndex;
            std::array<bool, Dim> isKnot;
            std::array<unsigned int, Dim> knotBit;
            unsigned int knotCount = 0;
            for (unsigned int axis = 0; axis < Dim; ++axis)
            {
                const double coordinate = continuousIndex[axis];
                const double nearestInteger = std::round(coordinate);
                const double tolerance = 1e-10 * std::max(1.0, std::abs(coordinate));
                isKnot[axis] = std::abs(coordinate - nearestInteger) <= tolerance;
                lowerIndex[axis] = static_cast<IndexValueType>(
                    isKnot[axis] ? nearestInteger : std::floor(coordinate));
                if (isKnot[axis])
                {
                    knotBit[axis] = knotCount;
                    knotAxes[knotCount++] = axis;
                }
            }

            const std::size_t patternCount = std::size_t{1} << knotCount;
            for (std::size_t pattern = 0; pattern < patternCount; ++pattern)
            {
                std::array<IndexValueType, Dim> cellIndex;
                std::array<double, Dim> fraction;
                for (unsigned int axis = 0; axis < Dim; ++axis)
                {
                    cellIndex[axis] = lowerIndex[axis];
                    if (isKnot[axis] && (pattern & (std::size_t{1} << knotBit[axis])) == 0)
                        --cellIndex[axis];
                    fraction[axis] = continuousIndex[axis] - static_cast<double>(cellIndex[axis]);
                }
                auto& gradient = cellGradients[pattern];
                gradient.fill(0.0);
                for (std::size_t corner = 0; corner < (std::size_t{1} << Dim); ++corner)
                {
                    std::size_t offset = 0;
                    for (unsigned int axis = 0; axis < Dim; ++axis)
                    {
                        const bool upper = (corner & (std::size_t{1} << axis)) != 0;
                        const IndexValueType pixel = std::max(movingStart[axis],
                            std::min(movingEnd[axis], cellIndex[axis] + (upper ? 1 : 0)));
                        offset += static_cast<std::size_t>(pixel - movingStart[axis]) *
                            (axis == 0 ? 1 : static_cast<std::size_t>(movingOffsets[axis]));
                    }
                    const double pixelValue = static_cast<double>(movingBuffer[offset]);
                    for (unsigned int derivativeAxis = 0; derivativeAxis < Dim; ++derivativeAxis)
                    {
                        double derivativeWeight =
                            (corner & (std::size_t{1} << derivativeAxis)) != 0 ? 1.0 : -1.0;
                        for (unsigned int axis = 0; axis < Dim; ++axis)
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

            // Symmetric slope of the two adjacent cells chosen by the velocity
            // sign at knot axes (identical rule to the reference loop).
            const auto symmetricSlope = [&](const IndexGradientType& velocity, bool negate)
            {
                std::size_t plusPattern = 0;
                std::size_t minusPattern = 0;
                for (unsigned int j = 0; j < knotCount; ++j)
                {
                    const unsigned int axis = knotAxes[j];
                    const std::size_t bit = std::size_t{1} << knotBit[axis];
                    const bool nonNegative = negate ? velocity[axis] <= 0.0 : velocity[axis] >= 0.0;
                    if (nonNegative)
                        plusPattern |= bit;
                    else
                        minusPattern |= bit;
                }
                double sum = 0.0;
                for (unsigned int axis = 0; axis < Dim; ++axis)
                    sum += (cellGradients[plusPattern][axis] + cellGradients[minusPattern][axis]) *
                        velocity[axis];
                return 0.5 * sum;
            };

            if (bsplineTransform)
            {
                std::array<double, Dim> positiveSlope;
                std::array<double, Dim> negativeSlope;
                bool negativeReady = false;
                for (unsigned int physicalAxis = 0; physicalAxis < Dim; ++physicalAxis)
                    positiveSlope[physicalAxis] =
                        imageWeight * symmetricSlope(unitVelocity[physicalAxis], false);
                for (unsigned int weightIndex = 0; weightIndex < bsplineWeights.Size(); ++weightIndex)
                {
                    const double weight = bsplineWeights[weightIndex];
                    if (weight < 0.0 && !negativeReady)
                    {
                        for (unsigned int physicalAxis = 0; physicalAxis < Dim; ++physicalAxis)
                            negativeSlope[physicalAxis] =
                                imageWeight * symmetricSlope(unitVelocity[physicalAxis], true);
                        negativeReady = true;
                    }
                    const auto& slope = weight < 0.0 ? negativeSlope : positiveSlope;
                    const std::size_t base = static_cast<std::size_t>(bsplineIndices[weightIndex]);
                    for (unsigned int physicalAxis = 0; physicalAxis < Dim; ++physicalAxis)
                        out[base + physicalAxis * parametersPerDimension] +=
                            weight * slope[physicalAxis];
                }
            }
            else
            {
                this->m_Transform->ComputeJacobianWithRespectToParameters(fixedPoint, jacobian);
                for (std::size_t parameter = 0; parameter < numberOfParameters; ++parameter)
                {
                    IndexGradientType indexVelocity{};
                    for (unsigned int axis = 0; axis < Dim; ++axis)
                        for (unsigned int physicalAxis = 0; physicalAxis < Dim; ++physicalAxis)
                            indexVelocity[axis] += inverseDirection[axis][physicalAxis] *
                                jacobian(physicalAxis, parameter) / movingSpacing[axis];
                    out[parameter] += imageWeight * symmetricSlope(indexVelocity, false);
                }
            }
        }
    }

    for (std::size_t chunk = 0; chunk < chunkCount; ++chunk)
    {
        const double* in = partial.data() + chunk * numberOfParameters;
        for (std::size_t parameter = 0; parameter < numberOfParameters; ++parameter)
            derivative[parameter] += in[parameter];
    }
}

// GetValue: cache value
template <class FI, class MI> 
typename NormalizedGradientFieldImageToImageMetric<FI,MI>::MeasureType
NormalizedGradientFieldImageToImageMetric<FI,MI>::GetValue( const TransformParametersType & parameters ) const
{
    MeasureType cudaValue;
    if(TryCuda(parameters,cudaValue,nullptr)) return cudaValue;
    if (m_CachedValueParameters != parameters) {
        UpdateMovingField(parameters);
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
    if(TryCuda(parameters,Value,&derivative)) return;
    // Update derivative (which may update m_MovingNGF etc.)
    GetDerivative(parameters, derivative);

    // Use cached value if available
    if (m_CachedValueParameters != parameters) {
        UpdateMovingField(parameters);
        m_CachedValueParameters = parameters;
        m_CachedValue = DoGetValue();
    }
    Value = m_CachedValue;
}

template <class FI, class MI> 
typename NormalizedGradientFieldImageToImageMetric<FI,MI>::MovingNGFType::Pointer
NormalizedGradientFieldImageToImageMetric<FI,MI>::GetGradient(const TransformParametersType & parameters) const
{
	UpdateMovingField(parameters);

	ImageRegionConstIterator<MovingNGFType> iti(m_MovingNGF, this->GetFixedImageRegion()); 
	ImageRegionConstIterator<FixedNGFType> ifi(m_FixedNGF, this->GetFixedImageRegion());

	typename MovingNGFType::Pointer gradient = MovingNGFType::New(); 
	gradient->SetRegions(this->GetFixedImageRegion()); 
	gradient->Allocate(); 
	
	ImageRegionIterator<MovingNGFType> iout( gradient, this->GetFixedImageRegion());
	
	ImageRegionConstIterator<MovingNGFType> igrad[MI::ImageDimension]; 
	
	// evaluate the gradient NGF 
	for (size_t i = 0; i < MI::ImageDimension; ++i) {
		m_GradientFilters[i]->Modified();
		m_GradientFilters[i]->Update(); 
		igrad[i] = ImageRegionConstIterator<MovingNGFType>(m_GradientComponent[i], 
								   this->GetFixedImageRegion()); 
	}

	while (!iti.IsAtEnd())  {
		
		m_Evaluator->Gradient(iout.Value(),iti.Value(),igrad,ifi.Value()); 
		iout.Value() *= -1; // flip sign to match optimizer convention (RSGD maximizer)
		// The directional operators differentiate per voxel index.  The
		// transform Jacobian below is in physical coordinates, so map the
		// index-space gradient through direction / spacing before combining.
		const auto indexGradient = iout.Value();
		typename MovingNGFType::PixelType physicalGradient;
		for (unsigned int physicalAxis = 0; physicalAxis < MI::ImageDimension; ++physicalAxis)
		{
			physicalGradient[physicalAxis] = 0.0;
			for (unsigned int indexAxis = 0; indexAxis < MI::ImageDimension; ++indexAxis)
				physicalGradient[physicalAxis] +=
					this->m_FixedImage->GetDirection()[physicalAxis][indexAxis] *
					indexGradient[indexAxis] / this->m_FixedImage->GetSpacing()[indexAxis];
		}
		iout.Set(physicalGradient);

		++iti; 
		++ifi; 
		++iout; 
		for (size_t i = 0; i < MI::ImageDimension; ++i) {
			++igrad[i]; 
		}
	}
	return gradient; 
}

#include "itkCudaNGFAdapter.txx"

NS_END(itk)


#endif
