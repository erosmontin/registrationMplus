#ifndef __itkMplus_hxx
#define __itkMplus_hxx

#include "itkMplus.h"
#include "../NGF/NGFImageMetric/NGFImageToImageMetric/Code/itkNGFMetricKernel.h"
#include "itkMinimumMaximumImageCalculator.h"

// <<< add for auto-eta
#include "itkGradientMagnitudeImageFilter.h"
#include "itkImageRegionIterator.h"
#include <iomanip>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <string>
// >>>

// <<< label metric support
#include "itkSignedMaurerDistanceMapImageFilter.h"
#include "itkGradientRecursiveGaussianImageFilter.h"
#include "itkBinaryThresholdImageFilter.h"
#include "itkBinaryContourImageFilter.h"
#ifdef MPLUS_WITH_CUDA
#include "cuda/SeededDistanceTransform.h"
#endif
#include "itkCastImageFilter.h"
#include "itkResampleImageFilter.h"
#include "itkRescaleIntensityImageFilter.h"
#include "itkNearestNeighborInterpolateImageFunction.h"
#include "itkImageRegionConstIteratorWithIndex.h"
#include <set>
#include <iterator>
#include <random>
// >>>

namespace itk
{
	/**
	 * Constructor
	 */
	template <class TFixedImage, class TMovingImage>
	Mplus<TFixedImage, TMovingImage>::Mplus()
	{
		m_MA = MattesType::New();
		m_NGF = NGFType::New();
		m_MSE = MSEType::New();
		m_GD = GDType::New();
		m_NMI = NMIType::New();
		m_INTERNALL_interpolator = LFType::New();
		m_Lambda = 0.0;
		m_LambdaDerivative = m_Lambda;
		m_NGFNumberOfSamples = 20000;
		m_MANumberOfSamples = 20000;
		m_MSENumberOfSamples = 20000;
		m_NCNumberOfSamples = 20000;
		m_GDNumberOfSamples = 20000;
		m_NMINumberOfSamples = 20000;
		m_NMIBinNumbers = 64;
		m_BinNumbers = 50;
		m_NumberOfThreads = 1;
		m_SamplingSeed = 42;
		m_Evaluator = 0;
		m_FixedEta = -1;
		m_MovingEta = -1;
		m_Alpha = 1.0;
		m_AlphaDerivative = 1.0;
		m_Nu = 0.0;
		m_NuDerivative = 0.0;
		m_Yota = 0.0;
		m_YotaDerivative = 0.0;
		m_Rho = 0.0;
		m_RhoDerivative = 0.0;
		m_Sigma = 0.0;
		m_SigmaDerivative = 0.0;
		m_UseCachingOfBSplineWeights = true;
		m_UseExplicitPDFDerivatives = true;
		m_DerivativeMode = 0;
		m_MainMetricIndex = 0;
		m_NGFSpacing.Fill(4.0);
		m_AutoEstimateEta = false;
		m_RangeDerivatives=0.0;
		m_NGFPrecomputeGradient = false;
		m_NGFReferenceAdjoint = false;
		m_NGFUseBSplineGridCache = true;
		m_ComputeOverlap   = true;    // default: compute overlap
		m_OverlapPadding   = 0;
		m_OverlapPaddingMM = 0.0;
		m_FocusROISamplingBoost = 0.8;
		m_FixedSampler = 0;
		m_UseCUDA = false;
		m_NumberOfEvaluations = 0;
        m_MetricDiagnosticTerms.clear();m_MetricDiagnosticParameters.SetSize(0);
		m_SamplerGradientFraction = 0.5;
		m_FixedImageThreshold   = 0.0;
		m_UseFixedImageThreshold = false;

		// cached scale factors (mode 2)
		m_ScaleMA = 1.0; m_ScaleNGF = 1.0; m_ScaleMSE = 1.0;
		m_ScaleNC = 1.0; m_ScaleLabel = 1.0;
		m_ScaleGD = 1.0; m_ScaleNMI = 1.0;

			// label metric defaults
			m_LabelKappa           = 0.0;
			m_LabelKappaDerivative = 0.0;
			m_LabelNumberOfSamples = 20000;
			m_LabelDistanceMax     = 20.0;
			m_LabelUseNarrowBand   = false;
			m_LabelNarrowBandWidth = 5.0;
			m_LabelUseHuber        = false;
			m_LabelHuberDelta      = 0.25;

		m_NormalizeMSE = false;
		m_MSEIntensityRangeSquared = 1.0;
		m_NormalizeGD = false;
		m_GDNormalizationFactor = 1.0;
		m_NCDegenerate = false;

		// per-sub-metric cached values
		m_LastValMI    = 0.0;
		m_LastValNGF   = 0.0;
		m_LastValMSE   = 0.0;
		m_LastValNC    = 0.0;
		m_LastValGD    = 0.0;
		m_LastValNMI   = 0.0;
		m_LastValLabel = 0.0;
		m_LastValTotal = 0.0;
		m_LastDerivativeStats.clear();
	}
	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::NormalizeDerivative(DerivativeType &derivative) const
	{
		if (m_DerivativeMode == 1)
		{
			this->NormalizeComponents(derivative);
		}
	}

	template <class TFixedImage, class TMovingImage>
	Mplus<TFixedImage, TMovingImage>::~Mplus() {}

	// ─────────────────────────────────────────────────────────────────────────
	// BuildBiasedSampleList
	// Only called for Mattes-based sub-metrics (MA and NMI) — the only ones in
	// this ITK version that support SetFixedImageIndexes() / SetUseFixedImageIndexes().
	// ─────────────────────────────────────────────────────────────────────────
	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::BuildBiasedSampleList(
	    MattesBaseType* subMetric,
	    unsigned int nSamples,
	    double insideFraction)
	{
		using IndexType = typename TFixedImage::IndexType;
		using PointType = typename TFixedImage::PointType;

		const auto* mask = this->GetFixedImageMask();
		const TFixedImage* fixedImage = this->m_FixedImage;

		std::vector<IndexType> insideIdx, outsideIdx;
		const unsigned long totalPix = fixedImage->GetBufferedRegion().GetNumberOfPixels();
		insideIdx.reserve(totalPix / 4);
		outsideIdx.reserve(totalPix);

		itk::ImageRegionConstIteratorWithIndex<TFixedImage> it(
		    fixedImage, fixedImage->GetBufferedRegion());
		for (; !it.IsAtEnd(); ++it)
		{
			PointType pt;
			fixedImage->TransformIndexToPhysicalPoint(it.GetIndex(), pt);
			if (mask->IsInside(pt))
				insideIdx.push_back(it.GetIndex());
			else
				outsideIdx.push_back(it.GetIndex());
		}

		const unsigned int nInside  = static_cast<unsigned int>(std::round(nSamples * insideFraction));
		const unsigned int nOutside = (nSamples > nInside) ? nSamples - nInside : 0;
		const unsigned int actualInside  = std::min(nInside,  static_cast<unsigned int>(insideIdx.size()));
		const unsigned int actualOutside = std::min(nOutside, static_cast<unsigned int>(outsideIdx.size()));

		// Shuffle both pools with a fixed seed for reproducibility
		std::mt19937 rng(this->m_SamplingSeed);
		std::shuffle(insideIdx.begin(), insideIdx.end(), rng);
		std::shuffle(outsideIdx.begin(), outsideIdx.end(), rng);

		std::vector<IndexType> combined;
		combined.reserve(actualInside + actualOutside);
		combined.insert(combined.end(), insideIdx.begin(),  insideIdx.begin()  + actualInside);
		combined.insert(combined.end(), outsideIdx.begin(), outsideIdx.begin() + actualOutside);
		// Final shuffle so inside/outside indices are interleaved
		std::shuffle(combined.begin(), combined.end(), rng);

		subMetric->SetFixedImageIndexes(combined);
		subMetric->SetUseFixedImageIndexes(true);

		std::cout << "[FocusROI] Biased sampling: " << actualInside << " inside + "
		          << actualOutside << " outside = " << combined.size()
		          << " total (boost=" << insideFraction << ")" << std::endl;
	}

	// ─────────────────────────────────────────────────────────────────────────
	// BuildSamplerIndexes: stratified or gradient-weighted fixed samples for the
	// Mattes-based sub-metrics. Two O(N) passes, no per-voxel candidate lists.
	// ─────────────────────────────────────────────────────────────────────────
	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::BuildSamplerIndexes(
	    MattesBaseType* subMetric,
	    unsigned int nSamples,
	    const typename FixedImageType::RegionType & region,
	    unsigned int stream)
	{
		using IndexType = typename TFixedImage::IndexType;
		constexpr unsigned int D = TFixedImage::ImageDimension;
		const TFixedImage* fixed = this->m_FixedImage;
		std::mt19937 rng(static_cast<unsigned int>(this->GetMetricSamplingSeed(stream)));
		const auto accept = [&](const IndexType & idx) {
			return !m_UseFixedImageThreshold || fixed->GetPixel(idx) >= m_FixedImageThreshold;
		};
		std::vector<IndexType> samples;
		const auto size = region.GetSize();

        if(m_FixedSampler==3){
            if(m_AnatomicalIndexCache.empty()){
                std::map<unsigned,std::pair<unsigned,unsigned>> requests;
                if(m_Alpha!=0||m_AlphaDerivative!=0)requests[0]={m_MANumberOfSamples,static_cast<unsigned>(GetMetricSamplingSeed(0))};
                if(m_Sigma!=0||m_SigmaDerivative!=0)requests[5]={m_NMINumberOfSamples,static_cast<unsigned>(GetMetricSamplingSeed(5))};
                MplusSamplingFractions fractions;fractions.gradient=m_SamplerGradientFraction;fractions.boundary=m_SamplerBoundaryFraction;fractions.residual=m_SamplerResidualFraction;fractions.memoryLimit=m_SamplerMemoryLimit;
                m_AnatomicalIndexCache=MplusAnatomicalIndexes(this->m_FixedImage.GetPointer(),this->m_MovingImage.GetPointer(),m_FixedLabelMap.GetPointer(),this->m_Transform.GetPointer(),this->GetFixedImageMask(),this->GetMovingImageMask(),region,requests,fractions,m_UseFixedImageThreshold,m_FixedImageThreshold,m_NumberOfThreads,m_FixedSamplingDescription);
            }
            subMetric->SetFixedImageIndexes(m_AnatomicalIndexCache.at(stream));subMetric->SetUseFixedImageIndexes(true);return;
        }
		samples.reserve(nSamples); // anatomical mode checks its budget before allocating
		if (m_FixedSampler == 1)
		{
			const double cell = std::pow(static_cast<double>(region.GetNumberOfPixels()) /
			                             std::max(1u, nSamples), 1.0 / D);
			itk::FixedArray<SizeValueType, D> cells;
			SizeValueType nCells = 1;
			for (unsigned int d = 0; d < D; ++d)
			{
				cells[d] = std::max<SizeValueType>(1, std::min<SizeValueType>(size[d],
				           static_cast<SizeValueType>(std::lround(size[d] / cell))));
				nCells *= cells[d];
			}
			for (SizeValueType c = 0; c < nCells; ++c)
			{
				IndexType idx;
				SizeValueType rest = c;
				for (unsigned int d = 0; d < D; ++d)
				{
					const SizeValueType k = rest % cells[d];
					rest /= cells[d];
					const SizeValueType lo = k * size[d] / cells[d];
					const SizeValueType hi = (k + 1) * size[d] / cells[d] - 1;
					std::uniform_int_distribution<SizeValueType> pick(lo, hi);
					idx[d] = region.GetIndex()[d] + static_cast<IndexValueType>(pick(rng));
				}
				if (accept(idx))
					samples.push_back(idx);
			}
		}
		else if (m_FixedSampler == 2)
		{
			using GradientType = itk::GradientMagnitudeImageFilter<TFixedImage, TFixedImage>;
			auto gradient = GradientType::New();
			gradient->SetInput(fixed);
			gradient->SetUseImageSpacing(true);
			gradient->Update();
			const TFixedImage* g = gradient->GetOutput();

			double gradientTotal = 0.0, uniformTotal = 0.0;
			for (itk::ImageRegionConstIteratorWithIndex<TFixedImage> it(g, region); !it.IsAtEnd(); ++it)
				if (accept(it.GetIndex()))
					gradientTotal += std::abs(static_cast<double>(it.Get())), uniformTotal += 1.0;

			const double fraction = std::clamp(m_SamplerGradientFraction, 0.0, 1.0);
			const unsigned int nGradient = gradientTotal > 0.0
			    ? static_cast<unsigned int>(std::lround(nSamples * fraction)) : 0u;
			const auto targets = [&](unsigned int n, double total) {
				std::uniform_real_distribution<double> u(0.0, total);
				std::vector<double> t(n);
				for (auto & v : t) v = u(rng);
				std::sort(t.begin(), t.end());
				return t;
			};
			const std::vector<double> tg = targets(nGradient, gradientTotal);
			const std::vector<double> tu = targets(nSamples - nGradient, uniformTotal);
			std::size_t ig = 0, iu = 0;
			double cg = 0.0, cu = 0.0;
			for (itk::ImageRegionConstIteratorWithIndex<TFixedImage> it(g, region);
			     !it.IsAtEnd() && (ig < tg.size() || iu < tu.size()); ++it)
			{
				if (!accept(it.GetIndex()))
					continue;
				cg += std::abs(static_cast<double>(it.Get()));
				cu += 1.0;
				for (; ig < tg.size() && tg[ig] < cg; ++ig) samples.push_back(it.GetIndex());
				for (; iu < tu.size() && tu[iu] < cu; ++iu) samples.push_back(it.GetIndex());
			}
		}
		else
			itkExceptionMacro("BuildSamplerIndexes: unknown sampler " << m_FixedSampler);

		if (samples.empty())
			itkExceptionMacro("BuildSamplerIndexes: no fixed samples (check threshold/region)");
		std::shuffle(samples.begin(), samples.end(), rng);
		subMetric->SetFixedImageIndexes(samples);
		subMetric->SetUseFixedImageIndexes(true);
	}

	/**
	 * Initialize
	 */

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::Initialize(void)
	{

		Superclass::Initialize();
		m_NumberOfEvaluations = 0;
        m_AnatomicalIndexCache.clear();m_FixedSamplingDescription.clear();
    m_NCDegenerate=false;



			// 1) grab the fixed‐image region
	auto fixedRegion = this->m_FixedImage->GetRequestedRegion();
 // 1) grab the fixed-image region
	typename FixedImageType::RegionType overlap;

 if ( this->m_ComputeOverlap )
 {
    // A nonlinear warp cannot be bounded from its corners. Use the full
    // fixed domain in that case and let each metric check moving support.
    const auto inverse = this->m_Transform->GetInverseTransform();
    std::vector<typename FixedImageType::PointType> physPts;
    const auto region = inverse ? this->m_MovingImage->GetLargestPossibleRegion() : fixedRegion;
    for(unsigned corner=0;corner<(1u<<FixedImageType::ImageDimension);++corner){
        auto idx=region.GetIndex();
        for(unsigned d=0;d<FixedImageType::ImageDimension;++d)
            if((corner>>d)&1u) idx[d]+=region.GetSize()[d]-1;
        typename FixedImageType::PointType p;
        if(inverse){
            this->m_MovingImage->TransformIndexToPhysicalPoint(idx,p);
            p=inverse->TransformPoint(p);
        } else this->m_FixedImage->TransformIndexToPhysicalPoint(idx,p);
        physPts.push_back(p);
	}

	// 3) convert those physical points into fixed‐image indices & find min/max
	typename FixedImageType::IndexType minIdx, maxIdx;
	for (unsigned d=0; d<FixedImageType::ImageDimension; ++d)
	{
	minIdx[d] = std::numeric_limits<long>::max();
	maxIdx[d] = std::numeric_limits<long>::min();
	}
	for (auto &p : physPts)
	{
	typename FixedImageType::IndexType idx;
	this->m_FixedImage->TransformPhysicalPointToIndex(p, idx);
	for (unsigned d=0; d<FixedImageType::ImageDimension; ++d)
	{
		minIdx[d] = std::min(minIdx[d], idx[d]);
		maxIdx[d] = std::max(maxIdx[d], idx[d]);
	}
	}


		const unsigned int pad = this->m_OverlapPadding;

		// compute padded min/max in fixed‐index space
		typename FixedImageType::IndexType paddedMin, paddedMax;
		auto fixedIdx0 = fixedRegion.GetIndex();
		auto fixedSz  = fixedRegion.GetSize();
		for (unsigned d = 0; d < FixedImageType::ImageDimension; ++d)
		{
		// clamp so we don’t go outside the fixed image
		long low  = std::max(fixedIdx0[d],  minIdx[d] - static_cast<long>(pad));
		long high = std::min(fixedIdx0[d] + static_cast<long>(fixedSz[d]) - 1,
							maxIdx[d] + static_cast<long>(pad));
        const long inset=static_cast<long>(std::ceil(std::max(0.0,m_OverlapPaddingMM)/this->m_FixedImage->GetSpacing()[d]));
        if(high-low < 2*inset) itkExceptionMacro("Empty overlap after padding");
        paddedMin[d]=low+inset;
        paddedMax[d]=high-inset;
		}

		// build the new region
		typename FixedImageType::SizeType paddedSize;
		for (unsigned d = 0; d < FixedImageType::ImageDimension; ++d)
		paddedSize[d] = paddedMax[d] - paddedMin[d] + 1;

		overlap.SetIndex(paddedMin);
		overlap.SetSize(paddedSize);


	 }
	 else
	 {
		 // if we do not compute the overlap, use the fixed image region
		 overlap =fixedRegion;
	 }

		if ((this->m_Alpha!=0.0) || (this->m_AlphaDerivative!=0.0))
		{
		m_MA->SetCudaExecution(ComponentCuda("mi"),ComponentAutomatic(),m_CudaOptions);
		m_MA->SetFixedImage(this->m_FixedImage);
		m_MA->SetMovingImage(this->m_MovingImage);
		m_MA->SetInterpolator(this->m_Interpolator);
		m_MA->SetTransform(this->m_Transform);
		// m_MA->SetFixedImageRegion(this->m_FixedImage->GetRequestedRegion());
		m_MA->SetFixedImageRegion(overlap);
		m_MA->UseAllPixelsOff(); // use all pixels is not implemented yet
		m_MA->SetNumberOfHistogramBins(this->m_BinNumbers);
		m_MA->SetNumberOfSpatialSamples(this->m_MANumberOfSamples);
		m_MA->SetNumberOfWorkUnits(this->m_NumberOfThreads);
		m_MA->SetUseCachingOfBSplineWeights(this->m_UseCachingOfBSplineWeights);
		m_MA->SetUseExplicitPDFDerivatives(this->m_UseExplicitPDFDerivatives);

		if (this->m_UseFixedImageThreshold)
			m_MA->SetFixedImageSamplesIntensityThreshold(this->m_FixedImageThreshold);
		if(m_FixedSampler==3)this->BuildSamplerIndexes(m_MA.GetPointer(),this->m_MANumberOfSamples,overlap,0);
        else if (this->GetFixedImageMask())
		{
			if (m_FocusROISamplingBoost >= 1.0 - 1e-6)
				m_MA->SetFixedImageMask(this->GetFixedImageMask());  // hard exclude
			else
				this->BuildBiasedSampleList(m_MA.GetPointer(), this->m_MANumberOfSamples, m_FocusROISamplingBoost);
		}
		else if (m_FixedSampler != 0)
			this->BuildSamplerIndexes(m_MA.GetPointer(), this->m_MANumberOfSamples, overlap, 0);
		m_MA->ReinitializeSeed(this->GetMetricSamplingSeed(0));
		m_MA->Initialize();
		}

		if ((this->m_Nu != 0.0) || (this->m_NuDerivative != 0.0))
		{
			m_MSE->SetCudaExecution(ComponentCuda("mse"),ComponentAutomatic(),m_CudaOptions);
			m_MSE->SetFixedImage(this->m_FixedImage);
			m_MSE->SetMovingImage(this->m_MovingImage);
			m_MSE->SetInterpolator(this->m_Interpolator);
			m_MSE->SetTransform(this->m_Transform);
			// m_MSE->SetFixedImageRegion(this->m_FixedImage->GetRequestedRegion());
			m_MSE->SetFixedImageRegion(overlap);
			m_MSE->UseAllPixelsOff();
			m_MSE->SetNumberOfWorkUnits(this->m_NumberOfThreads);
			m_MSE->SetUseCachingOfBSplineWeights(this->m_UseCachingOfBSplineWeights);
			m_MSE->SetNumberOfSpatialSamples(this->m_MSENumberOfSamples);
			if (this->m_UseFixedImageThreshold)
				m_MSE->SetFixedImageSamplesIntensityThreshold(this->m_FixedImageThreshold);
			// MSE does not support SetFixedImageIndexes — always use hard mask
			if (this->GetFixedImageMask())
				m_MSE->SetFixedImageMask(this->GetFixedImageMask());
			m_MSE->ReinitializeSeed(this->GetMetricSamplingSeed(2));
			m_MSE->Initialize();

			// Cache fixed-image intensity range squared for NormalizeMSE
			if (this->m_NormalizeMSE)
			{
				typedef itk::MinimumMaximumImageCalculator<TFixedImage> MinMaxCalcType;
				typename MinMaxCalcType::Pointer calc = MinMaxCalcType::New();
				calc->SetImage(this->m_FixedImage);
				calc->Compute();
				const double range = static_cast<double>(calc->GetMaximum())
				                   - static_cast<double>(calc->GetMinimum());
				m_MSEIntensityRangeSquared = (range > 1e-6) ? (range * range) : 1.0;
			}
		}

		if (this->m_Yota != 0.0 || this->m_YotaDerivative != 0.0)
		{
			m_NC = NCType::New();
			m_NC->SetFixedImage(this->GetFixedImage());
			m_NC->SetMovingImage(this->GetMovingImage());
			m_NC->SetTransform(this->GetTransform());
			m_NC->SetInterpolator(this->GetInterpolator());
			// m_NC->SetFixedImageRegion(this->GetFixedImage()->GetRequestedRegion());
			m_NC->SetFixedImageRegion(overlap);
			m_NC->UseAllPixelsOff(); // use all pixels is not implemented yet
			m_NC->SetNumberOfSpatialSamples(this->m_NCNumberOfSamples);
			m_NC->SetNumberOfWorkUnits(this->m_NumberOfThreads);
			m_NC->SetUseCachingOfBSplineWeights(this->m_UseCachingOfBSplineWeights);
			if (this->m_UseFixedImageThreshold)
				m_NC->SetFixedImageSamplesIntensityThreshold(this->m_FixedImageThreshold);
			// NC does not support SetFixedImageIndexes — always use hard mask
			if (this->GetFixedImageMask())
				m_NC->SetFixedImageMask(this->GetFixedImageMask());
			m_NC->ReinitializeSeed(this->GetMetricSamplingSeed(4));
			m_NC->Initialize();

			// Safety: NC divides by moving-image std-dev.  If the moving image is
			// constant (e.g. pre-warped background) the denominator is zero and the
			// derivative buffer fills with NaN → access violation.  Check variance
			// over 5% of voxels and auto-disable if the image is flat.
			{
				constexpr double kMinStd = 1e-6;
				constexpr double kSampleFrac = 0.05;
				const unsigned long totalPix = this->m_MovingImage->GetLargestPossibleRegion().GetNumberOfPixels();
				const size_t maxSamp = std::max(static_cast<size_t>(5000),
				                                static_cast<size_t>(totalPix * kSampleFrac));
				double sum = 0.0, sum2 = 0.0;
				size_t cnt = 0;
				itk::ImageRegionConstIterator<MovingImageType> it(
					this->m_MovingImage, this->m_MovingImage->GetLargestPossibleRegion());
				for (; !it.IsAtEnd(); ++it, ++cnt)
				{
					double v = static_cast<double>(it.Get());
					sum  += v;
					sum2 += v * v;
				}
				double mean = sum / cnt;
				double var  = std::max(0.0,sum2 / cnt - mean * mean);
				if (std::sqrt(var) < kMinStd)
				{
					std::cout << "  [SAFETY] NC: moving image is constant (std="
					          << std::scientific << std::setprecision(2)
					          << std::sqrt(var) << std::defaultfloat
					          << ") — auto-disabling NC to prevent division-by-zero crash." << std::endl;
					this->m_NCDegenerate = true;
				}
			}
		}

		// ── Gradient Difference (GD) ──────────────────────────────────────────
		// NOTE: GD's Initialize() calls a ResampleImageFilter that calls
		// SetInputImage() on the interpolator, leaving it in a modified state.
		// Give GD its own private interpolator clone to avoid corrupting the
		// shared interpolator used by MA, NGF, MSE, and NC.
		if (this->m_Rho != 0.0 || this->m_RhoDerivative != 0.0)
		{
			typename InterpolatorType::Pointer gdInterp =
				dynamic_cast<InterpolatorType*>(this->GetInterpolator()->CreateAnother().GetPointer());
			if (!gdInterp) gdInterp = this->GetInterpolator();
			m_GD = GDType::New();
			m_GD->SetFixedImage(this->GetFixedImage());
			m_GD->SetMovingImage(this->GetMovingImage());
			m_GD->SetTransform(this->GetTransform());
			m_GD->SetInterpolator(gdInterp);
			m_GD->SetFixedImageRegion(overlap);
			m_GD->SetDerivativeDelta(0.001);
			m_GD->SetNumberOfWorkUnits(this->GetNumberOfThreads());
			m_GD->SetUseCachingOfBSplineWeights(false);
			m_GD->Initialize();

			// Cache 1/N_overlap_voxels for NormalizeGD.  GD iterates the full
			// fixed-image (overlap) region and accumulates per-voxel terms in
			// [0,1], so dividing by the voxel count converts the sum into a
			// mean comparable in magnitude to MI/NGF/NC.
			if (this->m_NormalizeGD)
			{
				const double n = static_cast<double>(overlap.GetNumberOfPixels());
				m_GDNormalizationFactor = (n > 0.0) ? (1.0 / n) : 1.0;
			}
		}

		// ── Normalized Mutual Information (NMI) ──────────────────────────────
		// Give NMI its own interpolator clone for the same reason as GD above.
		if (this->m_Sigma != 0.0 || this->m_SigmaDerivative != 0.0)
		{
			typename InterpolatorType::Pointer nmiInterp =
				dynamic_cast<InterpolatorType*>(this->GetInterpolator()->CreateAnother().GetPointer());
			if (!nmiInterp) nmiInterp = this->GetInterpolator();
			m_NMI = NMIType::New();
			m_NMI->SetCudaExecution(ComponentCuda("nmi"),ComponentAutomatic(),m_CudaOptions);
			m_NMI->SetFixedImage(this->GetFixedImage());
			m_NMI->SetMovingImage(this->GetMovingImage());
			m_NMI->SetTransform(this->GetTransform());
			m_NMI->SetInterpolator(nmiInterp);
			m_NMI->SetFixedImageRegion(overlap);
			m_NMI->SetNumberOfWorkUnits(this->GetNumberOfThreads());
			m_NMI->SetUseCachingOfBSplineWeights(this->m_UseCachingOfBSplineWeights);
			// Always use explicit PDF derivatives: our analytical NMI derivative
			// reads GetJointPDFDerivatives() which is only populated in explicit mode.
			m_NMI->SetUseExplicitPDFDerivatives(true);
			m_NMI->SetNumberOfHistogramBins(this->m_NMIBinNumbers);
			m_NMI->SetNumberOfSpatialSamples(this->m_NMINumberOfSamples);
			m_NMI->UseAllPixelsOff();
			if(m_FixedSampler==3)this->BuildSamplerIndexes(m_NMI.GetPointer(),this->m_NMINumberOfSamples,overlap,5);
            else if (this->GetFixedImageMask())
			{
				if (m_FocusROISamplingBoost >= 1.0 - 1e-6)
					m_NMI->SetFixedImageMask(this->GetFixedImageMask());  // hard exclude
				else
					this->BuildBiasedSampleList(m_NMI.GetPointer(), this->m_NMINumberOfSamples, m_FocusROISamplingBoost);
			}
			else if (m_FixedSampler != 0)
				this->BuildSamplerIndexes(m_NMI.GetPointer(), this->m_NMINumberOfSamples, overlap, 5);
			m_NMI->ReinitializeSeed(this->GetMetricSamplingSeed(5));
			m_NMI->Initialize();
		}
		// add a resampling filter to the NGF metric
		if ((m_Lambda != 0) || (m_LambdaDerivative != 0))
		{



			// Desired NGF spacing per dimension
			const typename TFixedImage::SpacingType newSpacing = this->m_NGFSpacing;

			// Get original size and spacing
			typename TFixedImage::SizeType originalSize = this->m_FixedImage->GetLargestPossibleRegion().GetSize();
			typename TFixedImage::SpacingType originalSpacing = this->m_FixedImage->GetSpacing();

			// Compute downsampled size so that
			// downsampledSize[d] * newSpacing[d] >= originalSize[d] * originalSpacing[d]
			typename TFixedImage::SizeType downsampledSize;
			for (unsigned int d = 0; d < FixedImageType::ImageDimension; ++d)
			{
				const double extent = static_cast<double>(originalSize[d]) * originalSpacing[d];
				downsampledSize[d] = static_cast<typename SizeType::SizeValueType>(
					std::ceil(extent / newSpacing[d]));
			}

			// Fixed image resampler
			using FixedResampleFilterType = itk::ResampleImageFilter<FixedImageType, FixedImageType>;
			auto fixedResampler = FixedResampleFilterType::New();
			fixedResampler->SetInput(this->m_FixedImage);
			fixedResampler->SetSize(downsampledSize);
			fixedResampler->SetOutputSpacing(newSpacing);
			fixedResampler->SetOutputOrigin(this->m_FixedImage->GetOrigin());
			fixedResampler->SetOutputDirection(this->m_FixedImage->GetDirection());
			fixedResampler->Update();
			auto downsampledFixed = fixedResampler->GetOutput();

			// Moving image resampler
			using MovingResampleFilterType = itk::ResampleImageFilter<MovingImageType, MovingImageType>;
			auto movingResampler = MovingResampleFilterType::New();
			movingResampler->SetInput(this->m_MovingImage);
			// The moving grid covers the moving extent; it is unrelated to the fixed FOV.
			typename MovingImageType::SizeType movingDownsampledSize;
			for (unsigned int d = 0; d < MovingImageType::ImageDimension; ++d)
			{
				const double extent = static_cast<double>(this->m_MovingImage->GetLargestPossibleRegion().GetSize()[d]) *
				                      this->m_MovingImage->GetSpacing()[d];
				movingDownsampledSize[d] = static_cast<typename SizeType::SizeValueType>(std::ceil(extent / newSpacing[d]));
			}
			movingResampler->SetSize(movingDownsampledSize);
			movingResampler->SetOutputSpacing(newSpacing);
			movingResampler->SetOutputOrigin(this->m_MovingImage->GetOrigin());
			movingResampler->SetOutputDirection(this->m_MovingImage->GetDirection());
			movingResampler->Update();
			auto downsampledMoving = movingResampler->GetOutput();

			// Rescale downsampled images to [0,1] for consistent η across scanners
			using RescaleFixedType = itk::RescaleIntensityImageFilter<FixedImageType, FixedImageType>;
			typename RescaleFixedType::Pointer rfx = RescaleFixedType::New();
			rfx->SetInput(downsampledFixed);
			rfx->SetOutputMinimum(0.0);
			rfx->SetOutputMaximum(1.0);
			rfx->Update();
			typename FixedImageType::Pointer scaledFixed = rfx->GetOutput();
			scaledFixed->DisconnectPipeline();

			using RescaleMovingType = itk::RescaleIntensityImageFilter<MovingImageType, MovingImageType>;
			typename RescaleMovingType::Pointer rmv = RescaleMovingType::New();
			rmv->SetInput(downsampledMoving);
			rmv->SetOutputMinimum(0.0);
			rmv->SetOutputMaximum(1.0);
			rmv->Update();
			typename MovingImageType::Pointer scaledMoving = rmv->GetOutput();
			scaledMoving->DisconnectPipeline();

			double fixedNoise = m_FixedEta;
			double movingNoise = m_MovingEta;
			bool precompute = m_NGFPrecomputeGradient;
			m_FixedNoiseEstimate = {};
			m_MovingNoiseEstimate = {};
			if (this->m_AutoEstimateEta || fixedNoise < 0 || movingNoise < 0)
			{
				if (m_AutoEstimateEta || fixedNoise < 0)
				{
					m_FixedNoiseEstimate = mplus::EstimateNGFNoise(scaledFixed.GetPointer(), m_UniformForegroundEta);
					fixedNoise = m_FixedNoiseEstimate.coefficient;
					if (m_FixedNoiseEstimate.atFloor)
						itkWarningMacro("NGF fixed noise coefficient at floor: degenerate foreground");
				}
				if (m_AutoEstimateEta || movingNoise < 0)
				{
					m_MovingNoiseEstimate = mplus::EstimateNGFNoise(scaledMoving.GetPointer(), m_UniformForegroundEta);
					movingNoise = m_MovingNoiseEstimate.coefficient;
					if (m_MovingNoiseEstimate.atFloor)
					{
						itkWarningMacro("NGF moving noise coefficient at floor: degenerate foreground");
						if (precompute)
						{
							itkWarningMacro("Disabling NGF precompute for this level because moving noise is at floor");
							precompute = false;
						}
					}
				}
			}
			// Set downsampled + rescaled images on NGF
			m_NGF->SetFixedImage(scaledFixed);
			m_NGF->SetMovingImage(scaledMoving);

			m_NGF->SetInterpolator(this->m_INTERNALL_interpolator);
			m_NGF->SetTransform(this->m_Transform);
			m_NGF->SetNumberOfSpatialSamples(this->m_NGFNumberOfSamples);
			m_NGF->SetNumberOfWorkUnits(this->m_NumberOfThreads);
			m_NGF->SetUseCachingOfBSplineWeights(this->m_UseCachingOfBSplineWeights);
			m_NGF->UseAllPixelsOff();
			RegionType ngfFullRegion = m_NGF->GetFixedImage()->GetLargestPossibleRegion();
			m_NGF->SetFixedNoise(fixedNoise);
			m_NGF->SetMovingNoise(movingNoise);
			// Map the overlap region from original image space to downsampled NGF space
			{
				RegionType ngfOverlap;
				for (unsigned d = 0; d < FixedImageType::ImageDimension; ++d)
				{
					const double scale = originalSpacing[d] / newSpacing[d];
					long newIdx  = static_cast<long>(std::floor(overlap.GetIndex()[d] * scale));
					long newSz   = static_cast<long>(std::ceil(overlap.GetSize()[d] * scale));
					if (newIdx < 0) newIdx = 0;
					ngfOverlap.SetIndex(d, newIdx);
					ngfOverlap.SetSize(d, static_cast<unsigned long>(newSz));
				}
				ngfOverlap.Crop(ngfFullRegion);
				m_NGF->SetFixedImageRegion(ngfOverlap);
			}

			switch (m_Evaluator)
			{
			case (0):
				//
				// Implementation of scalar product based evaluator
				//
				m_NGF->SetEvaluator(new NGFScalarKernel<MovingNGFType, FixedNGFType>());
				break;
			//
			// Implementation of cross product based evaluator
			//
			case (1):
				m_NGF->SetEvaluator(new NGFCrossKernel<MovingNGFType, FixedNGFType>());
				break;
			//
			// Implementation of scaled difference based evaluator
			//
			case (2):
				m_NGF->SetEvaluator(new NGFScaledDeltaKernel<MovingNGFType, FixedNGFType>());
				break;
			//
			// Implementation of the delta cost evalator
			// Considers gradients only similar if they point in the same direction
			//
			case (3):
				m_NGF->SetEvaluator(new NGFDeltaKernel<MovingNGFType, FixedNGFType>());
				break;
			//
			// Implementation of the squared delta cost evalator
			//
			case (4):
				m_NGF->SetEvaluator(new NGFDelta2Kernel<MovingNGFType, FixedNGFType>());
				break;
			default:
				m_NGF->SetEvaluator(new NGFScalarKernel<MovingNGFType, FixedNGFType>());
			}

			m_NGF->ReinitializeSeed(this->GetMetricSamplingSeed(1));
			m_NGF->SetPrecomputeGradient(precompute);
			m_NGF->SetReferenceAdjoint(this->m_NGFReferenceAdjoint);
			m_NGF->SetUseBSplineGridCache(this->m_NGFUseBSplineGridCache);
			m_NGF->SetCudaExecution(ComponentCuda("ngf"),ComponentAutomatic(),m_CudaOptions);
			m_NGF->Initialize();
		}

        m_AnatomicalIndexCache.clear(); // histogram submetrics own their frozen indexes
		// Initialize label metric (distance maps) if label maps have been set
		this->InitializeLabelMetric();
    // Calibrate mode 2 once per registration level. Subsequent line
    // searches must evaluate one fixed weighted objective.
    if(m_DerivativeMode==2){
        m_Calibrating=true; DerivativeType initial;
        ParametersType p=this->m_Transform->GetParameters();
        this->GetDerivative(p,initial); m_Calibrating=false;
    }
	}
	template<class TFixedImage, class TMovingImage>
	double
	Mplus<TFixedImage,TMovingImage>
	::ComputeDerivativeMean(const DerivativeType & der) const
	{
	  const auto N = der.Size();
	  if (N == 0) return 0.0;
	  double sum = 0.0;

	  for (unsigned i = 0; i < N; ++i)
	  {
		sum += der[i];
	  }
	  return sum / static_cast<double>(N);
	}
	
	template<class TFixedImage, class TMovingImage>
	double
	Mplus<TFixedImage,TMovingImage>
	::ComputeDerivativeStdDev(const DerivativeType & der) const
	{
	  const auto N = der.Size();
	  if (N == 0) return 0.0;
	  const double mean = this->ComputeDerivativeMean(der);
	  double sumSq = 0.0;
	  for (unsigned i = 0; i < N; ++i)
	  {
		const double diff = der[i] - mean;
		sumSq += diff * diff;
	  }
	  // population standard deviation:
	  return std::sqrt( sumSq / static_cast<double>(N) );
	}

	template<class TFixedImage, class TMovingImage>
	typename Mplus<TFixedImage,TMovingImage>::DerivativeStatsType
	Mplus<TFixedImage,TMovingImage>
	::ComputeDerivativeStats(const DerivativeType & der) const
	{
	  DerivativeStatsType stats;
	  stats.mean = 0.0;
	  stats.meanAbs = 0.0;
	  stats.minimum = 0.0;
	  stats.maximum = 0.0;
	  stats.range = 0.0;
	  stats.minimumAbs = 0.0;
	  stats.maximumAbs = 0.0;
	  stats.absRange = 0.0;
	  stats.stddev = 0.0;
	  stats.norm = 0.0;

	  const auto N = der.Size();
	  if (N == 0) return stats;

	  double sum = 0.0;
	  double sumAbs = 0.0;
	  double sumSq = 0.0;
	  double minVal = std::numeric_limits<double>::infinity();
	  double maxVal = -std::numeric_limits<double>::infinity();
	  double minAbs = std::numeric_limits<double>::infinity();
	  double maxAbs = -std::numeric_limits<double>::infinity();

	  for (unsigned i = 0; i < N; ++i)
	  {
		const double v = der[i];
		const double av = std::fabs(v);
		sum += v;
		sumAbs += av;
		sumSq += v * v;
		if (v < minVal) minVal = v;
		if (v > maxVal) maxVal = v;
		if (av < minAbs) minAbs = av;
		if (av > maxAbs) maxAbs = av;
	  }

	  stats.mean = sum / static_cast<double>(N);
	  stats.meanAbs = sumAbs / static_cast<double>(N);
	  stats.minimum = minVal;
	  stats.maximum = maxVal;
	  stats.range = maxVal - minVal;
	  stats.minimumAbs = minAbs;
	  stats.maximumAbs = maxAbs;
	  stats.absRange = maxAbs - minAbs;
	  double variance = sumSq / static_cast<double>(N) - stats.mean * stats.mean;
	  if (variance < 0.0 && variance > -1.0e-18) variance = 0.0;
	  stats.stddev = (variance > 0.0) ? std::sqrt(variance) : 0.0;
	  stats.norm = std::sqrt(sumSq);

	  return stats;
	}

	template<class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage,TMovingImage>
	::CacheDerivativeStats(const std::string & name, const DerivativeType & der) const
	{
	  this->m_LastDerivativeStats[name] = this->ComputeDerivativeStats(der);
      if(m_MetricDiagnosticsEnabled)m_ComponentDiagnosticGradients[name]=der;
	}

	template<class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage,TMovingImage>
	::CacheWeightedDerivativeStats(const std::string & name,
	                               double scale) const
	{
	  // Derive the statistics of scale*der without allocating and traversing a
	  // second temporary vector.  This cache represents the exact additive
	  // component that enters the merged optimizer derivative.
	  DerivativeStatsType stats = this->m_LastDerivativeStats.at(name);
      // Mode 1 normalizes the raw vector before applying its effective weight.
      if (m_DerivativeMode == 1 && stats.norm > 1.0e-12)
          scale /= stats.norm;
	  const double absScale = std::fabs(scale);
      if(m_MetricDiagnosticsEnabled){auto it=m_ComponentDiagnosticGradients.find(name);if(it!=m_ComponentDiagnosticGradients.end())for(auto & v:it->second)v*=scale;}
	  const double oldMinimum = stats.minimum;
	  const double oldMaximum = stats.maximum;

	  stats.mean       *= scale;
	  stats.meanAbs    *= absScale;
	  stats.minimum     = (scale >= 0.0) ? scale * oldMinimum : scale * oldMaximum;
	  stats.maximum     = (scale >= 0.0) ? scale * oldMaximum : scale * oldMinimum;
	  stats.range      *= absScale;
	  stats.minimumAbs *= absScale;
	  stats.maximumAbs *= absScale;
	  stats.absRange   *= absScale;
	  stats.stddev     *= absScale;
	  stats.norm       *= absScale;

	  this->m_LastWeightedDerivativeStats[name] = stats;
	}

	template<class TFixedImage, class TMovingImage>
	std::string
	Mplus<TFixedImage,TMovingImage>
	::GetLastDerivativeStatsString() const
	{
	  if (this->m_LastWeightedDerivativeStats.empty()) return std::string();

	  static const char * names[] = {
	    "MI", "NGF", "MSE", "GD", "NC", "NMI", "Label"
	  };
	  const unsigned int nNames =
	    static_cast<unsigned int>(sizeof(names) / sizeof(names[0]));

	  std::ostringstream os;
	  double normSum = 0.0;
	  for (typename DerivativeStatsMapType::const_iterator it =
	         this->m_LastWeightedDerivativeStats.begin();
	       it != this->m_LastWeightedDerivativeStats.end(); ++it)
	    normSum += it->second.norm;

	  os << "DerivStats(weighted):";
	  bool any = false;
	  for (unsigned int i = 0; i < nNames; ++i)
	  {
	    typename DerivativeStatsMapType::const_iterator it =
	      this->m_LastWeightedDerivativeStats.find(names[i]);
	    if (it == this->m_LastWeightedDerivativeStats.end()) continue;

	    const DerivativeStatsType & s = it->second;
	    if (any) os << " |";
	    os << " " << names[i]
	       << " mean=" << std::scientific << std::setprecision(3) << s.mean
	       << " range=[" << s.minimum << "," << s.maximum << "]"
	       << " absRange=" << s.absRange
	       << " norm=" << s.norm
	       << " normShare=" << std::fixed << std::setprecision(1)
	       << ((normSum > 0.0) ? (100.0 * s.norm / normSum) : 0.0) << "%";
	    any = true;
	  }

	  return any ? os.str() : std::string();
	}

	template <class TFixedImage, class TMovingImage>
	typename Mplus<TFixedImage, TMovingImage>::MeasureType
	Mplus<TFixedImage, TMovingImage>::GetValue(const ParametersType &parameters) const
	{
		++m_NumberOfEvaluations;
		double a, b, c, d, e;

		a = 0.0;
		if (this->m_Alpha != 0.0)
			a = this->GetMAValue(parameters);
		b = 0.0;
		if (this->m_Lambda != 0.0)
			b = this->GetNGFValue(parameters);
		c = 0.0;
		if (this->m_Nu != 0.0)
			c = this->GetMSEValue(parameters);
		d = 0.0;
		if (this->m_Rho != 0.0)
			d = this->GetGDValue(parameters);

		e = 0.0;
		if (this->m_Yota != 0.0 && !this->m_NCDegenerate)
			e = this->GetNCValue(parameters);

		double f = 0.0;
		if (this->m_LabelKappa != 0.0 && m_FixedLabelMap && m_MovingLabelMap)
			f = this->GetKappaValue(parameters);

		double g = 0.0;
		if (this->m_Sigma != 0.0)
			g = this->GetNMIValue(parameters);

		// Cache per-sub-metric weighted contributions.  Mode 2 applies its
		// adaptive factors below so these always match the returned objective.
		this->m_LastValMI    = a;
		this->m_LastValNGF   = b;
		this->m_LastValMSE   = c;
		this->m_LastValGD    = d;
		this->m_LastValNC    = e;
		this->m_LastValLabel = f;
		this->m_LastValNMI   = g;

		if (this->m_DerivativeMode == 2)
		{
			// Mode 2: apply the same per-component scale factors cached by
			// GetDerivative() so that value and gradient stay consistent.
			this->m_LastValMI    *= this->m_ScaleMA;
			this->m_LastValNGF   *= this->m_ScaleNGF;
			this->m_LastValMSE   *= this->m_ScaleMSE;
			this->m_LastValGD    *= this->m_ScaleGD;
			this->m_LastValNC    *= this->m_ScaleNC;
			this->m_LastValLabel *= this->m_ScaleLabel;
			this->m_LastValNMI   *= this->m_ScaleNMI;
			const double total2 = this->m_LastValMI + this->m_LastValNGF
			     + this->m_LastValMSE + this->m_LastValGD
			     + this->m_LastValNC + this->m_LastValLabel
			     + this->m_LastValNMI;
			this->m_LastValTotal = total2;
			return total2;
		}
		const double total0 = a + b + c + d + e + f + g;
		this->m_LastValTotal = total0;
		return total0;
	}

	template <class TFixedImage, class TMovingImage>
	typename Mplus<TFixedImage, TMovingImage>::MeasureType
	Mplus<TFixedImage, TMovingImage>::GetNGFValue(const ParametersType &parameters) const
	{
		return static_cast<MeasureType>(m_NGF->GetValue(parameters) * this->m_Lambda);
	}

	template <class TFixedImage, class TMovingImage>
	typename Mplus<TFixedImage, TMovingImage>::MeasureType
	Mplus<TFixedImage, TMovingImage>::GetMAValue(const ParametersType &parameters) const
	{
		return static_cast<MeasureType>(m_MA->GetValue(parameters) * this->m_Alpha);
	}

	template <class TFixedImage, class TMovingImage>
	typename Mplus<TFixedImage, TMovingImage>::MeasureType
	Mplus<TFixedImage, TMovingImage>::GetMSEValue(const ParametersType &parameters) const
	{
		double raw = m_MSE->GetValue(parameters);

		if (this->m_NormalizeMSE)
		{
			// Normalise by the fixed-image intensity range squared so that the
			// contribution sits in [0,1], comparable to MI/NGF/NC values.
			// Range is pre-cached in Initialize() to avoid per-call overhead.
			raw /= this->m_MSEIntensityRangeSquared;
		}

		return static_cast<MeasureType>(raw * this->m_Nu);
	}

	// template <class TFixedImage, class TMovingImage>
	// typename Mplus<TFixedImage, TMovingImage>::MeasureType
	// Mplus<TFixedImage, TMovingImage>::GetCHValue(const ParametersType &parameters) const
	// {
	// 	return static_cast<MeasureType>(m_CH->GetValue(parameters) * this->m_Rho);
	// }

	template <class TFixedImage, class TMovingImage>
	typename Mplus<TFixedImage, TMovingImage>::MeasureType
	Mplus<TFixedImage, TMovingImage>::GetGDValue(const ParametersType &parameters) const
	{
		double raw = m_GD->GetValue(parameters);
		if (this->m_NormalizeGD)
			raw *= this->m_GDNormalizationFactor;
		return static_cast<MeasureType>(raw * this->m_Rho);
	}

	template <class TFixedImage, class TMovingImage>
	typename Mplus<TFixedImage, TMovingImage>::MeasureType
	Mplus<TFixedImage, TMovingImage>::GetNMIValue(const ParametersType &parameters) const
	{
		return static_cast<MeasureType>(m_NMI->GetValue(parameters) * this->m_Sigma);
	}

	template <class TFixedImage, class TMovingImage>
	typename Mplus<TFixedImage, TMovingImage>::MeasureType
	Mplus<TFixedImage, TMovingImage>::GetNCValue(const ParametersType &parameters) const
	{

		return static_cast<MeasureType>(m_NC->GetValue(parameters) * this->m_Yota);
	}

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::GetDerivative(const ParametersType &parameters, DerivativeType &derivative) const
	{
		++m_NumberOfEvaluations;
		// ── Collect raw derivatives and merge ────────────────────────────────
		//
		// Three modes, controlled by m_DerivativeMode:
		//
		// ▸ 0 (default, LBFGS-B-safe) – simple weighted sum using the same
		//   weights as GetValue(), preserving value/derivative consistency
		//   required by quasi-Newton optimizers.
		//
		// ▸ 1 (RSGD only) – normalize each component to unit length so the
		//   user‐supplied weights act as pure *direction ratios*; then rescale
		//   the merged gradient to the weighted average of the original norms.
		//   Not suitable for LBFGS-B (breaks Wolfe line search / Hessian approx).
		//
		// ▸ 2 (LBFGS-B-safe) – "main-metric adaptive scaling".  Pick one metric
		//   as reference, scale all other derivatives so their norms match the
		//   main one, then apply user weights.  GetValue uses the same cached
		//   scale factors for value/derivative consistency.

		constexpr double kMinNorm = 1.0e-12;

		// ---------- per‐component raw derivatives --------------------------------
		DerivativeType a;
		a = parameters;
		if (this->m_AlphaDerivative != 0.0)
			this->GetMADerivative(parameters, a);
		else
			a.Fill(0.0);

		DerivativeType b;
		b = parameters;
		if (this->m_LambdaDerivative != 0.0)
			this->GetNGFDerivative(parameters, b);
		else
			b.Fill(0.0);

		DerivativeType c;
		c = parameters;
		if (this->m_NuDerivative != 0.0)
			this->GetMSEDerivative(parameters, c);
		else
			c.Fill(0.0);

		DerivativeType d;
		d = parameters;
		if (this->m_RhoDerivative != 0.0)
			this->GetGDDerivative(parameters, d);
		else
			d.Fill(0.0);

		DerivativeType e;
		e = parameters;
		if (this->m_YotaDerivative != 0.0 && !this->m_NCDegenerate)
			this->GetNCDerivative(parameters, e);
		else
			e.Fill(0.0);

		DerivativeType f;
		f = parameters;
		if (this->m_LabelKappaDerivative != 0.0 && m_FixedLabelMap && m_MovingLabelMap)
			this->GetKappaDerivative(parameters, f);
		else
			f.Fill(0.0);

		DerivativeType g;
		g = parameters;
		if (this->m_SigmaDerivative != 0.0)
			this->GetNMIDerivative(parameters, g);
		else
			g.Fill(0.0);

		this->m_LastDerivativeStats.clear();
		this->m_LastWeightedDerivativeStats.clear();
		if (this->m_AlphaDerivative != 0.0)
			this->CacheDerivativeStats("MI", a);
		if (this->m_LambdaDerivative != 0.0)
			this->CacheDerivativeStats("NGF", b);
		if (this->m_NuDerivative != 0.0)
			this->CacheDerivativeStats("MSE", c);
		if (this->m_RhoDerivative != 0.0)
			this->CacheDerivativeStats("GD", d);
		if (this->m_YotaDerivative != 0.0 && !this->m_NCDegenerate)
			this->CacheDerivativeStats("NC", e);
		if (this->m_LabelKappaDerivative != 0.0 && m_FixedLabelMap && m_MovingLabelMap)
			this->CacheDerivativeStats("Label", f);
		if (this->m_SigmaDerivative != 0.0)
			this->CacheDerivativeStats("NMI", g);

		if (this->m_DerivativeMode == 1)
		{
			// ── Mode 1: normalize → merge → rescale (RSGD only) ─────────────
			double normA = this->ComputeDerivativeNorm(a);
			if (normA > kMinNorm)
				for (unsigned int i = 0; i < a.size(); ++i) a[i] /= normA;

			double normB = this->ComputeDerivativeNorm(b);
			if (normB > kMinNorm)
				for (unsigned int i = 0; i < b.size(); ++i) b[i] /= normB;

			double normC = this->ComputeDerivativeNorm(c);
			if (normC > kMinNorm)
				for (unsigned int i = 0; i < c.size(); ++i) c[i] /= normC;

			double normD = this->ComputeDerivativeNorm(d);
			if (normD > kMinNorm)
				for (unsigned int i = 0; i < d.size(); ++i) d[i] /= normD;

			double normE = this->ComputeDerivativeNorm(e);
			if (normE > kMinNorm)
				for (unsigned int i = 0; i < e.size(); ++i) e[i] /= normE;

			double normF = this->ComputeDerivativeNorm(f);
			if (normF > kMinNorm)
				for (unsigned int i = 0; i < f.size(); ++i) f[i] /= normF;

			double normG = this->ComputeDerivativeNorm(g);
			if (normG > kMinNorm)
				for (unsigned int i = 0; i < g.size(); ++i) g[i] /= normG;

			const double wA = this->m_AlphaDerivative;
			const double wB = this->m_LambdaDerivative;
			const double wC = this->m_NuDerivative;
			const double wD = this->m_RhoDerivative;
			const double wE = this->m_YotaDerivative;
			const double wF = this->m_LabelKappaDerivative;
			const double wG = this->m_SigmaDerivative;

			derivative = a;
#pragma omp parallel for
			for (long long p = 0; p < static_cast<long long>(derivative.GetSize()); ++p)
			{
				derivative[p] =
					  wA * a[p]
					+ wB * b[p]
					+ wC * c[p]
					+ wD * d[p]
					+ wE * e[p]
					+ wF * f[p]
					+ wG * g[p];
			}

			// rescale to weighted average of original norms
			double contributionScale = 1.0;
			const double wSum = std::abs(wA)+std::abs(wB)+std::abs(wC)+std::abs(wD)+std::abs(wE)+std::abs(wF)+std::abs(wG);
			if (wSum > kMinNorm)
			{
				const double avgNorm = (std::abs(wA)*normA + std::abs(wB)*normB + std::abs(wC)*normC
				                        + std::abs(wD)*normD + std::abs(wE)*normE + std::abs(wF)*normF
				                        + std::abs(wG)*normG) / wSum;
				const double mergedNorm = this->ComputeDerivativeNorm(derivative);
				if (mergedNorm > kMinNorm)
				{
					const double scale = avgNorm / mergedNorm;
					contributionScale = scale;
#pragma omp parallel for
					for (long long p = 0; p < static_cast<long long>(derivative.GetSize()); ++p)
						derivative[p] *= scale;
				}
			}

			// Each displayed component includes normalization, its direction
			// weight, and the common post-merge rescale used by mode 1.
			if (this->m_AlphaDerivative != 0.0)
				this->CacheWeightedDerivativeStats("MI", wA * contributionScale);
			if (this->m_LambdaDerivative != 0.0)
				this->CacheWeightedDerivativeStats("NGF", wB * contributionScale);
			if (this->m_NuDerivative != 0.0)
				this->CacheWeightedDerivativeStats("MSE", wC * contributionScale);
			if (this->m_RhoDerivative != 0.0)
				this->CacheWeightedDerivativeStats("GD", wD * contributionScale);
			if (this->m_YotaDerivative != 0.0 && !this->m_NCDegenerate)
				this->CacheWeightedDerivativeStats("NC", wE * contributionScale);
			if (this->m_LabelKappaDerivative != 0.0 && m_FixedLabelMap && m_MovingLabelMap)
				this->CacheWeightedDerivativeStats("Label", wF * contributionScale);
			if (this->m_SigmaDerivative != 0.0)
				this->CacheWeightedDerivativeStats("NMI", wG * contributionScale);
		}
		else if (this->m_DerivativeMode == 2)
		{
			// ── Mode 2: main-metric adaptive scaling (LBFGS-B safe) ─────────
			// Pick a "main" metric, compute its derivative norm, then scale
			// every other component so its norm matches the main one.  The
			// user-supplied weights then act as pure direction ratios without
			// the user needing to compensate for magnitude differences.
			//
			// Effective derivative:
			//   ∇V = wA·sA·∇V_MI + wB·sB·∇V_NGF + wC·sC·∇V_MSE
			//       + wE·sE·∇V_NC + wF·sF·∇V_Label
			// where sX = mainNorm / normX  (sMain = 1 by definition).
			//
			// The same scale factors are cached and re-used in GetValue()
			// so that  V = wA·sA·V_MI + …  , keeping the value/derivative
			// pair consistent for quasi-Newton line searches.

            if(m_Calibrating){
			const double normA = this->ComputeDerivativeNorm(a);
			const double normB = this->ComputeDerivativeNorm(b);
			const double normC = this->ComputeDerivativeNorm(c);
			const double normD = this->ComputeDerivativeNorm(d);
			const double normE = this->ComputeDerivativeNorm(e);
			const double normF = this->ComputeDerivativeNorm(f);
			const double normG = this->ComputeDerivativeNorm(g);

			// Identify the main metric's norm
			double mainNorm = 0.0;
			switch (this->m_MainMetricIndex)
			{
				case 0:  mainNorm = normA; break;  // MI
				case 1:  mainNorm = normB; break;  // NGF
				case 2:  mainNorm = normC; break;  // MSE
				case 3:  mainNorm = normE; break;  // NC
				case 4:  mainNorm = normF; break;  // Label
				case 5:  mainNorm = normD; break;  // GD
				case 6:  mainNorm = normG; break;  // NMI
				default: mainNorm = normA; break;
			}

			// Compute per-component scale factors
			// If mainNorm is tiny everything is near-zero → leave scales at 1
			if (mainNorm > kMinNorm)
			{
				this->m_ScaleMA    = (normA > kMinNorm) ? mainNorm / normA : 1.0;
				this->m_ScaleNGF   = (normB > kMinNorm) ? mainNorm / normB : 1.0;
				this->m_ScaleMSE   = (normC > kMinNorm) ? mainNorm / normC : 1.0;
				this->m_ScaleGD    = (normD > kMinNorm) ? mainNorm / normD : 1.0;
				this->m_ScaleNC    = (normE > kMinNorm) ? mainNorm / normE : 1.0;
				this->m_ScaleLabel = (normF > kMinNorm) ? mainNorm / normF : 1.0;
				this->m_ScaleNMI   = (normG > kMinNorm) ? mainNorm / normG : 1.0;
			}
			else
			{
				this->m_ScaleMA = this->m_ScaleNGF = this->m_ScaleMSE = 1.0;
				this->m_ScaleGD = this->m_ScaleNC = this->m_ScaleLabel = 1.0;
				this->m_ScaleNMI = 1.0;
			}
            }

			derivative = a;
#pragma omp parallel for
			for (long long p = 0; p < static_cast<long long>(derivative.GetSize()); ++p)
			{
				derivative[p] =
					  this->m_AlphaDerivative      * this->m_ScaleMA    * a[p]
					+ this->m_LambdaDerivative     * this->m_ScaleNGF   * b[p]
					+ this->m_NuDerivative         * this->m_ScaleMSE   * c[p]
					+ this->m_RhoDerivative        * this->m_ScaleGD    * d[p]
					+ this->m_YotaDerivative       * this->m_ScaleNC    * e[p]
					+ this->m_LabelKappaDerivative * this->m_ScaleLabel * f[p]
					+ this->m_SigmaDerivative      * this->m_ScaleNMI   * g[p];
			}

			if (this->m_AlphaDerivative != 0.0)
				this->CacheWeightedDerivativeStats("MI", this->m_AlphaDerivative * this->m_ScaleMA);
			if (this->m_LambdaDerivative != 0.0)
				this->CacheWeightedDerivativeStats("NGF", this->m_LambdaDerivative * this->m_ScaleNGF);
			if (this->m_NuDerivative != 0.0)
				this->CacheWeightedDerivativeStats("MSE", this->m_NuDerivative * this->m_ScaleMSE);
			if (this->m_RhoDerivative != 0.0)
				this->CacheWeightedDerivativeStats("GD", this->m_RhoDerivative * this->m_ScaleGD);
			if (this->m_YotaDerivative != 0.0 && !this->m_NCDegenerate)
				this->CacheWeightedDerivativeStats("NC", this->m_YotaDerivative * this->m_ScaleNC);
			if (this->m_LabelKappaDerivative != 0.0 && m_FixedLabelMap && m_MovingLabelMap)
				this->CacheWeightedDerivativeStats("Label", this->m_LabelKappaDerivative * this->m_ScaleLabel);
			if (this->m_SigmaDerivative != 0.0)
				this->CacheWeightedDerivativeStats("NMI", this->m_SigmaDerivative * this->m_ScaleNMI);
		}
		else
		{
			// ── Mode 0: consistent weighted sum (LBFGS-B, default) ──────────
			// Uses the *derivative* weights, matching GetValue()'s convention:
			//   V = α·V_MI + λ·V_NGF + ν·V_MSE + ρ·V_GD + γ·V_NC + κ·V_Label + σ·V_NMI
			//   ∇V = α·∇V_MI + λ·∇V_NGF + ν·∇V_MSE + ρ·∇V_GD + γ·∇V_NC + κ·∇V_Label + σ·∇V_NMI
			derivative = a;
#pragma omp parallel for
			for (long long p = 0; p < static_cast<long long>(derivative.GetSize()); ++p)
			{
				derivative[p] =
					  this->m_AlphaDerivative      * a[p]
					+ this->m_LambdaDerivative     * b[p]
					+ this->m_NuDerivative         * c[p]
					+ this->m_RhoDerivative        * d[p]
					+ this->m_YotaDerivative       * e[p]
					+ this->m_LabelKappaDerivative * f[p]
					+ this->m_SigmaDerivative      * g[p];
			}

			if (this->m_AlphaDerivative != 0.0)
				this->CacheWeightedDerivativeStats("MI", this->m_AlphaDerivative);
			if (this->m_LambdaDerivative != 0.0)
				this->CacheWeightedDerivativeStats("NGF", this->m_LambdaDerivative);
			if (this->m_NuDerivative != 0.0)
				this->CacheWeightedDerivativeStats("MSE", this->m_NuDerivative);
			if (this->m_RhoDerivative != 0.0)
				this->CacheWeightedDerivativeStats("GD", this->m_RhoDerivative);
			if (this->m_YotaDerivative != 0.0 && !this->m_NCDegenerate)
				this->CacheWeightedDerivativeStats("NC", this->m_YotaDerivative);
			if (this->m_LabelKappaDerivative != 0.0 && m_FixedLabelMap && m_MovingLabelMap)
				this->CacheWeightedDerivativeStats("Label", this->m_LabelKappaDerivative);
			if (this->m_SigmaDerivative != 0.0)
				this->CacheWeightedDerivativeStats("NMI", this->m_SigmaDerivative);
		}
	}

	template<class TFixedImage, class TMovingImage>
	double
	Mplus<TFixedImage,TMovingImage>
	::ComputeDerivativeRange(const DerivativeType & der) const
	{
	  const auto N = der.Size();
	  if(N == 0) return 0.0;
	  double minVal = std::numeric_limits<double>::infinity();
	  double maxVal = -std::numeric_limits<double>::infinity();

	  for(unsigned i = 0; i < N; ++i)
	  {
		const double v = der[i];
		if(v < minVal) minVal = v;
		if(v > maxVal) maxVal = v;
	  }
	  return maxVal - minVal;
	}



	template<class TFixedImage, class TMovingImage>
	double
	Mplus<TFixedImage,TMovingImage>
	::ComputeDerivativeNorm(const DerivativeType & der) const
	{
	  
	double norm = 0.0;
	#pragma omp parallel for reduction(+:norm)
	for (long long i = 0; i < static_cast<long long>(der.size()); ++i) {
		norm += der[i] * der[i];
	}
	return std::sqrt(norm);
}

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::GetMADerivative(const ParametersType &parameters, DerivativeType &derivative) const
	{
		m_MA->GetDerivative(parameters, derivative);
		// Normalization is now handled centrally in GetDerivative().
	}

	// template <class TFixedImage, class TMovingImage>
	// void
	// Mplus<TFixedImage, TMovingImage>::GetCHDerivative(const ParametersType &parameters, DerivativeType &derivative) const
	// {
	// 	m_CH->GetDerivative(parameters, derivative);
	// 	this->NormalizeDerivative(derivative);
	// }

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::GetGDDerivative(const ParametersType &parameters, DerivativeType &derivative) const
	{
		m_GD->GetDerivative(parameters, derivative);
		if (this->m_NormalizeGD)
		{
			const double f = this->m_GDNormalizationFactor;
			for (unsigned int i = 0; i < derivative.size(); ++i)
				derivative[i] *= f;
		}
	}

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::GetNMIDerivative(const ParametersType &parameters, DerivativeType &derivative) const
	{
		m_NMI->GetDerivative(parameters, derivative);
	}

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::GetNCDerivative(const ParametersType &parameters, DerivativeType &derivative) const
	{
		m_NC->GetDerivative(parameters, derivative);
	}
	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::GetNGFDerivative(const ParametersType &parameters, DerivativeType &derivative) const
	{
		m_NGF->GetDerivative(parameters, derivative);
	}

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::GetMSEDerivative(const ParametersType &parameters, DerivativeType &derivative) const
	{
		m_MSE->GetDerivative(parameters, derivative);
		if (this->m_NormalizeMSE)
		{
			const double inv = 1.0 / this->m_MSEIntensityRangeSquared;
			for (unsigned int i = 0; i < derivative.size(); ++i)
				derivative[i] *= inv;
		}
	}

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::GetValueAndDerivative(const ParametersType &parameters, MeasureType &Value, DerivativeType &Derivative) const
	{
		++m_NumberOfEvaluations;
		// Optimized: call each sub-metric's GetValueAndDerivative once instead of
		// calling GetValue and GetDerivative separately (which each iterate samples twice).
		constexpr double kMinNorm = 1.0e-12;
		const unsigned int nParams = parameters.GetSize();

		MeasureType rawValA = 0, rawValB = 0, rawValC = 0, rawValD = 0, rawValE = 0, rawValF = 0, rawValG = 0;
		DerivativeType rawDerA(nParams), rawDerB(nParams), rawDerC(nParams),
		               rawDerD(nParams), rawDerE(nParams), rawDerF(nParams), rawDerG(nParams);
		rawDerA.Fill(0.0); rawDerB.Fill(0.0); rawDerC.Fill(0.0);
		rawDerD.Fill(0.0); rawDerE.Fill(0.0); rawDerF.Fill(0.0); rawDerG.Fill(0.0);
		bool labelValueAlreadyWeighted = false;

		// MA (Mattes MI)
		if (this->m_Alpha != 0.0 && this->m_AlphaDerivative != 0.0)
			m_MA->GetValueAndDerivative(parameters, rawValA, rawDerA);
		else if (this->m_Alpha != 0.0)
			rawValA = m_MA->GetValue(parameters);
		else if (this->m_AlphaDerivative != 0.0)
			m_MA->GetDerivative(parameters, rawDerA);

		// NGF
		if (this->m_Lambda != 0.0 && this->m_LambdaDerivative != 0.0)
			m_NGF->GetValueAndDerivative(parameters, rawValB, rawDerB);
		else if (this->m_Lambda != 0.0)
			rawValB = m_NGF->GetValue(parameters);
		else if (this->m_LambdaDerivative != 0.0)
			m_NGF->GetDerivative(parameters, rawDerB);

		// MSE
		if (this->m_Nu != 0.0 && this->m_NuDerivative != 0.0)
			m_MSE->GetValueAndDerivative(parameters, rawValC, rawDerC);
		else if (this->m_Nu != 0.0)
			rawValC = m_MSE->GetValue(parameters);
		else if (this->m_NuDerivative != 0.0)
			m_MSE->GetDerivative(parameters, rawDerC);
		// Apply MSE normalisation: divide both value and derivative by range^2
		if (this->m_NormalizeMSE)
		{
			const double inv = 1.0 / this->m_MSEIntensityRangeSquared;
			rawValC *= inv;
			for (unsigned int i = 0; i < nParams; ++i)
				rawDerC[i] *= inv;
		}

		// GD (Gradient Difference)
		// NOTE: GradientDifferenceImageToImageMetric does not override
		// GetValueAndDerivative - the base-class default uses threaded sampling
		// with pre-allocated BSpline weight arrays sized for the metric's own
		// thread count.  Calling GetValueAndDerivative can crash if that count
		// differs from the registration thread count.  Use separate GetValue +
		// GetDerivative calls instead (GD::GetDerivative uses finite differences
		// so it already calls GetValue internally and is always safe).
		if (this->m_Rho != 0.0)
			rawValD = m_GD->GetValue(parameters);
		if (this->m_RhoDerivative != 0.0)
			m_GD->GetDerivative(parameters, rawDerD);
		// Apply GD normalisation: divide both value and derivative by overlap
		// voxel count so GD becomes a mean in [0,1] (comparable to MI/NGF/NC).
		if (this->m_NormalizeGD)
		{
			const double f = this->m_GDNormalizationFactor;
			rawValD *= f;
			for (unsigned int i = 0; i < nParams; ++i)
				rawDerD[i] *= f;
		}

		// NC
		if (!this->m_NCDegenerate)
		{
			if (this->m_Yota != 0.0 && this->m_YotaDerivative != 0.0)
				this->GetNCValueAndDerivative(parameters, rawValE, rawDerE);
			else if (this->m_Yota != 0.0)
				rawValE = m_NC->GetValue(parameters);
			else if (this->m_YotaDerivative != 0.0)
				this->GetNCDerivative(parameters, rawDerE);
		}

		// Kappa (label metric)
		if ((this->m_LabelKappa != 0.0 || this->m_LabelKappaDerivative != 0.0)
		    && m_FixedLabelMap && m_MovingLabelMap) {
			if (this->m_LabelKappa != 0.0 && this->m_LabelKappaDerivative != 0.0)
				this->GetKappaValueAndDerivative(parameters, rawValF, rawDerF);
			else if (this->m_LabelKappa != 0.0) {
				rawValF = this->GetKappaValue(parameters);
				labelValueAlreadyWeighted = true;
			}
			else
				this->GetKappaDerivative(parameters, rawDerF);
		}

		// NMI (Normalized Mutual Information).
		// NMIFromMattesMetric provides analytical derivatives (via the Mattes
		// joint PDF and its derivatives), so we can use GetValueAndDerivative
		// directly — no finite differences, no shared-transform perturbation.
		if (this->m_Sigma != 0.0 || this->m_SigmaDerivative != 0.0)
		{
			if (this->m_SigmaDerivative != 0.0)
				m_NMI->GetValueAndDerivative(parameters, rawValG, rawDerG);
			else
				rawValG = m_NMI->GetValue(parameters);
		}

		this->m_LastDerivativeStats.clear();
		this->m_LastWeightedDerivativeStats.clear();
		if (this->m_AlphaDerivative != 0.0)
			this->CacheDerivativeStats("MI", rawDerA);
		if (this->m_LambdaDerivative != 0.0)
			this->CacheDerivativeStats("NGF", rawDerB);
		if (this->m_NuDerivative != 0.0)
			this->CacheDerivativeStats("MSE", rawDerC);
		if (this->m_RhoDerivative != 0.0)
			this->CacheDerivativeStats("GD", rawDerD);
		if (this->m_YotaDerivative != 0.0 && !this->m_NCDegenerate)
			this->CacheDerivativeStats("NC", rawDerE);
		if (this->m_LabelKappaDerivative != 0.0 && m_FixedLabelMap && m_MovingLabelMap)
			this->CacheDerivativeStats("Label", rawDerF);
		if (this->m_SigmaDerivative != 0.0)
			this->CacheDerivativeStats("NMI", rawDerG);

		// ── Cache weighted per-sub-metric contributions ───────────────────
		this->m_LastValMI    = this->m_Alpha  * rawValA;
		this->m_LastValNGF   = this->m_Lambda * rawValB;
		this->m_LastValMSE   = this->m_Nu     * rawValC;
		this->m_LastValGD    = this->m_Rho    * rawValD;
		this->m_LastValNC    = this->m_Yota   * rawValE;
		this->m_LastValLabel = labelValueAlreadyWeighted ? rawValF
		                                                : this->m_LabelKappa * rawValF;
		this->m_LastValNMI   = this->m_Sigma  * rawValG;
		this->m_LastValTotal = this->m_LastValMI + this->m_LastValNGF
		                     + this->m_LastValMSE + this->m_LastValGD
		                     + this->m_LastValNC  + this->m_LastValLabel
		                     + this->m_LastValNMI;

		// ── Combine derivatives and value ────────────────────────────────
		double mode1ContributionScale = 1.0;
		if (this->m_DerivativeMode == 1)
		{
			// Mode 1: normalize + merge + rescale (RSGD only)
			double normA = this->ComputeDerivativeNorm(rawDerA);
			if (normA > kMinNorm) for (unsigned i = 0; i < nParams; ++i) rawDerA[i] /= normA;
			double normB = this->ComputeDerivativeNorm(rawDerB);
			if (normB > kMinNorm) for (unsigned i = 0; i < nParams; ++i) rawDerB[i] /= normB;
			double normC = this->ComputeDerivativeNorm(rawDerC);
			if (normC > kMinNorm) for (unsigned i = 0; i < nParams; ++i) rawDerC[i] /= normC;
			double normD = this->ComputeDerivativeNorm(rawDerD);
			if (normD > kMinNorm) for (unsigned i = 0; i < nParams; ++i) rawDerD[i] /= normD;
			double normE = this->ComputeDerivativeNorm(rawDerE);
			if (normE > kMinNorm) for (unsigned i = 0; i < nParams; ++i) rawDerE[i] /= normE;
			double normF = this->ComputeDerivativeNorm(rawDerF);
			if (normF > kMinNorm) for (unsigned i = 0; i < nParams; ++i) rawDerF[i] /= normF;
			double normG = this->ComputeDerivativeNorm(rawDerG);
			if (normG > kMinNorm) for (unsigned i = 0; i < nParams; ++i) rawDerG[i] /= normG;

			const double wA = this->m_AlphaDerivative;
			const double wB = this->m_LambdaDerivative;
			const double wC = this->m_NuDerivative;
			const double wD = this->m_RhoDerivative;
			const double wE = this->m_YotaDerivative;
			const double wF = this->m_LabelKappaDerivative;
			const double wG = this->m_SigmaDerivative;

			Derivative.SetSize(nParams);
#pragma omp parallel for
			for (long long p = 0; p < static_cast<long long>(nParams); ++p)
				Derivative[p] = wA*rawDerA[p] + wB*rawDerB[p] + wC*rawDerC[p]
				              + wD*rawDerD[p] + wE*rawDerE[p] + wF*rawDerF[p]
				              + wG*rawDerG[p];

			const double wSum = std::abs(wA)+std::abs(wB)+std::abs(wC)+std::abs(wD)+std::abs(wE)+std::abs(wF)+std::abs(wG);
			if (wSum > kMinNorm) {
				const double avgNorm = (std::abs(wA)*normA + std::abs(wB)*normB + std::abs(wC)*normC + std::abs(wD)*normD
				                        + std::abs(wE)*normE + std::abs(wF)*normF + std::abs(wG)*normG) / wSum;
				const double mergedNorm = this->ComputeDerivativeNorm(Derivative);
				if (mergedNorm > kMinNorm) {
					const double scale = avgNorm / mergedNorm;
					mode1ContributionScale = scale;
#pragma omp parallel for
					for (long long p = 0; p < static_cast<long long>(nParams); ++p)
						Derivative[p] *= scale;
				}
			}

				Value = this->m_Alpha * rawValA + this->m_Lambda * rawValB
				      + this->m_Nu * rawValC + this->m_Rho * rawValD
				      + this->m_Yota * rawValE
				      + (labelValueAlreadyWeighted ? rawValF : this->m_LabelKappa * rawValF)
				      + this->m_Sigma * rawValG;
		}
		else if (this->m_DerivativeMode == 2)
		{
			// Mode 2: main-metric adaptive scaling
            if(m_Calibrating){
			const double normA = this->ComputeDerivativeNorm(rawDerA);
			const double normB = this->ComputeDerivativeNorm(rawDerB);
			const double normC = this->ComputeDerivativeNorm(rawDerC);
			const double normD = this->ComputeDerivativeNorm(rawDerD);
			const double normE = this->ComputeDerivativeNorm(rawDerE);
			const double normF = this->ComputeDerivativeNorm(rawDerF);
			const double normG = this->ComputeDerivativeNorm(rawDerG);

			double mainNorm = 0.0;
			switch (this->m_MainMetricIndex) {
				case 0: mainNorm = normA; break;
				case 1: mainNorm = normB; break;
				case 2: mainNorm = normC; break;
				case 3: mainNorm = normE; break;
				case 4: mainNorm = normF; break;
				case 5: mainNorm = normD; break;
				case 6: mainNorm = normG; break;
				default: mainNorm = normA; break;
			}
			if (mainNorm > kMinNorm) {
				this->m_ScaleMA    = (normA > kMinNorm) ? mainNorm / normA : 1.0;
				this->m_ScaleNGF   = (normB > kMinNorm) ? mainNorm / normB : 1.0;
				this->m_ScaleMSE   = (normC > kMinNorm) ? mainNorm / normC : 1.0;
				this->m_ScaleGD    = (normD > kMinNorm) ? mainNorm / normD : 1.0;
				this->m_ScaleNC    = (normE > kMinNorm) ? mainNorm / normE : 1.0;
				this->m_ScaleLabel = (normF > kMinNorm) ? mainNorm / normF : 1.0;
				this->m_ScaleNMI   = (normG > kMinNorm) ? mainNorm / normG : 1.0;
			} else {
				this->m_ScaleMA = this->m_ScaleNGF = this->m_ScaleMSE = 1.0;
				this->m_ScaleGD = this->m_ScaleNC = this->m_ScaleLabel = 1.0;
				this->m_ScaleNMI = 1.0;
			}
            }

			Derivative.SetSize(nParams);
#pragma omp parallel for
			for (long long p = 0; p < static_cast<long long>(nParams); ++p)
				Derivative[p] = this->m_AlphaDerivative  * this->m_ScaleMA    * rawDerA[p]
				              + this->m_LambdaDerivative * this->m_ScaleNGF   * rawDerB[p]
				              + this->m_NuDerivative     * this->m_ScaleMSE   * rawDerC[p]
				              + this->m_RhoDerivative    * this->m_ScaleGD    * rawDerD[p]
				              + this->m_YotaDerivative   * this->m_ScaleNC    * rawDerE[p]
				              + this->m_LabelKappaDerivative * this->m_ScaleLabel * rawDerF[p]
				              + this->m_SigmaDerivative  * this->m_ScaleNMI   * rawDerG[p];

				Value = this->m_ScaleMA  * this->m_Alpha  * rawValA
				      + this->m_ScaleNGF * this->m_Lambda * rawValB
				      + this->m_ScaleMSE * this->m_Nu     * rawValC
				      + this->m_ScaleGD  * this->m_Rho    * rawValD
				      + this->m_ScaleNC  * this->m_Yota   * rawValE
				      + this->m_ScaleLabel
				        * (labelValueAlreadyWeighted ? rawValF : this->m_LabelKappa * rawValF)
				      + this->m_ScaleNMI * this->m_Sigma  * rawValG;
		}
		else
		{
			// Mode 0: consistent weighted sum
			Derivative.SetSize(nParams);
#pragma omp parallel for
			for (long long p = 0; p < static_cast<long long>(nParams); ++p)
				Derivative[p] = this->m_AlphaDerivative  * rawDerA[p]
				              + this->m_LambdaDerivative * rawDerB[p]
				              + this->m_NuDerivative     * rawDerC[p]
				              + this->m_RhoDerivative    * rawDerD[p]
				              + this->m_YotaDerivative   * rawDerE[p]
				              + this->m_LabelKappaDerivative * rawDerF[p]
				              + this->m_SigmaDerivative  * rawDerG[p];

				Value = this->m_Alpha * rawValA + this->m_Lambda * rawValB
				      + this->m_Nu * rawValC + this->m_Rho * rawValD
				      + this->m_Yota * rawValE
				      + (labelValueAlreadyWeighted ? rawValF : this->m_LabelKappa * rawValF)
				      + this->m_Sigma * rawValG;
		}

		// Cache the exact additive derivative component contributed by every
		// active metric.  The raw map above remains available to calibration.
		double factorA = this->m_AlphaDerivative;
		double factorB = this->m_LambdaDerivative;
		double factorC = this->m_NuDerivative;
		double factorD = this->m_RhoDerivative;
		double factorE = this->m_YotaDerivative;
		double factorF = this->m_LabelKappaDerivative;
		double factorG = this->m_SigmaDerivative;
		if (this->m_DerivativeMode == 1) {
			factorA = std::abs(factorA) * mode1ContributionScale;
			factorB = std::abs(factorB) * mode1ContributionScale;
			factorC = std::abs(factorC) * mode1ContributionScale;
			factorD = std::abs(factorD) * mode1ContributionScale;
			factorE = std::abs(factorE) * mode1ContributionScale;
			factorF = std::abs(factorF) * mode1ContributionScale;
			factorG = std::abs(factorG) * mode1ContributionScale;
		} else if (this->m_DerivativeMode == 2) {
			factorA *= this->m_ScaleMA;
			factorB *= this->m_ScaleNGF;
			factorC *= this->m_ScaleMSE;
			factorD *= this->m_ScaleGD;
			factorE *= this->m_ScaleNC;
			factorF *= this->m_ScaleLabel;
			factorG *= this->m_ScaleNMI;
		}
		if (this->m_AlphaDerivative != 0.0)
			this->CacheWeightedDerivativeStats("MI", factorA);
		if (this->m_LambdaDerivative != 0.0)
			this->CacheWeightedDerivativeStats("NGF", factorB);
		if (this->m_NuDerivative != 0.0)
			this->CacheWeightedDerivativeStats("MSE", factorC);
		if (this->m_RhoDerivative != 0.0)
			this->CacheWeightedDerivativeStats("GD", factorD);
		if (this->m_YotaDerivative != 0.0 && !this->m_NCDegenerate)
			this->CacheWeightedDerivativeStats("NC", factorE);
		if (this->m_LabelKappaDerivative != 0.0 && m_FixedLabelMap && m_MovingLabelMap)
			this->CacheWeightedDerivativeStats("Label", factorF);
		if (this->m_SigmaDerivative != 0.0)
			this->CacheWeightedDerivativeStats("NMI", factorG);

		// Mode 2's adaptive factors are part of the effective objective too.
		if (this->m_DerivativeMode == 2) {
			this->m_LastValMI    *= this->m_ScaleMA;
			this->m_LastValNGF   *= this->m_ScaleNGF;
			this->m_LastValMSE   *= this->m_ScaleMSE;
			this->m_LastValGD    *= this->m_ScaleGD;
			this->m_LastValNC    *= this->m_ScaleNC;
			this->m_LastValLabel *= this->m_ScaleLabel;
			this->m_LastValNMI   *= this->m_ScaleNMI;
		}
        this->m_LastValTotal=Value;
        if(m_MetricDiagnosticsEnabled)
        {
            m_MetricDiagnosticParameters=parameters;m_MetricDiagnosticTerms.clear();
            const std::pair<const char*,double> terms[]={{"MI",m_LastValMI},{"NGF",m_LastValNGF},{"MSE",m_LastValMSE},
                {"GD",m_LastValGD},{"NC",m_LastValNC},{"NMI",m_LastValNMI},{"Label",m_LastValLabel}};
            for(const auto & term:terms)
            {
                const auto raw=m_LastDerivativeStats.find(term.first),weighted=m_LastWeightedDerivativeStats.find(term.first);
                AddMetricDiagnostic(term.first,term.second,raw==m_LastDerivativeStats.end()?0:raw->second.norm,
                    weighted==m_LastWeightedDerivativeStats.end()?0:weighted->second.norm);
            }
        }
	}

	template <class TImageType, class TMovingImage>
	void
	Mplus<TImageType, TMovingImage>::
		PrintSelf(std::ostream &os, Indent indent) const
	{
		Superclass::PrintSelf(os, indent);
	}

	// ── Label-map / ROI metric implementations ───────────────────────────────

	template <class TFixedImage, class TMovingImage>
	typename TFixedImage::Pointer
	Mplus<TFixedImage, TMovingImage>::BuildBinaryFromLabel(
	    LabelImageConstPointer                      labelMap,
	    const typename TFixedImage::SizeType      & refSize,
	    const typename TFixedImage::SpacingType   & refSpacing,
	    const typename TFixedImage::PointType     & refOrigin,
	    const typename TFixedImage::DirectionType & refDirection,
	    LabelPixelType                              L) const
	{
	    // Cast label map to float
	    using CastType = itk::CastImageFilter<LabelImageType, TFixedImage>;
	    auto caster = CastType::New();
	    caster->SetInput(labelMap);

	    // Resample onto the reference geometry with nearest-neighbor
	    using ResampleType = itk::ResampleImageFilter<TFixedImage, TFixedImage>;
	    using NNType       = itk::NearestNeighborInterpolateImageFunction<TFixedImage, double>;
	    auto resampler = ResampleType::New();
	    resampler->SetInput(caster->GetOutput());
	    resampler->SetInterpolator(NNType::New());
	    resampler->SetSize(refSize);
	    resampler->SetOutputSpacing(refSpacing);
	    resampler->SetOutputOrigin(refOrigin);
	    resampler->SetOutputDirection(refDirection);
	    resampler->SetDefaultPixelValue(0.0f);

	    // Threshold to binary: 1.0 where pixel is within ±0.5 of L
	    using ThreshType = itk::BinaryThresholdImageFilter<TFixedImage, TFixedImage>;
	    auto thresh = ThreshType::New();
	    thresh->SetInput(resampler->GetOutput());
	    thresh->SetLowerThreshold(static_cast<float>(L) - 0.5f);
	    thresh->SetUpperThreshold(static_cast<float>(L) + 0.5f);
	    thresh->SetInsideValue(1.0f);
	    thresh->SetOutsideValue(0.0f);
	    thresh->Update();

	    typename TFixedImage::Pointer out = thresh->GetOutput();
	    out->DisconnectPipeline();
	    return out;
	}

	template <class TFixedImage, class TMovingImage>
	typename TFixedImage::Pointer
	Mplus<TFixedImage, TMovingImage>::ComputeSignedDist(
	    const typename TFixedImage::Pointer & binaryImage) const
	{
	    using UCImage     = itk::Image<unsigned char, TFixedImage::ImageDimension>;
	    using CastToUC    = itk::CastImageFilter<TFixedImage, UCImage>;
	    using DistFilter  = itk::SignedMaurerDistanceMapImageFilter<UCImage, TFixedImage>;

	    // Guard against an all-zero binary mask. SignedMaurerDistanceMapImageFilter
	    // fills the output with NumericTraits::max() (~3.4e+38) when no foreground
	    // is present, which then squares into ~1e+76 in the metric and freezes the
	    // optimizer. Return a finite, large-but-bounded distance map instead.
	    bool hasForeground = false;
	    {
	        itk::ImageRegionConstIterator<TFixedImage> it(
	            binaryImage, binaryImage->GetLargestPossibleRegion());
	        for (; !it.IsAtEnd(); ++it)
	            if (it.Get() != 0.0f) { hasForeground = true; break; }
	    }
	    if (!hasForeground)
	    {
	        std::cout << "[LabelMetric] WARNING: binary mask is empty after "
	                     "resampling onto the reference geometry — returning a "
	                     "constant distance map (label term contributes nothing "
	                     "for this label). Check that the reference image FOV "
	                     "covers the label."
	                  << std::endl;
	        typename TFixedImage::Pointer out = TFixedImage::New();
	        out->CopyInformation(binaryImage);
	        out->SetRegions(binaryImage->GetLargestPossibleRegion());
	        out->Allocate();
	        // Use the user-configured clamp distance so the residual normalises
	        // to ±1 and produces zero gradient (constant field).
	        const double dmax = std::max(1e-6, m_LabelDistanceMax);
	        out->FillBuffer(static_cast<typename TFixedImage::PixelType>(dmax));
	        return out;
	    }

	    auto castUC = CastToUC::New();
	    castUC->SetInput(binaryImage);

	    if (ComponentCuda("label"))
	    {
#ifdef MPLUS_WITH_CUDA
	        if constexpr (TFixedImage::ImageDimension == 3 && std::is_same_v<typename TFixedImage::PixelType,float>)
	        {
	            // Same contour seeds as SignedMaurerDistanceMapImageFilter; only the
	            // separable EDT runs on the GPU.
	            using ThresholdType = itk::BinaryThresholdImageFilter<UCImage, TFixedImage>;
	            using ContourType   = itk::BinaryContourImageFilter<TFixedImage, TFixedImage>;
	            const auto big = itk::NumericTraits<typename TFixedImage::PixelType>::max();
	            castUC->Update();
	            auto threshold = ThresholdType::New();
	            threshold->SetInput(castUC->GetOutput());
	            threshold->SetLowerThreshold(0);
	            threshold->SetUpperThreshold(0);
	            threshold->SetInsideValue(big);
	            threshold->SetOutsideValue(0);
	            auto contour = ContourType::New();
	            contour->SetInput(threshold->GetOutput());
	            contour->SetForegroundValue(0);
	            contour->SetBackgroundValue(big);
	            contour->SetFullyConnected(true);
	            contour->Update();

	            const auto   region = binaryImage->GetLargestPossibleRegion();
	            const auto   size = region.GetSize();
	            const auto   spacing = binaryImage->GetSpacing();
	            const size_t n = region.GetNumberOfPixels();
	            const typename TFixedImage::PixelType * contourBuffer = contour->GetOutput()->GetBufferPointer();
	            const unsigned char *                   inputBuffer = castUC->GetOutput()->GetBufferPointer();
	            std::vector<unsigned char> seeds(n);
	            for (size_t i = 0; i < n; ++i)
	                seeds[i] = contourBuffer[i] == 0 ? 1 : 0;

	            typename TFixedImage::Pointer out = TFixedImage::New();
	            out->CopyInformation(binaryImage);
	            out->SetRegions(region);
	            out->Allocate();
	            std::string error;
            mplus::cuda::Statistics distanceStatistics;
	            if (mplus::cuda::SeededSquaredDistance(seeds.data(), out->GetBufferPointer(),
	                    int(size[0]), int(size[1]), int(size[2]),
	                    float(spacing[0]), float(spacing[1]), float(spacing[2]), &error, m_CudaOptions, &distanceStatistics))
	            {
                m_CudaDistanceExecution="CUDA distance preprocessing on "+distanceStatistics.deviceName;
	                auto * d = out->GetBufferPointer();
	                for (size_t i = 0; i < n; ++i)
	                {
	                    const auto r = std::sqrt(d[i]);
	                    d[i] = inputBuffer[i] != 0 ? -r : r;
	                }
	                return out;
	            }
            m_CudaDistanceExecution="CPU distance preprocessing (CUDA failed: "+error+")";
	            std::cout << "[LabelMetric] WARNING: CUDA distance map failed (" << error
	                      << "); falling back to CPU" << std::endl;
	        }
            else m_CudaDistanceExecution="CPU distance preprocessing (CUDA supports float3 only)";
#else
	        itkExceptionMacro("UseCUDA requires a build with MPLUS_ENABLE_CUDA=ON");
#endif
	    }

	    auto dist = DistFilter::New();
	    dist->SetInput(castUC->GetOutput());
	    dist->SetSquaredDistance(false);
	    dist->SetUseImageSpacing(true);
	    dist->SetInsideIsPositive(false);   // negative inside, positive outside
	    dist->Update();

	    typename TFixedImage::Pointer out = dist->GetOutput();
	    out->DisconnectPipeline();
	    return out;
	}

	template <class TFixedImage, class TMovingImage>
	typename Mplus<TFixedImage, TMovingImage>::GradientImagePointer
	Mplus<TFixedImage, TMovingImage>::ComputeGradient(
	    const typename TFixedImage::Pointer & image) const
	{
	    using GradFilter = itk::GradientRecursiveGaussianImageFilter<TFixedImage, GradientImageType>;
	    auto grad = GradFilter::New();
	    grad->SetInput(image);
	    grad->SetSigma(1.0);   // mild smoothing; distance maps are already smooth
	    grad->Update();

	    GradientImagePointer out = grad->GetOutput();
	    out->DisconnectPipeline();
	    return out;
	}

	template <class TFixedImage, class TMovingImage>
	bool
	Mplus<TFixedImage, TMovingImage>::LabelSampleInBand(
	    double dFixed, double dMoving) const
	{
	    if (!m_LabelUseNarrowBand) return true;
	    const double w = std::max(0.0, m_LabelNarrowBandWidth);
	    return (std::abs(dFixed) <= w) || (std::abs(dMoving) <= w);
	}

	template <class TFixedImage, class TMovingImage>
	double
	Mplus<TFixedImage, TMovingImage>::LabelClampDistance(double d) const
	{
	    const double dmax = std::max(1e-6, m_LabelDistanceMax);
	    return std::max(-dmax, std::min(dmax, d));
	}

	template <class TFixedImage, class TMovingImage>
	double
	Mplus<TFixedImage, TMovingImage>::LabelLoss(double residualNorm) const
	{
	    if (!m_LabelUseHuber) return residualNorm * residualNorm;

	    const double delta = std::max(1e-8, m_LabelHuberDelta);
	    const double a = std::abs(residualNorm);
	    if (a <= delta) return residualNorm * residualNorm;
	    return 2.0 * delta * a - delta * delta;
	}

	template <class TFixedImage, class TMovingImage>
	double
	Mplus<TFixedImage, TMovingImage>::LabelLossDerivative(double residualNorm) const
	{
	    if (!m_LabelUseHuber) return 2.0 * residualNorm;

	    const double delta = std::max(1e-8, m_LabelHuberDelta);
	    const double a = std::abs(residualNorm);
	    if (a <= delta) return 2.0 * residualNorm;
	    return (residualNorm >= 0.0) ? 2.0 * delta : -2.0 * delta;
	}

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::InitializeLabelMetric()
	{
	    m_FixedDistMaps.clear();
	    m_MovingDistMaps.clear();
	    m_MovingDistGradMaps.clear();
	    m_MovingDistInterps.clear();
	    m_MovingDistGradInterps.clear();
	    m_LabelValues.clear();
	    m_LastDice.clear();

	    if (!m_FixedLabelMap || !m_MovingLabelMap) return;
	    if (m_LabelKappa == 0.0 && m_LabelKappaDerivative == 0.0) return;

	    // Collect unique non-zero labels from each map and count support.  The
	    // metric only evaluates labels present in both maps; one-sided labels
	    // produce invalid/sentinel distance maps and overwhelm the loss.
	    std::map<LabelPixelType, unsigned long long> fixedCounts;
	    std::map<LabelPixelType, unsigned long long> movingCounts;
	    std::set<LabelPixelType> fixedLabels;
	    std::set<LabelPixelType> movingLabels;
	    {
	        itk::ImageRegionConstIterator<LabelImageType> it(
	            m_FixedLabelMap, m_FixedLabelMap->GetLargestPossibleRegion());
	        for (; !it.IsAtEnd(); ++it)
	        {
	            const LabelPixelType v = it.Get();
	            if (v == 0) continue;
	            fixedLabels.insert(v);
	            ++fixedCounts[v];
	        }
	    }
	    {
	        itk::ImageRegionConstIterator<LabelImageType> it(
	            m_MovingLabelMap, m_MovingLabelMap->GetLargestPossibleRegion());
	        for (; !it.IsAtEnd(); ++it)
	        {
	            const LabelPixelType v = it.Get();
	            if (v == 0) continue;
	            movingLabels.insert(v);
	            ++movingCounts[v];
	        }
	    }

	    std::set<LabelPixelType> labelSet;
	    std::set_intersection(
	        fixedLabels.begin(),  fixedLabels.end(),
	        movingLabels.begin(), movingLabels.end(),
	        std::inserter(labelSet, labelSet.begin()));

	    // Report any labels we are dropping so cropping issues are visible.
	    auto reportMissing = [](const std::set<LabelPixelType> & a,
	                            const std::set<LabelPixelType> & b,
	                            const char * sideMissing)
	    {
	        for (auto v : a)
	            if (b.find(v) == b.end())
	                std::cout << "[LabelMetric] WARNING: label "
	                          << static_cast<int>(v)
	                          << " present in " << sideMissing
	                          << " label map only — skipped (no counterpart)."
	                          << std::endl;
	    };
	    reportMissing(fixedLabels,  movingLabels, "fixed");
	    reportMissing(movingLabels, fixedLabels,  "moving");

	    if (labelSet.empty())
	    {
	        std::cout << "[LabelMetric] WARNING: no labels are common to fixed "
	                     "and moving label maps — label term disabled."
	                  << std::endl;
	        return;
	    }

	    // Fixed-image geometry (for fixed distance maps)
	    const auto & fxSize = this->m_FixedImage->GetLargestPossibleRegion().GetSize();
	    const auto & fxSpc  = this->m_FixedImage->GetSpacing();
	    const auto & fxOrg  = this->m_FixedImage->GetOrigin();
	    const auto & fxDir  = this->m_FixedImage->GetDirection();

	    // Moving-image geometry (for moving distance maps, kept in moving space)
	    const auto & mvSize = this->m_MovingImage->GetLargestPossibleRegion().GetSize();
	    const auto & mvSpc  = this->m_MovingImage->GetSpacing();
	    const auto & mvOrg  = this->m_MovingImage->GetOrigin();
	    const auto & mvDir  = this->m_MovingImage->GetDirection();

	    std::cout << "[LabelMetric] Initializing distance maps for "
	              << labelSet.size() << " label(s)..." << std::endl;

	    const bool needLabelDerivatives = (m_LabelKappaDerivative != 0.0);

	    for (auto L : labelSet)
	    {
	        const unsigned long long nFixed =
	            (fixedCounts.count(L) > 0) ? fixedCounts[L] : 0ull;
	        const unsigned long long nMoving =
	            (movingCounts.count(L) > 0) ? movingCounts[L] : 0ull;
	        if (nFixed == 0ull || nMoving == 0ull)
	        {
	            std::cout << "[LabelMetric]   Label " << static_cast<int>(L)
	                      << " skipped (missing in "
	                      << ((nFixed == 0ull) ? "fixed" : "moving")
	                      << " map)." << std::endl;
	            continue;
	        }

	        // Fixed binary + distance map (in fixed image space)
	        auto fixedBin  = this->BuildBinaryFromLabel(
	            m_FixedLabelMap,  fxSize, fxSpc, fxOrg, fxDir, L);
	        m_FixedDistMaps[L] = this->ComputeSignedDist(fixedBin);

	        // Moving binary + distance map (in moving image space)
	        auto movingBin = this->BuildBinaryFromLabel(
	            m_MovingLabelMap, mvSize, mvSpc, mvOrg, mvDir, L);
	        m_MovingDistMaps[L]     = this->ComputeSignedDist(movingBin);

	        // Interpolators for moving distance map and its gradient
	        auto di = DistInterpType::New();
	        di->SetInputImage(m_MovingDistMaps[L]);
	        m_MovingDistInterps[L] = di;

	        if (needLabelDerivatives)
	        {
	            m_MovingDistGradMaps[L] = this->ComputeGradient(m_MovingDistMaps[L]);
	            auto gi = GradInterpType::New();
	            gi->SetInputImage(m_MovingDistGradMaps[L]);
	            m_MovingDistGradInterps[L] = gi;
	        }

	        m_LabelValues.push_back(L);
	        std::cout << "[LabelMetric]   Label " << static_cast<int>(L) << " done." << std::endl;
	    }

	    if (m_LabelValues.empty())
	        std::cout << "[LabelMetric]   No shared non-zero labels found; label metric disabled."
	                  << std::endl;
	}

	template <class TFixedImage, class TMovingImage>
	typename Mplus<TFixedImage, TMovingImage>::MeasureType
	Mplus<TFixedImage, TMovingImage>::GetKappaValue(const ParametersType & parameters) const
	{
        MeasureType raw=0;
        EvaluateLabels(parameters,raw,nullptr);
        return m_LabelKappa*raw;
	}

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::GetKappaDerivative(
	    const ParametersType & parameters, DerivativeType & derivative) const
	{
        MeasureType raw=0;
        EvaluateLabels(parameters,raw,&derivative);
	}

	template <class TFixedImage, class TMovingImage>
	void
	Mplus<TFixedImage, TMovingImage>::GetKappaValueAndDerivative(
	    const ParametersType & parameters, MeasureType & value,
	    DerivativeType & derivative) const
	{
        EvaluateLabels(parameters,value,&derivative);
    }

    template <class TFixedImage, class TMovingImage>
    void Mplus<TFixedImage,TMovingImage>::EvaluateLabels(
        const ParametersType &parameters, MeasureType &value, DerivativeType *output) const
    {
        const unsigned int nParams=parameters.GetSize();
        if(output){output->SetSize(nParams); output->Fill(0.0);}
        value=0;

	    if (m_LabelValues.empty()) return;

	    this->m_Transform->SetParameters(parameters);

	    const unsigned int nLabels    = static_cast<unsigned int>(m_LabelValues.size());
	    const double       flatWeight = 1.0 / static_cast<double>(nLabels);

	    using SizeValueType = itk::SizeValueType;
	    const SizeValueType totalPix = this->m_FixedImage
	        ->GetLargestPossibleRegion().GetNumberOfPixels();
	    const SizeValueType sampleTarget = std::max<SizeValueType>(
	        1, static_cast<SizeValueType>(m_LabelNumberOfSamples));
	    const double distNorm = std::max(1e-6, m_LabelDistanceMax);
	    const double dmax = std::max(1e-6, m_LabelDistanceMax);
	    SizeValueType stride = 1;
	    if (sampleTarget < totalPix) {
	        stride = totalPix / sampleTarget;
	        if (stride < 1) stride = 1;
	    }

	    // One pseudo-random voxel per block of `stride` voxels. A constant stride
	    // aliases with the row length and samples only a few image columns.
	    const auto blockSample = [stride, seed = static_cast<unsigned long long>(this->m_SamplingSeed)](SizeValueType block) {
	        unsigned long long z = (block + 1) * 0x9E3779B97F4A7C15ull + seed;
	        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
	        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
	        z ^= z >> 31;
	        return block * stride + static_cast<SizeValueType>(z % stride);
	    };

	    double totalValue = 0.0;

	    for (auto L : m_LabelValues)
	    {
	        const double kappaV = (m_LabelKappaWeights.count(L) > 0)
	            ? m_LabelKappaWeights.at(L) : flatWeight;
	        const double kappaD = (m_LabelKappaDerivWeights.count(L) > 0)
	            ? m_LabelKappaDerivWeights.at(L) : flatWeight;

	        const auto & fixedDistMap     = m_FixedDistMaps.at(L);
	        const auto & movingDistInterp = m_MovingDistInterps.at(L);
        typename GradInterpType::Pointer gradInterp; if(output) gradInterp=m_MovingDistGradInterps.at(L);

	        double sumSqDiff = 0.0;
	        long long countF = 0, countM = 0, countIntersect = 0;
	        std::vector<double> localDeriv(nParams, 0.0);
	        unsigned int n = 0; SizeValueType pixIdx = 0, block = 0, nextSample = blockSample(0);
	        // Focus ROI: pre-build a fast mask check if boost < 1.0
	        const auto* focusMask = this->GetFixedImageMask();
	        const bool useFocusMask = (focusMask != nullptr);
	        const double boost = m_FocusROISamplingBoost;
	        // When boost < 1: accept outside voxels with probability (1-boost)
	        // using a deterministic modulo pattern (no random state needed).
	        // insideFraction=boost → accept every 1-in-k outside voxels where
	        // k = round(boost / (1-boost)).
	        const unsigned int outsideStride = (useFocusMask && boost < 1.0 - 1e-6 && boost > 1e-6)
	            ? std::max(1u, static_cast<unsigned int>(std::round(boost / (1.0 - boost))))
	            : 1u;
	        unsigned int outsideCount = 0;
	        itk::ImageRegionConstIteratorWithIndex<TFixedImage> it(
	            fixedDistMap, fixedDistMap->GetLargestPossibleRegion());

	        for (it.GoToBegin(); !it.IsAtEnd(); ++it, ++pixIdx)
	        {
	            if (pixIdx != nextSample) continue;
	            nextSample = blockSample(++block);

	            typename TFixedImage::PointType fixedPt;
	            fixedDistMap->TransformIndexToPhysicalPoint(it.GetIndex(), fixedPt);
	            // Focus ROI sampling: always accept inside-mask voxels;
	            // accept outside voxels only every outsideStride steps.
	            if (useFocusMask)
	            {
	                if (focusMask->IsInside(fixedPt))
	                {
	                    // always accept
	                }
	                else
	                {
	                    if (boost >= 1.0 - 1e-6) { continue; }  // hard exclude
	                    if ((++outsideCount % outsideStride) != 0) { continue; }
	                }
	            }
                typename TransformType::OutputPointType movingPt;
                itk::MplusCubicPointSupport pointSupport;bool mappedWithSupport=false;
                if constexpr(TFixedImage::ImageDimension==3 && TMovingImage::ImageDimension==3)if(output)mappedWithSupport=pointSupport.Evaluate(this->m_Transform.GetPointer(),fixedPt,movingPt);
                if(!mappedWithSupport)movingPt=this->m_Transform->TransformPoint(fixedPt);

	            if (!movingDistInterp->IsInsideBuffer(movingPt)) continue;

	            const double dFixedRaw  = static_cast<double>(it.Get());
	            const double dMovingRaw = movingDistInterp->Evaluate(movingPt);
	            if (!std::isfinite(dFixedRaw) || !std::isfinite(dMovingRaw)) continue;
	            if (!this->LabelSampleInBand(dFixedRaw, dMovingRaw)) continue;

	            const double dFixed = this->LabelClampDistance(dFixedRaw);
	            const double dMoving = this->LabelClampDistance(dMovingRaw);
	            const double residualNorm = (dFixed - dMoving) / distNorm;
	            if (!std::isfinite(residualNorm)) continue;

	            // Value accumulation
	            const double loss = this->LabelLoss(residualNorm);
	            if (!std::isfinite(loss)) continue;
	            sumSqDiff += loss;

	            // Derivative accumulation
	            if (output && std::abs(dMovingRaw)<=dmax && kappaD != 0.0 && gradInterp->IsInsideBuffer(movingPt)) {
	                const double dLossdResidualNorm = this->LabelLossDerivative(residualNorm);
	                if (!std::isfinite(dLossdResidualNorm)) continue;
	                const double clampMovingFactor = (std::abs(dMovingRaw) <= dmax) ? 1.0 : 0.0;
	                if (clampMovingFactor == 0.0) continue;

	                const auto gradVec = this->LabelSpatialGradient(L,movingPt);
                    const auto add=[&](unsigned int j,double dot){
                        const double contrib=-(dLossdResidualNorm/distNorm)*clampMovingFactor*dot;
                        if(std::isfinite(contrib))localDeriv[j]+=contrib;
                    };
                    bool localSupport=false;
                    if constexpr(TFixedImage::ImageDimension==3 && TMovingImage::ImageDimension==3){
                        if(mappedWithSupport){pointSupport.Visit([&](unsigned int j,unsigned int component,double weight){
                            double dot=0;for(unsigned int d=0;d<3;++d)dot+=static_cast<double>(gradVec[d])*(d==component?weight:0.0);add(j,dot);
                        });localSupport=true;}
                        if(!localSupport)if(const auto * sparse=dynamic_cast<const itk::SparseTransformJacobian *>(this->m_Transform.GetPointer())){
                            std::vector<itk::SparseTransformJacobian::Column> columns;sparse->SparseJacobian(fixedPt,columns);
                            for(const auto & column:columns){double dot=0;for(unsigned int d=0;d<3;++d)dot+=static_cast<double>(gradVec[d])*column.value[d];add(column.index,dot);}localSupport=true;
                        }
                    }
                    if(!localSupport){
                        TransformJacobianType jac(TFixedImage::ImageDimension,nParams);
                        this->m_Transform->ComputeJacobianWithRespectToParameters(fixedPt,jac);
                        for(unsigned int j=0;j<nParams;++j){double dot=0;for(unsigned int d=0;d<TFixedImage::ImageDimension;++d)dot+=static_cast<double>(gradVec[d])*jac(d,j);add(j,dot);}
                    }
	            }

	            ++n;

	            bool inF = (dFixedRaw  <= 0.0);
	            bool inM = (dMovingRaw <= 0.0);
	            if (inF) ++countF;
	            if (inM) ++countM;
	            if (inF && inM) ++countIntersect;
	        }

	        if (n == 0) continue;

	        totalValue += kappaV * sumSqDiff / static_cast<double>(n);

        // Per-label scale only. Global m_LabelKappaDerivative is applied by
        // the caller (GetValueAndDerivative), matching every other sub-metric.
        const double scaleD = kappaD / static_cast<double>(n);
        if(output){
        #pragma omp parallel for
        for (long long j = 0; j < static_cast<long long>(nParams); ++j)
            (*output)[j] += scaleD * localDeriv[j];
        }

        double dice = 0.0;
        if (countF + countM > 0)
            dice = 2.0 * countIntersect / static_cast<double>(countF + countM);
        m_LastDice[L] = dice;
    }

	    // Return unweighted value; caller applies the global label weight.
	    value = static_cast<MeasureType>(totalValue);
	}

} // end namespace itk

#endif
