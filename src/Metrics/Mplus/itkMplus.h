/*=========================================================================
Eta is defined as the Habe rdefinition of NGF, different by the itk implemntation (downloaded and add).
 *=========================================================================*/
#ifndef __itkMplus_h
#define __itkMplus_h

#include "itkImageToImageMetric.h"
#include "itkSparseTransformJacobian.h"
#include "itkMplusAnatomicalSampling.h"
#include "itkMattesMutualInformationImageToImageMetric.h"
#include "itkMplusMattesMetric.h"
#include "NGFNoiseEstimate.h"
#include "../NGF/NGFImageMetric/NGFImageToImageMetric/Code/itkNormalizedGradientFieldImageToImageMetric.h"
#include "itkLinearInterpolateImageFunction.h"
#include "itkVectorLinearInterpolateImageFunction.h"
#include "itkMeanSquaresImageToImageMetric.h"
#include "itkMplusMeanSquaresImageToImageMetric.h"
#include "itkMutualInformationHistogramImageToImageMetric.h"
#include "itkNormalizedCorrelationImageToImageMetric.h"
#include "itkGradientDifferenceImageToImageMetric.h"
#include "mplus/DerivativeComposition.h"
#include "itkNMIFromMattes.h"
#include <map>
#include <array>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace itk
{
template <class TFixedImage, class TMovingImage>
class ITK_EXPORT Mplus:
public ImageToImageMetric<TFixedImage, TMovingImage>
{
public:

	/** Standard class typedefs. */
	typedef Mplus     Self;
	typedef ImageToImageMetric<TFixedImage, TMovingImage> Superclass;
	typedef SmartPointer<Self>                            Pointer;
	typedef SmartPointer<const Self>                      ConstPointer;



	/** Method for creation through the object factory. */
	itkNewMacro(Self);

	/** Run-time type information (and related methods). */
	itkTypeMacro(Mplus,
			ImageToImageMetric);

	itkGetMacro( Lambda, double);
	itkSetMacro( Lambda, double);
	
	itkGetMacro( LambdaDerivative, double);
	itkSetMacro( LambdaDerivative, double);

	itkGetMacro( BinNumbers, int);
	itkSetMacro( BinNumbers, int);

	itkGetMacro( MANumberOfSamples, unsigned int);
	itkSetMacro( MANumberOfSamples, unsigned int);
	
	itkGetMacro( MSENumberOfSamples, unsigned int);
	itkSetMacro( MSENumberOfSamples, unsigned int);



	itkGetMacro( UseCachingOfBSplineWeights, bool);
	itkSetMacro( UseCachingOfBSplineWeights, bool);

	itkGetMacro( UseExplicitPDFDerivatives, bool);
	itkSetMacro( UseExplicitPDFDerivatives, bool);

	void SetUseMattesV4(bool value) { m_MA->SetUseV4(value); }
	bool GetUseMattesV4() const { return m_MA->GetUseV4(); }

	/** Derivative merge mode:
	 *   0 = consistent weighted sum (safe for LBFGS-B, default)
	 *   1 = normalize + rescale   (RSGD only)
	 *   2 = main-metric adaptive scaling (LBFGS-B safe) */
	itkGetMacro( DerivativeMode, int);
	itkSetMacro( DerivativeMode, int);
    void SetDerivativeMode(mplus::DerivativeComposition mode) { this->SetDerivativeMode(static_cast<int>(mode)); }
    mplus::DerivativeComposition GetDerivativeComposition() const { return static_cast<mplus::DerivativeComposition>(m_DerivativeMode); }

	/** Backward-compatible wrapper – true → mode 1, false → mode 0 */
	void SetNormalizeDerivatives(bool v) { m_DerivativeMode = v ? 1 : 0; }
	bool GetNormalizeDerivatives() const { return m_DerivativeMode == 1; }

	/** Index of the "main" metric for mode 2:
	 *   0 = MI (default), 1 = NGF, 2 = MSE, 3 = NC, 4 = Label, 5 = GD, 6 = NMI */
	itkGetMacro( MainMetricIndex, int);
	itkSetMacro( MainMetricIndex, int);	
	
	itkGetMacro( NGFNumberOfSamples, unsigned int);
	itkSetMacro( NGFNumberOfSamples, unsigned int);

	itkSetMacro( NCNumberOfSamples, unsigned int);
	itkGetMacro( NCNumberOfSamples, unsigned int);

	itkSetMacro( GDNumberOfSamples, unsigned int);
	itkGetMacro( GDNumberOfSamples, unsigned int);

	itkSetMacro( NMINumberOfSamples, unsigned int);
	itkGetMacro( NMINumberOfSamples, unsigned int);

	itkSetMacro( NMIBinNumbers, int);
	itkGetMacro( NMIBinNumbers, int);

	// ── Cached per-sub-metric values from last evaluation (weighted contributions) ─
	itkGetMacro( LastValMI,    double);
	itkGetMacro( LastValNGF,   double);
	itkGetMacro( LastValMSE,   double);
	itkGetMacro( LastValNC,    double);
	itkGetMacro( LastValGD,    double);
	itkGetMacro( LastValNMI,   double);
	itkGetMacro( LastValLabel, double);
	itkGetMacro( LastValTotal, double);

	struct DerivativeStatsType
	{
		double mean;
		double meanAbs;
		double minimum;
		double maximum;
		double range;
		double minimumAbs;
		double maximumAbs;
		double absRange;
		double stddev;
		double norm;
	};
	typedef std::map<std::string, DerivativeStatsType> DerivativeStatsMapType;
	/** Raw, intrinsic sub-metric derivative statistics.  Kept unweighted for
	 *  calibration, where unit-scale metric magnitudes are required. */
	const DerivativeStatsMapType & GetLastDerivativeStats() const { return m_LastDerivativeStats; }
	/** Effective per-metric vectors after the same weighting/scaling used by
	 *  the derivative merge.  These are the optimizer-attention diagnostics. */
	const DerivativeStatsMapType & GetLastWeightedDerivativeStats() const { return m_LastWeightedDerivativeStats; }
	std::string GetLastDerivativeStatsString() const;

	itkGetMacro( FixedEta, double);
	itkSetMacro( FixedEta, double);

	itkGetMacro( MovingEta, double);
	itkSetMacro( MovingEta, double);


	itkGetMacro( AutoEstimateEta, bool );
	itkSetMacro( AutoEstimateEta, bool );
	itkSetMacro( UniformForegroundEta, bool );
	itkGetConstMacro( UniformForegroundEta, bool );
  auto GetNGFMetricForDiagnostics() const { return m_NGF; }
	const mplus::NGFNoiseEstimate & GetFixedNoiseEstimate() const { return m_FixedNoiseEstimate; }
	const mplus::NGFNoiseEstimate & GetMovingNoiseEstimate() const { return m_MovingNoiseEstimate; }

	itkGetMacro( NumberOfThreads, unsigned int);
	itkSetMacro( NumberOfThreads, unsigned int);

	itkGetMacro( SamplingSeed, unsigned int);
	itkSetMacro( SamplingSeed, unsigned int);
	
	
	itkGetMacro( Evaluator, char);
	itkSetMacro( Evaluator, char);
	
	itkGetMacro( Alpha, double);
	itkSetMacro( Alpha, double);
	
	itkGetMacro( AlphaDerivative, double);
	itkSetMacro( AlphaDerivative, double);
	
	itkGetMacro( Nu, double);
	itkSetMacro( Nu, double);
	
	itkGetMacro( NuDerivative, double);
	itkSetMacro( NuDerivative, double);

	/** When true, the raw MSE value is divided by (intensity_range)^2 before
	 *  applying the Nu weight.  This normalises MSE to [0,1] so it stays
	 *  comparable in magnitude to MI / NGF / NC.  Intensity range is taken
	 *  from the fixed image min/max.  Default: false. */
	itkGetMacro( NormalizeMSE, bool);
	itkSetMacro( NormalizeMSE, bool);
	itkBooleanMacro( NormalizeMSE);

	/** When true, the raw GD value/derivative is divided by the number of
	 *  voxels in the overlap region before applying the Rho weight.  GD is a
	 *  sum of per-voxel terms in [0,1], so the raw value scales with overlap
	 *  size and is typically orders of magnitude larger than MI/NGF/NC.
	 *  Normalising turns it into a mean in [0,1] so Rho is portable across
	 *  sample/overlap sizes and comparable to the other sub-metrics.
	 *  Default: false. */
	itkGetMacro( NormalizeGD, bool);
	itkSetMacro( NormalizeGD, bool);
	itkBooleanMacro( NormalizeGD);

	itkGetMacro( Yota, double);
	itkSetMacro( Yota, double);

	itkGetMacro( YotaDerivative, double);
	itkSetMacro( YotaDerivative, double);

	itkGetMacro( ComputeOverlap, bool );
	itkSetMacro( ComputeOverlap, bool );

	itkGetMacro( OverlapPadding, unsigned int);
	itkSetMacro( OverlapPadding, unsigned int);
	itkGetMacro( OverlapPaddingMM, double);
	itkSetMacro( OverlapPaddingMM, double);

	/** Fraction of spatial samples drawn from *inside* the focus ROI mask
	 *  when --focusroi is used.
	 *  1.0 = restrict entirely to mask (original hard-mask behavior).
	 *  0.0 = no bias (uniform sampling, mask ignored for sampling).
	 *  0 < boost < 1 = boost*N samples inside + (1-boost)*N outside.
	 *  Default: 0.8 */
	itkGetMacro( FocusROISamplingBoost, double);
	itkSetMacro( FocusROISamplingBoost, double);

	/** Fixed-image sampler of the Mattes-based terms (MI, NMI) when no fixed mask is set.
	 *  0 = random (ITK default), 1 = stratified (one jittered sample per lattice cell),
	 *  2 = gradient (SamplerGradientFraction of the samples drawn proportional to |grad F|,
	 *  the rest uniform). Samples are drawn once per Initialize from the sampling seed. */
	/** Objective evaluations (GetValue, GetDerivative or GetValueAndDerivative) since Initialize. */
	SizeValueType GetNumberOfEvaluations() const { return m_NumberOfEvaluations; }

	itkGetMacro( FixedSampler, int);
	itkSetMacro( FixedSampler, int);
	itkGetMacro( SamplerGradientFraction, double);
	itkSetMacro( SamplerGradientFraction, double);
    itkSetMacro(SamplerBoundaryFraction,double);
    itkSetMacro(SamplerResidualFraction,double);
    itkSetMacro(SamplerMemoryLimit,std::size_t);
    const std::string & GetFixedSamplingDescription() const {return m_FixedSamplingDescription;}


	/** Compute label distance maps on the GPU (requires MPLUS_WITH_CUDA). */
	itkGetMacro( UseCUDA, bool);
	itkSetMacro( UseCUDA, bool);
    void SetCudaExecutionOptions(bool automatic, mplus::cuda::Options options)
    { m_CudaAutomatic=automatic; m_CudaOptions=options; }
    // Optional snapshot of the last joint value/gradient evaluation. No extra
    // metric evaluations and no optimizer observer side effects.
    using MetricDiagnostics=std::map<std::string,std::array<double,3>>;
    auto GetNormalizedCorrelationMetric() const {return m_NC.GetPointer();}
    const auto & GetMovingDistanceImage(short label) const {return m_MovingDistMaps.at(label);}
    const std::map<std::string,typename Superclass::DerivativeType> & GetComponentDiagnosticGradients() const {return m_ComponentDiagnosticGradients;}
    void SetMetricDiagnostics(bool enabled) { m_MetricDiagnosticsEnabled=enabled; }
    bool GetMetricDiagnostics() const { return m_MetricDiagnosticsEnabled; }
    const MetricDiagnostics& GetMetricDiagnosticTerms() const { return m_MetricDiagnosticTerms; }
    const typename Superclass::ParametersType& GetMetricDiagnosticParameters() const { return m_MetricDiagnosticParameters; }
    void AddMetricDiagnostic(const std::string& name,double value,double rawNorm,double effectiveNorm) const
    { if(m_MetricDiagnosticsEnabled)m_MetricDiagnosticTerms[name]={{value,rawNorm,effectiveNorm}}; }
    void SetHybridExecution(bool enabled,const std::map<std::string,std::string>& backends)
    { m_CudaHybrid=enabled;m_ComponentBackends=backends; }
    bool ComponentCuda(const std::string& name) const
    {
        const auto it=m_ComponentBackends.find(name);
        if(m_CudaHybrid && it!=m_ComponentBackends.end()) return it->second=="cuda";
        if(m_CudaHybrid) return name=="mse"; // explicit mixed mode, conservative other terms
        return m_UseCUDA;
    }
    bool ComponentAutomatic() const { return m_CudaAutomatic || m_CudaHybrid; }
    mplus::cuda::Statistics GetCudaStatistics() const
    {
        mplus::cuda::Statistics total;
        const auto add=[&](const mplus::cuda::Statistics & s) {
            if(s.device<0)return;
            if(total.device<0) { total.computeMajor=s.computeMajor;total.computeMinor=s.computeMinor;
              total.totalDeviceBytes=s.totalDeviceBytes;total.freeDeviceBytesAtInitialization=s.freeDeviceBytesAtInitialization;
              total.runtimeVersion=s.runtimeVersion;total.driverVersion=s.driverVersion; }
            total.device=s.device;total.deviceName=s.deviceName;
            total.peakOwnedBytes+=s.peakOwnedBytes;total.uploadedBytes+=s.uploadedBytes;total.downloadedBytes+=s.downloadedBytes;
            total.allocations+=s.allocations;total.evaluations+=s.evaluations;
            total.uploadMS+=s.uploadMS;total.computeMS+=s.computeMS;total.downloadMS+=s.downloadMS;
        };
        if(m_Nu!=0 || m_NuDerivative!=0)add(m_MSE->CudaStatistics());
        if(m_Alpha!=0 || m_AlphaDerivative!=0)add(m_MA->CudaStatistics());
        if(m_Sigma!=0 || m_SigmaDerivative!=0)add(m_NMI->CudaStatistics());
        if(m_Lambda!=0 || m_LambdaDerivative!=0)add(m_NGF->CudaStatistics());
        return total;
    }
    std::string GetExecutionDescription() const
    {
        std::string result;
        if(m_Nu!=0 || m_NuDerivative!=0) result=m_MSE->ExecutionDescription();
        const auto add=[&](const char * term) { if(!result.empty()) result+="; "; result+=term; };
        if(m_Alpha!=0 || m_AlphaDerivative!=0) add(m_MA->ExecutionDescription().c_str());
        if(m_Lambda!=0 || m_LambdaDerivative!=0) add(m_NGF->ExecutionDescription().c_str());
        if(m_Sigma!=0 || m_SigmaDerivative!=0) add(m_NMI->ExecutionDescription().c_str());
        if(m_Rho!=0 || m_RhoDerivative!=0) add(ComponentCuda("gd")?"CPU GD (CUDA unsupported)":"CPU GD");
        if(m_Yota!=0 || m_YotaDerivative!=0) add(ComponentCuda("nc")?"CPU NC (CUDA unsupported)":"CPU NC");
        if(m_LabelKappa!=0 || m_LabelKappaDerivative!=0) add(("CPU label metric; "+m_CudaDistanceExecution).c_str());
        return result;
    }

	/** Signed Euclidean distance transform: negative inside label, positive outside. */
	typename TFixedImage::Pointer
	ComputeSignedDist(const typename TFixedImage::Pointer & binaryImage) const;

	/** Forward an intensity threshold to all active sub-metrics during Initialize(). */
	void SetFixedImageThreshold(double t) { m_FixedImageThreshold = t; m_UseFixedImageThreshold = true; }
	double GetFixedImageThreshold() const { return m_FixedImageThreshold; }
	bool GetUseFixedImageThreshold() const { return m_UseFixedImageThreshold; }

	itkGetMacro( Rho, double);
	itkSetMacro( Rho, double);

	itkGetMacro( RhoDerivative, double);
	itkSetMacro( RhoDerivative, double);

	itkGetMacro( Sigma, double);
	itkSetMacro( Sigma, double);

	itkGetMacro( SigmaDerivative, double);
	itkSetMacro( SigmaDerivative, double);

	
	void SetNGFSpacing(const typename TFixedImage::SpacingType& spacing) { m_NGFSpacing = spacing; }
	typename TFixedImage::SpacingType GetNGFSpacing() const { return m_NGFSpacing; }

	/** When true, the NGF of the moving image is precomputed once and
	 *  its vector field is resampled each iteration instead of recomputing
	 *  the gradient from the resampled scalar image.  Faster but approximate
	 *  (ignores transform-Jacobian rotation of gradient vectors). */
	itkGetMacro( NGFPrecomputeGradient, bool);
	itkSetMacro( NGFPrecomputeGradient, bool);
	itkBooleanMacro( NGFPrecomputeGradient);
	/** Use the serial reference NGF adjoint accumulation (validation/fallback). */
	itkGetMacro( NGFReferenceAdjoint, bool);
	itkSetMacro( NGFReferenceAdjoint, bool);
	/** Cached B-spline evaluation on the NGF grid (default on; off = ITK resampler). */
	itkGetMacro( NGFUseBSplineGridCache, bool);
	itkSetMacro( NGFUseBSplineGridCache, bool);

	// ── Label-map / ROI metric (kappa term) ──────────────────────────────────
	/** Integer label pixel type.  Short accommodates up to 32767 structures. */
	typedef short                                                        LabelPixelType;
	typedef itk::Image<LabelPixelType, TFixedImage::ImageDimension>      LabelImageType;
	typedef typename LabelImageType::ConstPointer                        LabelImageConstPointer;

	/** Gradient image type used internally for distance-map gradients. */
	typedef itk::CovariantVector<float, TFixedImage::ImageDimension>     GradientPixelType;
	typedef itk::Image<GradientPixelType, TFixedImage::ImageDimension>   GradientImageType;
	typedef typename GradientImageType::Pointer                          GradientImagePointer;

	/** Per-label kappa weight map: key = label integer value, value = weight. */
	typedef std::map<LabelPixelType, double>                             LabelWeightMapType;

	void SetFixedLabelMap(LabelImageConstPointer img)  { m_FixedLabelMap  = img; }
	void SetMovingLabelMap(LabelImageConstPointer img) { m_MovingLabelMap = img; }
	LabelImageConstPointer GetFixedLabelMap()  const   { return m_FixedLabelMap;  }
	LabelImageConstPointer GetMovingLabelMap() const   { return m_MovingLabelMap; }

	/** Global kappa weight – the distance-map MSE is multiplied by this.
	 *  Set to 0 (default) to disable the label metric entirely. */
	itkSetMacro(LabelKappa, double);
	itkGetMacro(LabelKappa, double);
	itkSetMacro(LabelKappaDerivative, double);
	itkGetMacro(LabelKappaDerivative, double);

	/** Per-label overrides.  Each label value maps to a weight ∈ [0,1].
	 *  Labels absent from the map receive a flat weight of 1/nLabels. */
	void SetLabelKappaWeights(const LabelWeightMapType & w)          { m_LabelKappaWeights      = w; }
	void SetLabelKappaDerivativeWeights(const LabelWeightMapType & w){ m_LabelKappaDerivWeights  = w; }
	const LabelWeightMapType & GetLabelKappaWeights()          const  { return m_LabelKappaWeights; }
	const LabelWeightMapType & GetLabelKappaDerivativeWeights() const { return m_LabelKappaDerivWeights; }

		itkSetMacro(LabelNumberOfSamples, unsigned int);
		itkGetMacro(LabelNumberOfSamples, unsigned int);

		/** Clamp signed distances to [-LabelDistanceMax, LabelDistanceMax] before
		 *  evaluating the label loss. Units are millimetres when spacing is in mm. */
		itkSetMacro(LabelDistanceMax, double);
		itkGetMacro(LabelDistanceMax, double);

		/** Optional narrow-band mode: only voxels close to either boundary contribute. */
		itkSetMacro(LabelUseNarrowBand, bool);
		itkGetMacro(LabelUseNarrowBand, bool);
		itkBooleanMacro(LabelUseNarrowBand);
		itkSetMacro(LabelNarrowBandWidth, double);
		itkGetMacro(LabelNarrowBandWidth, double);

		/** Optional robust Huber loss on normalized residuals. */
		itkSetMacro(LabelUseHuber, bool);
		itkGetMacro(LabelUseHuber, bool);
		itkBooleanMacro(LabelUseHuber);
		itkSetMacro(LabelHuberDelta, double);
		itkGetMacro(LabelHuberDelta, double);

	/** Read-only access to the per-label Dice coefficients stored after
	 *  the most recent GetKappaValue() call. Key = label value, value ∈ [0,1]. */
	const std::map<LabelPixelType, double> & GetLastDice() const { return m_LastDice; }








	/** Types inherited from Superclass. */
	typedef typename Superclass::TransformType                TransformType;
	typedef typename Superclass::TransformPointer             TransformPointer;
	typedef typename Superclass::TransformJacobianType        TransformJacobianType;
	typedef typename Superclass::InterpolatorType             InterpolatorType;
	typedef typename Superclass::MeasureType                  MeasureType;
	typedef typename Superclass::DerivativeType               DerivativeType;
	typedef typename Superclass::ParametersType               ParametersType;
	typedef typename Superclass::FixedImageType               FixedImageType;
	typedef typename Superclass::MovingImageType              MovingImageType;
	typedef typename Superclass::MovingImagePointType         MovingImagePointType;
	typedef typename Superclass::FixedImageConstPointer       FixedImageConstPointer;
	typedef typename Superclass::MovingImageConstPointer      MovingImageConstPointer;
	typedef typename Superclass::CoordinateRepresentationType CoordinateRepresentationType;
	typedef typename Superclass::FixedImageSampleContainer    FixedImageSampleContainer;
	typedef typename Superclass::ImageDerivativesType         ImageDerivativesType;
	typedef typename Superclass::WeightsValueType             WeightsValueType;
	typedef typename Superclass::IndexValueType               IndexValueType;



	// Needed for evaluation of Jacobian.
	typedef typename Superclass::FixedImagePointType FixedImagePointType;

	/** The moving image dimension. */
	itkStaticConstMacro(MovingImageDimension, unsigned int,
			MovingImageType::ImageDimension);

	typedef typename    TFixedImage::RegionType      RegionType;
	typedef typename    TFixedImage::SizeType        SizeType;
	typedef typename    TFixedImage::IndexType       IndexType;


	virtual void Initialize(void);
	void print() const;
	MeasureType GetValue(const ParametersType & parameters) const;
	MeasureType GetNGFValue(const ParametersType & parameters) const;
	MeasureType GetMAValue(const ParametersType & parameters) const;
	MeasureType GetMSEValue(const ParametersType & parameters) const;
	MeasureType GetNCValue(const ParametersType & parameters) const;
	MeasureType GetGDValue(const ParametersType & parameters) const;
	MeasureType GetNMIValue(const ParametersType & parameters) const;
    void EvaluateLabels(const ParametersType&, MeasureType&, DerivativeType*) const;
    bool m_Calibrating=false;
	MeasureType GetKappaValue(const ParametersType & parameters) const;
	void        GetKappaDerivative(const ParametersType & parameters,
	                               DerivativeType & derivative) const;
	void        GetKappaValueAndDerivative(const ParametersType & parameters,
	                               MeasureType & value,
	                               DerivativeType & derivative) const;

	/** Get the derivatives of the match measure. */
	void GetDerivative(const ParametersType & parameters,
			DerivativeType & Derivative) const;
	void GetMADerivative(const ParametersType & parameters,
			DerivativeType & Derivative) const;
	void GetNGFDerivative(const ParametersType & parameters,
			DerivativeType & Derivative) const;
	void GetMSEDerivative(const ParametersType & parameters,
			DerivativeType & Derivative) const;
	virtual void GetNCDerivative(const ParametersType & parameters, DerivativeType & Derivative) const;
	void GetGDDerivative(const ParametersType & parameters, DerivativeType & Derivative) const;
    virtual void GetNCValueAndDerivative(const ParametersType & p,MeasureType & v,DerivativeType & g) const {m_NC->GetValueAndDerivative(p,v,g);}
    virtual itk::CovariantVector<double,TFixedImage::ImageDimension> LabelSpatialGradient(LabelPixelType label,const typename Superclass::OutputPointType & point) const {auto g=m_MovingDistGradInterps.at(label)->Evaluate(point);itk::CovariantVector<double,TFixedImage::ImageDimension> out;for(unsigned i=0;i<TFixedImage::ImageDimension;++i)out[i]=g[i];return out;}
	void GetNMIDerivative(const ParametersType & parameters, DerivativeType & Derivative) const;
			


	void NormalizeDerivative(DerivativeType & Derivative) const;
	/**  Get the value and derivatives for single valued optimizers. */
	void GetValueAndDerivative(const ParametersType & parameters,MeasureType & Value,DerivativeType & Derivative) const;

	//void SetRegularizationTerm(double s);
	void NormalizeComponents(DerivativeType & derivative) const
	{
			double norm = 0.0;
	#pragma omp parallel for reduction(+:norm)
	for (long long i = 0; i < static_cast<long long>(derivative.size()); ++i) {
		norm += derivative[i] * derivative[i];
	}
	norm = std::sqrt(norm);

	// Check if norm is large enough to avoid division by zero
	if (norm > 1.0e-10) {
		#pragma omp parallel for
		for (long long i = 0; i < static_cast<long long>(derivative.size()); ++i) {
			derivative[i] /= norm;
		}
	}
	}

	void RescaleComponents(DerivativeType & derivative)
	{
			{

double minVal = *std::min_element(derivative.begin(), derivative.end());
double maxVal = *std::max_element(derivative.begin(), derivative.end());
// Check if maxVal and minVal are not equal to avoid division by zero
if (maxVal != minVal)
{
	#pragma omp parallel for
	for (long long i = 0; i < static_cast<long long>(derivative.size()); ++i)
	{
		derivative[i] = 2 * (derivative[i] - minVal) / (maxVal - minVal) - 1;
	}
}
		}
	}

protected:
	int m_BinNumbers;
	unsigned int m_MANumberOfSamples;
	unsigned int m_NGFNumberOfSamples;
	unsigned int m_MSENumberOfSamples;
	unsigned int m_NCNumberOfSamples;
	unsigned int m_GDNumberOfSamples;
	unsigned int m_NMINumberOfSamples;
	int m_NMIBinNumbers;
	double m_Rho;
	double m_RhoDerivative;
	double m_Sigma;
	double m_SigmaDerivative;
	double m_FixedEta;
	double m_MovingEta;
	double m_Lambda;
	double m_LambdaDerivative;
	double m_Yota;
	double m_YotaDerivative;

	unsigned int m_NumberOfThreads;
	char m_Evaluator;
	double m_Alpha;
	double m_AlphaDerivative;
	double m_Nu;
	double m_NuDerivative;
	bool m_UseCachingOfBSplineWeights;
	bool m_UseExplicitPDFDerivatives;
	bool m_NormalizeMSE;              // divide raw MSE by intensity-range^2 before Nu weighting
	double m_MSEIntensityRangeSquared; // cached (range^2), computed once in Initialize()
	bool m_NormalizeGD;               // divide raw GD by overlap-voxel-count before Rho weighting
	double m_GDNormalizationFactor;   // cached 1/N_overlap_voxels, computed in Initialize()
	int  m_DerivativeMode;     // 0=consistent, 1=normalized, 2=main-metric
	int  m_MainMetricIndex;    // 0=MI,1=NGF,2=MSE,3=NC,4=Label,5=GD,6=NMI
	bool   m_AutoEstimateEta;
	bool   m_UniformForegroundEta = false;
	mplus::NGFNoiseEstimate m_FixedNoiseEstimate;
	mplus::NGFNoiseEstimate m_MovingNoiseEstimate;
	bool m_ComputeOverlap;
	bool m_NGFPrecomputeGradient;
	bool m_NGFReferenceAdjoint;
	bool m_NGFUseBSplineGridCache;
	unsigned int m_SamplingSeed;
	unsigned int m_OverlapPadding;
	double       m_OverlapPaddingMM;	double       m_FocusROISamplingBoost;	double m_FixedImageThreshold;
	int          m_FixedSampler;
	mutable SizeValueType m_NumberOfEvaluations;
	double       m_SamplerGradientFraction;
    double m_SamplerBoundaryFraction=0,m_SamplerResidualFraction=0;
    std::size_t m_SamplerMemoryLimit=256*1024*1024;
    std::map<unsigned,std::vector<typename TFixedImage::IndexType>> m_AnatomicalIndexCache;
    std::string m_FixedSamplingDescription;

	bool         m_UseCUDA;
    bool m_CudaAutomatic=false;
    bool m_MetricDiagnosticsEnabled=false;
    mutable MetricDiagnostics m_MetricDiagnosticTerms;
    mutable std::map<std::string,DerivativeType> m_ComponentDiagnosticGradients;
    mutable ParametersType m_MetricDiagnosticParameters;
    bool m_CudaHybrid=false;
    std::map<std::string,std::string> m_ComponentBackends;
    mplus::cuda::Options m_CudaOptions;
    mutable std::string m_CudaDistanceExecution="CPU distance preprocessing";
	bool   m_UseFixedImageThreshold;

	/** Cached per-metric derivative-norm scale factors (set in GetDerivative mode 2,
	 *  consumed in GetValue mode 2 for value/derivative consistency). */
	mutable double m_ScaleMA, m_ScaleNGF, m_ScaleMSE, m_ScaleNC, m_ScaleLabel, m_ScaleGD, m_ScaleNMI;

	/** Cached weighted per-sub-metric contributions from the last GetValue /
	 *  GetValueAndDerivative call. Updated every evaluation — zero-overhead since
	 *  the values are already computed as part of the normal metric evaluation. */
	mutable double m_LastValMI;
	mutable double m_LastValNGF;
	mutable double m_LastValMSE;
	mutable double m_LastValNC;
	mutable double m_LastValGD;
	mutable double m_LastValNMI;
	mutable double m_LastValLabel;
	mutable double m_LastValTotal;

	// ── label metric members ──────────────────────────────────────────────────
	LabelImageConstPointer  m_FixedLabelMap;
	LabelImageConstPointer  m_MovingLabelMap;
		double                  m_LabelKappa;
		double                  m_LabelKappaDerivative;
		LabelWeightMapType      m_LabelKappaWeights;
		LabelWeightMapType      m_LabelKappaDerivWeights;
		unsigned int            m_LabelNumberOfSamples;
		double                  m_LabelDistanceMax;
		bool                    m_LabelUseNarrowBand;
		double                  m_LabelNarrowBandWidth;
		bool                    m_LabelUseHuber;
		double                  m_LabelHuberDelta;

	// Distance maps and interpolators per label (computed once in Initialize)
	typedef std::map<LabelPixelType, typename TFixedImage::Pointer>        DistMapContainer;
	typedef std::map<LabelPixelType, GradientImagePointer>                 GradMapContainer;
	typedef itk::LinearInterpolateImageFunction<TFixedImage, double>       DistInterpType;
	typedef itk::VectorLinearInterpolateImageFunction<
	    GradientImageType, double>                                          GradInterpType;
	typedef std::map<LabelPixelType, typename DistInterpType::Pointer>     DistInterpContainer;
	typedef std::map<LabelPixelType, typename GradInterpType::Pointer>     GradInterpContainer;

	mutable DistMapContainer       m_FixedDistMaps;
	mutable DistMapContainer       m_MovingDistMaps;
	mutable GradMapContainer       m_MovingDistGradMaps;
	mutable DistInterpContainer    m_MovingDistInterps;
	mutable GradInterpContainer    m_MovingDistGradInterps;
	mutable std::vector<LabelPixelType>              m_LabelValues;
	mutable std::map<LabelPixelType, double>         m_LastDice;

protected:

	Mplus();
	virtual ~Mplus();
	void PrintSelf(std::ostream & os, Indent indent) const;
	int GetMetricSamplingSeed(unsigned int stream) const
	{
		const std::uint64_t seed = static_cast<std::uint64_t>(m_SamplingSeed) + stream;
		return static_cast<int>(seed % static_cast<std::uint64_t>(std::numeric_limits<int>::max()));
	}
	typedef MplusMattesMetric<FixedImageType,MovingImageType> MattesType;
	typedef NormalizedGradientFieldImageToImageMetric<FixedImageType,MovingImageType> NGFType;
	typedef LinearInterpolateImageFunction<FixedImageType,double > LFType;
	typedef MplusMeanSquaresImageToImageMetric<FixedImageType,MovingImageType> MSEType;
	typedef NormalizedCorrelationImageToImageMetric<FixedImageType,MovingImageType>    NCType;
	typedef GradientDifferenceImageToImageMetric<FixedImageType,MovingImageType>       GDType;
	typedef NMIFromMattesMetric<FixedImageType,MovingImageType> NMIType;



	typedef typename NGFType::MovingNGFType MovingNGFType;
	typedef typename NGFType::FixedNGFType  FixedNGFType;

	/** Compute max–min over one derivative vector */
	double ComputeDerivativeRange(const DerivativeType & der) const;

	/** Compute mean of one derivative vector */
	double ComputeDerivativeMean(const DerivativeType & der) const;

	/** Compute standard deviation of one derivative vector */
	double ComputeDerivativeStdDev(const DerivativeType & der) const;

	DerivativeStatsType ComputeDerivativeStats(const DerivativeType & der) const;
	void CacheDerivativeStats(const std::string & name, const DerivativeType & der) const;
	void CacheWeightedDerivativeStats(const std::string & name,
	                                  double scale) const;

	/** cached range of the *last* sub‐metric derivative */
	mutable double m_RangeDerivatives;

	mutable double m_STDDerivatives;
	mutable double m_MeanDerivatives;

	double  ComputeDerivativeNorm(const DerivativeType & derivative) const;
	mutable double m_LastComponentNorm;
	mutable DerivativeStatsMapType m_LastDerivativeStats;
	mutable DerivativeStatsMapType m_LastWeightedDerivativeStats;



private:
	// purposely not implemented
	Mplus(const Self &);
	// purposely not implemented
	void operator=(const Self &);

	typename MattesType::Pointer m_MA;
	typename NGFType::Pointer m_NGF;
	typename MSEType::Pointer m_MSE;
	typename NCType::Pointer m_NC;
	mutable bool             m_NCDegenerate;   // true = moving image is constant → skip NC
	typename GDType::Pointer m_GD;
	typename NMIType::Pointer m_NMI;

	typename LFType::Pointer m_INTERNALL_interpolator;
	

	typename TFixedImage::SpacingType m_NGFSpacing;

	// ── label metric private helpers ──────────────────────────────────────────
	void InitializeLabelMetric();

	/** Build and apply a biased sample index list to a Mattes-based sub-metric.
	 *  insideFraction of nSamples are drawn from inside the fixed image mask;
	 *  the remainder from outside.  Only metrics derived from
	 *  MattesMutualInformationImageToImageMetric support SetUseFixedImageIndexes(). */
	typedef MattesMutualInformationImageToImageMetric<FixedImageType, MovingImageType> MattesBaseType;
	void BuildSamplerIndexes(MattesBaseType* subMetric, unsigned int nSamples,
	                         const typename FixedImageType::RegionType & region, unsigned int stream);
	void BuildBiasedSampleList(MattesBaseType* subMetric,
	                           unsigned int nSamples,
	                           double insideFraction);

	/** Build a float binary image (1.0 where label==L, 0.0 elsewhere) on the
	 *  coordinate grid of @p refSpacing / @p refOrigin / @p refDirection. */
	typename TFixedImage::Pointer
	BuildBinaryFromLabel(
	    LabelImageConstPointer                          labelMap,
	    const typename TFixedImage::SizeType          & refSize,
	    const typename TFixedImage::SpacingType       & refSpacing,
	    const typename TFixedImage::PointType         & refOrigin,
	    const typename TFixedImage::DirectionType     & refDirection,
	    LabelPixelType                                  L) const;


	/** Gradient of a scalar float image (via GradientRecursiveGaussianImageFilter). */
		GradientImagePointer
		ComputeGradient(const typename TFixedImage::Pointer & image) const;

		bool LabelSampleInBand(double dFixed, double dMoving) const;
		double LabelClampDistance(double d) const;
		double LabelLoss(double residualNorm) const;
		double LabelLossDerivative(double residualNorm) const;




	};
} // end namespace itk

#ifndef ITK_MANUAL_INSTANTIATION
#include "itkMplus.hxx"
#endif

#endif
