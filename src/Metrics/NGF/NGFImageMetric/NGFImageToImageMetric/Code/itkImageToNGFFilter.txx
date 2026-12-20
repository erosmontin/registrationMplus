/*=========================================================================
Noise is the ETA parameter of haber
=========================================================================*/

#include "itkGetImageNoiseFunction.h"
#include <omp.h>
NS_BEGIN(itk)

template <class TInputImage>
ImageToNGFFilter<TInputImage>::ImageToNGFFilter()//:m_Noise(-1.0)
{
	m_Noise = -1.0;
	m_EffectiveEta = 0.0;
	m_PreserveRawGradient = false;
}

template <class TInputImage>
void ImageToNGFFilter<TInputImage>::aSetNoise(double noise)
{
	m_Noise = noise; 
}

template <class TInputImage>
void ImageToNGFFilter<TInputImage>::Update()
{
	Superclass::Update();
	typename OutputImageType::Pointer o = this->GetOutput(); 
	typename TInputImage::RegionType region = o->GetLargestPossibleRegion (); 
	if (m_PreserveRawGradient)
	{
		m_RawGradient = OutputImageType::New();
		m_RawGradient->CopyInformation(o);
		m_RawGradient->SetRegions(region);
		m_RawGradient->Allocate();
		ImageRegionConstIterator<OutputImageType> source(o, region);
		ImageRegionIterator<OutputImageType> destination(m_RawGradient, region);
		for (source.GoToBegin(), destination.GoToBegin();
		     !source.IsAtEnd(); ++source, ++destination)
			destination.Set(source.Get());
	}

	// automatic initialization doesn't seem to be ITK style 
	// OTOH, never let a man do a machines job 
	if (m_Noise <= 0.0)
		aSetNoise(GetImageNoise<TInputImage>(this->GetInput()));

	// Evaluate "jump" value
	ImageRegionIterator<GradientType> ig(o, region); 
	double eta = 0.0;
	
    
	while (!ig.IsAtEnd()) {
		eta += ig.Value().GetNorm();
		++ig;
	}

	
	eta *= m_Noise / region.GetNumberOfPixels();
	m_EffectiveEta = eta;

	const double eta2 = eta * eta;
	

	// normalize gradient 
	ig.GoToBegin();
	while (!ig.IsAtEnd()) {
		double n = ig.Value().GetSquaredNorm() + eta2;
		if (n > 0) {
			ig.Set(ig.Value() / sqrt(n));
		}
		++ig;
	}
}

NS_END(itk)
