#include "../Metrics/Mplus/itkMplus.h"
#include <itkImageRegionIterator.h>
#include <itkLinearInterpolateImageFunction.h>
#include <itkTranslationTransform.h>
#include <cmath>
#include <stdexcept>

namespace
{
using Image = itk::Image<float, 3>;
using Metric = itk::Mplus<Image, Image>;

Image::Pointer MakeImage(bool moving)
{
    auto image = Image::New();
    Image::SizeType size;
    size.Fill(24);
    image->SetRegions(size);
    image->Allocate();

    itk::ImageRegionIterator<Image> it(image, image->GetLargestPossibleRegion());
    for (it.GoToBegin(); !it.IsAtEnd(); ++it)
    {
        const auto index = it.GetIndex();
        const double fixed = std::sin(index[0] * 0.31) + std::cos(index[1] * 0.17) +
                             std::sin(index[2] * 0.23);
        const double offset = ((index[0] * 17 + index[1] * 11 + index[2] * 7) % 19) * 0.03;
        it.Set(static_cast<float>(fixed + (moving ? offset : 0.0)));
    }
    return image;
}

double Evaluate(unsigned int seed, const Image *fixed, const Image *moving)
{
    auto metric = Metric::New();
    auto transform = itk::TranslationTransform<double, 3>::New();
    auto interpolator = itk::LinearInterpolateImageFunction<Image, double>::New();
    metric->SetFixedImage(fixed);
    metric->SetMovingImage(moving);
    metric->SetFixedImageRegion(fixed->GetLargestPossibleRegion());
    metric->SetTransform(transform);
    metric->SetInterpolator(interpolator);
    metric->SetNumberOfThreads(1);
    metric->SetSamplingSeed(seed);
    metric->SetAlpha(0.0);
    metric->SetAlphaDerivative(0.0);
    metric->SetNu(1.0);
    metric->SetNuDerivative(1.0);
    metric->SetMSENumberOfSamples(256);
    metric->SetNGFNumberOfSamples(0);
    metric->SetNCNumberOfSamples(0);
    metric->SetGDNumberOfSamples(0);
    metric->SetNMINumberOfSamples(0);
    metric->Initialize();
    const double value = metric->GetValue(transform->GetParameters());
    if (!std::isfinite(value))
        throw std::runtime_error("MSE produced a non-finite value");
    return value;
}
}

int main()
{
    const auto fixed = MakeImage(false);
    const auto moving = MakeImage(true);
    const double first = Evaluate(42, fixed, moving);
    const double repeated = Evaluate(42, fixed, moving);
    const double changed = Evaluate(43, fixed, moving);
    if (first != repeated)
        throw std::runtime_error("The same sampling seed did not reproduce the metric value");
    if (first == changed)
        throw std::runtime_error("Changing the sampling seed did not change the sampled metric value");
}
