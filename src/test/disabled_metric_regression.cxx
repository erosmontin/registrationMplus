#include "../Metrics/Mplus/itkMplus.h"
#include <itkImageRegionIterator.h>
#include <itkTranslationTransform.h>
#include <itkLinearInterpolateImageFunction.h>
#include <cmath>
#include <stdexcept>

int main()
{
    using Image = itk::Image<float, 3>;
    using Metric = itk::Mplus<Image, Image>;
    auto image = Image::New();
    Image::SizeType size;
    size.Fill(12);
    image->SetRegions(size);
    Image::SpacingType spacing;
    spacing[0]=0.7; spacing[1]=1.2; spacing[2]=2.0;
    image->SetSpacing(spacing);
    Image::PointType origin;
    origin[0]=3; origin[1]=-7; origin[2]=11;
    image->SetOrigin(origin);
    Image::DirectionType direction;
    direction.SetIdentity();
    direction[0][0]=std::cos(.3); direction[0][1]=-std::sin(.3);
    direction[1][0]=std::sin(.3); direction[1][1]=std::cos(.3);
    image->SetDirection(direction);
    image->Allocate();
    itk::ImageRegionIterator<Image> it(image, image->GetLargestPossibleRegion());
    for (it.GoToBegin(); !it.IsAtEnd(); ++it) {
        const auto i=it.GetIndex();
        it.Set(i[0]*i[0]+2*i[1]+3*i[2]);
    }
    for (bool mseEnabled : {false, true}) {
        auto metric=Metric::New();
        auto transform=itk::TranslationTransform<double,3>::New();
        auto interpolator=itk::LinearInterpolateImageFunction<Image,double>::New();
        metric->SetFixedImage(image);
        metric->SetMovingImage(image);
        metric->SetFixedImageRegion(image->GetLargestPossibleRegion());
        metric->SetTransform(transform);
        metric->SetInterpolator(interpolator);
        metric->SetNumberOfThreads(1);
        metric->SetAlpha(0); metric->SetAlphaDerivative(0);
        metric->SetMANumberOfSamples(0);
        metric->SetNGFNumberOfSamples(0);
        metric->SetNCNumberOfSamples(0);
        metric->SetGDNumberOfSamples(0);
        metric->SetNMINumberOfSamples(0);
        metric->SetNu(mseEnabled ? 1 : 0);
        metric->SetNuDerivative(mseEnabled ? 1 : 0);
        metric->SetMSENumberOfSamples(mseEnabled ? 512 : 0);
        metric->Initialize();
        const auto parameters=transform->GetParameters();
        Metric::MeasureType value;
        Metric::DerivativeType derivative;
        metric->GetValueAndDerivative(parameters, value, derivative);
        if (!std::isfinite(value) || std::abs(value)>1e-8)
            throw std::runtime_error("Invalid identity value with disabled metrics");
        for (unsigned i=0;i<derivative.Size();++i)
            if (!std::isfinite(derivative[i]) || std::abs(derivative[i])>1e-8)
                throw std::runtime_error("Invalid combined derivative with disabled metrics");
        metric->GetDerivative(parameters, derivative);
        for (unsigned i=0;i<derivative.Size();++i)
            if (!std::isfinite(derivative[i]) || std::abs(derivative[i])>1e-8)
                throw std::runtime_error("Invalid derivative with disabled metrics");
        if (!std::isfinite(metric->GetValue(parameters)))
            throw std::runtime_error("Nonfinite standalone metric value");
    }
}
