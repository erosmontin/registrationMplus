#include "mplus/Regularization.h"
#include "mplus/BSplineInit.h"
#include "mplus/Config.h"
#include "core_phantom.h"
#include <iostream>
#include "itkImageRegionConstIteratorWithIndex.h"
#include <stdexcept>

void Check(bool value, const char * message) { if (!value) throw std::runtime_error(message); }
int main()
{
  try
  {
    itk::Matrix<double,3,3> direction; direction.SetIdentity();
    direction[0][0]=direction[1][1]=std::cos(.37);
    direction[1][0]=std::sin(.37); direction[0][1]=-std::sin(.37);
    auto image=phantom::Allocate<phantom::ImageType>(7,2,direction);
    auto spacing=image->GetSpacing(); spacing[0]=1.3; spacing[2]=2.7; image->SetSpacing(spacing);
    auto region=image->GetLargestPossibleRegion(); auto index=region.GetIndex();
    index[0]=2; index[1]=-3; region.SetIndex(index); image->SetRegions(region); image->Allocate();
    auto legacy=mplus::MakeBSplineTransform(image.GetPointer(),5,2);
    auto exact=mplus::MakeBSplineTransform(image.GetPointer(),5,2,0,mplus::BSplineGridGeometry::ExactSpacing);
    for (unsigned int a=0;a<3;++a)
    {
      const double extent=spacing[a]*6;
      const unsigned int intervals=static_cast<unsigned int>(std::ceil(extent/5))+4;
      Check(legacy->GetTransformDomainMeshSize()[a]==intervals-2,"legacy geometry changed");
      Check(exact->GetTransformDomainMeshSize()[a]==intervals,"exact mesh wrong");
      Check(std::abs(exact->GetCoefficientImages()[0]->GetSpacing()[a]-5)<1e-12,"requested physical spacing not attained");
    }
    std::cout << "legacy spacing " << legacy->GetCoefficientImages()[0]->GetSpacing()
              << " mesh " << legacy->GetTransformDomainMeshSize() << "; exact spacing "
              << exact->GetCoefficientImages()[0]->GetSpacing() << " mesh " << exact->GetTransformDomainMeshSize() << '\n';
    // Use the historical grid for the numerical checks: its physical knot spacings
    // differ by axis, in addition to the anisotropic fixed image and oblique direction.
    auto mathGrid=legacy;
    auto weights=phantom::Allocate<mplus::BSplineRegularizer::WeightImage>(7,2,direction);
    weights->CopyInformation(image); weights->SetRegions(region); weights->Allocate();
    auto labels=mplus::BSplineRegularizer::LabelImage::New(); labels->CopyInformation(image); labels->SetRegions(region); labels->Allocate();
    itk::ImageRegionIteratorWithIndex<mplus::BSplineRegularizer::WeightImage> it(weights,region);
    for (;!it.IsAtEnd();++it)
    {
      it.Set(.2+.03*(it.GetIndex()[0]-index[0]));
      labels->SetPixel(it.GetIndex(),it.GetIndex()[0]<5 ? 1 : 2);
    }
    mplus::RegularizationSettings settings; settings.sampleSpacingMM=1;
    settings.labelWeights[1]={3,7}; settings.labelWeights[2]={.1,.2};
    auto p=mathGrid->GetParameters();
    for (std::size_t j=0;j<p.Size();++j) p[j]=.3*std::sin(j*1.234);
    for (int mode=0;mode<3;++mode)
    {
      settings.bending=mode!=1 ? 2 : 0; settings.rigidity=mode!=0 ? .7 : 0;
      mplus::BSplineRegularizer penalty; penalty.Initialize(mathGrid,image,settings,weights,labels);
      mplus::BSplineRegularizer::Derivative gradient(p.Size()); gradient.Fill(0);
      const double value=penalty.Evaluate(p,&gradient);
      Check(value>0 && std::isfinite(value),"nonpositive/nonfinite energy");
      double analytic=0; auto plus=p, minus=p;
      for (std::size_t j=0;j<p.Size();++j) analytic+=gradient[j]*std::cos(j*.912);
      for (double step : {1e-3,1e-4,1e-5})
      {
        for (std::size_t j=0;j<p.Size();++j)
        { plus[j]=p[j]+step*std::cos(j*.912); minus[j]=p[j]-step*std::cos(j*.912); }
        const double numeric=(penalty.Evaluate(plus)-penalty.Evaluate(minus))/(2*step);
        std::cout << "mode " << mode << " step " << step << " analytic " << analytic << " numeric " << numeric << " error " << std::abs(numeric-analytic) << '\n';
        Check(std::abs(numeric-analytic)<2e-8,"analytical derivative failed finite differences");
      }
      // Localized coefficient checks catch indexing/transpose errors hidden by a direction sum.
      for (std::size_t j=17;j<p.Size();j+=113)
      {
        plus=p; minus=p; plus[j]+=1e-4; minus[j]-=1e-4;
        Check(std::abs((penalty.Evaluate(plus)-penalty.Evaluate(minus))/2e-4-gradient[j])<2e-8,"coefficient derivative wrong");
      }
      // Zero and near-zero deformation remain finite.
      auto zero=p; zero.Fill(0); gradient.Fill(0);
      Check(penalty.Evaluate(zero,&gradient)<1e-25,"identity energy nonzero");
      for (std::size_t j=0;j<zero.Size();++j) zero[j]=1e-10*std::sin(j);
      Check(std::isfinite(penalty.Evaluate(zero)),"near-zero energy nonfinite");
    }
    // Independent physical-coordinate finite-difference oracle for the energy itself.
    settings.bending=2; settings.rigidity=1;
    mathGrid->SetParameters(p);
    mplus::BSplineRegularizer oraclePenalty; oraclePenalty.Initialize(mathGrid,image,settings,weights,labels);
    double oracle=0; const double h=.002;
    itk::ImageRegionConstIteratorWithIndex<phantom::ImageType> points(image,region);
    for (;!points.IsAtEnd();++points)
    {
      phantom::Point x; image->TransformIndexToPhysicalPoint(points.GetIndex(),x);
      double f[3][3], bend=0, strain=0;
      for (unsigned int a=0;a<3;++a)
      {
        auto xp=x,xm=x; xp[a]+=h; xm[a]-=h;
        auto delta=(mathGrid->TransformPoint(xp)-mathGrid->TransformPoint(xm))/(2*h);
        for(unsigned int c=0;c<3;++c) f[c][a]=delta[c];
        for(unsigned int b=0;b<3;++b)
        {
          auto pp=x,pm=x,mp=x,mm=x;
          pp[a]+=h;pp[b]+=h;pm[a]+=h;pm[b]-=h;
          mp[a]-=h;mp[b]+=h;mm[a]-=h;mm[b]-=h;
          const auto dd=((mathGrid->TransformPoint(pp)-mathGrid->TransformPoint(pm))-
                         (mathGrid->TransformPoint(mp)-mathGrid->TransformPoint(mm)))/(4*h*h);
          bend+=dd.GetSquaredNorm();
        }
      }
      for(unsigned int a=0;a<3;++a) for(unsigned int b=0;b<3;++b)
      {
        double e=a==b ? -1 : 0;
        for(unsigned int c=0;c<3;++c) e+=f[c][a]*f[c][b];
        strain+=e*e/4;
      }
      const auto tissue=settings.labelWeights.at(labels->GetPixel(points.GetIndex()));
      oracle+=weights->GetPixel(points.GetIndex())*(settings.bending*tissue.bending*bend+settings.rigidity*tissue.rigidity*strain);
    }
    oracle/=region.GetNumberOfPixels();
    const double computed=oraclePenalty.Evaluate(p);
    std::cout << "physical FD energy " << oracle << " analytic " << computed << '\n';
    Check(std::abs(oracle-computed)<5e-5*computed,"physical derivative energy oracle mismatch");
    settings.bending=2; settings.rigidity=1;
    mplus::BSplineRegularizer penalty; penalty.Initialize(mathGrid,image,settings,weights,labels);
    auto rigid=itk::AffineTransform<double,3>::New(); rigid->Rotate(0,1,.25);
    itk::Vector<double,3> translation; translation.Fill(3); rigid->Translate(translation);
    mplus::FitBSplineToTransform(mathGrid,rigid);
    const double rigidEnergy=penalty.Evaluate(mathGrid->GetParameters());
    std::cout << "finite rotation + translation energy " << rigidEnergy << '\n';
    Check(rigidEnergy<1e-20,"rigidity immobilizes finite rigid motion");
    rigid->Scale(1.1); mplus::FitBSplineToTransform(mathGrid,rigid);
    Check(penalty.Evaluate(mathGrid->GetParameters())>1e-3,"strain fails to penalize stretch");
    // Exercise the actual optimizer-facing combined metric adapter, including its
    // separate and joint evaluation paths, on a differentiable interior mapping.
    itk::Matrix<double,3,3> identity; identity.SetIdentity();
    auto f=phantom::Allocate<phantom::ImageType>(8,2,identity);
    itk::ImageRegionIteratorWithIndex<phantom::ImageType> vox(f,f->GetLargestPossibleRegion());
    for(;!vox.IsAtEnd();++vox) { phantom::Point x; f->TransformIndexToPhysicalPoint(vox.GetIndex(),x); vox.Set(.1*x[0]+.03*x[1]*x[1]); }
    auto bs=mplus::MakeBSplineTransform(f.GetPointer(),5,2,0,mplus::BSplineGridGeometry::ExactSpacing);
    auto cp=bs->GetParameters();
    for(std::size_t j=0;j<cp.Size();++j) cp[j]=.2+.03*std::sin(j*.8);
    auto metric=mplus::RegularizedMetric<phantom::ImageType>::New();
    mplus::MetricSettings ms; ms.mi.weight=ms.mi.derivative=0;
    ms.mse.weight=ms.mse.derivative=1; ms.mse.sampling=1; ms.threads=1;
    mplus::ConfigureMetric(metric.GetPointer(),ms,512,f->GetSpacing());
    metric->SetFixedImage(f); metric->SetMovingImage(f); metric->SetTransform(bs);
    metric->SetFixedImageRegion(f->GetBufferedRegion());
    metric->SetInterpolator(itk::LinearInterpolateImageFunction<phantom::ImageType,double>::New());
    mplus::RegularizationSettings adapterSettings; adapterSettings.bending=.7; adapterSettings.rigidity=.3;
    metric->regularizer.Initialize(bs,f,adapterSettings);
    metric->Initialize();
    double value; itk::Array<double> gradient;
    metric->GetValueAndDerivative(cp,value,gradient);
    Check(std::abs(value-metric->GetValue(cp))<1e-10,"joint/separate regularized value mismatch");
    itk::Array<double> separate; metric->GetDerivative(cp,separate);
    for(std::size_t j=0;j<cp.Size();++j)
      Check(std::abs(gradient[j]-separate[j])<1e-10,"joint/separate regularized derivative mismatch");
    double analytic=0; auto plus=cp,minus=cp;
    for(std::size_t j=0;j<cp.Size();++j) analytic+=gradient[j]*std::sin(j*.91);
    for(double step : {1e-3,1e-4,1e-5})
    {
      for(std::size_t j=0;j<cp.Size();++j) { plus[j]=cp[j]+step*std::sin(j*.91); minus[j]=cp[j]-step*std::sin(j*.91); }
      const double numerical=(metric->GetValue(plus)-metric->GetValue(minus))/(2*step);
      std::cout << "combined metric FD error " << std::abs(numerical-analytic) << '\n';
      Check(std::abs(numerical-analytic)<1e-6,"optimizer-facing derivative mismatch");
    }
    // Native JSON round trip and validation.
    auto stage=mplus::ParseStage(mplus::Json::parse(R"({"transform":"bspline","grid":{"geometry":"exact_spacing"},"regularization":{"bending":2,"rigidity":1,"label_weights":{"1":{"bending":3,"rigidity":7}}}})"),"stage");
    auto roundtrip=mplus::ParseStage(mplus::StageJson(stage),"stage");
    Check(roundtrip.regularization.labelWeights.at(1).rigidity==7,"regularization JSON roundtrip failed");
    Check(roundtrip.bspline.geometry==mplus::BSplineGridGeometry::ExactSpacing,"grid JSON roundtrip failed");
    weights->FillBuffer(-1);
    bool rejected=false;
    try { penalty.Initialize(mathGrid,image,settings,weights,labels); } catch(const std::invalid_argument &) { rejected=true; }
    Check(rejected,"negative weights accepted");
    std::cout << "regularization regression PASS\n";
    return 0;
  }
  catch(const std::exception & e) { std::cerr << e.what() << '\n'; return 1; }
}
