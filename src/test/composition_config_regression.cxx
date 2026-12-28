#include "mplus/ConfigSchema.h"
#include "core_phantom.h"
#include "itkTranslationTransform.h"
#include <iostream>
int main(){try{
  for(const std::string mode:{"weighted_sum","normalized_direction"}){
    const auto config=mplus::ParseConfig({{"stages",{{{"transform","rigid"},{"metric",{{"derivative_mode",mode}}}}}}});
    const auto restored=mplus::ParseConfig(mplus::ConfigJson(config));
    if(mplus::Name(restored.stages[0].metric.GetDerivativeComposition())!=mode)throw std::runtime_error("named objective roundtrip");
  }
  for(const auto & obsolete:{mplus::Json{{"derivative_mode",0}},mplus::Json{{"derivative_mode","legacy_reference_balance"}},mplus::Json{{"weight_mode","consistent"}},mplus::Json{{"mi",{{"weight",1},{"derivative",1}}}}}){
    bool rejected=false;try{mplus::ParseConfig({{"stages",{{{"transform","rigid"},{"metric",obsolete}}}}});}catch(const std::exception &){rejected=true;}
    if(!rejected)throw std::runtime_error("retired objective alias accepted");
  }
  auto c=mplus::ParseConfig({{"defaults",{{"optimizer",{{"iterations",7}}},{"resolution",mplus::ResolutionJson(mplus::ResolutionStrategy::TwoScale())}}},{"stages",{{{"transform","rigid"}},{{"transform","similarity"},{"optimizer",{{"iterations",3}}}}}}});
  if(c.stages[0].linear.iterations!=7||c.stages[1].linear.iterations!=3||!c.stages[1].resolution.Simultaneous())throw std::runtime_error("global/stage defaults precedence");
  if(mplus::ConfigurationSchema()["x-capabilities"]!=mplus::CapabilitiesJson())throw std::runtime_error("schema catalog mismatch");
  auto explicitCuda=mplus::DefaultStage(mplus::TransformKind::Rigid);explicitCuda.metric.cudaHybrid=true;explicitCuda.metric.backends["mse"]="cuda";
  bool placementRejected=false;try{mplus::ValidateOptimizerCompatibility(explicitCuda);}catch(const std::invalid_argument & e){placementRejected=std::string(e.what()).find("cubic B-spline")!=std::string::npos;}
  if(!placementRejected)throw std::runtime_error("unsupported explicit linear CUDA accepted");
  auto image=phantom::Sample<phantom::ImageType>(8,2,phantom::Identity,phantom::Intensity);
  auto constant=phantom::Allocate<phantom::ImageType>(8,2,image->GetDirection());constant->FillBuffer(1);
  mplus::MetricSettings settings;settings.mi={0,0,0};settings.nc={1,1,1};settings.threads=1;
  auto metric=mplus::RegularizedMetric<phantom::ImageType>::New();mplus::ConfigureMetric(metric.GetPointer(),settings,512,image->GetSpacing());metric->SetFixedImage(image);metric->SetMovingImage(constant);metric->SetFixedImageRegion(image->GetBufferedRegion());metric->SetTransform(itk::TranslationTransform<double,3>::New());metric->SetInterpolator(itk::LinearInterpolateImageFunction<phantom::ImageType,double>::New());
  bool rejected=false;try{metric->Initialize();}catch(const itk::ExceptionObject & error){rejected=std::string(error.what()).find("NC requires nonconstant")!=std::string::npos;}
  if(!rejected)throw std::runtime_error("constant-image NC silently omitted");
  mplus::Registration<> registration;registration.SetFixedImage(image);registration.SetMovingImage(image);
  auto labelStage=mplus::DefaultStage(mplus::TransformKind::Rigid);labelStage.metric.label.kappa=labelStage.metric.label.kappaDerivative=1;registration.AddStage(labelStage);
  rejected=false;try{registration.Run();}catch(const std::invalid_argument & error){rejected=std::string(error.what()).find("requires paired")!=std::string::npos;}
  if(!rejected)throw std::runtime_error("typed native registration silently omitted required labels");
  std::cout<<"Native named objectives, obsolete-option rejection, shared defaults and schema PASS\n";return 0;
}catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
