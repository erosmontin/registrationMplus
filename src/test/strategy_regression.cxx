#include "mplus/Config.h"
#include "mplus/TransformTools.h"
#include "core_phantom.h"
#include <iostream>

void Require(bool value,const char * reason){if(!value)throw std::runtime_error(reason);}
struct ScaleEvaluation {double value=0,seconds=0;itk::Array<double> gradient;std::size_t ownedPeakSumBytes=0;std::string execution;};
ScaleEvaluation MixedScales(bool gpu){
  const auto begin=std::chrono::steady_clock::now();
  auto image=phantom::Sample<phantom::ImageType>(16,2,phantom::Identity,phantom::Intensity);
  auto transform=mplus::MakeBSplineTransform(image.GetPointer(),16,1,0,mplus::BSplineGridGeometry::ExactSpacing);auto p=transform->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.13+.01*std::sin(.57*i);transform->SetParameters(p);
  mplus::MetricSettings settings;settings.mi={0,0,0};settings.mse={.2,.2,1};settings.threads=1;settings.overlapPaddingMM=4;settings.cudaHybrid=true;settings.backends={{"mse",gpu?"cuda":"cpu"}};settings.cudaOptions.memoryLimitBytes=64*1048576;
  mplus::PhysicalMetricSettings huber;huber.weight=huber.derivative=.8;huber.sampling=.25;settings.physical={huber};
  auto metric=mplus::RegularizedMetric<phantom::ImageType>::New();mplus::ConfigureMetric(metric.GetPointer(),mplus::ScaledMetricSettings(settings,.5),4096,image->GetSpacing());metric->SetFixedImage(image);metric->SetMovingImage(image);metric->SetFixedImageRegion(image->GetBufferedRegion());metric->SetTransform(transform);metric->SetInterpolator(itk::LinearInterpolateImageFunction<phantom::ImageType,double>::New());
  mplus::RegularizationSettings prior;prior.bending=.05;metric->regularizer.Initialize(transform,image,prior);
  mplus::ConfigureScaleChannels(metric.GetPointer(),mplus::ResolutionStrategy::TwoScale(),{},image.GetPointer(),image.GetPointer(),nullptr,nullptr,settings,transform);metric->Initialize();
  ScaleEvaluation result;metric->GetValueAndDerivative(p,result.value,result.gradient);auto warped=mplus::WarpImage(image.GetPointer(),transform,image.GetPointer());
  mplus::DeformationQualitySettings quality;quality.enabled=true;const auto qc=mplus::EvaluateDeformationQuality(transform,image,quality);Require(qc.accepted,"mixed two-scale known map failed sampled QC");
  result.ownedPeakSumBytes=metric->GetCudaStatistics().peakOwnedBytes;result.execution=metric->GetExecutionDescription();result.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();return result;
}
void PairedScales(){
  const auto shift=[](auto p){p[0]+=.3;p[1]-=.2;return p;};
  auto f=phantom::Sample<phantom::ImageType>(16,2,shift,phantom::Intensity),m=phantom::Sample<phantom::ImageType>(16,2,phantom::Identity,phantom::Intensity);
  auto fl=phantom::Sample<phantom::LabelType>(16,2,shift,phantom::Label),ml=phantom::Sample<phantom::LabelType>(16,2,phantom::Identity,phantom::Label);
  auto forward=itk::AffineTransform<double,3>::New(),backward=itk::AffineTransform<double,3>::New();itk::Vector<double,3> delta;delta.Fill(0);delta[0]=.3;delta[1]=-.2;forward->SetTranslation(delta);backward->SetTranslation(-delta);
  auto stage=mplus::DefaultStage(mplus::TransformKind::BSpline);stage.metric.mi={0,0,0};stage.metric.mse={1,1,1};stage.metric.dice.weight=.2;stage.metric.threads=1;
  stage.bspline.type=mplus::NonrigidOptimizer::RSGD;stage.bspline.iterations=0;stage.bspline.evaluations=1;stage.bspline.gridSpacingMM=16;stage.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;stage.levels={{1,0}};stage.resolution=mplus::ResolutionStrategy::TwoScale();
  mplus::PairRegistration<> registration;registration.SetFixedImage(f);registration.SetMovingImage(m);registration.SetFixedLabels(fl);registration.SetMovingLabels(ml);registration.SetInitialTransform(forward);registration.SetBackwardInitialTransform(backward);mplus::PairSettings pair;pair.bidirectional=true;registration.SetPairSettings(pair);registration.AddStage(stage);
  const auto result=registration.Run();Require(result.backward.IsNotNull(),"paired scales lost backward map");
  for(const auto & point:mplus::ConvergenceProbes(f.GetPointer(),27)){
    Require(result.transform->TransformPoint(point).EuclideanDistanceTo(forward->TransformPoint(point))<1e-10,"forward scale handoff changed known physical map");
    Require(result.backward->TransformPoint(point).EuclideanDistanceTo(backward->TransformPoint(point))<1e-10,"backward scale handoff changed known physical map");
    Require(result.backward->TransformPoint(result.transform->TransformPoint(point)).EuclideanDistanceTo(point)<1e-10,"paired scale round trip differs");
  }
  std::cout<<"Paired two-scale B-spline with direction-specific two-structure ROIs preserves known maps (zero-step dispatch, not recovery) PASS\n";
}
int main(int argc,char ** argv){try{
  if(argc==2&&std::string(argv[1])=="--paired"){PairedScales();return 0;}
  auto moving=phantom::Sample<phantom::ImageType>(16,2,phantom::Identity,phantom::Intensity);
  auto fixed=phantom::Sample<phantom::ImageType>(16,2,[](auto p){p[0]+=.3;p[1]-=.2;return p;},phantom::Intensity);
  auto native=mplus::DefaultStage(mplus::TransformKind::Affine);native.name="affine_pyramid";
  native.metric.mi={0,0,0};native.metric.mse={1,1,1};native.metric.threads=1;
  native.linear.scales=mplus::ParameterScales::PhysicalShift;native.linear.iterations=3;
  native.initializer=mplus::Initializer::Identity;native.levels={{2,.5},{1,0}};
  auto resolved=mplus::ParseConfig({{"threads",1},{"stages",{mplus::StageJson(native)}}});
  const auto run=[&](const mplus::Stage & stage){mplus::Registration<> r;r.SetFixedImage(fixed);r.SetMovingImage(moving);r.AddStage(stage);return r.Run();};
  const auto a=run(native),b=run(resolved.stages.at(0));
  Require(a.reports.size()==2&&b.reports.size()==2,"affine pyramid levels missing");
  Require(a.linear->GetNumberOfParameters()==12,"affine parameters missing");
  for(const auto & p:mplus::ConvergenceProbes(fixed.GetPointer(),27))Require(a.transform->TransformPoint(p).EuclideanDistanceTo(b.transform->TransformPoint(p))<1e-12,"typed/JSON multilevel affine differs");
  for(unsigned i=0;i<2;++i){std::cout<<"affine level "<<i<<" values "<<a.reports[i].value<<" / "<<b.reports[i].value<<" calls "<<a.reports[i].evaluations<<" / "<<b.reports[i].evaluations<<" known "<<a.reports[i].objectiveAtReturnedParameters<<" / "<<b.reports[i].objectiveAtReturnedParameters<<std::endl;Require((std::abs(a.reports[i].value-b.reports[i].value)<=1e-12*std::max(1.,std::abs(a.reports[i].value))||(!std::isfinite(a.reports[i].value)&&!std::isfinite(b.reports[i].value)))&&a.reports[i].objectiveAtReturnedParameters==b.reports[i].objectiveAtReturnedParameters&&a.reports[i].evaluations==b.reports[i].evaluations,"affine objective/evaluation parity differs");}
  Require(mplus::CapabilitiesJson()["metrics"].size()==15,"metric registry incomplete");
  bool rejected=false;try{mplus::ValidateCapabilitySelection("affine","lbfgsb");}catch(const std::invalid_argument &){rejected=true;}
  Require(rejected,"registry allowed nonrigid-only optimizer for affine");
  auto spline=mplus::MakeBSplineTransform(fixed.GetPointer(),16,1,0,mplus::BSplineGridGeometry::ExactSpacing);
  auto parameters=spline->GetParameters();for(unsigned i=0;i<parameters.Size();++i)parameters[i]=.13+.01*std::sin(i*.57);spline->SetParameters(parameters);
  mplus::MetricSettings settings;settings.mi={0,0,0};settings.threads=1;
  mplus::PhysicalMetricSettings huber;huber.kind="huber";huber.weight=huber.derivative=1;huber.sampling=.25;settings.physical={huber};settings.overlapPaddingMM=4;
  auto scales=mplus::ResolutionStrategy::TwoScale();auto metric=mplus::RegularizedMetric<phantom::ImageType>::New();
  mplus::ConfigureMetric(metric.GetPointer(),mplus::ScaledMetricSettings(settings,.5),4096,fixed->GetSpacing());
  metric->SetFixedImage(fixed);metric->SetMovingImage(moving);metric->SetFixedImageRegion(fixed->GetBufferedRegion());metric->SetTransform(spline);metric->SetInterpolator(itk::LinearInterpolateImageFunction<phantom::ImageType,double>::New());
  mplus::RegularizationSettings prior;prior.bending=.05;metric->regularizer.Initialize(spline,fixed,prior);
  mplus::ConfigureScaleChannels(metric.GetPointer(),scales,{},fixed.GetPointer(),moving.GetPointer(),nullptr,nullptr,settings,spline);metric->Initialize();
  double value;itk::Array<double> gradient;metric->GetValueAndDerivative(parameters,value,gradient);
  auto plus=parameters,minus=parameters;double analytic=0;for(unsigned i=0;i<parameters.Size();++i){const double d=std::cos(.73*i);analytic+=gradient[i]*d;plus[i]+=1e-5*d;minus[i]-=1e-5*d;}
  const double error=std::abs((metric->GetValue(plus)-metric->GetValue(minus))/2e-5-analytic);
  Require(error<1e-6,"two-scale shared-map derivative differs");
  auto sequential=native;sequential.kind=mplus::TransformKind::Rigid;sequential.linear.iterations=2;sequential.levels={{1,0}};sequential.metric=settings;
  auto simultaneous=sequential;simultaneous.resolution=scales;
  const auto start=std::chrono::steady_clock::now();const auto ordinary=run(sequential);const auto middle=std::chrono::steady_clock::now();const auto multi=run(simultaneous);const auto end=std::chrono::steady_clock::now();
  Require(std::isfinite(multi.reports.at(0).value),"two-scale native stage failed");
  // Same independent backward path, with swapped physical images; not an inverse by coefficient negation.
  mplus::Registration<> backward;backward.SetFixedImage(moving);backward.SetMovingImage(fixed);backward.AddStage(simultaneous);const auto reverse=backward.Run();
  for(const auto & p:mplus::ConvergenceProbes(fixed.GetPointer(),27))Require(std::isfinite(reverse.transform->TransformPoint(multi.transform->TransformPoint(p))[0]),"backward multiscale map undefined");
  const auto fitted=mplus::RegridTransform(a.transform,fixed,16,.01);
  Require(fitted.report["validation_max_mm"].get<double>()<.01,"affine regrid exceeds declared error");
  Require(mplus::InspectTransform(a.transform)["type"].is_string(),"external map inspection missing");
  rejected=false;try{mplus::ValidateOptimizerCompatibility(simultaneous,true);}catch(const std::invalid_argument &){rejected=true;}Require(rejected,"joint multiscale accepted without support");
  std::cout<<"two-scale FD error "<<error<<"; sequential/two-scale seconds "<<std::chrono::duration<double>(middle-start).count()<<" / "<<std::chrono::duration<double>(end-middle).count()<<" (tiny fixture, no speed claim)\n";
  std::cout<<"Typed/JSON affine pyramid, shared-map two-scale derivatives/directions, external regrid and native catalog PASS\n";
  PairedScales();
#ifdef MPLUS_WITH_CUDA
  // Owner GPU CTest: one affected fixed-parameter mixed objective, not a recovery benchmark.
  const auto cpu=MixedScales(false),gpu=MixedScales(true);Require(std::abs(cpu.value-gpu.value)<1e-7,"two-scale CPU/CUDA value parity");
  for(unsigned i=0;i<cpu.gradient.Size();++i)Require(std::abs(cpu.gradient[i]-gpu.gradient[i])<1e-7,"two-scale CPU/CUDA gradient parity");
  Require(gpu.ownedPeakSumBytes>0&&gpu.execution.find("CUDA")!=std::string::npos,"two-scale test did not execute CUDA");
  std::cout<<"Mixed two-scale fixed-parameter value/gradient parity PASS; setup/evaluation/warp/QC seconds "<<cpu.seconds<<" / "<<gpu.seconds<<"; metric-context owned-peak sum "<<gpu.ownedPeakSumBytes<<" bytes (per-context cap; not process VRAM or registration speed evidence)\n";
#endif
  return 0;
}catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
