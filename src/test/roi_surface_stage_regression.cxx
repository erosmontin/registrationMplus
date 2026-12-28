#include "mplus/Config.h"
#include "flow_phantom.h"
#include <iostream>
void Require(bool ok,const char * reason){if(!ok)throw std::runtime_error(reason);}
int main(){try{
  using namespace mplus;
  auto s=ParseStage({{"name","surface_seed"},{"transform","bspline"},{"method","roi_surface"},{"roi_surface",{{"on_missing","skip"}}}},"stage");
  Require(StageJson(ParseStage(StageJson(s),"roundtrip"))==StageJson(s),"surface config roundtrip differs");
  Require(!StageJson(s).contains("metric")&&!StageJson(s).contains("optimizer"),"unused image controls exported");
  auto invalid=[&](Json stage){bool rejected=false;try{ParseStage(stage,"stage");}catch(const std::exception &){rejected=true;}Require(rejected,"invalid surface stage accepted");};
  auto j=StageJson(s);j["optimizer"]={{"iterations",4}};invalid(j);j=StageJson(s);j["roi_surface"]["points_per_label"]=12.5;invalid(j);j=StageJson(s);j["roi_surface"]["labels"]={65537};invalid(j);
  auto config=ParseConfig({{"stages",{StageJson(s)}}});bool unsafe=false;try{ResolveConfig(config);}catch(const ConfigError &){unsafe=true;}Require(unsafe,"unguarded surface provider accepted");
  PairSettings pair;pair.quality.enabled=true;pair.quality.reject=true;pair.quality.rollback=true;pair.quality.continueAfterRejection=true;
  auto image=flow_phantom::Image(true);auto initial=itk::VersorRigid3DTransform<double>::New();initial->SetIdentity();
  PairRegistration<> run;run.SetFixedImage(image);run.SetMovingImage(image);run.SetInitialTransform(initial);run.SetPairSettings(pair);run.AddStage(s);
  auto fine=DefaultStage(TransformKind::BSpline);fine.name="fine_after_skip";fine.bsplineInit=BSplineInit::Approximate;fine.levels={{1,0}};fine.metric.mi={0,0,0};fine.metric.mse={1,1,1};fine.metric.threads=1;fine.bspline.gridSpacingMM=15;fine.bspline.type=NonrigidOptimizer::RSGD;fine.bspline.iterations=0;fine.bspline.evaluations=1;run.AddStage(fine);
  const auto result=run.Run();Require(result.reports.size()==2&&result.reports.front().roiSurface["status"]=="skipped","surface skip or following stage lost");
  for(const auto & p:ConvergenceProbes(image.GetPointer(),27))Require(result.transform->TransformPoint(p).EuclideanDistanceTo(p)<1e-8,"skip changed map or later stage reapplied it");
  auto labels=QualityLabels::New();labels->CopyInformation(image);labels->SetRegions(image->GetLargestPossibleRegion());labels->Allocate();
  for(itk::ImageRegionIteratorWithIndex<QualityLabels> it(labels,labels->GetBufferedRegion());!it.IsAtEnd();++it){const auto i=it.GetIndex();short id=0;for(int n=0;n<2;++n)if(std::pow(i[0]-(5+6*n),2)+std::pow(i[1]-8,2)+std::pow(i[2]-8,2)<10)id=n+1;it.Set(id);}
  itk::Vector<double,3> shift;shift[0]=.4;shift[1]=-.2;shift[2]=.1;
  auto moving=phantom::ImageType::New();moving->Graft(image);moving->SetOrigin(image->GetOrigin()+shift);
  auto movingLabels=QualityLabels::New();movingLabels->Graft(labels);movingLabels->SetOrigin(labels->GetOrigin()+shift);
  s.roiSurface.onMissing="error";s.roiSurface.anchorGrid=3;s.roiSurface.pointsPerLabel=96;
  PairRegistration<> guided;guided.SetFixedImage(image);guided.SetMovingImage(moving);guided.SetFixedLabels(labels);guided.SetMovingLabels(movingLabels);guided.SetInitialTransform(initial);guided.SetPairSettings(pair);guided.AddStage(s);guided.AddStage(fine);
  const auto aligned=guided.Run();Require(aligned.reports.size()==2&&aligned.reports.front().roiSurface["status"]=="candidate"&&!aligned.reports.front().checkpointRejected,"surface candidate not accepted or handed off");
  const auto surfaces=roi_surface_detail::Surfaces(labels,image,96);double error=0;unsigned points=0;for(const auto & label:surfaces)for(const auto & p:label.second){error+=aligned.transform->TransformPoint(p).EuclideanDistanceTo(p+shift);++points;}Require(error/points<.25,"accepted surface/fine handoff loses physical map");
  s.roiSurface.maximumMotionMM=.01;PairRegistration<> rejected;rejected.SetFixedImage(image);rejected.SetMovingImage(moving);rejected.SetFixedLabels(labels);rejected.SetMovingLabels(movingLabels);rejected.SetInitialTransform(initial);rejected.SetPairSettings(pair);rejected.AddStage(s);rejected.AddStage(fine);
  const auto fallback=rejected.Run();Require(!fallback.fallbacks.empty()&&fallback.fallbacks.front().find("ROI surface rejected:")!=std::string::npos,"surface rejection reason or fallback lost");
  Require(fallback.reports.back().iterations==0,"rollback fixture requires an actually zero-step image refinement");
  for(const auto & p:ConvergenceProbes(image.GetPointer(),27))Require(fallback.transform->TransformPoint(p).EuclideanDistanceTo(p)<1e-8,"rejected surface candidate seeded later fine stage");
  auto global=ParseStage({{"transform","rigid"},{"method","roi_surface"},{"roi_surface",{{"on_missing","skip"}}}},"global");
  Require(StageJson(global)["transform"]=="rigid"&&!StageJson(global).contains("grid"),"global anatomical output schema lost");
  auto guidedSettings=pair;guidedSettings.initialization.strategy="auto";guidedSettings.initialization.iterations=0;guidedSettings.initialization.roiSurfaceSeed=true;guidedSettings.budget.enabled=true;guidedSettings.budget.maximumSeconds=20;
  PairRegistration<> automatic;automatic.SetFixedImage(image);automatic.SetMovingImage(moving);automatic.SetFixedLabels(labels);automatic.SetMovingLabels(movingLabels);automatic.SetPairSettings(guidedSettings);automatic.AddStage(fine);
  const auto seeded=automatic.Run();
  Require(seeded.initialization["roi_surface_seed"]["status"]=="scheduled"&&seeded.initialization.contains("per_roi_rigid"),"shared guided anatomical plan not resolved/reported");
  Require(seeded.executionBudget["attempts"].get<unsigned>()>=2,"anatomical initialization/seed not charged to shared budget");
  Require(!seeded.reports.empty()&&seeded.reports.front().roiSurface["status"]=="candidate","guided seed not attempted");
  config.registration=pair;ResolveConfig(config);auto paired=config;paired.registration.bidirectional=true;bool unsupported=false;try{ResolveConfig(paired);}catch(const ConfigError &){unsupported=true;}Require(unsupported,"unsupported paired surface plan accepted");
  std::cout<<"ROI surface stage: schema/unused controls, bounded values, required QC, skip/handoff and paired rejection PASS\n";return 0;
}catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
