#include "mplus/Config.h"
#include "flow_phantom.h"
#include <iostream>

void Require(bool ok,const char * message){if(!ok)throw std::runtime_error(message);}

int main(){try{
  auto image=flow_phantom::Image(true);
  auto stage=mplus::DefaultStage(mplus::TransformKind::BSpline);
  stage.metric.mi={0,0,0};stage.metric.mse={1,1,1};stage.metric.threads=1;
  stage.levels={{1,0}};stage.bspline.gridSpacingMM=30;
  stage.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;stage.bspline.borderKnots=1;
  stage.bspline.iterations=1;stage.bspline.evaluations=3;stage.bspline.bound=2;
  const auto bounded=[&](const char * name,double displacement){auto s=stage;s.name=name;s.bspline.lowerBound=displacement;s.bspline.upperBound=displacement;return s;};
  const auto first=bounded("first",.1),backFirst=bounded("first",.2);
  mplus::PairSettings settings;settings.bidirectional=true;settings.backwardStages={backFirst};
  const auto run=[&](const mplus::PairSettings & plan,const std::vector<mplus::Stage> & stages){
    mplus::PairRegistration<> r;r.SetFixedImage(image);r.SetMovingImage(image);r.SetPairSettings(plan);
    auto initial=itk::VersorRigid3DTransform<double>::New();initial->SetIdentity();r.SetInitialTransform(initial);
    for(const auto & s:stages)r.AddStage(s);return r.Run();
  };
  const auto reference=run(settings,{first});
  mplus::PhysicalPoint center;center.Fill(0);
  Require(reference.backward->TransformPoint(reference.transform->TransformPoint(center)).EuclideanDistanceTo(center)>.1,
          "fixture must retain an independently optimized backward map");
  settings.quality.enabled=settings.quality.rollback=settings.quality.continueAfterRejection=true;
  settings.quality.checkpointScope="stage_pairs";settings.quality.spacingMM=4;
  settings.quality.minimumMappedFraction=.9;
  // Only the second backward attempt should fail coverage. Both maps roll back.
  settings.backwardStages={backFirst,bounded("bad_backward",5),bounded("after_rejection",0)};
  const auto result=run(settings,{first,bounded("bad_backward",.15),bounded("after_rejection",0)});
  Require(result.quality.size()==8,"paired checkpoint history missing");
  Require(result.quality[4].accepted&&!result.quality[5].accepted,"backward-only rejection not exercised");
  Require(result.returnedQuality.size()==2&&result.returnedQuality[0].checkpoint=="stage_pair_2:after_rejection","later pair not returned");
  Require(result.fallbacks.size()==1,"paired rollback reason missing");
  Require(result.reports.size()==3&&result.backwardReports.size()==3,"directional reports lost");
  Require(result.reports[1].checkpointRejected&&result.backwardReports[1].checkpointRejected,"both rejected attempts must be marked");
  for(const auto & p:mplus::ConvergenceProbes(image.GetPointer(),27)){
    Require(result.transform->TransformPoint(p).EuclideanDistanceTo(reference.transform->TransformPoint(p))<1e-10,"forward checkpoint not restored");
    Require(result.backward->TransformPoint(p).EuclideanDistanceTo(reference.backward->TransformPoint(p))<1e-10,"backward checkpoint was replaced by inverse forward");
  }
  auto config=mplus::ParseConfig({{"stages",{mplus::StageJson(first)}},{"backward_stages",{mplus::StageJson(backFirst)}},
    {"registration",{{"bidirectional",true},{"deformation_quality",mplus::QualityJson(settings.quality)}}}});
  mplus::ResolveConfig(config);Require(config.registration.quality.checkpointScope=="stage_pairs","scope roundtrip");
  const auto reject=[&](mplus::Config c){try{mplus::ResolveConfig(c);}catch(const std::exception &){return true;}return false;};
  auto invalid=config;invalid.registration.symmetric=true;Require(reject(invalid),"joint stage pairs accepted");
  invalid=config;invalid.registration.backwardStages[0].name="wrong";Require(reject(invalid),"mismatched names accepted");
  invalid=config;invalid.registration.backwardStages.push_back(backFirst);Require(reject(invalid),"unequal plans accepted");
  invalid=config;invalid.registration.backwardStages[0].convergence.enabled=true;invalid.registration.backwardStages[0].convergence.earlyStop=true;
  invalid.registration.backwardStages[0].bspline.type=mplus::NonrigidOptimizer::LBFGS;
  Require(reject(invalid),"unsupported backward stopping passed preflight");
  std::cout<<"paired stage commits, backward-only rejection, exact directional restoration, continuation and preflight PASS\n";
  return 0;
}catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
