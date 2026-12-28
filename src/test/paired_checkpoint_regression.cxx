#include "mplus/Config.h"
#include "flow_phantom.h"
#include <iostream>

void Require(bool ok,const char * message){if(!ok)throw std::runtime_error(message);}

int main(){try{
  Require(mplus::InsufficientMetricSupport("Too many samples map outside moving image buffer: 0 / 20"),"known ITK overlap failure not classified");
  Require(!mplus::InsufficientMetricSupport("unexpected allocation or implementation error"),"unexpected error misclassified as overlap");
  auto image=flow_phantom::Image(true);
  auto stage=mplus::DefaultStage(mplus::TransformKind::BSpline);
  mplus::RetrySettings invalidStep;invalidStep.stepScale=.5;bool noStep=false;
  try{mplus::RetryStage(stage,invalidStep);}catch(const std::invalid_argument &){noStep=true;}Require(noStep,"LBFGSB retry silently ignored a step multiplier");
  invalidStep.optimizer="rsgd";Require(mplus::RetryStage(stage,invalidStep).bspline.maximumStep==stage.bspline.maximumStep*.5,"RSGD retry step not applied");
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
  settings.budget.enabled=true;settings.budget.maximumAttempts=8;
  mplus::RetrySettings retry;retry.sampling=1;
  auto bad=bounded("bad_backward",.15);bad.retries={retry};settings.backwardStages[1].retries={retry};
  const auto result=run(settings,{first,bad,bounded("after_rejection",0)});
  Require(result.attempts.size()==4&&!result.attempts[1]["accepted"].get<bool>()&&!result.attempts[2]["accepted"].get<bool>(),"bounded retries/attempt decisions missing");
  Require(result.executionBudget["attempts"]==4,"attempt accounting lost across directions/retries");
  Require(result.quality.size()==10,"paired checkpoint history missing");
  Require(result.quality[4].accepted&&!result.quality[5].accepted,"backward-only rejection not exercised");
  Require(result.returnedQuality.size()==2&&result.returnedQuality[0].checkpoint=="stage_pair_2:after_rejection","later pair not returned");
  Require(result.fallbacks.size()==1,"paired rollback reason missing");
  Require(result.reports.size()==4&&result.backwardReports.size()==4,"directional reports lost");
  Require(result.reports[1].checkpointRejected&&result.backwardReports[1].checkpointRejected,"both rejected attempts must be marked");
  for(const auto & p:mplus::ConvergenceProbes(image.GetPointer(),27)){
    Require(result.transform->TransformPoint(p).EuclideanDistanceTo(reference.transform->TransformPoint(p))<1e-10,"forward checkpoint not restored");
    Require(result.backward->TransformPoint(p).EuclideanDistanceTo(reference.backward->TransformPoint(p))<1e-10,"backward checkpoint was replaced by inverse forward");
  }
  auto exhaustedSettings=settings;exhaustedSettings.budget.maximumAttempts=1;
  const auto exhausted=run(exhaustedSettings,{first,bad,bounded("after_rejection",0)});
  Require(exhausted.executionBudget["exhausted"]==true&&exhausted.attempts.size()==2,"global attempt exhaustion not explicit");
  for(const auto & p:mplus::ConvergenceProbes(image.GetPointer(),27)){
    Require(exhausted.transform->TransformPoint(p).EuclideanDistanceTo(reference.transform->TransformPoint(p))<1e-10,"budget exhaustion lost accepted forward");
    Require(exhausted.backward->TransformPoint(p).EuclideanDistanceTo(reference.backward->TransformPoint(p))<1e-10,"budget exhaustion lost accepted backward");
  }
  auto firstJson=mplus::StageJson(first),backJson=mplus::StageJson(backFirst);
  firstJson["optimizer"]["bounds_mm"]={.09,.11};backJson["optimizer"]["bounds_mm"]={.19,.21};
  auto config=mplus::ParseConfig({{"stages",{firstJson}},{"backward_stages",{backJson}},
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
