#pragma once
#include "mplus/Registration.h"
#include "mplus/DeformationQuality.h"
#include "mplus/TransformOps.h"
#include "mplus/SymmetricRegistration.h"
#include "mplus/SVFRegistration.h"
#include "mplus/AnatomicalInitialization.h"
#include <set>
namespace mplus
{
struct PairSettings
{
  bool bidirectional=false,computeInverse=false,symmetric=false;
  double inverseConsistencyWeight=0,consistencySpacingMM=4;
  InversionSettings inversion;
  DeformationQualitySettings quality;
  DebugSettings debug;
  AnatomicalInitializationSettings initialization;
  std::vector<ImageChannel> channels;
  std::vector<Stage> backwardStages;
};
// Shared by native execution and JSON preflight; no implicit pairing of unequal plans.
inline void ValidateCheckpointPlan(const PairSettings & settings,const std::vector<Stage> & stages)
{
  if(settings.quality.checkpointScope!="stage_pairs")return;
  if(!settings.bidirectional||settings.symmetric)throw std::invalid_argument("checkpoint_scope stage_pairs requires independent bidirectional registration");
  if(!settings.backwardStages.empty()){
    if(settings.backwardStages.size()!=stages.size())throw std::invalid_argument("stage_pairs requires equal forward/backward stage counts");
    std::set<std::string> names;
    for(std::size_t i=0;i<stages.size();++i)
      if(stages[i].name.empty()||stages[i].name!=settings.backwardStages[i].name||!names.insert(stages[i].name).second)
        throw std::invalid_argument("stage_pairs requires unique matching forward/backward stage names in the same order");
  }
}
// Existing Registration remains the unidirectional implementation and default.
template<class TImage=itk::Image<float,3>>
class PairRegistration : public Registration<TImage>
{
  using Base=Registration<TImage>;
public:
  using LabelImageType=typename Base::LabelImageType;
  struct Result : Base::Result
  {
    TransformType::Pointer backward,inverse;
    DoubleField::Pointer velocity,backwardVelocity;
    std::vector<FlowArtifacts> flows;
    std::vector<DeformationQualityReport> quality,returnedQuality;
    std::vector<std::string> fallbacks;
    std::vector<LevelReport> backwardReports;
    InversionReport inversion;
    std::vector<ConsistencyReport> consistency;
    std::string backwardKind="not_requested";
    HistoryJson initialization=HistoryJson::object();
  };
  void SetChannels(const std::vector<ImageChannel> & channels){Base::SetChannels(channels);settings.channels=Base::GetChannels();}
  void SetPairSettings(const PairSettings & s) { settings=s;SetChannels(settings.channels); }
  void SetFixedImage(const TImage * x) { fixed=x; Base::SetFixedImage(x); }
  void SetMovingImage(const TImage * x) { moving=x; Base::SetMovingImage(x); }
  void SetFixedLabels(const LabelImageType * x) { fixedLabels=x; Base::SetFixedLabels(x); }
  void SetMovingLabels(const LabelImageType * x) { movingLabels=x; Base::SetMovingLabels(x); }
  void SetInitialTransform(const TransformType * x) { initial=x; Base::SetInitialTransform(x); }
  void SetInitialLinearTransform(const LinearTransform * x) { SetInitialTransform(x); }
  void SetInitialLandmarks(const std::vector<PointType> & f,const std::vector<PointType> & m)
  { fp=f;mp=m;Base::SetInitialLandmarks(f,m); }
  void SetBackwardRegularizationWeights(const BSplineRegularizer::WeightImage * x) { backwardWeights=x; }
  void SetBackwardRegularizationLabels(const BSplineRegularizer::LabelImage * x) { backwardLabels=x; }
  void SetRegularizationWeights(const BSplineRegularizer::WeightImage * x) { forwardWeights=x;Base::SetRegularizationWeights(x); }
  void SetRegularizationLabels(const BSplineRegularizer::LabelImage * x) { forwardLabels=x;Base::SetRegularizationLabels(x); }
  Result Run() const
  {
    if(settings.debug.enabled)
    {
      if(!fixed||!moving)throw std::invalid_argument("debug requires fixed and moving images");
      settings.debug.Validate();auto copy=*this;copy.settings.debug.enabled=false;std::shared_ptr<DebugSnapshots<TImage>> sink;
      try{auto historySettings=settings.debug;if(historySettings.configuration.empty()){historySettings.configuration={{"source","C++ typed settings; stage metadata"},{"symmetric",settings.symmetric},{"bidirectional",settings.bidirectional}};for(const auto & stage:Base::GetStages())historySettings.configuration["stages"].push_back(HistoryStageMetadata(stage));}sink=std::make_shared<DebugSnapshots<TImage>>(historySettings);sink->AddDomain("forward",fixed,moving,fixedLabels,movingLabels);if(settings.symmetric||settings.bidirectional)sink->AddDomain("backward",moving,fixed,movingLabels,fixedLabels);}
      catch(const std::invalid_argument &){throw;}
      catch(const std::exception & e){std::cerr<<"Mplus debug output disabled before optimization: "<<e.what()<<'\n';sink.reset();return copy.Run();}
      for(unsigned i=0;i<settings.channels.size();++i){const auto & c=settings.channels[i];const auto prefix="channel_"+std::to_string(i)+"_";sink->AddInput(prefix+"fixed",c.fixed.GetPointer());sink->AddInput(prefix+"moving",c.moving.GetPointer());sink->AddInput(prefix+"fixed_mask",c.fixedMask.GetPointer());sink->AddInput(prefix+"moving_mask",c.movingMask.GetPointer());}
      copy.SetDebugObserver(sink->Observer("forward"));
      if(settings.symmetric||settings.bidirectional)copy.backwardDebug=sink->Observer("backward");
      auto identity=itk::IdentityTransform<double,3>::New();sink->Emit("forward",initial?initial.GetPointer():identity.GetPointer(),"initialization",0,0,NAN,"initialization");
      Result result;try{result=copy.Run();}catch(const std::exception & e){sink->Fail(e.what());throw;}const auto finishDirection=[&](const std::string & direction,const TransformType * t,const auto & reports){HistoryJson metadata={{"objective_source","last nonrejected level report; no extra evaluation"}};double value=NAN;for(auto r=reports.rbegin();r!=reports.rend();++r)if(!r->checkpointRejected){value=r->objectiveAtReturnedParameters?r->value:NAN;metadata["objective_matches_returned_state"]=r->objectiveAtReturnedParameters;metadata["backend"]=r->execution;metadata["stop"]=r->stopCondition;metadata["diagnostics_match_returned_state"]=r->diagnosticsAtReturnedParameters;if(r->diagnosticsAtReturnedParameters)metadata["metric_diagnostics"]=r->metricDiagnostics;break;}sink->Emit(direction,t,"returned",0,0,value,"termination",metadata);};finishDirection("forward",result.transform,result.reports);
      if(result.backward)finishDirection("backward",result.backward,result.backwardReports);
      sink->Finish();return result;
    }
    settings.initialization.Validate();
    if(settings.initialization.strategy!="legacy"){
      auto copy=*this;copy.settings.initialization.strategy="legacy";HistoryJson report;
      const bool explicitState=initial||!fp.empty();
      if(explicitState&&!fixedLabels&&!movingLabels)report={{"requested",settings.initialization.strategy},{"selected",initial?"explicit_transform":"explicit_landmarks"},{"reason","explicit initial state takes precedence"}};
      else{
        auto selectionSettings=settings.initialization;if(explicitState){selectionSettings.strategy="image";selectionSettings.iterations=0;}
        const auto selected=SelectAnatomicalInitializer(fixed.GetPointer(),moving.GetPointer(),fixedLabels.GetPointer(),movingLabels.GetPointer(),selectionSettings);report=selected.report;
        if(!selected.guidanceUsable){
          const auto needsLabels=[](const auto & stages){return std::any_of(stages.begin(),stages.end(),[](const auto & s){return (s.method=="roi_surface"&&s.roiSurface.onMissing=="error")||s.metric.label.kappa||s.metric.label.kappaDerivative||s.metric.dice.Enabled()||(s.metric.sampler==MetricSettings::Sampler::Anatomical&&s.metric.samplerBoundaryFraction>0);});};
          const bool required=!settings.quality.tissues.empty()||settings.quality.maximumBoneCompressedFraction<1||settings.quality.maximumBoneMeanStrain<1e30||needsLabels(Base::GetStages())||needsLabels(settings.backwardStages);
          if(required)throw std::invalid_argument("unusable paired ROIs are required by explicit metric/quality settings: "+report.value("fallback_reason",std::string()));
          copy.SetFixedLabels(nullptr);copy.SetMovingLabels(nullptr);report["guidance_fallback"]="unusable paired labels omitted from image-only path";
        }else{copy.SetFixedLabels(selected.fixedLabels);copy.SetMovingLabels(selected.movingLabels);}
        if(explicitState){report["requested"]=settings.initialization.strategy;report["selected"]=initial?"explicit_transform":"explicit_landmarks";report["reason"]="explicit initial state takes precedence";report.erase("transform");}
        else{copy.SetInitialTransform(selected.transform);if(Base::GetDebugObserver())Base::GetDebugObserver()(selected.transform,"initializer",0,0,NAN,"initialization_selected",report);}
      }
      auto result=copy.Run();result.initialization=std::move(report);return result;
    }
    if(!std::isfinite(settings.inverseConsistencyWeight) || settings.inverseConsistencyWeight<0 ||
       !std::isfinite(settings.consistencySpacingMM) || settings.consistencySpacingMM<=0 ||
       (!settings.symmetric && settings.inverseConsistencyWeight!=0))
      throw std::invalid_argument("inverse consistency requires symmetric registration and valid weight/spacing");
    settings.quality.Validate();
    ValidateCheckpointPlan(settings,Base::GetStages());
    const auto & forwardStages=Base::GetStages();
    const auto hasSurface=[](const auto & plan){return std::any_of(plan.begin(),plan.end(),[](const auto & s){return s.method=="roi_surface";});};
    if((settings.bidirectional||settings.symmetric)&&(hasSurface(forwardStages)||hasSurface(settings.backwardStages)))
      throw std::invalid_argument("roi_surface currently requires independent forward registration");
    auto backwardStages=settings.backwardStages.empty() ? forwardStages:settings.backwardStages;
    if(settings.backwardStages.empty())for(auto & stage:backwardStages)for(auto & term:stage.metric.physical)if(term.kind=="landmark")std::swap(term.fixedPoints,term.movingPoints);
    auto backwardChannels=settings.channels;for(auto & c:backwardChannels){if((settings.symmetric||settings.bidirectional)&&c.weights&&!c.backwardWeights)throw std::invalid_argument("bidirectional channel weights require separate moving-space backward_weights");c=c.Reverse();}
    if(settings.quality.rollback)return RunWithRollback();
    if((settings.bidirectional || settings.symmetric) && settings.backwardStages.empty())
      for(const auto & s:forwardStages)
        if(s.regularization.Enabled() && ((forwardWeights && !backwardWeights) || (forwardLabels && !backwardLabels) ||
           !s.regularization.weightImage.empty() || !s.regularization.labelImage.empty()))
          throw std::invalid_argument("bidirectional regularization requires separate backward-space priors/stages");
    const auto hasFlow=[](const auto & plan){return std::any_of(plan.begin(),plan.end(),[](const auto & s){return s.kind==TransformKind::SVF;});};
    const bool forwardFlow=hasFlow(forwardStages),backwardFlow=hasFlow(backwardStages);
    const auto runDirection=[&](const TImage * ref,const TImage * src,const auto * rl,const auto * sl,
      const auto * weights,const auto * labels,const auto & plan,const TransformType * init,
      const auto & landmarksRef,const auto & landmarksSrc)
    {
      const auto first=std::find_if(plan.begin(),plan.end(),[](const auto & s){return s.kind==TransformKind::SVF;});
      if(first==plan.end() || first+1!=plan.end())throw std::invalid_argument("SVF must be a single final stage");
      typename Base::Result prefix;TransformType::ConstPointer upstream=init;
      if(first!=plan.begin())
      {
        Base registration;registration.SetFixedImage(ref);registration.SetMovingImage(src);registration.SetFixedLabels(rl);registration.SetMovingLabels(sl);
        registration.SetChannels(ref==fixed.GetPointer()?settings.channels:backwardChannels);registration.SetDebugObserver(ref==fixed.GetPointer()?Base::GetDebugObserver():backwardDebug);
        registration.SetInitialTransform(init);registration.SetInitialLandmarks(landmarksRef,landmarksSrc);registration.SetRegularizationWeights(weights);registration.SetRegularizationLabels(labels);
        for(auto i=plan.begin();i!=first;++i)registration.AddStage(*i);prefix=registration.Run();upstream=prefix.transform;
      }
      else if(!landmarksRef.empty())throw std::invalid_argument("SVF landmarks require a preceding linear stage or explicit initial transform");
      TransformType::Pointer reverse;
      if(upstream){auto inverse=InvertTransform(upstream,ref,FlowGrid::Padded(src,first->svf.paddingMM).geometry.GetPointer(),settings.inversion);if(!inverse.transform)throw std::invalid_argument("SVF upstream inversion: "+inverse.report.status);reverse=inverse.transform;}
      auto result=RegisterFlow(ref,src,*first,static_cast<const Stage *>(nullptr),rl,sl,weights,labels,
        static_cast<const BSplineRegularizer::WeightImage *>(nullptr),static_cast<const BSplineRegularizer::LabelImage *>(nullptr),0.,settings.consistencySpacingMM,upstream.GetPointer(),reverse.GetPointer(),ref==fixed.GetPointer()?Base::GetDebugObserver():backwardDebug,{},ref==fixed.GetPointer()?settings.channels:backwardChannels);
      result.forward.reports.insert(result.forward.reports.begin(),prefix.reports.begin(),prefix.reports.end());
      result.forward.fits=prefix.fits;return result;
    };
    if(settings.quality.enabled && (settings.quality.maximumBoneCompressedFraction<1 || settings.quality.maximumBoneMeanStrain<1e30))
    {
      if(!forwardLabels && !fixedLabels)throw std::invalid_argument("deformation_quality requires fixed-space bone labels");
      if((settings.bidirectional || settings.symmetric) && !backwardLabels && !movingLabels)
        throw std::invalid_argument("deformation_quality requires moving-space bone labels for the backward map");
    }
    Result out;
    if(settings.symmetric && (forwardFlow || backwardFlow))
    {
      if(forwardStages.size()!=1 || backwardStages.size()!=1 || !forwardFlow || !backwardFlow)
        throw std::invalid_argument("symmetric SVF requires one SVF stage per direction");
      if(!fp.empty())throw std::invalid_argument("symmetric SVF landmarks require an explicit initial transform");
      TransformType::Pointer reverse;
      if(initial){auto inverse=InvertTransform(initial,fixed,FlowGrid::Padded(moving,backwardStages.front().svf.paddingMM).geometry.GetPointer(),settings.inversion);if(!inverse.transform)throw std::invalid_argument("symmetric SVF upstream inversion: "+inverse.report.status);reverse=inverse.transform;}
      auto result=RegisterFlow(fixed.GetPointer(),moving.GetPointer(),forwardStages.front(),&backwardStages.front(),fixedLabels.GetPointer(),movingLabels.GetPointer(),forwardWeights.GetPointer(),forwardLabels.GetPointer(),backwardWeights.GetPointer(),backwardLabels.GetPointer(),settings.inverseConsistencyWeight,settings.consistencySpacingMM,initial.GetPointer(),reverse.GetPointer(),Base::GetDebugObserver(),backwardDebug,settings.channels,backwardChannels);
      static_cast<typename Base::Result &>(out)=result.forward;out.backward=result.backward.transform;out.backwardReports=result.backward.reports;
      out.inverse=result.forwardFlow.inverse;out.velocity=result.forwardFlow.velocity;out.backwardVelocity=result.backwardFlow.velocity;
      out.flows={result.forwardFlow,result.backwardFlow};out.consistency=result.consistency;out.backwardKind="symmetric_jointly_optimized";
    }
    else if(settings.symmetric)
    {
      if(forwardStages.size()!=1 || backwardStages.size()!=1)
        throw std::invalid_argument("symmetric registration currently supports one B-spline stage per direction, with multiresolution levels");
      const auto result=RegisterSymmetric(fixed.GetPointer(),moving.GetPointer(),forwardStages.front(),backwardStages.front(),
        fixedLabels.GetPointer(),movingLabels.GetPointer(),forwardWeights.GetPointer(),forwardLabels.GetPointer(),
        backwardWeights.GetPointer(),backwardLabels.GetPointer(),settings.inverseConsistencyWeight,
        settings.consistencySpacingMM,initial.GetPointer(),fp,mp,Base::GetDebugObserver(),backwardDebug,settings.channels,backwardChannels);
      static_cast<typename Base::Result &>(out)=result.forward;
      out.backward=result.backward.transform;out.backwardReports=result.backward.reports;
      out.consistency=result.consistency;out.backwardKind="symmetric_jointly_optimized";
    }
    else
    {
      if(forwardFlow)
      {
        const auto result=runDirection(fixed.GetPointer(),moving.GetPointer(),fixedLabels.GetPointer(),movingLabels.GetPointer(),forwardWeights.GetPointer(),forwardLabels.GetPointer(),forwardStages,initial.GetPointer(),fp,mp);
        static_cast<typename Base::Result &>(out)=result.forward;out.velocity=result.forwardFlow.velocity;out.inverse=result.forwardFlow.inverse;out.flows.push_back(result.forwardFlow);
      }
      else static_cast<typename Base::Result &>(out)=Base::Run();
      if(settings.bidirectional)
      {
        if(backwardFlow)
        {
          TransformType::Pointer init;
          if(backwardInitial)init=backwardInitial->Clone();
          else if(initial){const auto inverse=InvertTransform(initial,fixed,FlowGrid::Padded(moving,backwardStages.back().svf.paddingMM).geometry.GetPointer(),settings.inversion);if(!inverse.transform)throw std::invalid_argument("backward initialization: "+inverse.report.status);init=inverse.transform;}
          const auto result=runDirection(moving.GetPointer(),fixed.GetPointer(),movingLabels.GetPointer(),fixedLabels.GetPointer(),backwardWeights.GetPointer(),backwardLabels.GetPointer(),backwardStages,init.GetPointer(),mp,fp);
          out.backward=result.forward.transform;out.backwardReports=result.forward.reports;out.backwardVelocity=result.forwardFlow.velocity;out.flows.push_back(result.forwardFlow);
        }
        else
        {
        Base reverse;reverse.SetChannels(backwardChannels);reverse.SetDebugObserver(backwardDebug); reverse.SetFixedImage(moving);reverse.SetMovingImage(fixed);
        reverse.SetFixedLabels(movingLabels);reverse.SetMovingLabels(fixedLabels);
        reverse.SetRegularizationWeights(backwardWeights);reverse.SetRegularizationLabels(backwardLabels);
        if(backwardInitial)reverse.SetInitialTransform(backwardInitial);
        else if(initial)
        {
          const auto inverse=InvertTransform(initial,fixed,moving,settings.inversion);
          if(!inverse.transform) throw std::invalid_argument("backward initialization: "+inverse.report.status);
          reverse.SetInitialTransform(inverse.transform);
        }
        if(!fp.empty()) reverse.SetInitialLandmarks(mp,fp);
        for(const auto & s:backwardStages)reverse.AddStage(s);
        auto r=reverse.Run();out.backward=r.transform;out.backwardReports=r.reports;
        }
        out.backwardKind="independently_optimized";
      }
    }
    if(settings.quality.enabled)
    {
      const auto assess=[&](const TransformType * t,const TImage * domain,const LabelImageType * labels,const std::string & direction){
        auto report=EvaluateDeformationQuality(t,domain,settings.quality,labels,direction,direction=="forward"?movingLabels.GetPointer():fixedLabels.GetPointer(),direction=="forward"?moving.GetPointer():fixed.GetPointer());
        out.quality.push_back(report);if(settings.quality.reject)RequireDeformationQuality(report);
      };
      assess(out.transform,fixed,!settings.quality.tissues.empty()?fixedLabels.GetPointer():(forwardLabels?forwardLabels.GetPointer():fixedLabels.GetPointer()),"forward");
      if(out.backward)assess(out.backward,moving,!settings.quality.tissues.empty()?movingLabels.GetPointer():(backwardLabels?backwardLabels.GetPointer():movingLabels.GetPointer()),"backward");
    }
    if(settings.quality.rejectOptimizerFailures){bool failed=false;for(const auto * reports:{&out.reports,&out.backwardReports})for(const auto & r:*reports)failed=failed||(!r.checkpointRejected&&OptimizerFailed(r.stopCondition));if(failed){for(auto & q:out.quality){q.accepted=false;q.reason+="; optimizer failure";}if(settings.quality.enabled&&settings.quality.reject)throw std::runtime_error("registration rejected: optimizer failure");}}
    out.returnedQuality=out.quality;
    if(out.inverse && forwardFlow){out.inversion.method="integrated_negative_velocity";out.inversion.status="accepted_sampled_topology_and_round_trip";}
    if(settings.computeInverse && !out.inverse)
    {
      const auto inverse=InvertTransform(out.transform,fixed,moving,settings.inversion);
      out.inverse=inverse.transform;out.inversion=inverse.report;
    }
    return out;
  }

private:
  Result RunWithRollback() const
  {
    if(!fixed||!moving||Base::GetStages().empty())throw std::invalid_argument("quality rollback requires images and stages");
    if(!settings.quality.tissues.empty() && (!fixedLabels||!movingLabels))throw std::invalid_argument("ROI rollback requires corresponding labels");
    Result accepted;bool haveAccepted=false;std::vector<DeformationQualityReport> history;
    const auto assess=[&](Result & candidate,const std::string & checkpoint){
      bool ok=true;const auto start=history.size();
      auto evaluate=[&](const TransformType * t,const TImage * domain,const LabelImageType * labels,const LabelImageType * other,const std::string & direction){
        auto q=EvaluateDeformationQuality(t,domain,settings.quality,labels,direction,other,direction=="forward"?moving.GetPointer():fixed.GetPointer());q.checkpoint=checkpoint;ok=ok&&q.accepted;history.push_back(q);
      };
      evaluate(candidate.transform,fixed,!settings.quality.tissues.empty()?fixedLabels.GetPointer():(forwardLabels?forwardLabels.GetPointer():fixedLabels.GetPointer()),movingLabels,"forward");
      if(settings.symmetric||settings.bidirectional){if(!candidate.backward)return false;evaluate(candidate.backward,moving,!settings.quality.tissues.empty()?movingLabels.GetPointer():(backwardLabels?backwardLabels.GetPointer():movingLabels.GetPointer()),fixedLabels,"backward");}
      std::string rejection;
      if(settings.quality.rejectOptimizerFailures)for(const auto * reports:{&candidate.reports,&candidate.backwardReports})for(const auto & r:*reports)if(!r.checkpointRejected&&OptimizerFailed(r.stopCondition))rejection="optimizer failure";
      std::vector<DeformationQualityReport> current(history.begin()+start,history.end());
      if(ok&&rejection.empty()&&settings.quality.preserveROIQuality&&!accepted.returnedQuality.empty()&&ROIQualityRegressed(current,accepted.returnedQuality,settings.quality.roiQualityTolerance))rejection="ROI quality regressed from best acceptable checkpoint";
      if(!rejection.empty()){ok=false;for(std::size_t i=start;i<history.size();++i){history[i].accepted=false;history[i].reason+="; "+rejection;}}
      if(ok)candidate.returnedQuality=std::move(current);
      return ok;
    };
    accepted.transform=itk::CompositeTransform<double,3>::New();
    if(initial)accepted.transform->AddTransform(initial->Clone());else accepted.transform->AddTransform(itk::IdentityTransform<double,3>::New());
    if(settings.symmetric||settings.bidirectional)
    {
      auto inv=InvertTransform(accepted.transform,fixed,moving,settings.inversion);
      accepted.backward=inv.transform;accepted.backwardKind="initialization_inverse";
    }
    haveAccepted=assess(accepted,"initialization");
    const bool paired=settings.quality.checkpointScope=="stage_pairs";
    const bool atomic=settings.symmetric||(settings.bidirectional&&!paired);
    const auto & stages=Base::GetStages();const std::size_t count=atomic?1:stages.size();
    for(std::size_t i=0;i<count;++i)
    {
      PairRegistration child;auto configuration=settings;configuration.quality.enabled=false;configuration.quality.rollback=false;configuration.quality.checkpointScope="pipeline";configuration.quality.preserveROIQuality=false;configuration.quality.continueAfterRejection=false;configuration.quality.rejectOptimizerFailures=false;configuration.computeInverse=false;
      if(paired&&!settings.backwardStages.empty())configuration.backwardStages={settings.backwardStages[i]};
      child.SetDebugObserver(Base::GetDebugObserver());child.backwardDebug=backwardDebug;
      child.SetPairSettings(configuration);child.SetFixedImage(fixed);child.SetMovingImage(moving);child.SetFixedLabels(fixedLabels);child.SetMovingLabels(movingLabels);
      child.SetRegularizationWeights(forwardWeights);child.SetRegularizationLabels(forwardLabels);child.SetBackwardRegularizationWeights(backwardWeights);child.SetBackwardRegularizationLabels(backwardLabels);
      if(i==0){child.SetInitialTransform(initial);if(!fp.empty())child.SetInitialLandmarks(fp,mp);}else{child.SetInitialTransform(accepted.transform);if(paired)child.backwardInitial=accepted.backward;}
      if(atomic)for(const auto & stage:stages)child.AddStage(stage);else child.AddStage(stages[i]);
      const std::string checkpoint=atomic?"joint_final":(paired?"stage_pair_":"stage_")+std::to_string(i)+":"+stages[i].name;
      Result candidate;std::string failure;
      try{candidate=child.Run();if(!assess(candidate,checkpoint))failure="anatomical criteria rejected "+checkpoint;}
      catch(const std::runtime_error & e){failure=e.what();if(failure.find("SVF rejected:")!=0&&failure.find("ROI surface rejected:")!=0)throw;}
      if(!failure.empty())
      {
        if(!haveAccepted)throw std::runtime_error("quality rollback: no acceptable checkpoint; "+failure);
        for(auto & r:candidate.reports){r.checkpointRejected=true;r.diagnosticsAtReturnedParameters=false;accepted.reports.push_back(r);}
        for(auto & r:candidate.backwardReports){r.checkpointRejected=true;r.diagnosticsAtReturnedParameters=false;accepted.backwardReports.push_back(r);}
        if(Base::GetDebugObserver()){if(candidate.transform)Base::GetDebugObserver()(candidate.transform,checkpoint,0,0,NAN,"rejected_stage",{{"rejected",true},{"reason",failure}});Base::GetDebugObserver()(accepted.transform,checkpoint,0,0,NAN,"rollback",{{"reason",failure}});}
        if(backwardDebug&&accepted.backward){if(candidate.backward)backwardDebug(candidate.backward,checkpoint,0,0,NAN,"rejected_stage",{{"rejected",true},{"reason",failure}});backwardDebug(accepted.backward,checkpoint,0,0,NAN,"rollback",{{"reason",failure}});}
        accepted.fallbacks.push_back("rollback from "+checkpoint+" to last acceptable checkpoint: "+failure);
        if(settings.quality.continueAfterRejection && !atomic && i+1<count)continue;
        break;
      }
      if(i && !atomic){candidate.reports.insert(candidate.reports.begin(),accepted.reports.begin(),accepted.reports.end());candidate.backwardReports.insert(candidate.backwardReports.begin(),accepted.backwardReports.begin(),accepted.backwardReports.end());candidate.fits.insert(candidate.fits.begin(),accepted.fits.begin(),accepted.fits.end());candidate.fallbacks.insert(candidate.fallbacks.begin(),accepted.fallbacks.begin(),accepted.fallbacks.end());}
      accepted=std::move(candidate);haveAccepted=true;
    }
    if(!haveAccepted)throw std::runtime_error("quality rollback: no acceptable transformation");
    accepted.quality=std::move(history);
    if(settings.computeInverse && !accepted.inverse){auto inv=InvertTransform(accepted.transform,fixed,moving,settings.inversion);accepted.inverse=inv.transform;accepted.inversion=inv.report;}
    return accepted;
  }
  PairSettings settings;
  DebugObserver backwardDebug;
  typename TImage::ConstPointer fixed,moving;
  typename LabelImageType::ConstPointer fixedLabels,movingLabels;
  TransformType::ConstPointer initial,backwardInitial;
  BSplineRegularizer::WeightImage::ConstPointer forwardWeights,backwardWeights;
  BSplineRegularizer::LabelImage::ConstPointer forwardLabels,backwardLabels;
  std::vector<PointType> fp,mp;
};
} // namespace mplus
