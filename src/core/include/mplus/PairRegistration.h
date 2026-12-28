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
  double inverseConsistencyWeight=0,inverseConsistencyFixedWeight=-1,inverseConsistencyMovingWeight=-1,consistencySpacingMM=4;
  InversionSettings inversion;
  ExecutionLimits budget;
  DeformationQualitySettings quality;
  DebugSettings debug;
  AnatomicalInitializationSettings initialization;
  std::vector<ImageChannel> channels;
  std::vector<Stage> backwardStages;
};
inline bool InsufficientMetricSupport(const std::string & reason){
  return reason.find("NC requires nonconstant moving intensities")!=std::string::npos
      || reason.find("Too many samples map outside moving image buffer")!=std::string::npos
      || reason.find("All samples map outside moving image buffer")!=std::string::npos
      || reason.find("Joint PDF summed to zero")!=std::string::npos
      || reason.find("CUDA MSE: too many samples outside moving image buffer")!=std::string::npos
      || reason.find("CUDA Mattes: too many samples outside moving image buffer")!=std::string::npos;
}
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
  PairRegistration(){Base::SetManagedStagePolicy(true);}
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
    HistoryJson initialization=HistoryJson::object(),attempts=HistoryJson::array(),executionBudget=HistoryJson::object();
  };
  void SetChannels(const std::vector<ImageChannel> & channels){Base::SetChannels(channels);settings.channels=Base::GetChannels();}
  void SetPairSettings(const PairSettings & s) { settings=s;SetChannels(settings.channels); }
  void SetFixedImage(const TImage * x) { fixed=x; Base::SetFixedImage(x); }
  void SetMovingImage(const TImage * x) { moving=x; Base::SetMovingImage(x); }
  void SetFixedLabels(const LabelImageType * x) { fixedLabels=x; Base::SetFixedLabels(x); }
  void SetMovingLabels(const LabelImageType * x) { movingLabels=x; Base::SetMovingLabels(x); }
  void SetInitialTransform(const TransformType * x) { initial=x; Base::SetInitialTransform(x); }
  void SetBackwardInitialTransform(const TransformType * x){backwardInitial=x;}
  void SetInitialLinearTransform(const LinearTransform * x) { SetInitialTransform(x); }
  void SetInitialLandmarks(const std::vector<PointType> & f,const std::vector<PointType> & m)
  { fp=f;mp=m;Base::SetInitialLandmarks(f,m); }
  void SetBackwardRegularizationWeights(const BSplineRegularizer::WeightImage * x) { backwardWeights=x; }
  void SetBackwardRegularizationLabels(const BSplineRegularizer::LabelImage * x) { backwardLabels=x; }
  void SetRegularizationWeights(const BSplineRegularizer::WeightImage * x) { forwardWeights=x;Base::SetRegularizationWeights(x); }
  void SetRegularizationLabels(const BSplineRegularizer::LabelImage * x) { forwardLabels=x;Base::SetRegularizationLabels(x); }
  Result Run() const
  {
    ExecutionBudgetScope scope(settings.budget);
    auto result=RunImpl();
    if(scope.owner)result.executionBudget=activeExecutionBudget->Report();
    return result;
  }
private:
  Result RunImpl() const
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
      Result result;try{result=copy.Run();}catch(const std::exception & e){sink->Fail(e.what());throw;}const auto finishDirection=[&](const std::string & direction,const TransformType * t,const auto & reports){HistoryJson metadata={{"objective_source","last nonrejected level report; no extra evaluation"}};double value=NAN;for(auto r=reports.rbegin();r!=reports.rend();++r)if(!r->checkpointRejected){value=r->objectiveAtReturnedParameters?r->value:NAN;metadata["objective_matches_returned_state"]=r->objectiveAtReturnedParameters;metadata["backend"]=r->execution;metadata["stop"]=r->stopCondition;metadata["diagnostics_match_returned_state"]=r->diagnosticsAtReturnedParameters;if(r->diagnosticsAtReturnedParameters)metadata["metric_diagnostics"]=r->metricDiagnostics;break;}const TransformType * native=t;for(const auto & flow:result.flows)if(flow.forward.GetPointer()==t&&flow.nativeHistory){native=flow.nativeHistory;metadata.update(flow.historyMetadata);break;}sink->Emit(direction,native,"returned",0,0,value,"termination",metadata);};finishDirection("forward",result.transform,result.reports);
      if(result.backward)finishDirection("backward",result.backward,result.backwardReports);
      sink->Finish();return result;
    }
    settings.initialization.Validate();
    if(settings.budget.enabled&&!settings.quality.rollback&&!attemptChild)throw std::invalid_argument("execution budget requires managed quality rollback");
    for(const auto * plan:{&Base::GetStages(),&settings.backwardStages})for(const auto & stage:*plan){
      if(!attemptChild&&stage.convergence.earlyStop&&stage.convergence.action=="retry"&&stage.retries.empty())throw std::invalid_argument("retry stopping action needs finite declared recovery alternatives");
      if(stage.requiredROIs&&(!fixedLabels||!movingLabels))throw std::invalid_argument("stage requires paired ROIs: "+stage.name);
      if(stage.qualityOverride&&(!stage.qualityOverride->enabled||!stage.qualityOverride->reject||!stage.qualityOverride->rollback))throw std::invalid_argument("stage quality must retain enabled/reject/rollback");
      if((!stage.retries.empty()||stage.qualityOverride)&&(settings.symmetric||settings.bidirectional)&&settings.quality.checkpointScope!="stage_pairs"&&Base::GetStages().size()!=1)throw std::invalid_argument("multistage bidirectional recovery/quality overrides require independent stage_pairs");
      if((!stage.retries.empty()||stage.qualityOverride)&&!settings.quality.rollback)throw std::invalid_argument("stage recovery/quality overrides require global enabled/reject/rollback QC");
      if(!stage.retries.empty()&&!settings.budget.enabled)throw std::invalid_argument("recovery requires an explicit shared execution budget");
      if(!stage.retries.empty()&&!settings.channels.empty())throw std::invalid_argument("recovery with image channels is unsupported until channel alternatives are declared");
      ValidateOptimizerCompatibility(stage,settings.symmetric);
    }
    if(settings.initialization.strategy!="legacy"){
      auto copy=*this;copy.settings.initialization.strategy="legacy";HistoryJson report;
      const bool explicitState=initial||!fp.empty();
      if(explicitState&&!fixedLabels&&!movingLabels)report={{"requested",settings.initialization.strategy},{"selected",initial?"explicit_transform":"explicit_landmarks"},{"reason","explicit initial state takes precedence"}};
      else{
        auto selectionSettings=settings.initialization;if(explicitState){selectionSettings.strategy="image";selectionSettings.iterations=0;}
        if(activeExecutionBudget)activeExecutionBudget->Attempt();
        EmitProgress(Base::GetProgressObserver(),"initializer","initialization_start");
        const auto selected=SelectAnatomicalInitializer(fixed.GetPointer(),moving.GetPointer(),fixedLabels.GetPointer(),movingLabels.GetPointer(),selectionSettings);report=selected.report;
        if(!selected.guidanceUsable){
          const auto needsLabels=[](const auto & stages){return std::any_of(stages.begin(),stages.end(),[](const auto & s){return (s.method=="roi_surface"&&s.roiSurface.onMissing=="error")||s.metric.label.kappa||s.metric.label.kappaDerivative||s.metric.dice.Enabled()||(s.metric.sampler==MetricSettings::Sampler::Anatomical&&s.metric.samplerBoundaryFraction>0);});};
          const bool required=!settings.quality.tissues.empty()||settings.quality.maximumBoneCompressedFraction<1||settings.quality.maximumBoneMeanStrain<1e30||needsLabels(Base::GetStages())||needsLabels(settings.backwardStages);
          if(required)throw std::invalid_argument("unusable paired ROIs are required by explicit metric/quality settings: "+report.value("fallback_reason",std::string()));
          copy.SetFixedLabels(nullptr);copy.SetMovingLabels(nullptr);report["guidance_fallback"]="unusable paired labels omitted from image-only path";
        }else{copy.SetFixedLabels(selected.fixedLabels);copy.SetMovingLabels(selected.movingLabels);}
        if(explicitState){report["requested"]=settings.initialization.strategy;report["selected"]=initial?"explicit_transform":"explicit_landmarks";report["reason"]="explicit initial state takes precedence";report.erase("transform");}
        else{copy.SetInitialTransform(selected.transform);
          if((settings.bidirectional||settings.symmetric)&&!backwardInitial){if(activeExecutionBudget)activeExecutionBudget->Attempt();EmitProgress(DirectionalProgress(Base::GetProgressObserver(),"backward"),"initializer","initialization_start");const auto reverse=SelectAnatomicalInitializer(moving.GetPointer(),fixed.GetPointer(),movingLabels.GetPointer(),fixedLabels.GetPointer(),selectionSettings);copy.backwardInitial=reverse.transform;report["backward"]=reverse.report;EmitProgress(DirectionalProgress(Base::GetProgressObserver(),"backward"),"initializer","initialization_end");}
          if(Base::GetDebugObserver())Base::GetDebugObserver()(selected.transform,"initializer",0,0,NAN,"initialization_selected",report);}
      }
      EmitProgress(Base::GetProgressObserver(),"initializer","initialization_end");
      auto result=copy.Run();if(result.initialization.contains("roi_surface_seed"))report["roi_surface_seed"]=result.initialization["roi_surface_seed"];result.initialization=std::move(report);return result;
    }
    if(settings.initialization.roiSurfaceSeed){
      if(settings.symmetric||settings.bidirectional)throw std::invalid_argument("ROI-surface seed currently supports independent forward CPU anatomy; swap inputs for a separate reverse anatomical run; other bidirectional image workflows remain supported");
      if(!settings.quality.enabled||!settings.quality.reject||!settings.quality.rollback||!settings.budget.enabled)throw std::invalid_argument("ROI-surface seed requires enabled/reject/rollback QC and shared execution budget");
      auto copy=*this;copy.settings.initialization.roiSurfaceSeed=false;
      if(!initial&&settings.initialization.strategy=="legacy"){
        copy.settings.initialization.strategy="auto";copy.settings.initialization.roiSurfaceSeed=true;return copy.Run();
      }
      HistoryJson selection={{"requested",true},{"status","skipped"},{"reason","paired ROIs unavailable"}};
      if(fixedLabels&&movingLabels){
        std::vector<Stage> plan;bool inserted=false;
        for(const auto & stage:Base::GetStages()){
          if(!inserted&&stage.kind==TransformKind::BSpline&&stage.method=="image"){
            Stage seed;seed.name="anatomical_roi_seed";seed.kind=TransformKind::BSpline;seed.method="roi_surface";seed.levels={{1,0}};
            seed.bspline.gridSpacingMM=settings.initialization.seedGridSpacingMM;seed.bspline.geometry=BSplineGridGeometry::ExactSpacing;seed.bspline.borderKnots=1;seed.roiSurface.onMissing="skip";
            plan.push_back(seed);inserted=true;
          }
          auto next=stage;if(inserted&&next.kind==TransformKind::BSpline&&next.method=="image")next.bsplineInit=BSplineInit::Approximate;
          plan.push_back(next);
        }
        if(inserted){
          // Optional guided workflow adds existing initializer thresholds only for
          // labels without explicit criteria. No supplied acceptance is relaxed.
          for(itk::ImageRegionConstIterator<LabelImageType> it(fixedLabels,fixedLabels->GetBufferedRegion());!it.IsAtEnd();++it)if(it.Get()>0&&!copy.settings.quality.tissues.count(it.Get())){
            TissueQualityCriteria q;q.minimumDice=settings.initialization.minimumDice;q.maximumASSDMM=settings.initialization.maximumASSDMM;q.maximumHD95MM=settings.initialization.maximumHD95MM;
            copy.settings.quality.tissues[it.Get()]=q;
          }
          copy.settings.quality.continueAfterRejection=true;copy.Base::SetStages(plan);
          selection={{"requested",true},{"status","scheduled"},{"seed_grid_spacing_mm",settings.initialization.seedGridSpacingMM},{"fallback_policy","failed seed returns acceptable checkpoint then continues image stages"},{"refinement_initializer","approximate; full map absorbed exactly once up to reported fit residual"}};
          for(const auto & stage:plan)selection["resolved_stage_names"].push_back(stage.name);
        }else selection["reason"]="no image B-spline stage in explicit plan";
      }
      auto result=copy.Run();result.initialization["roi_surface_seed"]=selection;return result;
    }
    const double fixedIC=settings.inverseConsistencyFixedWeight<0?settings.inverseConsistencyWeight:settings.inverseConsistencyFixedWeight;
    const double movingIC=settings.inverseConsistencyMovingWeight<0?settings.inverseConsistencyWeight:settings.inverseConsistencyMovingWeight;
    if(!std::isfinite(settings.inverseConsistencyFixedWeight)||(settings.inverseConsistencyFixedWeight<0&&settings.inverseConsistencyFixedWeight!=-1)||!std::isfinite(settings.inverseConsistencyMovingWeight)||(settings.inverseConsistencyMovingWeight<0&&settings.inverseConsistencyMovingWeight!=-1)||(!settings.symmetric&&(fixedIC||movingIC)))throw std::invalid_argument("directional inverse consistency requires symmetric registration and nonnegative weights (or -1 inheritance)");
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
      const auto & landmarksRef,const auto & landmarksSrc,const std::string & direction)
    {
      const auto first=std::find_if(plan.begin(),plan.end(),[](const auto & s){return s.kind==TransformKind::SVF;});
      if(first==plan.end() || first+1!=plan.end())throw std::invalid_argument("SVF must be a single final stage");
      typename Base::Result prefix;TransformType::ConstPointer upstream=init;
      if(first!=plan.begin())
      {
        Base registration;registration.SetFixedImage(ref);registration.SetMovingImage(src);registration.SetFixedLabels(rl);registration.SetMovingLabels(sl);
        registration.SetChannels(ref==fixed.GetPointer()?settings.channels:backwardChannels);registration.SetDebugObserver(ref==fixed.GetPointer()?Base::GetDebugObserver():backwardDebug);
        registration.SetProgressObserver(DirectionalProgress(Base::GetProgressObserver(),direction));
        registration.SetInitialTransform(init);registration.SetInitialLandmarks(landmarksRef,landmarksSrc);registration.SetRegularizationWeights(weights);registration.SetRegularizationLabels(labels);
        for(auto i=plan.begin();i!=first;++i)registration.AddStage(*i);prefix=registration.Run();upstream=prefix.transform;
      }
      else if(!landmarksRef.empty())throw std::invalid_argument("SVF landmarks require a preceding linear stage or explicit initial transform");
      TransformType::Pointer reverse;
      if(upstream){auto inverse=InvertTransform(upstream,ref,FlowGrid::Padded(src,first->svf.paddingMM).geometry.GetPointer(),settings.inversion);if(!inverse.transform)throw std::invalid_argument("SVF upstream inversion: "+inverse.report.status);reverse=inverse.transform;}
      auto result=RegisterFlow(ref,src,*first,static_cast<const Stage *>(nullptr),rl,sl,weights,labels,
        static_cast<const BSplineRegularizer::WeightImage *>(nullptr),static_cast<const BSplineRegularizer::LabelImage *>(nullptr),0.,settings.consistencySpacingMM,upstream.GetPointer(),reverse.GetPointer(),ref==fixed.GetPointer()?Base::GetDebugObserver():backwardDebug,{},ref==fixed.GetPointer()?settings.channels:backwardChannels,{},-1,nullptr,DirectionalProgress(Base::GetProgressObserver(),direction));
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
      auto result=RegisterFlow(fixed.GetPointer(),moving.GetPointer(),forwardStages.front(),&backwardStages.front(),fixedLabels.GetPointer(),movingLabels.GetPointer(),forwardWeights.GetPointer(),forwardLabels.GetPointer(),backwardWeights.GetPointer(),backwardLabels.GetPointer(),fixedIC,settings.consistencySpacingMM,initial.GetPointer(),reverse.GetPointer(),Base::GetDebugObserver(),backwardDebug,settings.channels,backwardChannels,movingIC,backwardInitial.GetPointer(),Base::GetProgressObserver());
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
        backwardWeights.GetPointer(),backwardLabels.GetPointer(),fixedIC,
        settings.consistencySpacingMM,initial.GetPointer(),fp,mp,Base::GetDebugObserver(),backwardDebug,settings.channels,backwardChannels,movingIC,backwardInitial.GetPointer(),Base::GetProgressObserver());
      static_cast<typename Base::Result &>(out)=result.forward;
      out.backward=result.backward.transform;out.backwardReports=result.backward.reports;
      out.consistency=result.consistency;out.backwardKind="symmetric_jointly_optimized";
    }
    else
    {
      if(forwardFlow)
      {
        const auto result=runDirection(fixed.GetPointer(),moving.GetPointer(),fixedLabels.GetPointer(),movingLabels.GetPointer(),forwardWeights.GetPointer(),forwardLabels.GetPointer(),forwardStages,initial.GetPointer(),fp,mp,"forward");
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
          const auto result=runDirection(moving.GetPointer(),fixed.GetPointer(),movingLabels.GetPointer(),fixedLabels.GetPointer(),backwardWeights.GetPointer(),backwardLabels.GetPointer(),backwardStages,init.GetPointer(),mp,fp,"backward");
          out.backward=result.forward.transform;out.backwardReports=result.forward.reports;out.backwardVelocity=result.forwardFlow.velocity;out.flows.push_back(result.forwardFlow);
        }
        else
        {
        Base reverse;reverse.SetChannels(backwardChannels);reverse.SetDebugObserver(backwardDebug); reverse.SetFixedImage(moving);reverse.SetMovingImage(fixed);
        reverse.SetProgressObserver(DirectionalProgress(Base::GetProgressObserver(),"backward"));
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
    auto forwardPolicy=settings.quality,backwardPolicy=settings.quality;
    HistoryJson attempts=HistoryJson::array();
    const auto assess=[&](Result & candidate,const std::string & checkpoint){
      bool ok=true;const auto start=history.size();
      auto evaluate=[&](const TransformType * t,const TImage * domain,const LabelImageType * labels,const LabelImageType * other,const std::string & direction){
        CheckExecutionBudget();const auto & policy=direction=="forward"?forwardPolicy:backwardPolicy;auto q=EvaluateDeformationQuality(t,domain,policy,labels,direction,other,direction=="forward"?moving.GetPointer():fixed.GetPointer());q.checkpoint=checkpoint;ok=ok&&q.accepted;history.push_back(q);
      };
      evaluate(candidate.transform,fixed,!forwardPolicy.tissues.empty()?fixedLabels.GetPointer():(forwardLabels?forwardLabels.GetPointer():fixedLabels.GetPointer()),movingLabels,"forward");
      if(settings.symmetric||settings.bidirectional){if(!candidate.backward)return false;evaluate(candidate.backward,moving,!backwardPolicy.tissues.empty()?movingLabels.GetPointer():(backwardLabels?backwardLabels.GetPointer():movingLabels.GetPointer()),fixedLabels,"backward");}
      std::string rejection;
      for(unsigned d=0;d<2;++d){const auto & policy=d?backwardPolicy:forwardPolicy;const auto & reports=d?candidate.backwardReports:candidate.reports;
        if(policy.rejectOptimizerFailures)for(const auto & r:reports)if(!r.checkpointRejected&&OptimizerFailed(r.stopCondition))rejection="optimizer failure";
      }
      std::vector<DeformationQualityReport> current(history.begin()+start,history.end());
      if(ok&&rejection.empty()&&!accepted.returnedQuality.empty())for(const auto & q:current){
        const auto & policy=q.direction=="forward"?forwardPolicy:backwardPolicy;
        if(!policy.preserveROIQuality)continue;
        std::vector<DeformationQualityReport> before;for(const auto & saved:accepted.returnedQuality)if(saved.direction==q.direction)before.push_back(saved);
        if(ROIQualityRegressed({q},before,policy.roiQualityTolerance))rejection="ROI quality regressed from best acceptable checkpoint: "+q.direction;
      }
      if(!rejection.empty()){ok=false;for(std::size_t i=start;i<history.size();++i){history[i].accepted=false;history[i].reason+="; "+rejection;}}
      if(ok)candidate.returnedQuality=std::move(current);
      return ok;
    };
    accepted.transform=itk::CompositeTransform<double,3>::New();
    if(initial)accepted.transform->AddTransform(initial->Clone());else accepted.transform->AddTransform(itk::IdentityTransform<double,3>::New());
    if(settings.symmetric||settings.bidirectional)
    {
      auto inv=InvertTransform(accepted.transform,fixed,moving,settings.inversion);
      accepted.backward=backwardInitial?backwardInitial->Clone():inv.transform;accepted.backwardKind=backwardInitial?"explicit_backward_initialization":"initialization_inverse";
    }
    haveAccepted=assess(accepted,"initialization");
    const bool paired=settings.quality.checkpointScope=="stage_pairs";
    const bool atomic=settings.symmetric||(settings.bidirectional&&!paired);
    const auto & stages=Base::GetStages();const std::size_t count=atomic?1:stages.size();
    for(std::size_t i=0;i<count;++i)
    {
      const Stage & forwardStage=stages[i];
      const Stage & backwardStage=(!(settings.symmetric||settings.bidirectional)||settings.backwardStages.empty())?forwardStage:settings.backwardStages[i];
      forwardPolicy=forwardStage.qualityOverride.value_or(settings.quality);
      backwardPolicy=backwardStage.qualityOverride.value_or(settings.quality);
      if(atomic&&stages.size()!=1&&(forwardStage.qualityOverride||backwardStage.qualityOverride||!forwardStage.retries.empty()||!backwardStage.retries.empty()))
        throw std::invalid_argument("per-stage overrides/retries in bidirectional runs require independent stage_pairs; joint single-stage retries supported only as a matching pair");
      if((paired||atomic)&&forwardStage.retries.size()!=backwardStage.retries.size())throw std::invalid_argument("paired stages need equal declared retry counts");
      const std::string checkpoint=atomic?"joint_final":(paired?"stage_pair_":"stage_")+std::to_string(i)+":"+stages[i].name;
      Result candidate;std::string failure;bool budgetExhausted=false;
      const unsigned retryCount=forwardStage.retries.size();
      for(unsigned attempt=0;attempt<=retryCount;++attempt){
        PairRegistration child;child.attemptChild=true;auto configuration=settings;configuration.quality.enabled=false;configuration.quality.rollback=false;configuration.quality.checkpointScope="pipeline";configuration.quality.preserveROIQuality=false;configuration.quality.continueAfterRejection=false;configuration.quality.rejectOptimizerFailures=false;configuration.computeInverse=false;
        auto fs=attempt?RetryStage(forwardStage,forwardStage.retries[attempt-1]):forwardStage;
        auto bs=attempt?RetryStage(backwardStage,backwardStage.retries[attempt-1]):backwardStage;
        fs.retries.clear();bs.retries.clear();fs.qualityOverride.reset();bs.qualityOverride.reset();
        if(attempt&&settings.symmetric){fs.bsplineInit=BSplineInit::Approximate;bs.bsplineInit=BSplineInit::Approximate;}
        if(paired||(atomic&&stages.size()==1&&(settings.symmetric||settings.bidirectional)))configuration.backwardStages={bs};
        else for(auto & s:configuration.backwardStages){s.retries.clear();s.qualityOverride.reset();}
        child.SetDebugObserver(Base::GetDebugObserver());child.backwardDebug=backwardDebug;
        child.SetProgressObserver(Base::GetProgressObserver());
        child.SetPairSettings(configuration);child.SetFixedImage(fixed);child.SetMovingImage(moving);child.SetFixedLabels(fixedLabels);child.SetMovingLabels(movingLabels);
        child.SetRegularizationWeights(forwardWeights);child.SetRegularizationLabels(forwardLabels);child.SetBackwardRegularizationWeights(backwardWeights);child.SetBackwardRegularizationLabels(backwardLabels);
        if(i==0&&attempt==0){child.SetInitialTransform(initial);child.backwardInitial=backwardInitial;if(!fp.empty())child.SetInitialLandmarks(fp,mp);}
        else{child.SetInitialTransform(accepted.transform);if(paired||atomic)child.backwardInitial=accepted.backward;}
        if(atomic&&stages.size()>1)for(auto stage:stages){stage.retries.clear();stage.qualityOverride.reset();child.AddStage(stage);}else child.AddStage(fs);
        failure.clear();candidate=Result{};
        try{
          EmitProgress(DirectionalProgress(Base::GetProgressObserver(),settings.symmetric?"joint":settings.bidirectional?"paired":"forward"),fs.name,"attempt_"+std::to_string(attempt)+"_start");
          if(activeExecutionBudget)activeExecutionBudget->Attempt();
          candidate=child.Run();
          if(!assess(candidate,checkpoint))failure="anatomical criteria rejected "+checkpoint;
          if(failure.empty())for(const auto * reports:{&candidate.reports,&candidate.backwardReports})if(!reports->empty()){const auto & c=reports->back().convergence;if(c.value("early_stop_requested",false)&&c.value("action",std::string())=="retry")failure="stability policy requested bounded retry";}
          if(failure.empty()&&retryCount)for(const auto * reports:{&candidate.reports,&candidate.backwardReports})for(const auto & r:*reports)if(OptimizerFailed(r.stopCondition))failure="optimizer failure";
        }
        catch(const BudgetExhausted & e){failure=e.what();budgetExhausted=true;}
        catch(const itk::ExceptionObject & e){if(!InsufficientMetricSupport(e.GetDescription()))throw;failure="insufficient metric support: "+std::string(e.GetDescription());}
        catch(const std::runtime_error & e){failure=e.what();if(failure.find("SVF rejected:")!=0&&failure.find("ROI surface rejected:")!=0&&!InsufficientMetricSupport(failure))throw;}
        HistoryJson preflight=HistoryJson::array();for(const auto & q:accepted.returnedQuality)preflight.push_back({{"direction",q.direction},{"mapped_fraction",q.mappingSamples?HistoryJson(double(q.mappingInside)/q.mappingSamples):HistoryJson(nullptr)},{"source","last checked acceptable map on original domain; no new objective"}});
        EmitProgress(DirectionalProgress(Base::GetProgressObserver(),settings.symmetric?"joint":settings.bidirectional?"paired":"forward"),fs.name,failure.empty()?"attempt_accepted":"attempt_rejected");
        attempts.push_back({{"checkpoint",checkpoint},{"attempt",attempt},{"preflight",preflight},{"backend_requested",fs.metric.cuda?"cuda":fs.metric.cudaHybrid?"hybrid":fs.metric.cudaAutomatic?"auto":"cpu"},{"accepted",failure.empty()},{"reason",failure},{"sampling",fs.metric.mi.sampling},{"fresh_optimizer",true},{"seed",attempt?"last acceptable composed map":"configured upstream"}});
        if(failure.empty()||budgetExhausted||attempt==retryCount||!haveAccepted)break;
        for(auto & r:candidate.reports){r.checkpointRejected=true;r.diagnosticsAtReturnedParameters=false;accepted.reports.push_back(r);}
        for(auto & r:candidate.backwardReports){r.checkpointRejected=true;r.diagnosticsAtReturnedParameters=false;accepted.backwardReports.push_back(r);}
        if(Base::GetDebugObserver()){if(candidate.transform)Base::GetDebugObserver()(candidate.transform,checkpoint,0,0,NAN,"rejected_attempt",{{"reason",failure},{"attempt",attempt}});Base::GetDebugObserver()(accepted.transform,checkpoint,0,0,NAN,"retry",{{"reason",failure},{"next_attempt",attempt+1}});}
        if(backwardDebug&&accepted.backward)backwardDebug(accepted.backward,checkpoint,0,0,NAN,"retry",{{"reason",failure},{"next_attempt",attempt+1}});
      }
      if(!failure.empty())
      {
        if(!haveAccepted)throw std::runtime_error("quality rollback: no acceptable checkpoint; "+failure);
        for(auto & r:candidate.reports){r.checkpointRejected=true;r.diagnosticsAtReturnedParameters=false;accepted.reports.push_back(r);}
        for(auto & r:candidate.backwardReports){r.checkpointRejected=true;r.diagnosticsAtReturnedParameters=false;accepted.backwardReports.push_back(r);}
        if(Base::GetDebugObserver()){if(candidate.transform)Base::GetDebugObserver()(candidate.transform,checkpoint,0,0,NAN,"rejected_stage",{{"rejected",true},{"reason",failure}});Base::GetDebugObserver()(accepted.transform,checkpoint,0,0,NAN,"rollback",{{"reason",failure}});}
        if(backwardDebug&&accepted.backward){if(candidate.backward)backwardDebug(candidate.backward,checkpoint,0,0,NAN,"rejected_stage",{{"rejected",true},{"reason",failure}});backwardDebug(accepted.backward,checkpoint,0,0,NAN,"rollback",{{"reason",failure}});}
        accepted.fallbacks.push_back("rollback from "+checkpoint+" to last acceptable checkpoint: "+failure);
        if(settings.quality.continueAfterRejection && !budgetExhausted && !atomic && i+1<count)continue;
        break;
      }
      {candidate.reports.insert(candidate.reports.begin(),accepted.reports.begin(),accepted.reports.end());candidate.backwardReports.insert(candidate.backwardReports.begin(),accepted.backwardReports.begin(),accepted.backwardReports.end());candidate.fits.insert(candidate.fits.begin(),accepted.fits.begin(),accepted.fits.end());candidate.fallbacks.insert(candidate.fallbacks.begin(),accepted.fallbacks.begin(),accepted.fallbacks.end());}
      bool terminate=false;for(const auto * reports:{&candidate.reports,&candidate.backwardReports})if(!reports->empty()){const auto & c=reports->back().convergence;terminate=terminate||(c.value("early_stop_requested",false)&&c.value("action",std::string())=="terminate");}
      accepted=std::move(candidate);haveAccepted=true;if(terminate)break;
    }
    if(!haveAccepted)throw std::runtime_error("quality rollback: no acceptable transformation");
    accepted.quality=std::move(history);accepted.attempts=std::move(attempts);
    if(settings.computeInverse && !accepted.inverse){auto inv=InvertTransform(accepted.transform,fixed,moving,settings.inversion);accepted.inverse=inv.transform;accepted.inversion=inv.report;}
    return accepted;
  }
  bool attemptChild=false;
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
