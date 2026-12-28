#pragma once
#include "mplus/Config.h"
#include <thread>
#include <sstream>
#include <filesystem>
#include <cerrno>
#ifndef _WIN32
#include <unistd.h>
#include <sys/wait.h>
#endif
namespace mplus
{
struct CalibrationOptions
{
  double budgetSeconds=60,memoryLimitMB=0;
  unsigned maximumCandidates=2,maximumRefinements=1;
  bool considerOptimizers=false,considerBalancing=false,considerSampling=false,considerStopping=false;
  void Validate() const
  {if(!std::isfinite(budgetSeconds)||budgetSeconds<=0||!std::isfinite(memoryLimitMB)||memoryLimitMB<0||maximumCandidates<1||maximumCandidates>3||maximumRefinements>1)throw std::invalid_argument("calibration requires positive budget, nonnegative memory, 1..3 candidates and 0..1 refinements");}
};
inline Json CalibrationHardware(int device=0)
{
  Json out={{"cpu_threads",std::max(1u,std::thread::hardware_concurrency())},{"ram_available_bytes",0},{"cuda_available",false}};
  std::ifstream stream("/proc/meminfo");std::string key,line;unsigned long long kb;
  while(std::getline(stream,line)){std::istringstream row(line);if(row>>key>>kb && key=="MemAvailable:"){out["ram_available_bytes"]=kb*1024;break;}}
#ifdef MPLUS_WITH_CUDA
  try{cuda::Options options;options.device=device;cuda::Context context(options);const auto & s=context.Stats();out["cuda_available"]=true;out["cuda"]={{"device",device},{"name",s.deviceName},{"compute_capability",{s.computeMajor,s.computeMinor}},{"free_bytes",s.freeDeviceBytesAtInitialization},{"total_bytes",s.totalDeviceBytes},{"runtime_version",s.runtimeVersion},{"driver_version",s.driverVersion}};}
  catch(const std::exception & e){out["cuda_unavailable_reason"]=e.what();}
#endif
  return out;
}
// Finite maintained profiles for the simple automatic entry point. Expert configs
// bypass this helper; all chosen probe settings are retained verbatim for replay.
inline Config AutomaticCalibrationConfig(const std::string & profile="balanced"){
 if(profile!="fast"&&profile!="balanced"&&profile!="accurate")throw std::invalid_argument("calibration profile: fast, balanced or accurate required");
 Config c;c.backend="auto";c.stages=PresetStages("similarity+bspline");c.registration.initialization.strategy="auto";
 c.calibration["profile"]=profile;c.calibration["automatic"]=true;c.calibration["maximum_candidates"]=profile=="fast"?1:profile=="balanced"?2:3;
 c.calibration["budget_seconds"]=profile=="fast"?30:profile=="balanced"?60:120;
 for(auto & s:c.stages){s.metric.consistentSpatialDerivatives=true;s.metric.sampler=MetricSettings::Sampler::Stratified;s.metric.mi.sampling=profile=="fast"?.1:profile=="balanced"?.2:.4;s.linear.scales=ParameterScales::PhysicalShift;s.linear.maximumStep=1;s.linear.minimumStep=.01;if(s.kind==TransformKind::BSpline){s.bsplineInit=BSplineInit::Approximate;s.bspline.geometry=BSplineGridGeometry::ExactSpacing;s.bspline.borderKnots=1;s.bspline.gridSpacingMM=profile=="fast"?50:profile=="balanced"?30:20;s.regularization.bending=.05;}}
 c.registration.quality.enabled=true;c.registration.quality.reject=true;c.registration.quality.rollback=true;c.registration.quality.rejectOptimizerFailures=true;c.registration.quality.minimumJacobian=.1;c.registration.quality.maximumFoldFraction=0;c.registration.quality.maximumMeanStrain=1;c.registration.quality.minimumMappedFraction=.5;
 ResolveConfig(c);return c;
}
inline Json CalibrationPolicy(Json value,const CalibrationOptions & options){
 value["budget_seconds"]=options.budgetSeconds;value["memory_limit_mb"]=options.memoryLimitMB;value["maximum_candidates"]=options.maximumCandidates;value["maximum_refinements"]=options.maximumRefinements;value["consider_optimizers"]=options.considerOptimizers;value["consider_balancing"]=options.considerBalancing;value["consider_sampling"]=options.considerSampling;value["consider_stopping"]=options.considerStopping;return value;
}
// Shared, bounded protocol generation. All scientific evaluations use PairRegistration.
inline Json CalibrationPlan(Config base,const CalibrationOptions & options,const Json & hardware)
{
  options.Validate();ResolveConfig(base);base.calibration=CalibrationPolicy(base.calibration,options);
  for(const auto & stage:base.stages)if(stage.method=="roi_surface")throw std::invalid_argument("roi_surface is an explicit experimental stage; calibration probes are not yet supported");
  const double effectiveBudgetSeconds=base.registration.budget.enabled&&base.registration.budget.maximumSeconds>0?std::min(options.budgetSeconds,base.registration.budget.maximumSeconds):options.budgetSeconds;
  Json executionBudgetPolicy={{"enabled",base.registration.budget.enabled}};
  if(base.registration.budget.enabled){
    // Reserve finite quotas up front. Unused quotas are not redistributed, so
    // retries in different workers cannot multiply the requested global caps.
    const unsigned workers=options.maximumCandidates+options.maximumRefinements+(base.registration.initialization.strategy!="legacy"?1:0);
    auto & limits=base.registration.budget;
    executionBudgetPolicy["reserved_workers_including_initializer"]=workers;
    executionBudgetPolicy["global_maximum_attempts"]=limits.maximumAttempts;
    executionBudgetPolicy["global_maximum_metric_calls"]=limits.maximumEvaluations;
    limits.maximumAttempts/=workers;
    if(!limits.maximumAttempts)throw std::invalid_argument("calibration attempt budget too small for reserved initializer/candidate/refinement workers");
    if(limits.maximumEvaluations){limits.maximumEvaluations/=workers;if(!limits.maximumEvaluations)throw std::invalid_argument("calibration metric-call budget too small for reserved workers");}
    executionBudgetPolicy["worker_maximum_attempts"]=limits.maximumAttempts;executionBudgetPolicy["worker_maximum_metric_calls"]=limits.maximumEvaluations;
    executionBudgetPolicy["policy"]="fixed conservative quotas; unused quota retained, no unbounded redistribution; parent deadline/RSS watchdog remains authoritative";
  }
  const bool automatic=base.calibration.value("automatic",false);if(automatic&&(options.considerSampling||options.considerStopping))throw std::invalid_argument("experimental sampling/stopping probes require automatic=false expert calibration");
  const auto available=hardware.value("ram_available_bytes",std::size_t(0));
  double memory=options.memoryLimitMB>0?options.memoryLimitMB:(available?std::min(4096.,available/2097152.):1024.);
  if(available)memory=std::min(memory,available/1048576.);
  const auto requested=base.backend;std::string decision;
  if(base.backend=="auto"){base.backend="cpu";decision="auto CPU: no matching automatic-preference evidence";}
  if(base.backend=="cuda"&&!hardware.value("cuda_available",false)){base.backend="cpu";decision="requested CUDA unavailable; calibration uses CPU";}
  if(hardware.value("cuda_available",false))
  {const auto free=hardware.at("cuda").value("free_bytes",std::size_t(0));if(free){const auto cap=free/2;base.gpu.memoryLimitBytes=base.gpu.memoryLimitBytes?std::min(base.gpu.memoryLimitBytes,cap):cap;}}
  base.threads=std::min(base.threads,hardware.value("cpu_threads",1u));base.registration.debug.enabled=false;
  // Automatic/ROI workflows retain exact acceptable checkpoints; legacy expert
  // probes keep their existing report-only policy unless rollback was requested.
  const bool guarded=automatic||base.registration.initialization.strategy!="legacy"||base.registration.quality.rollback;
  base.registration.quality.enabled=true;base.registration.quality.reject=guarded;base.registration.quality.rollback=guarded;
  if(automatic)base.registration.quality.rejectOptimizerFailures=true;
  base.registration.quality.maximumFoldFraction=0;base.registration.quality.minimumMappedFraction=std::max(.5,base.registration.quality.minimumMappedFraction);base.registration.quality.minimumJacobian=std::max(.1,base.registration.quality.minimumJacobian);base.registration.quality.maximumMeanStrain=std::min(1.,base.registration.quality.maximumMeanStrain);
  std::vector<std::pair<std::string,Config>> candidates{{"requested",base}};
  auto smooth=base;for(auto & s:smooth.stages)if(s.kind==TransformKind::BSpline||s.kind==TransformKind::SVF){s.regularization.bending=std::max(.05,4*s.regularization.bending);s.regularization.rigidity=std::max(.01,4*s.regularization.rigidity);}candidates.push_back({"smooth",smooth});
  bool eligible=!options.considerOptimizers&&!options.considerBalancing&&!options.considerSampling&&!options.considerStopping&&requested=="auto"&&hardware.value("cuda_available",false)&&!base.registration.symmetric&&std::any_of(base.stages.begin(),base.stages.end(),[](const auto & s){return s.kind==TransformKind::BSpline;});
  for(const auto * plan:{&base.stages,&base.registration.backwardStages})for(const auto & s:*plan)if(s.method!="image"||s.resolution.Simultaneous()||s.kind==TransformKind::SVF||s.metric.ngf.weight||s.metric.ngf.derivative)eligible=false;
  for(const auto & c:base.registration.channels)if(c.metric.ngf.weight||c.metric.ngf.derivative)eligible=false;
  // Only cubic B-spline stages have accelerated image evaluators. A linear
  // initializer's metric must not make an otherwise CPU profile look eligible.
  const auto gpuWork=[](const Stage & s){return s.kind==TransformKind::BSpline&&((s.metric.mi.weight&&!s.metric.mattesV4)||s.metric.nmi.weight||s.metric.mse.weight||s.regularization.Enabled());};
  const bool gpuMetric=std::any_of(base.stages.begin(),base.stages.end(),gpuWork);
  auto linear=base;linear.stages.erase(std::remove_if(linear.stages.begin(),linear.stages.end(),[](const auto & s){return s.kind==TransformKind::BSpline||s.kind==TransformKind::SVF;}),linear.stages.end());
  if(linear.stages.empty()){auto s=DefaultStage(TransformKind::Similarity);s.metric=base.stages.front().metric;linear.stages={s};}linear.registration.symmetric=false;linear.registration.bidirectional=false;linear.registration.inverseConsistencyWeight=0;linear.registration.inverseConsistencyFixedWeight=linear.registration.inverseConsistencyMovingWeight=-1;linear.registration.backwardStages.clear();candidates.push_back({"linear",linear});
  if(automatic){
    candidates={{"requested",base}};
    auto correlation=base;for(auto & stage:correlation.stages){stage.metric.mi={0,0,0};stage.metric.nc={1,1,.25};stage.metric.consistentSpatialDerivatives=true;if(stage.kind==TransformKind::BSpline&&!stage.bspline.bound)stage.bspline.type=NonrigidOptimizer::RSGD;}candidates.push_back({"correlation_native",correlation});
    auto mixed=base;for(auto & stage:mixed.stages){stage.metric.mi={.5,.5,.25};stage.metric.nc={.5,.5,.25};stage.metric.balancing.enabled=true;if(stage.kind==TransformKind::BSpline)stage.regularization.bending=std::max(.1,stage.regularization.bending);}candidates.push_back({"mixed_fixed_balance",mixed});
    decision+="; finite automatic profiles; CUDA requires a matched measured probe; no experimental NGF/sampling/control";
  }
  if(eligible&&gpuMetric){
    auto probe=base;const bool hybrid=std::any_of(base.stages.begin(),base.stages.end(),[](const auto & s){return s.kind==TransformKind::BSpline&&(s.metric.mse.weight||s.regularization.Enabled());});
    probe.backend=hybrid?"hybrid":"cuda";
    if(hybrid){
      for(auto * stages:{&probe.stages,&probe.registration.backwardStages})for(auto & stage:*stages){
        stage.metric.backends.clear();if(stage.kind==TransformKind::BSpline&&stage.metric.mse.weight)stage.metric.backends["mse"]="cuda";
        if(stage.kind==TransformKind::BSpline&&stage.regularization.Enabled())stage.metric.backends["regularization"]="cuda";
      }
    }
    candidates.insert(candidates.begin()+1,{hybrid?"hybrid_probe":"cuda_probe",probe});
    decision+="; finite matched CPU/GPU probe requires acceptable CPU reference, physical-map parity and >=5% measured total improvement; refinement CPU";
  }
  Json skipped=Json::array();
  if(options.considerOptimizers||options.considerBalancing||options.considerSampling||options.considerStopping)
  {
    auto preserved=candidates;candidates={{"requested",base}};
    const auto add=[&](const std::string & name,Config profile){try{ResolveConfig(profile);candidates.push_back({name,std::move(profile)});}catch(const std::exception & e){skipped.push_back({{"profile",name},{"reason",e.what()}});}};
    if(options.considerOptimizers){auto profile=base;bool changed=false;for(auto * stages:{&profile.stages,&profile.registration.backwardStages})for(auto & stage:*stages){if(stage.metric.derivativeMode!=0)continue;if(stage.kind==TransformKind::BSpline||stage.kind==TransformKind::SVF){if(stage.bspline.bound)continue;stage.bspline.type=stage.bspline.type==NonrigidOptimizer::LBFGS?NonrigidOptimizer::RSGD:NonrigidOptimizer::LBFGS;changed=true;}else{stage.linear.type=stage.linear.type==LinearOptimizer::LBFGS?LinearOptimizer::ConjugateGradient:LinearOptimizer::LBFGS;stage.linear.scales=ParameterScales::PhysicalShift;changed=true;}}if(changed)add("alternate_optimizer",std::move(profile));else skipped.push_back({{"profile","alternate_optimizer"},{"reason","no compatible bounded/strategy-preserving alternative"}});}
    if(options.considerBalancing){auto profile=base;for(auto * stages:{&profile.stages,&profile.registration.backwardStages})for(auto & stage:*stages)stage.metric.balancing.enabled=true;add("fixed_balance",std::move(profile));}
    if(options.considerSampling){auto profile=base;bool changed=false;for(auto * stages:{&profile.stages,&profile.registration.backwardStages})for(auto & stage:*stages)if(stage.metric.mi.weight||stage.metric.nmi.weight){auto & m=stage.metric;m.sampler=MetricSettings::Sampler::Anatomical;m.samplerGradientFraction=.25;m.samplerResidualFraction=.25;m.samplerBoundaryFraction=profile.inputs.fixedLabels.empty()?0:.25;m.samplerMemoryLimit=std::min(m.samplerMemoryLimit,std::size_t(memory*1048576./8));changed=true;}if(changed)add("experimental_frozen_sampling",std::move(profile));else skipped.push_back({{"profile","experimental_frozen_sampling"},{"reason","no histogram objective"}});}
    if(options.considerStopping){auto profile=base;bool changed=false;for(auto * stages:{&profile.stages,&profile.registration.backwardStages})for(auto & stage:*stages){const bool nonrigid=stage.kind==TransformKind::BSpline;if(profile.registration.symmetric||stage.kind==TransformKind::SVF||(nonrigid?stage.bspline.type==NonrigidOptimizer::LBFGS:stage.linear.type!=LinearOptimizer::RSGD))continue;stage.convergence.enabled=true;stage.convergence.earlyStop=true;stage.convergence.minimumIterations=3;stage.convergence.patience=2;changed=true;}if(changed)add("experimental_motion_stop",std::move(profile));else skipped.push_back({{"profile","experimental_motion_stop"},{"reason","no compatible independent native optimizer"}});}
    for(const auto & candidate:preserved)if(candidate.first!="requested"&&candidate.first!="cuda_probe"&&candidate.first!="hybrid_probe")candidates.push_back(candidate);
    decision+="; finite explicitly requested profiles prioritized within unchanged candidate/time/memory caps; automatic GPU probe omitted";
  }
  for(std::size_t i=options.maximumCandidates;i<candidates.size();++i)skipped.push_back({{"profile",candidates[i].first},{"reason","candidate cap; lower priority than explicitly retained profiles"}});
  Json jobs=Json::array();
  for(unsigned i=0;i<std::min<std::size_t>(options.maximumCandidates,candidates.size());++i)
  {
    auto screen=candidates[i].second,refine=screen;if(candidates[i].first=="cuda_probe"||candidates[i].first=="hybrid_probe"){refine.backend="cpu";for(auto * stages:{&refine.stages,&refine.registration.backwardStages})for(auto & stage:*stages)stage.metric.backends.clear();}
    const auto levels=[](Config & c,bool fine){for(auto * stages:{&c.stages,&c.registration.backwardStages})for(auto & s:*stages){s.levels=fine?std::vector<Level>{{2,1},{1,0}}:std::vector<Level>{{4,2}};if(s.kind==TransformKind::BSpline||s.kind==TransformKind::SVF){s.bspline.iterations=fine?24:8;s.bspline.evaluations=fine?60:24;}else s.linear.iterations=fine?40:12;}};
    levels(screen,false);levels(refine,true);ResolveConfig(screen);ResolveConfig(refine);jobs.push_back({{"name",candidates[i].first},{"screen",ConfigJson(screen)},{"refine",ConfigJson(refine)}});
  }
  return {{"schema","mplus.calibration.v1"},{"budget_seconds",effectiveBudgetSeconds},{"memory_limit_mb",memory},{"maximum_refinements",options.maximumRefinements},{"hardware",hardware},{"skipped_profiles",skipped},{"requested_backend",requested},{"backend_decision",decision},{"candidates",jobs},{"execution_budget_policy",executionBudgetPolicy},{"policy","hard QC first; bounded screening/refinement; report unavailable ROI measures; no patient validation claim"}};
}
inline double CalibrationScore(const Json & report)
{
  if(!report.value("acceptable",false)||report.value("fold_fraction",0.)>0||report.value("minimum_jacobian",1.)<=0)return -std::numeric_limits<double>::infinity();
  // All inputs are measured on a common evaluation domain; reject before ranking.
  double score=report.value("overlap_score",report.value("image_score",0.));
  score-=.005*report.value("assd_mm",0.)+.1*report.value("shape_change",0.)+.1*std::abs(report.value("log_volume_ratio",0.))+.05*report.value("strain",0.);
  // Time and memory are hard budgets, not quality: machine load must not change the winner.
  return score;
}
// Full file-based C++ entry point; reuse the Python coordinator rather than
// introducing a second registration/calibration algorithm. Explicit owner call.
inline Json CalibrateFiles(const std::string & fixed,const std::string & moving,Config configuration,
  const std::string & output,const CalibrationOptions & options,const std::string & python="python3",
  const std::string & fixedLabels="",const std::string & movingLabels="",bool resume=false)
{
#ifdef _WIN32
  throw std::runtime_error("calibration orchestration currently requires POSIX; native planning remains available");
#else
  options.Validate();if(fixed.empty()||moving.empty()||output.empty()||fixedLabels.empty()!=movingLabels.empty())throw std::invalid_argument("calibration requires input/output paths and corresponding optional ROIs");
  configuration.calibration=CalibrationPolicy(configuration.calibration,options);configuration.inputs.fixed=fixed;configuration.inputs.moving=moving;if(!fixedLabels.empty()){configuration.inputs.fixedLabels=fixedLabels;configuration.inputs.movingLabels=movingLabels;}ResolveConfig(configuration);
  const auto root=std::filesystem::absolute(output);std::filesystem::create_directories(root);const auto request=root/"request_config.json";const auto json=ConfigJson(configuration);
  if(std::filesystem::exists(request)){std::ifstream stream(request);Json previous;stream>>previous;if(previous!=json)throw std::invalid_argument("immutable calibration request changed");}
  else{std::ofstream stream(request);stream<<json.dump(2)<<'\n';if(!stream)throw std::runtime_error("cannot write calibration request");}
  std::vector<std::string> arguments{python,"-m","mplus.calibration",fixed,moving,"--output",root.string(),"--config",request.string()};
  if(!fixedLabels.empty()){arguments.insert(arguments.end(),{"--fixed-labels",fixedLabels,"--moving-labels",movingLabels});}if(resume)arguments.push_back("--resume");
  std::vector<char *> raw;for(auto & a:arguments)raw.push_back(a.data());raw.push_back(nullptr);
  const auto child=fork();if(child<0)throw std::runtime_error("cannot start calibration coordinator");if(child==0){execvp(raw[0],raw.data());_exit(127);}int status;while(waitpid(child,&status,0)<0)if(errno!=EINTR)throw std::runtime_error("cannot wait for calibration coordinator");
  if(!WIFEXITED(status)||(WEXITSTATUS(status)!=0&&WEXITSTATUS(status)!=2))throw std::runtime_error("calibration coordinator failed; inspect retained logs and Python installation");
  std::ifstream stream(root/"quality_report.json");Json result;stream>>result;if(!stream)throw std::runtime_error("calibration did not produce quality_report.json");return result;
#endif
}

}
