#pragma once
#include "mplus/DebugSnapshots.h"
#include "mplus/PhysicalProbes.h"
#include <algorithm>
#include <deque>
#include "itkWindowConvergenceMonitoringFunction.h"
#include <set>
namespace mplus {
// Optional, bounded accepted-step monitoring; never calls an objective/derivative.
struct ConvergenceSettings {
 bool enabled=false,earlyStop=false;
 unsigned minimumIterations=10,patience=5,maximumRecords=128,probes=64,window=5,roiEvery=0;
 double motionMM=.01,objectiveRelative=1e-5,gradientTolerance=1e-5,reversalCosine=-.5;
 double minimumSeconds=0,windowSeconds=0,diceTolerance=.001,surfaceToleranceMM=.05;
 std::string combine="all",action="advance_level";
 std::vector<std::string> rules{"motion"};
 std::vector<short> roiLabels;
 void Validate() const {
  if(earlyStop&&!enabled)throw std::invalid_argument("convergence early_stop requires enabled");
  if(!minimumIterations||!patience||!maximumRecords||maximumRecords>4096||!probes||probes>512||window<2||window>64||roiEvery>10000)
   throw std::invalid_argument("invalid convergence counts/probes/window (2..64)/roi_every");
  for(double v:{motionMM,objectiveRelative,gradientTolerance,minimumSeconds,windowSeconds,diceTolerance,surfaceToleranceMM})if(!std::isfinite(v)||v<0)throw std::invalid_argument("convergence tolerances/times must be finite nonnegative");
  if(!std::isfinite(reversalCosine)||reversalCosine< -1||reversalCosine>1)throw std::invalid_argument("invalid convergence reversal_cosine");
  if(combine!="all"&&combine!="any")throw std::invalid_argument("convergence combine must be all or any");
  if(action!="advance_level"&&action!="advance_stage"&&action!="retry"&&action!="terminate")throw std::invalid_argument("unsupported convergence action");
  std::set<std::string> seen;
  for(const auto & rule:rules)if((rule!="motion"&&rule!="objective"&&rule!="gradient"&&rule!="oscillation"&&rule!="roi"&&rule!="lyapunov")||!seen.insert(rule).second)throw std::invalid_argument("convergence rules must be unique motion/objective/gradient/oscillation/roi/lyapunov");
  if(rules.empty())throw std::invalid_argument("convergence needs at least one rule");
  std::set<short> ids;for(short id:roiLabels)if(id<=0||!ids.insert(id).second)throw std::invalid_argument("convergence roi_labels must be unique positive IDs");
  if(roiLabels.size()>16||(!roiLabels.empty()&&!roiEvery)||(seen.count("roi")&&(!roiEvery||roiLabels.empty())))throw std::invalid_argument("ROI convergence requires bounded cadence and explicit <=16 label IDs");
 }
};
class ConvergenceMonitor {
 ConvergenceSettings settings;
 std::vector<PhysicalPoint> previous,step;
 struct Sample{double value,time;};
 std::deque<Sample> samples;
 itk::Function::WindowConvergenceMonitoringFunction<double>::Pointer itkWindow;
 double lastValue=NAN,previousMotionEnergy=NAN,started=0;
 unsigned quiet=0,accepted=0;
 HistoryJson records=HistoryJson::array(),last=HistoryJson::object(),previousROI=HistoryJson::object();
 bool stopped=false;
 std::chrono::steady_clock::time_point clockStart=std::chrono::steady_clock::now();
public:
 explicit ConvergenceMonitor(ConvergenceSettings s):settings(s){s.Validate();if(s.enabled&&std::find(s.rules.begin(),s.rules.end(),"objective")!=s.rules.end()){itkWindow=itk::Function::WindowConvergenceMonitoringFunction<double>::New();itkWindow->SetWindowSize(s.window);}}
 void Initialize(const std::vector<PhysicalPoint> & points){previous=points;}
 bool Observe(const std::vector<PhysicalPoint> & points,double value,unsigned iteration,const HistoryJson & diagnostics=HistoryJson::object(),double gradient=NAN,double seconds=NAN,const HistoryJson & roi=HistoryJson::object()){
  if(points.size()!=previous.size()||points.empty())throw std::invalid_argument("convergence probes changed within a level");
  if(!std::isfinite(seconds))seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-clockStart).count();
  if(!accepted)started=seconds;
  double squared=0,priorSquared=0,dot=0;std::vector<PhysicalPoint> delta(points.size());
  for(std::size_t i=0;i<points.size();++i)for(unsigned a=0;a<3;++a){delta[i][a]=points[i][a]-previous[i][a];squared+=delta[i][a]*delta[i][a];if(step.size()==points.size()){priorSquared+=step[i][a]*step[i][a];dot+=step[i][a]*delta[i][a];}}
  const double rms=std::sqrt(squared/points.size());
  const double cosine=squared>0&&priorSquared>0?std::clamp(dot/std::sqrt(squared*priorSquared),-1.,1.):NAN;
  // Candidate energy V is the mean squared physical accepted-step displacement.
  // It is an empirical stability heuristic, not a Lyapunov exponent or proof.
  const double energy=squared/points.size();
  const bool energyKnown=std::isfinite(energy)&&std::isfinite(previousMotionEnergy);
  const bool energyNonincreasing=energyKnown&&energy<=previousMotionEnergy;
  const double energyRatio=energyKnown&&previousMotionEnergy>0?energy/previousMotionEnergy:
    (energyKnown&&energy==0?1.:NAN);
  last={{"accepted_iteration",iteration},{"seconds",seconds},{"motion_rms_mm",rms},{"objective",std::isfinite(value)?HistoryJson(value):HistoryJson(nullptr)},
        {"objective_improvement",std::isfinite(value)&&std::isfinite(lastValue)?HistoryJson(lastValue-value):HistoryJson(nullptr)},
        {"scaled_gradient_l2",std::isfinite(gradient)?HistoryJson(gradient):HistoryJson(nullptr)},
        {"step_cosine",std::isfinite(cosine)?HistoryJson(cosine):HistoryJson(nullptr)}};
  last["lyapunov_motion_energy_mm2"]=std::isfinite(energy)?HistoryJson(energy):HistoryJson(nullptr);
  last["lyapunov_energy_ratio"]=std::isfinite(energyRatio)?HistoryJson(energyRatio):HistoryJson(nullptr);
  if(!diagnostics.empty())last["cached_diagnostics"]=diagnostics;
  samples.push_back({value,seconds});while(samples.size()>settings.window)samples.pop_front();
  bool objectiveKnown=samples.size()==settings.window&&samples.back().time-samples.front().time>=settings.windowSeconds;
  double low=value,high=value,mean=0,variance=0;
  for(const auto & s:samples){objectiveKnown=objectiveKnown&&std::isfinite(s.value);low=std::min(low,s.value);high=std::max(high,s.value);mean+=s.value/samples.size();}
  for(const auto & s:samples)variance+=(s.value-mean)*(s.value-mean)/samples.size();
  const double scale=std::max(1.,std::abs(mean));
  double itkSlope=NAN,totalMagnitude=0;for(const auto & s:samples)totalMagnitude+=std::abs(s.value);
  if(itkWindow&&objectiveKnown&&std::isfinite(totalMagnitude)){
    itkWindow->ClearEnergyValues();
    if(totalMagnitude>0){for(const auto & s:samples)itkWindow->AddEnergyValue(s.value);itkSlope=itkWindow->GetConvergenceValue();}else itkSlope=0;
  }
  last["itk_normalized_window_slope"]=std::isfinite(itkSlope)?HistoryJson(itkSlope):HistoryJson(nullptr);
  last["objective_relative_range"]=objectiveKnown?HistoryJson((high-low)/scale):HistoryJson(nullptr);
  last["objective_relative_variance"]=objectiveKnown?HistoryJson(variance/(scale*scale)):HistoryJson(nullptr);
  bool roiKnown=!roi.empty()&&!previousROI.empty(),roiQuiet=roiKnown;
  if(!roi.empty()){
    last["roi"]=roi;
    for(short id:settings.roiLabels){const auto key=std::to_string(id);
      if(!roi.contains(key)||!previousROI.contains(key)||!roi[key].value("defined",false)||!previousROI[key].value("defined",false)){roiKnown=false;roiQuiet=false;continue;}
      roiQuiet=roiQuiet&&std::abs(roi[key]["dice"].get<double>()-previousROI[key]["dice"].get<double>())<=settings.diceTolerance
        &&std::abs(roi[key]["assd_mm"].get<double>()-previousROI[key]["assd_mm"].get<double>())<=settings.surfaceToleranceMM
        &&std::abs(roi[key]["hd95_mm"].get<double>()-previousROI[key]["hd95_mm"].get<double>())<=settings.surfaceToleranceMM;
    }
    previousROI=roi;
  }
  HistoryJson conditions={{"motion",rms<=settings.motionMM},{"objective",objectiveKnown?HistoryJson((high-low)/scale<=settings.objectiveRelative&&variance/(scale*scale)<=settings.objectiveRelative*settings.objectiveRelative):HistoryJson(nullptr)},
    {"gradient",std::isfinite(gradient)?HistoryJson(gradient<=settings.gradientTolerance):HistoryJson(nullptr)},
    {"oscillation",std::isfinite(cosine)?HistoryJson(cosine<=settings.reversalCosine):HistoryJson(nullptr)},
    {"roi",roiKnown?HistoryJson(roiQuiet):HistoryJson(nullptr)},
    {"lyapunov",energyKnown?HistoryJson(energyNonincreasing&&rms<=settings.motionMM):HistoryJson(nullptr)}};
  bool match=settings.combine=="all";
  for(const auto & rule:settings.rules){const bool hit=conditions[rule].is_boolean()&&conditions[rule].get<bool>();if(settings.combine=="all")match=match&&hit;else match=match||hit;}
  // Sparse ROI observations neither establish a plateau nor consume patience.
  const bool waitROI=roi.empty()&&std::find(settings.rules.begin(),settings.rules.end(),"roi")!=settings.rules.end()&&settings.combine=="all";
  ++accepted;
  const bool eligible=accepted>=settings.minimumIterations&&seconds-started>=settings.minimumSeconds;
  if(!waitROI)quiet=match?quiet+1:0;
  stopped=settings.earlyStop&&eligible&&match&&quiet>=settings.patience;
  last["rules"]=conditions;last["rule_combination"]=settings.combine;last["early_stop_requested"]=stopped;
  if(stopped)last["action"]=settings.action;
  if(records.size()<settings.maximumRecords)records.push_back(last);
  previous=points;step=std::move(delta);lastValue=value;previousMotionEnergy=energy;return stopped;
 }
 const HistoryJson & Last()const{return last;}
 HistoryJson Report(const std::string & support)const{return {{"enabled",settings.enabled},{"scope","accepted native steps; no added objective calls; ROI cadence has separate explicit cost"},{"support",support},{"accepted_steps",accepted},{"early_stop_requested",stopped},{"action",stopped?HistoryJson(settings.action):HistoryJson(nullptr)},{"records_truncated",accepted>records.size()},{"records",records},{"last",last},{"interpretation","Lyapunov-inspired step-energy heuristic; not a Lyapunov exponent, proof of stability, or anatomical acceptance"}};}
};

}
