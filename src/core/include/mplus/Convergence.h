#pragma once
#include "mplus/DebugSnapshots.h"
#include <algorithm>
namespace mplus {
// Optional, bounded accepted-step monitoring; never calls an objective/derivative.
struct ConvergenceSettings {
 bool enabled=false,earlyStop=false;
 unsigned minimumIterations=10,patience=5,maximumRecords=128,probes=64;
 double motionMM=.01;
 void Validate() const {
  if(earlyStop&&!enabled)throw std::invalid_argument("convergence early_stop requires enabled");
  if(!minimumIterations||!patience||!maximumRecords||maximumRecords>4096||!probes||probes>512||!std::isfinite(motionMM)||motionMM<0)
   throw std::invalid_argument("invalid convergence counts/probes/motion_mm");
 }
};
class ConvergenceMonitor {
 ConvergenceSettings settings;
 std::vector<PhysicalPoint> previous,step;
 double lastValue=NAN;unsigned quiet=0,accepted=0;
 HistoryJson records=HistoryJson::array(),last=HistoryJson::object();
 bool stopped=false;
public:
 explicit ConvergenceMonitor(ConvergenceSettings s):settings(s){s.Validate();}
 void Initialize(const std::vector<PhysicalPoint> & points){previous=points;}
 bool Observe(const std::vector<PhysicalPoint> & points,double value,unsigned iteration,const HistoryJson & diagnostics=HistoryJson::object()){
  if(points.size()!=previous.size()||points.empty())throw std::invalid_argument("convergence probes changed within a level");
  double squared=0,priorSquared=0,dot=0;std::vector<PhysicalPoint> delta(points.size());
  for(std::size_t i=0;i<points.size();++i)for(unsigned a=0;a<3;++a){delta[i][a]=points[i][a]-previous[i][a];squared+=delta[i][a]*delta[i][a];if(step.size()==points.size()){priorSquared+=step[i][a]*step[i][a];dot+=step[i][a]*delta[i][a];}}
  const double rms=std::sqrt(squared/points.size());
  last={{"accepted_iteration",iteration},{"motion_rms_mm",rms},{"objective",std::isfinite(value)?HistoryJson(value):HistoryJson(nullptr)},
        {"objective_improvement",std::isfinite(value)&&std::isfinite(lastValue)?HistoryJson(lastValue-value):HistoryJson(nullptr)},
        {"step_cosine",squared>0&&priorSquared>0?HistoryJson(std::clamp(dot/std::sqrt(squared*priorSquared),-1.,1.)):HistoryJson(nullptr)}};
  if(!diagnostics.empty())last["cached_diagnostics"]=diagnostics;
  ++accepted;quiet=rms<=settings.motionMM?quiet+1:0;
  stopped=settings.earlyStop&&iteration>=settings.minimumIterations&&quiet>=settings.patience;
  last["early_stop_requested"]=stopped;
  if(records.size()<settings.maximumRecords)records.push_back(last);
  previous=points;step=std::move(delta);lastValue=value;return stopped;
 }
 const HistoryJson & Last()const{return last;}
 HistoryJson Report(const std::string & support)const{return {{"enabled",settings.enabled},{"scope","accepted native steps; no added objective calls"},{"support",support},{"accepted_steps",accepted},{"early_stop_requested",stopped},{"records_truncated",accepted>records.size()},{"records",records},{"last",last}};}
};
template<class Image> std::vector<PhysicalPoint> ConvergenceProbes(const Image * image,unsigned maximum){
 std::vector<PhysicalPoint> result;const auto region=image->GetBufferedRegion();const auto size=region.GetSize();const auto count=region.GetNumberOfPixels();const auto n=std::min<std::size_t>(maximum,count);result.reserve(n);
 const unsigned side=std::ceil(std::cbrt(double(n)));for(std::size_t j=0;j<n;++j){std::size_t cell=j;auto index=region.GetIndex();for(unsigned a=0;a<3;++a){index[a]+=std::min<std::size_t>(size[a]-1,((cell%side)+.5)*size[a]/side);cell/=side;}PhysicalPoint p;image->TransformIndexToPhysicalPoint(index,p);result.push_back(p);}return result;
}
inline std::vector<PhysicalPoint> MapConvergenceProbes(const TransformType * transform,const std::vector<PhysicalPoint> & probes){std::vector<PhysicalPoint> result;result.reserve(probes.size());for(const auto & p:probes)result.push_back(transform->TransformPoint(p));return result;}
}
