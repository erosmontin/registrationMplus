#pragma once
#include "mplus/Pyramid.h"
#include <nlohmann/json.hpp>
#include <cmath>
#include <vector>

namespace mplus {
struct ObjectiveScale {
  Level level;
  double weight=1;
};
struct ResolutionStrategy {
  // Empty: ordinary sequential pyramid. Two entries: one shared-map objective
  // at two fixed prefiltered resolutions inside each sequential level.
  std::vector<ObjectiveScale> scales;
  bool Simultaneous() const {return !scales.empty();}
  void Validate() const {
    if(scales.empty())return;
    if(scales.size()!=2)throw std::invalid_argument("simultaneous resolution requires exactly two scales");
    double total=0;
    for(const auto & s:scales){
      if(!s.level.shrinkFactor||s.level.shrinkFactor>64||!std::isfinite(s.level.smoothingSigmaMM)||s.level.smoothingSigmaMM<0||s.level.smoothingSigmaMM>1000||!std::isfinite(s.weight)||s.weight<=0)
        throw std::invalid_argument("invalid bounded objective scale");
      total+=s.weight;
    }
    if(std::abs(total-1)>1e-12)throw std::invalid_argument("scale weights must sum to one");
    if(scales[0].level.shrinkFactor==scales[1].level.shrinkFactor&&scales[0].level.smoothingSigmaMM==scales[1].level.smoothingSigmaMM)
      throw std::invalid_argument("simultaneous scales must differ");
  }
  Level At(const Level & outer,unsigned index=0) const {
    if(scales.empty())return outer;
    const auto & inner=scales.at(index).level;
    if(outer.shrinkFactor>4096/inner.shrinkFactor)throw std::invalid_argument("combined shrink factor too large");
    return {outer.shrinkFactor*inner.shrinkFactor,std::hypot(outer.smoothingSigmaMM,inner.smoothingSigmaMM)};
  }
  double PrimaryWeight()const{return scales.empty()?1:scales[0].weight;}
  static ResolutionStrategy TwoScale(){return {{{{1,0},.5},{{2,1},.5}}};}
};
inline nlohmann::ordered_json ResolutionJson(const ResolutionStrategy & settings){
  auto result=nlohmann::ordered_json::array();
  for(const auto & s:settings.scales)result.push_back({{"shrink",s.level.shrinkFactor},{"smoothing_mm",s.level.smoothingSigmaMM},{"weight",s.weight}});
  return {{"scales",result}};
}
}
