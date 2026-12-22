#pragma once
#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <stdexcept>
namespace mplus
{
struct MetricBalancing
{
 bool enabled=false;double minimumFactor=.01,maximumFactor=100,normFloor=1e-10;
 void Validate() const {if(!std::isfinite(minimumFactor)||!std::isfinite(maximumFactor)||!std::isfinite(normFloor)||minimumFactor<=0||minimumFactor>1||maximumFactor<1||minimumFactor>maximumFactor||normFloor<=0)throw std::invalid_argument("balancing: require 0<minimum_factor<=1<=maximum_factor and positive norm_floor");}
};
struct ComponentWeight {double value=0,derivative=0,factor=1,initialNorm=0;bool nearZero=false;};
struct GradientCosine {double value=0;bool defined=false;};
struct CompositionReport {std::map<std::string,ComponentWeight> weights;std::map<std::string,GradientCosine> cosines;std::string strategy="weighted_sum";bool balanced=false;};
}
