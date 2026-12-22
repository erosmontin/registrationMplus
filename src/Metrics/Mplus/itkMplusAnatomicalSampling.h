#pragma once
#include "itkGradientMagnitudeImageFilter.h"
#include "itkImageRegionConstIteratorWithIndex.h"
#include "itkLinearInterpolateImageFunction.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
namespace itk {
// Fixed, seeded sampling of histogram objectives. Importance is frozen at the
// initial transformation of a level. This is an explicit changed sampling policy,
// not importance-corrected estimation of the uniformly sampled objective.
struct MplusSamplingFractions {double gradient=.5,boundary=0,residual=0;std::size_t memoryLimit=256*1024*1024;};
template<class Fixed,class Moving,class Labels,class Transform,class FixedMask,class MovingMask>
auto MplusAnatomicalIndexes(const Fixed * fixed,const Moving * moving,const Labels * labels,const Transform * transform,const FixedMask * fixedMask,const MovingMask * movingMask,
 const typename Fixed::RegionType & region,const std::map<unsigned,std::pair<unsigned,unsigned>> & requests,const MplusSamplingFractions & fractions,bool thresholded,double threshold,unsigned threads,std::string & description)
{
 using Index=typename Fixed::IndexType;using Indices=std::vector<Index>;using ImagePointer=typename Fixed::Pointer;
 const double sum=fractions.gradient+fractions.boundary+fractions.residual;
 for(double v:{fractions.gradient,fractions.boundary,fractions.residual})if(!std::isfinite(v)||v<0)throw std::invalid_argument("anatomical sampling fractions must be finite and nonnegative");
 if(sum>.95+1e-12)throw std::invalid_argument("anatomical sampling reserves at least 5% uniform coverage");
 if(fractions.boundary>0&&!labels)throw std::invalid_argument("anatomical boundary sampling requires fixed labels");
 const auto pixels=fixed->GetLargestPossibleRegion().GetNumberOfPixels();std::size_t estimate=0;
 if(fractions.gradient>0){if(pixels>fractions.memoryLimit/sizeof(typename Fixed::PixelType))throw std::runtime_error("anatomical sampler gradient exceeds memory budget");estimate=pixels*sizeof(typename Fixed::PixelType);}
 for(const auto & item:requests){const auto n=item.second.first;if(!n)throw std::invalid_argument("anatomical sample count must be positive");const auto per=sizeof(Index)+2*sizeof(double);if(n>(fractions.memoryLimit-estimate)/per)throw std::runtime_error("anatomical sampler indexes/targets exceed memory budget");estimate+=n*per;}
 ImagePointer gradient;
 if(fractions.gradient>0){auto filter=GradientMagnitudeImageFilter<Fixed,Fixed>::New();filter->SetInput(fixed);filter->SetUseImageSpacing(true);filter->SetNumberOfWorkUnits(threads);filter->Update();gradient=filter->GetOutput();gradient->DisconnectPipeline();}
 auto interpolate=LinearInterpolateImageFunction<Moving,double>::New();interpolate->SetInputImage(moving);
 const auto accepted=[&](const Index & index){if(thresholded&&fixed->GetPixel(index)<threshold)return false;typename Fixed::PointType p;fixed->TransformIndexToPhysicalPoint(index,p);return !fixedMask||fixedMask->IsInsideInWorldSpace(p);};
 const auto weights=[&](const Index & index){std::array<double,4> w{{gradient?std::abs(double(gradient->GetPixel(index))):0,0,0,1}};typename Fixed::PointType p;fixed->TransformIndexToPhysicalPoint(index,p);
  if(fractions.boundary>0){typename Labels::IndexType at;labels->TransformPhysicalPointToIndex(p,at);const auto area=labels->GetBufferedRegion();if(area.IsInside(at)){const auto value=labels->GetPixel(at);for(unsigned a=0;a<Fixed::ImageDimension;++a)for(int sign:{-1,1}){auto neighbor=at;neighbor[a]+=sign;if(area.IsInside(neighbor)&&labels->GetPixel(neighbor)!=value)w[1]=1;}}}
  if(fractions.residual>0){const auto q=transform->TransformPoint(p);if((!movingMask||movingMask->IsInsideInWorldSpace(q))&&interpolate->IsInsideBuffer(q))w[2]=std::abs(double(fixed->GetPixel(index))-interpolate->Evaluate(q));}
  for(auto & x:w)if(!std::isfinite(x)||x<0)x=0;return w;};
 std::array<double,4> mass{};for(ImageRegionConstIteratorWithIndex<Fixed> it(fixed,region);!it.IsAtEnd();++it)if(accepted(it.GetIndex())){const auto w=weights(it.GetIndex());for(unsigned k=0;k<4;++k)mass[k]+=w[k];}
 for(double total:mass)if(!std::isfinite(total))throw std::runtime_error("anatomical sampling mass overflow");
 if(mass[3]<=0)throw std::runtime_error("anatomical sampling has no eligible fixed voxels");
 struct Selection {std::array<std::vector<double>,4> targets;std::array<std::size_t,4> next{};Indices indices;unsigned seed=0;};std::map<unsigned,Selection> selections;
 for(const auto & item:requests){auto & selected=selections[item.first];const auto n=item.second.first;selected.seed=item.second.second;selected.indices.reserve(n);std::mt19937 rng(selected.seed);unsigned used=0;const double f[3]={fractions.gradient,fractions.boundary,fractions.residual};for(unsigned k=0;k<4;++k){const unsigned count=k<3?(mass[k]>0?unsigned(std::floor(n*f[k])):0):n-used;used+=k<3?count:0;std::uniform_real_distribution<double> distribution(0,mass[k]);auto & target=selected.targets[k];target.resize(count);for(auto & t:target)t=distribution(rng);std::sort(target.begin(),target.end());}}
 std::array<double,4> cumulative{};for(ImageRegionConstIteratorWithIndex<Fixed> it(fixed,region);!it.IsAtEnd();++it)if(accepted(it.GetIndex())){const auto w=weights(it.GetIndex());for(unsigned k=0;k<4;++k)cumulative[k]+=w[k];for(auto & item:selections)for(unsigned k=0;k<4;++k){auto & selected=item.second;auto & next=selected.next[k];const auto & target=selected.targets[k];while(next<target.size()&&target[next]<cumulative[k]){selected.indices.push_back(it.GetIndex());++next;}}}
 std::map<unsigned,Indices> result;std::ostringstream report;report<<"anatomical histogram sampling; frozen at level initialization; uncorrected biased objective; auxiliary memory estimate "<<estimate<<" bytes";
 for(auto & item:selections){auto & selected=item.second;if(selected.indices.size()!=requests.at(item.first).first)throw std::runtime_error("anatomical sampler failed to fill fixed sample quota");std::mt19937 rng(selected.seed);std::shuffle(selected.indices.begin(),selected.indices.end(),rng);std::uint64_t hash=14695981039346656037ull;for(const auto & index:selected.indices)for(unsigned a=0;a<Fixed::ImageDimension;++a){std::uint64_t value=static_cast<std::uint64_t>(index[a]);for(unsigned b=0;b<8;++b){hash^=(value>>(8*b))&255;hash*=1099511628211ull;}}report<<"; stream "<<item.first<<" quotas G/B/R/U=";for(unsigned k=0;k<4;++k)report<<selected.targets[k].size()<<(k<3?"/":"");report<<" checksum="<<hash;result[item.first]=std::move(selected.indices);}
 description=report.str();return result;
}
}
