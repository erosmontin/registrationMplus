#pragma once
#include "mplus/TransformOps.h"
#include <vector>
#include <cmath>
namespace mplus {
template<class Image> std::vector<PhysicalPoint> ConvergenceProbes(const Image * image,unsigned maximum){
 std::vector<PhysicalPoint> result;const auto region=image->GetBufferedRegion();const auto size=region.GetSize();const auto count=region.GetNumberOfPixels();const auto n=std::min<std::size_t>(maximum,count);result.reserve(n);
 const unsigned side=std::ceil(std::cbrt(double(n)));for(std::size_t j=0;j<n;++j){std::size_t cell=j;auto index=region.GetIndex();for(unsigned a=0;a<3;++a){index[a]+=std::min<std::size_t>(size[a]-1,((cell%side)+.5)*size[a]/side);cell/=side;}PhysicalPoint p;image->TransformIndexToPhysicalPoint(index,p);result.push_back(p);}return result;
}
inline std::vector<PhysicalPoint> MapConvergenceProbes(const TransformType * transform,const std::vector<PhysicalPoint> & probes){std::vector<PhysicalPoint> result;result.reserve(probes.size());for(const auto & p:probes)result.push_back(transform->TransformPoint(p));return result;}
}
