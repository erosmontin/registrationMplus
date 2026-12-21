#pragma once
#include "BSplineMSE.h"
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace mplus { namespace cuda {
// Cubic support is separable: 12 axis factors and a base index replace 64
// indices/weights. Transpose edges store sample IDs only; the corner follows
// from coefficient-base and grid strides. Double precision is retained.
struct CubicSupport
{
  int row=0,plane=0;
  std::vector<int> bases,edgeSamples;
  std::vector<double> factors; // axis/corner-major, sample-minor
  std::vector<std::size_t> offsets;
  double Weight(std::size_t i,int corner) const
  { const auto n=bases.size();return factors[(corner&3)*n+i]*factors[(4+((corner>>2)&3))*n+i]*factors[(8+(corner>>4))*n+i]; }
  int Index(std::size_t i,int corner) const
  { return bases[i]+(corner&3)+row*((corner>>2)&3)+plane*(corner>>4); }
};
inline CubicSupport BuildCubicSupport(const std::vector<Sample>& samples,std::size_t nc)
{
  const auto n=samples.size();
  if(!nc || nc>static_cast<std::size_t>(std::numeric_limits<int>::max()) || n>static_cast<std::size_t>(std::numeric_limits<int>::max()))
    throw std::invalid_argument("CUDA cubic support dimensions exceed integer range");
  CubicSupport out;out.bases.assign(n,-1);if(n>std::numeric_limits<std::size_t>::max()/12)throw std::overflow_error("cubic cache size overflow");out.factors.assign(n*12,0);out.offsets.assign(nc+1,0);
  const double tolerance=128*std::numeric_limits<double>::epsilon();
  const auto fail=[](std::size_t i,int k,const char * why,int index,double weight) {
    std::ostringstream text;text.precision(17);text<<"CUDA invalid cubic support cache: sample "<<i<<" corner "<<k<<" "<<why<<" index="<<index<<" weight="<<weight;
    throw std::invalid_argument(text.str());
  };
  for(std::size_t i=0;i<n;++i)
  {
    const auto & s=samples[i];
    if(s.index[0]==-1)
    {
      for(int k=0;k<64;++k)if(s.index[k]!=-1 || s.weight[k]!=0)fail(i,k,"mixed outside support",s.index[k],s.weight[k]);
      continue;
    }
    const long long row=static_cast<long long>(s.index[4])-s.index[0],plane=static_cast<long long>(s.index[16])-s.index[0];
    if(row<4 || plane<4*row || plane%row || nc%plane || (out.row && (out.row!=row || out.plane!=plane)))
      fail(i,0,"invalid grid strides",s.index[0],s.weight[0]);
    if(s.index[0]<0 || s.index[0]%row>row-4 || (s.index[0]%plane)/row>plane/row-4 ||
       static_cast<std::size_t>(s.index[0]/plane)+3>=nc/plane)
      fail(i,0,"support crosses coefficient boundary",s.index[0],s.weight[0]);
    for(double coordinate:s.point)if(!std::isfinite(coordinate))fail(i,0,"nonfinite physical point",s.index[0],s.weight[0]);
    out.row=row;out.plane=plane;out.bases[i]=s.index[0];
    double f[12]{},mass=0;
    for(int k=0;k<64;++k)
    {
      const int j=s.index[k];const double w=s.weight[k];
      // ITK's expanded cubic polynomial can produce tiny signed roundoff at
      // nominally zero boundary weights. Retain it; never clamp or ignore a
      // meaningful negative, nonfinite, misindexed or nonseparable support.
      if(j<0 || static_cast<std::size_t>(j)>=nc || j!=out.Index(i,k) || !std::isfinite(w) || w < -tolerance || w>1+tolerance)
        fail(i,k,"index/weight outside cubic bounds",j,w);
      mass+=w;f[k&3]+=w;f[4+((k>>2)&3)]+=w;f[8+(k>>4)]+=w;
    }
    if(std::abs(mass-1)>tolerance)fail(i,0,"partition of unity",s.index[0],mass);
    for(int k=0;k<12;++k)out.factors[k*n+i]=k<4?f[k]:f[k]/mass;
    for(int k=0;k<64;++k)
    {
      const double w=out.Weight(i,k);
      if(std::abs(w-s.weight[k])>2*tolerance)fail(i,k,"nonseparable support",s.index[k],s.weight[k]);
      if(w!=0)++out.offsets[s.index[k]+1];
    }
  }
  for(std::size_t j=1;j<=nc;++j)out.offsets[j]+=out.offsets[j-1];
  out.edgeSamples.resize(out.offsets.back());auto next=out.offsets;
  for(std::size_t i=0;i<n;++i)if(out.bases[i]>=0)for(int k=0;k<64;++k)
    if(out.Weight(i,k)!=0)out.edgeSamples[next[out.Index(i,k)]++]=static_cast<int>(i);
  return out;
}
} }
