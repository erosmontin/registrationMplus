#include "BSplineMSE.h"
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mplus { namespace cuda {
namespace {
void Check(cudaError_t e)
{
  if(e != cudaSuccess) throw std::runtime_error(std::string("CUDA B-spline: ")+cudaGetErrorString(e));
}
__device__ double Pixel(const float * image, Geometry g, long x, long y, long z)
{
  long p[3]={x,y,z};
  for(int a=0;a<3;++a) p[a]=max(g.start[a],min(g.start[a]+g.size[a]-1,p[a]))-g.start[a];
  return image[(p[2]*g.size[1]+p[1])*g.size[0]+p[0]];
}
// Exactly the CPU reference's clamped eight-corner cell derivative, including
// its central one-sided convention at interpolation knots.
__device__ void Cell(const float * image, Geometry g, const double * ci, const long * cell,
                     double * gradient)
{
  for(int a=0;a<3;++a) gradient[a]=0;
  double f[3]; for(int a=0;a<3;++a) f[a]=ci[a]-cell[a];
  for(int corner=0;corner<8;++corner)
  {
    double v=Pixel(image,g,cell[0]+(corner&1),cell[1]+((corner>>1)&1),cell[2]+((corner>>2)&1));
    for(int d=0;d<3;++d)
    {
      double w=(corner&(1<<d))?1.:-1.;
      for(int a=0;a<3;++a) if(a!=d) w*= (corner&(1<<a))?f[a]:1-f[a];
      gradient[d]+=v*w;
    }
  }
}
__global__ void EvaluatePoints(const float * image, Geometry g, const double * points,
    const double * fixed, const int * indices, const double * weights, const double * coefficients,
    std::size_t n, std::size_t nc, Probe * output, double * squares, double * counts, bool derivative)
{
  const std::size_t i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if(i>=n) return;
  Probe probe{};
  for(int d=0;d<3;++d)
  {
    double sum=0;
    for(int k=0;k<64;++k)
    {
      const auto offset=k*n+i; const int j=indices[offset];
      if(j>=0) sum+=weights[offset]*coefficients[d*nc+j];
    }
    probe.point[d]=points[d*n+i]+sum;
  }
  double ci[3]; bool valid=true;
  for(int a=0;a<3;++a)
  {
    ci[a]=0;
    for(int d=0;d<3;++d) ci[a]+=g.physicalToIndex[a*3+d]*(probe.point[d]-g.origin[d]);
    valid=valid && (ci[a]>=g.start[a]-.5 && ci[a]<g.start[a]+g.size[a]-.5);
  }
  if(valid)
  {
    long low[3]; double f[3];
    for(int a=0;a<3;++a) { low[a]=static_cast<long>(floor(ci[a])); f[a]=ci[a]-low[a]; }
    double v[8];
    for(int c=0;c<8;++c) v[c]=Pixel(image,g,low[0]+(c&1),low[1]+((c>>1)&1),low[2]+((c>>2)&1));
    // Nested interpolation matches ITK's arithmetic better than a weighted sum.
    double xy[2];
    for(int z=0;z<2;++z)
    {
      const int c=4*z;
      const double x0=v[c]+(v[c+1]-v[c])*f[0],x1=v[c+2]+(v[c+3]-v[c+2])*f[0];
      xy[z]=x0+(x1-x0)*f[1];
    }
    probe.value=xy[0]+(xy[1]-xy[0])*f[2];
    probe.valid=1;
    const double difference=probe.value-fixed[i];
    squares[i]=difference*difference; counts[i]=1;
    if(derivative)
    {
      int bit[3]={-1,-1,-1},nKnots=0;
      for(int a=0;a<3;++a)
      {
        const double nearest=round(ci[a]);
        if(fabs(ci[a]-nearest)<=1e-10*fmax(1.,fabs(ci[a])))
        { low[a]=static_cast<long>(nearest); bit[a]=nKnots++; }
      }
      double gradients[8][3];
      for(int pattern=0;pattern<(1<<nKnots);++pattern)
      {
        long cell[3];
        for(int a=0;a<3;++a) cell[a]=low[a]-((bit[a]>=0 && !(pattern&(1<<bit[a])))?1:0);
        Cell(image,g,ci,cell,gradients[pattern]);
      }
      for(int d=0;d<3;++d)
      {
        int plus=0,minus=0;
        for(int a=0;a<3;++a) if(bit[a]>=0)
        {
          if(g.physicalToIndex[a*3+d]>=0) plus|=1<<bit[a]; else minus|=1<<bit[a];
        }
        double slope=0;
        for(int a=0;a<3;++a) slope+=(gradients[plus][a]+gradients[minus][a])*g.physicalToIndex[a*3+d];
        probe.sensitivity[d]=difference*slope;
      }
    }
  }
  else { squares[i]=0; counts[i]=0; }
  output[i]=probe;
}
// Two-stage deterministic reductions, no FP64 atomics (Maxwell compatible).
__global__ void Reduce(const double * values, const double * counts, std::size_t n, double * sums, double * totals)
{
  __shared__ double s[128],c[128];
  const auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  s[threadIdx.x]=i<n?values[i]:0; c[threadIdx.x]=i<n?counts[i]:0;
  __syncthreads();
  for(int offset=64;offset;offset/=2)
  {
    if(threadIdx.x<offset) { s[threadIdx.x]+=s[threadIdx.x+offset]; c[threadIdx.x]+=c[threadIdx.x+offset]; }
    __syncthreads();
  }
  if(!threadIdx.x) { sums[blockIdx.x]=s[0]; totals[blockIdx.x]=c[0]; }
}
__global__ void FinalReduce(const double * sums, const double * counts, std::size_t n, double * result)
{
  double s=0,c=0;
  for(std::size_t i=0;i<n;++i) { s+=sums[i];c+=counts[i]; }
  result[0]=c?s/c:0; result[1]=c;
}
__global__ void Transpose(const Probe * probes, const std::size_t * offsets, const int * samples,
                          const double * weights, std::size_t nc, const double * result, double * gradient)
{
  const int lane=threadIdx.x%32;
  const std::size_t column=static_cast<std::size_t>(blockIdx.x)*4+threadIdx.x/32;
  if(column>=3*nc) return;
  const auto coefficient=column%nc; const int d=column/nc;
  double sum=0;
  for(auto j=offsets[coefficient]+lane;j<offsets[coefficient+1];j+=32)
    sum+=weights[j]*probes[samples[j]].sensitivity[d];
  for(int offset=16;offset;offset/=2) sum+=__shfl_down_sync(0xffffffff,sum,offset);
  if(!lane) gradient[column]=result[1]?sum/result[1]:0;
}
}
struct BSplineMSE::Impl
{
  Context context;
  Geometry geometry;
  std::size_t n,nc,blocks;
  float * image;
  double * points,*fixed,*weights,*coefficients,*squares,*counts,*sums,*totals,*result,*gradient,*edgeWeights;
  int * indices,*edgeSamples;
  std::size_t * offsets;
  Probe * probes;
  template<class T> T * Allocate(std::size_t count) { return static_cast<T *>(context.Allocate(CheckedBytes(count,sizeof(T)))); }
  Impl(const float * input, Geometry g, const std::vector<Sample> & samples,std::size_t coefficientsPerComponent,Options options)
    :context(options),geometry(g),n(samples.size()),nc(coefficientsPerComponent),blocks((n+127)/128)
  {
    Context::DeviceScope scope(options.device);
    if(!input || !n || !nc || n>std::numeric_limits<int>::max() || nc>std::numeric_limits<int>::max())
      throw std::invalid_argument("CUDA B-spline requires nonempty bounded samples, coefficients and image");
    std::size_t voxels=1;
    for(int a=0;a<3;++a)
    {
      if(g.size[a]<1) throw std::invalid_argument("CUDA image size must be positive");
      voxels=CheckedBytes(voxels,g.size[a]);
    }
    const auto support=CheckedBytes(n,64);
    std::vector<double> hostPoints(CheckedBytes(n,3)),hostFixed(n),hostWeights(support);
    std::vector<int> hostIndices(support);
    std::vector<std::size_t> hostOffsets(nc+1,0);
    for(std::size_t i=0;i<n;++i)
    {
      hostFixed[i]=samples[i].fixedValue;
      for(int d=0;d<3;++d) hostPoints[d*n+i]=samples[i].point[d];
      for(int k=0;k<64;++k)
      {
        const int j=samples[i].index[k]; const double w=samples[i].weight[k];
        if(j < -1 || j>=static_cast<long>(nc) || !(w>=0) || !std::isfinite(w))
          throw std::invalid_argument("CUDA invalid cubic support cache");
        hostIndices[k*n+i]=j;hostWeights[k*n+i]=w;
        if(j>=0 && w!=0) ++hostOffsets[j+1];
      }
    }
    for(std::size_t j=1;j<=nc;++j) hostOffsets[j]+=hostOffsets[j-1];
    std::vector<int> hostEdgeSamples(hostOffsets.back());
    std::vector<double> hostEdgeWeights(hostOffsets.back());
    auto next=hostOffsets;
    for(std::size_t i=0;i<n;++i) for(int k=0;k<64;++k)
    {
      const int j=samples[i].index[k]; const double w=samples[i].weight[k];
      if(j>=0 && w!=0) { const auto edge=next[j]++;hostEdgeSamples[edge]=i;hostEdgeWeights[edge]=w; }
    }
    image=Allocate<float>(voxels);points=Allocate<double>(3*n);fixed=Allocate<double>(n);
    weights=Allocate<double>(support);indices=Allocate<int>(support);coefficients=Allocate<double>(3*nc);
    squares=Allocate<double>(n);counts=Allocate<double>(n);probes=Allocate<Probe>(n);
    sums=Allocate<double>(blocks);totals=Allocate<double>(blocks);result=Allocate<double>(2);gradient=Allocate<double>(3*nc);
    offsets=Allocate<std::size_t>(nc+1);edgeWeights=Allocate<double>(hostEdgeWeights.size());edgeSamples=Allocate<int>(hostEdgeSamples.size());
    context.Upload(image,input,CheckedBytes(voxels,sizeof(float)));
    context.Upload(points,hostPoints.data(),CheckedBytes(3*n,sizeof(double)));
    context.Upload(fixed,hostFixed.data(),CheckedBytes(n,sizeof(double)));
    context.Upload(weights,hostWeights.data(),CheckedBytes(support,sizeof(double)));
    context.Upload(indices,hostIndices.data(),CheckedBytes(support,sizeof(int)));
    context.Upload(offsets,hostOffsets.data(),CheckedBytes(nc+1,sizeof(std::size_t)));
    context.Upload(edgeWeights,hostEdgeWeights.data(),CheckedBytes(hostEdgeWeights.size(),sizeof(double)));
    context.Upload(edgeSamples,hostEdgeSamples.data(),CheckedBytes(hostEdgeSamples.size(),sizeof(int)));
    context.Synchronize(); // host setup arrays may now be released
  }
};
BSplineMSE::BSplineMSE(const float * image,Geometry g,const std::vector<Sample> & samples,std::size_t nc,Options options)
 :m_Impl(new Impl(image,g,samples,nc,options)) {}
BSplineMSE::~BSplineMSE()=default;
double BSplineMSE::Evaluate(const double * coefficients,double * derivative)
{
  auto & p=*m_Impl;auto lock=p.context.Acquire();Context::DeviceScope scope(p.context.Stats().device);
  auto stream=static_cast<cudaStream_t>(p.context.Stream());
  p.context.Mark(0);
  p.context.Upload(p.coefficients,coefficients,CheckedBytes(3*p.nc,sizeof(double)));
  p.context.Mark(1);
  EvaluatePoints<<<p.blocks,128,0,stream>>>(p.image,p.geometry,p.points,p.fixed,p.indices,p.weights,p.coefficients,p.n,p.nc,p.probes,p.squares,p.counts,derivative!=nullptr);
  Check(cudaGetLastError());
  Reduce<<<p.blocks,128,0,stream>>>(p.squares,p.counts,p.n,p.sums,p.totals);Check(cudaGetLastError());
  FinalReduce<<<1,1,0,stream>>>(p.sums,p.totals,p.blocks,p.result);Check(cudaGetLastError());
  if(derivative) { Transpose<<<(3*p.nc+3)/4,128,0,stream>>>(p.probes,p.offsets,p.edgeSamples,p.edgeWeights,p.nc,p.result,p.gradient);Check(cudaGetLastError()); }
  p.context.Mark(2);
  double result[2];
  p.context.Download(result,p.result,sizeof(result));
  if(derivative) p.context.Download(derivative,p.gradient,CheckedBytes(3*p.nc,sizeof(double)));
  p.context.Mark(3);p.context.FinishEvaluation();
  if(!result[1] || result[1]<p.n/4) throw std::runtime_error("CUDA MSE: too many samples outside moving image buffer");
  return result[0];
}
std::vector<Probe> BSplineMSE::Probes() const
{
  auto & p=*m_Impl;auto lock=p.context.Acquire();Context::DeviceScope scope(p.context.Stats().device);
  if(!p.context.Stats().evaluations) throw std::runtime_error("CUDA probes require an evaluation first");
  std::vector<Probe> result(p.n);p.context.Download(result.data(),p.probes,CheckedBytes(p.n,sizeof(Probe)));p.context.Synchronize();return result;
}
const Statistics & BSplineMSE::Stats() const { return m_Impl->context.Stats(); }
} }
