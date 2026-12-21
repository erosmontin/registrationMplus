#include "SpatialRegularizer.h"
#include <cuda_runtime.h>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace mplus { namespace cuda { namespace {
void Check(cudaError_t code){if(code!=cudaSuccess)throw std::runtime_error(std::string("CUDA regularization: ")+cudaGetErrorString(code));}
__device__ void Axis(double t,double spacing,double & b,double & first,double & second)
{
  const double r=fabs(t),sign=t<0?-1:1;
  b=r<1?(4-6*r*r+3*r*r*r)/6:r<2?pow(2-r,3)/6:0;
  first=(r<1?sign*(-2*r+1.5*r*r):r<2?-sign*.5*(2-r)*(2-r):0)/spacing;
  second=(r<1?-2+3*r:r<2?2-r:0)/(spacing*spacing);
}
__device__ void Basis(const double b[3],const double db[3],const double ddb[3],double first[3],double second[9])
{
  for(int a=0;a<3;++a)
  {
    double f=db[a];for(int d=0;d<3;++d)if(d!=a)f*=b[d];first[a]=f;
    for(int z=0;z<3;++z)
    {
      double v=a==z?ddb[a]:db[a]*db[z];
      for(int d=0;d<3;++d)if(d!=a && d!=z)v*=b[d];
      second[3*a+z]=v;
    }
  }
}
__device__ int Pair(int a,int b){const int pairs[9]={0,1,2,1,3,4,2,4,5};return pairs[3*a+b];}
__global__ void Forward(const RegularizationSample * samples,std::size_t n,RegularizationGrid grid,const double * p,double * intermediate,double * values)
{
  const auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;
  const auto s=samples[i];double g[3][3],h[3][9]={},strain[9],stress[9]={};
  double b[3][4],db[3][4],ddb[3][4];
  for(int a=0;a<3;++a)for(int j=0;j<4;++j)Axis(s.coordinate[a]-j,grid.spacing[a],b[a][j],db[a][j],ddb[a][j]);
  for(int c=0;c<3;++c)for(int a=0;a<3;++a)g[c][a]=grid.direction[3*c+a];
  for(int k=0;k<64;++k)
  {
    const int x=k&3,y=(k>>2)&3,z=k>>4,index=s.base+x+grid.row*y+grid.plane*z;
    double v[3]={b[0][x],b[1][y],b[2][z]},f[3]={db[0][x],db[1][y],db[2][z]},dd[3]={ddb[0][x],ddb[1][y],ddb[2][z]},first[3],second[9];Basis(v,f,dd,first,second);
    for(int c=0;c<3;++c)for(int a=0;a<3;++a)
    {g[c][a]+=p[c*grid.coefficients+index]*first[a];for(int z=0;z<3;++z)h[c][3*a+z]+=p[c*grid.coefficients+index]*second[3*a+z];}
  }
  const double scale=1./n;double energy=0;
  for(int a=0;a<3;++a)for(int z=0;z<3;++z)
  {
    double value=a==z?-1.:0;for(int c=0;c<3;++c)value+=g[c][a]*g[c][z];strain[3*a+z]=value;
    energy+=scale*s.rigidity*value*value/4;
    for(int c=0;c<3;++c)energy+=scale*s.bending*h[c][3*a+z]*h[c][3*a+z];
  }
  values[i]=energy;
  for(int c=0;c<3;++c)for(int a=0;a<3;++a)
  {
    double v=0;for(int z=0;z<3;++z)v+=g[c][z]*strain[3*z+a];
    intermediate[(3*c+a)*n+i]=scale*s.rigidity*v;
    for(int z=a;z<3;++z)intermediate[(9+6*c+Pair(a,z))*n+i]=scale*2*s.bending*h[c][3*a+z];
  }
}
__global__ void Transpose(const RegularizationSample * samples,const std::size_t * offsets,const int * edges,std::size_t n,RegularizationGrid grid,const double * intermediate,double * gradient)
{
  const int lane=threadIdx.x%32;const auto column=static_cast<std::size_t>(blockIdx.x)*4+threadIdx.x/32;
  if(column>=3*grid.coefficients)return;const auto index=column%grid.coefficients;const int component=column/grid.coefficients;double sum=0;
  for(auto edge=offsets[index]+lane;edge<offsets[index+1];edge+=32)
  {
    const auto i=edges[edge];const auto s=samples[i];const int offset=index-s.base;
    const int coordinate[3]={offset%grid.row,(offset%grid.plane)/grid.row,offset/grid.plane};
    double b[3],db[3],ddb[3],first[3],second[9];
    for(int a=0;a<3;++a)Axis(s.coordinate[a]-coordinate[a],grid.spacing[a],b[a],db[a],ddb[a]);
    Basis(b,db,ddb,first,second);double value=0;
    for(int a=0;a<3;++a)
    {
      value+=intermediate[(3*component+a)*n+i]*first[a];
      for(int z=0;z<3;++z)value+=intermediate[(9+6*component+Pair(a,z))*n+i]*second[3*a+z];
    }
    sum+=value;
  }
  for(int offset=16;offset;offset/=2)sum+=__shfl_down_sync(0xffffffff,sum,offset);
  if(!lane)gradient[column]=sum;
}
__global__ void Reduce(const double * values,std::size_t n,double * blocks)
{
  __shared__ double sum[128];const auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  sum[threadIdx.x]=i<n?values[i]:0;__syncthreads();
  for(int step=64;step;step/=2){if(threadIdx.x<step)sum[threadIdx.x]+=sum[threadIdx.x+step];__syncthreads();}
  if(!threadIdx.x)blocks[blockIdx.x]=sum[0];
}
__global__ void Final(const double * blocks,int n,double * result){double sum=0;for(int i=0;i<n;++i)sum+=blocks[i];*result=sum;}
} // anonymous
struct SpatialRegularizer::Impl
{
  Context context;RegularizationGrid grid;std::size_t n;int blocks;
  RegularizationSample * samples;std::size_t * offsets;int * edges;
  double * coefficients,*intermediate,*values,*sums,*result,*gradient;
  template<class T>T * Allocate(std::size_t count){if(count>std::numeric_limits<std::size_t>::max()/sizeof(T))throw std::invalid_argument("regularization allocation overflow");return static_cast<T*>(context.Allocate(count*sizeof(T)));}
  Impl(RegularizationGrid g,std::size_t count,Options options):context(options),grid(g),n(count),blocks((count+127)/128){}
};
SpatialRegularizer::SpatialRegularizer(RegularizationGrid grid,const std::vector<RegularizationSample> & samples,Options options)
{
  const auto n=samples.size(),nc=grid.coefficients;
  if(!n || !nc || nc>std::size_t(std::numeric_limits<int>::max()/3) || n>std::size_t(std::numeric_limits<int>::max()) || grid.row<4 || grid.plane/grid.row<4 || grid.plane%grid.row || nc%grid.plane || nc/grid.plane<4)throw std::invalid_argument("CUDA regularization: invalid dimensions");
  for(int a=0;a<3;++a)if(!std::isfinite(grid.spacing[a])||grid.spacing[a]<=0)throw std::invalid_argument("CUDA regularization: invalid spacing");
  for(double v:grid.direction)if(!std::isfinite(v))throw std::invalid_argument("CUDA regularization: nonfinite direction");
  auto impl=std::make_unique<Impl>(grid,n,options);auto & p=*impl;
  Context::DeviceScope device(p.context.Stats().device);
  const auto perSample=sizeof(RegularizationSample)+64*sizeof(int)+28*sizeof(double);
  const auto constant=8*(nc+1)+6*nc*sizeof(double)+std::size_t(p.blocks)*8+8;
  if(n>(std::numeric_limits<std::size_t>::max()-constant)/perSample)throw std::invalid_argument("CUDA regularization: size overflow");
  p.context.RequireMemory(n*perSample+constant);
  std::vector<std::size_t> offsets(nc+1,0);
  for(const auto & s:samples)
  {
    if(s.base<0 || std::size_t(s.base+3+3*grid.row+3*grid.plane)>=nc || s.base%grid.row+3>=grid.row || (s.base%grid.plane)/grid.row+3>=grid.plane/grid.row ||
       !std::isfinite(s.bending)||s.bending<0||!std::isfinite(s.rigidity)||s.rigidity<0)throw std::invalid_argument("CUDA regularization: invalid support or strength");
    for(double v:s.coordinate)if(!std::isfinite(v)||v<1-1e-12||v>2+1e-12)throw std::invalid_argument("CUDA regularization: invalid local coordinate");
    for(int k=0;k<64;++k)++offsets[s.base+(k&3)+grid.row*((k>>2)&3)+grid.plane*(k>>4)+1];
  }
  for(std::size_t i=1;i<offsets.size();++i)offsets[i]+=offsets[i-1];
  std::vector<int> edges(offsets.back());auto cursor=offsets;
  for(std::size_t i=0;i<n;++i)for(int k=0;k<64;++k){auto j=samples[i].base+(k&3)+grid.row*((k>>2)&3)+grid.plane*(k>>4);edges[cursor[j]++]=i;}
  p.samples=p.Allocate<RegularizationSample>(n);p.offsets=p.Allocate<std::size_t>(nc+1);p.edges=p.Allocate<int>(edges.size());
  p.coefficients=p.Allocate<double>(3*nc);p.intermediate=p.Allocate<double>(27*n);p.values=p.Allocate<double>(n);
  p.sums=p.Allocate<double>(p.blocks);p.result=p.Allocate<double>(1);p.gradient=p.Allocate<double>(3*nc);
  p.context.Upload(p.samples,samples.data(),n*sizeof(RegularizationSample));p.context.Upload(p.offsets,offsets.data(),offsets.size()*sizeof(std::size_t));p.context.Upload(p.edges,edges.data(),edges.size()*sizeof(int));p.context.Synchronize();
  m_Impl=std::move(impl);
}
SpatialRegularizer::~SpatialRegularizer()=default;
const Statistics & SpatialRegularizer::Stats() const{return m_Impl->context.Stats();}
double SpatialRegularizer::Evaluate(const double * coefficients,double * derivative)
{
  auto & p=*m_Impl;auto lock=p.context.Acquire();Context::DeviceScope scope(p.context.Stats().device);auto stream=static_cast<cudaStream_t>(p.context.Stream());
  p.context.Mark(0);p.context.Upload(p.coefficients,coefficients,3*p.grid.coefficients*sizeof(double));p.context.Mark(1);
  Forward<<<p.blocks,128,0,stream>>>(p.samples,p.n,p.grid,p.coefficients,p.intermediate,p.values);Check(cudaGetLastError());
  Reduce<<<p.blocks,128,0,stream>>>(p.values,p.n,p.sums);Check(cudaGetLastError());Final<<<1,1,0,stream>>>(p.sums,p.blocks,p.result);Check(cudaGetLastError());
  if(derivative){Transpose<<<(3*p.grid.coefficients+3)/4,128,0,stream>>>(p.samples,p.offsets,p.edges,p.n,p.grid,p.intermediate,p.gradient);Check(cudaGetLastError());}
  p.context.Mark(2);double energy;p.context.Download(&energy,p.result,sizeof(double));
  if(derivative)p.context.Download(derivative,p.gradient,3*p.grid.coefficients*sizeof(double));
  p.context.Mark(3);p.context.FinishEvaluation();if(!std::isfinite(energy))throw std::runtime_error("CUDA regularization: nonfinite energy");return energy;
}
} }
