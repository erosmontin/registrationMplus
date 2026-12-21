#include "BSplineMSE.h"
#include "CubicSupport.h"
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
    const double * fixed, const int * bases, const double * factors, int row,int plane,const double * coefficients,
    std::size_t n, std::size_t nc, Probe * output, double * squares, double * counts, bool derivative, bool unitSensitivity=false)
{
  const std::size_t i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if(i>=n) return;
  Probe probe{};
  for(int d=0;d<3;++d)
  {
    double sum=0;
    for(int k=0;k<64;++k)
    {
      if(bases[i]>=0)
      {
        const int x=k&3,y=(k>>2)&3,z=k>>4,j=bases[i]+x+row*y+plane*z;
        const double w=factors[x*n+i]*factors[(4+y)*n+i]*factors[(8+z)*n+i];
        sum+=w*coefficients[d*nc+j];
      }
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
    const double difference=unitSensitivity?.5:probe.value-fixed[i];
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
                          const int * bases,const double * factors,std::size_t n,int row,int plane,std::size_t nc, const double * result, double * gradient, bool normalize=true)
{
  const int lane=threadIdx.x%32;
  const std::size_t column=static_cast<std::size_t>(blockIdx.x)*4+threadIdx.x/32;
  if(column>=3*nc) return;
  const auto coefficient=column%nc; const int d=column/nc;
  double sum=0;
  for(auto j=offsets[coefficient]+lane;j<offsets[coefficient+1];j+=32)
  {
    const auto i=samples[j];const int offset=coefficient-bases[i];
    const int z=offset/plane,y=(offset%plane)/row,x=offset%row;
    const double w=factors[x*n+i]*factors[(4+y)*n+i]*factors[(8+z)*n+i];
    sum+=w*probes[i].sensitivity[d];
  }
  for(int offset=16;offset;offset/=2) sum+=__shfl_down_sync(0xffffffff,sum,offset);
  if(!lane) gradient[column]=normalize?(result[1]?sum/result[1]:0):sum;
}
// ITK Mattes uses cubic moving Parzen windows and zero-order fixed windows.
// Fixed-bin adjacency is immutable. Each bin gathers its own samples, avoiding
// FP64 atomics, histogram/parameter tensors and per-evaluation allocations.
__device__ double Cubic(double u)
{
  double a=fabs(u),q=a*a;
  return a<1?(4-6*q+3*q*a)/6:(a<2?(8-12*a+6*q-q*a)/6:0);
}
__device__ double CubicDerivative(double u)
{
  if(u>=0 && u<1) return -2*u+1.5*u*u;
  if(u>-1 && u<0) return -2*u-1.5*u*u;
  if(u>=1 && u<2) return -2+2*u-.5*u*u;
  if(u>-2 && u<=-1) return 2+2*u+.5*u*u;
  return 0;
}
__device__ double Interpolate(const float * image,Geometry g,const double * ci)
{
  long low[3];double f[3];
  for(int a=0;a<3;++a){low[a]=static_cast<long>(floor(ci[a]));f[a]=ci[a]-low[a];}
  double xy[2];
  for(int z=0;z<2;++z)
  {
    double v[4];for(int c=0;c<4;++c)v[c]=Pixel(image,g,low[0]+(c&1),low[1]+((c>>1)&1),low[2]+z);
    double a=v[0]+(v[1]-v[0])*f[0],b=v[2]+(v[3]-v[2])*f[0];xy[z]=a+(b-a)*f[1];
  }
  return xy[0]+(xy[1]-xy[0])*f[2];
}
__global__ void HistogramBins(const Probe * probes,const int * offsets,const int * samples,
                              Histogram h,double * pdf,double * fixedMass)
{
  int bin=blockIdx.x*blockDim.x+threadIdx.x;if(bin>=h.bins*h.bins)return;
  int f=bin/h.bins,m=bin%h.bins;double sum=0,count=0;
  const double width=(h.maximum-h.minimum)/(h.bins-4),minimum=h.minimum/width-2;
  for(int j=offsets[f];j<offsets[f+1];++j)
  {
    const auto p=probes[samples[j]];
    if(!p.valid || p.value<h.minimum || p.value>h.maximum)continue;
    count+=1;double t=p.value/width-minimum;int center=max(2,min(h.bins-3,static_cast<int>(t)));
    if(m>=center-1 && m<=center+2)sum+=Cubic(m-t);
  }
  pdf[bin]=sum;if(!m)fixedMass[f]=count;
}
// Small histogram only, independent of parameter count. Normalization follows
// ITK's joint-PDF mass, while its derivative uses accepted sample count.
__global__ void HistogramObjective(Histogram h,double * pdf,double * fixedMass,
                                    double * movingMass,double * forces,double * result)
{
  double mass=0,count=0;for(int f=0;f<h.bins;++f){count+=fixedMass[f];movingMass[f]=0;}
  for(int j=0;j<h.bins*h.bins;++j)mass+=pdf[j];
  if(!(mass>0)){result[0]=0;result[1]=0;return;}
  const double epsilon=2.2204460492503131e-16;
  double hf=0,hm=0,hj=0,mi=0;
  for(int j=0;j<h.bins*h.bins;++j){pdf[j]/=mass;movingMass[j%h.bins]+=pdf[j];}
  for(int f=0;f<h.bins;++f)
  {
    double pf=0;
    if(h.normalized){for(int m=0;m<h.bins;++m)pf+=pdf[f*h.bins+m];}
    else pf=fixedMass[f]/count;
    fixedMass[f]=pf;if(pf>epsilon)hf-=pf*log(pf);
    double pm=movingMass[f];if(pm>epsilon)hm-=pm*log(pm);
  }
  for(int f=0;f<h.bins;++f)for(int m=0;m<h.bins;++m)
  {
    const int j=f*h.bins+m;double p=pdf[j],pm=movingMass[m],pf=fixedMass[f];
    if(p>epsilon)hj-=p*log(p);
    if(p>epsilon && pm>epsilon && pf>epsilon)mi+=p*(log(p/pm)-log(pf));
  }
  double nmi=hj<1e-12?0:(hf+hm)/hj;
  result[0]=h.normalized?-nmi:-mi;result[1]=count;
  for(int j=0;j<h.bins*h.bins;++j)
  {
    double p=pdf[j],pm=movingMass[j%h.bins];
    if(h.normalized)
      forces[j]=hj<1e-12?0:(nmi*(1+(p>epsilon?log(p):0))-(1+(pm>epsilon?log(pm):0)))/hj;
    else forces[j]=p>epsilon && pm>epsilon?log(p/pm):0;
  }
}
__global__ void HistogramSensitivity(const float * image,Geometry g,Probe * probes,std::size_t n,
                                    const int * fixedBins,Histogram h,const double * forces)
{
  const std::size_t i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;
  auto & p=probes[i];for(int d=0;d<3;++d)p.sensitivity[d]=0;
  if(!p.valid || p.value<h.minimum || p.value>h.maximum)return;
  const double width=(h.maximum-h.minimum)/(h.bins-4),minimum=h.minimum/width-2;
  double t=p.value/width-minimum;int center=max(2,min(h.bins-3,static_cast<int>(t)));
  double force=0;for(int m=center-1;m<=center+2;++m)force+=CubicDerivative(m-t)*forces[fixedBins[i]*h.bins+m]/width;
  // Preserve ITK's physical central-difference derivative convention (half a
  // spacing in each WORLD axis), including zero gradients at image boundaries.
  for(int d=0;d<3;++d)
  {
    double ci[2][3];bool valid=true;
    for(int side=0;side<2;++side)for(int a=0;a<3;++a)
    {
      ci[side][a]=0;
      for(int k=0;k<3;++k)ci[side][a]+=g.physicalToIndex[a*3+k]*((p.point[k]+(k==d?(side?1:-1)*.5*g.spacing[d]:0))-g.origin[k]);
      valid=valid && ci[side][a]>=g.start[a]-.5 && ci[side][a]<g.start[a]+g.size[a]-.5;
    }
    if(valid)p.sensitivity[d]=force*(Interpolate(image,g,ci[1])-Interpolate(image,g,ci[0]))/g.spacing[d];
  }
}

// NGF retains ITK's float image/vector storage and double physical adjoints.
// No default stream, double atomics or dense transform Jacobians.
__device__ std::size_t GridOffset(int x,int y,int z,Geometry g)
{
  x=max(0,min(g.size[0]-1,x));y=max(0,min(g.size[1]-1,y));z=max(0,min(g.size[2]-1,z));
  return (static_cast<std::size_t>(z)*g.size[1]+y)*g.size[0]+x;
}
__device__ void GridIndex(std::size_t i,Geometry g,int * x)
{ x[0]=i%g.size[0];i/=g.size[0];x[1]=i%g.size[1];x[2]=i/g.size[1]; }
__global__ void NGFWarp(const Probe * probes,std::size_t n,float * warped)
{
  auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;
  warped[i]=probes[i].valid?static_cast<float>(fmax(-3.4028234663852886e38,fmin(3.4028234663852886e38,probes[i].value))):0;
}
__global__ void NGFRaw(const float * warped,std::size_t n,NGFSettings settings,float * raw,double * norms,double * counts)
{
  auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;
  auto g=settings.grid;int x[3];GridIndex(i,g,x);float local[3];
  for(int a=0;a<3;++a)
  {
    int lower[3]={x[0],x[1],x[2]},upper[3]={x[0],x[1],x[2]};--lower[a];++upper[a];
    // NeighborhoodInnerProduct casts the operator coefficient to float before
    // multiplying the input converted to double, then casts the axis sum.
    local[a]=static_cast<float>(static_cast<float>(-.5/g.spacing[a])*static_cast<double>(warped[GridOffset(lower[0],lower[1],lower[2],g)])+
                               static_cast<float>( .5/g.spacing[a])*static_cast<double>(warped[GridOffset(upper[0],upper[1],upper[2],g)]));
  }
  double norm=0;
  for(int d=0;d<3;++d)
  {
    double value=0;for(int a=0;a<3;++a)value+=settings.direction[d*3+a]*local[a];
    float r=static_cast<float>(value);raw[3*i+d]=r;norm+=static_cast<double>(r)*r;
  }
  norms[i]=sqrt(norm);counts[i]=1;
}
__global__ void NGFSetEta(const double * result,double noise,double * eta,int slot)
{ eta[slot]=result[0]*noise; }
__device__ float DotF(const float * a,const float * b)
{
  // ITK CovariantVector<float>::operator*: float products, double
  // NumericTraits<float>::AccumulateType, then one rounding to float.
  double v=0;for(int d=0;d<3;++d)v+=static_cast<double>(a[d]*b[d]);
  return static_cast<float>(v);
}
__device__ double NGFKernel(int kind,const float * m,const float * f,float * derivative)
{
  double mf=DotF(m,f),mm=DotF(m,m),ff=DotF(f,f),value=0;
  if(kind==0){value=-mf*mf;for(int d=0;d<3;++d)derivative[d]=static_cast<float>(-2.*mf*f[d]);}
  else if(kind==1)
  {
    float c[3]={m[1]*f[2]-m[2]*f[1],m[2]*f[0]-m[0]*f[2],m[0]*f[1]-m[1]*f[0]};
    value=DotF(c,c);for(int d=0;d<3;++d)derivative[d]=static_cast<float>(2.*(ff*m[d]-mf*f[d]));
  }
  else if(kind==2)
  {
    const double product=mm*ff,c=product!=0?mf/sqrt(product):0,ratio=mm!=0?mf/mm:0;
    const double h=ff-mf*c;value=.5*h*h;
    for(int d=0;d<3;++d)derivative[d]=static_cast<float>(-h*c*(2.*f[d]-ratio*m[d]));
  }
  else
  {
    float delta[3],other[3];for(int d=0;d<3;++d){delta[d]=m[d]-f[d];other[d]=kind==3?f[d]:m[d]+f[d];}
    double v=DotF(delta,other);value=v*v;
    for(int d=0;d<3;++d)derivative[d]=static_cast<float>((kind==3?2.:4.)*v*(kind==3?f[d]:m[d]));
  }
  return value;
}
__global__ void NGFLocal(const float * raw,const float * fixed,const unsigned char * region,
                         std::size_t n,double metricCount,NGFSettings settings,const double * eta,
                         double * values,double * counts,double * etaParts,double * adjoint,bool derivative)
{
  auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;
  counts[i]=region[i]?1:0;values[i]=0;etaParts[i]=0;for(int d=0;d<3;++d)adjoint[3*i+d]=0;
  if(!region[i])return;
  float m[3],md[3];double norm=0;for(int d=0;d<3;++d)norm+=static_cast<double>(raw[3*i+d])*raw[3*i+d];
  double den2=norm+(settings.precomputed?0:eta[0]*eta[0]),den=sqrt(den2);
  for(int d=0;d<3;++d)m[d]=settings.precomputed || !(den2>0)?raw[3*i+d]:static_cast<float>(raw[3*i+d]/den);
  values[i]=NGFKernel(settings.evaluator,m,fixed+3*i,md);
  if(!derivative)return;
  if(settings.precomputed){for(int d=0;d<3;++d)adjoint[3*i+d]=md[d]/metricCount;return;}
  if(!(den2>0))return;
  double dot=0;for(int d=0;d<3;++d)dot+=static_cast<double>(md[d])*raw[3*i+d];
  for(int d=0;d<3;++d)adjoint[3*i+d]=(md[d]/den-static_cast<double>(raw[3*i+d])*dot/(den2*den))/metricCount;
  etaParts[i]=-eta[0]*dot/(den2*den);
}
__global__ void NGFAddEta(const float * raw,std::size_t n,double noise,const double * eta,double * adjoint)
{
  auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n || !(eta[0]>2.2204460492503131e-16) || noise==0)return;
  double norm=0;for(int d=0;d<3;++d)norm+=static_cast<double>(raw[3*i+d])*raw[3*i+d];
  if(!(norm>0))return;
  const double scale=eta[1]*noise/(n*sqrt(norm));
  for(int d=0;d<3;++d)adjoint[3*i+d]+=scale*raw[3*i+d];
}
__device__ double NGFIndexAdjoint(const double * adjoint,std::size_t i,int axis,NGFSettings s)
{ double v=0;for(int d=0;d<3;++d)v+=s.direction[d*3+axis]*adjoint[3*i+d];return v/s.grid.spacing[axis]; }
__global__ void NGFDivergence(const double * adjoint,std::size_t n,NGFSettings s,Probe * probes)
{
  auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;
  int x[3];GridIndex(i,s.grid,x);double value=0;
  for(int a=0;a<3;++a)
  {
    int lo[3]={x[0],x[1],x[2]},hi[3]={x[0],x[1],x[2]};--lo[a];++hi[a];
    if(x[a]>0)value+=.5*NGFIndexAdjoint(adjoint,GridOffset(lo[0],lo[1],lo[2],s.grid),a,s);
    if(x[a]+1<s.grid.size[a])value-=.5*NGFIndexAdjoint(adjoint,GridOffset(hi[0],hi[1],hi[2],s.grid),a,s);
    if(x[a]==0)value-=.5*NGFIndexAdjoint(adjoint,i,a,s);
    if(x[a]+1==s.grid.size[a])value+=.5*NGFIndexAdjoint(adjoint,i,a,s);
  }
  for(int d=0;d<3;++d)probes[i].sensitivity[d]*=value;
}
__device__ double VectorPixel(const float * image,Geometry g,const long * p,int component)
{
  long q[3];for(int a=0;a<3;++a)q[a]=max(g.start[a],min(g.start[a]+g.size[a]-1,p[a]))-g.start[a];
  return image[3*((q[2]*g.size[1]+q[1])*g.size[0]+q[0])+component];
}
__global__ void NGFVectorWarp(const float * image,Geometry g,std::size_t n,Probe * probes,float * output)
{
  auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;
  double ci[3];bool inside=true;long low[3];double f[3];
  for(int a=0;a<3;++a)
  {
    ci[a]=0;for(int d=0;d<3;++d)ci[a]+=g.physicalToIndex[a*3+d]*(probes[i].point[d]-g.origin[d]);
    inside=inside && ci[a]>=g.start[a]-.5 && ci[a]<g.start[a]+g.size[a]-.5;
    low[a]=static_cast<long>(floor(ci[a]));f[a]=ci[a]-low[a];
  }
  probes[i].valid=inside;
  for(int c=0;c<3;++c)
  {
    output[3*i+c]=0;if(!inside)continue;
    double v[8];for(int k=0;k<8;++k){long p[3]={low[0]+(k&1),low[1]+((k>>1)&1),low[2]+((k>>2)&1)};v[k]=VectorPixel(image,g,p,c);}
    double xy[2];for(int z=0;z<2;++z){int k=4*z;double a=v[k]+(v[k+1]-v[k])*f[0],b=v[k+2]+(v[k+3]-v[k+2])*f[0];xy[z]=a+(b-a)*f[1];}
    output[3*i+c]=static_cast<float>(xy[0]+(xy[1]-xy[0])*f[2]);
  }
}
__global__ void NGFVectorSensitivity(const float * image,Geometry g,std::size_t n,const double * adjoint,Probe * probes)
{
  auto i=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;
  auto & probe=probes[i];for(int d=0;d<3;++d)probe.sensitivity[d]=0;if(!probe.valid)return;
  double ci[3];long low[3];int bit[3]={-1,-1,-1},knots=0;
  for(int a=0;a<3;++a){ci[a]=0;for(int d=0;d<3;++d)ci[a]+=g.physicalToIndex[a*3+d]*(probe.point[d]-g.origin[d]);
    double nearest=round(ci[a]);low[a]=static_cast<long>(floor(ci[a]));if(fabs(ci[a]-nearest)<=1e-10*fmax(1.,fabs(ci[a]))){low[a]=static_cast<long>(nearest);bit[a]=knots++;}}
  double gradients[8][3][3]{};
  for(int pattern=0;pattern<(1<<knots);++pattern)
  {
    long cell[3];double f[3];for(int a=0;a<3;++a){cell[a]=low[a]-((bit[a]>=0 && !(pattern&(1<<bit[a])))?1:0);f[a]=ci[a]-cell[a];}
    for(int k=0;k<8;++k){long p[3]={cell[0]+(k&1),cell[1]+((k>>1)&1),cell[2]+((k>>2)&1)};
      for(int a=0;a<3;++a){double w=(k&(1<<a))?1.:-1.;for(int b=0;b<3;++b)if(a!=b)w*=k&(1<<b)?f[b]:1-f[b];
        for(int c=0;c<3;++c)gradients[pattern][a][c]+=VectorPixel(image,g,p,c)*w;}}
  }
  for(int d=0;d<3;++d){int plus=0,minus=0;for(int a=0;a<3;++a)if(bit[a]>=0){if(g.physicalToIndex[a*3+d]>=0)plus|=1<<bit[a];else minus|=1<<bit[a];}
    double value=0;for(int a=0;a<3;++a)for(int c=0;c<3;++c)value+=.5*adjoint[3*i+c]*(gradients[plus][a][c]+gradients[minus][a][c])*g.physicalToIndex[a*3+d];probe.sensitivity[d]=value;}
}

}
struct BSplineMSE::Impl
{
  Context context;
  Geometry geometry;
  std::size_t n,nc,blocks;
  float * image;
  double * points,*fixed,*weights,*coefficients,*squares,*counts,*sums,*totals,*result,*gradient;
  int * bases,*edgeSamples;
  int row=0,plane=0;
  std::size_t * offsets;
  Probe * probes;
  Histogram histogram;
  NGFSettings ngf;double metricCount=0;
  float * ngfFixed=nullptr,* ngfMoving=nullptr,* ngfWarped=nullptr,* ngfRaw=nullptr;
  unsigned char * ngfRegion=nullptr;
  double * ngfEta=nullptr,* ngfEtaParts=nullptr,* ngfAdjoint=nullptr;
  int * fixedBins=nullptr,* binOffsets=nullptr,* binSamples=nullptr;
  double * pdf=nullptr,* fixedMass=nullptr,* movingMass=nullptr,* forces=nullptr;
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
    // Bound device storage before staging support arrays. No dense Jacobian.
    const auto estimate=CheckedBytes(voxels,sizeof(float))+CheckedBytes(n,480)+CheckedBytes(nc,64)+64;
    context.RequireMemory(estimate);
    cudaFuncAttributes attributes{};Check(cudaFuncGetAttributes(&attributes,EvaluatePoints));
    const auto support=BuildCubicSupport(samples,nc);row=support.row;plane=support.plane;
    std::vector<double> hostPoints(CheckedBytes(n,3)),hostFixed(n);
    for(std::size_t i=0;i<n;++i){hostFixed[i]=samples[i].fixedValue;for(int d=0;d<3;++d)hostPoints[d*n+i]=samples[i].point[d];}
    image=Allocate<float>(voxels);points=Allocate<double>(3*n);fixed=Allocate<double>(n);
    weights=Allocate<double>(12*n);bases=Allocate<int>(n);coefficients=Allocate<double>(3*nc);
    squares=Allocate<double>(n);counts=Allocate<double>(n);probes=Allocate<Probe>(n);
    sums=Allocate<double>(blocks);totals=Allocate<double>(blocks);result=Allocate<double>(2);gradient=Allocate<double>(3*nc);
    offsets=Allocate<std::size_t>(nc+1);edgeSamples=Allocate<int>(support.edgeSamples.size());
    context.Upload(image,input,CheckedBytes(voxels,sizeof(float)));
    context.Upload(points,hostPoints.data(),CheckedBytes(3*n,sizeof(double)));
    context.Upload(fixed,hostFixed.data(),CheckedBytes(n,sizeof(double)));
    context.Upload(weights,support.factors.data(),CheckedBytes(12*n,sizeof(double)));
    context.Upload(bases,support.bases.data(),CheckedBytes(n,sizeof(int)));
    context.Upload(offsets,support.offsets.data(),CheckedBytes(nc+1,sizeof(std::size_t)));
    context.Upload(edgeSamples,support.edgeSamples.data(),CheckedBytes(support.edgeSamples.size(),sizeof(int)));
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
  EvaluatePoints<<<p.blocks,128,0,stream>>>(p.image,p.geometry,p.points,p.fixed,p.bases,p.weights,p.row,p.plane,p.coefficients,p.n,p.nc,p.probes,p.squares,p.counts,derivative!=nullptr);
  Check(cudaGetLastError());
  Reduce<<<p.blocks,128,0,stream>>>(p.squares,p.counts,p.n,p.sums,p.totals);Check(cudaGetLastError());
  FinalReduce<<<1,1,0,stream>>>(p.sums,p.totals,p.blocks,p.result);Check(cudaGetLastError());
  if(derivative) { Transpose<<<(3*p.nc+3)/4,128,0,stream>>>(p.probes,p.offsets,p.edgeSamples,p.bases,p.weights,p.n,p.row,p.plane,p.nc,p.result,p.gradient);Check(cudaGetLastError()); }
  p.context.Mark(2);
  double result[2];
  p.context.Download(result,p.result,sizeof(result));
  if(derivative) p.context.Download(derivative,p.gradient,CheckedBytes(3*p.nc,sizeof(double)));
  p.context.Mark(3);p.context.FinishEvaluation();
  if(!result[1] || result[1]<p.n/4) throw std::runtime_error("CUDA MSE: too many samples outside moving image buffer");
  return result[0];
}

void BSplineMSE::ConfigureHistogram(Histogram h,const std::vector<int> & bins)
{
  auto & p=*m_Impl;auto lock=p.context.Acquire();Context::DeviceScope scope(p.context.Stats().device);
  if(p.pdf || h.bins<5 || h.bins>32768 || !std::isfinite(h.minimum) || !std::isfinite(h.maximum) || !(h.maximum>h.minimum) || bins.size()!=p.n)
    throw std::invalid_argument("CUDA histogram requires finite nonconstant range, >=5 bins and matching fixed samples; configure once");
  std::vector<int> offsets(h.bins+1,0),samples(p.n);
  for(int b:bins){if(b<0 || b>=h.bins)throw std::invalid_argument("CUDA fixed bin outside histogram");++offsets[b+1];}
  for(int b=1;b<=h.bins;++b)offsets[b]+=offsets[b-1];auto next=offsets;
  for(std::size_t i=0;i<p.n;++i)samples[next[bins[i]]++]=i;
  p.histogram=h;p.fixedBins=p.Allocate<int>(p.n);p.binOffsets=p.Allocate<int>(h.bins+1);p.binSamples=p.Allocate<int>(p.n);
  const auto cells=CheckedBytes(h.bins,h.bins);
  p.pdf=p.Allocate<double>(cells);p.forces=p.Allocate<double>(cells);
  p.fixedMass=p.Allocate<double>(h.bins);p.movingMass=p.Allocate<double>(h.bins);
  p.context.Upload(p.fixedBins,bins.data(),CheckedBytes(p.n,sizeof(int)));
  p.context.Upload(p.binOffsets,offsets.data(),CheckedBytes(h.bins+1,sizeof(int)));
  p.context.Upload(p.binSamples,samples.data(),CheckedBytes(p.n,sizeof(int)));p.context.Synchronize();
}
double BSplineMSE::EvaluateHistogram(const double * coefficients,double * derivative)
{
  auto & p=*m_Impl;auto lock=p.context.Acquire();Context::DeviceScope scope(p.context.Stats().device);
  if(!p.pdf)throw std::runtime_error("CUDA histogram not configured");
  auto stream=static_cast<cudaStream_t>(p.context.Stream());
  p.context.Mark(0);p.context.Upload(p.coefficients,coefficients,CheckedBytes(3*p.nc,sizeof(double)));p.context.Mark(1);
  EvaluatePoints<<<p.blocks,128,0,stream>>>(p.image,p.geometry,p.points,p.fixed,p.bases,p.weights,p.row,p.plane,p.coefficients,p.n,p.nc,p.probes,p.squares,p.counts,false);Check(cudaGetLastError());
  HistogramBins<<<(p.histogram.bins*p.histogram.bins+127)/128,128,0,stream>>>(p.probes,p.binOffsets,p.binSamples,p.histogram,p.pdf,p.fixedMass);Check(cudaGetLastError());
  HistogramObjective<<<1,1,0,stream>>>(p.histogram,p.pdf,p.fixedMass,p.movingMass,p.forces,p.result);Check(cudaGetLastError());
  if(derivative)
  {
    HistogramSensitivity<<<p.blocks,128,0,stream>>>(p.image,p.geometry,p.probes,p.n,p.fixedBins,p.histogram,p.forces);Check(cudaGetLastError());
    Transpose<<<(3*p.nc+3)/4,128,0,stream>>>(p.probes,p.offsets,p.edgeSamples,p.bases,p.weights,p.n,p.row,p.plane,p.nc,p.result,p.gradient);Check(cudaGetLastError());
  }
  p.context.Mark(2);double result[2];p.context.Download(result,p.result,sizeof(result));
  if(derivative)p.context.Download(derivative,p.gradient,CheckedBytes(3*p.nc,sizeof(double)));
  p.context.Mark(3);p.context.FinishEvaluation();
  if(!result[1] || result[1]<p.n/16)throw std::runtime_error("CUDA Mattes: too many samples outside moving image buffer");
  return result[0];
}

void BSplineMSE::ConfigureNGF(NGFSettings settings,const std::vector<float> & fixedVectors,
                             const std::vector<unsigned char> & region,const std::vector<float> & movingVectors)
{
  auto & p=*m_Impl;auto lock=p.context.Acquire();Context::DeviceScope scope(p.context.Stats().device);
  std::size_t pixels=1;for(int a=0;a<3;++a){if(settings.grid.size[a]<1 || settings.grid.start[a]!=0 || !(settings.grid.spacing[a]>0))throw std::invalid_argument("CUDA NGF requires positive zero-indexed output grid");pixels=CheckedBytes(pixels,settings.grid.size[a]);}
  std::size_t movingPixels=1;for(int a=0;a<3;++a)movingPixels=CheckedBytes(movingPixels,p.geometry.size[a]);
  if(p.ngfFixed || fixedVectors.size()!=3*p.n || region.size()!=p.n || pixels!=p.n || settings.evaluator<0 || settings.evaluator>4 || !std::isfinite(settings.noise) || settings.noise<0 || (settings.precomputed && movingVectors.size()!=3*movingPixels))
    throw std::invalid_argument("CUDA NGF: invalid settings, fields or output grid");
  for(auto v:region)p.metricCount+=v?1:0;if(!p.metricCount)throw std::invalid_argument("CUDA NGF metric region is empty");
  p.ngf=settings;p.ngfFixed=p.Allocate<float>(3*p.n);p.ngfRaw=p.Allocate<float>(3*p.n);p.ngfWarped=p.Allocate<float>(p.n);
  p.ngfRegion=p.Allocate<unsigned char>(p.n);p.ngfEta=p.Allocate<double>(2);p.ngfEtaParts=p.Allocate<double>(p.n);p.ngfAdjoint=p.Allocate<double>(3*p.n);
  p.context.Upload(p.ngfFixed,fixedVectors.data(),CheckedBytes(3*p.n,sizeof(float)));p.context.Upload(p.ngfRegion,region.data(),p.n);
  double eta[2]={0,0};p.context.Upload(p.ngfEta,eta,sizeof(eta));
  if(settings.precomputed){p.ngfMoving=p.Allocate<float>(3*movingPixels);p.context.Upload(p.ngfMoving,movingVectors.data(),CheckedBytes(3*movingPixels,sizeof(float)));}
  p.context.Synchronize();
}
NGFInspection BSplineMSE::InspectNGF() const
{
  auto & p=*m_Impl;
  if(!p.ngfFixed || p.ngf.precomputed)throw std::invalid_argument("NGF inspection requires dynamic NGF");
  auto lock=p.context.Acquire();Context::DeviceScope scope(p.context.Stats().device);
  NGFInspection out;out.noise=p.ngf.noise;
  out.warped.resize(p.n);out.raw.resize(3*p.n);
  p.context.Download(out.warped.data(),p.ngfWarped,sizeof(float)*p.n);
  p.context.Download(out.raw.data(),p.ngfRaw,sizeof(float)*3*p.n);
  p.context.Download(&out.effectiveEta,p.ngfEta,sizeof(double));
  p.context.Synchronize();
  return out;
}

double BSplineMSE::EvaluateNGF(const double * coefficients,double * derivative)
{
  auto & p=*m_Impl;auto lock=p.context.Acquire();Context::DeviceScope scope(p.context.Stats().device);
  if(!p.ngfFixed)throw std::runtime_error("CUDA NGF not configured");auto stream=static_cast<cudaStream_t>(p.context.Stream());
  p.context.Mark(0);p.context.Upload(p.coefficients,coefficients,CheckedBytes(3*p.nc,sizeof(double)));p.context.Mark(1);
  EvaluatePoints<<<p.blocks,128,0,stream>>>(p.image,p.geometry,p.points,p.fixed,p.bases,p.weights,p.row,p.plane,p.coefficients,p.n,p.nc,p.probes,p.squares,p.counts,derivative && !p.ngf.precomputed,true);Check(cudaGetLastError());
  if(p.ngf.precomputed){NGFVectorWarp<<<p.blocks,128,0,stream>>>(p.ngfMoving,p.geometry,p.n,p.probes,p.ngfRaw);Check(cudaGetLastError());}
  else
  {
    NGFWarp<<<p.blocks,128,0,stream>>>(p.probes,p.n,p.ngfWarped);Check(cudaGetLastError());
    NGFRaw<<<p.blocks,128,0,stream>>>(p.ngfWarped,p.n,p.ngf,p.ngfRaw,p.squares,p.counts);Check(cudaGetLastError());
    Reduce<<<p.blocks,128,0,stream>>>(p.squares,p.counts,p.n,p.sums,p.totals);Check(cudaGetLastError());
    FinalReduce<<<1,1,0,stream>>>(p.sums,p.totals,p.blocks,p.result);Check(cudaGetLastError());
    NGFSetEta<<<1,1,0,stream>>>(p.result,p.ngf.noise,p.ngfEta,0);Check(cudaGetLastError());
  }
  NGFLocal<<<p.blocks,128,0,stream>>>(p.ngfRaw,p.ngfFixed,p.ngfRegion,p.n,p.metricCount,p.ngf,p.ngfEta,p.squares,p.counts,p.ngfEtaParts,p.ngfAdjoint,derivative!=nullptr);Check(cudaGetLastError());
  if(derivative)
  {
    if(p.ngf.precomputed){NGFVectorSensitivity<<<p.blocks,128,0,stream>>>(p.ngfMoving,p.geometry,p.n,p.ngfAdjoint,p.probes);Check(cudaGetLastError());}
    else
    {
      Reduce<<<p.blocks,128,0,stream>>>(p.ngfEtaParts,p.counts,p.n,p.sums,p.totals);Check(cudaGetLastError());
      FinalReduce<<<1,1,0,stream>>>(p.sums,p.totals,p.blocks,p.result);Check(cudaGetLastError());
      NGFSetEta<<<1,1,0,stream>>>(p.result,1,p.ngfEta,1);Check(cudaGetLastError());
      NGFAddEta<<<p.blocks,128,0,stream>>>(p.ngfRaw,p.n,p.ngf.noise,p.ngfEta,p.ngfAdjoint);Check(cudaGetLastError());
      NGFDivergence<<<p.blocks,128,0,stream>>>(p.ngfAdjoint,p.n,p.ngf,p.probes);Check(cudaGetLastError());
    }
    Transpose<<<(3*p.nc+3)/4,128,0,stream>>>(p.probes,p.offsets,p.edgeSamples,p.bases,p.weights,p.n,p.row,p.plane,p.nc,p.result,p.gradient,false);Check(cudaGetLastError());
  }
  Reduce<<<p.blocks,128,0,stream>>>(p.squares,p.counts,p.n,p.sums,p.totals);Check(cudaGetLastError());
  FinalReduce<<<1,1,0,stream>>>(p.sums,p.totals,p.blocks,p.result);Check(cudaGetLastError());
  p.context.Mark(2);double result[2];p.context.Download(result,p.result,sizeof(result));
  if(derivative)p.context.Download(derivative,p.gradient,CheckedBytes(3*p.nc,sizeof(double)));
  p.context.Mark(3);p.context.FinishEvaluation();if(!std::isfinite(result[0]))throw std::runtime_error("CUDA NGF objective is nonfinite");return result[0];
}
std::vector<double> BSplineMSE::HistogramPDF() const
{
  auto & p=*m_Impl;auto lock=p.context.Acquire();Context::DeviceScope scope(p.context.Stats().device);
  if(!p.pdf || !p.context.Stats().evaluations)throw std::runtime_error("CUDA histogram PDF requires an evaluation");
  std::vector<double> pdf(CheckedBytes(p.histogram.bins,p.histogram.bins));
  p.context.Download(pdf.data(),p.pdf,CheckedBytes(pdf.size(),sizeof(double)));p.context.Synchronize();return pdf;
}
std::vector<Probe> BSplineMSE::Probes() const
{
  auto & p=*m_Impl;auto lock=p.context.Acquire();Context::DeviceScope scope(p.context.Stats().device);
  if(!p.context.Stats().evaluations) throw std::runtime_error("CUDA probes require an evaluation first");
  std::vector<Probe> result(p.n);p.context.Download(result.data(),p.probes,CheckedBytes(p.n,sizeof(Probe)));p.context.Synchronize();return result;
}
const Statistics & BSplineMSE::Stats() const { return m_Impl->context.Stats(); }
} }
