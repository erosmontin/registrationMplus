#pragma once
#include "mplus/Transforms.h"
#include "mplus/Outputs.h"
#include <vector>
#include <cmath>
namespace mplus
{
using ConsistencyPoint=itk::Point<double,3>;
using ConsistencyVector=itk::Vector<double,3>;
using ConsistencyGradient=itk::Array<double>;

inline std::vector<ConsistencyPoint> PhysicalSamples(const itk::ImageBase<3> * image,double spacing)
{
  if(!image || !std::isfinite(spacing) || spacing<=0) throw std::invalid_argument("consistency: invalid reference/sample spacing");
  const auto r=image->GetLargestPossibleRegion();unsigned int stride[3];
  for(int a=0;a<3;++a) stride[a]=std::max(1u,static_cast<unsigned int>(std::floor(spacing/image->GetSpacing()[a])));
  std::vector<ConsistencyPoint> result;itk::Index<3> i;
  for(i[2]=r.GetIndex()[2];i[2]<=r.GetUpperIndex()[2];i[2]+=stride[2])
   for(i[1]=r.GetIndex()[1];i[1]<=r.GetUpperIndex()[1];i[1]+=stride[1])
    for(i[0]=r.GetIndex()[0];i[0]<=r.GetUpperIndex()[0];i[0]+=stride[0])
    { ConsistencyPoint x;image->TransformIndexToPhysicalPoint(i,x);result.push_back(x); }
  if(result.empty()) throw std::invalid_argument("consistency: empty domain");
  return result;
}
// Analytic cubic spatial/parameter derivatives in physical coordinates. ITK's
// identity continuation outside the spline domain is retained explicitly.
struct SplineDifferential
{
  const BSplineTransform * transform;
  ConsistencyPoint Value(const ConsistencyPoint & x) const { return transform->TransformPoint(x); }
  itk::Matrix<double,3,3> Jacobian(const ConsistencyPoint & x) const
  {
    itk::Matrix<double,3,3> result;result.SetIdentity();
    BSplineTransform::WeightsType w;BSplineTransform::ParameterIndexArrayType indices;
    ConsistencyPoint unused;bool inside=false;transform->TransformPoint(x,unused,w,indices,inside);
    if(!inside) return result;
    const auto coefficient=transform->GetCoefficientImages()[0];
    itk::ContinuousIndex<double,3> q;coefficient->TransformPhysicalPointToContinuousIndex(x,q);
    const auto h=coefficient->GetSpacing();const auto size=coefficient->GetLargestPossibleRegion().GetSize();
    int start[3];double b[3][4],db[3][4];
    for(int a=0;a<3;++a)
    {
      const auto flat=indices[0];
      start[a]=a==0 ? flat%size[0] : a==1 ? (flat/size[0])%size[1] : flat/(size[0]*size[1]);
      for(int j=0;j<4;++j)
      {
        const double t=q[a]-start[a]-j,r=std::abs(t),s=t<0 ? -1:1;
        b[a][j]=r<1 ? (4-6*r*r+3*r*r*r)/6 : r<2 ? std::pow(2-r,3)/6 : 0;
        db[a][j]=(r<1 ? s*(-2*r+1.5*r*r) : r<2 ? -s*.5*(2-r)*(2-r) : 0)/h[a];
      }
    }
    itk::Matrix<double,3,3> local;local.Fill(0);
    const auto & p=transform->GetParameters();const auto n=transform->GetNumberOfParametersPerDimension();
    for(int k=0;k<4;++k)for(int j=0;j<4;++j)for(int i=0;i<4;++i)
    {
      const int v[3]={i,j,k};
      const auto index=start[0]+i+size[0]*(start[1]+j+size[1]*(start[2]+k));
      for(int a=0;a<3;++a)
      {
        double derivative=1;
        for(int d=0;d<3;++d) derivative*=d==a ? db[d][v[d]]:b[d][v[d]];
        for(int c=0;c<3;++c) local[c][a]+=p[c*n+index]*derivative;
      }
    }
    local=local*transform->GetTransformDomainDirection().GetInverse();
    for(int c=0;c<3;++c)for(int a=0;a<3;++a)result[c][a]+=local[c][a];
    return result;
  }
  void Accumulate(const ConsistencyPoint & x,const ConsistencyVector & outputGradient,ConsistencyGradient & gradient) const
  {
    BSplineTransform::WeightsType weights;BSplineTransform::ParameterIndexArrayType indices;
    ConsistencyPoint unused;bool inside=false;transform->TransformPoint(x,unused,weights,indices,inside);
    if(!inside)return;
    const auto n=transform->GetNumberOfParametersPerDimension();
    for(unsigned int k=0;k<BSplineTransform::NumberOfWeights;++k)
      for(unsigned int c=0;c<3;++c)gradient[c*n+indices[k]]+=weights[k]*outputGradient[c];
  }
};
struct ConsistencyReport
{
  double energy=0,fixedRMSMM=0,movingRMSMM=0,fixedMaxMM=0,movingMaxMM=0;
  std::size_t fixedSamples=0,movingSamples=0;
};
// R = weight/2 [mean_x |B(F(x))-x|² + mean_y |F(B(y))-y|²].
// Parameter derivatives include the spatial Jacobian of the outer map.
template<class TForward,class TBackward>
ConsistencyReport InverseConsistency(const TForward & forward,const TBackward & backward,
  const std::vector<ConsistencyPoint> & fixed,const std::vector<ConsistencyPoint> & moving,
  double weight,ConsistencyGradient * forwardGradient=nullptr,ConsistencyGradient * backwardGradient=nullptr,double movingWeight=-1)
{
  if(movingWeight==-1)movingWeight=weight;
  if(!std::isfinite(weight) || weight<0 || !std::isfinite(movingWeight)||movingWeight<0||fixed.empty() || moving.empty()) throw std::invalid_argument("consistency: invalid weight/domains");
  ConsistencyReport report;report.fixedSamples=fixed.size();report.movingSamples=moving.size();
  const auto direction=[&](const auto & inner,const auto & outer,const auto & points,auto * innerGradient,auto * outerGradient,double & rms,double & maximum,double domainWeight)
  {
    double squared=0;const double scale=domainWeight/points.size();
    for(const auto & x:points)
    {
      const auto y=inner.Value(x);const auto error=outer.Value(y)-x;const double norm=error.GetNorm();
      squared+=norm*norm;maximum=std::max(maximum,norm);
      if(innerGradient)
      {
        const auto j=outer.Jacobian(y);ConsistencyVector force;force.Fill(0);
        for(int a=0;a<3;++a)for(int c=0;c<3;++c)force[a]+=j[c][a]*error[c]*scale;
        inner.Accumulate(x,force,*innerGradient);
      }
      if(outerGradient)outer.Accumulate(y,error*scale,*outerGradient);
    }
    rms=std::sqrt(squared/points.size());
    return domainWeight*.5*squared/points.size();
  };
  report.energy=direction(forward,backward,fixed,forwardGradient,backwardGradient,report.fixedRMSMM,report.fixedMaxMM,weight)
              +direction(backward,forward,moving,backwardGradient,forwardGradient,report.movingRMSMM,report.movingMaxMM,movingWeight);
  return report;
}
} // namespace mplus
