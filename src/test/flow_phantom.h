#pragma once
#include "core_phantom.h"
#include "mplus/TransformOps.h"
namespace flow_phantom
{
// Smooth invertible separable flow dx/dt = a*sin(pi*x/L), zero normal flow
// at the cube boundary. Exact solution and inverse (-a) on [-L,L].
inline phantom::Point Flow(const phantom::Point & p,double sign=1,double halfExtent=15)
{
  auto q=p;const double amplitudes[3]={.8,-.5,.35};
  for(int a=0;a<3;++a)
  {
    const double k=std::acos(-1.)/halfExtent;
    q[a]=2/k*std::atan(std::exp(sign*amplitudes[a]*k)*std::tan(k*p[a]/2));
  }
  return q;
}
inline double Intensity(const phantom::Point & p) { return phantom::Intensity(p)/180.; }
inline phantom::ImageType::Pointer Image(bool fixed)
{
  return phantom::Sample<phantom::ImageType>(16,2,[fixed](const phantom::Point & p){return fixed ? Flow(p):p;},Intensity);
}
inline mplus::FieldTransform::Pointer Field(const itk::ImageBase<3> * reference,double sign=1)
{
  auto field=mplus::MapLike<mplus::DoubleField>(reference);
  for(itk::ImageRegionIteratorWithIndex<mplus::DoubleField> it(field,field->GetLargestPossibleRegion());!it.IsAtEnd();++it)
  { phantom::Point x;field->TransformIndexToPhysicalPoint(it.GetIndex(),x);it.Set(Flow(x,sign)-x); }
  auto t=mplus::FieldTransform::New();t->SetDisplacementField(field);return t;
}
}
