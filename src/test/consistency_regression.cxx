#include "mplus/Consistency.h"
#include "mplus/BSplineInit.h"
#include "core_phantom.h"
#include <iostream>
void Require(bool x,const char * s){if(!x)throw std::runtime_error(s);}
int main()
{
 try
 {
  itk::Matrix<double,3,3> d;d.SetIdentity();d[0][0]=d[1][1]=std::cos(.3);d[1][0]=std::sin(.3);d[0][1]=-std::sin(.3);
  auto fixed=phantom::Allocate<phantom::ImageType>(9,1.7,d);auto moving=phantom::Allocate<phantom::ImageType>(8,1.9,d);
  auto h=fixed->GetSpacing();h[0]=1.3;h[2]=2.3;fixed->SetSpacing(h);
  auto f=mplus::MakeBSplineTransform(fixed.GetPointer(),6,3),b=mplus::MakeBSplineTransform(moving.GetPointer(),5,3);
  auto pf=f->GetParameters(),pb=b->GetParameters();
  for(std::size_t i=0;i<pf.Size();++i)pf[i]=.2+.1*std::sin(i*.79);
  for(std::size_t i=0;i<pb.Size();++i)pb[i]=-.12+.06*std::cos(i*.91);
  f->SetParameters(pf);b->SetParameters(pb);
  auto sf=mplus::PhysicalSamples(fixed,3),sm=mplus::PhysicalSamples(moving,3);
  mplus::ConsistencyGradient gf(pf.Size()),gb(pb.Size());gf.Fill(0);gb.Fill(0);
  auto value=mplus::InverseConsistency(mplus::SplineDifferential{f},mplus::SplineDifferential{b},sf,sm,.7,&gf,&gb,.2);
  double analytic=0;
  for(std::size_t i=0;i<pf.Size();++i)analytic+=gf[i]*std::sin(i*.45);
  for(std::size_t i=0;i<pb.Size();++i)analytic+=gb[i]*std::cos(i*.67);
  for(double step:{1e-3,1e-4,1e-5})
  {
    const auto evaluate=[&](double sign)
    {
      auto a=pf,c=pb;for(std::size_t i=0;i<a.Size();++i)a[i]+=sign*step*std::sin(i*.45);
      for(std::size_t i=0;i<c.Size();++i)c[i]+=sign*step*std::cos(i*.67);
      f->SetParameters(a);b->SetParameters(c);
      return mplus::InverseConsistency(mplus::SplineDifferential{f},mplus::SplineDifferential{b},sf,sm,.7,nullptr,nullptr,.2).energy;
    };
    const double numeric=(evaluate(1)-evaluate(-1))/(2*step);
    std::cout<<"IC h "<<step<<" analytic "<<analytic<<" numeric "<<numeric<<" error "<<std::abs(numeric-analytic)<<'\n';
    Require(std::abs(numeric-analytic)<2e-7,"inverse consistency derivative failed");
  }
  f->SetParameters(pf);b->SetParameters(pb);
  for(const auto & point:sf)
  {
    const auto j=mplus::SplineDifferential{f}.Jacobian(point);
    for(int a=0;a<3;++a)
    {
      auto plus=point,minus=point;plus[a]+=1e-4;minus[a]-=1e-4;
      const auto v=(f->TransformPoint(plus)-f->TransformPoint(minus))/2e-4;
      for(int c=0;c<3;++c)Require(std::abs(j[c][a]-v[c])<1e-8,"physical spline spatial Jacobian incorrect");
    }
  }
  // Direct IC descent, with asymmetric domain weights, must reduce both
  // composition errors on this shared known-flow fixture.
  auto a=pf,c=pb;for(std::size_t i=0;i<a.Size();++i)a[i]-=.1*gf[i];for(std::size_t i=0;i<c.Size();++i)c[i]-=.1*gb[i];
  f->SetParameters(a);b->SetParameters(c);
  const auto reduced=mplus::InverseConsistency(mplus::SplineDifferential{f},mplus::SplineDifferential{b},sf,sm,.7,nullptr,nullptr,.2);
  Require(reduced.energy<value.energy&&reduced.fixedRMSMM<value.fixedRMSMM&&reduced.movingRMSMM<value.movingRMSMM,"inverse-consistency descent did not reduce round-trip errors");
  f->SetIdentity();b->SetIdentity();gf.Fill(0);gb.Fill(0);
  const auto zero=mplus::InverseConsistency(mplus::SplineDifferential{f},mplus::SplineDifferential{b},sf,sm,1,&gf,&gb);
  Require(zero.energy==0 && zero.fixedRMSMM==0 && zero.movingRMSMM==0,"identity consistency not zero");
  for(double v:gf)Require(v==0,"identity derivative not zero");
  std::cout<<"consistency domain sizes "<<sf.size()<<" "<<sm.size()<<" RMS "<<value.fixedRMSMM<<" "<<value.movingRMSMM<<'\n';
  return 0;
 }
 catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}
}
