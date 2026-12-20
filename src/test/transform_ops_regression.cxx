#include "mplus/TransformOps.h"
#include "mplus/BSplineInit.h"
#include "flow_phantom.h"
#include <iostream>
void Check(bool x,const char * s){if(!x)throw std::runtime_error(s);}
int main()
{
 try
 {
  auto reference=flow_phantom::Image(false);
  auto rigid=itk::AffineTransform<double,3>::New();rigid->Rotate(0,1,.2);
  itk::Vector<double,3> offset;offset[0]=1.2;offset[1]=-.7;offset[2]=.4;rigid->Translate(offset);
  auto inverse=mplus::InvertTransform(rigid,reference,reference);
  Check(inverse.transform && inverse.report.method=="analytic","analytic inverse unavailable");
  auto r=mplus::RoundTrip(rigid,inverse.transform,reference);
  Check(r.statistics.maximum<1e-10,"analytic round trip failed");
  auto composite=mplus::Compose(inverse.transform,rigid);
  Check(mplus::RoundTrip(composite,composite,reference).statistics.maximum<1e-10,"composition order failed");
  auto truth=flow_phantom::Field(reference);
  const auto jac=mplus::Statistics(mplus::JacobianDeterminants(truth,reference));
  Check(jac.minimum>.6 && jac.maximum<1.6,"known flow Jacobian invalid");
  auto numerical=mplus::InvertTransform(truth,reference,reference);
  Check(numerical.transform && numerical.report.failed==0,"numerical inverse failed");
  const auto rt=mplus::RoundTrip(truth,numerical.transform,reference);
  const auto rt2=mplus::RoundTrip(numerical.transform,truth,reference);
  std::cout << "flow jac "<<jac.minimum<<" "<<jac.maximum<<" inverse node residual "<<numerical.report.maxResidualMM
            <<" round trip rms/max "<<rt.statistics.rms<<"/"<<rt.statistics.maximum<<" reverse "<<rt2.statistics.rms<<"/"<<rt2.statistics.maximum<<'\n';
  Check(rt.statistics.invalid==0 && rt2.statistics.invalid==0,"missing round trip coverage");
  Check(rt.statistics.maximum<.03 && rt2.statistics.maximum<.03,"interpolated inverse inaccurate");
  auto bad=mplus::MapLike<mplus::DoubleField>(reference);
  for(itk::ImageRegionIteratorWithIndex<mplus::DoubleField> it(bad,bad->GetLargestPossibleRegion());!it.IsAtEnd();++it)
  { phantom::Point x;reference->TransformIndexToPhysicalPoint(it.GetIndex(),x);itk::Vector<double,3> u;u.Fill(0);u[0]=x[0]*x[0]/15-x[0];it.Set(u); }
  auto folded=mplus::FieldTransform::New();folded->SetDisplacementField(bad);
  auto rejected=mplus::InvertTransform(folded,reference,reference);
  Check(!rejected.transform && rejected.report.status.find("nonpositive")!=std::string::npos,"folded map accepted");
  std::cout << "fold rejection: " << rejected.report.status <<'\n';
  // Oblique anisotropic reference and nonzero origin: determinant of a linear map
  // is independent of the sampling image geometry.
  auto geo=itk::Image<float,3>::New();geo->CopyInformation(reference);geo->SetRegions(reference->GetLargestPossibleRegion());
  itk::Matrix<double,3,3> d;d.SetIdentity();d[0][0]=d[1][1]=std::cos(.3);d[1][0]=std::sin(.3);d[0][1]=-std::sin(.3);geo->SetDirection(d);
  auto sp=geo->GetSpacing();sp[0]=1.3;sp[2]=2.4;geo->SetSpacing(sp);
  const auto rotated=mplus::Statistics(mplus::JacobianDeterminants(rigid,geo));
  Check(std::abs(rotated.minimum-1)<1e-10 && std::abs(rotated.maximum-1)<1e-10,"physical Jacobian geometry failed");
  auto obliqueField=mplus::MapLike<mplus::DoubleField>(geo);
  for(itk::ImageRegionIteratorWithIndex<mplus::DoubleField> it(obliqueField,obliqueField->GetLargestPossibleRegion());!it.IsAtEnd();++it)
  { phantom::Point x;geo->TransformIndexToPhysicalPoint(it.GetIndex(),x);itk::Vector<double,3> u;for(int a=0;a<3;++a)u[a]=.03*x[a];it.Set(u); }
  auto obliqueTransform=mplus::FieldTransform::New();obliqueTransform->SetDisplacementField(obliqueField);
  const auto oj=mplus::Statistics(mplus::JacobianDeterminants(obliqueTransform,geo));
  Check(std::abs(oj.minimum-std::pow(1.03,3))<1e-9 && std::abs(oj.maximum-std::pow(1.03,3))<1e-9,"oblique field boundary Jacobian failed");
  return 0;
 }
 catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}
}
