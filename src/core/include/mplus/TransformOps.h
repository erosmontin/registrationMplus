#pragma once
#include "mplus/Outputs.h"
#include "mplus/Consistency.h"
#include "itkDisplacementFieldTransform.h"
#include "itkMatrixOffsetTransformBase.h"
#include "itkImageRegionIteratorWithIndex.h"
#include "itkImageRegionConstIterator.h"
#include "vnl/algo/vnl_matrix_inverse.h"
#include "vnl/vnl_det.h"
#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>

namespace mplus
{
using ScalarMap = itk::Image<double,3>;
using DoubleField = itk::Image<itk::Vector<double,3>,3>;
using FieldTransform = itk::DisplacementFieldTransform<double,3>;
using PhysicalPoint = TransformType::InputPointType;
using SpatialMatrix = itk::Matrix<double,3,3>;

inline itk::CompositeTransform<double,3>::Pointer Compose(const TransformType * outer, const TransformType * inner)
{
  if (!outer || !inner) throw std::invalid_argument("Compose requires outer and inner transforms");
  auto out=itk::CompositeTransform<double,3>::New();
  out->AddTransform(outer->Clone()); out->AddTransform(inner->Clone());
  out->FlattenTransformQueue(); // preserve order; nested composites cannot be serialized by ITK HDF5
  return out; // outer(inner(x)); frozen copies
}
inline bool DefinedAt(const TransformType * t, const PhysicalPoint & x)
{
  if (const auto * c=dynamic_cast<const itk::CompositeTransform<double,3> *>(t))
  {
    auto p=x;
    for (int i=static_cast<int>(c->GetNumberOfTransforms())-1;i>=0;--i)
    { auto part=c->GetNthTransformConstPointer(i); if (!DefinedAt(part,p)) return false; p=part->TransformPoint(p); }
  }
  if (const auto * f=dynamic_cast<const FieldTransform *>(t))
  {
    const auto * field=f->GetDisplacementField();
    if (!field) return false;
    itk::ContinuousIndex<double,3> q; field->TransformPhysicalPointToContinuousIndex(x,q);
    const auto r=field->GetLargestPossibleRegion();
    for (int a=0;a<3;++a)
      if (q[a]<r.GetIndex()[a]-1e-8 || q[a]>r.GetUpperIndex()[a]+1e-8) return false;
  }
  return true;
}
// Analytic for linear and cubic B-spline maps; otherwise numerical physical-space
// derivatives with step h, one-sided at finite field boundaries.
inline SpatialMatrix SpatialJacobian(const TransformType * t, const PhysicalPoint & x, double h=.01)
{
  if (!std::isfinite(h) || h<=0) throw std::invalid_argument("Jacobian step must be positive and finite");
  if(const auto * composite=dynamic_cast<const itk::CompositeTransform<double,3> *>(t))
  {
    SpatialMatrix result; result.SetIdentity(); auto point=x;
    for(int i=static_cast<int>(composite->GetNumberOfTransforms())-1;i>=0;--i)
    {
      const auto part=composite->GetNthTransformConstPointer(i);
      result=SpatialJacobian(part,point,h)*result;point=part->TransformPoint(point);
    }
    return result;
  }
  if(const auto * linear=dynamic_cast<const LinearTransform *>(t)) return linear->GetMatrix();
  if(const auto * spline=dynamic_cast<const BSplineTransform *>(t)) return SplineDifferential{spline}.Jacobian(x);
  SpatialMatrix basis;basis.SetIdentity();
  if(const auto * field=dynamic_cast<const FieldTransform *>(t))
    basis=field->GetDisplacementField()->GetDirection();
  SpatialMatrix directional;
  const auto center=t->TransformPoint(x);
  for (int a=0;a<3;++a)
  {
    auto plus=x,minus=x;
    for(int c=0;c<3;++c) { plus[c]+=h*basis[c][a];minus[c]-=h*basis[c][a]; }
    const bool left=DefinedAt(t,minus),right=DefinedAt(t,plus);
    if (!left && !right) throw std::runtime_error("Jacobian: neither physical difference point is in transform domain");
    const auto delta=left && right ? (t->TransformPoint(plus)-t->TransformPoint(minus))/(2*h)
                     : right ? (t->TransformPoint(plus)-center)/h : (center-t->TransformPoint(minus))/h;
    for(int c=0;c<3;++c) directional[c][a]=delta[c];
  }
  SpatialMatrix j; j=directional*basis.GetInverse();
  return j;
}
template<class TImage>
inline typename TImage::Pointer MapLike(const itk::ImageBase<3> * reference)
{
  auto out=TImage::New(); out->CopyInformation(reference); out->SetRegions(reference->GetLargestPossibleRegion()); out->Allocate();
  return out;
}
inline ScalarMap::Pointer JacobianDeterminants(const TransformType * t, const itk::ImageBase<3> * reference, double h=.01)
{
  if (!t || !reference) throw std::invalid_argument("Jacobian map requires transform and reference");
  auto out=MapLike<ScalarMap>(reference);
  const long long count=out->GetLargestPossibleRegion().GetNumberOfPixels();
  std::exception_ptr error; // exceptions may not leave an OpenMP region
#pragma omp parallel for schedule(static)
  for(long long i=0;i<count;++i)
    try
    {
      PhysicalPoint x; out->TransformIndexToPhysicalPoint(out->ComputeIndex(i),x);
      out->GetBufferPointer()[i]=DefinedAt(t,x) ? vnl_det(SpatialJacobian(t,x,h).GetVnlMatrix()) : std::numeric_limits<double>::quiet_NaN();
    }
    catch(...)
    {
#pragma omp critical(mplus_jacobian_error)
      if(!error) error=std::current_exception();
    }
  if(error) std::rethrow_exception(error);
  return out;
}
struct MapStatistics
{
  std::size_t valid=0,invalid=0,nonpositive=0;
  double minimum=std::numeric_limits<double>::infinity(),maximum=-std::numeric_limits<double>::infinity(),mean=0,rms=0;
};
inline MapStatistics Statistics(const ScalarMap * image)
{
  MapStatistics s;
  for(itk::ImageRegionConstIterator<ScalarMap> it(image,image->GetLargestPossibleRegion());!it.IsAtEnd();++it)
  {
    const double v=it.Get(); if(!std::isfinite(v)) { ++s.invalid; continue; }
    ++s.valid; s.nonpositive+=v<=0; s.minimum=std::min(s.minimum,v); s.maximum=std::max(s.maximum,v); s.mean+=v; s.rms+=v*v;
  }
  if(s.valid) { s.mean/=s.valid; s.rms=std::sqrt(s.rms/s.valid); }
  return s;
}
struct RoundTripResult { DoubleField::Pointer displacement; ScalarMap::Pointer errorMM; MapStatistics statistics; };
inline RoundTripResult RoundTrip(const TransformType * forward,const TransformType * backward,const itk::ImageBase<3> * domain)
{
  if(!forward || !backward || !domain) throw std::invalid_argument("RoundTrip requires two maps and a domain");
  RoundTripResult r{MapLike<DoubleField>(domain),MapLike<ScalarMap>(domain),{}};
  for(itk::ImageRegionIteratorWithIndex<DoubleField> it(r.displacement,r.displacement->GetLargestPossibleRegion());!it.IsAtEnd();++it)
  {
    PhysicalPoint x; domain->TransformIndexToPhysicalPoint(it.GetIndex(),x);
    const auto y=forward->TransformPoint(x);
    itk::Vector<double,3> e;
    if(DefinedAt(forward,x) && DefinedAt(backward,y)) e=backward->TransformPoint(y)-x;
    else e.Fill(std::numeric_limits<double>::quiet_NaN());
    it.Set(e); r.errorMM->SetPixel(it.GetIndex(),e.GetNorm());
  }
  r.statistics=Statistics(r.errorMM); return r;
}
inline bool AnalyticLinear(const TransformType * t)
{
  if(dynamic_cast<const itk::MatrixOffsetTransformBase<double,3,3> *>(t)) return true;
  if(const auto * c=dynamic_cast<const itk::CompositeTransform<double,3> *>(t))
  {
    for(unsigned int i=0;i<c->GetNumberOfTransforms();++i) if(!AnalyticLinear(c->GetNthTransformConstPointer(i))) return false;
    return true;
  }
  return false;
}
struct InversionSettings
{
  double toleranceMM=1e-5, jacobianStepMM=.01, minimumJacobian=1e-6;
  unsigned int iterations=80,refinement=2;
};
struct InversionReport
{
  std::string method="not_requested",status="not_requested";
  std::size_t samples=0,failed=0;
  double maxResidualMM=0,minimumJacobian=std::numeric_limits<double>::infinity();
};
struct InversionResult { TransformType::Pointer transform; InversionReport report; };
// Rejects sampled singular/folded nonlinear maps and unconverged inverse nodes. This is
// a numerical validation on supplied domains, not a proof of global one-to-one mapping.
inline InversionResult InvertTransform(const TransformType * t,const itk::ImageBase<3> * source,
                                      const itk::ImageBase<3> * target,const InversionSettings & settings={})
{
  if(!t || !source || !target || !std::isfinite(settings.toleranceMM) || settings.toleranceMM<=0 ||
     !std::isfinite(settings.minimumJacobian) || settings.minimumJacobian<=0 || settings.iterations==0 || settings.refinement<1 || settings.refinement>8)
    throw std::invalid_argument("Inversion requires transform/domains and valid positive tolerances/budget");
  InversionResult out;
  try { out.transform=t->GetInverseTransform(); } catch(const itk::ExceptionObject &) {}
  if(out.transform) { out.report.method=AnalyticLinear(t) ? "analytic" : "itk_provided_inverse"; out.report.status=out.report.method+"_inverse"; return out; }
  out.report.method="numerical_newton";
  const auto jac=Statistics(JacobianDeterminants(t,source,settings.jacobianStepMM));
  out.report.minimumJacobian=jac.minimum;
  if(jac.invalid || !jac.valid || jac.minimum<=settings.minimumJacobian)
  { out.report.status="rejected_singular_or_nonpositive_sampled_jacobian"; return out; }
  auto inverseDomain=itk::ImageBase<3>::New();
  inverseDomain->CopyInformation(target);
  auto spacing=target->GetSpacing();
  itk::Size<3> size;
  for(int a=0;a<3;++a)
  { size[a]=(target->GetLargestPossibleRegion().GetSize()[a]-1)*settings.refinement+1;spacing[a]/=settings.refinement; }
  PhysicalPoint first;target->TransformIndexToPhysicalPoint(target->GetLargestPossibleRegion().GetIndex(),first);
  inverseDomain->SetOrigin(first);inverseDomain->SetSpacing(spacing);inverseDomain->SetRegions(size);
  auto field=MapLike<DoubleField>(inverseDomain);
  for(itk::ImageRegionIteratorWithIndex<DoubleField> it(field,field->GetLargestPossibleRegion());!it.IsAtEnd();++it)
  {
    PhysicalPoint y; field->TransformIndexToPhysicalPoint(it.GetIndex(),y); auto x=y;
    bool converged=false;
    for(unsigned int k=0;k<settings.iterations;++k)
    {
      if(!DefinedAt(t,x)) break;
      const auto e=t->TransformPoint(x)-y; const double norm=e.GetNorm();
      if(norm<=settings.toleranceMM) { converged=true; break; }
      const auto j=SpatialJacobian(t,x,settings.jacobianStepMM);
      const double determinant=vnl_det(j.GetVnlMatrix());
      if(!std::isfinite(determinant) || determinant<=settings.minimumJacobian) break;
      const auto inverse=vnl_matrix_inverse<double>(j.GetVnlMatrix().as_matrix()).inverse();
      itk::Vector<double,3> update; update.Fill(0);
      for(int a=0;a<3;++a) for(int b=0;b<3;++b) update[a]+=inverse[a][b]*e[b];
      bool accepted=false;
      for(double step=1;step>=1./128;step*=.5)
      {
        const auto candidate=x-update*step;
        if(DefinedAt(t,candidate) && (t->TransformPoint(candidate)-y).GetNorm()<norm)
        { x=candidate; accepted=true; break; }
      }
      if(!accepted) break;
    }
    const double residual=(t->TransformPoint(x)-y).GetNorm();
    ++out.report.samples;
    if(!converged && residual>settings.toleranceMM) ++out.report.failed;
    out.report.maxResidualMM=std::max(out.report.maxResidualMM,residual);
    it.Set(x-y);
  }
  if(out.report.failed) { out.report.status="rejected_unconverged_or_outside_domain"; return out; }
  auto inverse=FieldTransform::New(); inverse->SetDisplacementField(field); out.transform=inverse.GetPointer();
  out.report.status="numerical_inverse_validated_at_target_nodes"; return out;
}
} // namespace mplus
