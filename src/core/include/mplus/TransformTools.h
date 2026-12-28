#pragma once
#include "mplus/BSplineInit.h"
#include "mplus/PhysicalProbes.h"
#include <nlohmann/json.hpp>

namespace mplus {
inline nlohmann::ordered_json InspectTransform(const TransformType * transform,const std::string & direction="unspecified") {
  if(!transform)throw std::invalid_argument("inspect requires a transform");
  using J=nlohmann::ordered_json;
  J report={{"type",transform->GetTransformTypeAsString()},{"point_units","mm (caller declaration; file does not establish units)"},
    {"direction_declared",direction},{"composition","outer(inner(x)); ITK applies last-added transform first"}};
  if(const auto * chain=dynamic_cast<const itk::CompositeTransform<double,3> *>(transform)){
    report["parts"]=J::array();report["application_order"]=J::array();
    for(unsigned i=0;i<chain->GetNumberOfTransforms();++i)report["parts"].push_back(InspectTransform(chain->GetNthTransformConstPointer(i),direction));
    for(int i=int(chain->GetNumberOfTransforms())-1;i>=0;--i)report["application_order"].push_back(i);
  }else{
    report["parameters"]=transform->GetNumberOfParameters();report["fixed_parameters"]=J::array();
    for(double v:transform->GetFixedParameters())report["fixed_parameters"].push_back(v);
    if(const auto * linear=dynamic_cast<const LinearTransform *>(transform)){
      report["matrix"]=J::array();report["offset_mm"]=J::array();
      for(unsigned a=0;a<3;++a){report["offset_mm"].push_back(linear->GetOffset()[a]);for(unsigned b=0;b<3;++b)report["matrix"].push_back(linear->GetMatrix()[a][b]);}
    }
  }
  return report;
}
struct RegridResult {
  BSplineTransform::Pointer transform;
  nlohmann::ordered_json report;
};
// Thin checked adapter around the existing native sparse/tensor fitter. This
// never copies displacement samples into coefficient arrays or invents inverses.
inline RegridResult RegridTransform(const TransformType * source,const itk::ImageBase<3> * domain,
  double gridMM,double toleranceMM,double samplingMM=0) {
  if(!source||!domain||!std::isfinite(gridMM)||gridMM<=0||!std::isfinite(toleranceMM)||toleranceMM<=0||!std::isfinite(samplingMM)||samplingMM<0)
    throw std::invalid_argument("regrid needs reference domain, positive grid and explicit positive tolerance in mm");
  auto probes=ConvergenceProbes(domain,256);const auto region=domain->GetLargestPossibleRegion();
  for(unsigned corner=0;corner<8;++corner){auto index=region.GetIndex();for(unsigned a=0;a<3;++a)if(corner&(1u<<a))index[a]=region.GetUpperIndex()[a];PhysicalPoint p;domain->TransformIndexToPhysicalPoint(index,p);probes.push_back(p);}
  for(const auto & p:probes)if(!DefinedAt(source,p))throw std::invalid_argument("source transform does not cover reference-domain probes");
  std::size_t count=3;
  for(unsigned a=0;a<3;++a){const double axis=std::ceil(domain->GetSpacing()[a]*(region.GetSize()[a]-1)/gridMM)+5;
    if(!std::isfinite(axis)||axis>1000000||axis>1000000./count)throw std::invalid_argument("external regrid exceeds one-million coefficient safety limit; use coarser grid");count*=std::size_t(axis);}
  auto spline=MakeBSplineTransform(domain,gridMM,1,0,BSplineGridGeometry::ExactSpacing);
  if(!detail::IsGlobal(source)){
    const double step=samplingMM>0?samplingMM:gridMM/3;std::size_t sites=1;
    for(unsigned a=0;a<3;++a){const auto stride=std::max(1u,unsigned(step/domain->GetSpacing()[a]));sites*=1+(region.GetSize()[a]-1)/stride;}
    if(sites>50000)throw std::invalid_argument("field regrid exceeds 50000 fitting sites; specify a coarser fit spacing");
  }
  const auto fit=FitBSplineToTransform(spline,source,domain,samplingMM);
  double sum=0,maximum=0,minJ=INFINITY;
  for(const auto & p:probes){const double error=spline->TransformPoint(p).EuclideanDistanceTo(source->TransformPoint(p));
    if(!std::isfinite(error))throw std::runtime_error("regrid produced nonfinite physical map");sum+=error*error;maximum=std::max(maximum,error);
    const double determinant=vnl_det(SpatialJacobian(spline,p).GetVnlMatrix());
    if(!std::isfinite(determinant)||determinant<=0)throw std::runtime_error("regrid rejected sampled folding/nonfinite Jacobian");minJ=std::min(minJ,determinant);
  }
  if(maximum>toleranceMM)throw std::runtime_error("regrid rejected: independent physical-probe error exceeds tolerance");
  return {spline,{{"fit_samples",fit.samples},{"fit_rms_mm",fit.rmsErrorMM},{"fit_max_mm",fit.maxErrorMM},
    {"validation_probes",probes.size()},{"validation_rms_mm",std::sqrt(sum/probes.size())},{"validation_max_mm",maximum},
    {"minimum_sampled_jacobian",minJ},{"tolerance_mm",toleranceMM},{"scope","bounded sampled verification, not global topology or a numerical inverse"}}};
}
}
