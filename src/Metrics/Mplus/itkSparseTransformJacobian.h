#pragma once
#include "itkPoint.h"
#include "itkVector.h"
#include <vector>
namespace itk
{
// Optional local-support Jacobian; the full ITK Jacobian remains available.
class SparseTransformJacobian
{
public:
  struct Column { unsigned int index; Vector<double,3> value; };
  virtual ~SparseTransformJacobian()=default;
  virtual void SparseJacobian(const Point<double,3> &,std::vector<Column> &) const=0;
};
}

#include "itkBSplineTransform.h"
namespace itk
{
// Evaluation-local support: coordinates and parameter columns use the same native
// point evaluation. It is never reused across samples, calls, trials or levels.
struct MplusCubicPointSupport
{
  using Spline=BSplineTransform<double,3,3>;
  const Spline * spline=nullptr;Spline::WeightsType weights;Spline::ParameterIndexArrayType indices;bool inside=false;
  bool Evaluate(const Transform<double,3,3> * transform,const Point<double,3> & point,Point<double,3> & output){inside=false;spline=dynamic_cast<const Spline *>(transform);if(!spline)return false;spline->TransformPoint(point,output,weights,indices,inside);return true;}
  template<class Function> void Visit(Function && consume) const {if(inside){const auto n=spline->GetNumberOfParametersPerDimension();for(unsigned component=0;component<3;++component)for(unsigned k=0;k<64;++k)consume(component*n+indices[k],component,weights[k]);}}
};
// The callback receives (parameter index, output component, scalar basis weight).
template<class Function> bool VisitBSplineJacobian(const Transform<double,3,3> * transform,const Point<double,3> & point,Function && consume)
{
  MplusCubicPointSupport support;Point<double,3> output;if(!support.Evaluate(transform,point,output))return false;support.Visit(consume);return true;
}
}
