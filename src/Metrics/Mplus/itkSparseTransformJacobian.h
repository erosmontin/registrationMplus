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
// Shared native local-support traversal. No image-by-parameter matrix is formed.
// The callback receives (parameter index, output component, scalar basis weight).
template<class Function> bool VisitBSplineJacobian(const Transform<double,3,3> * transform,const Point<double,3> & point,Function && consume)
{
  const auto * spline=dynamic_cast<const BSplineTransform<double,3,3> *>(transform);
  if(!spline)return false;
  BSplineTransform<double,3,3>::WeightsType weights;
  BSplineTransform<double,3,3>::ParameterIndexArrayType indices;
  Point<double,3> output;bool inside=false;
  spline->TransformPoint(point,output,weights,indices,inside);
  if(inside){const auto n=spline->GetNumberOfParametersPerDimension();for(unsigned component=0;component<3;++component)for(unsigned k=0;k<64;++k)consume(component*n+indices[k],component,weights[k]);}
  return true;
}
}
