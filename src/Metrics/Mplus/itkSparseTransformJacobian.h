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
