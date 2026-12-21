#pragma once
#include "Execution.h"
#include <vector>
namespace mplus { namespace cuda {
// Coefficient-grid coordinates relative to the first of four support nodes.
struct RegularizationSample
{
  double coordinate[3]{},bending=0,rigidity=0;
  int base=0;
};
struct RegularizationGrid
{
  std::size_t coefficients=0;
  int row=0,plane=0;
  double spacing[3]{},direction[9]{};
};
class SpatialRegularizer
{
public:
  SpatialRegularizer(RegularizationGrid grid,const std::vector<RegularizationSample> & samples,Options options={});
  ~SpatialRegularizer();
  SpatialRegularizer(const SpatialRegularizer &)=delete;
  SpatialRegularizer & operator=(const SpatialRegularizer &)=delete;
  double Evaluate(const double * coefficients,double * derivative=nullptr);
  const Statistics & Stats() const;
private:
  struct Impl;std::unique_ptr<Impl> m_Impl;
};
} }
