#pragma once
#include "Execution.h"
#include <array>
#include <vector>

namespace mplus { namespace cuda {
// Positions/world vectors xyz; image storage x-fastest, absolute region indices.
struct Geometry
{
  int size[3]{};
  long start[3]{};
  double origin[3]{}, physicalToIndex[9]{}, spacing[3]{1,1,1};
};
struct Sample
{
  double point[3]{}, fixedValue = 0;
  int index[64]{}; // -1 means outside coefficient support, identity map there
  double weight[64]{};
};
struct Histogram
{
  int bins = 64;
  double minimum = 0, maximum = 1;
  bool normalized = false;
};
struct NGFSettings
{
  Geometry grid;
  double direction[9]{1,0,0,0,1,0,0,0,1};
  double noise=1;
  int evaluator=0;
  bool precomputed=false;
};
struct NGFInspection
{
  double effectiveEta=0, noise=0;
  std::vector<float> warped, raw;
};
struct Probe
{
  double point[3]{}, value = 0, sensitivity[3]{};
  int valid = 0;
};
// Reusable resident B-spline/interpolation/sparse-transpose pipeline. The MSE
// adapter supplies ITK's validated fixed samples and cubic basis once per level.
class BSplineMSE
{
public:
  BSplineMSE(const float * image, Geometry geometry, const std::vector<Sample> & samples,
             std::size_t coefficientsPerComponent, Options options = {});
  ~BSplineMSE();
  BSplineMSE(const BSplineMSE &) = delete;
  BSplineMSE & operator=(const BSplineMSE &) = delete;
  double Evaluate(const double * coefficients, double * derivative = nullptr);
  void ConfigureHistogram(Histogram settings, const std::vector<int> & fixedBins);
  double EvaluateHistogram(const double * coefficients, double * derivative = nullptr);
  void ConfigureNGF(NGFSettings settings, const std::vector<float> & fixedVectors,
                    const std::vector<unsigned char> & metricRegion,
                    const std::vector<float> & movingVectors = {});
  double EvaluateNGF(const double * coefficients, double * derivative = nullptr);
  NGFInspection InspectNGF() const; // explicit diagnostics only; downloads buffers
  std::vector<double> HistogramPDF() const; // explicit export only
  std::vector<Probe> Probes() const; // explicit testing/export only, never optimizer path
  const Statistics & Stats() const;
private:
  struct Impl;
  std::unique_ptr<Impl> m_Impl;
};
} }
