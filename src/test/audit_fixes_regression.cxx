// Regressions for the December 2026 audit: NGF moving extent, label sampling pattern,
// exact bending matrix, analytic Jacobians, histogram sample floor and per-label ROI guard.
#include "mplus/Config.h"
#include "core_phantom.h"
#include "itkRegionOfInterestImageFilter.h"
#include <iostream>

namespace
{
using Image = phantom::ImageType;
void Require(bool ok, const std::string & why) { if (!ok) throw std::runtime_error(why); }
bool Close(double a, double b, double relative) { return std::abs(a - b) <= relative * std::max(std::abs(a), std::abs(b)); }
Image::Pointer Body(unsigned int n) { return phantom::Sample<Image>(n, 2, [](auto p) { return p; }, phantom::Intensity); }

mplus::RegularizedMetric<Image>::Pointer Metric(const Image * fixed, const Image * moving, mplus::TransformType * t,
                                               const mplus::MetricSettings & s, const phantom::LabelType * fl = nullptr,
                                               const phantom::LabelType * ml = nullptr)
{
  auto metric = mplus::RegularizedMetric<Image>::New();
  const auto n = fixed->GetLargestPossibleRegion().GetNumberOfPixels();
  mplus::ConfigureMetric(metric.GetPointer(), s, n, fixed->GetSpacing());
  if (fl) mplus::ConfigureLabelMetric(metric.GetPointer(), s.label, n, fl, ml);
  metric->SetFixedImage(fixed); metric->SetMovingImage(moving); metric->SetTransform(t);
  metric->SetFixedImageRegion(fixed->GetBufferedRegion());
  metric->SetInterpolator(itk::LinearInterpolateImageFunction<Image, double>::New());
  metric->Initialize();
  return metric;
}

// A fixed image covering the far half of an identical moving image is perfectly aligned.
void NGFMovingExtent()
{
  const auto full = Body(32);
  auto roi = itk::RegionOfInterestImageFilter<Image, Image>::New();
  auto region = full->GetLargestPossibleRegion();
  region.SetIndex(2, 16); region.SetSize(2, 16);
  roi->SetInput(full); roi->SetRegionOfInterest(region); roi->Update();
  auto identity = itk::VersorRigid3DTransform<double>::New(); identity->SetIdentity();
  mplus::MetricSettings s; s.mi = { 0, 0, .1 }; s.ngf = { 1, 1, 1 }; s.threads = 1;
  const double all = Metric(full, full, identity, s)->GetValue(identity->GetParameters());
  const double half = Metric(roi->GetOutput(), full, identity, s)->GetValue(identity->GetParameters());
  std::cout << "NGF aligned: full " << all << " far half " << half << '\n';
  Require(all < -.1 && half < .5 * all, "NGF lost the moving image beyond the fixed extent");
}

// 40 voxels per row and a stride of 20 used to visit only two image columns.
void LabelSampling()
{
  const auto image = Body(40);
  const auto labels = phantom::Sample<phantom::LabelType>(40, 2, [](auto p) { return p; }, phantom::Label);
  auto t = itk::VersorRigid3DTransform<double>::New(); t->SetIdentity();
  auto p = t->GetParameters(); p[0] = .05; p[3] = 3; t->SetParameters(p);
  double value[2]; itk::Array<double> gradient[2];
  for (int i = 0; i < 2; ++i)
  {
    mplus::MetricSettings s; s.mi = { 0, 0, .1 }; s.threads = 1; s.consistentSpatialDerivatives = true;
    s.label.kappa = s.label.kappaDerivative = 1; s.label.sampling = i ? .05 : 1;
    Metric(image, image, t, s, labels, labels)->GetValueAndDerivative(p, value[i], gradient[i]);
    std::cout << "label sampling " << s.label.sampling << " value " << value[i] << " gradient " << gradient[i] << '\n';
  }
  Require(Close(value[0], value[1], .1), "sparse label value is biased");
  for (unsigned int i : { 0u, 3u }) Require(Close(gradient[0][i], gradient[1][i], .2), "sparse label gradient is biased");
}

mplus::BSplineTransform::Pointer Spline(const Image * image)
{
  auto t = mplus::MakeBSplineTransform(image, 16, 1, 0, mplus::BSplineGridGeometry::ExactSpacing);
  auto p = t->GetParameters();
  for (unsigned int i = 0; i < p.Size(); ++i) p[i] = 1.3 * std::sin(.7 * i) + .4 * std::cos(2.1 * i);
  t->SetParametersByValue(p);
  return t;
}

void BendingMatrix()
{
  const auto image = Body(32);
  const auto t = Spline(image);
  auto weights = itk::Image<float, 3>::New();
  weights->CopyInformation(image); weights->SetRegions(image->GetLargestPossibleRegion()); weights->Allocate();
  for (itk::ImageRegionIteratorWithIndex<itk::Image<float, 3>> it(weights, weights->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
    it.Set(.5f + .03f * it.GetIndex()[0] + (it.GetIndex()[2] > 15 ? 1.f : 0.f));
  mplus::RegularizationSettings s; s.bending = 3; s.sampleSpacingMM = 2;
  for (unsigned int threads : { 1u, 3u })
  {
    double e[2]; itk::Array<double> g[2];
    for (int i = 0; i < 2; ++i)
    {
      // A vanishing rigidity selects the sample loop without changing the objective.
      s.rigidity = i ? 1e-300 : 0;
      mplus::BSplineRegularizer r; r.SetThreads(threads); r.Initialize(t, image, s, weights);
      Require(r.UsesBendingMatrix() == (i == 0), "unexpected bending evaluation path");
      g[i].SetSize(t->GetNumberOfParameters()); g[i].Fill(0);
      e[i] = r.Evaluate(t->GetParameters(), &g[i]);
    }
    double difference = 0, size = 0;
    for (unsigned int i = 0; i < g[0].Size(); ++i)
      difference = std::max(difference, std::abs(g[0][i] - g[1][i])), size = std::max(size, std::abs(g[1][i]));
    std::cout << "bending matrix/loop " << e[0] << ' ' << e[1] << " max gradient difference " << difference << " of " << size << '\n';
    Require(size > 0 && Close(e[0], e[1], 1e-11) && difference < 1e-11 * size, "bending matrix differs from quadrature");
  }
}

void AnalyticJacobian()
{
  const auto image = Body(24);
  auto linear = itk::AffineTransform<double, 3>::New(); linear->SetIdentity();
  itk::Vector<double, 3> axis; axis[0] = 1; axis[1] = 2; axis[2] = -1; linear->Rotate3D(axis, .2); linear->Scale(.9);
  const auto t = mplus::Compose(linear, Spline(image));
  const auto map = mplus::JacobianDeterminants(t, image);
  double error = 0;
  for (itk::ImageRegionIteratorWithIndex<mplus::ScalarMap> it(map, map->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
  {
    const auto i = it.GetIndex();
    if ((i[0] + 3 * i[1] + 5 * i[2]) % 7) continue;
    mplus::PhysicalPoint x; map->TransformIndexToPhysicalPoint(i, x);
    itk::Matrix<double, 3, 3> j; const double h = 1e-3;
    for (int a = 0; a < 3; ++a)
    {
      auto plus = x, minus = x; plus[a] += h; minus[a] -= h;
      const auto d = (t->TransformPoint(plus) - t->TransformPoint(minus)) / (2 * h);
      for (int c = 0; c < 3; ++c) j[c][a] = d[c];
    }
    error = std::max(error, std::abs(vnl_det(j.GetVnlMatrix()) - it.Get()));
  }
  std::cout << "analytic/numerical Jacobian determinant difference " << error << '\n';
  Require(error < 1e-5, "analytic Jacobian map");
}

void Options()
{
  Require(mplus::HistogramSampleCount(.02, 0, 192000) == 3840 && mplus::HistogramSampleCount(.02, 100000, 192000) == 100000 &&
          mplus::HistogramSampleCount(.02, 300000, 192000) == 192000 && mplus::HistogramSampleCount(0, 100000, 192000) == 0, "histogram sample floor");
  const auto report = [](double first, double second) {
    mplus::DeformationQualityReport r; r.direction = "forward";
    r.roi[1].defined = r.roi[2].defined = true; r.roi[1].dice = first; r.roi[2].dice = second;
    return std::vector<mplus::DeformationQualityReport>{ r };
  };
  const auto before = report(.846, .930);
  Require(!mplus::ROIQualityRegressed(report(.820, .980), before, -1), "historical mean rule changed");
  Require(mplus::ROIQualityRegressed(report(.844, .930), before, -1), "historical strict rule changed");
  Require(mplus::ROIQualityRegressed(report(.820, .980), before, .01), "one label hid behind the other");
  Require(!mplus::ROIQualityRegressed(report(.840, .925), before, .01), "tolerance ignored");
  auto config = mplus::ParseConfig(mplus::Json::parse(R"({"stages":[{"transform":"rigid","metric":{"minimum_samples":50000}}],
    "registration":{"deformation_quality":{"roi_quality_tolerance":0.01}}})"));
  mplus::ResolveConfig(config);
  auto again = mplus::ParseConfig(mplus::ConfigJson(config));
  Require(again.stages[0].metric.minimumSamples == 50000 && again.registration.quality.roiQualityTolerance == .01, "options lost in JSON round trip");
}
}

int main()
{
  try { NGFMovingExtent(); LabelSampling(); BendingMatrix(); AnalyticJacobian(); Options(); }
  catch (const std::exception & e) { std::cerr << "FAILED: " << e.what() << '\n'; return 1; }
  std::cout << "audit fixes PASS\n";
  return 0;
}
