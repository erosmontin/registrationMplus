// B-spline initialisation: least-squares coefficient fitting, refinement preservation and
// identity vs informed initialisation on a small phantom with a known deformation.
#include "mplus/BSplineInit.h"
#include "mplus/Config.h"
#include "mplus/Outputs.h"
#include "mplus/Registration.h"
#include "core_phantom.h"

#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace
{
using Point = phantom::Point;
using TransformType = mplus::TransformType;

void Require(bool condition, const std::string & message)
{
  if (!condition)
    throw std::runtime_error(message);
}

mplus::LinearTransform::Pointer KnownAffine()
{
  auto a = itk::AffineTransform<double, 3>::New();
  a->Rotate3D(itk::Vector<double, 3>(std::vector<double>{ 0.2, 0.3, 1.0 }.data()), 6.0 * M_PI / 180.0);
  a->Scale(itk::Vector<double, 3>(std::vector<double>{ 1.03, 0.98, 1.01 }.data()));
  a->Translate(itk::Vector<double, 3>(std::vector<double>{ 2.5, -1.5, 1.0 }.data()));
  return a.GetPointer();
}

Point Bump(const Point & p)
{
  auto q = p;
  const double g = std::exp(-(std::pow(p[0] - 4, 2) + p[1] * p[1] + p[2] * p[2]) / (2 * 9.0 * 9.0));
  q[0] += 1.8 * g;
  q[1] -= 1.0 * g;
  return q;
}

const auto Affine = KnownAffine();
Point Deformation(const Point & p) { return Affine->TransformPoint(Bump(p)); }

// Mean and max |T(x) - D(x)| over the phantom's structured region (as registration_core_regression);
// the uniform background outside it carries no registration information.
std::pair<double, double> Error(const TransformType * t, const std::function<Point(const Point &)> & reference)
{
  double sum = 0, max = 0;
  unsigned int n = 0;
  // Off-lattice points: independent of the fit samples and of the control-point grid.
  for (double x = -15.63; x <= 16; x += 3.7)
    for (double y = -11.71; y <= 12; y += 3.3)
      for (double z = -7.87; z <= 8; z += 2.9)
      {
        const Point p{ { x, y, z } };
        const double e = t->TransformPoint(p).EuclideanDistanceTo(reference(p));
        sum += e, max = std::max(max, e), ++n;
      }
  return { sum / n, max };
}

void Fits()
{
  itk::Matrix<double, 3, 3> oblique;
  oblique.SetIdentity();
  oblique[0][0] = oblique[1][1] = std::cos(0.3);
  oblique[1][0] = std::sin(0.3);
  oblique[0][1] = -std::sin(0.3);
  const auto reference = phantom::Allocate<phantom::ImageType>(32, 2.0, oblique);

  // Linear maps are reproduced exactly by cubic B-splines: the fit error must be round-off only.
  auto exact = mplus::MakeBSplineTransform(reference.GetPointer(), 24.0, 1);
  auto fit = mplus::FitBSplineToTransform(exact, Affine);
  const auto affineError = Error(exact, [](const Point & p) { return Affine->TransformPoint(p); });
  std::cout << "fit affine (oblique grid): samples " << fit.samples << " cg " << fit.iterations << " rms "
            << fit.rmsErrorMM << " max " << fit.maxErrorMM << " check max " << affineError.second << " mm\n";
  Require(fit.maxErrorMM < 1e-4 && affineError.second < 1e-4, "affine not reproduced by the B-spline fit");

  // Smooth deformation: approximation error decreases with grid spacing.
  double previous = 1e9;
  mplus::BSplineTransform::Pointer coarse;
  for (double spacing : { 32.0, 16.0, 8.0 })
  {
    auto b = mplus::MakeBSplineTransform(reference.GetPointer(), spacing, 1);
    std::vector<mplus::PointType> points;
    std::vector<mplus::VectorType> u;
    // Samples beyond the image cover every control point; those outside the domain are ignored.
    for (double x = -80; x <= 80; x += spacing / 3)
      for (double y = -80; y <= 80; y += spacing / 3)
        for (double z = -80; z <= 80; z += spacing / 3)
        {
          const Point p{ { x, y, z } };
          points.push_back(p);
          u.push_back(Bump(p) - p);
        }
    const auto r = mplus::FitBSplineDisplacements(b, points, u);
    std::cout << "fit bump grid " << spacing << " mm: rms " << r.rmsErrorMM << " max " << r.maxErrorMM << " mm\n";
    Require(r.rmsErrorMM < previous, "fit error does not decrease with grid refinement");
    previous = r.rmsErrorMM;
    if (spacing == 16.0)
      coarse = b;
  }
  Require(previous < 0.02, "8 mm grid does not approximate the smooth bump");

  // Composition order: an ITK composite applies the last added transform first, x_m = A(B(x_f)).
  // The two orders differ, and A o B is itself a cubic spline on B's grid, so the fit is exact.
  {
    auto composed = itk::CompositeTransform<double, 3>::New();
    composed->AddTransform(Affine);
    composed->AddTransform(coarse);
    double order = 0, swapped = 0;
    for (double x = -15.63; x <= 16; x += 3.7)
      for (double y = -11.71; y <= 12; y += 3.3)
      {
        const Point q{ { x, y, 1.3 } };
        const auto expected = Affine->TransformPoint(coarse->TransformPoint(q));
        order = std::max(order, composed->TransformPoint(q).EuclideanDistanceTo(expected));
        swapped = std::max(swapped, coarse->TransformPoint(Affine->TransformPoint(q)).EuclideanDistanceTo(expected));
      }
    auto sameGrid = mplus::BSplineTransform::New();
    sameGrid->SetFixedParameters(coarse->GetFixedParameters());
    const auto r = mplus::FitBSplineToTransform(sameGrid, composed);
    const auto e = Error(sameGrid, [&](const Point & q) { return composed->TransformPoint(q); });
    std::cout << "composition A(B(x)): order error " << order << " mm, swapped order differs by " << swapped
              << " mm; fit on B grid rms " << r.rmsErrorMM << " independent max " << e.second << " mm\n";
    Require(order < 1e-12 && swapped > 0.1, "composite order is not fixed -> B -> A -> moving");
    Require(e.second < 1e-6, "affine o B-spline not reproduced on the B-spline grid");
  }

  // Dense displacement field (the CLI --displacement output) -> B-spline.
  auto source = itk::CompositeTransform<double, 3>::New();
  source->AddTransform(Affine);
  source->AddTransform(coarse);
  auto fieldImage = mplus::DisplacementField(source, reference);
  using FieldType = mplus::DisplacementFieldTransformType::DisplacementFieldType;
  auto cast = FieldType::New();
  cast->CopyInformation(fieldImage);
  cast->SetRegions(fieldImage->GetBufferedRegion());
  cast->Allocate();
  for (itk::ImageRegionConstIteratorWithIndex<mplus::DisplacementFieldType> it(fieldImage,
                                                                              fieldImage->GetBufferedRegion());
       !it.IsAtEnd(); ++it)
    cast->SetPixel(it.GetIndex(), itk::Vector<double, 3>(std::vector<double>{ it.Get()[0], it.Get()[1], it.Get()[2] }.data()));
  auto field = mplus::DisplacementFieldTransformType::New();
  field->SetDisplacementField(cast);
  auto fromField = mplus::MakeBSplineTransform(reference.GetPointer(), 16.0, 1);
  fit = mplus::FitBSplineToTransform(fromField, field, reference);
  const auto fieldError = Error(fromField, [&](const Point & p) { return source->TransformPoint(p); });
  std::cout << "fit displacement field (affine + 16 mm spline) -> 16 mm: rms " << fit.rmsErrorMM << " max "
            << fit.maxErrorMM << " interior max " << fieldError.second << " mm\n";
  Require(fieldError.second < 0.01, "displacement field fit (float field) error above 0.01 mm");

  // Refinement: a nested grid (coarse mesh subdivided on the same domain) is exact; a
  // non-nested grid (MakeBSplineTransform at 11 mm) is a close least-squares approximation.
  auto nested = mplus::BSplineTransform::New();
  nested->SetTransformDomainOrigin(coarse->GetTransformDomainOrigin());
  nested->SetTransformDomainDirection(coarse->GetTransformDomainDirection());
  nested->SetTransformDomainPhysicalDimensions(coarse->GetTransformDomainPhysicalDimensions());
  auto halved = coarse->GetTransformDomainMeshSize();
  for (auto & k : halved)
    k *= 2;
  nested->SetTransformDomainMeshSize(halved);
  for (const auto & fine : { nested, mplus::MakeBSplineTransform(reference.GetPointer(), 11.0, 1) })
  {
    const bool isNested = fine == nested;
    fit = mplus::FitBSplineToTransform(fine, coarse);
    const auto e = Error(fine, [&](const Point & p) { return coarse->TransformPoint(p); });
    std::cout << "refine " << (isNested ? "nested (mesh x2)" : "non-nested 11 mm") << ": rms " << fit.rmsErrorMM
              << " max " << fit.maxErrorMM << " interior max " << e.second << " mm\n";
    Require(e.second < (isNested ? 1e-6 : 0.05), "refinement changed the deformation"); // 0.05 mm = 2.5% of a voxel
  }

  // Landmarks: ITK landmark initializer recovers the affine; the B-spline fit interpolates them.
  std::vector<mplus::PointType> f, m;
  for (double x : { -20.0, 0.0, 20.0 })
    for (double y : { -16.0, 4.0, 16.0 })
      for (double z : { -12.0, 12.0 })
      {
        const Point p{ { x, y, z } };
        f.push_back(p);
        m.push_back(Affine->TransformPoint(p));
      }
  auto linear = mplus::LandmarkLinearTransform(mplus::TransformKind::Affine, f, m);
  const auto landmarkError = Error(linear, [](const Point & p) { return Affine->TransformPoint(p); });
  std::cout << "landmarks affine: max " << landmarkError.second << " mm\n";
  Require(landmarkError.second < 1e-6, "landmark affine is not fixed -> moving");
  for (auto & p : m)
    p = Bump(p);
  auto spline = mplus::MakeBSplineTransform(reference.GetPointer(), 24.0, 1);
  fit = mplus::FitBSplineToLandmarks(spline, f, m);
  std::cout << "landmarks bspline: n " << fit.samples << " rms " << fit.rmsErrorMM << " max " << fit.maxErrorMM << " mm\n";
  Require(fit.maxErrorMM < 0.05, "landmark B-spline fit does not interpolate the landmarks");
}

struct Outcome
{
  double mean = 0, max = 0, start = 0, seconds = 0, fitMax = 0;
  unsigned int iterations = 0;
  unsigned long evaluations = 0;
  std::string stop;
  std::size_t linear = 0, bsplines = 0;
};

mplus::Stage BSplineStage(double spacing, mplus::BSplineInit init)
{
  mplus::Stage s;
  s.kind = mplus::TransformKind::BSpline;
  s.name = "bspline" + std::to_string(int(spacing));
  s.bsplineInit = init;
  s.metric.mi = { 0.0, 0.0, 0.1 };
  s.metric.mse = { 1.0, 1.0, 1.0 };
  s.bspline.gridSpacingMM = spacing;
  s.bspline.borderKnots = 1;
  s.bspline.iterations = 50;
  s.bspline.evaluations = 75;
  // Identical coefficient bounds for every case keep an identity start from diverging.
  s.bspline.bound = 2;
  s.bspline.lowerBound = -40.0;
  s.bspline.upperBound = 40.0;
  return s;
}

Outcome Run(const phantom::ImageType * fixed, const phantom::ImageType * moving, const TransformType * initial,
            const std::vector<mplus::Stage> & stages)
{
  mplus::Registration<> r;
  r.SetFixedImage(fixed);
  r.SetMovingImage(moving);
  if (initial)
    r.SetInitialTransform(initial);
  for (const auto & s : stages)
    r.AddStage(s);
  const auto begin = std::chrono::steady_clock::now();
  const auto result = r.Run();
  Outcome o;
  o.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
  std::tie(o.mean, o.max) = Error(result.transform, Deformation);
  for (const auto & l : result.reports)
    o.iterations += l.iterations, o.evaluations += l.evaluations, o.stop = l.stopCondition;
  o.linear = result.linear ? 1 : 0;
  o.bsplines = result.bsplines.size();
  for (const auto & [stage, fit] : result.fits)
    o.fitMax = std::max(o.fitMax, fit.maxErrorMM);
  if (initial)
    o.start = Error(initial, Deformation).first;
  return o;
}

void Print(const std::string & name, const Outcome & o)
{
  std::cout << mplus::Json{ { "case", name }, { "start_mean_mm", o.start }, { "mean_mm", o.mean },
                            { "max_mm", o.max }, { "iterations", o.iterations }, { "evaluations", o.evaluations },
                            { "seconds", o.seconds }, { "fit_max_mm", o.fitMax }, { "stop", o.stop }, { "linear", o.linear }, { "bsplines", o.bsplines } }
                 .dump()
            << '\n';
}

// One small registration demonstrating initialisation (reported, not thresholded: convergence
// depends on the optimizer budget). Only structure and fit exactness are asserted.
void Registration()
{
  const auto fixed = phantom::Sample<phantom::ImageType, double>(32, 2.0, Deformation, phantom::Intensity);
  const auto moving = phantom::Sample<phantom::ImageType, double>(32, 2.0, phantom::Identity, phantom::Intensity);

  // Upstream from an earlier registration (affine, then a 32 mm residual B-spline); never the ground truth.
  mplus::Stage affine;
  affine.kind = mplus::TransformKind::Affine;
  affine.initializer = mplus::Initializer::Geometry;
  affine.metric.mi = { 0.0, 0.0, 0.1 };
  affine.metric.mse = { 1.0, 1.0, 1.0 };
  affine.linear.iterations = 300;
  affine.linear.minimumStep = 1e-3;
  affine.linear.maximumStep = 2.0;
  affine.linear.translationScale = 1e-3;
  mplus::Registration<> r;
  r.SetFixedImage(fixed);
  r.SetMovingImage(moving);
  r.AddStage(affine);
  r.AddStage(BSplineStage(32, mplus::BSplineInit::Residual));
  const auto upstream = r.Run();
  Require(upstream.linear && upstream.bsplines.size() == 1, "residual chain is not [linear, bspline]");
  const TransformType::Pointer linearOnly = upstream.linear.GetPointer();
  const TransformType::Pointer chain = upstream.transform.GetPointer();

  const auto identity = Run(fixed, moving, nullptr, { BSplineStage(16, mplus::BSplineInit::Residual) });
  Print("identity -> 16 mm", identity);
  const auto refine = Run(fixed, moving, chain, { BSplineStage(16, mplus::BSplineInit::Refine) });
  Print("affine + 32 mm refined -> 16 mm", refine);
  const auto approximate = Run(fixed, moving, linearOnly, { BSplineStage(16, mplus::BSplineInit::Approximate) });
  Print("affine approximated -> 16 mm", approximate);

  // Absorbed transforms are removed from the result (never applied twice) and fitted exactly.
  Require(refine.linear == 1 && refine.bsplines == 1, "refine did not replace the coarse B-spline");
  Require(approximate.linear == 0 && approximate.bsplines == 1, "approximate kept the linear transform");
  Require(refine.fitMax < 1e-6 && approximate.fitMax < 1e-6, "absorbed upstream not reproduced by the fit");
}
} // namespace

int main()
{
  try
  {
    Fits();
    Registration();
  }
  catch (const std::exception & e)
  {
    std::cerr << "bspline_init_regression: " << e.what() << '\n';
    return EXIT_FAILURE;
  }
  std::cout << "bspline_init_regression: passed\n";
  return EXIT_SUCCESS;
}
