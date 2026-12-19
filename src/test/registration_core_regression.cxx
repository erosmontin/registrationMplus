// Native tests of the modular registration core (mplus::Registration).
#include "core_phantom.h"
#include "mplus/Outputs.h"
#include "mplus/Registration.h"

#include "itkIdentityTransform.h"
#include "itkImageRegionConstIteratorWithIndex.h"

#include <algorithm>
#include <cstdio>
#include <set>

#include <cstdlib>
#include <iostream>

namespace
{
int failures = 0;

void Check(bool ok, const std::string & what)
{
  std::cout << (ok ? "[PASS] " : "[FAIL] ") << what << std::endl;
  if (!ok)
    ++failures;
}

using phantom::ImageType;
using phantom::LabelType;
using phantom::Point;

const double kAngle = 6.0 * M_PI / 180.0;

Point Linear(const Point & p)
{
  Point q;
  q[0] = std::cos(kAngle) * p[0] - std::sin(kAngle) * p[1] + 4.0;
  q[1] = std::sin(kAngle) * p[0] + std::cos(kAngle) * p[1] - 3.0;
  q[2] = p[2] + 2.0;
  return q;
}

Point Bump(const Point & p)
{
  const double r2 = std::pow(p[0] + 6.0, 2) + std::pow(p[1] - 3.0, 2) + p[2] * p[2];
  Point q = p;
  q[0] += 3.0 * std::exp(-r2 / (2.0 * 8.0 * 8.0));
  return q;
}

Point Deformed(const Point & p) { return Linear(Bump(p)); }

// Mean and max distance between T(p) and the expected mapping over points inside the phantom.
std::pair<double, double> MappingError(const itk::Transform<double, 3, 3> * T, Point (*expected)(const Point &),
                                       double radius)
{
  double sum = 0, worst = 0;
  unsigned int n = 0;
  for (double x = -16; x <= 16; x += 4)
    for (double y = -12; y <= 12; y += 4)
      for (double z = -8; z <= 8; z += 4)
      {
        Point p;
        p[0] = x, p[1] = y, p[2] = z;
        if (std::hypot(x + 6.0, y - 3.0, z) > radius)
          continue;
        const double e = T->TransformPoint(p).EuclideanDistanceTo(expected(p));
        sum += e, worst = std::max(worst, e), ++n;
      }
  return { sum / n, worst };
}

void Print(const std::vector<mplus::LevelReport> & reports)
{
  for (const auto & r : reports)
    std::cout << "  " << r.stage << " level " << r.level << " spacing " << r.spacing[0] << " iterations "
              << r.iterations << " value " << r.value << " " << r.seconds << " s: " << r.stopCondition << std::endl;
}

mplus::Stage MseStage(mplus::TransformKind kind)
{
  mplus::Stage stage;
  stage.kind = kind;
  stage.metric.mi = { 0.0, 0.0, 0.1 };
  stage.metric.mse = { 1.0, 1.0, 1.0 };
  stage.linear.iterations = 300;
  stage.linear.minimumStep = 1e-3;
  stage.linear.maximumStep = 2.0;
  stage.linear.translationScale = 1e-3;
  return stage;
}

void TestPyramidGeometry()
{
  ImageType::DirectionType oblique;
  const double a = 20.0 * M_PI / 180.0;
  oblique.SetIdentity();
  oblique[0][0] = std::cos(a), oblique[0][2] = std::sin(a);
  oblique[2][0] = -std::sin(a), oblique[2][2] = std::cos(a);
  auto image = phantom::Sample<ImageType, double>(32, 2.0, phantom::Identity, phantom::Intensity, oblique);
  auto labels = phantom::Sample<LabelType, short>(32, 2.0, phantom::Identity, phantom::Label, oblique);

  auto centre = [](auto img) {
    itk::ContinuousIndex<double, 3> c;
    for (unsigned int i = 0; i < 3; ++i)
      c[i] = (img->GetLargestPossibleRegion().GetSize()[i] - 1) * 0.5 + img->GetLargestPossibleRegion().GetIndex()[i];
    Point p;
    img->TransformContinuousIndexToPhysicalPoint(c, p);
    return p;
  };

  auto same = mplus::MakeLevelImage<ImageType>(image, mplus::Level{});
  Check(same.GetPointer() == image.GetPointer(), "level {1,0} returns the input image unchanged");

  auto coarse = mplus::MakeLevelImage<ImageType>(image, mplus::Level{ 2, 2.0 });
  auto coarseLabels = mplus::MakeLevelLabels<LabelType>(labels, mplus::Level{ 2, 2.0 });
  Check(coarse->GetSpacing()[0] == 4.0 && coarse->GetLargestPossibleRegion().GetSize()[0] == 16,
        "shrink 2: spacing 4 mm, 16 voxels");
  Check(coarse->GetDirection() == image->GetDirection(), "shrink keeps oblique direction");
  Check(centre(coarse).EuclideanDistanceTo(centre(image.GetPointer())) < 1e-9, "shrink keeps the physical centre");
  Check(coarseLabels->GetOrigin().EuclideanDistanceTo(coarse->GetOrigin()) < 1e-9 &&
          coarseLabels->GetSpacing() == coarse->GetSpacing(),
        "label level lies on the image level grid");

  auto clamped = mplus::MakeLevelImage<ImageType>(image, mplus::Level{ 64, 0.0 });
  Check(clamped->GetLargestPossibleRegion().GetSize()[0] == 4, "shrink never goes below 4 voxels per axis");
}

void TestTransformHelpers()
{
  auto affine = itk::AffineTransform<double, 3>::New();
  auto matrix = affine->GetMatrix();
  matrix[0][1] = 0.2; // shear
  affine->SetMatrix(matrix);
  auto similarity = mplus::MakeLinearTransform(mplus::TransformKind::Similarity);
  bool threw = false;
  try
  {
    mplus::CopyLinearTransform(affine, similarity);
  }
  catch (const std::invalid_argument &)
  {
    threw = true;
  }
  Check(threw, "sheared affine cannot be copied into a similarity transform");

  auto source = itk::Similarity3DTransform<double>::New();
  itk::Similarity3DTransform<double>::ParametersType p(7);
  p[0] = 0.05, p[1] = -0.02, p[2] = 0.03, p[3] = 2, p[4] = -1, p[5] = 3, p[6] = 1.1;
  source->SetParameters(p);
  auto copy = mplus::MakeLinearTransform(mplus::TransformKind::Affine);
  mplus::CopyLinearTransform(source, copy);
  Point q;
  q[0] = 10, q[1] = -7, q[2] = 4;
  Check(source->TransformPoint(q).EuclideanDistanceTo(copy->TransformPoint(q)) < 1e-12,
        "similarity copied into affine maps points identically");
}

void TestStageErrors(const ImageType * fixed, const ImageType * moving)
{
  mplus::Registration<> registration;
  registration.SetFixedImage(fixed);
  registration.SetMovingImage(moving);
  bool threw = false;
  try
  {
    registration.Run();
  }
  catch (const std::invalid_argument &)
  {
    threw = true;
  }
  Check(threw, "registration without stages throws");

  auto bspline = MseStage(mplus::TransformKind::BSpline);
  bspline.bspline.evaluations = 1;
  bspline.bspline.iterations = 1;
  registration.AddStage(bspline);
  registration.AddStage(MseStage(mplus::TransformKind::Similarity));
  threw = false;
  try
  {
    registration.Run();
  }
  catch (const std::invalid_argument &)
  {
    threw = true;
  }
  Check(threw, "linear stage after a B-spline stage throws");
}

void TestMultiresolutionSimilarity(const ImageType * moving)
{
  auto fixed = phantom::Sample<ImageType, double>(32, 2.0, Linear, phantom::Intensity);
  mplus::Registration<> registration;
  registration.SetFixedImage(fixed);
  registration.SetMovingImage(moving);
  auto stage = MseStage(mplus::TransformKind::Similarity);
  stage.levels = { { 2, 2.0 }, { 1, 0.0 } };
  registration.AddStage(stage);
  const auto result = registration.Run();
  Print(result.reports);
  const auto [mean, worst] = MappingError(result.transform, Linear, 1e9);
  std::cout << "  similarity mapping error mean " << mean << " max " << worst << " mm" << std::endl;
  Check(result.reports.size() == 2 && result.reports[0].spacing[0] == 4.0 && result.reports[1].spacing[0] == 2.0,
        "two levels reported, coarse to fine");
  Check(worst < 0.5, "two-level similarity recovers the known transform within 0.5 mm");
}

// Warped outputs, displacement field and transform round trip on a registration result.
void TestOutputs(const itk::Transform<double, 3, 3> * T, const ImageType * fixed, const ImageType * moving,
                 const LabelType * movingLabels)
{
  const auto meanAbs = [&](const ImageType * a) {
    double sum = 0;
    itk::ImageRegionConstIterator<ImageType> ia(a, a->GetBufferedRegion()), ib(fixed, fixed->GetBufferedRegion());
    for (; !ia.IsAtEnd(); ++ia, ++ib)
      sum += std::abs(ia.Get() - ib.Get());
    return sum / a->GetBufferedRegion().GetNumberOfPixels();
  };
  auto identity = itk::IdentityTransform<double, 3>::New();
  const auto before = mplus::WarpImage(moving, identity, fixed);
  const auto after = mplus::WarpImage(moving, T, fixed);
  const auto afterCubic = mplus::WarpImage(moving, T, fixed, mplus::Interpolation::BSpline);
  std::cout << "  mean |fixed - warped|: identity " << meanAbs(before) << " registered " << meanAbs(after)
            << " cubic " << meanAbs(afterCubic) << std::endl;
  Check(after->GetSpacing() == fixed->GetSpacing() && after->GetOrigin() == fixed->GetOrigin() &&
          after->GetDirection() == fixed->GetDirection(),
        "warped image is on the fixed grid");
  Check(meanAbs(after) < 0.5 * meanAbs(before), "warped image is closer to the fixed image");

  std::set<short> in, out;
  for (itk::ImageRegionConstIterator<LabelType> it(movingLabels, movingLabels->GetBufferedRegion()); !it.IsAtEnd(); ++it)
    in.insert(it.Get());
  const auto warpedLabels = mplus::WarpLabels(movingLabels, T, fixed);
  for (itk::ImageRegionConstIterator<LabelType> it(warpedLabels, warpedLabels->GetBufferedRegion()); !it.IsAtEnd(); ++it)
    out.insert(it.Get());
  Check(std::includes(in.begin(), in.end(), out.begin(), out.end()), "warped labels contain only input label values");

  const auto field = mplus::DisplacementField(T, fixed);
  double worst = 0;
  for (itk::ImageRegionConstIteratorWithIndex<mplus::DisplacementFieldType> it(field, field->GetBufferedRegion());
       !it.IsAtEnd(); ++it)
  {
    Point p;
    field->TransformIndexToPhysicalPoint(it.GetIndex(), p);
    const auto q = T->TransformPoint(p);
    for (unsigned int i = 0; i < 3; ++i)
      worst = std::max(worst, std::abs(q[i] - p[i] - it.Get()[i]));
  }
  Check(worst < 1e-4, "displacement field equals T(x) - x");

  const std::string path = "registration_core_outputs.h5";
  mplus::WriteTransform(path, T);
  const auto read = mplus::ReadTransform(path);
  std::remove(path.c_str());
  double roundTrip = 0;
  for (double x = -20; x <= 20; x += 5)
    for (double y = -20; y <= 20; y += 5)
    {
      Point p;
      p[0] = x, p[1] = y, p[2] = 0.5 * x;
      roundTrip = std::max(roundTrip, T->TransformPoint(p).EuclideanDistanceTo(read->TransformPoint(p)));
    }
  Check(roundTrip < 1e-9, "composite transform survives an HDF5 write/read round trip");
}

void TestMultistage(const ImageType * moving, const LabelType * movingLabels)
{
  auto fixed = phantom::Sample<ImageType, double>(32, 2.0, Deformed, phantom::Intensity);
  auto fixedLabels = phantom::Sample<LabelType, short>(32, 2.0, Deformed, phantom::Label);
  mplus::Registration<> registration;
  registration.SetFixedImage(fixed);
  registration.SetMovingImage(moving);
  registration.SetFixedLabels(fixedLabels);
  registration.SetMovingLabels(movingLabels);
  auto linear = MseStage(mplus::TransformKind::Similarity);
  linear.levels = { { 2, 2.0 }, { 1, 0.0 } };
  auto bspline = MseStage(mplus::TransformKind::BSpline);
  bspline.bspline.gridSpacingMM = 12.0;
  bspline.bspline.borderKnots = 1;
  bspline.bspline.evaluations = 80;
  bspline.bspline.iterations = 80;
  registration.AddStage(linear);
  registration.AddStage(bspline);
  const auto result = registration.Run();

  Print(result.reports);
  Check(result.transform->GetNumberOfTransforms() == 2 &&
          result.transform->GetNthTransform(0).GetPointer() == result.linear.GetPointer() &&
          result.transform->GetNthTransform(1).GetPointer() == result.bsplines[0].GetPointer(),
        "composite holds [linear, bspline]");
  const auto [linMean, linMax] = MappingError(result.linear, Deformed, 10.0);
  const auto [defMean, defMax] = MappingError(result.transform, Deformed, 10.0);
  std::cout << "  bump region error: linear only mean " << linMean << " max " << linMax
            << " mm; linear+bspline mean " << defMean << " max " << defMax << " mm" << std::endl;
  Check(defMean < 0.6 * linMean, "B-spline stage reduces the local deformation error (x_m = L(B(x_f)))");
  TestOutputs(result.transform, fixed, moving, movingLabels);
}
} // namespace

int main()
{
  auto moving = phantom::Sample<ImageType, double>(32, 2.0, phantom::Identity, phantom::Intensity);
  auto movingLabels = phantom::Sample<LabelType, short>(32, 2.0, phantom::Identity, phantom::Label);
  TestPyramidGeometry();
  TestTransformHelpers();
  TestStageErrors(moving, moving);
  TestMultiresolutionSimilarity(moving);
  TestMultistage(moving, movingLabels);
  std::cout << (failures ? "FAILED" : "ALL PASSED") << std::endl;
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
