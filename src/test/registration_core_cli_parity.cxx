// Core vs legacy CLI parity: identical settings must give identical transforms.
// Usage: registration_core_cli_parity <3DRegSimilarity> <3DRegBsplines> <workdir>
#include "core_phantom.h"
#include "mplus/Registration.h"

#include "itkCompositeTransform.h"
#include "itkImageFileWriter.h"
#include "itkTransformFileReader.h"

#include <cstdlib>
#include <filesystem>
#include <iostream>

namespace
{
using phantom::ImageType;
using phantom::Point;
using TransformList = itk::TransformFileReaderTemplate<double>::TransformListType;

Point Known(const Point & p)
{
  const double a = 5.0 * M_PI / 180.0;
  Point q;
  const double bump = 2.0 * std::exp(-(std::pow(p[0] + 6.0, 2) + std::pow(p[1] - 3.0, 2) + p[2] * p[2]) / 128.0);
  q[0] = std::cos(a) * p[0] - std::sin(a) * p[1] + 3.0 + bump;
  q[1] = std::sin(a) * p[0] + std::cos(a) * p[1] - 2.0;
  q[2] = p[2] + 1.5;
  return q;
}

std::vector<itk::TransformBase::Pointer> ReadAll(const std::string & file)
{
  auto reader = itk::TransformFileReaderTemplate<double>::New();
  reader->SetFileName(file);
  reader->Update();
  std::vector<itk::TransformBase::Pointer> out;
  for (const auto & t : *reader->GetTransformList())
  {
    if (auto * c = dynamic_cast<itk::CompositeTransform<double, 3> *>(t.GetPointer()))
      for (unsigned int i = 0; i < c->GetNumberOfTransforms(); ++i)
        out.push_back(c->GetNthTransform(i).GetPointer());
    else
      out.push_back(t);
  }
  return out;
}

// Largest absolute difference, relative to the largest parameter magnitude.
double Difference(const itk::OptimizerParameters<double> & a, const itk::OptimizerParameters<double> & b)
{
  if (a.size() != b.size())
    return 1e300;
  double diff = 0, scale = 1e-12;
  for (unsigned int i = 0; i < a.size(); ++i)
    diff = std::max(diff, std::abs(a[i] - b[i])), scale = std::max(scale, std::abs(a[i]));
  return diff / scale;
}

int Run(const std::string & command)
{
  std::cout << "$ " << command << std::endl;
  return std::system((command + " > /dev/null").c_str());
}

mplus::MetricSettings MseMetric()
{
  mplus::MetricSettings m;
  m.mi = { 0.0, 0.0, 0.1 };
  m.ngf = { 0.0, 0.0, 0.1 };
  m.mse = { 1.0, 1.0, 0.5 };
  m.overlapPaddingVoxels = 0;
  return m;
}

const char * kMetricArgs = " -a 0 -A 0 -l 0 -L 0 -n 1 -N 1 --msepercentage 0.5 --numberofthreads 2 --sampling-seed 42";
} // namespace

int main(int argc, char * argv[])
{
  if (argc < 4)
  {
    std::cerr << "usage: " << argv[0] << " 3DRegSimilarity 3DRegBsplines workdir" << std::endl;
    return EXIT_FAILURE;
  }
  const std::string similarityCli = argv[1], bsplineCli = argv[2], dir = argv[3];
  std::filesystem::create_directories(dir);
  auto fixed = phantom::Sample<ImageType, double>(32, 2.0, Known, phantom::Intensity);
  auto moving = phantom::Sample<ImageType, double>(32, 2.0, phantom::Identity, phantom::Intensity);
  itk::WriteImage(fixed, dir + "/fixed.nii.gz");
  itk::WriteImage(moving, dir + "/moving.nii.gz");
  int failures = 0;

  // Similarity stage.
  if (Run(similarityCli + " -f " + dir + "/fixed.nii.gz -m " + dir + "/moving.nii.gz -o " + dir +
          "/sim.nii.gz -T " + dir + "/sim.tfm" + kMetricArgs +
          " -I 100 -S 0.01 -X 1 -R 0.5 -G 1e-4 --metric-padding-voxels 0") != 0)
    return EXIT_FAILURE;
  mplus::Stage similarity;
  similarity.kind = mplus::TransformKind::Similarity;
  similarity.metric = MseMetric();
  similarity.linear.iterations = 100;
  similarity.linear.minimumStep = 0.01;
  similarity.linear.maximumStep = 1.0;
  similarity.linear.relaxation = 0.5;
  similarity.linear.gradientTolerance = 1e-4;
  similarity.linear.translationScale = 1e-4;
  mplus::Registration<> linear;
  linear.SetFixedImage(fixed);
  linear.SetMovingImage(moving);
  linear.AddStage(similarity);
  const auto linearResult = linear.Run();
  const auto cliSimilarity = ReadAll(dir + "/sim.tfm");
  const double simDiff = Difference(cliSimilarity.at(0)->GetParameters(), linearResult.linear->GetParameters());
  const double simCentre =
    Difference(cliSimilarity.at(0)->GetFixedParameters(), linearResult.linear->GetFixedParameters());
  std::cout << "similarity: relative parameter difference " << simDiff << ", centre " << simCentre << std::endl;
  if (!(simDiff < 1e-12 && simCentre < 1e-12))
    ++failures;

  // B-spline stage on top of the CLI similarity result (3DRegBsplines -W).
  if (Run(bsplineCli + " -f " + dir + "/fixed.nii.gz -m " + dir + "/moving.nii.gz -o " + dir + "/bs.nii.gz -T " +
          dir + "/bs.tfm -W " + dir + "/sim.tfm" + kMetricArgs +
          " -g 16 --grid-border-knots 2 -I 30 -E 30 -C 5 -F 1e7 -P 1e-5 --metric-padding-mm 0") != 0)
    return EXIT_FAILURE;
  mplus::Stage bspline;
  bspline.kind = mplus::TransformKind::BSpline;
  bspline.metric = MseMetric();
  bspline.bspline.gridSpacingMM = 16.0;
  bspline.bspline.borderKnots = 2;
  bspline.bspline.iterations = 30;
  bspline.bspline.evaluations = 30;
  mplus::Registration<> deformable;
  deformable.SetFixedImage(fixed);
  deformable.SetMovingImage(moving);
  deformable.SetInitialLinearTransform(dynamic_cast<const mplus::LinearTransform *>(cliSimilarity.at(0).GetPointer()));
  deformable.AddStage(bspline);
  const auto bsplineResult = deformable.Run();
  const auto cliChain = ReadAll(dir + "/bs.tfm");
  const auto * cliBSpline = dynamic_cast<const mplus::BSplineTransform *>(cliChain.back().GetPointer());
  if (!cliBSpline)
  {
    std::cerr << "3DRegBsplines output has no B-spline transform" << std::endl;
    return EXIT_FAILURE;
  }
  const double bsDiff = Difference(cliBSpline->GetParameters(), bsplineResult.bsplines[0]->GetParameters());
  const double bsGrid = Difference(cliBSpline->GetFixedParameters(), bsplineResult.bsplines[0]->GetFixedParameters());
  std::cout << "bspline: " << cliBSpline->GetNumberOfParameters() << " parameters, relative difference " << bsDiff
            << ", grid " << bsGrid << std::endl;
  if (!(bsDiff < 1e-12 && bsGrid < 1e-12))
    ++failures;

  std::cout << (failures ? "FAILED" : "ALL PASSED") << std::endl;
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
