// JSON configuration schema and simplified CLI.
// Usage: config_cli_regression <mplus executable> <workdir>
#include "core_phantom.h"
#include "mplus/Config.h"
#include "mplus/Outputs.h"
#include "mplus/Registration.h"

#include "itkImageFileWriter.h"
#include "itkImageRegionConstIterator.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sys/wait.h>

namespace
{
using phantom::ImageType;
using phantom::LabelType;
using phantom::Point;
using mplus::Json;

int failures = 0;

void Check(bool ok, const std::string & what)
{
  std::cout << (ok ? "  ok   " : "  FAIL ") << what << std::endl;
  failures += ok ? 0 : 1;
}

// Parsing plus resolution must fail with a message containing `expected`.
void Rejects(const std::string & text, const std::string & expected)
{
  try
  {
    mplus::Config c = mplus::ParseConfig(Json::parse(text));
    mplus::ResolveConfig(c);
    Check(false, "rejects " + text);
  }
  catch (const mplus::ConfigError & e)
  {
    Check(std::string(e.what()).find(expected) != std::string::npos, "rejects " + text + " -> " + e.what());
  }
}

void TestSchema()
{
  std::cout << "schema" << std::endl;
  Rejects(R"({"bogus": 1})", "bogus");
  Rejects(R"({"version": 2})", "unsupported schema");
  Rejects(R"({"channels": {}})", "array");
  Rejects(R"({"stages": [{"transform": "affine", "fixed_mask": "m.nii"}]})", "milestone 07");
  Rejects(R"({"stages": [{"transform": "bspline", "regularization": {"bending": -1}}]})", "nonnegative");
  Rejects(R"({"stages": [{"transform": "warp"}]})", "warp");
  Rejects(R"({"stages": [{"transform": "bspline"}, {"transform": "rigid"}]})", "linear stage after");
  Rejects(R"({"stages": [{"transform": "rigid", "metric": {"mi": {"sampling": 1.5}}}]})", "sampling");
  Rejects(R"({"stages": [{"transform": "rigid", "metric": {"mi": {"weight": 0}}}]})", "all metric weights are zero");
  Rejects(R"({"stages": [{"transform": "rigid", "metric": {"label": {"weight": 1}}}]})", "fixed_labels");
#ifndef MPLUS_WITH_CUDA
  Rejects(R"({"backend": "cuda"})", "backend");
#endif
  Rejects(R"({"stages": [{"transform": "rigid", "optimizer": {"type": "lbfgsb"}}]})", "optimizer");

  for (const auto & preset : mplus::PresetNames())
  {
    mplus::Config c;
    c.preset = preset;
    mplus::ResolveConfig(c);
    Json once = mplus::ConfigJson(c);
    mplus::Config again = mplus::ParseConfig(once);
    mplus::ResolveConfig(again);
    Json twice = mplus::ConfigJson(again);
    // Explicit stages are labelled "custom"; the plan itself must be a fixed point.
    const bool relabelled = twice["preset"] == "custom";
    once.erase("preset"), twice.erase("preset");
    Check(!c.stages.empty() && relabelled && twice == once, "round trip of preset " + preset);
  }
}

Point Known(const Point & p)
{
  const double a = 5.0 * M_PI / 180.0;
  Point q;
  q[0] = std::cos(a) * p[0] - std::sin(a) * p[1] + 3.0;
  q[1] = std::sin(a) * p[0] + std::cos(a) * p[1] - 2.0;
  q[2] = p[2] + 1.5;
  return q;
}

mplus::Stage Similarity()
{
  mplus::Stage s = mplus::DefaultStage(mplus::TransformKind::Similarity);
  s.metric.mi = { 0.0, 0.0, 0.1 };
  s.metric.ngf = { 0.0, 0.0, 0.1 };
  s.metric.mse = { 1.0, 1.0, 0.5 };
  s.linear.iterations = 60;
  s.levels = { { 2, 1.0 }, { 1, 0.0 } };
  return s;
}

mplus::Stage BSpline()
{
  mplus::Stage s = mplus::DefaultStage(mplus::TransformKind::BSpline);
  s.metric = Similarity().metric;
  s.bspline.gridSpacingMM = 16.0;
  s.bspline.borderKnots = 2;
  s.bspline.iterations = 20;
  s.bspline.evaluations = 20;
  s.levels = { { 1, 0.0 } };
  return s;
}

double MaxParameterDifference(const itk::TransformBase * a, const itk::TransformBase * b)
{
  const auto & pa = a->GetParameters();
  const auto & pb = b->GetParameters();
  if (pa.size() != pb.size())
    return 1e300;
  double d = 0;
  for (unsigned int i = 0; i < pa.size(); ++i)
    d = std::max(d, std::abs(pa[i] - pb[i]));
  return d;
}

int Run(const std::string & command)
{
  std::cout << "  $ " << command << std::endl;
  return WEXITSTATUS(std::system((command + " > /dev/null 2>&1").c_str()));
}

void TestCli(const std::string & exe, const std::string & dir)
{
  std::cout << "cli" << std::endl;
  std::filesystem::create_directories(dir);
  const auto fixed = phantom::Sample<ImageType, double>(32, 2.0, Known, phantom::Intensity);
  const auto moving = phantom::Sample<ImageType, double>(32, 2.0, phantom::Identity, phantom::Intensity);
  const auto labels = phantom::Sample<LabelType, short>(32, 2.0, phantom::Identity, phantom::Label);
  itk::WriteImage(fixed, dir + "/fixed.nii.gz");
  itk::WriteImage(moving, dir + "/moving.nii.gz");
  itk::WriteImage(labels, dir + "/labels.nii.gz");

  Check(Run(exe + " --help") == 0, "--help");
  Check(Run(exe + " register") == 2, "missing arguments exit 2");
  Check(Run(exe + " register a b -o x.nii.gz --bogus") == 2, "unknown option exit 2");

  mplus::Config config;
  config.threads = 2;
  config.inputs.fixed = dir + "/fixed.nii.gz";
  config.inputs.moving = dir + "/moving.nii.gz";
  config.outputs.transform = dir + "/cli.h5";
  config.stages = { Similarity(), BSpline() };
  mplus::ResolveConfig(config);
  std::ofstream(dir + "/plan.json") << mplus::ConfigJson(config).dump(2);

  Check(Run(exe + " register -c " + dir + "/plan.json --dry-run") == 0, "--dry-run");
  Check(Run(exe + " register -c " + dir + "/plan.json -p rigid") == 2, "--preset conflicts with config stages");
  if (Run(exe + " register -c " + dir + "/plan.json -o " + dir + "/cli.nii.gz --displacement " + dir +
          "/disp.nii.gz --fixed-labels " + dir + "/labels.nii.gz --moving-labels " + dir +
          "/labels.nii.gz --warped-labels " + dir + "/cli_labels.nii.gz") != 0)
  {
    Check(false, "mplus register");
    return;
  }

  // The same plan through the core API must give the same transform.
  mplus::Registration<> core;
  core.SetFixedImage(fixed);
  core.SetMovingImage(moving);
  for (const auto & s : config.stages)
    core.AddStage(s);
  const auto result = core.Run();
  const auto cli = mplus::ReadTransform(dir + "/cli.h5");
  const auto * composite = dynamic_cast<const itk::CompositeTransform<double, 3> *>(cli.GetPointer());
  Check(composite && composite->GetNumberOfTransforms() == 2, "transform file is a 2-component composite");
  if (composite)
  {
    const double dl = MaxParameterDifference(composite->GetNthTransform(0), result.linear);
    const double db = MaxParameterDifference(composite->GetNthTransform(1), result.bsplines.at(0));
    std::cout << "  max |dp| linear " << dl << ", bspline " << db << std::endl;
    Check(dl < 1e-9 && db < 1e-9, "register == core API");
  }
  for (const std::string f : { "cli.nii.gz", "disp.nii.gz", "cli_labels.nii.gz" })
    Check(std::filesystem::exists(dir + "/" + f), "wrote " + f);

  Check(Run(exe + " transform apply " + dir + "/moving.nii.gz -r " + dir + "/fixed.nii.gz -t " + dir + "/cli.h5 -o " + dir +
            "/applied.nii.gz") == 0,
        "apply image");
  Check(Run(exe + " transform apply " + dir + "/labels.nii.gz -r " + dir + "/fixed.nii.gz -t " + dir + "/cli.h5 -o " + dir +
            "/applied_labels.nii.gz --labels") == 0,
        "apply labels");
  Check(Run(exe + " transform apply " + dir + "/labels.nii.gz -r " + dir + "/fixed.nii.gz -t " + dir +
            "/cli.h5 -o x.nii.gz --labels --interpolation linear") == 2,
        "--labels rejects linear interpolation");

  const auto a = mplus::ReadImage<ImageType>(dir + "/applied.nii.gz");
  const auto b = mplus::ReadImage<ImageType>(dir + "/cli.nii.gz");
  double diff = 0;
  itk::ImageRegionConstIterator<ImageType> ia(a, a->GetLargestPossibleRegion()), ib(b, b->GetLargestPossibleRegion());
  for (; !ia.IsAtEnd(); ++ia, ++ib)
    diff = std::max(diff, double(std::abs(ia.Get() - ib.Get())));
  Check(diff == 0.0, "apply == register output image");
  const auto warped = mplus::ReadImage<LabelType>(dir + "/applied_labels.nii.gz");
  std::set<short> values;
  itk::ImageRegionConstIterator<LabelType> il(warped, warped->GetLargestPossibleRegion());
  for (; !il.IsAtEnd(); ++il)
    values.insert(il.Get());
  Check(values.size() > 1 && *values.begin() >= 0 && *values.rbegin() <= 2, "applied labels within {0,1,2}");
}
} // namespace

int main(int argc, char * argv[])
{
  if (argc < 3)
  {
    std::cerr << "usage: " << argv[0] << " mplus workdir" << std::endl;
    return EXIT_FAILURE;
  }
  TestSchema();
  TestCli(argv[1], argv[2]);
  std::cout << (failures ? "FAILED: " : "PASSED: ") << failures << " failure(s)" << std::endl;
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
