// Linear optimizer selection (rsgd | lbfgs) and parameter scaling (legacy | physical_shift):
// config rules, analytic physical-shift scales, determinism and the evaluation counter.
// Run with "seeds" for the 5-seed accuracy/cost comparison (diagnostic, not part of CTest).
#include "mplus/Config.h"
#include "mplus/Registration.h"

#include <itkImageRegionIterator.h>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace
{
using Image = itk::Image<float, 3>;

// Analytical phantom F(x - shift): ellipsoid, inner sphere and smooth shading.
Image::Pointer Phantom(double sx, double sy, double sz)
{
  auto image = Image::New();
  Image::SizeType size;
  size.Fill(48);
  image->SetRegions(size);
  Image::SpacingType spacing;
  spacing.Fill(2.0);
  image->SetSpacing(spacing);
  Image::PointType origin;
  origin.Fill(-47.0);
  image->SetOrigin(origin);
  image->Allocate();
  for (itk::ImageRegionIterator<Image> it(image, image->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
  {
    Image::PointType p;
    image->TransformIndexToPhysicalPoint(it.GetIndex(), p);
    const double x = p[0] - sx, y = p[1] - sy, z = p[2] - sz;
    const double e = (x - 3) * (x - 3) / 900.0 + y * y / 484.0 + (z + 2) * (z + 2) / 400.0;
    const double s = (x + 8) * (x + 8) + (y - 6) * (y - 6) + z * z;
    double v = e < 1.0 ? 80.0 : 10.0;
    if (s < 64.0)
      v = 150.0;
    it.Set(static_cast<float>(v + 15.0 * std::sin(0.11 * x) + 8.0 * std::cos(0.09 * y + 0.05 * z)));
  }
  return image;
}

void Require(bool ok, const std::string & what)
{
  if (!ok)
    throw std::runtime_error(what);
}

struct Run
{
  double error = 0.0;
  double value = 0.0;
  double seconds = 0.0;
  unsigned int iterations = 0;
  unsigned long evaluations = 0;
};

Run Register(const Image * fixed, const Image * moving, const mplus::LinearOptimizerSettings & optimizer,
             unsigned int seed = 42)
{
  mplus::Stage stage;
  stage.kind = mplus::TransformKind::Rigid;
  stage.initializer = mplus::Initializer::Identity;
  stage.levels = { { 2, 1.0 }, { 1, 0.0 } };
  stage.metric.mi = { 1.0, 1.0, 0.10 };
  stage.metric.miBins = 32;
  stage.metric.threads = 2;
  stage.metric.seed = seed;
  stage.linear = optimizer;
  mplus::Registration<Image> registration;
  registration.SetFixedImage(fixed);
  registration.SetMovingImage(moving);
  registration.AddStage(stage);
  const auto start = std::chrono::steady_clock::now();
  const auto result = registration.Run();
  Run run;
  run.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  for (const auto & r : result.reports)
    run.iterations += r.iterations, run.evaluations += r.evaluations;
  run.value = result.reports.back().value;
  // Ground truth: T(x) = x + (4, -2, 1) mm.
  for (double px : { -20.0, 0.0, 20.0 })
    for (double py : { -20.0, 20.0 })
    {
      itk::Point<double, 3> p;
      p[0] = px, p[1] = py, p[2] = 5.0;
      const auto q = result.transform->TransformPoint(p);
      const double dx = q[0] - p[0] - 4.0, dy = q[1] - p[1] + 2.0, dz = q[2] - p[2] - 1.0;
      run.error = std::max(run.error, std::sqrt(dx * dx + dy * dy + dz * dz));
    }
  return run;
}

std::vector<std::pair<std::string, mplus::LinearOptimizerSettings>> Variants()
{
  mplus::LinearOptimizerSettings legacy;
  legacy.iterations = 200;
  legacy.minimumStep = 0.001;
  legacy.maximumStep = 2.0;
  auto shift = legacy;
  shift.scales = mplus::ParameterScales::PhysicalShift;
  auto lbfgs = shift;
  lbfgs.type = mplus::LinearOptimizer::LBFGS;
  lbfgs.gradientTolerance = 1e-5;
  return { { "rsgd+legacy", legacy }, { "rsgd+physical_shift", shift }, { "lbfgs+physical_shift", lbfgs } };
}
} // namespace

int main(int argc, char ** argv)
{
  try
  {
    const auto fixed = Phantom(0, 0, 0);
    const auto moving = Phantom(4.0, -2.0, 1.0);
    if (argc > 1 && std::string(argv[1]) == "seeds")
    {
      for (const auto & [name, settings] : Variants())
        for (unsigned int seed = 1; seed <= 5; ++seed)
        {
          const Run r = Register(fixed, moving, settings, seed);
          std::cout << name << " seed " << seed << ": error " << r.error << " mm, iterations " << r.iterations
                    << ", evaluations " << r.evaluations << ", " << r.seconds << " s, "
                    << 1e3 * r.seconds / std::max(1ul, r.evaluations) << " ms/eval" << std::endl;
        }
      return 0;
    }

    // Config: rsgd/legacy stays the default; lbfgs defaults to and requires physical_shift.
    auto parse = [](const char * optimizer) {
      return mplus::ParseConfig(mplus::Json::parse(std::string(R"({"stages": [{"transform": "rigid", "optimizer": )") +
                                                   optimizer + "}]}"));
    };
    auto c = parse(R"({"iterations": 10})");
    Require(c.stages[0].linear.type == mplus::LinearOptimizer::RSGD, "default type");
    Require(c.stages[0].linear.scales == mplus::ParameterScales::Legacy, "default scales");
    c = parse(R"({"type": "lbfgs"})");
    Require(c.stages[0].linear.scales == mplus::ParameterScales::PhysicalShift, "lbfgs scales");
    Require(mplus::ConfigJson(c)["stages"][0]["optimizer"]["type"] == "lbfgs", "lbfgs not written");
    for (const char * bad : { R"({"type": "lbfgs", "scales": "legacy"})", R"({"type": "lbfgs", "minimum_step": 1})",
                              R"({"scales": "physical_shift", "translation_scale": 1})", R"({"type": "x"})" })
    {
      bool rejected = false;
      try
      {
        parse(bad);
      }
      catch (const mplus::ConfigError &)
      {
        rejected = true;
      }
      Require(rejected, std::string("accepted ") + bad);
    }

    // Physical shift of a rigid transform at identity: translations move every point by 1 mm
    // per unit; a versor component v rotates by ~2v, so the shift is ~2 x max corner radius.
    auto rigid = mplus::MakeLinearTransform(mplus::TransformKind::Rigid);
    const auto scales = mplus::PhysicalShiftScales(rigid.GetPointer(), fixed.GetPointer(), 1);
    for (unsigned int i = 3; i < 6; ++i)
      Require(std::abs(scales[i] - 1.0) < 1e-6, "translation shift != 1");
    const double radius = std::sqrt(3.0) * 47.0;
    for (unsigned int i = 0; i < 3; ++i)
      Require(scales[i] > 2.0 * 47.0 * std::sqrt(2.0) * 0.99 && scales[i] < 2.0 * radius * 1.01,
              "rotation shift out of range: " + std::to_string(scales[i]));

    for (const auto & [name, settings] : Variants())
    {
      const Run a = Register(fixed, moving, settings);
      const Run b = Register(fixed, moving, settings);
      std::cout << name << ": error " << a.error << " mm, iterations " << a.iterations << ", evaluations "
                << a.evaluations << ", " << a.seconds << " s" << std::endl;
      Require(a.value == b.value && a.error == b.error && a.evaluations == b.evaluations, name + ": not deterministic");
      Require(a.evaluations >= a.iterations && a.evaluations > 0, name + ": evaluation counter");
      Require(a.error < 2.5, name + ": sanity bound (initial error 4.6 mm)");
    }
  }
  catch (const std::exception & e)
  {
    std::cerr << "FAIL: " << e.what() << std::endl;
    return 1;
  }
  std::cout << "PASS" << std::endl;
  return 0;
}
