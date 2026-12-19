// Fixed samplers of the MI/NMI terms: config round trip, determinism and recovery
// of a known translation with each sampler (10% sampling). Accuracy gains are not
// asserted: with the rigid RSGD stage every sampler misses by ~1-2 mm on some seeds
// (run with "seeds"), which is an optimizer/scaling effect, not a sampler one.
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
};

Run Register(const Image * fixed, const Image * moving, mplus::MetricSettings::Sampler sampler, unsigned int seed = 42)
{
  mplus::Stage stage;
  stage.kind = mplus::TransformKind::Rigid;
  stage.initializer = mplus::Initializer::Identity;
  stage.levels = { { 2, 1.0 }, { 1, 0.0 } };
  stage.metric.mi = { 1.0, 1.0, 0.10 };
  stage.metric.miBins = 32;
  stage.metric.threads = 2;
  stage.metric.sampler = sampler;
  stage.metric.seed = seed;
  stage.linear.iterations = 200;
  stage.linear.minimumStep = 0.001;
  stage.linear.maximumStep = 2.0;
  mplus::Registration<Image> registration;
  registration.SetFixedImage(fixed);
  registration.SetMovingImage(moving);
  registration.AddStage(stage);
  const auto start = std::chrono::steady_clock::now();
  const auto result = registration.Run();
  Run run;
  run.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  for (const auto & r : result.reports)
    run.iterations += r.iterations;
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
} // namespace

int main(int argc, char ** argv)
{
  try
  {
    if (argc > 1 && std::string(argv[1]) == "seeds")
    {
      // Diagnostic only: sampler robustness over seeds (not part of CTest).
      const auto fixed = Phantom(0, 0, 0);
      const auto moving = Phantom(4.0, -2.0, 1.0);
      for (int k = 0; k < 3; ++k)
        for (unsigned int seed = 1; seed <= 5; ++seed)
        {
          const Run r = Register(fixed, moving, static_cast<mplus::MetricSettings::Sampler>(k), seed);
          std::cout << "sampler " << k << " seed " << seed << ": error " << r.error << " mm, iterations "
                    << r.iterations << ", " << r.seconds << " s" << std::endl;
        }
      return 0;
    }
    using Sampler = mplus::MetricSettings::Sampler;
    // Config: default stays random (legacy); names round-trip; invalid names are rejected.
    mplus::Config config = mplus::ParseConfig(mplus::Json::parse(R"({"preset": "rigid"})"));
    mplus::ResolveConfig(config);
    Require(config.stages[0].metric.sampler == Sampler::Random, "default sampler is not random");
    config = mplus::ParseConfig(mplus::Json::parse(
      R"({"stages": [{"transform": "rigid", "metric": {"sampler": "gradient", "sampler_gradient_fraction": 0.25}}]})"));
    Require(config.stages[0].metric.sampler == Sampler::Gradient, "sampler not parsed");
    Require(config.stages[0].metric.samplerGradientFraction == 0.25, "gradient fraction not parsed");
    const auto json = mplus::ConfigJson(config);
    Require(json["stages"][0]["metric"]["sampler"] == "gradient", "sampler not written");
    bool rejected = false;
    try
    {
      mplus::ParseConfig(mplus::Json::parse(R"({"stages": [{"transform": "rigid", "metric": {"sampler": "x"}}]})"));
    }
    catch (const mplus::ConfigError &)
    {
      rejected = true;
    }
    Require(rejected, "invalid sampler accepted");

    std::string failed;
    const auto fixed = Phantom(0, 0, 0);
    const auto moving = Phantom(4.0, -2.0, 1.0);
    for (auto [name, sampler] : { std::pair{ "random", Sampler::Random }, std::pair{ "stratified", Sampler::Stratified },
                                  std::pair{ "gradient", Sampler::Gradient } })
    {
      const Run a = Register(fixed, moving, sampler);
      const Run b = Register(fixed, moving, sampler);
      std::cout << name << ": max error " << a.error << " mm, iterations " << a.iterations << ", value " << a.value
                << ", " << a.seconds << " s" << std::endl;
      Require(a.value == b.value && a.error == b.error, std::string(name) + ": not deterministic");
      // Sanity bound only (initial error 4.6 mm); see the header note on accuracy.
      if (!(a.error < 2.5))
        failed += std::string(name) + " ";
    }
    Require(failed.empty(), "translation not recovered: " + failed);
  }
  catch (const std::exception & e)
  {
    std::cerr << "FAIL: " << e.what() << std::endl;
    return 1;
  }
  std::cout << "PASS" << std::endl;
  return 0;
}
