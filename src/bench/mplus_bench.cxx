// Per-evaluation cost of the Mplus metric terms (milestone 07 profiling).
//
// mplus_bench [-c config.json] [--stage i] [--level j] [-f fixed -m moving]
//             [--size n] [--spacing mm] [--evals N] [--threads t] [--terms all,mi,ngf,...]
//             [--ngf-reference-adjoint 0|1] [--ngf-bspline-cache 0|1]
//             [--sampler config|random|stratified|gradient]
//             [--mi-implementation config|legacy|v4]
//
// Without -f/-m an analytical phantom is used. For each term the metric is configured exactly as
// Registration::RunLevel does for the chosen stage/level, the transform is set to a fixed
// nonidentity state, and the value-only and value+derivative calls are timed (median of N warm
// calls). One JSON line per term goes to stdout; peak RSS is reported for the whole process,
// so run one term per process when memory per term matters.
#include "mplus/Config.h"
#include "mplus/Registration.h"
#include "../test/core_phantom.h"

#include "itkImageFileReader.h"

#include <sys/resource.h>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <sstream>

namespace
{
using ImageType = itk::Image<float, 3>;
using MetricType = itk::Mplus<ImageType, ImageType>;
using Clock = std::chrono::steady_clock;

double Seconds(Clock::time_point a) { return std::chrono::duration<double>(Clock::now() - a).count(); }

double PeakRSSMB()
{
  rusage u{};
  getrusage(RUSAGE_SELF, &u);
  return u.ru_maxrss / 1024.0;
}

double Median(std::vector<double> v)
{
  std::sort(v.begin(), v.end());
  return v.empty() ? 0.0 : v[v.size() / 2];
}

ImageType::Pointer Read(const std::string & path)
{
  auto reader = itk::ImageFileReader<ImageType>::New();
  reader->SetFileName(path);
  reader->Update();
  return reader->GetOutput();
}

// Phantom scaled to fill an n^3 grid; moving = phantom under a small similarity.
ImageType::Pointer Phantom(unsigned int n, double spacing, bool moving)
{
  const double scale = 22.0 / (0.5 * n * spacing);
  const double a = moving ? 0.05 : 0.0, c = std::cos(a), s = std::sin(a);
  return phantom::Sample<ImageType, double>(n, spacing, [=](const phantom::Point & p) {
    phantom::Point q;
    q[0] = scale * (c * p[0] - s * p[1] + (moving ? 1.5 : 0.0));
    q[1] = scale * (s * p[0] + c * p[1]);
    q[2] = scale * p[2];
    return q;
  }, &phantom::Intensity);
}

mplus::MetricSettings OnlyTerm(mplus::MetricSettings m, const std::string & term)
{
  if (term == "all")
    return m;
  std::map<std::string, mplus::MetricTerm *> terms{ { "mi", &m.mi },   { "ngf", &m.ngf }, { "mse", &m.mse },
                                                    { "gd", &m.gd },   { "nc", &m.nc },   { "nmi", &m.nmi } };
  if (!terms.count(term))
    throw std::invalid_argument("unknown term " + term);
  for (auto & [name, t] : terms)
    if (name != term)
      t->weight = t->derivative = 0.0;
  mplus::MetricTerm & t = *terms[term];
  if (!t.weight && !t.derivative)
    t.weight = t.derivative = 1.0;
  m.label.kappa = m.label.kappaDerivative = 0.0;
  return m;
}

std::vector<std::string> Split(const std::string & s)
{
  std::vector<std::string> out;
  std::stringstream ss(s);
  for (std::string item; std::getline(ss, item, ',');)
    out.push_back(item);
  return out;
}
} // namespace

int main(int argc, char ** argv)
{
  std::map<std::string, std::string> a{ { "stage", "0" },  { "level", "-1" }, { "size", "96" }, { "spacing", "1.0" },
                                        { "evals", "10" }, { "threads", "" }, { "terms", "all" },
                                        { "ngf-reference-adjoint", "0" }, { "ngf-bspline-cache", "1" },
                                        { "sampler", "config" }, { "mi-implementation", "config" } };
  for (int i = 1; i + 1 < argc; i += 2)
  {
    std::string k = argv[i];
    k = k == "-c" ? "config" : k == "-f" ? "fixed" : k == "-m" ? "moving" : k.substr(k.find_first_not_of('-'));
    a[k] = argv[i + 1];
  }

  try
  {
    mplus::Config config;
    if (a.count("config"))
    {
      std::ifstream in(a["config"]);
      if (!in)
        throw std::invalid_argument("cannot read " + a["config"]);
      config = mplus::ParseConfig(mplus::Json::parse(in));
    }
    if (!a["threads"].empty())
      config.threads = std::stoul(a["threads"]);
    mplus::ResolveConfig(config);
    const mplus::Stage & stage = config.stages.at(std::stoul(a["stage"]));
    const int levelArg = std::stoi(a["level"]);
    const unsigned int levelIndex = levelArg < 0 ? stage.levels.size() - 1 : levelArg;
    const mplus::Level & level = stage.levels.at(levelIndex);

    const bool files = a.count("fixed") && a.count("moving");
    const unsigned int n = std::stoul(a["size"]);
    const double sp = std::stod(a["spacing"]);
    ImageType::Pointer fixedFull = files ? Read(a["fixed"]) : Phantom(n, sp, false);
    ImageType::Pointer movingFull = files ? Read(a["moving"]) : Phantom(n, sp, true);
    const auto fixed = mplus::MakeLevelImage<ImageType>(fixedFull, level);
    const auto moving = mplus::MakeLevelImage<ImageType>(movingFull, level);
    const std::size_t nPixels = fixed->GetLargestPossibleRegion().GetNumberOfPixels();

    // Same NGF spacing rule as Registration::RunLevel.
    ImageType::SpacingType ngfSpacing;
    for (unsigned int i = 0; i < 3; ++i)
      ngfSpacing[i] = level.shrinkFactor > 1 ? std::max(stage.metric.ngfSpacing[i], fixed->GetSpacing()[i])
                                             : stage.metric.ngfSpacing[i];

    // Fixed nonidentity transform state.
    itk::Transform<double, 3, 3>::Pointer transform;
    std::mt19937 rng(7);
    if (stage.kind == mplus::TransformKind::BSpline)
    {
      auto b = mplus::MakeBSplineTransform(fixedFull.GetPointer(), stage.bspline.gridSpacingMM,
                                           stage.bspline.borderKnots, stage.bspline.marginMM,
                                           stage.bspline.geometry);
      auto p = b->GetParameters();
      std::uniform_real_distribution<double> u(-1.0, 1.0);
      for (unsigned int i = 0; i < p.size(); ++i)
        p[i] = u(rng);
      b->SetParameters(p);
      transform = b;
    }
    else
    {
      auto l = mplus::MakeLinearTransform(stage.kind);
      mplus::InitializeLinearTransform(l.GetPointer(), mplus::Initializer::Geometry, fixedFull.GetPointer(),
                                       movingFull.GetPointer());
      auto p = l->GetParameters();
      const unsigned int translation = stage.kind == mplus::TransformKind::Affine ? 9 : 3;
      p[translation] += 1.0;
      p[translation + 1] -= 0.5;
      l->SetParameters(p);
      transform = l;
    }
    const auto parameters = transform->GetParameters();
    // Alternate two states so per-parameter caches never hit (as during optimization).
    auto shifted = parameters;
    for (unsigned int i = 0; i < shifted.size(); ++i)
      shifted[i] += 1e-3;
    const decltype(shifted) states[2] = { parameters, shifted };
    const unsigned int evals = std::max(1u, static_cast<unsigned int>(std::stoul(a["evals"])));

    for (const std::string & term : Split(a["terms"]))
    {
      mplus::MetricSettings settings = OnlyTerm(stage.metric, term);
      if (a["mi-implementation"] != "config")
      {
        if (a["mi-implementation"] != "legacy" && a["mi-implementation"] != "v4")
          throw std::invalid_argument("--mi-implementation: expected config, legacy or v4");
        settings.mattesV4 = a["mi-implementation"] == "v4";
      }
      if (a["sampler"] != "config")
        settings.sampler = mplus::detail::OneOf(a["sampler"], a["sampler"], mplus::detail::SamplerNames());
      const auto t0 = Clock::now();
      auto metric = MetricType::New();
      mplus::ConfigureMetric(metric.GetPointer(), settings, nPixels, ngfSpacing);
      metric->SetNGFReferenceAdjoint(a["ngf-reference-adjoint"] == "1");
      metric->SetNGFUseBSplineGridCache(a["ngf-bspline-cache"] == "1");
      metric->SetFixedImage(fixed);
      metric->SetMovingImage(moving);
      metric->SetTransform(transform);
      metric->SetInterpolator(itk::LinearInterpolateImageFunction<ImageType, double>::New());
      metric->SetFixedImageRegion(fixed->GetBufferedRegion());
      metric->Initialize();
      MetricType::MeasureType value = 0;
      MetricType::DerivativeType derivative;
      metric->GetValueAndDerivative(states[1], value, derivative); // warm-up, first-call caches
      const double setup = Seconds(t0);

      std::vector<double> tv, tvd;
      for (unsigned int i = 0; i < evals; ++i)
      {
        auto t = Clock::now();
        value = metric->GetValue(states[0]);
        tv.push_back(Seconds(t));
        t = Clock::now();
        metric->GetValueAndDerivative(states[1], value, derivative);
        tvd.push_back(Seconds(t));
      }
      const auto size = fixed->GetLargestPossibleRegion().GetSize();
      std::cout << mplus::Json{ { "term", term },
                                { "stage", mplus::ToString(stage.kind) },
                                { "level", levelIndex },
                                { "size", { size[0], size[1], size[2] } },
                                { "parameters", parameters.size() },
                                { "threads", settings.threads },
                                { "ngf_reference_adjoint", a["ngf-reference-adjoint"] == "1" },
                                { "ngf_bspline_cache", a["ngf-bspline-cache"] == "1" },
                                { "sampler", mplus::detail::NameOf(settings.sampler, mplus::detail::SamplerNames()) },
                                { "mi_implementation", settings.mattesV4 ? "v4" : "legacy" },
                                { "setup_s", setup },
                                { "value_ms", 1e3 * Median(tv) },
                                { "value_derivative_ms", 1e3 * Median(tvd) },
                                { "value", value },
                                { "derivative_norm", derivative.two_norm() },
                                { "peak_rss_mb", PeakRSSMB() } }
                     .dump()
                << std::endl;
    }
  }
  catch (const std::exception & e)
  {
    std::cerr << "mplus_bench: " << e.what() << std::endl;
    return 1;
  }
  return 0;
}
