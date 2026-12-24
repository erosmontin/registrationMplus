// Soft Dice label term and one-sided folding penalty: exact gradients, invariances and use.
#include "mplus/Config.h"
#include "core_phantom.h"
#include "itkTranslationTransform.h"
#include <iostream>
#include <random>

namespace
{
using Image = phantom::ImageType;
using Labels = phantom::LabelType;
void Require(bool ok, const std::string & why) { if (!ok) throw std::runtime_error(why); }
template <class F> void Rejects(F f, const std::string & what)
{
  bool rejected = false;
  try { f(); } catch (const std::exception &) { rejected = true; }
  Require(rejected, "accepted " + what);
}
phantom::Point Shift(const phantom::Point & p) { auto q = p; q[0] += 3; q[1] -= 2; q[2] += 1.5; return q; }
Labels::Pointer Map(unsigned int n, bool shifted)
{ return phantom::Sample<Labels>(n, 2, [shifted](auto p) { return shifted ? Shift(p) : p; }, phantom::Label); }

mplus::BSplineTransform::Pointer Spline(const Image * image, double amplitude, double spacing = 14)
{
  auto t = mplus::MakeBSplineTransform(image, spacing, 1, 0, mplus::BSplineGridGeometry::ExactSpacing);
  std::mt19937 random(5);
  std::normal_distribution<double> normal;
  auto p = t->GetParameters();
  for (auto & v : p) v = amplitude * normal(random);
  t->SetParametersByValue(p);
  return t;
}

// Largest relative directional-derivative error over random directions (central differences).
template <class Cost>
double GradientError(const itk::OptimizerParameters<double> & p, const itk::Array<double> & g, Cost cost, double step)
{
  std::mt19937 random(9);
  std::normal_distribution<double> normal;
  double worst = 0;
  for (int k = 0; k < 6; ++k)
  {
    auto plus = p, minus = p;
    double analytic = 0, scale = 0;
    for (unsigned int i = 0; i < p.Size(); ++i)
    {
      const double d = normal(random) * (p.Size() == 6 && i < 3 ? .02 : 1);
      plus[i] += step * d; minus[i] -= step * d; analytic += g[i] * d; scale += g[i] * g[i] * d * d;
    }
    worst = std::max(worst, std::abs((cost(plus) - cost(minus)) / (2 * step) - analytic) / std::sqrt(scale));
  }
  return worst;
}

// n = 14 cuts the main label at the image border, as a scan cuts a long bone.
void DiceGradient(mplus::TransformType * t, const std::string & name, unsigned int n = 28)
{
  const auto fixed = Map(n, false), moving = Map(n, true);
  mplus::SoftDiceSettings s; s.weight = 1.7; s.sampling = .5; s.smoothingMM = 3; s.labelWeights[2] = 2;
  itk::Array<double> g[2]; double value[2];
  mplus::SoftDiceMetric dice;
  for (int i = 0; i < 2; ++i)
  {
    dice.SetThreads(i ? 3 : 1); dice.Initialize(fixed, moving, t, s);
    g[i].SetSize(t->GetNumberOfParameters()); g[i].Fill(0);
    value[i] = dice.Evaluate(t, &g[i]);
    Require(std::abs(dice.Evaluate(t) - value[i]) < 1e-14, "Dice value paths differ");
  }
  double difference = 0;
  for (unsigned int i = 0; i < g[0].Size(); ++i) difference = std::max(difference, std::abs(g[0][i] - g[1][i]));
  Require(std::abs(value[0] - value[1]) < 1e-14 && difference < 1e-12, "Dice depends on the thread count");
  const itk::OptimizerParameters<double> p = t->GetParameters();
  const double error = GradientError(p, g[0], [&](const auto & q) { t->SetParametersByValue(q); return dice.Evaluate(t); }, 1e-5);
  t->SetParametersByValue(p);
  std::cout << "Dice " << name << " value " << value[0] << " samples " << dice.Samples() << " gradient error " << error << '\n';
  Require(value[0] > .05 && error < 1e-3, "Dice gradient (" + name + ")");
}

void DiceValues()
{
  const auto fixed = Map(28, false);
  auto t = itk::TranslationTransform<double, 3>::New();
  mplus::SoftDiceSettings s; s.weight = 1; s.sampling = 1;
  mplus::SoftDiceMetric dice; dice.Initialize(fixed, fixed, t, s);
  std::map<short, double> score;
  Require(std::abs(dice.Evaluate(t, nullptr, &score)) < 1e-6 && score.size() == 2, "identical labels must score 1");
  double last = 0;
  for (double shift : { 1., 3., 6., 12., 200. })
  {
    itk::Vector<double, 3> v; v.Fill(0); v[0] = shift; t->SetOffset(v);
    const double value = dice.Evaluate(t);
    Require(value > last, "Dice loss must grow with displacement and out of view");
    last = value;
  }
  Require(std::abs(last - 1) < 1e-12, "no overlap must give the full loss");
  // 20 % of the band against all of it; label 2 has only about 65 voxels, so allow its noise.
  t->SetIdentity(); auto moving = Map(28, true);
  dice.Initialize(fixed, moving, t, s); const double all = dice.Evaluate(t);
  s.sampling = .2; dice.Initialize(fixed, moving, t, s); const double some = dice.Evaluate(t);
  std::cout << "Dice loss full/sampled " << all << ' ' << some << '\n';
  Require(std::abs(all - some) < .1 * all, "sampled Dice is biased");
  s.labelWeights = { { 1, 0 }, { 2, 0 } };
  Rejects([&] { dice.Initialize(fixed, moving, t, s); }, "all-zero label weights");
}

void DiceRegistration()
{
  const auto image = phantom::Sample<Image>(28, 2, [](auto p) { return p; }, phantom::Intensity);
  mplus::Stage stage; stage.kind = mplus::TransformKind::Rigid; stage.name = "dice";
  stage.metric.mi = { 0, 0, .1 }; stage.metric.dice.weight = 1; stage.metric.threads = 2;
  stage.levels = { { 2, 0 }, { 1, 0 } }; stage.linear.iterations = 100;
  mplus::Registration<Image> registration;
  registration.SetFixedImage(image); registration.SetMovingImage(image); registration.AddStage(stage);
  Rejects([&] { registration.Run(); }, "Dice without labels");
  registration.SetFixedLabels(Map(28, true)); registration.SetMovingLabels(Map(28, false));
  const auto result = registration.Run();
  double error = 0;
  for (double x : { -8., 8. }) for (double y : { -6., 6. })
  {
    phantom::Point p; p[0] = x; p[1] = y; p[2] = 2;
    error = std::max(error, result.transform->TransformPoint(p).EuclideanDistanceTo(Shift(p)));
  }
  std::cout << "Dice-only rigid recovery error " << error << " mm from 3.9 mm\n";
  Require(error < .6, "Dice-only registration");
}

void Folding()
{
  auto direction = Image::DirectionType(); direction.SetIdentity();
  for (int reflected = 0; reflected < 2; ++reflected)
  {
    if (reflected) { direction[0][0] = 0; direction[0][1] = 1; direction[1][0] = 1; direction[1][1] = 0; } // det -1
    const auto image = phantom::Allocate<Image>(24, 2, direction); image->FillBuffer(0);
    const auto t = Spline(image, 13);
    mplus::RegularizationSettings s; s.folding = 4; s.foldingJacobian = .4; s.sampleSpacingMM = 4;
    mplus::BSplineRegularizer r; r.SetThreads(1); r.Initialize(t, image, s);
    const itk::OptimizerParameters<double> p = t->GetParameters();
    itk::Array<double> g(p.Size()); g.Fill(0);
    const double value = r.Evaluate(p, &g);
    // Reference from the independent analytic Jacobian.
    double expected = 0; std::size_t n = 0, folded = 0;
    for (const auto & x : mplus::PhysicalSamples(image, 4))
    {
      const double j = vnl_det(mplus::SpatialJacobian(t.GetPointer(), x).GetVnlMatrix());
      expected += j < .4 ? std::pow((.4 - j) / .4, 2) : 0; folded += j <= 0; ++n;
    }
    expected *= 4. / n;
    const double error = GradientError(p, g, [&](const auto & q) { return r.Evaluate(q); }, 1e-5);
    std::cout << "folding value " << value << " reference " << expected << " folded samples " << folded << '/' << n
              << " gradient error " << error << '\n';
    Require(folded > 0 && std::abs(value - expected) < 1e-9 * expected && error < 1e-3, "folding value or gradient");
    mplus::BSplineRegularizer threaded; threaded.SetThreads(3); threaded.Initialize(t, image, s);
    itk::Array<double> h(p.Size()); h.Fill(0);
    Require(std::abs(threaded.Evaluate(p, &h) - value) < 1e-10 * value, "folding thread invariance");
    // Bending keeps its fast path and the terms add.
    auto both = s; both.bending = 2; auto bend = both; bend.folding = 0;
    mplus::BSplineRegularizer a, b; a.Initialize(t, image, both); b.Initialize(t, image, bend);
    Require(a.UsesBendingMatrix() == b.UsesBendingMatrix() &&
            std::abs(a.Evaluate(p) - b.Evaluate(p) - value) < 1e-9 * a.Evaluate(p), "bending and folding must add");
    auto q = p; q.Fill(0); g.Fill(0);
    Require(r.Evaluate(q, &g) == 0 && g.two_norm() == 0, "identity must not be penalised");
  }
}

void Options()
{
  auto c = mplus::ParseConfig(mplus::Json::parse(R"({"inputs":{"fixed":"f","moving":"m","fixed_labels":"a","moving_labels":"b"},
    "stages":[{"transform":"bspline","metric":{"dice":{"weight":2,"sampling":0.4,"smoothing_mm":3,"margin_mm":9,"label_weights":{"1":1,"2":0.5}}},
    "regularization":{"bending":1,"folding":5,"folding_jacobian":0.25}}]})"));
  mplus::ResolveConfig(c);
  const auto json = mplus::ConfigJson(c);
  const auto s = mplus::ParseConfig(json).stages[0];
  Require(s.metric.dice.weight == 2 && s.metric.dice.sampling == .4 && s.metric.dice.smoothingMM == 3 && s.metric.dice.marginMM == 9 &&
          s.metric.dice.labelWeights.at(2) == .5 && s.regularization.folding == 5 && s.regularization.foldingJacobian == .25, "options lost in JSON");
  Require(mplus::ConfigJson(mplus::ParseConfig(json)) == json, "JSON round trip");
  for (const char * bad : { R"({"transform":"bspline","metric":{"dice":{"weight":-1}}})", R"({"transform":"bspline","metric":{"dice":{"sampling":0}}})",
         R"({"transform":"bspline","metric":{"dice":{"label_weights":{"x":1}}}})", R"({"transform":"bspline","regularization":{"folding":1,"folding_jacobian":1}})",
         R"({"transform":"svf","regularization":{"folding":1}})" })
    Rejects([&] { mplus::ParseConfig(mplus::Json::parse(std::string(R"({"stages":[)") + bad + "]}")); }, bad);
}
}

int main()
{
  try
  {
    DiceValues();
    auto rigid = itk::VersorRigid3DTransform<double>::New(); rigid->SetIdentity();
    auto p = rigid->GetParameters(); p[0] = .03; p[4] = .7; rigid->SetParameters(p);
    DiceGradient(rigid, "rigid");
    DiceGradient(rigid, "rigid, truncated label", 14);
    DiceGradient(Spline(phantom::Allocate<Image>(28, 2, [] { Image::DirectionType d; d.SetIdentity(); return d; }()), 1), "bspline");
    DiceRegistration(); Folding(); Options();
  }
  catch (const std::exception & e) { std::cerr << "FAILED: " << e.what() << '\n'; return 1; }
  std::cout << "soft Dice and folding PASS\n";
  return 0;
}
