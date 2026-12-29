#pragma once

// Versioned JSON configuration for mplus::Registration (schema "mplus.config", version 1).
//
// Resolution order: built-in defaults -> preset stages -> config file -> command-line overrides.
// Unknown keys are rejected. Reserved extension keys are accepted by the schema but rejected with
// the milestone that implements them, so configs stay forward compatible without silent no-ops.

#include "mplus/PairRegistration.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace mplus
{

using Json = nlohmann::ordered_json;

constexpr int kConfigVersion = 1;
constexpr const char * kConfigSchema = "mplus.config";

struct ConfigError : std::runtime_error
{
  using std::runtime_error::runtime_error;
};

struct Inputs
{
  std::string fixed, moving, fixedLabels, movingLabels, initialTransform;
  std::string initialLandmarks; // "fx fy fz mx my mz" per line, physical mm
};

struct Outputs
{
  std::string image, transform, labels, displacement;
  std::string backwardTransform,inverseTransform,jacobian,backwardJacobian,inverseDisplacement,roundTripFixed,roundTripMoving;
  std::string velocity,backwardVelocity,inverseJacobian,backwardDisplacement;
};

struct Config
{
  std::string preset = "similarity+bspline";
  std::string backend = "cpu";
  cuda::Options gpu;
  PairSettings registration;
  Json defaults=Json::object();
  Json calibration={{"budget_seconds",60},{"memory_limit_mb",0},{"maximum_candidates",2},{"maximum_refinements",1},
    {"consider_optimizers",false},{"consider_balancing",false},{"consider_sampling",false},{"consider_stopping",false},{"profile","expert"},{"automatic",false}};
  Inputs inputs;
  Outputs outputs;
  unsigned int threads = 4;
  unsigned int seed = 42;
  std::vector<Stage> stages;
};

inline const std::vector<std::string> & PresetNames()
{
  static const std::vector<std::string> names{ "rigid", "similarity", "affine", "bspline", "similarity+bspline",
                                               "affine+bspline", "svf", "similarity+svf", "affine+svf" };
  return names;
}

namespace detail
{

// Reserved for later milestones; present in the schema so configs can be validated today.
inline const char * ReservedKey(const std::string & key)
{
  static const std::map<std::string, const char *> reserved{
    { "fixed_mask", "fixed image masks (milestone 07 sampling)" },
    { "moving_mask", "moving image masks (milestone 07 sampling)" },
    { "spatial_weight", "spatial metric weighting (milestone 09)" },
  };
  const auto it = reserved.find(key);
  return it == reserved.end() ? nullptr : it->second;
}

// Reads keys from a JSON object and rejects anything not read.
class Object
{
public:
  Object(const Json & json, std::string path)
    : m_Json(json)
    , m_Path(std::move(path))
  {
    if (!json.is_object())
      throw ConfigError(m_Path + ": expected an object");
  }

  bool Has(const char * key) const { return m_Json.contains(key) && !m_Json.at(key).is_null(); }

  void Mark(const char * key) { m_Used.insert(key); }

  const Json & At(const char * key)
  {
    m_Used.insert(key);
    return m_Json.at(key);
  }

  template <typename T>
  void Get(const char * key, T & value)
  {
    m_Used.insert(key);
    if (!Has(key))
      return;
    try
    {
      value = m_Json.at(key).get<T>();
    }
    catch (const nlohmann::json::exception &)
    {
      throw ConfigError(Path(key) + ": invalid value " + m_Json.at(key).dump());
    }
  }

  std::string Path(const std::string & key) const { return m_Path + "." + key; }

  void Finish() const
  {
    for (const auto & item : m_Json.items())
    {
      if (m_Used.count(item.key()))
        continue;
      if (const char * what = ReservedKey(item.key()))
        throw ConfigError(Path(item.key()) + ": reserved for " + what + ", not implemented yet");
      throw ConfigError(Path(item.key()) + ": unknown key");
    }
  }

private:
  const Json & m_Json;
  std::string m_Path;
  std::set<std::string> m_Used;
};

template <typename T>
T OneOf(const std::string & path, const std::string & value, const std::vector<std::pair<std::string, T>> & options)
{
  std::string names;
  for (const auto & [name, v] : options)
  {
    if (name == value)
      return v;
    names += (names.empty() ? "" : ", ") + name;
  }
  throw ConfigError(path + ": '" + value + "' is not one of " + names);
}

inline const std::vector<std::pair<std::string, TransformKind>> & TransformNames()
{
  static const auto v=[](){std::vector<std::pair<std::string,TransformKind>> result;for(auto type:TransformCapabilities())result.push_back({ToString(type),type});return result;}();
  return v;
}

inline const std::vector<std::pair<std::string, Initializer>> & InitializerNames()
{
  static const std::vector<std::pair<std::string, Initializer>> v{ { "moments", Initializer::Moments },
                                                                   { "geometry", Initializer::Geometry },
                                                                   { "identity", Initializer::Identity } };
  return v;
}

inline const std::vector<std::pair<std::string, BSplineInit>> & BSplineInitNames()
{
  static const std::vector<std::pair<std::string, BSplineInit>> v{ { "residual", BSplineInit::Residual },
                                                                   { "refine", BSplineInit::Refine },
                                                                   { "approximate", BSplineInit::Approximate } };
  return v;
}

inline const std::vector<std::pair<std::string, LinearOptimizer>> & LinearOptimizerNames()
{
  static const auto v=[](){std::vector<std::pair<std::string,LinearOptimizer>> result;for(const auto & x:OptimizerCapabilities())if(x.linear)result.push_back({x.name,x.linearType});return result;}();
  return v;
}

inline const std::vector<std::pair<std::string, ParameterScales>> & ScalesNames()
{
  static const std::vector<std::pair<std::string, ParameterScales>> v{
    { "legacy", ParameterScales::Legacy }, { "physical_shift", ParameterScales::PhysicalShift }
  };
  return v;
}

inline const std::vector<std::pair<std::string, MetricSettings::Sampler>> & SamplerNames()
{
  static const std::vector<std::pair<std::string, MetricSettings::Sampler>> v{
    { "random", MetricSettings::Sampler::Random },
    { "stratified", MetricSettings::Sampler::Stratified },
    { "gradient", MetricSettings::Sampler::Gradient }, {"anatomical",MetricSettings::Sampler::Anatomical}
  };
  return v;
}

template <typename T>
std::string NameOf(T value, const std::vector<std::pair<std::string, T>> & options)
{
  for (const auto & [name, v] : options)
    if (v == value)
      return name;
  return "unknown";
}

inline void RequireFraction(const std::string & path, double value)
{
  if (!(value >= 0.0 && value <= 1.0))
    throw ConfigError(path + ": sampling fraction must be in [0, 1]");
}

// One public weight determines both the scalar value and derivative.
inline void ReadTerm(Object & parent, const char * key, MetricTerm & term)
{
  if (!parent.Has(key))
  {
    parent.Mark(key);
    return;
  }
  Object o(parent.At(key), parent.Path(key));
  o.Get("weight", term.weight);
  term.derivative = term.weight;

  o.Get("sampling", term.sampling);
  o.Finish();
  RequireFraction(o.Path("sampling"), term.sampling);
  // These metrics evaluate their whole fixed region; do not let the option look effective.
  const std::string name(key);
  if ((name == "ngf" || name == "nc" || name == "gd") && (term.weight != 0.0 || term.derivative != 0.0) &&
      o.Has("sampling") && term.sampling < 1.0)
    std::cerr << "mplus: warning: " << o.Path("sampling") << " is ignored; " << name << " uses every voxel\n";
}

inline Json TermJson(const MetricTerm & t)
{
  return Json{ { "weight", t.weight }, { "sampling", t.sampling } };
}

inline void ReadMetric(Object & parent, MetricSettings & m)
{
  parent.Mark("metric");
  if (!parent.Has("metric"))
    return;
  Object o(parent.At("metric"), parent.Path("metric"));
  // Terms not listed keep their stage defaults; list a term with weight 0 to disable it.
  ReadTerm(o, "mi", m.mi);
  ReadTerm(o, "ngf", m.ngf);
  ReadTerm(o, "mse", m.mse);
  ReadTerm(o, "gd", m.gd);
  ReadTerm(o, "nc", m.nc);
  ReadTerm(o, "nmi", m.nmi);
  for(const auto & capability:MetricCapabilities())
  {
    if(!capability.physical)continue;const char * kind=capability.name.c_str();
    if(!o.Has(kind)){o.Mark(kind);continue;}const auto keys=MetricOptionKeys(kind);for(const auto & item:o.At(kind).items())if(std::find(keys.begin(),keys.end(),item.key())==keys.end())throw ConfigError(o.Path(kind)+"."+item.key()+": unsupported option for this metric");Object term(o.At(kind),o.Path(kind));PhysicalMetricSettings s;s.kind=kind;if(s.kind=="ants_nc"||s.kind=="joint_histogram_mi")s.sampling=.2;
    term.Get("weight",s.weight);s.derivative=s.weight;term.Get("sampling",s.sampling);
    term.Get("delta",s.delta);term.Get("epsilon",s.epsilon);term.Get("radius_mm",s.radiusMM);term.Get("step_mm",s.stepMM);term.Get("descriptor_mm",s.descriptorMM);term.Get("outside_penalty",s.outside);term.Get("radius_voxels",s.neighborhoodRadius);term.Get("histogram_bins",s.histogramBins);
    for(const auto & key:{"fixed_points_mm","moving_points_mm"})if(term.Has(key)){const auto & points=term.At(key);if(!points.is_array())throw ConfigError(term.Path(key)+": expected point array");auto & set=std::string(key)=="fixed_points_mm"?s.fixedPoints:s.movingPoints;for(const auto & p:points){if(!p.is_array()||p.size()!=3)throw ConfigError(term.Path(key)+": expected Nx3");itk::Point<double,3> point;for(int a=0;a<3;++a)point[a]=p[a].get<double>();set.push_back(point);}}
    term.Mark("fixed_points_mm");term.Mark("moving_points_mm");term.Finish();s.Validate();m.physical.erase(std::remove_if(m.physical.begin(),m.physical.end(),[&](const auto & old){return old.kind==s.kind;}),m.physical.end());m.physical.push_back(s);
  }

  if (o.Has("dice"))
  {
    Object d(o.At("dice"), o.Path("dice"));
    d.Get("weight", m.dice.weight);
    d.Get("sampling", m.dice.sampling);
    d.Get("smoothing_mm", m.dice.smoothingMM);
    d.Get("margin_mm", m.dice.marginMM);
    if (d.Has("label_weights"))
    {
      const auto & weights = d.At("label_weights");
      if (!weights.is_object())
        throw ConfigError(d.Path("label_weights") + ": expected object");
      for (const auto & item : weights.items())
      {
        std::size_t used = 0;
        int label = 0;
        try { label = std::stoi(item.key(), &used); }
        catch (const std::exception &) { used = 0; }
        if (used == 0 || used != item.key().size() || label < -32768 || label > 32767 || !item.value().is_number())
          throw ConfigError(d.Path("label_weights") + "." + item.key() + ": expected int16 label and number");
        m.dice.labelWeights[static_cast<short>(label)] = item.value().get<double>();
      }
    }
    else
      d.Mark("label_weights");
    d.Finish();
    try { m.dice.Validate(); }
    catch (const std::invalid_argument & e) { throw ConfigError(o.Path("dice") + ": " + e.what()); }
  }
  else
    o.Mark("dice");

  if (o.Has("label"))
  {
    Object l(o.At("label"), o.Path("label"));
    LabelSettings & s = m.label;
    l.Get("weight", s.kappa);
    s.kappaDerivative = s.kappa;

    l.Get("sampling", s.sampling);
    l.Get("distance_max_mm", s.distanceMax);
    l.Get("narrow_band", s.narrowBand);
    l.Get("band_width_mm", s.bandWidth);
    l.Get("huber", s.huber);
    l.Get("huber_delta", s.huberDelta);
    if (l.Has("label_weights"))
    {
      Object w(l.At("label_weights"), l.Path("label_weights"));
      for (const auto & item : l.At("label_weights").items())
      {
        double value = 0.0;
        w.Get(item.key().c_str(), value);
        try
        {
          s.kappaWeights[static_cast<short>(std::stoi(item.key()))] = value;
        }
        catch (const std::exception &)
        {
          throw ConfigError(w.Path(item.key()) + ": label keys must be integers");
        }
      }
      w.Finish();
    }
    l.Finish();
  }
  else
    o.Mark("label");
  std::string sampler = NameOf(m.sampler, SamplerNames());
  o.Get("sampler", sampler);
  m.sampler = OneOf(o.Path("sampler"), sampler, SamplerNames());
  o.Get("sampler_gradient_fraction", m.samplerGradientFraction);o.Get("sampler_boundary_fraction",m.samplerBoundaryFraction);o.Get("sampler_residual_fraction",m.samplerResidualFraction);if(o.Has("sampler_memory_limit_bytes")){const auto & budget=o.At("sampler_memory_limit_bytes");if(!budget.is_number_integer()||(!budget.is_number_unsigned()&&budget.get<std::int64_t>()<0)||budget.get<std::uint64_t>()<16384||budget.get<std::uint64_t>()>std::numeric_limits<std::size_t>::max())throw ConfigError(o.Path("sampler_memory_limit_bytes")+": expected integer bytes >= 16384");}o.Get("sampler_memory_limit_bytes",m.samplerMemoryLimit);
  RequireFraction(o.Path("sampler_gradient_fraction"), m.samplerGradientFraction);
  o.Get("minimum_samples", m.minimumSamples);
  o.Get("mi_bins", m.miBins);
  std::string mattes = m.mattesV4 ? "v4" : "legacy";
  o.Get("mi_implementation", mattes);
  if (mattes != "legacy" && mattes != "v4")
    throw ConfigError(o.Path("mi_implementation") + ": expected 'legacy' or 'v4'");
  m.mattesV4 = mattes == "v4";
  o.Get("nmi_bins", m.nmiBins);
  o.Get("explicit_pdf_derivatives", m.explicitPDFDerivatives);
  o.Get("fixed_eta", m.fixedEta);
  o.Get("moving_eta", m.movingEta);
  std::string etaEstimator = m.uniformForegroundEta ? "foreground" : "legacy";
  o.Get("ngf_eta_estimator", etaEstimator);
  if (etaEstimator != "legacy" && etaEstimator != "foreground")
    throw ConfigError(o.Path("ngf_eta_estimator") + ": expected 'legacy' or 'foreground'");
  m.uniformForegroundEta = etaEstimator == "foreground";
  o.Get("ngf_spacing_mm", m.ngfSpacing);
  o.Get("ngf_precompute", m.ngfPrecompute);
  o.Get("ngf_reference_adjoint", m.ngfReferenceAdjoint);
  o.Get("ngf_bspline_cache", m.ngfBSplineGridCache);
  o.Get("normalize_mse", m.normalizeMSE);
  o.Get("normalize_gd", m.normalizeGD);
  if(o.Has("derivative_mode")){const auto & mode=o.At("derivative_mode");if(!mode.is_string())throw ConfigError("derivative_mode requires a descriptive name; numeric modes removed");try{m.SetDerivativeComposition(ParseDerivativeComposition(mode.get<std::string>()));}catch(const std::invalid_argument & e){throw ConfigError(e.what());}}
  o.Get("backends",m.backends);
  o.Get("diagnostics",m.diagnostics);
  std::string spatial=m.consistentSpatialDerivatives?"consistent":"legacy";o.Get("spatial_derivatives",spatial);if(spatial!="consistent"&&spatial!="legacy")throw ConfigError("spatial_derivatives: expected consistent or legacy");m.consistentSpatialDerivatives=spatial=="consistent";
  if(o.Has("balancing")){Object balance(o.At("balancing"),o.Path("balancing"));balance.Get("enabled",m.balancing.enabled);balance.Get("minimum_factor",m.balancing.minimumFactor);balance.Get("maximum_factor",m.balancing.maximumFactor);balance.Get("norm_floor",m.balancing.normFloor);balance.Finish();m.balancing.Validate();}
  o.Mark("balancing");o.Mark("derivative_mode");
  o.Get("overlap_padding_voxels", m.overlapPaddingVoxels);
  o.Get("overlap_padding_mm", m.overlapPaddingMM);
  o.Finish();
  if (m.ngfSpacing.size() != 3)
    throw ConfigError(o.Path("ngf_spacing_mm") + ": expected 3 values");
  if (m.miBins < 2 || m.nmiBins < 2)
    throw ConfigError(o.Path("mi_bins") + ": histogram bins must be >= 2");
}

inline Json MetricJson(const MetricSettings & m)
{
  Json label{ { "weight", m.label.kappa },

              { "sampling", m.label.sampling },
              { "distance_max_mm", m.label.distanceMax },
              { "narrow_band", m.label.narrowBand },
              { "band_width_mm", m.label.bandWidth },
              { "huber", m.label.huber },
              { "huber_delta", m.label.huberDelta } };
  if (!m.label.kappaWeights.empty())
  {
    Json w = Json::object();
    for (const auto & [k, v] : m.label.kappaWeights)
      w[std::to_string(k)] = v;
    label["label_weights"] = w;
  }
  Json result{ { "mi", TermJson(m.mi) },
               { "ngf", TermJson(m.ngf) },
               { "mse", TermJson(m.mse) },
               { "gd", TermJson(m.gd) },
               { "nc", TermJson(m.nc) },
               { "nmi", TermJson(m.nmi) },
               { "label", label },
               { "sampler", NameOf(m.sampler, SamplerNames()) },
               { "sampler_gradient_fraction", m.samplerGradientFraction },{"sampler_boundary_fraction",m.samplerBoundaryFraction},{"sampler_residual_fraction",m.samplerResidualFraction},{"sampler_memory_limit_bytes",m.samplerMemoryLimit},
               { "minimum_samples", m.minimumSamples },
               { "mi_bins", m.miBins },
               { "mi_implementation", m.mattesV4 ? "v4" : "legacy" },
               { "nmi_bins", m.nmiBins },
               { "explicit_pdf_derivatives", m.explicitPDFDerivatives },
               { "fixed_eta", m.fixedEta },
               { "moving_eta", m.movingEta },
               { "ngf_eta_estimator", m.uniformForegroundEta ? "foreground" : "legacy" },
               { "ngf_spacing_mm", m.ngfSpacing },
               { "ngf_precompute", m.ngfPrecompute },
               { "ngf_reference_adjoint", m.ngfReferenceAdjoint },
               { "ngf_bspline_cache", m.ngfBSplineGridCache },
               { "normalize_mse", m.normalizeMSE },
               { "normalize_gd", m.normalizeGD },
               { "derivative_mode", Name(m.GetDerivativeComposition()) },
               {"spatial_derivatives",m.consistentSpatialDerivatives?"consistent":"legacy"},
               {"balancing",{{"enabled",m.balancing.enabled},{"minimum_factor",m.balancing.minimumFactor},{"maximum_factor",m.balancing.maximumFactor},{"norm_floor",m.balancing.normFloor}}},
               { "backends", m.backends }, { "diagnostics", m.diagnostics },
               { "overlap_padding_voxels", m.overlapPaddingVoxels },
               { "overlap_padding_mm", m.overlapPaddingMM } };
  Json diceLabels = Json::object();
  for (const auto & [k, v] : m.dice.labelWeights)
    diceLabels[std::to_string(k)] = v;
  result["dice"] = { { "weight", m.dice.weight }, { "sampling", m.dice.sampling }, { "smoothing_mm", m.dice.smoothingMM },
                     { "margin_mm", m.dice.marginMM }, { "label_weights", diceLabels } };
  for(const auto & s:m.physical){Json f=Json::array(),m=Json::array();for(const auto & p:s.fixedPoints)f.push_back({p[0],p[1],p[2]});for(const auto & p:s.movingPoints)m.push_back({p[0],p[1],p[2]});Json all={{"weight",s.weight},{"sampling",s.sampling},{"delta",s.delta},{"epsilon",s.epsilon},{"radius_mm",s.radiusMM},{"step_mm",s.stepMM},{"descriptor_mm",s.descriptorMM},{"outside_penalty",s.outside},{"radius_voxels",s.neighborhoodRadius},{"histogram_bins",s.histogramBins},{"fixed_points_mm",f},{"moving_points_mm",m}};result[s.kind]=Json::object();for(const auto & key:MetricOptionKeys(s.kind))result[s.kind][key]=all.at(key);}
  return result;
}

inline void ReadOptimizer(Object & parent, Stage & s)
{
  const bool bspline = (s.kind == TransformKind::BSpline || s.kind == TransformKind::SVF);
  parent.Mark("optimizer");
  if (!parent.Has("optimizer"))
    return;
  Object o(parent.At("optimizer"), parent.Path("optimizer"));
  std::string type = bspline ? (s.bspline.type==NonrigidOptimizer::LBFGSB?"lbfgsb":s.bspline.type==NonrigidOptimizer::LBFGS?"lbfgs":"rsgd") : NameOf(s.linear.type, LinearOptimizerNames());
  o.Get("type", type);
  if(bspline&&type!="lbfgsb"&&type!="lbfgs"&&type!="rsgd")throw ConfigError(o.Path("type")+": expected lbfgsb, lbfgs or rsgd for nonrigid transform");
  if (bspline)
  {
    BSplineSettings & b = s.bspline;
    b.type=NonrigidOptimizerFromName(type);
    o.Get("iterations", b.iterations);
    o.Get("evaluations", b.evaluations);
    o.Get("corrections", b.corrections);
    o.Get("cost_convergence_factor", b.costFunctionConvergenceFactor);
    o.Get("projected_gradient_tolerance", b.projectedGradientTolerance);
    if (o.Has("bounds_mm"))
    {
      const Json & v = o.At("bounds_mm");
      if (!v.is_array() || v.size() != 2 || !v[0].is_number() || !v[1].is_number() || v[0] >= v[1])
        throw ConfigError(o.Path("bounds_mm") + ": expected [lower, upper] with lower < upper");
      b.bound = 2, b.lowerBound = v[0].get<double>(), b.upperBound = v[1].get<double>();
    }
    else
      o.Mark("bounds_mm");
    if(b.type==NonrigidOptimizer::LBFGS){o.Get("line_search_accuracy",b.lineSearchAccuracy);o.Get("default_step_length",b.defaultStepLength);}
    if(b.type==NonrigidOptimizer::RSGD){o.Get("minimum_step",b.minimumStep);o.Get("maximum_step",b.maximumStep);o.Get("relaxation",b.relaxation);}
    if(b.type!=NonrigidOptimizer::LBFGSB&&b.bound)throw ConfigError("nonrigid bounds require lbfgsb");
    if(!(b.lineSearchAccuracy>0&&b.lineSearchAccuracy<1&&b.defaultStepLength>0&&b.minimumStep>0&&b.maximumStep>=b.minimumStep&&b.relaxation>0&&b.relaxation<1))throw ConfigError("invalid native nonrigid optimizer step settings");
  }
  else
  {
    LinearOptimizerSettings & l = s.linear;
    l.type = OneOf(o.Path("type"), type, LinearOptimizerNames());
    if(l.type!=LinearOptimizer::RSGD&&l.type!=LinearOptimizer::LBFGS&&l.type!=LinearOptimizer::ConjugateGradient){
      const auto count=[&](const Json & value,const std::string & path){if(!(value.is_number_integer()||value.is_number_unsigned())||value.get<double>()<0||value.get<double>()>std::numeric_limits<unsigned>::max())throw ConfigError(path+": expected a nonnegative integer in range");};
      for(const auto * key:{"iterations","line_iterations","minimum_iterations","perturbations","maximum_grid_evaluations"})if(o.Has(key))count(o.At(key),o.Path(key));
      if(o.Has("steps")){const auto & steps=o.At("steps");if(!steps.is_array())throw ConfigError(o.Path("steps")+": expected an array");for(const auto & value:steps)count(value,o.Path("steps"));}
    }
    const bool lbfgs = l.type != LinearOptimizer::RSGD;
    // lbfgs ignores the legacy translation scale and needs physical-shift scales.
    std::string scales = NameOf(lbfgs ? ParameterScales::PhysicalShift : l.scales, ScalesNames());
    o.Get("scales", scales);
    l.scales = OneOf(o.Path("scales"), scales, ScalesNames());
    if (lbfgs && l.scales != ParameterScales::PhysicalShift)
      throw ConfigError(o.Path("scales") + ": lbfgs requires physical_shift");
    o.Get("iterations", l.iterations);
    if(l.type==LinearOptimizer::RSGD||l.type==LinearOptimizer::LBFGS||l.type==LinearOptimizer::ConjugateGradient||l.type==LinearOptimizer::VersorRigid)
      o.Get("gradient_tolerance", l.gradientTolerance);
    if (l.type==LinearOptimizer::LBFGS)
    {
      o.Get("line_search_accuracy", l.lineSearchAccuracy);
      o.Get("default_step_length", l.defaultStepLength);
      if (!(l.lineSearchAccuracy > 0 && l.lineSearchAccuracy < 1))
        throw ConfigError(o.Path("line_search_accuracy") + ": must be in (0, 1)");
      if (!(l.defaultStepLength > 0))
        throw ConfigError(o.Path("default_step_length") + ": must be > 0");
    }
    else if(l.type==LinearOptimizer::RSGD||l.type==LinearOptimizer::VersorRigid)
    {
      o.Get("minimum_step", l.minimumStep);
      o.Get("maximum_step", l.maximumStep);
      o.Get("relaxation", l.relaxation);
      if (l.scales == ParameterScales::Legacy)
        o.Get("translation_scale", l.translationScale);
      if (!(l.minimumStep > 0 && l.maximumStep >= l.minimumStep))
        throw ConfigError(o.Path("maximum_step") + ": need 0 < minimum_step <= maximum_step");
      if (!(l.relaxation > 0 && l.relaxation < 1))
        throw ConfigError(o.Path("relaxation") + ": must be in (0, 1)");
    }
    else if(l.type==LinearOptimizer::GradientDescent)o.Get("learning_rate",l.learningRate);
    else if(l.type==LinearOptimizer::Amoeba){o.Get("simplex_delta",l.simplexDelta);o.Get("parameter_tolerance",l.parameterTolerance);o.Get("value_tolerance",l.valueTolerance);}
    else if(l.type==LinearOptimizer::Powell||l.type==LinearOptimizer::FRPR){o.Get("line_iterations",l.lineIterations);o.Get("default_step_length",l.defaultStepLength);o.Get("parameter_tolerance",l.parameterTolerance);o.Get("value_tolerance",l.valueTolerance);if(l.type==LinearOptimizer::FRPR)o.Get("method",l.frprMethod);}
    else if(l.type==LinearOptimizer::Evolutionary){o.Get("initial_radius",l.initialRadius);o.Get("growth_factor",l.growthFactor);o.Get("shrink_factor",l.shrinkFactor);o.Get("epsilon",l.evolutionEpsilon);}
    else if(l.type==LinearOptimizer::SPSA){o.Get("a",l.spsaA);o.Get("c",l.spsaC);o.Get("stability",l.spsaStability);o.Get("alpha",l.spsaAlpha);o.Get("gamma",l.spsaGamma);o.Get("tolerance",l.spsaTolerance);o.Get("minimum_iterations",l.spsaMinimumIterations);o.Get("perturbations",l.spsaPerturbations);}
    else if(l.type==LinearOptimizer::Exhaustive){o.Get("steps",l.gridSteps);if(l.gridSteps.empty())l.gridSteps=LinearOptimizerSettings::DefaultGridSteps(s.kind);o.Get("step_length",l.gridStep);o.Get("maximum_grid_evaluations",l.maximumGridEvaluations);}
    l.Validate(s.kind);
  }
  o.Finish();
}

inline Json OptimizerJson(const Stage & s)
{
  if ((s.kind == TransformKind::BSpline || s.kind == TransformKind::SVF))
  {
    const BSplineSettings & b = s.bspline;
    Json j{ { "type", b.type==NonrigidOptimizer::LBFGSB?"lbfgsb":b.type==NonrigidOptimizer::LBFGS?"lbfgs":"rsgd" },
            { "iterations", b.iterations },
            { "evaluations", b.evaluations },
            { "corrections", b.corrections },
            { "cost_convergence_factor", b.costFunctionConvergenceFactor },
            { "projected_gradient_tolerance", b.projectedGradientTolerance } };
    j["bounds_mm"] = b.bound == 2 ? Json{ b.lowerBound, b.upperBound } : Json();
    if(b.type==NonrigidOptimizer::LBFGS){j["line_search_accuracy"]=b.lineSearchAccuracy;j["default_step_length"]=b.defaultStepLength;}
    if(b.type==NonrigidOptimizer::RSGD){j["minimum_step"]=b.minimumStep;j["maximum_step"]=b.maximumStep;j["relaxation"]=b.relaxation;}
    return j;
  }
  const LinearOptimizerSettings & l = s.linear;
  Json j{ { "type", NameOf(l.type, LinearOptimizerNames()) },
          { "scales", NameOf(l.scales, ScalesNames()) },
          { "iterations", l.iterations } };
  if(l.type==LinearOptimizer::RSGD||l.type==LinearOptimizer::LBFGS||l.type==LinearOptimizer::ConjugateGradient||l.type==LinearOptimizer::VersorRigid)j["gradient_tolerance"]=l.gradientTolerance;
  if(l.type==LinearOptimizer::ConjugateGradient)return j;
  if(l.type==LinearOptimizer::GradientDescent){j["learning_rate"]=l.learningRate;return j;}
  if(l.type==LinearOptimizer::Amoeba){j["simplex_delta"]=l.simplexDelta;j["parameter_tolerance"]=l.parameterTolerance;j["value_tolerance"]=l.valueTolerance;return j;}
  if(l.type==LinearOptimizer::Powell||l.type==LinearOptimizer::FRPR){j["line_iterations"]=l.lineIterations;j["default_step_length"]=l.defaultStepLength;j["parameter_tolerance"]=l.parameterTolerance;j["value_tolerance"]=l.valueTolerance;if(l.type==LinearOptimizer::FRPR)j["method"]=l.frprMethod;return j;}
  if(l.type==LinearOptimizer::Evolutionary){j["initial_radius"]=l.initialRadius;j["growth_factor"]=l.growthFactor;j["shrink_factor"]=l.shrinkFactor;j["epsilon"]=l.evolutionEpsilon;return j;}
  if(l.type==LinearOptimizer::SPSA){j["a"]=l.spsaA;j["c"]=l.spsaC;j["stability"]=l.spsaStability;j["alpha"]=l.spsaAlpha;j["gamma"]=l.spsaGamma;j["tolerance"]=l.spsaTolerance;j["minimum_iterations"]=l.spsaMinimumIterations;j["perturbations"]=l.spsaPerturbations;return j;}
  if(l.type==LinearOptimizer::Exhaustive){j["steps"]=l.gridSteps;j["step_length"]=l.gridStep;j["maximum_grid_evaluations"]=l.maximumGridEvaluations;return j;}
  if (l.type == LinearOptimizer::LBFGS)
  {
    j["line_search_accuracy"] = l.lineSearchAccuracy;
    j["default_step_length"] = l.defaultStepLength;
    return j;
  }
  j["minimum_step"] = l.minimumStep;
  j["maximum_step"] = l.maximumStep;
  j["relaxation"] = l.relaxation;
  if (l.scales == ParameterScales::Legacy)
    j["translation_scale"] = l.translationScale;
  return j;
}

} // namespace detail

// Defaults of the simplified CLI: MetricSettings defaults (MI, 10% sampling), a 3-level pyramid
// for linear stages and a 2-level, 50 mm grid for B-spline stages, with bounded iteration budgets.
inline Stage DefaultStage(TransformKind kind)
{
  Stage s;
  s.name = ToString(kind);
  s.kind = kind;
  if(kind==TransformKind::Scale){s.linearHandoff="compose";s.linear.scales=ParameterScales::PhysicalShift;s.initializer=Initializer::Geometry;}
  if ((kind == TransformKind::BSpline || kind == TransformKind::SVF))
  {
    s.levels = { { 2, 0.0 }, { 1, 0.0 } };
    s.bspline.iterations = 200;
    s.bspline.evaluations = 400;
  }
  else
  {
    s.levels = { { 4, 2.0 }, { 2, 1.0 }, { 1, 0.0 } };
    s.linear.iterations = 200;
    s.linear.minimumStep = 0.01;
  }
  return s;
}

inline std::vector<Stage> PresetStages(const std::string & preset)
{
  const auto names = PresetNames();
  if (std::find(names.begin(), names.end(), preset) == names.end())
  {
    std::string all;
    for (const auto & n : names)
      all += (all.empty() ? "" : ", ") + n;
    throw ConfigError("preset: '" + preset + "' is not one of " + all);
  }
  std::vector<Stage> stages;
  const auto plus = preset.find('+');
  const std::string first = preset.substr(0, plus);
  stages.push_back(DefaultStage(detail::OneOf("preset", first, detail::TransformNames())));
  if (plus != std::string::npos)
    stages.push_back(DefaultStage(detail::OneOf("preset", preset.substr(plus+1), detail::TransformNames())));
  return stages;
}

inline DeformationQualitySettings ParseQuality(const Json & value,const std::string & path,DeformationQualitySettings s={})
{
  detail::Object q(value,path);
      q.Get("enabled",s.enabled);q.Get("reject",s.reject);q.Get("rollback",s.rollback);q.Get("checkpoint_scope",s.checkpointScope);q.Get("reject_optimizer_failures",s.rejectOptimizerFailures);q.Get("preserve_roi_quality",s.preserveROIQuality);q.Get("continue_after_rejection",s.continueAfterRejection);q.Get("roi_quality_tolerance",s.roiQualityTolerance);q.Get("spacing_mm",s.spacingMM);
      if(q.Has("tissues"))
      {
        const auto & entries=q.At("tissues");if(!entries.is_object())throw ConfigError("quality tissues must be an object");s.tissues.clear();
        for(const auto & entry:entries.items())
        {
          std::size_t used=0;int label=0;try{label=std::stoi(entry.key(),&used);}catch(...){throw ConfigError("quality tissue label must be an integer");}
          if(used!=entry.key().size()||label==0||label<std::numeric_limits<short>::min()||label>std::numeric_limits<short>::max())throw ConfigError("quality tissue label outside nonzero short range");
          detail::Object t(entry.value(),q.Path("tissues")+"."+entry.key());auto & c=s.tissues[short(label)];
          t.Get("minimum_dice",c.minimumDice);t.Get("maximum_hd95_mm",c.maximumHD95MM);t.Get("maximum_assd_mm",c.maximumASSDMM);
          t.Get("minimum_volume_ratio",c.minimumVolumeRatio);t.Get("maximum_volume_ratio",c.maximumVolumeRatio);t.Get("maximum_shape_change",c.maximumShapeChange);
          t.Get("minimum_jacobian",c.minimumJacobian);t.Get("maximum_fold_fraction",c.maximumFoldFraction);t.Get("maximum_mean_strain",c.maximumMeanStrain);t.Finish();
        }
      }
      q.Get("jacobian_step_mm",s.jacobianStepMM);q.Get("maximum_fold_fraction",s.maximumFoldFraction);q.Get("minimum_jacobian",s.minimumJacobian);q.Get("maximum_mean_strain",s.maximumMeanStrain);q.Get("minimum_mapped_fraction",s.minimumMappedFraction);
      q.Get("bone_jacobian_floor",s.boneJacobianFloor);q.Get("maximum_bone_compressed_fraction",s.maximumBoneCompressedFraction);
      q.Get("maximum_bone_mean_strain",s.maximumBoneMeanStrain);q.Get("bone_labels",s.boneLabels);q.Finish();s.Validate();
  return s;
}
inline Json QualityJson(const DeformationQualitySettings & s);

inline Stage ParseStage(const Json & json, const std::string & path,const DeformationQualitySettings & inheritedQuality={})
{
  detail::Object o(json, path);
  std::string transform;
  o.Get("transform", transform);
  if (transform.empty())
    throw ConfigError(path + ".transform: required");
  Stage s = DefaultStage(detail::OneOf(o.Path("transform"), transform, detail::TransformNames()));
  o.Get("name", s.name);
  o.Get("method",s.method);
  o.Get("required_rois",s.requiredROIs);
  if(o.Has("quality"))s.qualityOverride=ParseQuality(o.At("quality"),o.Path("quality"),inheritedQuality);
  if(o.Has("recovery")){
    detail::Object policy(o.At("recovery"),o.Path("recovery"));
    if(policy.Has("retries")){const auto & list=policy.At("retries");if(!list.is_array()||list.size()>4)throw ConfigError("recovery.retries must be an array with at most four alternatives");
      for(const auto & entry:list){detail::Object v(entry,"recovery.retries[]");RetrySettings retry;
        v.Get("sampling",retry.sampling);v.Get("step_scale",retry.stepScale);v.Get("grid_spacing_mm",retry.gridSpacingMM);v.Get("bending",retry.bending);v.Get("rigidity",retry.rigidity);v.Get("optimizer",retry.optimizer);v.Finish();retry.Validate();s.retries.push_back(retry);}}
    policy.Finish();
  }
  if(s.method=="roi_surface"){
    s.bspline.gridSpacingMM=30;s.bspline.borderKnots=1;s.bspline.geometry=BSplineGridGeometry::ExactSpacing;
    s.bsplineInit=BSplineInit::Approximate;s.levels={{1,0}};
    if(o.Has("grid")){
      if(s.kind!=TransformKind::BSpline)throw ConfigError("roi_surface grid only applies to B-spline output");
      detail::Object g(o.At("grid"),o.Path("grid"));
      if(g.Has("border_knots")){const auto & value=g.At("border_knots");if(!(value.is_number_integer()||value.is_number_unsigned())||value.get<double>()<0||value.get<double>()>8)throw ConfigError(g.Path("border_knots")+": expected integer in 0..8");}
      g.Get("spacing_mm",s.bspline.gridSpacingMM);g.Get("border_knots",s.bspline.borderKnots);g.Get("margin_mm",s.bspline.marginMM);
      std::string geometry="exact_spacing";g.Get("geometry",geometry);if(geometry!="legacy"&&geometry!="exact_spacing")throw ConfigError("roi_surface grid.geometry must be legacy or exact_spacing");
      s.bspline.geometry=geometry=="legacy"?BSplineGridGeometry::Legacy:BSplineGridGeometry::ExactSpacing;g.Finish();
    }
    auto & v=s.roiSurface;
    if(o.Has("roi_surface")){
      detail::Object r(o.At("roi_surface"),o.Path("roi_surface"));
      for(const auto * key:{"points_per_label","iterations","fit_iterations","anchor_grid"})if(r.Has(key)){
        const auto & value=r.At(key);if(!(value.is_number_integer()||value.is_number_unsigned())||value.get<double>()<0||value.get<double>()>10000)throw ConfigError(r.Path(key)+": expected bounded nonnegative integer");
      }
      r.Get("on_missing",v.onMissing);r.Get("points_per_label",v.pointsPerLabel);r.Get("iterations",v.iterations);r.Get("fit_iterations",v.fitIterations);r.Get("anchor_grid",v.anchorGrid);
      r.Get("maximum_distance_mm",v.maximumDistanceMM);r.Get("maximum_motion_mm",v.maximumMotionMM);r.Get("maximum_rotation_degrees",v.maximumRotationDegrees);
      r.Get("trim_fraction",v.trimFraction);r.Get("motion_tolerance_mm",v.motionToleranceMM);r.Get("fit_damping",v.fitDamping);r.Get("maximum_fit_error_mm",v.maximumFitErrorMM);
      if(r.Has("labels")){
        const auto & ids=r.At("labels");if(!ids.is_array())throw ConfigError(r.Path("labels")+": expected positive int16 ID array");
        for(const auto & id:ids){if(!(id.is_number_integer()||id.is_number_unsigned())||id.get<double>()<1||id.get<double>()>32767)throw ConfigError(r.Path("labels")+": expected positive int16 IDs");v.labels.push_back(id.get<short>());}
      }
      r.Finish();
    }
    if(!std::isfinite(s.bspline.gridSpacingMM)||s.bspline.gridSpacingMM<=0||!std::isfinite(s.bspline.marginMM)||s.bspline.marginMM<0||s.bspline.borderKnots>8)throw ConfigError("roi_surface: positive grid spacing, nonnegative margin and <=8 border knots required");
    try{ValidateOptimizerCompatibility(s);}catch(const std::invalid_argument & e){throw ConfigError(e.what());}
    // Reject irrelevant image metric/optimizer/level/initializer keys rather
    // than silently claiming that they influence this geometric provider.
    o.Finish();return s;
  }
  if(o.Has("resolution")){detail::Object r(o.At("resolution"),o.Path("resolution"));const auto & scales=r.At("scales");if(!scales.is_array())throw ConfigError("resolution.scales must be an array");for(const auto & value:scales){detail::Object v(value,"resolution.scales[]");ObjectiveScale scale;v.Get("shrink",scale.level.shrinkFactor);v.Get("smoothing_mm",scale.level.smoothingSigmaMM);v.Get("weight",scale.weight);v.Finish();s.resolution.scales.push_back(scale);}r.Finish();s.resolution.Validate();}
  o.Get("linear_handoff",s.linearHandoff);
  if(s.linearHandoff=="compose")s.linear.scales=ParameterScales::PhysicalShift;
  if ((s.kind != TransformKind::BSpline && s.kind != TransformKind::SVF))
  {
    std::string initializer = detail::NameOf(s.initializer, detail::InitializerNames());
    o.Get("initializer", initializer);
    s.initializer = detail::OneOf(o.Path("initializer"), initializer, detail::InitializerNames());
  }
  else
  {
    std::string initializer = detail::NameOf(s.bsplineInit, detail::BSplineInitNames());
    o.Get("initializer", initializer);
    s.bsplineInit = detail::OneOf(o.Path("initializer"), initializer, detail::BSplineInitNames());
  }
  if (o.Has("levels"))
  {
    const Json & levels = o.At("levels");
    if (!levels.is_array() || levels.empty())
      throw ConfigError(o.Path("levels") + ": expected a non-empty array");
    s.levels.clear();
    for (std::size_t i = 0; i < levels.size(); ++i)
    {
      detail::Object l(levels[i], o.Path("levels") + "[" + std::to_string(i) + "]");
      Level level;
      l.Get("shrink", level.shrinkFactor);
      l.Get("smoothing_mm", level.smoothingSigmaMM);
      l.Finish();
      if (level.shrinkFactor < 1 || level.smoothingSigmaMM < 0)
        throw ConfigError(l.Path("shrink") + ": need shrink >= 1 and smoothing_mm >= 0");
      s.levels.push_back(level);
    }
  }
  else
    o.Mark("levels");
  if ((s.kind == TransformKind::BSpline || s.kind == TransformKind::SVF) && o.Has("grid"))
  {
    detail::Object g(o.At("grid"), o.Path("grid"));
    g.Get("spacing_mm", s.bspline.gridSpacingMM);
    g.Get("border_knots", s.bspline.borderKnots);
    g.Get("margin_mm", s.bspline.marginMM);
    std::string geometry = "legacy";
    g.Get("geometry", geometry);
    if (geometry != "legacy" && geometry != "exact_spacing")
      throw ConfigError(g.Path("geometry") + ": expected legacy or exact_spacing");
    s.bspline.geometry = geometry == "legacy" ? BSplineGridGeometry::Legacy : BSplineGridGeometry::ExactSpacing;
    g.Finish();
    if (!(s.bspline.gridSpacingMM > 0))
      throw ConfigError(g.Path("spacing_mm") + ": must be positive");
  }
  if (o.Has("regularization"))
  {
    if ((s.kind != TransformKind::BSpline && s.kind != TransformKind::SVF)) throw ConfigError(o.Path("regularization") + ": nonlinear stages only");
    detail::Object r(o.At("regularization"), o.Path("regularization"));
    r.Get("bending", s.regularization.bending);
    r.Get("rigidity", s.regularization.rigidity);
    if (s.kind == TransformKind::BSpline)
    {
      r.Get("folding", s.regularization.folding);
      r.Get("folding_jacobian", s.regularization.foldingJacobian);
    }
    r.Get("sample_spacing_mm", s.regularization.sampleSpacingMM);
    r.Get("weight_image", s.regularization.weightImage);
    r.Get("label_image", s.regularization.labelImage);
    if (r.Has("label_weights"))
    {
      const auto & labels = r.At("label_weights");
      if (!labels.is_object()) throw ConfigError(r.Path("label_weights") + ": expected object");
      for (const auto & item : labels.items())
      {
        std::size_t used=0; int label;
        try { label = std::stoi(item.key(), &used); }
        catch (...) { throw ConfigError("regularization.label_weights: invalid label " + item.key()); }
        if (used != item.key().size() || label < -32768 || label > 32767)
          throw ConfigError("regularization.label_weights: label outside int16 range");
        detail::Object t(item.value(), r.Path("label_weights") + "." + item.key());
        TissuePenalty tissue;
        t.Get("bending", tissue.bending); t.Get("rigidity", tissue.rigidity); t.Finish();
        s.regularization.labelWeights[static_cast<short>(label)] = tissue;
      }
    }
    r.Finish();
    try { s.regularization.Validate(); }
    catch (const std::invalid_argument & e) { throw ConfigError(e.what()); }
  }
  if(s.kind==TransformKind::SVF)
  {
    if(o.Has("svf")){detail::Object v(o.At("svf"),o.Path("svf"));v.Get("squaring_steps",s.svf.squaringSteps);v.Get("padding_mm",s.svf.paddingMM);v.Get("minimum_jacobian",s.svf.minimumJacobian);v.Get("inverse_tolerance_mm",s.svf.inverseToleranceMM);v.Finish();}
    s.svf.Validate();
    if(s.bsplineInit!=BSplineInit::Residual)throw ConfigError("SVF supports residual initializer only");
  }
  if(o.Has("convergence")){detail::Object c(o.At("convergence"),o.Path("convergence"));auto & v=s.convergence;c.Get("enabled",v.enabled);c.Get("early_stop",v.earlyStop);c.Get("minimum_iterations",v.minimumIterations);c.Get("patience",v.patience);c.Get("maximum_records",v.maximumRecords);c.Get("probes",v.probes);c.Get("motion_mm",v.motionMM);
    for(const auto * key:{"window","roi_every","minimum_iterations","patience","maximum_records","probes","recurrence_window","recurrence_minimum_lag"})if(c.Has(key)){const auto & n=c.At(key);if(!(n.is_number_integer()||n.is_number_unsigned())||n.get<double>()<0||n.get<double>()>10000)throw ConfigError("convergence counts must be bounded nonnegative integers");}
    c.Get("recurrence_window",v.recurrenceWindow);c.Get("recurrence_minimum_lag",v.recurrenceMinimumLag);c.Get("recurrence_mm",v.recurrenceMM);c.Get("window",v.window);c.Get("roi_every",v.roiEvery);c.Get("objective_relative",v.objectiveRelative);c.Get("gradient_tolerance",v.gradientTolerance);c.Get("reversal_cosine",v.reversalCosine);c.Get("minimum_seconds",v.minimumSeconds);c.Get("window_seconds",v.windowSeconds);c.Get("dice_tolerance",v.diceTolerance);c.Get("surface_tolerance_mm",v.surfaceToleranceMM);c.Get("rules",v.rules);c.Get("combine",v.combine);c.Get("action",v.action);
    if(c.Has("roi_labels")){const auto & ids=c.At("roi_labels");if(!ids.is_array())throw ConfigError("roi_labels must be positive int16 IDs");for(const auto & id:ids){if(!(id.is_number_integer()||id.is_number_unsigned())||id.get<double>()<1||id.get<double>()>32767)throw ConfigError("roi_labels must be positive int16 IDs");v.roiLabels.push_back(id.get<short>());}}
    c.Finish();v.Validate();}
  detail::ReadMetric(o, s.metric);
  detail::ReadOptimizer(o, s);
  const bool nonrigid=s.kind==TransformKind::BSpline||s.kind==TransformKind::SVF;
  const bool rsgd=nonrigid?s.bspline.type==NonrigidOptimizer::RSGD:s.linear.type==LinearOptimizer::RSGD;
  if(s.metric.GetDerivativeComposition()==DerivativeComposition::NormalizedDirection&&!rsgd)throw ConfigError("normalized_direction is nonconservative and requires rsgd; line-search optimizers require a scalar-objective derivative");
  // Root backend is inherited in ResolveConfig. Validate stage mathematics now,
  // and defer only the root-context requirement for explicit component placement.
  auto validationStage=s;validationStage.metric.cudaHybrid=!s.metric.backends.empty();
  try{ValidateOptimizerCompatibility(validationStage);}catch(const std::invalid_argument & e){throw ConfigError(e.what());}
  o.Get("default_pixel_value", s.defaultPixelValue);
  o.Finish();
  return s;
}

inline Json StageJson(const Stage & s)
{
  Json j{ { "name", s.name }, { "transform", ToString(s.kind) } };
  if(s.requiredROIs)j["required_rois"]=true;
  if(s.qualityOverride)j["quality"]=QualityJson(*s.qualityOverride);
  if(!s.retries.empty()){j["recovery"]["retries"]=Json::array();for(const auto & v:s.retries)j["recovery"]["retries"].push_back({{"sampling",v.sampling},{"step_scale",v.stepScale},{"grid_spacing_mm",v.gridSpacingMM},{"bending",v.bending},{"rigidity",v.rigidity},{"optimizer",v.optimizer}});}
  if(s.method=="roi_surface"){
    j["method"]=s.method;const auto & v=s.roiSurface;
    if(s.kind==TransformKind::BSpline)j["grid"]={{"spacing_mm",s.bspline.gridSpacingMM},{"border_knots",s.bspline.borderKnots},{"margin_mm",s.bspline.marginMM},{"geometry",s.bspline.geometry==BSplineGridGeometry::Legacy?"legacy":"exact_spacing"}};
    j["roi_surface"]={{"labels",v.labels},{"on_missing",v.onMissing},{"points_per_label",v.pointsPerLabel},{"iterations",v.iterations},{"fit_iterations",v.fitIterations},{"anchor_grid",v.anchorGrid},
      {"maximum_distance_mm",v.maximumDistanceMM},{"maximum_motion_mm",v.maximumMotionMM},{"maximum_rotation_degrees",v.maximumRotationDegrees},{"trim_fraction",v.trimFraction},
      {"motion_tolerance_mm",v.motionToleranceMM},{"fit_damping",v.fitDamping},{"maximum_fit_error_mm",v.maximumFitErrorMM}};
    return j;
  }
  if(s.kind!=TransformKind::BSpline&&s.kind!=TransformKind::SVF)j["linear_handoff"]=s.linearHandoff;
  j["initializer"] = (s.kind == TransformKind::BSpline || s.kind == TransformKind::SVF) ? detail::NameOf(s.bsplineInit, detail::BSplineInitNames())
                                                      : detail::NameOf(s.initializer, detail::InitializerNames());
  Json levels = Json::array();
  for (const auto & l : s.levels)
    levels.push_back(Json{ { "shrink", l.shrinkFactor }, { "smoothing_mm", l.smoothingSigmaMM } });
  j["levels"] = levels;
  j["resolution"]=ResolutionJson(s.resolution);
  if ((s.kind == TransformKind::BSpline || s.kind == TransformKind::SVF))
    j["grid"] = Json{ { "spacing_mm", s.bspline.gridSpacingMM },
                      { "border_knots", s.bspline.borderKnots },
                      { "margin_mm", s.bspline.marginMM },
                      { "geometry", s.bspline.geometry == BSplineGridGeometry::Legacy ? "legacy" : "exact_spacing" } };
  if ((s.kind == TransformKind::BSpline || s.kind == TransformKind::SVF))
  {
    const auto & r=s.regularization;
    Json labels=Json::object();
    for (const auto & kv : r.labelWeights)
      labels[std::to_string(kv.first)] = Json{{"bending",kv.second.bending},{"rigidity",kv.second.rigidity}};
    j["regularization"] = Json{{"bending",r.bending},{"rigidity",r.rigidity},
      {"sample_spacing_mm",r.sampleSpacingMM},{"weight_image",r.weightImage},
      {"label_image",r.labelImage},{"label_weights",labels}};
    if (s.kind == TransformKind::BSpline)
    {
      j["regularization"]["folding"] = r.folding;
      j["regularization"]["folding_jacobian"] = r.foldingJacobian;
    }
  }
  if(s.kind==TransformKind::SVF)j["svf"]={{"squaring_steps",s.svf.squaringSteps},{"padding_mm",s.svf.paddingMM},{"minimum_jacobian",s.svf.minimumJacobian},{"inverse_tolerance_mm",s.svf.inverseToleranceMM}};
  const auto & v=s.convergence;j["convergence"]={{"enabled",v.enabled},{"early_stop",v.earlyStop},{"minimum_iterations",v.minimumIterations},{"patience",v.patience},{"maximum_records",v.maximumRecords},{"probes",v.probes},{"motion_mm",v.motionMM},{"window",v.window},{"recurrence_window",v.recurrenceWindow},{"recurrence_minimum_lag",v.recurrenceMinimumLag},{"recurrence_mm",v.recurrenceMM},{"roi_every",v.roiEvery},{"objective_relative",v.objectiveRelative},{"gradient_tolerance",v.gradientTolerance},{"reversal_cosine",v.reversalCosine},{"minimum_seconds",v.minimumSeconds},{"window_seconds",v.windowSeconds},{"dice_tolerance",v.diceTolerance},{"surface_tolerance_mm",v.surfaceToleranceMM},{"rules",v.rules},{"combine",v.combine},{"action",v.action},{"roi_labels",v.roiLabels}};
  j["metric"] = detail::MetricJson(s.metric);
  j["optimizer"] = detail::OptimizerJson(s);
  j["default_pixel_value"] = s.defaultPixelValue;
  return j;
}

// Parses a config document. Stages come from "stages" when present, otherwise from "preset".
inline Json ExpandStageDefaults(const Json & input,const Config & config){
  if(!input.is_object())throw ConfigError("config must be an object");
  Json result=input;const Json defaults=input.value("defaults",config.defaults);
  if(!defaults.is_object())throw ConfigError("defaults must be an object");
  if(defaults.empty())return result;
  const bool preset=!result.contains("stages");
  if(preset){result["stages"]=Json::array();for(const auto & s:PresetStages(input.value("preset",config.preset)))result["stages"].push_back(StageJson(s));}
  for(const char * direction:{"stages","backward_stages"})if(result.contains(direction)&&result[direction].is_array())for(auto & stage:result[direction]){
    if(!stage.is_object())throw ConfigError("stage must be an object");
    if(stage.value("method",std::string("image"))!="image")continue; // declared image-stage defaults
    Json merged=(preset&&std::string(direction)=="stages")?stage:defaults;
    merged.merge_patch((preset&&std::string(direction)=="stages")?defaults:stage);stage=std::move(merged);
  }
  return result;
}
inline Config ParseConfig(const Json & input, Config config = Config{})
{
  const auto json=ExpandStageDefaults(input,config);
  detail::Object o(json, "config");
  if(o.Has("defaults")){config.defaults=o.At("defaults");if(!config.defaults.is_object())throw ConfigError("defaults must be an object");for(const auto & item:config.defaults.items())if(item.key()!="metric"&&item.key()!="convergence"&&item.key()!="regularization"&&item.key()!="resolution"&&item.key()!="optimizer"&&item.key()!="levels")throw ConfigError("unknown global stage default: "+item.key());}
  std::string schema = kConfigSchema;
  int version = kConfigVersion;
  o.Get("schema", schema);
  o.Get("version", version);
  if (schema != kConfigSchema || version != kConfigVersion)
    throw ConfigError("config: unsupported schema '" + schema + "' version " + std::to_string(version) +
                      " (expected '" + kConfigSchema + "' version " + std::to_string(kConfigVersion) + ")");
  if(o.Has("calibration"))
  {
    detail::Object q(o.At("calibration"),o.Path("calibration"));double budget=60,memory=0;unsigned candidates=2,refinements=1;bool optimizers=false,balancing=false,sampling=false,stopping=false;std::string profile="expert";bool automatic=false;q.Get("profile",profile);q.Get("automatic",automatic);if(profile!="expert"&&profile!="fast"&&profile!="balanced"&&profile!="accurate")throw ConfigError("invalid calibration profile");q.Get("consider_optimizers",optimizers);q.Get("consider_balancing",balancing);q.Get("consider_sampling",sampling);q.Get("consider_stopping",stopping);q.Get("budget_seconds",budget);q.Get("memory_limit_mb",memory);q.Get("maximum_candidates",candidates);q.Get("maximum_refinements",refinements);q.Finish();if(!std::isfinite(budget)||budget<=0||!std::isfinite(memory)||memory<0||candidates<1||candidates>3||refinements>1)throw ConfigError("invalid calibration budget/resources/counts");config.calibration={{"budget_seconds",budget},{"memory_limit_mb",memory},{"maximum_candidates",candidates},{"maximum_refinements",refinements},{"consider_optimizers",optimizers},{"consider_balancing",balancing},{"consider_sampling",sampling},{"consider_stopping",stopping},{"profile",profile},{"automatic",automatic}};
  }
  if(o.Has("channels"))
  {
    const auto & entries=o.At("channels");if(!entries.is_array())throw ConfigError("channels must be an array");config.registration.channels.clear();std::set<std::string> names;
    for(const auto & item:entries){detail::Object c(item,"channels[]");ImageChannel channel;c.Get("name",channel.name);c.Get("weight",channel.weight);c.Get("fixed",channel.fixedPath);c.Get("moving",channel.movingPath);c.Get("fixed_mask",channel.fixedMaskPath);c.Get("moving_mask",channel.movingMaskPath);c.Get("spatial_weights",channel.weightsPath);c.Get("backward_weights",channel.backwardWeightsPath);c.Get("fixed_labels",channel.fixedLabelsPath);c.Get("moving_labels",channel.movingLabelsPath);detail::ReadMetric(c,channel.metric);c.Finish();if(channel.name.empty()||!names.insert(channel.name).second||!std::isfinite(channel.weight)||channel.weight<0)throw ConfigError("channel requires unique name and finite nonnegative weight");config.registration.channels.push_back(channel);}
  }
  if(o.Has("registration"))
  {
    detail::Object r(o.At("registration"),o.Path("registration"));
    if(r.Has("initialization")){
      const auto & value=r.At("initialization");auto & v=config.registration.initialization;
      if(value.is_string())v.strategy=value.get<std::string>();else{detail::Object q(value,r.Path("initialization"));q.Get("strategy",v.strategy);q.Get("roi_surface_seed",v.roiSurfaceSeed);q.Get("seed_grid_spacing_mm",v.seedGridSpacingMM);q.Get("iterations",v.iterations);q.Get("maximum_side",v.maximumSide);q.Get("minimum_dice",v.minimumDice);q.Get("maximum_assd_mm",v.maximumASSDMM);q.Get("maximum_hd95_mm",v.maximumHD95MM);q.Get("maximum_motion_mm",v.maximumMotionMM);q.Get("maximum_rotation_degrees",v.maximumRotationDegrees);q.Finish();}v.Validate();
    }
    if(r.Has("debug"))
    {
      detail::Object d(r.At("debug"),r.Path("debug"));auto & s=config.registration.debug;
      for(const auto * key:{"maximum_queued_frames","maximum_queued_bytes","maximum_bytes","maximum_frames","every_iterations"})if(d.Has(key)){const auto & n=d.At(key);const double limit=std::string(key).find("bytes")!=std::string::npos?double(std::numeric_limits<std::size_t>::max()/4):double(std::numeric_limits<unsigned>::max()/2);if(!(n.is_number_integer()||n.is_number_unsigned())||n.get<double>()<0||n.get<double>()>limit)throw ConfigError("history counts/bytes must be bounded nonnegative integers");}
      d.Get("enabled",s.enabled);d.Get("asynchronous",s.asynchronous);d.Get("maximum_queued_frames",s.maximumQueuedFrames);d.Get("maximum_queued_bytes",s.maximumQueuedBytes);d.Get("snapshot_inputs",s.snapshotInputs);d.Get("maximum_bytes",s.maximumBytes);d.Get("inputs",s.inputPaths);d.Get("directory",s.directory);d.Get("maximum_frames",s.maximumFrames);d.Get("every_iterations",s.everyIterations);
      d.Get("spacing_mm",s.spacingMM);d.Get("motion_mm",s.motionMM);d.Get("objective_improvement",s.improvement);d.Get("maximum_seconds",s.maximumSeconds);d.Get("grid_mm",s.gridMM);d.Finish();s.Validate();
    }
    if(r.Has("deformation_quality"))
    {
      config.registration.quality=ParseQuality(r.At("deformation_quality"),r.Path("deformation_quality"));
    }
    if(r.Has("budget")){detail::Object b(r.At("budget"),r.Path("budget"));auto & v=config.registration.budget;
      for(const auto * key:{"maximum_attempts","maximum_evaluations","maximum_rss_bytes"})if(b.Has(key)){const auto & n=b.At(key);if(std::string(key)=="maximum_attempts"&&n.is_number()&&n.get<double>()>256)throw ConfigError("budget maximum_attempts must be 1..256");if(!(n.is_number_integer()||n.is_number_unsigned())||n.get<double>()<0||n.get<double>()>double(std::numeric_limits<unsigned long>::max()/2))throw ConfigError("budget counts/bytes must be bounded nonnegative integers");}
      b.Get("enabled",v.enabled);b.Get("maximum_attempts",v.maximumAttempts);b.Get("maximum_evaluations",v.maximumEvaluations);b.Get("maximum_seconds",v.maximumSeconds);b.Get("maximum_rss_bytes",v.maximumRSSBytes);b.Finish();v.Validate();}
    r.Get("bidirectional",config.registration.bidirectional);
    r.Get("symmetric",config.registration.symmetric);
    r.Get("inverse_consistency_weight",config.registration.inverseConsistencyWeight);
    r.Get("inverse_consistency_fixed_weight",config.registration.inverseConsistencyFixedWeight);
    r.Get("inverse_consistency_moving_weight",config.registration.inverseConsistencyMovingWeight);
    r.Get("consistency_spacing_mm",config.registration.consistencySpacingMM);
    r.Get("compute_inverse",config.registration.computeInverse);
    r.Get("inverse_tolerance_mm",config.registration.inversion.toleranceMM);
    r.Get("inverse_iterations",config.registration.inversion.iterations);
    r.Get("inverse_refinement",config.registration.inversion.refinement);
    r.Get("jacobian_step_mm",config.registration.inversion.jacobianStepMM);
    r.Finish();
  }
  if(o.Has("backward_stages"))
  {
    const auto & stages=o.At("backward_stages");
    if(!stages.is_array() || stages.empty()) throw ConfigError("backward_stages: nonempty array required");
    config.registration.backwardStages.clear();
    for(std::size_t i=0;i<stages.size();++i)
      config.registration.backwardStages.push_back(ParseStage(stages[i],"backward_stages["+std::to_string(i)+"]",config.registration.quality));
  }
  o.Get("preset", config.preset);
  o.Get("backend", config.backend);
  if(o.Has("gpu"))
  {
    detail::Object gpu(o.At("gpu"),"config.gpu");
    gpu.Get("device",config.gpu.device);
    double memoryMB=0;
    gpu.Get("memory_limit_mb",memoryMB);
    if(config.gpu.device<0 || !std::isfinite(memoryMB) || memoryMB<0 || (memoryMB>0 && memoryMB*1048576<1) ||
       memoryMB>static_cast<double>(std::numeric_limits<std::size_t>::max()/1048576))
      throw ConfigError("gpu: device must be nonnegative and memory_limit_mb finite and in range");
    config.gpu.memoryLimitBytes=static_cast<std::size_t>(memoryMB*1048576);
    gpu.Finish();
  }
  o.Get("threads", config.threads);
  o.Get("seed", config.seed);
  if (o.Has("inputs"))
  {
    detail::Object i(o.At("inputs"), o.Path("inputs"));
    i.Get("fixed", config.inputs.fixed);
    i.Get("moving", config.inputs.moving);
    i.Get("fixed_labels", config.inputs.fixedLabels);
    i.Get("moving_labels", config.inputs.movingLabels);
    i.Get("initial_transform", config.inputs.initialTransform);
    i.Get("initial_landmarks", config.inputs.initialLandmarks);
    i.Finish();
  }
  else
    o.Mark("inputs");
  if (o.Has("outputs"))
  {
    detail::Object out(o.At("outputs"), o.Path("outputs"));
    out.Get("image", config.outputs.image);
    out.Get("transform", config.outputs.transform);
    out.Get("labels", config.outputs.labels);
    out.Get("displacement", config.outputs.displacement);
    out.Get("velocity",config.outputs.velocity);out.Get("backward_velocity",config.outputs.backwardVelocity);
    out.Get("inverse_jacobian",config.outputs.inverseJacobian);out.Get("backward_displacement",config.outputs.backwardDisplacement);
    out.Get("backward_transform",config.outputs.backwardTransform);
    out.Get("inverse_transform",config.outputs.inverseTransform);
    out.Get("jacobian",config.outputs.jacobian);
    out.Get("backward_jacobian",config.outputs.backwardJacobian);
    out.Get("inverse_displacement",config.outputs.inverseDisplacement);
    out.Get("round_trip_fixed",config.outputs.roundTripFixed);
    out.Get("round_trip_moving",config.outputs.roundTripMoving);
    out.Finish();
  }
  else
    o.Mark("outputs");
  if (o.Has("stages"))
  {
    const Json & stages = o.At("stages");
    if (!stages.is_array() || stages.empty())
      throw ConfigError("config.stages: expected a non-empty array");
    config.stages.clear();
    for (std::size_t i = 0; i < stages.size(); ++i)
      config.stages.push_back(ParseStage(stages[i], "config.stages[" + std::to_string(i) + "]",config.registration.quality));
    config.preset = "custom";
  }
  else
  {
    o.Mark("stages");
    config.stages.clear();
  }
  o.Finish();
  return config;
}

// Final checks and propagation of global settings; call after all overrides.
inline void ResolveConfig(Config & config)
{
  if(config.gpu.device<0) throw ConfigError("gpu.device: must be nonnegative");
#ifdef MPLUS_WITH_CUDA
  if (config.backend != "cpu" && config.backend != "cuda" && config.backend != "auto" && config.backend != "hybrid")
    throw ConfigError("backend: expected 'cpu', 'cuda', 'hybrid' or 'auto', got '" + config.backend + "'");
#else
  if (config.backend != "cpu" && config.backend != "auto" && config.backend != "hybrid")
    throw ConfigError("backend: '" + config.backend + "' is not available in this build (rebuild with MPLUS_ENABLE_CUDA=ON for 'cuda')");
#endif
  if (config.stages.empty())
    config.stages = PresetStages(config.preset);
  if (config.threads < 1)
    throw ConfigError("threads: must be >= 1");
  if(!std::isfinite(config.registration.inversion.toleranceMM) || config.registration.inversion.toleranceMM<=0 ||
     !std::isfinite(config.registration.inversion.jacobianStepMM) || config.registration.inversion.jacobianStepMM<=0 ||
     (config.registration.inversion.iterations==0 || config.registration.inversion.refinement<1 || config.registration.inversion.refinement>8)) throw ConfigError("registration: invalid inversion settings");
  if(!std::isfinite(config.registration.inverseConsistencyWeight) || config.registration.inverseConsistencyWeight<0 ||
     !std::isfinite(config.registration.consistencySpacingMM) || config.registration.consistencySpacingMM<=0 ||
     (!config.registration.symmetric && config.registration.inverseConsistencyWeight!=0))
    throw ConfigError("registration: inverse consistency requires symmetric=true and valid weight/spacing");
  if(config.registration.symmetric){
    config.registration.bidirectional=true;
    if(config.stages.size()!=1||(config.stages.front().kind!=TransformKind::BSpline&&config.stages.front().kind!=TransformKind::SVF)||
       (!config.registration.backwardStages.empty()&&(config.registration.backwardStages.size()!=1||config.registration.backwardStages.front().kind!=config.stages.front().kind)))
      throw ConfigError("symmetric registration requires one matching B-spline or SVF stage per direction");
  }
  if(!config.registration.backwardStages.empty()) config.registration.bidirectional=true;
  if(!config.outputs.backwardTransform.empty() || !config.outputs.backwardJacobian.empty() || !config.outputs.backwardVelocity.empty() || !config.outputs.backwardDisplacement.empty()) config.registration.bidirectional=true;
  ValidateCheckpointPlan(config.registration,config.stages);
  config.registration.budget.Validate();
  if(config.registration.initialization.roiSurfaceSeed){
    if(config.backend=="cuda")throw ConfigError("ROI surface initialization runs on CPU; use cpu/auto/hybrid for supported image refinement");
    const auto & q=config.registration.quality;
    if(config.registration.bidirectional||config.registration.symmetric)throw ConfigError("ROI surface initialization currently requires independent forward mode; bidirectional/symmetric image modes remain supported");
    if(!q.enabled||!q.reject||!q.rollback||!config.registration.budget.enabled)throw ConfigError("ROI surface seed requires enabled/reject/rollback QC and shared budget");
  }
  if(config.registration.budget.enabled&&!config.registration.quality.rollback)throw ConfigError("shared execution budget requires managed rollback to retain acceptable checkpoints");
  for(double w:{config.registration.inverseConsistencyFixedWeight,config.registration.inverseConsistencyMovingWeight})if(!std::isfinite(w)||(w<0&&w!=-1))throw ConfigError("directional inverse consistency weight must be -1 (inherit) or nonnegative");
  if(!config.registration.symmetric&&(config.registration.inverseConsistencyWeight!=0||config.registration.inverseConsistencyFixedWeight>0||config.registration.inverseConsistencyMovingWeight>0))throw ConfigError("inverse consistency requires joint symmetric registration");
  for(const auto * plan:{&config.stages,&config.registration.backwardStages})for(const auto & stage:*plan){
    if(stage.convergence.earlyStop&&stage.convergence.action=="retry"&&stage.retries.empty())throw ConfigError("retry stopping requires finite declared recovery alternatives");
    if(stage.requiredROIs&&(config.inputs.fixedLabels.empty()||config.inputs.movingLabels.empty()))throw ConfigError("required_rois needs paired ROI inputs");
    if((stage.qualityOverride||!stage.retries.empty())&&!config.registration.quality.rollback)throw ConfigError("stage quality/recovery requires global enabled/reject/rollback");
    if(stage.qualityOverride&&(!stage.qualityOverride->enabled||!stage.qualityOverride->reject||!stage.qualityOverride->rollback))throw ConfigError("stage quality override must retain enabled/reject/rollback");
    if(!stage.retries.empty()&&(!config.registration.budget.enabled||!config.registration.channels.empty()))throw ConfigError("stage recovery requires enabled shared budget and currently excludes image channels");
    if((stage.qualityOverride||!stage.retries.empty())&&(config.registration.symmetric||config.registration.bidirectional)&&config.registration.quality.checkpointScope!="stage_pairs"&&config.stages.size()!=1)throw ConfigError("multistage bidirectional recovery needs independent stage_pairs");
  }
  const auto surfacePlan=[](const auto & stages){return std::any_of(stages.begin(),stages.end(),[](const auto & s){return s.method=="roi_surface";});};
  if(surfacePlan(config.stages)||surfacePlan(config.registration.backwardStages)){
    const auto & q=config.registration.quality;
    if(config.registration.symmetric||config.registration.bidirectional)throw ConfigError("roi_surface currently requires independent forward registration");
    if(!q.enabled||!q.reject||!q.rollback)throw ConfigError("roi_surface requires enabled/reject/rollback deformation_quality safeguards");
    if(!config.inputs.initialLandmarks.empty())throw ConfigError("roi_surface requires an initial map rather than initial_landmarks");
  }
  if(!config.outputs.inverseTransform.empty() || !config.outputs.inverseDisplacement.empty() || !config.outputs.inverseJacobian.empty()) config.registration.computeInverse=true;
  if((!config.outputs.roundTripFixed.empty() || !config.outputs.roundTripMoving.empty()) &&
     !config.registration.bidirectional && !config.registration.computeInverse)
    throw ConfigError("round trip outputs require bidirectional or compute_inverse registration");
  const auto validateFlowPlan=[](const std::vector<Stage> & plan)
  {
    for(std::size_t i=0;i<plan.size();++i)if(plan[i].kind==TransformKind::SVF)
    {
      if(i+1!=plan.size())throw ConfigError("SVF must be a single final stage");
      plan[i].svf.Validate();
    }
  };
  validateFlowPlan(config.stages);validateFlowPlan(config.registration.backwardStages);
  if(!config.outputs.velocity.empty() && config.stages.back().kind!=TransformKind::SVF)throw ConfigError("velocity output requires SVF");
  if(!config.outputs.backwardVelocity.empty() && (config.registration.backwardStages.empty()?config.stages:config.registration.backwardStages).back().kind!=TransformKind::SVF)throw ConfigError("backward_velocity output requires backward SVF");
  for(auto & s:config.registration.backwardStages)
  {
    s.metric.threads=config.threads;s.metric.seed=config.seed;s.metric.cuda=config.backend=="cuda";
    s.metric.cudaAutomatic=config.backend=="auto";s.metric.cudaOptions=config.gpu;s.metric.cudaHybrid=config.backend=="hybrid";
    s.metric.ValidateExecution();ValidateOptimizerCompatibility(s,config.registration.symmetric);
  }
  for(auto & c:config.registration.channels){c.metric.threads=config.threads;c.metric.seed=config.seed;c.metric.cuda=config.backend=="cuda";c.metric.cudaAutomatic=config.backend=="auto";c.metric.cudaHybrid=config.backend=="hybrid";c.metric.cudaOptions=config.gpu;c.metric.ValidateExecution();}
  for(const auto & s:config.registration.backwardStages)ValidateChannelOptimizerCompatibility(s,config.registration.channels,config.registration.symmetric);
  bool seenBSpline = false;
  for (std::size_t i = 0; i < config.stages.size(); ++i)
  {
    Stage & s = config.stages[i];
    if (seenBSpline && (s.kind != TransformKind::BSpline && s.kind != TransformKind::SVF))
      throw ConfigError("config.stages[" + std::to_string(i) + "]: linear stage after a B-spline stage");
    seenBSpline = seenBSpline || (s.kind == TransformKind::BSpline || s.kind == TransformKind::SVF);
    s.metric.threads = config.threads;
    s.metric.seed = config.seed;
    s.metric.cuda = config.backend == "cuda";
    s.metric.cudaAutomatic=config.backend=="auto";
    s.metric.cudaOptions=config.gpu;s.metric.cudaHybrid=config.backend=="hybrid";
    s.metric.ValidateExecution();ValidateOptimizerCompatibility(s,config.registration.symmetric);
    ValidateChannelOptimizerCompatibility(s,config.registration.channels,config.registration.symmetric);
    if(s.method=="roi_surface"){
      if(s.roiSurface.onMissing=="error"&&(config.inputs.fixedLabels.empty()||config.inputs.movingLabels.empty()))throw ConfigError("roi_surface requires paired inputs.fixed_labels and inputs.moving_labels, or on_missing=skip");
      continue;
    }
    for(const auto & c:config.registration.channels){auto check=c.metric;check.ValidateExecution();}
    const MetricSettings & m = s.metric;
    const bool any = m.mi.weight || m.ngf.weight || m.mse.weight || m.gd.weight || m.nc.weight || m.nmi.weight ||
                     !config.registration.channels.empty() || m.label.kappa || m.dice.weight || std::any_of(m.physical.begin(),m.physical.end(),[](const auto & s){return s.weight!=0;});
    if (!any)
      throw ConfigError("config.stages[" + std::to_string(i) + "].metric: all metric weights are zero");
    if ((m.label.kappa || m.dice.weight) && (config.inputs.fixedLabels.empty() || config.inputs.movingLabels.empty()))
      throw ConfigError("config.stages[" + std::to_string(i) +
                        "].metric: label and dice weights need inputs.fixed_labels and inputs.moving_labels");
  }
  if (!config.inputs.initialTransform.empty() && !config.inputs.initialLandmarks.empty())
    throw ConfigError("inputs: initial_transform and initial_landmarks are exclusive");
  if ((config.inputs.fixedLabels.empty()) != (config.inputs.movingLabels.empty()))
    throw ConfigError("inputs: fixed_labels and moving_labels must be given together");
  if (!config.outputs.labels.empty() && config.inputs.movingLabels.empty())
    throw ConfigError("outputs.labels: needs inputs.moving_labels");
}

inline Json CudaStatisticsJson(const cuda::Statistics & s)
{
  return {{"device",s.device},{"device_name",s.deviceName},{"peak_owned_bytes",s.peakOwnedBytes},
    {"allocations",s.allocations},{"evaluations",s.evaluations},{"uploaded_bytes",s.uploadedBytes},{"downloaded_bytes",s.downloadedBytes},
    {"upload_ms",s.uploadMS},{"compute_ms",s.computeMS},{"download_ms",s.downloadMS},{"compute_capability",{s.computeMajor,s.computeMinor}},
    {"total_device_bytes",s.totalDeviceBytes},{"free_device_bytes_at_initialization",s.freeDeviceBytesAtInitialization},
    {"runtime_version",s.runtimeVersion},{"driver_version",s.driverVersion}};
}

inline Json QualityJson(const DeformationQualitySettings & s)
{
  Json tissues=Json::object();for(const auto & [label,c]:s.tissues)tissues[std::to_string(label)]={
    {"minimum_dice",c.minimumDice},{"maximum_hd95_mm",c.maximumHD95MM},{"maximum_assd_mm",c.maximumASSDMM},
    {"minimum_volume_ratio",c.minimumVolumeRatio},{"maximum_volume_ratio",c.maximumVolumeRatio},{"maximum_shape_change",c.maximumShapeChange},
    {"minimum_jacobian",c.minimumJacobian},{"maximum_fold_fraction",c.maximumFoldFraction},{"maximum_mean_strain",c.maximumMeanStrain}};
  return {{"minimum_mapped_fraction",s.minimumMappedFraction},{"minimum_jacobian",s.minimumJacobian},{"maximum_mean_strain",s.maximumMeanStrain},{"tissues",tissues},{"enabled",s.enabled},{"reject",s.reject},{"rollback",s.rollback},{"reject_optimizer_failures",s.rejectOptimizerFailures},{"preserve_roi_quality",s.preserveROIQuality},{"continue_after_rejection",s.continueAfterRejection},{"checkpoint_scope",s.checkpointScope},{"roi_quality_tolerance",s.roiQualityTolerance},{"spacing_mm",s.spacingMM},{"jacobian_step_mm",s.jacobianStepMM},
    {"maximum_fold_fraction",s.maximumFoldFraction},{"bone_jacobian_floor",s.boneJacobianFloor},
    {"maximum_bone_compressed_fraction",s.maximumBoneCompressedFraction},{"maximum_bone_mean_strain",s.maximumBoneMeanStrain},{"bone_labels",s.boneLabels}};
}
inline Json QualityJson(const DeformationQualityReport & r)
{
  const auto region=[](const QualityRegion & s)->Json{return {{"samples",s.samples},{"nonfinite",s.nonfinite},
    {"minimum_jacobian",std::isfinite(s.minimumJacobian)?Json(s.minimumJacobian):Json(nullptr)},
    {"fold_fraction",s.FoldFraction()},{"compressed_fraction",s.CompressedFraction()},{"mean_green_strain_frobenius",s.MeanStrain()}};};
  Json bones=Json::object();for(const auto & [label,s]:r.bones)bones[std::to_string(label)]=region(s);
  Json tissues=Json::object();for(const auto & [label,q]:r.roi)
  {
    tissues[std::to_string(label)]={{"defined",q.defined},{"fixed_voxels",q.fixedVoxels},{"warped_voxels",q.warpedVoxels},{"moving_voxels",q.movingVoxels},
      {"dice",q.dice},{"hd95_mm",q.hd95MM},{"assd_mm",q.assdMM},{"volume_ratio_warped_to_native_moving",q.volumeRatio},{"normalized_shape_change",q.shapeChange}};
    auto it=r.tissueDeformation.find(label);if(it!=r.tissueDeformation.end())tissues[std::to_string(label)]["deformation"]=region(it->second);
  }
  return {{"mapping_samples",r.mappingSamples},{"mapping_inside",r.mappingInside},{"mapped_fraction",r.mappingSamples?Json(double(r.mappingInside)/r.mappingSamples):Json(nullptr)},{"mapping_scope","foreground labels when supplied, otherwise reference domain"},{"tissues",tissues},{"checkpoint",r.checkpoint},{"direction",r.direction},{"accepted",r.accepted},{"reason",r.reason},{"domain",region(r.domain)},{"bones",bones},
    {"scope","sampled physical voxel centers; no global topology guarantee"}};
}

inline Json ConfigJson(const Config & c)
{
  Json channels=Json::array();for(const auto & s:c.registration.channels)channels.push_back({{"name",s.name},{"weight",s.weight},{"fixed",s.fixedPath},{"moving",s.movingPath},{"fixed_mask",s.fixedMaskPath},{"moving_mask",s.movingMaskPath},{"spatial_weights",s.weightsPath},{"backward_weights",s.backwardWeightsPath},{"fixed_labels",s.fixedLabelsPath},{"moving_labels",s.movingLabelsPath},{"metric",detail::MetricJson(s.metric)}});

  Json stages = Json::array();
  for (const auto & s : c.stages)
    stages.push_back(StageJson(s));
  const auto str = [](const std::string & s) { return s.empty() ? Json() : Json(s); };
  Json backward=Json::array();
  for(const auto & s:c.registration.backwardStages) backward.push_back(StageJson(s));
  Json result{ {"defaults",c.defaults}, { "calibration",c.calibration },{ "channels",channels },
    { "schema", kConfigSchema },
               { "version", kConfigVersion },
               { "preset", c.preset },
               { "backend", c.backend },
               { "gpu", {{"device",c.gpu.device},{"memory_limit_mb",c.gpu.memoryLimitBytes/1048576.0}} },
               { "threads", c.threads },
               { "seed", c.seed },
               { "inputs",
                 { { "fixed", str(c.inputs.fixed) },
                   { "moving", str(c.inputs.moving) },
                   { "fixed_labels", str(c.inputs.fixedLabels) },
                   { "moving_labels", str(c.inputs.movingLabels) },
                   { "initial_transform", str(c.inputs.initialTransform) },
                   { "initial_landmarks", str(c.inputs.initialLandmarks) } } },
               { "outputs",
                 { { "image", str(c.outputs.image) },
                   { "transform", str(c.outputs.transform) },
                   { "labels", str(c.outputs.labels) },
                   { "displacement", str(c.outputs.displacement) },
                   { "velocity",str(c.outputs.velocity) },{ "backward_velocity",str(c.outputs.backwardVelocity) },{ "inverse_jacobian",str(c.outputs.inverseJacobian) },{ "backward_displacement",str(c.outputs.backwardDisplacement) },
                   { "backward_transform",str(c.outputs.backwardTransform) },
                   { "inverse_transform",str(c.outputs.inverseTransform) },
                   { "jacobian",str(c.outputs.jacobian) },
                   { "backward_jacobian",str(c.outputs.backwardJacobian) },
                   { "inverse_displacement",str(c.outputs.inverseDisplacement) },
                   { "round_trip_fixed",str(c.outputs.roundTripFixed) },
                   { "round_trip_moving",str(c.outputs.roundTripMoving) } } },
               { "stages", stages } };
  const auto & init=c.registration.initialization;
  result["registration"]={{"budget",{{"enabled",c.registration.budget.enabled},{"maximum_attempts",c.registration.budget.maximumAttempts},{"maximum_evaluations",c.registration.budget.maximumEvaluations},{"maximum_seconds",c.registration.budget.maximumSeconds},{"maximum_rss_bytes",c.registration.budget.maximumRSSBytes}}},{"initialization",{{"strategy",init.strategy},{"roi_surface_seed",init.roiSurfaceSeed},{"seed_grid_spacing_mm",init.seedGridSpacingMM},{"iterations",init.iterations},{"maximum_side",init.maximumSide},{"minimum_dice",init.minimumDice},{"maximum_assd_mm",init.maximumASSDMM},{"maximum_hd95_mm",init.maximumHD95MM},{"maximum_motion_mm",init.maximumMotionMM},{"maximum_rotation_degrees",init.maximumRotationDegrees}}},{"symmetric",c.registration.symmetric},{"inverse_consistency_weight",c.registration.inverseConsistencyWeight},{"inverse_consistency_fixed_weight",c.registration.inverseConsistencyFixedWeight},{"inverse_consistency_moving_weight",c.registration.inverseConsistencyMovingWeight},
     {"debug",{{"asynchronous",c.registration.debug.asynchronous},{"maximum_queued_frames",c.registration.debug.maximumQueuedFrames},{"maximum_queued_bytes",c.registration.debug.maximumQueuedBytes},{"enabled",c.registration.debug.enabled},{"snapshot_inputs",c.registration.debug.snapshotInputs},{"maximum_bytes",c.registration.debug.maximumBytes},{"inputs",c.registration.debug.inputPaths},{"directory",c.registration.debug.directory},{"maximum_frames",c.registration.debug.maximumFrames},{"every_iterations",c.registration.debug.everyIterations},{"spacing_mm",c.registration.debug.spacingMM},{"motion_mm",c.registration.debug.motionMM},{"objective_improvement",c.registration.debug.improvement},{"maximum_seconds",c.registration.debug.maximumSeconds},{"grid_mm",c.registration.debug.gridMM}}},
     {"deformation_quality",QualityJson(c.registration.quality)},{"consistency_spacing_mm",c.registration.consistencySpacingMM},{"bidirectional",c.registration.bidirectional},{"compute_inverse",c.registration.computeInverse},
     {"inverse_tolerance_mm",c.registration.inversion.toleranceMM},{"inverse_iterations",c.registration.inversion.iterations},{"inverse_refinement",c.registration.inversion.refinement},
     {"jacobian_step_mm",c.registration.inversion.jacobianStepMM}};
  if(!backward.empty()) result["backward_stages"]=backward;
  return result;
}

inline Json CompositionJson(const CompositionReport & report)
{
 Json weights=Json::object(),cosines=Json::object();for(const auto & item:report.weights){const auto & w=item.second;weights[item.first]={{"value_weight",w.value},{"derivative_weight",w.derivative},{"fixed_factor",w.factor},{"initial_weighted_gradient_norm",w.initialNorm},{"near_zero",w.nearZero}};}
 for(const auto & item:report.cosines)cosines[item.first]={{"defined",item.second.defined},{"cosine",item.second.defined?Json(item.second.value):Json(nullptr)}};
 return {{"weights",weights},{"pairwise_gradient_cosines",cosines},{"derivative_mode",report.strategy},{"balancing_enabled",report.balanced},{"calibration",report.balanced?"fixed at resolution initialization; priors are not automatically reweighted":report.strategy=="normalized_direction"?"state-dependent nonconservative direction weights":"none"},{"norm_space","metric parameters; SVF diagnostics precede velocity pullback"}};
}

} // namespace mplus
