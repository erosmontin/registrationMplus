// mplus: simplified command-line interface to the Mplus registration core.
//
//   mplus register fixed.nii.gz moving.nii.gz -o registered.nii.gz
//   mplus transform apply moving.nii.gz -r fixed.nii.gz -t transform.h5 -o warped.nii.gz
//   mplus config --preset similarity+bspline > plan.json
//
#include "mplus/Config.h"
#include "mplus/ConfigSchema.h"
#include "mplus/TransformTools.h"
#include "mplus/Outputs.h"
#include "mplus/Registration.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>
#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif

namespace
{

using ImageType = itk::Image<float, 3>;
using RegistrationType = mplus::PairRegistration<ImageType>;
using LabelImageType = RegistrationType::LabelImageType;

constexpr const char * kVersion = "2.1.0.dev0";

struct UsageError : std::runtime_error
{
  using std::runtime_error::runtime_error;
};

const char * kHelp = R"(mplus - multi-metric image registration (Mplus v2)

Usage:
  mplus register FIXED MOVING -o OUTPUT [options]
  mplus transform apply MOVING -r REFERENCE -t TRANSFORM -o OUTPUT [--interpolation linear|bspline|nearest] [--labels]
  mplus config [--config FILE] [--preset NAME]     print the resolved configuration
  mplus transform compose OUTER INNER -t OUTPUT               compose OUTER(INNER(x))
  mplus transform invert TRANSFORM --source SOURCE -r TARGET -t OUTPUT
  mplus calibrate FIXED MOVING --output RUN [--seconds N] [--config JSON] [--resume]
  mplus auto FIXED MOVING --output RUN [--profile balanced --seconds 60 --resume]
  mplus calibrate dataset MANIFEST --output RUN [--resume]
  mplus transform inspect FILE [--direction fixed-to-moving]
  mplus transform convert FILE --direction fixed-to-moving --output FILE
  mplus transform regrid FILE --direction fixed-to-moving -r DOMAIN --grid-mm MM --tolerance-mm MM -o FILE
  mplus presets                                    list presets
  mplus capabilities             native feature/strategy catalog (JSON)
  mplus schema                   generated editor schema/defaults (native preflight required)
  mplus --help | --version

register options:
  -o, --output FILE           warped moving image on the fixed grid
  -t, --transform FILE        output transform (.h5 or .tfm; default OUTPUT stem + _transform.h5)
  -c, --config FILE           JSON configuration (schema mplus.config, version 1)
  -p, --preset NAME           stage plan when the config has no stages (default similarity+bspline)
      --threads N             worker threads (default 4)
      --seed N                sampling seed (default 42)
      --backend NAME          compute backend (cpu|cuda|hybrid|auto)
      --fixed-labels FILE     fixed label map
      --moving-labels FILE    moving label map
      --warped-labels FILE    moving labels resampled with nearest neighbour
      --displacement FILE     displacement field T(x) - x on the fixed grid (mm)
      --initial-transform F   initial transform (fixed -> moving): ITK transform file
                              (linear, B-spline, composite) or displacement field image
      --dry-run               validate, print the resolved configuration and exit
      --save-config FILE      write the resolved configuration
      --progress              live text progress to stderr (default off)
      --progress-seconds N    minimum update interval, >=0.05 s (default 1; enables progress)
  -q, --quiet                 no reports or live progress

Grid geometry and spatial bending/rigidity priors are configured in stage JSON:
  grid.geometry: legacy (default) | exact_spacing
  regularization: bending, rigidity, folding (all default 0), folding_jacobian, weight_image,
                  label_image, label_weights
metric.dice (soft Dice of paired labels): weight (default 0), sampling, smoothing_mm, margin_mm,
                  label_weights
Precedence: defaults < preset < config file < command line.
Transforms map fixed to moving points (ITK convention).
)";

// Minimal option parser: options with one value, boolean switches and positionals.
struct Args
{
  std::vector<std::string> positional;
  std::map<std::string, std::string> values;
  std::map<std::string, bool> switches;

  Args(int argc, char ** argv, const std::map<std::string, std::string> & aliases,
       const std::vector<std::string> & withValue, const std::vector<std::string> & booleans)
  {
    for (int i = 2; i < argc; ++i)
    {
      std::string a = argv[i];
      if (aliases.count(a))
        a = aliases.at(a);
      if (a.rfind("--", 0) != 0)
      {
        positional.push_back(a);
        continue;
      }
      const std::string name = a.substr(2);
      if (std::find(booleans.begin(), booleans.end(), name) != booleans.end())
        switches[name] = true;
      else if (std::find(withValue.begin(), withValue.end(), name) != withValue.end())
      {
        if (i + 1 >= argc)
          throw UsageError("option " + a + " needs a value");
        values[name] = argv[++i];
      }
      else
        throw UsageError("unknown option " + std::string(argv[i]));
    }
  }

  bool Has(const std::string & name) const { return values.count(name) > 0; }
  bool Switch(const std::string & name) const { return switches.count(name) > 0; }
  std::string Get(const std::string & name, const std::string & fallback = "") const
  {
    return Has(name) ? values.at(name) : fallback;
  }
  unsigned int GetUnsigned(const std::string & name, unsigned int fallback) const
  {
    if (!Has(name))
      return fallback;
    std::size_t end = 0;
    long v = -1;
    try
    {
      v = std::stol(values.at(name), &end);
    }
    catch (const std::exception &)
    {
    }
    if (v < 0 || end != values.at(name).size())
      throw UsageError("--" + name + " needs a non-negative integer");
    return static_cast<unsigned int>(v);
  }
};

mplus::Json ReadJson(const std::string & path)
{
  std::ifstream in(path);
  if (!in)
    throw UsageError("cannot read config " + path);
  try
  {
    return mplus::Json::parse(in);
  }
  catch (const nlohmann::json::parse_error & e)
  {
    throw mplus::ConfigError(path + ": " + e.what());
  }
}

std::string DefaultTransformPath(std::string stem)
{
  for (const std::string ext : { ".nii.gz", ".nii", ".nrrd", ".mha", ".mhd" })
    if (stem.size() > ext.size() && stem.compare(stem.size() - ext.size(), ext.size(), ext) == 0)
    {
      stem.resize(stem.size() - ext.size());
      break;
    }
  return stem + "_transform.h5";
}

mplus::Config ResolveFromArgs(const Args & args, bool forRegistration)
{
  mplus::Config config;
  if (args.Has("config"))
  {
    config = mplus::ParseConfig(ReadJson(args.Get("config")));
    if (args.Has("preset") && !config.stages.empty())
      throw UsageError("--preset conflicts with the stages defined in " + args.Get("config"));
  }
  if (args.Has("preset"))
    config.preset = args.Get("preset");
  if (args.positional.size() == 2)
    config.inputs.fixed = args.positional[0], config.inputs.moving = args.positional[1];
  else if (!args.positional.empty())
    throw UsageError("expected FIXED MOVING");
  config.threads = args.GetUnsigned("threads", config.threads);
  config.seed = args.GetUnsigned("seed", config.seed);
  config.backend = args.Get("backend", config.backend);
  config.inputs.fixedLabels = args.Get("fixed-labels", config.inputs.fixedLabels);
  config.inputs.movingLabels = args.Get("moving-labels", config.inputs.movingLabels);
  config.inputs.initialTransform = args.Get("initial-transform", config.inputs.initialTransform);
  config.outputs.image = args.Get("output", config.outputs.image);
  config.outputs.transform = args.Get("transform", config.outputs.transform);
  config.outputs.labels = args.Get("warped-labels", config.outputs.labels);
  config.outputs.displacement = args.Get("displacement", config.outputs.displacement);
  if (forRegistration)
  {
    if (config.outputs.transform.empty() && !config.outputs.image.empty())
      config.outputs.transform = DefaultTransformPath(config.outputs.image);
    if (config.inputs.fixed.empty() || config.inputs.moving.empty())
      throw UsageError("register needs FIXED and MOVING images (positionals or config inputs)");
    if (config.outputs.transform.empty())
      throw UsageError("register needs -o OUTPUT or -t TRANSFORM");
  }
  mplus::ResolveConfig(config);
  return config;
}

int Register(int argc, char ** argv)
{
  const Args args(argc, argv,
                  { { "-o", "--output" }, { "-t", "--transform" }, { "-c", "--config" }, { "-p", "--preset" },
                    { "-q", "--quiet" } },
                  { "output", "transform", "config", "preset", "threads", "seed", "backend", "fixed-labels",
                    "moving-labels", "warped-labels", "displacement", "initial-transform", "save-config", "progress-seconds" },
                  { "dry-run", "quiet", "progress" });
  double progressSeconds=1;
  if(args.Has("progress-seconds")){
    const auto text=args.Get("progress-seconds");std::size_t end=0;
    try{progressSeconds=std::stod(text,&end);}catch(...){throw UsageError("--progress-seconds needs a finite number >=0.05");}
    if(end!=text.size()||!std::isfinite(progressSeconds)||progressSeconds<.05)throw UsageError("--progress-seconds needs a finite number >=0.05");
  }
  mplus::Config config = ResolveFromArgs(args, true);
  const std::string resolved = mplus::ConfigJson(config).dump(2);
  if (args.Has("save-config"))
    std::ofstream(args.Get("save-config")) << resolved << std::endl;
  if (args.Switch("dry-run"))
  {
    std::cout << resolved << std::endl;
    return EXIT_SUCCESS;
  }

  const auto fixed = mplus::ReadImage<ImageType>(config.inputs.fixed);
  const auto moving = mplus::ReadImage<ImageType>(config.inputs.moving);
  RegistrationType registration;
  for(const auto & input:std::map<std::string,std::string>{{"fixed",config.inputs.fixed},{"moving",config.inputs.moving},{"fixed_labels",config.inputs.fixedLabels},{"moving_labels",config.inputs.movingLabels}})if(!input.second.empty()&&std::filesystem::is_regular_file(input.second))config.registration.debug.inputPaths.emplace(input.first,input.second);
  if(config.registration.debug.enabled)config.registration.debug.configuration=mplus::ConfigJson(config);
  registration.SetPairSettings(config.registration);
  registration.SetFixedImage(fixed);
  registration.SetMovingImage(moving);
  LabelImageType::Pointer fixedLabels, movingLabels;
  if (!config.inputs.fixedLabels.empty())
  {
    fixedLabels = mplus::ReadImage<LabelImageType>(config.inputs.fixedLabels);
    movingLabels = mplus::ReadImage<LabelImageType>(config.inputs.movingLabels);
    registration.SetFixedLabels(fixedLabels);
    registration.SetMovingLabels(movingLabels);
  }
  mplus::TransformType::Pointer initial;
  if (!config.inputs.initialTransform.empty())
  {
    initial = mplus::ReadInitialTransform(config.inputs.initialTransform);
    registration.SetInitialTransform(initial);
  }
  if (!config.inputs.initialLandmarks.empty())
  {
    std::vector<mplus::PointType> fixedPoints, movingPoints;
    mplus::ReadLandmarks(config.inputs.initialLandmarks, fixedPoints, movingPoints);
    registration.SetInitialLandmarks(fixedPoints, movingPoints);
  }
  for (const auto & stage : config.stages)
    registration.AddStage(stage);

  const bool quiet = args.Switch("quiet");
  if(!quiet&&(args.Switch("progress")||args.Has("progress-seconds"))){
    auto progress=std::make_shared<mplus::TextProgress>(std::cerr,progressSeconds);
    registration.SetProgressObserver([progress](const mplus::ProgressEvent & event){(*progress)(event);});
    mplus::EmitProgress(registration.GetProgressObserver(),"registration","starting");
  }
  if (!quiet)
    std::cout << "mplus register: " << config.stages.size() << " stage(s), preset " << config.preset << ", "
              << config.threads << " threads" << std::endl;
  const auto result = registration.Run();
  mplus::EmitProgress(registration.GetProgressObserver(),"registration","completed");
  if (!quiet)
    for (const auto & [stage, fit] : result.fits)
      std::cout << "  " << stage << " initialisation fit: " << fit.samples << " samples, rms " << fit.rmsErrorMM
                << " mm, max " << fit.maxErrorMM << " mm" << std::endl;
  if (!quiet)
    for (const auto & r : result.reports)
      std::cout << "  " << r.stage << " level " << r.level << "  spacing " << r.spacing[0] << " mm  iterations "
                << (r.iterationCountAvailable?std::to_string(r.iterations):"unavailable") << "  evaluations " << r.evaluations << "  value " << r.value << "  " << r.seconds << " s  stop: " << r.stopCondition
                << "  knot spacing " << r.knotSpacingMM << " mm  mesh " << r.meshSize
                << "  coefficients " << r.coefficientSize << "  regularization " << r.regularizationValue
                << " (" << r.regularizationSamples << " samples)  execution: " << r.execution
                << "  CUDA owned peak " << r.cudaStatistics.peakOwnedBytes << " bytes" << std::endl;

  if(!quiet)for(const auto & r:result.reports)if(!r.convergence.empty())std::cout<<"  convergence: "<<r.convergence.dump()<<std::endl;
  if(!quiet)for(const auto & r:result.reports)if(!r.roiSurface.empty())std::cout<<"  roi_surface: "<<r.roiSurface.dump()<<std::endl;
  if(!quiet)for(const auto & r:result.reports)if(!r.sampling.empty())std::cout<<"  sampling: "<<r.sampling<<std::endl;
  if(!quiet)for(const auto & r:result.reports)if(!r.composition.weights.empty())std::cout<<"  composition "<<mplus::CompositionJson(r.composition).dump()<<std::endl;
  if(!quiet)for(const auto & r:result.reports)if(!r.metricDiagnostics.empty())
  {
    std::cout<<"  diagnostics: last joint evaluation, at returned parameters="<<r.diagnosticsAtReturnedParameters<<std::endl;
    for(const auto & term:r.metricDiagnostics)std::cout<<"    "<<term.first<<" value="<<term.second[0]<<" raw_gradient_norm="<<term.second[1]<<" effective_gradient_norm="<<term.second[2]<<std::endl;
  }

  if(!config.outputs.backwardTransform.empty()) mplus::WriteTransform(config.outputs.backwardTransform,result.backward);
  if(!config.outputs.inverseTransform.empty())
  {
    if(!result.inverse) throw std::runtime_error("inverse transform unavailable: "+result.inversion.status);
    mplus::WriteTransform(config.outputs.inverseTransform,result.inverse);
  }
  if(!config.outputs.velocity.empty()){if(!result.velocity)throw std::runtime_error("velocity output requires an SVF forward stage");mplus::WriteImage(config.outputs.velocity,result.velocity.GetPointer());}
  if(!config.outputs.backwardVelocity.empty()){if(!result.backwardVelocity)throw std::runtime_error("backward_velocity output requires a backward SVF stage");mplus::WriteImage(config.outputs.backwardVelocity,result.backwardVelocity.GetPointer());}
  if(!config.outputs.backwardDisplacement.empty())mplus::WriteImage(config.outputs.backwardDisplacement,mplus::DisplacementField(result.backward,moving).GetPointer());
  const auto h=config.registration.inversion.jacobianStepMM;
  if(!config.outputs.inverseJacobian.empty()){if(!result.inverse)throw std::runtime_error("inverse Jacobian unavailable: "+result.inversion.status);mplus::WriteImage(config.outputs.inverseJacobian,mplus::JacobianDeterminants(result.inverse,moving,h).GetPointer());}
  if(!config.outputs.jacobian.empty()) mplus::WriteImage(config.outputs.jacobian,mplus::JacobianDeterminants(result.transform,fixed,h).GetPointer());
  if(!config.outputs.backwardJacobian.empty()) mplus::WriteImage(config.outputs.backwardJacobian,mplus::JacobianDeterminants(result.backward,moving,h).GetPointer());
  if(!config.outputs.inverseDisplacement.empty())
  {
    if(!result.inverse) throw std::runtime_error("inverse field unavailable: "+result.inversion.status);
    mplus::WriteImage(config.outputs.inverseDisplacement,mplus::DisplacementField(result.inverse,moving).GetPointer());
  }
  const auto reverse=result.backward ? result.backward : result.inverse;
  if(!config.outputs.roundTripFixed.empty() || !config.outputs.roundTripMoving.empty())
  {
    if(!reverse) throw std::runtime_error("round trip requires bidirectional or compute_inverse registration");
    if(!config.outputs.roundTripFixed.empty()) mplus::WriteImage(config.outputs.roundTripFixed,mplus::RoundTrip(result.transform,reverse,fixed).errorMM.GetPointer());
    if(!config.outputs.roundTripMoving.empty()) mplus::WriteImage(config.outputs.roundTripMoving,mplus::RoundTrip(reverse,result.transform,moving).errorMM.GetPointer());
  }
  if(!quiet)for(const auto & r:result.reports)if(r.regularizationCudaStatistics.device>=0)
    std::cout<<"  regularization_cuda: "<<mplus::CudaStatisticsJson(r.regularizationCudaStatistics).dump()<<std::endl;
  if(!quiet&&!result.attempts.empty())std::cout<<"  attempts: "<<result.attempts.dump()<<std::endl;
  if(!quiet&&!result.executionBudget.empty())std::cout<<"  execution_budget: "<<result.executionBudget.dump()<<std::endl;
  for(const auto & fallback:result.fallbacks)std::cerr<<"Mplus fallback: "<<fallback<<std::endl;
  if(!quiet&&!result.initialization.empty())std::cout<<"  initialization: "<<result.initialization.dump()<<std::endl;
  if(!quiet)for(const auto & quality:result.quality)std::cout<<"  deformation_quality: "<<mplus::QualityJson(quality).dump()<<std::endl;
  if(!quiet && config.registration.bidirectional) std::cout << "  backward: " << result.backwardKind << std::endl;
  if(!quiet) for(const auto & c:result.consistency)
    std::cout << "  inverse consistency fixed/moving RMS " << c.fixedRMSMM << "/" << c.movingRMSMM << " mm" << std::endl;
  if(!quiet)for(const auto & flow:result.flows)std::cout<<"  SVF sampled Jacobian min forward/negative "<<flow.forwardTopology.minimum<<"/"<<flow.inverseTopology.minimum<<", inverse max round-trip "<<std::max(flow.roundTrip.fixedMaxMM,flow.roundTrip.movingMaxMM)<<" mm"<<std::endl;
  if(!quiet && config.registration.computeInverse && !result.velocity) std::cout << "  inverse: " << result.inversion.status << " max node residual " << result.inversion.maxResidualMM << " mm" << std::endl;
  mplus::WriteTransform(config.outputs.transform, result.transform);
  if (!config.outputs.image.empty())
    mplus::WriteImage(config.outputs.image, mplus::WarpImage(moving.GetPointer(), result.transform, fixed).GetPointer());
  if (!config.outputs.labels.empty())
    mplus::WriteImage(config.outputs.labels,
                      mplus::WarpLabels(movingLabels.GetPointer(), result.transform, fixed).GetPointer());
  if (!config.outputs.displacement.empty())
    mplus::WriteImage(config.outputs.displacement, mplus::DisplacementField(result.transform, fixed).GetPointer());
  if (!quiet)
    std::cout << "  wrote transform " << config.outputs.transform << std::endl;
  return EXIT_SUCCESS;
}

int Apply(int argc, char ** argv)
{
  const Args args(argc, argv, { { "-o", "--output" }, { "-t", "--transform" }, { "-r", "--reference" } },
                  { "output", "transform", "reference", "interpolation", "default-value" }, { "labels" });
  if (args.positional.size() != 1 || !args.Has("output") || !args.Has("transform") || !args.Has("reference"))
    throw UsageError("apply needs MOVING -r REFERENCE -t TRANSFORM -o OUTPUT");
  const bool labels = args.Switch("labels");
  const auto kind = mplus::detail::OneOf<mplus::Interpolation>(
    "--interpolation", args.Get("interpolation", labels ? "nearest" : "linear"),
    { { "linear", mplus::Interpolation::Linear },
      { "bspline", mplus::Interpolation::BSpline },
      { "nearest", mplus::Interpolation::NearestNeighbor } });
  const auto transform = mplus::ReadTransform(args.Get("transform"));
  const auto reference = mplus::ReadImage<ImageType>(args.Get("reference"));
  if (labels)
  {
    if (kind != mplus::Interpolation::NearestNeighbor)
      throw UsageError("--labels requires nearest-neighbour interpolation");
    const auto image = mplus::ReadImage<LabelImageType>(args.positional[0]);
    mplus::WriteImage(args.Get("output"), mplus::WarpLabels(image.GetPointer(), transform, reference).GetPointer());
  }
  else
  {
    const auto image = mplus::ReadImage<ImageType>(args.positional[0]);
    const double background = std::stod(args.Get("default-value", "0"));
    mplus::WriteImage(args.Get("output"),
                      mplus::WarpImage(image.GetPointer(), transform, reference, kind, background).GetPointer());
  }
  return EXIT_SUCCESS;
}

int TransformOperation(int argc,char ** argv,bool inversion)
{
  const Args args(argc,argv,{{"-t","--transform"},{"-r","--reference"}},
      {"transform","reference","source"},{});
  if(args.Get("transform").empty()) throw UsageError("transform operation requires -t OUTPUT");
  if(!inversion)
  {
    if(args.positional.size()!=2) throw UsageError("compose needs OUTER INNER -t OUTPUT");
    const auto outer=mplus::ReadInitialTransform(args.positional[0]),inner=mplus::ReadInitialTransform(args.positional[1]);
    mplus::WriteTransform(args.Get("transform"),mplus::Compose(outer,inner));
  }
  else
  {
    if(args.positional.size()!=1 || !args.Has("source") || !args.Has("reference"))
      throw UsageError("invert needs TRANSFORM --source SOURCE -r TARGET -t OUTPUT");
    const auto input=mplus::ReadInitialTransform(args.positional[0]);
    const auto source=mplus::ReadImage<ImageType>(args.Get("source")),target=mplus::ReadImage<ImageType>(args.Get("reference"));
    const auto inverse=mplus::InvertTransform(input,source,target);
    std::cout<<inverse.report.status<<" residual "<<inverse.report.maxResidualMM<<" mm, failed nodes "<<inverse.report.failed<<std::endl;
    if(!inverse.transform) return 1;
    mplus::WriteTransform(args.Get("transform"),inverse.transform);
  }
  return 0;
}

int TransformTools(int argc,char ** argv){
  if(argc<3)throw UsageError("mplus transform inspect|convert|regrid|apply|compose|invert");
  const std::string operation=argv[2];
  if(operation=="apply")return Apply(argc-1,argv+1);
  if(operation=="compose"||operation=="invert")return TransformOperation(argc-1,argv+1,operation=="invert");
  const Args args(argc-1,argv+1,{{"-o","--output"},{"-r","--reference"}},
      {"output","reference","direction","units","grid-mm","tolerance-mm","fit-spacing-mm"},{});
  if(args.positional.size()!=1)throw UsageError("transform tool requires one ITK transform file");
  if(args.Get("units","mm")!="mm")throw UsageError("only physical millimetres supported; no implicit unit conversion");
  const auto direction=args.Get("direction","unspecified");
  if(direction!="unspecified"&&direction!="fixed-to-moving"&&direction!="moving-to-fixed")throw UsageError("invalid declared point-map direction");
  auto transform=mplus::ReadInitialTransform(args.positional[0]);auto report=mplus::InspectTransform(transform,direction);
  if(operation!="inspect"){
    if(operation!="convert"&&operation!="regrid")throw UsageError("unknown transform operation");
    if(direction=="unspecified"||args.Get("output").empty())throw UsageError("conversion requires --direction and --output");
    if(std::filesystem::exists(args.Get("output")))throw UsageError("transform output already exists; choose a new path");
    if(operation=="regrid"){
      if(!args.Has("reference")||!args.Has("grid-mm")||!args.Has("tolerance-mm"))throw UsageError("regrid requires --reference, --grid-mm and --tolerance-mm");
      auto domain=mplus::ReadImage<itk::Image<float,3>>(args.Get("reference"));
      auto result=mplus::RegridTransform(transform,domain.GetPointer(),std::stod(args.Get("grid-mm")),std::stod(args.Get("tolerance-mm")),std::stod(args.Get("fit-spacing-mm","0")));
      transform=result.transform;report["regrid"]=result.report;
    }
    mplus::WriteTransform(args.Get("output"),transform);report["output"]=args.Get("output");
  }
  std::cout<<report.dump(2)<<std::endl;return 0;
}
int PythonWorkflow(int argc,char ** argv,const std::string & module){
  const char * configured=std::getenv("MPLUS_PYTHON");std::vector<std::string> arguments{configured?configured:"python3","-m",module};
  for(int i=2;i<argc;++i)arguments.push_back(argv[i]);std::vector<char *> raw;for(auto & a:arguments)raw.push_back(a.data());raw.push_back(nullptr);
#ifdef _WIN32
  _execvp(raw[0],raw.data());
#else
  execvp(raw[0],raw.data());
#endif
  throw UsageError("Workflow requires matching Mplus Python package; set MPLUS_PYTHON to its interpreter");
}

int PrintConfig(int argc, char ** argv)
{
  const Args args(argc, argv, { { "-c", "--config" }, { "-p", "--preset" } },
                  { "config", "preset", "threads", "seed", "backend" }, {});
  std::cout << mplus::ConfigJson(ResolveFromArgs(args, false)).dump(2) << std::endl;
  return EXIT_SUCCESS;
}

} // namespace

int main(int argc, char ** argv)
{
  const std::string command = argc > 1 ? argv[1] : "";
  try
  {
    if (command.empty())
    {
      std::cerr << kHelp;
      return 2;
    }
    if (command == "--help" || command == "-h" || command == "help")
    {
      std::cout << kHelp;
      return EXIT_SUCCESS;
    }
    if (command == "--version")
    {
      std::cout << "mplus " << kVersion << " (ITK " << ITK_VERSION_MAJOR << "." << ITK_VERSION_MINOR << "." << ITK_VERSION_PATCH << ", config schema "
                << mplus::kConfigSchema << " v" << mplus::kConfigVersion << ")" << std::endl;
      return EXIT_SUCCESS;
    }
    if(command=="capabilities"){std::cout<<mplus::CapabilitiesJson().dump(2)<<std::endl;return 0;}
    if(command=="schema"){std::cout<<mplus::ConfigurationSchema().dump(2)<<std::endl;return 0;}
    if(command=="calibrate")return PythonWorkflow(argc,argv,"mplus.calibration");
    if(command=="auto")return PythonWorkflow(argc,argv,"mplus.workflow");
    if(command=="transform")return TransformTools(argc,argv);
    if (command == "presets")
    {
      for (const auto & name : mplus::PresetNames())
        std::cout << name << std::endl;
      return EXIT_SUCCESS;
    }
    if (command == "register")
      return Register(argc, argv);
    if (command == "config")
      return PrintConfig(argc, argv);
    throw UsageError("unknown command '" + command + "'");
  }
  catch (const UsageError & e)
  {
    std::cerr << "mplus: " << e.what() << "\nRun 'mplus --help' for usage." << std::endl;
    return 2;
  }
  catch (const mplus::ConfigError & e)
  {
    std::cerr << "mplus: invalid configuration: " << e.what() << std::endl;
    return 2;
  }
  catch (const std::exception & e)
  {
    std::cerr << "mplus: error: " << e.what() << std::endl;
    return 1;
  }
}
