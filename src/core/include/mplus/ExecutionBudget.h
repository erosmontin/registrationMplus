#pragma once
#include <nlohmann/json.hpp>
#include <chrono>
#include <cmath>
#include <fstream>
#include <memory>
#include <stdexcept>
#if defined(__linux__)
#include <unistd.h>
#endif
namespace mplus {
struct ExecutionLimits {
  bool enabled=false;
  unsigned maximumAttempts=32;
  unsigned long maximumEvaluations=0;
  double maximumSeconds=0;
  std::size_t maximumRSSBytes=0;
  void Validate()const {
    if(!maximumAttempts||maximumAttempts>256||!std::isfinite(maximumSeconds)||maximumSeconds<0)
      throw std::invalid_argument("budget requires maximum_attempts 1..256 and nonnegative finite maximum_seconds");
#if !defined(__linux__)
    if(enabled&&maximumRSSBytes)throw std::invalid_argument("budget maximum_rss_bytes needs Linux; use owner process watchdog elsewhere");
#endif
  }
};
struct BudgetExhausted:std::runtime_error {using std::runtime_error::runtime_error;};
class ExecutionBudget {
  ExecutionLimits limits;
  std::chrono::steady_clock::time_point started=std::chrono::steady_clock::now();
  unsigned attempts=0;
  unsigned long evaluations=0;
  std::size_t observedRSS=0;
  std::string reason;
public:
  explicit ExecutionBudget(ExecutionLimits l):limits(l){limits.Validate();}
  double Seconds()const{return std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();}
  void Check(){
    if(!reason.empty())throw BudgetExhausted(reason);
#if defined(__linux__)
    if(limits.maximumRSSBytes){std::ifstream file("/proc/self/statm");std::size_t pages=0,resident=0;if(!(file>>pages>>resident))throw std::runtime_error("cannot read RSS for execution budget");observedRSS=std::max(observedRSS,resident*std::size_t(sysconf(_SC_PAGESIZE)));}
#endif
    if(limits.maximumSeconds&&Seconds()>=limits.maximumSeconds)reason="global wall-time budget exhausted";
    if(limits.maximumRSSBytes&&observedRSS>limits.maximumRSSBytes)reason="global RSS budget exhausted";
    if(!reason.empty())throw BudgetExhausted(reason);
  }
  void Attempt(){Check();if(attempts>=limits.maximumAttempts){reason="global attempt budget exhausted";throw BudgetExhausted(reason);}++attempts;}
  void Evaluation(){Check();if(limits.maximumEvaluations&&evaluations>=limits.maximumEvaluations){reason="global metric-evaluation budget exhausted";throw BudgetExhausted(reason);}++evaluations;}
  auto Report()const{const bool drainOverrun=limits.maximumSeconds&&Seconds()>=limits.maximumSeconds;return nlohmann::ordered_json{{"attempts",attempts},{"metric_calls",evaluations},{"seconds",Seconds()},{"observed_rss_bytes",limits.maximumRSSBytes?nlohmann::ordered_json(observedRSS):nlohmann::ordered_json(nullptr)},
    {"exhausted",!reason.empty()||drainOverrun},{"reason",reason.empty()&&drainOverrun?"wall budget exceeded during finalization/drain":reason},{"enforcement","cooperative before metric calls, fit iterations, attempts and QC; not a hard allocation/deadline guarantee"},
    {"evaluation_units","top-level RegularizedMetric calls, two per joint objective; internal legacy finite differences/balancing/setup are not individual calls"},
    {"resource_limits","history count/bytes shared by root recorder; CUDA limits per context, not aggregate VRAM; use owner watchdog for hard process limits"}};}
};
inline thread_local std::shared_ptr<ExecutionBudget> activeExecutionBudget;
inline thread_local unsigned metricBudgetDepth=0;
struct ExecutionBudgetScope {
  std::shared_ptr<ExecutionBudget> previous=activeExecutionBudget;
  bool owner=false;
  explicit ExecutionBudgetScope(const ExecutionLimits & limits){limits.Validate();if(!previous&&limits.enabled){activeExecutionBudget=std::make_shared<ExecutionBudget>(limits);owner=true;}}
  ~ExecutionBudgetScope(){activeExecutionBudget=previous;}
};
inline void CheckExecutionBudget(){if(activeExecutionBudget)activeExecutionBudget->Check();}
struct MetricBudgetScope {
  MetricBudgetScope(){if(!metricBudgetDepth&&activeExecutionBudget)activeExecutionBudget->Evaluation();++metricBudgetDepth;}
  ~MetricBudgetScope(){--metricBudgetDepth;}
};
}
