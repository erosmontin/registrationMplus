#include "Execution.h"
#include <cuda_runtime.h>
#include <limits>
#include <algorithm>
#include <stdexcept>
#include <vector>

namespace mplus { namespace cuda {
namespace {
void Check(cudaError_t error, const char * operation)
{
  if (error != cudaSuccess)
  {
    const std::string message=std::string("CUDA ")+operation+": "+cudaGetErrorString(error);
    // Consume this failed runtime call's thread-local error. Otherwise an auto
    // initialization fallback can poison a later successful context/kernel launch.
    cudaGetLastError();
    throw std::runtime_error(message);
  }
}
}
std::size_t CheckedBytes(std::size_t count, std::size_t elementSize)
{
  if (elementSize && count > std::numeric_limits<std::size_t>::max() / elementSize)
    throw std::overflow_error("CUDA buffer size overflow");
  return count * elementSize;
}
struct Context::Impl
{
  Options options;
  Statistics stats;
  cudaStream_t stream = nullptr;
  cudaEvent_t events[4]{};
  std::vector<void *> buffers;
  std::mutex mutex;
  ~Impl()
  {
    if (stats.device < 0) return;
    int previous = -1;
    cudaGetDevice(&previous);
    cudaSetDevice(stats.device);
    if (stream) cudaStreamSynchronize(stream);
    for (auto p : buffers) cudaFree(p);
    for (auto e : events) if (e) cudaEventDestroy(e);
    if (stream) cudaStreamDestroy(stream);
    if (previous >= 0) cudaSetDevice(previous);
  }
};
Context::DeviceScope::DeviceScope(int device)
{
  Check(cudaGetDevice(&m_Previous), "get current device");
  Check(cudaSetDevice(device), "select device");
}
Context::DeviceScope::~DeviceScope() { if (m_Previous >= 0) cudaSetDevice(m_Previous); }
Context::Context(Options options) : m_Impl(new Impl)
{
  if (options.device < 0) throw std::invalid_argument("CUDA device must be nonnegative");
  DeviceScope scope(options.device);
  cudaDeviceProp properties{};
  Check(cudaGetDeviceProperties(&properties, options.device), "device properties");
  m_Impl->options = options;
  m_Impl->stats.device = options.device;
  m_Impl->stats.deviceName = properties.name;
  if(properties.major<3 || properties.warpSize!=32 || properties.maxThreadsPerBlock<128)
    throw std::runtime_error("CUDA device lacks required shuffle/warp/block capabilities");
  m_Impl->stats.computeMajor=properties.major;m_Impl->stats.computeMinor=properties.minor;
  std::size_t freeBytes,totalBytes;Check(cudaMemGetInfo(&freeBytes,&totalBytes),"available VRAM");
  m_Impl->stats.totalDeviceBytes=totalBytes;m_Impl->stats.freeDeviceBytesAtInitialization=freeBytes;
  Check(cudaRuntimeGetVersion(&m_Impl->stats.runtimeVersion),"runtime version");
  Check(cudaDriverGetVersion(&m_Impl->stats.driverVersion),"driver version");
  Check(cudaStreamCreateWithFlags(&m_Impl->stream, cudaStreamNonBlocking), "create stream");
  for (auto & event : m_Impl->events) Check(cudaEventCreate(&event), "create event");
}
Context::~Context() = default;
void Context::RequireMemory(std::size_t bytes) const
{
  DeviceScope scope(m_Impl->stats.device);
  const auto used=m_Impl->stats.peakOwnedBytes;
  if(bytes>std::numeric_limits<std::size_t>::max()-used ||
     (m_Impl->options.memoryLimitBytes && (used>m_Impl->options.memoryLimitBytes || bytes>m_Impl->options.memoryLimitBytes-used)))
    throw std::runtime_error("CUDA context memory limit exceeded");
  std::size_t freeBytes,totalBytes;Check(cudaMemGetInfo(&freeBytes,&totalBytes),"available VRAM");
  const auto reserve=std::max<std::size_t>(64*1024*1024,std::min<std::size_t>(256*1024*1024,totalBytes/20));
  if(freeBytes<reserve || bytes>freeBytes-reserve)
    throw std::runtime_error("CUDA insufficient free VRAM with conservative headroom");
}
void * Context::Allocate(std::size_t bytes)
{
  if(!bytes)return nullptr;
  DeviceScope scope(m_Impl->stats.device);
  RequireMemory(bytes);
  void * pointer = nullptr;
  Check(cudaMalloc(&pointer, bytes), "allocate resident buffer");
  try { m_Impl->buffers.push_back(pointer); }
  catch (...) { cudaFree(pointer); throw; }
  m_Impl->stats.peakOwnedBytes += bytes;
  ++m_Impl->stats.allocations;
  return pointer;
}
void Context::Upload(void * to, const void * from, std::size_t bytes)
{
  if (!bytes) return;
  DeviceScope scope(m_Impl->stats.device);
  Check(cudaMemcpyAsync(to, from, bytes, cudaMemcpyHostToDevice, m_Impl->stream), "upload");
  m_Impl->stats.uploadedBytes += bytes;
}
void Context::Download(void * to, const void * from, std::size_t bytes)
{
  if (!bytes) return;
  DeviceScope scope(m_Impl->stats.device);
  Check(cudaMemcpyAsync(to, from, bytes, cudaMemcpyDeviceToHost, m_Impl->stream), "download");
  m_Impl->stats.downloadedBytes += bytes;
}
void Context::Synchronize() { DeviceScope scope(m_Impl->stats.device); Check(cudaStreamSynchronize(m_Impl->stream), "stream completion"); }
void * Context::Stream() const { return m_Impl->stream; }
const Statistics & Context::Stats() const { return m_Impl->stats; }
std::unique_lock<std::mutex> Context::Acquire()
{
  std::unique_lock<std::mutex> lock(m_Impl->mutex, std::try_to_lock);
  if (!lock.owns_lock()) throw std::runtime_error("CUDA context is already in use");
  return lock;
}
void Context::Mark(unsigned int phase)
{
  if (phase >= 4) throw std::invalid_argument("CUDA timing phase");
  DeviceScope scope(m_Impl->stats.device);
  Check(cudaEventRecord(m_Impl->events[phase], m_Impl->stream), "record event");
}
void Context::FinishEvaluation()
{
  DeviceScope scope(m_Impl->stats.device);
  Synchronize();
  float ms;
  Check(cudaEventElapsedTime(&ms,m_Impl->events[0],m_Impl->events[1]), "upload timing"); m_Impl->stats.uploadMS += ms;
  Check(cudaEventElapsedTime(&ms,m_Impl->events[1],m_Impl->events[2]), "compute timing"); m_Impl->stats.computeMS += ms;
  Check(cudaEventElapsedTime(&ms,m_Impl->events[2],m_Impl->events[3]), "download timing"); m_Impl->stats.downloadMS += ms;
  ++m_Impl->stats.evaluations;
}
} }
