#pragma once

// CUDA-free public declarations: CPU consumers do not need toolkit headers.
#include <cstddef>
#include <memory>
#include <mutex>
#include <string>

namespace mplus { namespace cuda {
struct Options
{
  int device = 0;
  std::size_t memoryLimitBytes = 0; // zero: CUDA allocation limit, no application cap
};
struct Statistics
{
  std::string deviceName;
  int device = -1;
  int computeMajor=0,computeMinor=0,runtimeVersion=0,driverVersion=0;
  std::size_t totalDeviceBytes=0,freeDeviceBytesAtInitialization=0;
  std::size_t peakOwnedBytes = 0, uploadedBytes = 0, downloadedBytes = 0;
  unsigned long allocations = 0, evaluations = 0;
  double uploadMS = 0, computeMS = 0, downloadMS = 0;
};

// One context per metric/level. No mutable global pool or default-stream work.
class Context
{
public:
  explicit Context(Options options = {});
  ~Context();
  Context(const Context &) = delete;
  Context & operator=(const Context &) = delete;
  void RequireMemory(std::size_t bytes) const; // application cap and current free VRAM/headroom
  void * Allocate(std::size_t bytes);
  void Upload(void * destination, const void * source, std::size_t bytes);
  void Download(void * destination, const void * source, std::size_t bytes);
  void Synchronize();
  void * Stream() const;
  const Statistics & Stats() const;
  void Mark(unsigned int phase); // events: before upload, after upload/compute/download
  void FinishEvaluation();
  std::unique_lock<std::mutex> Acquire(); // concurrent use of a context is an error
  class DeviceScope
  {
  public:
    explicit DeviceScope(int device);
    ~DeviceScope();
  private:
    int m_Previous = -1;
  };
private:
  struct Impl;
  std::unique_ptr<Impl> m_Impl;
};
std::size_t CheckedBytes(std::size_t count, std::size_t elementSize);
} }
