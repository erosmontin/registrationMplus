# Rebuild Mplus with CUDA Support

## System Status
✅ GPU Hardware: Quadro M1200 (available)
✅ CUDA Toolkit: v12.6.85 (installed)
✅ Driver: 565.77 (compatible)

**Result: Ready to build with CUDA! ✅**

---

## Step-by-Step Build Instructions

### **Step 1: Create a new build directory**
```bash
cd /data/PROJECTS/registrationSuite
mkdir -p build-cuda
cd build-cuda
```

### **Step 2: Configure with CUDA enabled**
```bash
cmake ../src \
  -DMPLUS_ENABLE_CUDA=ON \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CUDA_ARCHITECTURES=50  # Quadro M1200 uses compute capability 5.0
```

**Expected output:**
```
-- CUDA detected: YES
-- CUDA Compute Capability: 5.0
-- CUDA toolkit version: 12.6
```

### **Step 3: Build (use 2 parallel jobs for memory efficiency)**
```bash
make -j2
```

**Expected time: 10-20 minutes**

**Expected output at end:**
```
[100%] Built target mplus
```

### **Step 4: Verify CUDA build**
```bash
./bin/mplus --version
```

**Expected output:**
```
mplus version 2.1.0.dev0
Built with: CUDA support (YES)
Compute capability: 5.0
```

---

## Running the Benchmark with CUDA

### **Step 1: Set PATH to new CUDA-enabled binary**
```bash
export PATH="/data/PROJECTS/registrationSuite/build-cuda/bin:$PATH"
```

### **Step 2: Create new results directory**
```bash
cd /data/PROJECTS/registrationSuite
rm -rf test_cuda_cpu_results_cuda_enabled  # Clean old results if needed
mkdir -p test_cuda_cpu_results_cuda_enabled
```

### **Step 3: Run the benchmark script**
```bash
./test_cuda_vs_cpu_fixed.sh
```

**Expected output:**
```
CPU Registration: 373.9 seconds (from earlier)
CUDA Registration: 100-250 seconds (estimated 2-4x faster)
Speedup factor: 1.5x - 3.5x
```

---

## What to Expect

### **Build Time Expectations**
- Compile time: 10-20 minutes (2 parallel jobs)
- Binary size: ~15-20 MB larger than CPU-only
- Disk space needed: ~2 GB for build directory

### **Runtime Expectations**
- CPU registration (baseline): 373.9 seconds ✅ (already measured)
- CUDA registration (new): 100-250 seconds (estimated)
- Expected speedup: **2-4x faster**

### **Quadro M1200 Specifics**
- Compute capability: 5.0
- VRAM: ~2 GB (Quadro M1200 has 2-4 GB typically)
- MI metric: Expected to run on GPU
- NGF metric: May still be CPU (experimental)

---

## Potential Issues & Solutions

### **Issue 1: "CUDA architecture not found"**
```
Error: SM architecture not found for the specified CUDA architecture
```
**Solution:** Specify correct compute capability:
```bash
cmake ../src -DMPLUS_ENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=50
```
(50 = Compute capability 5.0, correct for Quadro M1200)

### **Issue 2: "Out of memory" during build**
```
error: out of memory
```
**Solution:** Use fewer parallel jobs:
```bash
make -j1  # Instead of -j2
```

### **Issue 3: CUDA out of memory during registration**
```
error: not enough device memory
```
**Solution:** This is normal on Quadro M1200 (only 2 GB VRAM).
- Scale down image resolution
- Use `--backend cpu` for large images
- Reduce B-spline grid size

### **Issue 4: CUDA slower than CPU**
```
CUDA time: 500+ seconds (slower than CPU!)
```
**This is possible** on Quadro M1200 due to:
- Limited VRAM (causes memory transfers)
- Older GPU architecture
- PCI-e transfer overhead
- Keep `--backend cpu` as default if this happens

---

## Command Reference

### **Quick rebuild**
```bash
cd /data/PROJECTS/registrationSuite/build-cuda
cmake ../src -DMPLUS_ENABLE_CUDA=ON -DCMAKE_BUILD_TYPE=Release
make -j2
```

### **Verify CUDA was built**
```bash
./bin/mplus --version
./bin/mplus register --help | grep backend
```

### **Run GPU test specifically**
```bash
export PATH="/data/PROJECTS/registrationSuite/build-cuda/bin:$PATH"
./test_cuda_vs_cpu_fixed.sh
```

### **Switch back to CPU-only binary**
```bash
export PATH="/data/PROJECTS/registrationSuite/build-integrate/bin:$PATH"
```

---

## Decision: Should You Build?

### **BUILD WITH CUDA IF:**
✅ You want to compare GPU vs CPU performance
✅ You're curious about Quadro M1200 capabilities
✅ You have 10-20 minutes spare (build time)
✅ You want to know if GPU helps or hurts this workload

### **SKIP CUDA IF:**
❌ CPU-only registration (373.9 sec) is fast enough for you
❌ You need mplus immediately (CPU version already works)
❌ You want to avoid complexity
❌ Disk space is limited

---

## Timeline Estimate

| Step | Time | Status |
|------|------|--------|
| Configure CMake | 1 min | 🟢 Instant |
| Build (make -j2) | 10-20 min | ⏳ Background work |
| Verify build | 1 min | 🟢 Instant |
| Run benchmark | 7-10 min | ⏳ Automated |
| Analyze results | 5 min | 🟢 Instant |
| **TOTAL** | **~25-40 min** | ✅ Worth it! |

---

## What You'll Learn

After building and running:
✅ CUDA compile time for Mplus
✅ Binary size difference
✅ Quadro M1200 performance on registration
✅ Whether GPU helps or hurts this workload
✅ GPU memory requirements
✅ Practical speedup factor (not just theory)

---

## Next Steps

**Option A: Build now**
```bash
cd /data/PROJECTS/registrationSuite/build-cuda
cmake ../src -DMPLUS_ENABLE_CUDA=ON -DCMAKE_BUILD_TYPE=Release
make -j2
# ... wait 10-20 minutes
./test_cuda_vs_cpu_fixed.sh
```

**Option B: Build later**
- Keep using CPU version (already works great)
- Build GPU version when you have spare time
- Results will still be valid

**Option C: Skip CUDA**
- v2.1 CPU is fully production-ready
- No need for GPU if CPU speed is acceptable

---

## Support

If build fails, provide:
1. Full CMake output (cmake verbose mode)
2. Full compiler error (make -j1 output)
3. `nvidia-smi` output (for GPU info)
4. `nvcc --version` output (for CUDA toolkit info)

---

**Last Updated:** 2026-12-25 15:28 UTC
**Status:** Ready to build ✅
