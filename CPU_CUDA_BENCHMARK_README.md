# CPU vs CUDA Performance Benchmark

This benchmark compares CPU and CUDA performance for Mplus v2.1 using real Dixon MRI data (C-5 and C-6).

## Quick Start

```bash
cd /data/PROJECTS/registrationSuite

# 1. Run the benchmark (20-60 minutes)
./test_cuda_vs_cpu.sh

# 2. Analyze the results
python3 analyze_cuda_cpu_results.py
```

## What It Does

The benchmark performs three-stage registration on C-5→C-6:

1. **Similarity (7-DOF)** - Rigid + scaling registration
   - Metric: Mattes Mutual Information (MI)
   - Levels: 3-level multi-resolution coarse-to-fine
   - Iterations: 100

2. **B-spline 32mm** - Coarse deformation registration
   - Metrics: MI + NGF (Normalized Gradient Fields)
   - Grid spacing: 32mm
   - Levels: 2-level multi-resolution
   - Iterations: 100

3. **B-spline 16mm** - Fine deformation registration (refining 32mm grid)
   - Metrics: MI + NGF
   - Grid spacing: 16mm (refined from 32mm)
   - Levels: 2-level multi-resolution
   - Iterations: 100

**Total expected runtime:**
- CPU-only: 30-45 minutes
- CUDA: 15-45 minutes (depending on GPU)
- Both: 50-90 minutes total

## Input Data

| Component | Path |
|-----------|------|
| Fixed image | `/data/MYDATA/fulldixon-images/C-5/data/wo.nii` (32 MB) |
| Moving image | `/data/MYDATA/fulldixon-images/C-6/data/wo.nii` (32 MB) |
| Fixed ROI | `/data/MYDATA/fulldixon-images/C-5/data/roi.nii.gz` |
| Moving ROI | `/data/MYDATA/fulldixon-images/C-6/data/roi.nii.gz` |

## Output Files

Results are saved in `test_cuda_cpu_results/`:

```
test_cuda_cpu_results/
├── benchmark.log                 # Main summary with timing comparison
├── cpu_registration.log          # Detailed CPU registration log
├── cuda_registration.log         # Detailed CUDA registration log
├── cpu_config.json              # CPU registration configuration
├── cuda_config.json             # CUDA registration configuration
├── cpu_registration.tfm         # CPU output transformation
└── cuda_registration.tfm        # CUDA output transformation
```

## Analysis Script

The `analyze_cuda_cpu_results.py` script extracts key metrics:

- **Execution time** (seconds)
- **GPU memory usage** (MB)
- **Metric values** (MI, NGF, MSE, etc.)
- **Convergence** (iterations to termination)
- **Status** (completed, failed, etc.)

Run after the benchmark completes:

```bash
python3 analyze_cuda_cpu_results.py
```

## Expected Results

### Best Case (GPU Faster)
```
Timing:
  CPU time:   1200.50 seconds
  CUDA time:  450.25 seconds
  Speedup:    2.67x faster on CUDA
```

### Likely Case (GPU Slower)
```
Timing:
  CPU time:   1200.50 seconds
  CUDA time:  1850.75 seconds
  Slowdown:   1.54x slower on CUDA
```

### Why GPU Might Be Slower

1. **Memory transfer overhead** - Copying images to/from GPU
2. **MI bottleneck** - Mutual Information histogram is CPU-heavy
3. **Synchronization costs** - GPU + CPU mixed work in same iteration
4. **Small image size** - GPU advantage scales with larger images

## Reliability Check

Both registrations should produce:
- Similar final metric values (MI, NGF, etc.)
- Reasonable convergence behavior
- Valid output transformations

Large differences in metric values would indicate:
- Numerical precision issues
- Different execution paths
- Bug in CUDA implementation

## Running in Background

If you want to run while doing other work:

```bash
# Run in background with logging
nohup ./test_cuda_vs_cpu.sh > benchmark_output.txt 2>&1 &

# Check progress
tail -f benchmark_output.txt

# Check process
ps aux | grep test_cuda
```

## Troubleshooting

### "mplus binary not found"
- Rebuild v2.1-dev: `cd /data/PROJECTS/registrationSuite && mkdir -p build-benchmark && cd build-benchmark && cmake ../src && make install`
- Or ensure `build-integrate` is in PATH

### CUDA test fails but CPU succeeds
- Likely a GPU driver issue or CUDA not installed
- Check: `nvidia-smi` (should show GPU info)
- Try: `mplus register --help | grep cuda`

### Both tests take very long (>2 hours)
- C-5/C-6 are high-resolution images (expect 50-90 minutes)
- System might be under heavy load
- Check: `top` or `nvidia-smi` for resource usage

### Memory issues (out of memory)
- Reduce image resolution (crop or downsample first)
- Or reduce iterations in configuration JSON

## Notes

- Registration output transformations are saved (`.tfm` files)
- Configurations are saved for reproducibility
- Full logs are preserved for detailed analysis
- Results are independent (one doesn't affect the other)

## Questions?

Check the logs in `test_cuda_cpu_results/`:
- `benchmark.log` - Summary
- `cpu_registration.log` - CPU details
- `cuda_registration.log` - CUDA details

Look at `register --help` for more options:
```bash
mplus register --help
```

