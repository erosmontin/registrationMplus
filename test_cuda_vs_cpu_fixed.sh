#!/bin/bash

################################################################################
# CPU vs CUDA Performance Comparison Test for Mplus v2.1
# 
# Purpose: Compare registration speed, quality and reliability between CPU and 
#          CUDA backends using real Dixon MRI data (C-5 and C-6)
################################################################################

set -e

# Use the CUDA-enabled build for both runs so the CPU and CUDA configurations
# differ only by the requested backend.
MPLUS_BIN="${MPLUS_BIN:-/data/PROJECTS/registrationSuite/build-cuda/bin/mplus}"

# Configuration
FIXED_IMAGE="/data/MYDATA/fulldixon-images/C-5/data/wo.nii"
MOVING_IMAGE="/data/MYDATA/fulldixon-images/C-6/data/wo.nii"
FIXED_LABELS="/data/MYDATA/fulldixon-images/C-5/data/roi.nii.gz"
MOVING_LABELS="/data/MYDATA/fulldixon-images/C-6/data/roi.nii.gz"

# Output directory
OUTPUT_DIR="${OUTPUT_DIR:-test_cuda_cpu_results_$(date +%Y%m%d_%H%M%S)}"
mkdir -p "$OUTPUT_DIR"

# Log file
MAIN_LOG="$OUTPUT_DIR/benchmark.log"

# Colors for terminal output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

echo "================================================================================"
echo "CPU vs CUDA Performance Comparison Test"
echo "================================================================================"
echo "Start time: $(date)"
echo "Output directory: $OUTPUT_DIR"
echo "Main log: $MAIN_LOG"
echo "================================================================================"
echo "" | tee -a "$MAIN_LOG"

# Check if mplus binary exists
if [ ! -x "$MPLUS_BIN" ]; then
    echo -e "${RED}ERROR: Mplus binary not found or not executable: $MPLUS_BIN${NC}"
    echo "Build with CUDA or set MPLUS_BIN to the CUDA-enabled mplus executable."
    exit 1
fi

echo -e "${BLUE}✓ mplus binary: $MPLUS_BIN${NC}" | tee -a "$MAIN_LOG"
echo "mplus version:" | tee -a "$MAIN_LOG"
"$MPLUS_BIN" --version 2>&1 | tee -a "$MAIN_LOG"
echo "" | tee -a "$MAIN_LOG"

# Verify input data
echo -e "${BLUE}Checking input data...${NC}" | tee -a "$MAIN_LOG"
for file in "$FIXED_IMAGE" "$MOVING_IMAGE" "$FIXED_LABELS" "$MOVING_LABELS"; do
    if [ ! -f "$file" ]; then
        echo -e "${RED}ERROR: Missing file: $file${NC}"
        exit 1
    fi
    size=$(ls -lh "$file" | awk '{print $5}')
    echo "  ✓ $file ($size)" | tee -a "$MAIN_LOG"
done
echo "" | tee -a "$MAIN_LOG"

# Fail before the expensive CPU run if this executable does not support CUDA.
if ! "$MPLUS_BIN" register "$FIXED_IMAGE" "$MOVING_IMAGE" \
    -o "$OUTPUT_DIR/cuda-preflight.nii.gz" \
    -t "$OUTPUT_DIR/cuda-preflight.h5" \
    --fixed-labels "$FIXED_LABELS" \
    --moving-labels "$MOVING_LABELS" \
    --backend cuda --dry-run > "$OUTPUT_DIR/cuda-preflight.log" 2>&1; then
    echo -e "${RED}ERROR: selected Mplus binary failed CUDA preflight.${NC}" | tee -a "$MAIN_LOG"
    cat "$OUTPUT_DIR/cuda-preflight.log" | tee -a "$MAIN_LOG"
    exit 1
fi
echo "CUDA backend preflight: passed" | tee -a "$MAIN_LOG"

################################################################################
# Test 1: CPU-only registration
################################################################################
echo -e "${YELLOW}=== TEST 1: CPU-only Registration ===${NC}" | tee -a "$MAIN_LOG"
echo "Start: $(date)" | tee -a "$MAIN_LOG"

CPU_OUTPUT="$OUTPUT_DIR/cpu_registration"
CPU_LOG="$OUTPUT_DIR/cpu_registration.log"
CPU_TFM="$CPU_OUTPUT.h5"
CPU_WARPED="${CPU_OUTPUT}_warped.nii.gz"

# Run CPU registration with timing
echo "Command: mplus register $FIXED_IMAGE $MOVING_IMAGE -o $CPU_WARPED -t $CPU_TFM --fixed-labels $FIXED_LABELS --moving-labels $MOVING_LABELS --backend cpu" | tee -a "$MAIN_LOG"
echo "" | tee -a "$MAIN_LOG"

time_start=$(date +%s%N)
if "$MPLUS_BIN" register "$FIXED_IMAGE" "$MOVING_IMAGE" \
    -o "$CPU_WARPED" \
    -t "$CPU_TFM" \
    --fixed-labels "$FIXED_LABELS" \
    --moving-labels "$MOVING_LABELS" \
    --backend cpu \
    > "$CPU_LOG" 2>&1; then
    CPU_STATUS=0
else
    CPU_STATUS=$?
fi
time_end=$(date +%s%N)
cpu_time=$(echo "scale=3; ($time_end - $time_start) / 1000000000" | bc)

echo "End: $(date)" | tee -a "$MAIN_LOG"
echo "CPU registration time: ${cpu_time}s" | tee -a "$MAIN_LOG"
echo "CPU exit status: $CPU_STATUS" | tee -a "$MAIN_LOG"
echo "" | tee -a "$MAIN_LOG"

################################################################################
# Test 2: CUDA registration
################################################################################
echo -e "${YELLOW}=== TEST 2: CUDA Registration ===${NC}" | tee -a "$MAIN_LOG"
echo "Start: $(date)" | tee -a "$MAIN_LOG"

CUDA_OUTPUT="$OUTPUT_DIR/cuda_registration"
CUDA_LOG="$OUTPUT_DIR/cuda_registration.log"
CUDA_TFM="$CUDA_OUTPUT.h5"
CUDA_WARPED="${CUDA_OUTPUT}_warped.nii.gz"

echo "Command: mplus register $FIXED_IMAGE $MOVING_IMAGE -o $CUDA_WARPED -t $CUDA_TFM --fixed-labels $FIXED_LABELS --moving-labels $MOVING_LABELS --backend cuda" | tee -a "$MAIN_LOG"
echo "" | tee -a "$MAIN_LOG"

# Run CUDA registration with timing
time_start=$(date +%s%N)
if "$MPLUS_BIN" register "$FIXED_IMAGE" "$MOVING_IMAGE" \
    -o "$CUDA_WARPED" \
    -t "$CUDA_TFM" \
    --fixed-labels "$FIXED_LABELS" \
    --moving-labels "$MOVING_LABELS" \
    --backend cuda \
    > "$CUDA_LOG" 2>&1; then
    CUDA_STATUS=0
else
    CUDA_STATUS=$?
fi
time_end=$(date +%s%N)
cuda_time=$(echo "scale=3; ($time_end - $time_start) / 1000000000" | bc)

echo "End: $(date)" | tee -a "$MAIN_LOG"
echo "CUDA registration time: ${cuda_time}s" | tee -a "$MAIN_LOG"
echo "CUDA exit status: $CUDA_STATUS" | tee -a "$MAIN_LOG"
echo "" | tee -a "$MAIN_LOG"

################################################################################
# Test 3: Results Comparison
################################################################################
echo -e "${YELLOW}=== TEST 3: Results Comparison ===${NC}" | tee -a "$MAIN_LOG"
echo "" | tee -a "$MAIN_LOG"

# Check process statuses and transformation outputs before comparing.
if [ "$CPU_STATUS" -eq 0 ] && [ "$CUDA_STATUS" -eq 0 ] && [ -s "$CPU_TFM" ] && [ -s "$CUDA_TFM" ]; then
    REGISTRATIONS_OK=1
    echo -e "${GREEN}✓ Both transformations completed successfully${NC}" | tee -a "$MAIN_LOG"
else
    REGISTRATIONS_OK=0
    echo -e "${RED}✗ One or both registrations may have failed${NC}" | tee -a "$MAIN_LOG"
    [ "$CPU_STATUS" -eq 0 ] || echo "  CPU command failed with status $CPU_STATUS" | tee -a "$MAIN_LOG"
    [ "$CUDA_STATUS" -eq 0 ] || echo "  CUDA command failed with status $CUDA_STATUS" | tee -a "$MAIN_LOG"
    if [ ! -f "$CPU_TFM" ]; then
        echo "  CPU transform missing: $CPU_TFM" | tee -a "$MAIN_LOG"
    fi
    if [ ! -f "$CUDA_TFM" ]; then
        echo "  CUDA transform missing: $CUDA_TFM" | tee -a "$MAIN_LOG"
    fi
fi
echo "" | tee -a "$MAIN_LOG"

# Timing comparison
echo "Timing Summary:" | tee -a "$MAIN_LOG"
echo "  CPU time:  ${cpu_time}s" | tee -a "$MAIN_LOG"
echo "  CUDA time: ${cuda_time}s" | tee -a "$MAIN_LOG"

if [ "$REGISTRATIONS_OK" -eq 1 ] && (( $(echo "$cuda_time < $cpu_time" | bc -l) )); then
    speedup=$(echo "scale=2; $cpu_time / $cuda_time" | bc)
    echo -e "${GREEN}  CUDA is ${speedup}x faster${NC}" | tee -a "$MAIN_LOG"
elif [ "$REGISTRATIONS_OK" -eq 1 ] && (( $(echo "$cuda_time > $cpu_time" | bc -l) )); then
    slowdown=$(echo "scale=2; $cuda_time / $cpu_time" | bc)
    echo -e "${RED}  CUDA is ${slowdown}x slower${NC}" | tee -a "$MAIN_LOG"
elif [ "$REGISTRATIONS_OK" -eq 1 ]; then
    echo "  CUDA and CPU took similar time" | tee -a "$MAIN_LOG"
else
    echo "  Speed comparison unavailable: both registrations must succeed and write transforms." | tee -a "$MAIN_LOG"
fi
echo "" | tee -a "$MAIN_LOG"

# Log file analysis
echo "Log File Analysis:" | tee -a "$MAIN_LOG"
echo "  CPU log: $CPU_LOG" | tee -a "$MAIN_LOG"
echo "  CUDA log: $CUDA_LOG" | tee -a "$MAIN_LOG"
echo "" | tee -a "$MAIN_LOG"

echo "  CPU log last 30 lines:" | tee -a "$MAIN_LOG"
tail -30 "$CPU_LOG" | sed 's/^/    /' | tee -a "$MAIN_LOG"
echo "" | tee -a "$MAIN_LOG"

echo "  CUDA log last 30 lines:" | tee -a "$MAIN_LOG"
tail -30 "$CUDA_LOG" | sed 's/^/    /' | tee -a "$MAIN_LOG"
echo "" | tee -a "$MAIN_LOG"

################################################################################
# Summary
################################################################################
echo "================================================================================"
if [ "$REGISTRATIONS_OK" -eq 1 ]; then
    echo -e "${GREEN}✓ Benchmark Complete${NC}"
else
    echo -e "${RED}✗ Benchmark incomplete; no speed comparison is valid.${NC}"
fi
echo "================================================================================"
if [ "$REGISTRATIONS_OK" -ne 1 ]; then
    exit 1
fi
echo "Results saved to: $OUTPUT_DIR"
echo "" | tee -a "$MAIN_LOG"
echo "Files:" | tee -a "$MAIN_LOG"
echo "  - $MAIN_LOG (this summary)" | tee -a "$MAIN_LOG"
echo "  - $CPU_LOG (CPU registration log)" | tee -a "$MAIN_LOG"
echo "  - $CUDA_LOG (CUDA registration log)" | tee -a "$MAIN_LOG"
echo "  - $CPU_TFM (CPU output transformation)" | tee -a "$MAIN_LOG"
echo "  - $CUDA_TFM (CUDA output transformation)" | tee -a "$MAIN_LOG"
if [ -f "$CPU_WARPED" ]; then
    echo "  - $CPU_WARPED (CPU warped image)" | tee -a "$MAIN_LOG"
fi
if [ -f "$CUDA_WARPED" ]; then
    echo "  - $CUDA_WARPED (CUDA warped image)" | tee -a "$MAIN_LOG"
fi
echo "" | tee -a "$MAIN_LOG"
echo "To analyze results:" | tee -a "$MAIN_LOG"
echo "  python3 analyze_cuda_cpu_results.py \"$OUTPUT_DIR\"" | tee -a "$MAIN_LOG"
echo "" | tee -a "$MAIN_LOG"
echo "End time: $(date)" | tee -a "$MAIN_LOG"
echo "================================================================================"
