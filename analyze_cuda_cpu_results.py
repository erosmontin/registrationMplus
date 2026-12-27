#!/usr/bin/env python3
"""
Analyze CPU vs CUDA registration results.

Compares timing, numerical correctness, and resource usage between CPU and CUDA.
"""

import json
import os
import sys
import re
from pathlib import Path
from datetime import datetime

def parse_log_file(log_path):
    """Extract timing and resource info from registration log."""
    if not os.path.exists(log_path):
        return None
    
    results = {
        'file': log_path,
        'execution_time': None,
        'memory_peak': None,
        'gpu_memory': None,
        'metric_values': {},
        'iterations': None,
        'status': 'unknown',
    }
    
    with open(log_path, 'r') as f:
        content = f.read()
        
        # Look for timing info
        # Format: "0.254 s" or "254 ms"
        time_match = re.search(r'(\d+\.\d+)\s*s(?:\s|$)', content)
        if time_match:
            results['execution_time'] = float(time_match.group(1))
        
        # Look for VRAM usage
        vram_match = re.search(r'CUDA.*?(\d+)\s*MB|owned.*?(\d+)\s*bytes', content)
        if vram_match:
            if vram_match.group(1):
                results['gpu_memory'] = int(vram_match.group(1))
            elif vram_match.group(2):
                results['gpu_memory'] = int(vram_match.group(2)) / (1024**2)
        
        # Look for metric values
        for metric in ['MI', 'NGF', 'MSE', 'GD', 'Label']:
            pattern = rf'{metric}.*?value\s*=\s*([-\d.e+-]+)'
            match = re.search(pattern, content)
            if match:
                results['metric_values'][metric] = float(match.group(1))
        
        # Check for success/failure
        if 'success' in content.lower() or 'completed' in content.lower():
            results['status'] = 'completed'
        elif 'failed' in content.lower() or 'error' in content.lower():
            results['status'] = 'failed'
        elif 'Too many iterations' in content:
            results['status'] = 'completed (iteration limit)'
        
        # Count iterations
        iter_match = re.search(r'Iterations\s*=\s*(\d+)', content)
        if iter_match:
            results['iterations'] = int(iter_match.group(1))
    
    return results

def main():
    output_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('test_cuda_cpu_results')
    
    if not output_dir.exists():
        print("❌ Results directory not found: test_cuda_cpu_results/")
        print("Run test_cuda_vs_cpu.sh first to generate results.")
        sys.exit(1)
    
    print("=" * 80)
    print("CPU vs CUDA Performance Analysis")
    print("=" * 80)
    print()
    
    # Parse logs
    cpu_log = output_dir / 'cpu_registration.log'
    cuda_log = output_dir / 'cuda_registration.log'
    
    cpu_results = parse_log_file(str(cpu_log))
    cuda_results = parse_log_file(str(cuda_log))
    
    if not cpu_results:
        print("❌ CPU log not found or empty")
        sys.exit(1)
    
    if not cuda_results:
        print("❌ CUDA log not found or empty")
        sys.exit(1)

    summary_path = output_dir / 'benchmark.log'
    summary = summary_path.read_text() if summary_path.exists() else ''
    cpu_status = re.search(r'CPU exit status:\s*(\d+)', summary)
    cuda_status = re.search(r'CUDA exit status:\s*(\d+)', summary)
    cpu_wall_time = re.search(r'CPU registration time:\s*([\d.]+)s', summary)
    cuda_wall_time = re.search(r'CUDA registration time:\s*([\d.]+)s', summary)
    cpu_transform = output_dir / 'cpu_registration.h5'
    cuda_transform = output_dir / 'cuda_registration.h5'
    valid_comparison = (
        cpu_status is not None
        and cuda_status is not None
        and cpu_status.group(1) == '0'
        and cuda_status.group(1) == '0'
        and cpu_transform.is_file()
        and cpu_transform.stat().st_size > 0
        and cuda_transform.is_file()
        and cuda_transform.stat().st_size > 0
    )

    print("EXECUTION RESULTS")
    print("-" * 80)
    print(f"CPU Status:  {'success' if cpu_status and cpu_status.group(1) == '0' else cpu_results['status']}")
    print(f"CUDA Status: {'success' if cuda_status and cuda_status.group(1) == '0' else cuda_results['status']}")
    print()
    
    # Timing comparison
    print("TIMING COMPARISON")
    print("-" * 80)
    if valid_comparison and cpu_wall_time and cuda_wall_time:
        cpu_t = float(cpu_wall_time.group(1))
        cuda_t = float(cuda_wall_time.group(1))
        print(f"CPU time:   {cpu_t:.2f} seconds")
        print(f"CUDA time:  {cuda_t:.2f} seconds")

        if cuda_t < cpu_t:
            speedup = cpu_t / cuda_t
            print(f"Speedup:    {speedup:.2f}x faster on CUDA ✓")
        else:
            slowdown = cuda_t / cpu_t
            print(f"Slowdown:   {slowdown:.2f}x slower on CUDA ✗")
    elif not valid_comparison:
        print("CPU/CUDA wall times are not comparable for this run.")
        print("Speed comparison unavailable: both processes must succeed and write transforms.")
    else:
        print("Wall times unavailable in the benchmark summary.")
    print()

    # Memory comparison
    print("MEMORY USAGE")
    print("-" * 80)
    if cpu_results['gpu_memory']:
        print(f"CPU GPU memory: {cpu_results['gpu_memory']:.1f} MB")
    else:
        print("CPU GPU memory: Not allocated")
    
    if cuda_results['gpu_memory']:
        print(f"CUDA GPU memory: {cuda_results['gpu_memory']:.1f} MB")
    else:
        print("CUDA GPU memory: Not found in log")
    print()
    
    # Metric values
    print("METRIC VALUES (Last evaluation)")
    print("-" * 80)
    all_metrics = set(cpu_results['metric_values'].keys() | cuda_results['metric_values'].keys())
    
    if all_metrics:
        for metric in sorted(all_metrics):
            cpu_val = cpu_results['metric_values'].get(metric, 'N/A')
            cuda_val = cuda_results['metric_values'].get(metric, 'N/A')
            
            if isinstance(cpu_val, float) and isinstance(cuda_val, float):
                diff = abs(cpu_val - cuda_val)
                print(f"{metric:10s} CPU: {cpu_val:12.6f}  CUDA: {cuda_val:12.6f}  Diff: {diff:.2e}")
            else:
                print(f"{metric:10s} CPU: {cpu_val}  CUDA: {cuda_val}")
    else:
        print("No metric values found in logs")
    print()
    
    # Iterations
    print("CONVERGENCE")
    print("-" * 80)
    if cpu_results['iterations']:
        print(f"CPU iterations:  {cpu_results['iterations']}")
    else:
        print("CPU iterations:  Not found")
    
    if cuda_results['iterations']:
        print(f"CUDA iterations: {cuda_results['iterations']}")
    else:
        print("CUDA iterations: Not found")
    print()
    
    # Summary
    print("=" * 80)
    print("SUMMARY")
    print("=" * 80)
    
    if not valid_comparison:
        print("⚠️  No valid CPU/CUDA comparison. Check exit statuses, transforms and logs.")
    else:
        print("✓ Both registrations completed successfully.")
    
    if valid_comparison and cpu_results['execution_time'] and cuda_results['execution_time']:
        cpu_t = cpu_results['execution_time']
        cuda_t = cuda_results['execution_time']
        
        if cuda_t < cpu_t:
            print(f"✓ CUDA is faster: {cpu_t/cuda_t:.2f}x speedup")
        else:
            print(f"✗ CUDA is slower: {cuda_t/cpu_t:.2f}x slowdown")
    
    print()
    print("Log files:")
    print(f"  CPU:  {cpu_log}")
    print(f"  CUDA: {cuda_log}")
    print()
    print(f"Full logs available in: {output_dir}/")

if __name__ == '__main__':
    main()
