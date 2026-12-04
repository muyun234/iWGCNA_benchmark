#!/bin/bash

set -u
set -o pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
benchmark_dir="$repo_dir"
r_script="scripts/benchmark_wgcna_32cpus.R"
input_file="data/WGCNA_TPM_gene_by_sample.tsv"

# iWGCNA: R WGCNA with OpenBLAS (override with CONTAINER_FILE=/path/to.sif)
container_file="${CONTAINER_FILE:-$repo_dir/containers/wgcna_openblas.sif}"

timing_file="results/WGCNA_benchmark_32cpus_openblas_v2_results.csv"
memory_file="results/WGCNA_memory_32cpus_openblas_v2_results.csv"
log_dir="results/logs/iwgcna_openblas"

thread_num=32

gene_list=(
  2000 5000 8000 10000
  15000 20000 25000 30000
)

replicate_list=(1 2 3)

cd "$benchmark_dir" || exit 1

mkdir -p "$log_dir" || exit 1

if [ ! -f "$r_script" ]; then
  echo "ERROR: Cannot find $benchmark_dir/$r_script"
  exit 1
fi

if [ ! -f "$container_file" ]; then
  echo "ERROR: Cannot find $container_file"
  exit 1
fi

if ! command -v apptainer >/dev/null 2>&1; then
  echo "ERROR: apptainer is not available."
  exit 1
fi

if [ ! -x /usr/bin/time ]; then
  echo "ERROR: /usr/bin/time is not installed."
  exit 1
fi

if [ ! -s "$memory_file" ]; then
  echo '"threads","requested_genes","replicate","peak_memory_kb","exit_status"' \
    > "$memory_file"
fi

total_tests=$((
  ${#gene_list[@]} *
  ${#replicate_list[@]}
))

current_test=0
completed_tests=0
failed_tests=0
skipped_tests=0

echo "=================================================="
echo "Starting WGCNA benchmark"
echo "Threads: $thread_num"
echo "Total planned tests: $total_tests"
echo "Working directory: $benchmark_dir"
echo "Timing output: $timing_file"
echo "Memory output: $memory_file"
echo "=================================================="

for gene_num in "${gene_list[@]}"
do
  for run_num in "${replicate_list[@]}"
  do
    current_test=$((current_test + 1))

    if awk -F',' \
      -v t="$thread_num" \
      -v g="$gene_num" \
      -v r="$run_num" \
      '
      $1 == t && $2 == g && $3 == r && $5 == 0 {
        found = 1
      }
      END {
        exit !found
      }
      ' "$memory_file"
    then
      skipped_tests=$((skipped_tests + 1))
      echo "[$current_test/$total_tests] SKIP: threads=$thread_num genes=$gene_num run=$run_num"
      continue
    fi

    echo "=================================================="
    echo "[$current_test/$total_tests] START"
    echo "Threads: $thread_num"
    echo "Genes: $gene_num"
    echo "Replicate: $run_num"
    echo "Start time: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "=================================================="

    log_file="${log_dir}/thread_${thread_num}_gene_${gene_num}_run_${run_num}.log"
    time_file="${log_dir}/thread_${thread_num}_gene_${gene_num}_run_${run_num}.memory.tmp"

    rm -f "$time_file"

    /usr/bin/time \
      -f "${thread_num},${gene_num},${run_num},%M,%x" \
      -o "$time_file" \
      apptainer exec \
      --env OPENBLAS_NUM_THREADS="$thread_num" \
      --env OMP_NUM_THREADS="$thread_num" \
      --bind "${benchmark_dir}:/workspace" \
      --pwd /workspace \
      "$container_file" \
      Rscript "$r_script" \
      "$gene_num" \
      "$run_num" \
      "$timing_file" \
      "$input_file" \
      > "$log_file" 2>&1

    command_status=$?

    if [ -s "$time_file" ]; then
      tail -n 1 "$time_file" >> "$memory_file"
    else
      echo "${thread_num},${gene_num},${run_num},NA,${command_status}" \
        >> "$memory_file"
    fi

    if [ "$command_status" -eq 0 ]; then
      completed_tests=$((completed_tests + 1))
      echo "[$current_test/$total_tests] COMPLETED"
    else
      failed_tests=$((failed_tests + 1))
      echo "[$current_test/$total_tests] FAILED: exit status $command_status"
      echo "Check log: $log_file"
    fi

    echo "End time: $(date '+%Y-%m-%d %H:%M:%S')"

    rm -f "$time_file"

    tom_prefix="TOM_thread${thread_num}_gene${gene_num}_run${run_num}"

    find "$benchmark_dir" \
      -maxdepth 1 \
      -type f \
      -name "${tom_prefix}-block.*.RData" \
      -delete

    echo
  done
done

echo "=================================================="
echo "Benchmark loop finished"
echo "Completed this execution: $completed_tests"
echo "Failed this execution: $failed_tests"
echo "Skipped previously completed: $skipped_tests"
echo "Finish time: $(date '+%Y-%m-%d %H:%M:%S')"
echo "Timing results: $benchmark_dir/$timing_file"
echo "Memory results: $benchmark_dir/$memory_file"
echo "Logs: $benchmark_dir/$log_dir"
echo "=================================================="

if [ "$failed_tests" -gt 0 ]; then
  exit 1
fi
