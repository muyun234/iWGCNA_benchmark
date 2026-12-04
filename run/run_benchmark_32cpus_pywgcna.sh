#!/bin/bash

set -u

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
benchmark_dir="$repo_dir"
data_dir="$repo_dir/data"
# PyWGCNA container (override with CONTAINER_FILE=/path/to.sif)
sif_file="${CONTAINER_FILE:-$repo_dir/containers/wgcna_pywgcna.sif}"

python_script="scripts/benchmark_pywgcna_32cpus.py"
input_file="WGCNA_TPM_gene_by_sample.tsv"

timing_file="results/PyWGCNA_benchmark_32cpus_results.csv"
memory_file="results/PyWGCNA_memory_32cpus_results.csv"
log_dir="results/logs/pywgcna"

threads=32

gene_list=(
    2000 5000 8000 10000
    15000 20000 25000 30000
)

replicate_list=(1 2 3)

cd "$benchmark_dir" || exit 1

mkdir -p "$log_dir" || exit 1

if [ ! -f "$python_script" ]; then
    echo "ERROR: Cannot find ${benchmark_dir}/${python_script}"
    exit 1
fi

if [ ! -f "$sif_file" ]; then
    echo "ERROR: Cannot find ${sif_file}"
    exit 1
fi

if [ ! -f "${data_dir}/${input_file}" ]; then
    echo "ERROR: Cannot find ${data_dir}/${input_file}"
    exit 1
fi

if [ ! -x /usr/bin/time ]; then
    echo "ERROR: /usr/bin/time is not available."
    exit 1
fi

if [ ! -s "$memory_file" ]; then
    printf '"threads","genes","replicate","peak_memory_kb","exit_status"\n' \
        > "$memory_file"
fi

failed_tests=0

for gene_num in "${gene_list[@]}"; do
    for replicate in "${replicate_list[@]}"; do

        log_file="${log_dir}/pywgcna_${threads}core_${gene_num}_rep${replicate}.log"
        time_file="${log_dir}/pywgcna_${threads}core_${gene_num}_rep${replicate}.memory.tmp"

        rm -f "$time_file"

        echo "Starting: threads=${threads}, genes=${gene_num}, replicate=${replicate}"
        echo "Start time: $(date '+%Y-%m-%d %H:%M:%S')"

        /usr/bin/time \
            -f "${threads},${gene_num},${replicate},%M,%x" \
            -o "$time_file" \
            apptainer exec \
            --bind "${benchmark_dir}:/workspace" \
            --bind "${data_dir}:/input:ro" \
            --pwd /workspace \
            --env OPENBLAS_NUM_THREADS="${threads}" \
            --env OMP_NUM_THREADS="${threads}" \
            --env NUMEXPR_NUM_THREADS="${threads}" \
            --env PYTHONHASHSEED=1241 \
            --env MPLBACKEND=Agg \
            "$sif_file" \
            python3 -u "$python_script" \
            "$gene_num" "$replicate" "$timing_file" \
            --input "/input/$input_file" \
            > "$log_file" 2>&1

        exit_status=$?

        peak_memory=""

        if [ -s "$time_file" ]; then
            cat "$time_file" >> "$log_file"

            peak_memory=$(awk -F',' \
                'NF == 5 && $4 ~ /^[0-9]+$/ && $5 ~ /^[0-9]+$/ {
                    peak = $4
                }
                END {
                    print peak
                }' "$time_file")
        fi

        printf '%s,%s,%s,%s,%s\n' \
            "$threads" \
            "$gene_num" \
            "$replicate" \
            "${peak_memory:-NA}" \
            "$exit_status" \
            >> "$memory_file"

        rm -f "$time_file"

        if [ "$exit_status" -eq 0 ]; then
            echo "Completed: threads=${threads}, genes=${gene_num}, replicate=${replicate}"
        else
            failed_tests=$((failed_tests + 1))
            echo "FAILED: threads=${threads}, genes=${gene_num}, replicate=${replicate}"
            echo "Exit status: ${exit_status}"
            echo "Check: ${log_file}"
        fi

        echo "End time: $(date '+%Y-%m-%d %H:%M:%S')"
        echo
    done
done

echo "All PyWGCNA benchmark attempts finished."
echo "Failed tests: ${failed_tests}"
echo "Timing results: ${benchmark_dir}/${timing_file}"
echo "Memory results: ${benchmark_dir}/${memory_file}"

if [ "$failed_tests" -gt 0 ]; then
    exit 1
fi
