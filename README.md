# iWGCNA benchmark

Code, input data and container information to reproduce the computational
benchmark (runtime and peak memory) of **WGCNA**, **PyWGCNA** and **iWGCNA**
reported in the GigaScience Technical Note:

> Mu-Yun Xu, Sin-Hong Shih, Ching-Hsuan Lin, Pei-Yun Chen, Yi-Chun Chen, Cheng-Chi Yang, Chi-Ching Lee, Yuan-Ming Yeh, Wei-Hung Cheng, Po-Jung Huang. iWGCNA: a high-performance platform for integrative gene co-expression network analysis. *GigaScience* (submitted). DOI: [to be added]

The summarized results are provided in Supplementary Table S3 of the article.

## Repository structure

```
iWGCNA-benchmark/
├── README.md                     This file
├── LICENSE                       MIT licence (code)
├── CITATION.cff                  Citation metadata
├── data/
│   ├── WGCNA_TPM_gene_by_sample.tsv   Input matrix: 59,526 genes × 100 ENCODE RNA-seq samples (TPM)
│   ├── sample_manifest.tsv            ENCODE file accessions and download URLs (Table S3c)
│   ├── SHA256SUMS                     Checksum of the input matrix
│   ├── encode_raw/                    Downloaded ENCODE files (created by build_input_matrix.sh; not tracked)
│   └── README.md
├── scripts/
│   ├── build_input_matrix.sh          Download the ENCODE files and rebuild the input matrix
│   ├── benchmark_wgcna_32cpus.R       WGCNA / iWGCNA benchmark (one run)
│   └── benchmark_pywgcna_32cpus.py    PyWGCNA benchmark (one run)
├── run/
│   ├── run_benchmark_32cpus_noopenblas.sh   WGCNA (reference BLAS/LAPACK)
│   ├── run_benchmark_32cpus_openblas.sh     iWGCNA (WGCNA + OpenBLAS)
│   └── run_benchmark_32cpus_pywgcna.sh      PyWGCNA
├── containers/
│   └── README.md                 Where to obtain the three Apptainer (SIF) images
└── results/                      Benchmark outputs are written here (not tracked)
```

## Benchmark design

| Software | Launcher | Container |
| --- | --- | --- |
| WGCNA (R, reference BLAS/LAPACK) | `run/run_benchmark_32cpus_noopenblas.sh` | `wgcna_noopenblas.sif` |
| iWGCNA (R WGCNA + OpenBLAS) | `run/run_benchmark_32cpus_openblas.sh` | `wgcna_openblas.sif` |
| PyWGCNA | `run/run_benchmark_32cpus_pywgcna.sh` | `wgcna_pywgcna.sif` |

- Input: 100 ENCODE RNA-seq samples (TPM), genes ranked by variance.
- Gene-set sizes: 2,000, 5,000, 8,000, 10,000, 15,000, 20,000, 25,000, 30,000.
- Three replicates per software and gene-set size; 32 threads.
- Signed network, power vector 1–10, 12–30 (step 2), `minModuleSize = 30`,
  merge cut height 0.25, random seed 1241.
- Runtime is recorded inside each script; peak resident set size (RSS) is
  recorded with GNU `time`.
- Original hardware: dual Intel Xeon Silver 4114 (2.20 GHz), 266 GiB RAM.

## Requirements

- x86-64 Linux with at least 32 CPUs allocated to the job
- Bash
- [Apptainer](https://apptainer.org/)
- GNU `time` (`/usr/bin/time`)

```bash
bash --version
apptainer --version
/usr/bin/time --version
```

## Reproduce the benchmarks

1. Clone the repository:

   ```bash
   git clone https://github.com/muyun234/iWGCNA-benchmark.git
   cd iWGCNA-benchmark
   ```

2. Download the three Apptainer SIF images from
   [GitHub Release v1.0.1](../../releases/tag/v1.0.1)
   and place them in the `containers/` directory (see
   [`containers/README.md`](containers/README.md)).
   Due to their large file sizes, the SIF images are distributed
   as release assets rather than tracked in the Git repository.
   To use images stored elsewhere, set
   `CONTAINER_FILE=/absolute/path/to/image.sif` when calling a launcher.

3. Check the input matrix:

   ```bash
   shasum -a 256 -c data/SHA256SUMS
   ```

   To rebuild it from the original ENCODE files instead (downloads about
   1.1 GB and checks the result against the same checksum):

   ```bash
   bash scripts/build_input_matrix.sh
   ```

4. Run the launchers one after another (not in parallel):

   ```bash
   bash run/run_benchmark_32cpus_noopenblas.sh
   bash run/run_benchmark_32cpus_openblas.sh
   bash run/run_benchmark_32cpus_pywgcna.sh
   ```

The launchers find the repository root on their own, so they can be run from
any directory. Each writes to `results/`:

| File | Content |
| --- | --- |
| `results/*_benchmark_*_results.csv` | Per-run stage timings (filtering, soft threshold, network), selected power |
| `results/*_memory_*_results.csv` | Peak RSS (kB) and exit status from GNU `time` |
| `results/logs/<software>/` | Per-run log files |
| `results/pywgcna_32cpus_audit/` | PyWGCNA selected gene/sample IDs and soft-threshold tables |

Runs already recorded as successful in the memory CSV are skipped, so an
interrupted launcher can be restarted. Temporary TOM files written by WGCNA
are deleted after each run.

## Data availability

The input matrix was built from 100 ENCODE RNA-seq gene quantification files;
accessions and download URLs are in `data/sample_manifest.tsv`, and
`scripts/build_input_matrix.sh` rebuilds the matrix from them. The container
images and a snapshot of this repository are archived in [GigaDB / Zenodo,
DOI to be added].

## Licence

Code in this repository is released under the [MIT licence](LICENSE). ENCODE
data are subject to the [ENCODE data use policy](https://www.encodeproject.org/help/citing-encode/).

## Citation

If you use this code, please cite the article above (see
[`CITATION.cff`](CITATION.cff)).
