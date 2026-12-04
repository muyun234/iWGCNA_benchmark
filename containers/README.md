# Container images

The benchmarks run inside three Apptainer (SIF) images. Due to their size, the container images are distributed as GitHub Release assets rather than stored directly in the Git repository. They will also be archived in GigaDB/Zenodo for long-term preservation (DOI to be added).

## Available container images

| SIF file | Software | Used by |
| --- | --- | --- |
| `wgcna_noopenblas.sif` | WGCNA (R) with reference BLAS/LAPACK | `run/run_benchmark_32cpus_noopenblas.sh` |
| `wgcna_openblas.sif` | iWGCNA: WGCNA (R) with OpenBLAS | `run/run_benchmark_32cpus_openblas.sh` |
| `wgcna_pywgcna.sif` | PyWGCNA (Python) | `run/run_benchmark_32cpus_pywgcna.sh` |

## Download container images

The three container images are available from the [v1.0.0 GitHub Release](https://github.com/muyun234/iWGCNA_benchmark/releases/tag/v1.0.0).

From the repository root, run:

```bash
cd containers

wget https://github.com/muyun234/iWGCNA_benchmark/releases/download/v1.0.0/wgcna_noopenblas.sif

wget https://github.com/muyun234/iWGCNA_benchmark/releases/download/v1.0.0/wgcna_openblas.sif

wget https://github.com/muyun234/iWGCNA_benchmark/releases/download/v1.0.0/wgcna_pywgcna.sif

cd ..
```

Alternatively, download the three SIF files manually from the GitHub Release page and place them in the `containers/` directory.

Follow the instructions in the main [README.md](../README.md) to reproduce the benchmarks.

<!-- TODO: add containers/SHA256SUMS (shasum -a 256 *.sif > SHA256SUMS),
     the Apptainer definition files (*.def) used to build each image,
     and the R / Python package versions inside each image. -->
