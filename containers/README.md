# Container images

The benchmarks run inside three Apptainer images. They are too large for
GitHub and will be archived in GigaDB/Zenodo (DOI and SHA-256 checksums
to be added). Download them into this directory:

| SIF file | Software | Used by |
| --- | --- | --- |
| `wgcna_noopenblas.sif` | WGCNA (R) with reference BLAS/LAPACK | `run/run_benchmark_32cpus_noopenblas.sh` |
| `wgcna_openblas.sif` | iWGCNA: WGCNA (R) with OpenBLAS | `run/run_benchmark_32cpus_openblas.sh` |
| `wgcna_pywgcna.sif` | PyWGCNA (Python) | `run/run_benchmark_32cpus_pywgcna.sh` |

<!-- TODO: add containers/SHA256SUMS (shasum -a 256 *.sif > SHA256SUMS),
     the Apptainer definition files (*.def) used to build each image,
     and the R / Python package versions inside each image. -->
