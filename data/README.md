# Input data

| File | Description |
| --- | --- |
| `WGCNA_TPM_gene_by_sample.tsv` | Tab-separated TPM matrix. First column `gene_id`; remaining 100 columns are ENCODE file accessions (samples). 59,526 genes. |
| `sample_manifest.tsv` | ENCODE file accession, file name and download URL for each of the 100 samples (Supplementary Table S3c). |
| `SHA256SUMS` | SHA-256 checksum of the matrix. Check with `shasum -a 256 -c data/SHA256SUMS`. |

Both benchmark scripts read this matrix, remove genes flagged by
`goodSamplesGenes` (zero or near-zero variance), and keep the top-N genes
ranked by variance.
