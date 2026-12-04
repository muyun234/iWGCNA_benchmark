# Input data

| File | Description |
| --- | --- |
| `WGCNA_TPM_gene_by_sample.tsv` | Tab-separated TPM matrix. First column `gene_id`; remaining 100 columns are ENCODE file accessions (samples). 59,526 genes. |
| `sample_manifest.tsv` | ENCODE file accession, file name and download URL for each of the 100 samples (Supplementary Table S3c). |
| `SHA256SUMS` | SHA-256 checksum of the matrix. Check with `shasum -a 256 -c data/SHA256SUMS`. |

## Rebuilding the matrix from ENCODE

```bash
bash scripts/build_input_matrix.sh
```

The script downloads the 100 files in `sample_manifest.tsv` into
`data/encode_raw/` (about 1.1 GB, not tracked), checks that every file has the
same `gene_id` list in the same order, and writes `gene_id` plus the `TPM`
column (column 6) of each file, in manifest order, headed by the file
accession. Values are copied exactly as ENCODE reports them (two decimals): no
genes or samples are removed, and no normalisation, transformation or
imputation is applied. The 59,526 rows comprise 58,780 GENCODE genes (`ENSG…`),
649 features with numeric IDs and 97 ERCC/phiX spike-in controls. The script
ends by checking the result against `SHA256SUMS`.

Both benchmark scripts read this matrix, remove genes flagged by
`goodSamplesGenes` (zero or near-zero variance), and keep the top-N genes
ranked by variance.
