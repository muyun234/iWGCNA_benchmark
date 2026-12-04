library(WGCNA)
library(dplyr)
library(conflicted)

conflicts_prefer(WGCNA::cor)

args <- commandArgs(trailingOnly = TRUE)

gene_num <- suppressWarnings(as.integer(args[1]))
run_num  <- suppressWarnings(as.integer(args[2]))

allowed_genes <- c(
  2000L, 5000L, 8000L, 10000L, 15000L, 20000L, 25000L, 30000L
)
thread_num <- 32L

if (length(args) >= 3) {
  output_file <- args[3]
} else {
  output_file <- "WGCNA_benchmark_32cpus_results_v2.csv"
}

if (length(args) >= 4) {
  input_file <- args[4]
} else {
  input_file <- "./data/WGCNA_TPM_gene_by_sample.tsv"
}

message("========================================")
message("WGCNA benchmark")
message("Threads: ", 32)
message("Requested genes: ", gene_num)
message("Replicate: ", run_num)
message("OPENBLAS_NUM_THREADS: ",
        Sys.getenv("OPENBLAS_NUM_THREADS"))
message("OMP_NUM_THREADS: ",
        Sys.getenv("OMP_NUM_THREADS"))
message("Output file: ", output_file)
message("========================================")

WGCNA::enableWGCNAThreads(nThreads = thread_num)
message("WGCNA threads: ", WGCNA::WGCNAnThreads())

data <- read.delim(file = input_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

filter_time <- system.time({

  x <- data %>%
    setNames(c("id", colnames(.)[-1])) %>%
    mutate(id = as.character(id)) %>%
    tibble::column_to_rownames("id")

  target_genes <- gene_num
  cutmethod <- "Var"
  datExpr <- as.data.frame(t(as.matrix(x)))

  gsg <- WGCNA::goodSamplesGenes(datExpr, verbose = 3)

  if (!gsg$allOK) {
    if (any(!gsg$goodGenes)) {
      message(
        "Removing genes: ",
        paste(colnames(datExpr)[!gsg$goodGenes], collapse = ", ")
      )
    }

    if (any(!gsg$goodSamples)) {
      message(
        "Removing samples: ",
        paste(rownames(datExpr)[!gsg$goodSamples], collapse = ", ")
      )
    }

    datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
  }

  gene_score <- switch(
    cutmethod,
    "Var" = vapply(datExpr, var, numeric(1), na.rm = TRUE),
    "MAD" = vapply(datExpr, mad, numeric(1), na.rm = TRUE)
  )

  valid <- is.finite(gene_score)
  datExpr <- datExpr[, valid, drop = FALSE]
  gene_score <- gene_score[valid]

  gene_order <- order(-gene_score, seq_along(gene_score))
  selected <- head(gene_order, target_genes)

  table2 <- datExpr[, selected, drop = FALSE]

  stopifnot(ncol(table2) == target_genes)
})

actual_gene_number <- ncol(table2)
sample_number <- nrow(table2)

message("Samples in table2: ", sample_number)
message("Genes in table2: ", actual_gene_number)
message(
  "Time of filtering genes: ",
  as.numeric(filter_time["elapsed"]),
  " seconds"
)

if (actual_gene_number != gene_num) {
  warning(
    "Requested ", gene_num,
    " genes, but table2 contains ",
    actual_gene_number,
    " columns."
  )
}

power_vector <- c(
  1:10, seq(from = 12, to = 30, by = 2)
)

gc()

power_time <- system.time({
  sft <- WGCNA::pickSoftThreshold(
    table2,
    powerVector = power_vector,
    networkType = "signed",
    verbose = 5,
    blockSize = gene_num
  )
})

fi <- sft$fitIndices
signed_R2 <- -sign(fi$slope) * fi$SFT.R.sq

eligible <- is.finite(signed_R2) & signed_R2 > 0.85

sft_power <- if (any(eligible)) {
  min(fi$Power[eligible])
} else {
  NA_real_
}

message("Selected power: ", sft_power)
message(
  "Time of calculating power: ",
  as.numeric(power_time["elapsed"]),
  " seconds"
)

if (is.na(sft_power)) {
  
  failed_row <- data.frame(
	  threads = thread_num,
	  requested_genes = gene_num,
	  actual_genes = actual_gene_number,
	  samples = sample_number,
	  replicate = run_num,
	  selected_power = NA_real_,
	  status = "power_estimate_NA",

	  filter_elapsed =
	    as.numeric(filter_time["elapsed"]),

	  sft_elapsed =
	    as.numeric(power_time["elapsed"]),

	  network_elapsed = NA_real_,
	  total_elapsed = NA_real_,

	  filter_user =
	    as.numeric(filter_time["user.self"]),

	  sft_user =
	    as.numeric(power_time["user.self"]),

	  network_user = NA_real_,

	  timestamp =
	    format(Sys.time(), "%Y-%m-%d %H:%M:%S")
	)
  
  write.table(
    failed_row,
    file = output_file,
    sep = ",",
    row.names = FALSE,
    col.names = !file.exists(output_file),
    append = file.exists(output_file),
    quote = TRUE
  )
  
  stop("pickSoftThreshold did not select a power.")
}

gc()

tom_prefix <- paste0(
  "TOM_thread", thread_num,
  "_gene", gene_num,
  "_run", run_num
)

module_time <- system.time({
  net <- WGCNA::blockwiseModules(
    table2,
    maxBlockSize = gene_num,
    TOMType = "signed",
    minModuleSize = 30,
    power = sft_power,
    mergeCutHeight = 0.25,
    numericLabels = TRUE,
    randomSeed = 1241,
    verbose = 3,
    networkType = "signed",
    saveTOMs = TRUE,
    saveTOMFileBase = tom_prefix
  )
})

message(
  "Time of calculating modules: ",
  as.numeric(module_time["elapsed"]),
  " seconds"
)

result_row <- data.frame(
  threads = thread_num,
  requested_genes = gene_num,
  actual_genes = actual_gene_number,
  samples = sample_number,
  replicate = run_num,
  selected_power = sft_power,
  status = "completed",
  
  filter_elapsed =
    as.numeric(filter_time["elapsed"]),
  
  sft_elapsed =
    as.numeric(power_time["elapsed"]),
  
  network_elapsed =
    as.numeric(module_time["elapsed"]),
  
  total_elapsed =
    as.numeric(filter_time["elapsed"]) +
    as.numeric(power_time["elapsed"]) +
    as.numeric(module_time["elapsed"]),
  
  filter_user =
    as.numeric(filter_time["user.self"]),
  
  sft_user =
    as.numeric(power_time["user.self"]),
  
  network_user =
    as.numeric(module_time["user.self"]),
  
  timestamp =
    format(Sys.time(), "%Y-%m-%d %H:%M:%S")
)

write.table(
  result_row,
  file = output_file,
  sep = ",",
  row.names = FALSE,
  col.names = !file.exists(output_file),
  append = file.exists(output_file),
  quote = TRUE
)

message("========================================")
message("Benchmark completed successfully")
message("Threads: ", thread_num)
message("Genes: ", gene_num)
message("Replicate: ", run_num)
message("Total elapsed time: ",
        result_row$total_elapsed,
        " seconds")
message("========================================")
