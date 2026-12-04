#!/usr/bin/env python3
"""Fixed 32-thread benchmark. Run serially through the companion shell script."""
import argparse
import os

parser = argparse.ArgumentParser()
parser.add_argument("gene_number", type=int, choices=[2000, 5000, 8000, 10000, 15000, 20000, 25000, 30000])
parser.add_argument("replicate", type=int, choices=[1, 2, 3])
parser.add_argument("output_csv", nargs="?", default="PyWGCNA_benchmark_32cpus_results.csv")
parser.add_argument("--input", default="./WGCNA_TPM_gene_by_sample.tsv")
args = parser.parse_args()
GENE_NUM, REPLICATE, THREAD_NUM = args.gene_number, args.replicate, 32
INPUT_FILE, OUTPUT_FILE = args.input, args.output_csv

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = str(THREAD_NUM)
os.environ["MPLBACKEND"] = "Agg"

import csv
import gc
import hashlib
import importlib.metadata
import json
import platform
import random
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform
import PyWGCNA

SEED = 1241
POWER_VECTOR = list(range(1, 11)) + list(range(12, 31, 2))
NETWORK_TYPE = "signed"
TOM_TYPE = "signed"
RSQUARED_CUT = 0.85
MIN_MODULE_SIZE = 30
MERGE_CUT_HEIGHT = 0.25


def append_result(result, output_file):
    nonempty = os.path.exists(output_file) and os.path.getsize(output_file) > 0
    if nonempty:
        with open(output_file, newline="") as handle:
            if next(csv.reader(handle), []) != list(result):
                raise ValueError("Existing output CSV has a different schema; use a new filename.")
    with open(output_file, "a", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(result))
        if not nonempty:
            writer.writeheader()
        writer.writerow(result)


def main():
    random.seed(SEED)
    np.random.seed(SEED)
    try:
        version = importlib.metadata.version("PyWGCNA")
    except importlib.metadata.PackageNotFoundError:
        version = getattr(PyWGCNA, "__version__", "unknown")
    result = dict(
        threads=THREAD_NUM, requested_genes=GENE_NUM, actual_genes=None,
        samples=None, replicate=REPLICATE, selected_power=None, modules=None,
        status="started", preprocess_elapsed=None, sft_elapsed=None,
        network_elapsed=None, total_elapsed=None, rsquared_cut=RSQUARED_CUT,
        mean_cut=MEAN_CUT, seed=SEED, gene_ids_sha256="", sample_ids_sha256="",
        python_version=platform.python_version(), numpy_version=np.__version__,
        scipy_version=scipy.__version__, pywgcna_version=version,
        input_file=INPUT_FILE, error="", timestamp="",
    )
    stage = "startup"
    stage_start = None
    try:
        print("=" * 60)
        print("PyWGCNA benchmark")
        print(f"Threads: {THREAD_NUM}; genes: {GENE_NUM}; replicate: {REPLICATE}")
        print(f"Input: {INPUT_FILE}; output: {OUTPUT_FILE}")
        print(f"Python: {platform.python_version()}; NumPy: {np.__version__}; SciPy: {scipy.__version__}; PyWGCNA: {version}")
        print(f"Host: {platform.node()}; PID: {os.getpid()}")
        if hasattr(os, "sched_getaffinity"):
            affinity = sorted(os.sched_getaffinity(0))
            print(f"CPU affinity ({len(affinity)} CPUs): {affinity}")
            if len(affinity) < THREAD_NUM:
                raise RuntimeError("Fewer than 32 CPUs are available to this process.")
        try:
            from threadpoolctl import threadpool_info
            print("Runtime libraries:", json.dumps(threadpool_info(), indent=2))
        except ImportError:
            print("threadpoolctl unavailable; reporting NumPy configuration instead.")
            np.show_config()

        # File reading is outside preprocess_elapsed, matching the R timing scope.
        stage = "read_input"
        raw_data = pd.read_csv(INPUT_FILE, sep="\t", header=0, index_col=0)
        if raw_data.index.hasnans or raw_data.index.duplicated().any():
            raise ValueError("Gene IDs must be non-missing and unique.")
        if not raw_data.columns.is_unique:
            raise ValueError("Sample IDs must be unique.")
        print(f"Original genes: {raw_data.shape[0]}; samples: {raw_data.shape[1]}")

        gc.collect()
        stage = "preprocess"
        stage_start = time.perf_counter()
        # No silent coercion to zero: missing/non-finite data need a shared R/Python policy.
        raw_data = raw_data.apply(pd.to_numeric, errors="raise").astype(np.float64)
        values = raw_data.to_numpy()
        if not np.isfinite(values).all():
            raise ValueError("Non-finite expression values found. Use the same cleaned matrix for R and Python; do not fill missing values with zero.")
        if raw_data.shape[1] < 4:
            raise ValueError("At least four samples are required.")

        # For complete finite data, match R's variance-based goodGenes tolerance.
        # Missing-value iteration is deliberately NOT approximated here.
        tolerance = 1e-10 * np.max(np.abs(values))
        gene_variance = raw_data.var(axis=1, ddof=1)
        eligible = np.isfinite(gene_variance) & (gene_variance > tolerance ** 2)
        gene_score = gene_variance.loc[eligible]
        print(f"Eligible genes: {len(gene_score)}")
        if len(gene_score) < GENE_NUM:
            raise ValueError(f"Only {len(gene_score)} eligible genes; requested {GENE_NUM}.")
        selected_genes = gene_score.sort_values(ascending=False, kind="mergesort").head(GENE_NUM).index
        dat_expr = raw_data.loc[selected_genes].T.copy()
        actual_gene_number = dat_expr.shape[1]
        sample_number = dat_expr.shape[0]
        assert actual_gene_number == GENE_NUM
        preprocess_elapsed = time.perf_counter() - stage_start
        stage_start = None
        result.update(actual_genes=actual_gene_number, samples=sample_number,
                      preprocess_elapsed=preprocess_elapsed)

        # Audit files are written outside the timed preprocessing interval.
        audit_dir = Path("pywgcna_32cpus_audit")
        audit_dir.mkdir(exist_ok=True)
        prefix = f"thread_{THREAD_NUM}_gene_{GENE_NUM}_run_{REPLICATE}"
        for label, ids in (("gene", dat_expr.columns), ("sample", dat_expr.index)):
            payload = "".join(str(item) + "\n" for item in ids)
            (audit_dir / f"{prefix}.{label}_ids.txt").write_text(payload)
            result[f"{label}_ids_sha256"] = hashlib.sha256(payload.encode()).hexdigest()
        print(f"Final samples: {sample_number}; final genes: {actual_gene_number}")
        print(f"Preprocessing elapsed: {preprocess_elapsed:.3f} seconds")
        del values, raw_data, gene_variance, gene_score

        stage = "create_object"
        pywgcna = PyWGCNA.WGCNA(
            name=f"TPM_{THREAD_NUM}core_{GENE_NUM}genes_rep{REPLICATE}",
            geneExp=dat_expr,
            powers=POWER_VECTOR,
            RsquaredCut=RSQUARED_CUT,
            MeanCut=MEAN_CUT,
            networkType=NETWORK_TYPE,
            TOMType=TOM_TYPE,
            minModuleSize=MIN_MODULE_SIZE,
            MEDissThres=MERGE_CUT_HEIGHT,
            save=False
        )
        pywgcna.datExpr = pywgcna.geneExpr.copy()

        expression_matrix = pywgcna.datExpr.to_df()

        gc.collect()
        stage = "sft"
        sft_start = stage_start = time.perf_counter()

        selected_power, sft_results = (
            PyWGCNA.WGCNA.pickSoftThreshold(
                expression_matrix,
                RsquaredCut=RSQUARED_CUT,
                MeanCut=MEAN_CUT,
                powerVector=POWER_VECTOR,
                networkType=NETWORK_TYPE,
                blockSize=GENE_NUM
            )
        )

        sft_elapsed = (
            time.perf_counter() -
            sft_start
        )

        if (
            selected_power is None or
            not np.isfinite(selected_power)
        ):
            raise RuntimeError(
                "PyWGCNA did not return a valid "
                "soft-threshold power."
            )

        result["sft_elapsed"] = sft_elapsed
        stage_start = None
        selected_power = int(selected_power)
        if selected_power not in POWER_VECTOR:
            raise RuntimeError(f"Invalid selected power: {selected_power}")
        result["selected_power"] = selected_power
        sft_results.to_csv(audit_dir / f"{prefix}.sft.csv", index=False)

        pywgcna.power = selected_power
        pywgcna.sft = sft_results

        print(f"Selected power: {selected_power}")
        print(
            "Soft-threshold elapsed time: "
            f"{sft_elapsed:.3f} seconds"
        )

        gc.collect()
        stage = "network"
        network_start = stage_start = time.perf_counter()


        adjacency_array = PyWGCNA.WGCNA.adjacency(
            expression_matrix,
            power=selected_power,
            adjacencyType=NETWORK_TYPE
        )

        pywgcna.adjacency = pd.DataFrame(
            adjacency_array,
            index=expression_matrix.columns,
            columns=expression_matrix.columns
        )

        del adjacency_array
        gc.collect()

        tom_result = PyWGCNA.WGCNA.TOMsimilarity(
            pywgcna.adjacency.to_numpy(),
            TOMType=TOM_TYPE
        )

        if isinstance(tom_result, pd.DataFrame):
            pywgcna.TOM = tom_result
            pywgcna.TOM.index = expression_matrix.columns
            pywgcna.TOM.columns = expression_matrix.columns
        else:
            pywgcna.TOM = pd.DataFrame(
                tom_result,
                index=expression_matrix.columns,
                columns=expression_matrix.columns
            )

        del tom_result
        gc.collect()

        diss_tom = (
            1.0 - pywgcna.TOM
        ).round(8)

        condensed_diss_tom = squareform(
            diss_tom.to_numpy(),
            checks=False
        )

        pywgcna.geneTree = linkage(
            condensed_diss_tom,
            method="average"
        )

        del condensed_diss_tom
        gc.collect()

        dynamic_modules = PyWGCNA.WGCNA.cutreeHybrid(
            dendro=pywgcna.geneTree,
            distM=diss_tom,
            minClusterSize=MIN_MODULE_SIZE,
            deepSplit=2,
            pamRespectsDendro=False
        )

        dynamic_colors = PyWGCNA.WGCNA.labels2colors(
            labels=dynamic_modules
        )

        pywgcna.datExpr.var[
            "dynamicColors"
        ] = dynamic_colors

        me_result = PyWGCNA.WGCNA.moduleEigengenes(
            expr=expression_matrix,
            colors=pywgcna.datExpr.var[
                "dynamicColors"
            ]
        )

        pywgcna.MEs = me_result["eigengenes"]

        if "MEgrey" in pywgcna.MEs.columns:
            pywgcna.MEs = pywgcna.MEs.drop(
                columns=["MEgrey"]
            )

        if pywgcna.MEs.shape[1] > 1:
            merge_result = (
                PyWGCNA.WGCNA.mergeCloseModules(
                    expression_matrix,
                    pywgcna.datExpr.var[
                        "dynamicColors"
                    ],
                    cutHeight=MERGE_CUT_HEIGHT
                )
            )

            pywgcna.datExpr.var[
                "moduleColors"
            ] = merge_result["colors"]

            pywgcna.MEs = merge_result["newMEs"]

        else:
            pywgcna.datExpr.var[
                "moduleColors"
            ] = pywgcna.datExpr.var[
                "dynamicColors"
            ]

        module_colors = pywgcna.datExpr.var[
            "moduleColors"
        ]

        color_order = ["grey"] + sorted(
            color for color in module_colors.unique() if color != "grey"
        )

        pywgcna.datExpr.var["moduleLabels"] = [
            color_order.index(color)
            for color in module_colors
        ]

        pywgcna.datME = (
            PyWGCNA.WGCNA.moduleEigengenes(
                expression_matrix,
                module_colors
            )["eigengenes"]
        )

        if "MEgrey" in pywgcna.datME.columns:
            pywgcna.datME = pywgcna.datME.drop(
                columns=["MEgrey"]
            )

        pywgcna.MEs = PyWGCNA.WGCNA.orderMEs(
            pywgcna.datME
        )

        network_elapsed = (
            time.perf_counter() -
            network_start
        )
        stage_start = None
        result["network_elapsed"] = network_elapsed

        module_number = int(
            module_colors[
                module_colors != "grey"
            ].nunique()
        )

        print(
            "Network/module elapsed time: "
            f"{network_elapsed:.3f} seconds"
        )

        print(
            "Number of non-grey modules: "
            f"{module_number}"
        )



        total_elapsed = preprocess_elapsed + sft_elapsed + network_elapsed
        result.update(status="completed", modules=module_number, total_elapsed=total_elapsed)
        print(f"Total elapsed: {total_elapsed:.3f} seconds")
        print("Benchmark completed successfully")
    except BaseException as exc:
        result["status"] = f"failed_{stage}"
        result["error"] = f"{type(exc).__name__}: {exc}"
        key = {"preprocess": "preprocess_elapsed", "sft": "sft_elapsed",
               "network": "network_elapsed"}.get(stage)
        if key is not None and stage_start is not None:
            result[key] = time.perf_counter() - stage_start
        raise
    finally:
        # Python exceptions/SystemExit are logged. Native abort/SIGKILL may bypass finally;
        # their exit status and peak RSS are captured by the shell's /usr/bin/time.
        result["timestamp"] = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        append_result(result, OUTPUT_FILE)


if __name__ == "__main__":
    main()

