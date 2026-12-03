"""Reproducible small development experiment; cannot establish superiority."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import time
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import torch
from methods.novel.v1 import Model, bootstrap_test, simulate

ROOT = Path(__file__).resolve().parents[1]


def task(config):
    torch.set_num_threads(1)
    coverage, effect, replicate, draws, generator = config
    seed = 20261029 + int(coverage)*10000 + replicate*100 + (effect > 0)*10 + (generator == "burst")
    data, truth = simulate(seed=seed, donors=20, cells=25, coverage=coverage, effect=effect,
                           burst=generator == "burst")
    began = time.perf_counter()
    result = bootstrap_test(Model(data, nodes=25), [1], draws=draws, seed=seed+1, starts=2)
    return {"coverage": coverage, "effect": effect, "replicate": replicate, "seed": seed,
            "generator": generator, "n_donors": 20, "n_cells": len(data.y), "n_positive_total": int((data.n>0).sum()),
            "status": result["status"], "pvalue": result["pvalue"], "statistic": result["statistic"],
            "beta_context": result["full"]["beta"][1], "concentration": result["full"]["concentration"],
            "donor_sd": result["full"]["donor_sd"], "dropout_intercept": result["full"]["dropout_coef"][0],
            "dropout_slope": result["full"]["dropout_coef"][1],
            "boundary_parameters": result["full"]["boundary_parameters"], "draws": draws,
            "failed_draws": result["failed_draws"], "seconds": time.perf_counter()-began,
            "worker_peak_rss_mib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if platform.system()=="Darwin" else 1024),
            "raw": result, "truth": truth}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replicates", type=int, default=8)
    parser.add_argument("--draws", type=int, default=39)
    parser.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--out", default="simulations/results/v1_development")
    args = parser.parse_args()
    if args.replicates < 1 or args.draws < 1 or args.workers < 1:
        parser.error("positive replicate/draw/worker counts required")
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=False)
    configs = [(cov, effect, rep, args.draws, "endpoint") for cov in (3,10,30)
               for effect in (0.,.8) for rep in range(args.replicates)]
    # Out-of-family generator is a development sensitivity check, not tuned test data.
    configs += [(10, effect, rep, args.draws, "burst") for effect in (0.,.8) for rep in range(args.replicates)]
    metadata = {"kind": "exploratory development, no baselines or real data", "args": vars(args),
                "tasks": len(configs), "seed_base": 20261029,
                "protocol_sha256": hashlib.sha256((ROOT/"benchmarks/PROTOCOL.md").read_bytes()).hexdigest(),
                "model_sha256": hashlib.sha256((ROOT/"methods/novel/v1/model.py").read_bytes()).hexdigest(),
                "platform": platform.platform(), "python": platform.python_version(),
                "numpy": np.__version__, "torch": torch.__version__, "cpu_count": os.cpu_count()}
    (out/"run.json").write_text(json.dumps(metadata, indent=2)+"\n")
    began = time.perf_counter()
    rows = []
    with (out/"raw.jsonl").open("w") as handle, ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, result in enumerate(pool.map(task, configs), 1):
            handle.write(json.dumps(result, allow_nan=False)+"\n"); handle.flush()
            row = {k:v for k,v in result.items() if k not in {"raw","truth"}}
            rows.append(row)
            print(f"{i}/{len(configs)} coverage={row['coverage']} effect={row['effect']} {row['generator']} {row['status']}", flush=True)
    with (out/"features.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    metadata["wall_seconds"] = time.perf_counter()-began
    metadata["completed"] = len(rows)
    metadata["valid_pvalues"] = sum(r["pvalue"] is not None for r in rows)
    (out/"run.json").write_text(json.dumps(metadata, indent=2)+"\n")


if __name__ == "__main__":
    main()
