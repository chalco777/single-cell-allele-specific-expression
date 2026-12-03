"""Minimal synthetic example, explicitly too small for scientific conclusions."""
import json
import torch
from .model import Model, bootstrap_test, simulate


def main():
    torch.set_num_threads(1)
    data, truth = simulate(donors=12, cells=30, coverage=12, effect=.8)
    model = Model(data, nodes=25)
    result = bootstrap_test(model, [1], draws=9, starts=2)
    result["truth"] = truth
    result["interpretation"] = "Development example only; minimum p=.1 prevents inference at .05. No baselines run."
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
