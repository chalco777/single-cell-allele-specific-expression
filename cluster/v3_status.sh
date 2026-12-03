#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -x .envs/cluster-main/bin/python ]]; then
  .envs/cluster-main/bin/python -B cluster/v3_pipeline.py status
else
  .envs/ase-novel/bin/python -B cluster/v3_pipeline.py status
fi

if [[ -f logs/v3/resource_budget.json ]]; then
  if [[ -x .envs/cluster-main/bin/python ]]; then
    .envs/cluster-main/bin/python -B cluster/v3_resources.py status
  else
    .envs/ase-novel/bin/python -B cluster/v3_resources.py status
  fi
fi
