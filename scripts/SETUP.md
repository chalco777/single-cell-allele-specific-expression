# Actual setup and blocked installation steps

The existing main environment was **actually cloned offline** from the locally cached `genomics` environment into `.envs/ase-novel`, without global environment registration. `environment.yml` is the export of that real, incomplete environment, with macOS ARM build pins. It is not a portable lockfile or a claim that the baseline dependencies are installed. No new software was installed globally. System R is used separately, with new R packages directed into `.r-library/`.

Use the existing environment by absolute prefix or executable:

```sh
conda activate "$PWD/.envs/ase-novel"
R_LIBS_USER="$PWD/.r-library" MPLCONFIGDIR="$PWD/.mplconfig" python scripts/check_environment.py
```

The checker intentionally exits nonzero while any required package is unavailable. Logs currently show missing scdali, airpart, DAESC, scanpy, anndata and rpy2. Optional PyMC/NumPyro were not required for this prototype.

When shell network access works, install the missing modern Python packages in the main prefix and the two R baselines into the local R library:

```sh
.envs/ase-novel/bin/python -m pip install anndata scanpy rpy2
R_LIBS_USER="$PWD/.r-library" Rscript scripts/install_baselines.R
```

The [author scDALI installation guide](https://pmbio.github.io/scdali/installation) supports Python ≥3.6,<3.10. Preserve the 3.12 prototype environment and create a separate compatibility environment for that baseline rather than silently patching author software:

```sh
CONDA_REGISTER_ENVS=false conda create --prefix "$PWD/.envs/scdali" -c conda-forge python=3.9 pip -y
.envs/scdali/bin/python -m pip install git+https://github.com/PMBio/scdali
```

These last installation commands are a resumption plan, **not successful steps**. Check actual dependency compatibility and pin the installed source revision; no working legacy environment has been created. Modern Python syntax in the novel model is independent of scDALI's legacy runner. The airpart/DAESC packages and rpy2 must be checked against the actual system R installation; export actual R package versions/session info separately from conda.

After success, export the main and legacy conda environments separately, retain the current export as a dated artifact, and rerun inventory checks. Next perform package examples and a **published real-data reproduction**, audit the airpart context-only null with donor adjustment, then proceed through the data gates. Neither import success nor a package toy example satisfies real-data reproduction.

Data inventory can be retried without downloading arbitrary large files:

```sh
.envs/ase-novel/bin/python scripts/acquire_zenodo.py 3625024
```

Only explicitly named files returned by that inventory can be downloaded with `--file EXACT_FILENAME`; the script checks declared byte sizes, published checksums and a shared data budget ≤100 GB, never overwrites complete raw files, and records SHA256 provenance. Candidate selection/independent donor replication must be resolved before treating the result as one of the required benchmark datasets. Controlled EGA WGS is skipped under the README instructions.
