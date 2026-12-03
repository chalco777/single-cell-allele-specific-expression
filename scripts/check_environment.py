"""Inventory actual dependencies. Exit nonzero if the README environment is incomplete."""
import importlib
import json
import platform
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
modules = ["numpy", "scipy", "pandas", "statsmodels", "scanpy", "anndata",
           "torch", "rpy2", "matplotlib", "seaborn", "jupyter", "scdali"]
report = {"python": sys.version, "platform": platform.platform(), "packages": {}}
for name in modules:
    try:
        mod = importlib.import_module(name)
        report["packages"][name] = {"available": True, "version": getattr(mod, "__version__", "see package metadata")}
    except Exception as exc:
        report["packages"][name] = {"available": False, "error": str(exc)}
r = subprocess.run(["Rscript", "-e", 'cat(R.version.string,"\\n"); for (p in c("airpart","DAESC")) cat(p,if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "MISSING","\\n")'],
                   text=True, capture_output=True, cwd=ROOT)
report["R"] = {"returncode": r.returncode, "stdout": r.stdout, "stderr": r.stderr}
report["complete"] = all(p["available"] for p in report["packages"].values()) and r.returncode == 0 and "MISSING" not in r.stdout
print(json.dumps(report, indent=2))
sys.exit(0 if report["complete"] else 1)
