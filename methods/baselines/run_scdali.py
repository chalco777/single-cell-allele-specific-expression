"""Prepared-input author scDALI runner; not yet validated against installed package."""
import argparse
import json
import sys
import time
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--cores", type=int, default=1)
    args = parser.parse_args()
    if sys.version_info >= (3,10):
        parser.error("Author-supported scDALI environment requires Python <3.10; use isolated legacy env")
    from scdali import run_tests
    import scdali
    data = np.load(args.input, allow_pickle=False)
    A,D,X,E = [data[k] for k in ("A","D","X","cell_state")]
    if A.ndim != 2 or A.shape != D.shape or X.shape[0] != A.shape[0] or E.shape[0] != A.shape[0]:
        raise ValueError("Mismatched matrices")
    if not all(np.isfinite(v).all() for v in (A,D,X,E)) or (A<0).any() or (A>D).any() or (D!=np.floor(D)).any() or (A!=np.floor(A)).any():
        raise ValueError("Invalid integer allele counts or design")
    if np.linalg.matrix_rank(X) != X.shape[1] or len(data["feature_id"]) != A.shape[1]:
        raise ValueError("Invalid nuisance design/feature IDs")
    began = time.perf_counter()
    native = run_tests(A=A,D=D,model="scDALI-Het",X=X,cell_state=E,n_cores=args.cores)
    metadata = json.dumps({"python":sys.version,"version":getattr(scdali,"__version__","unknown"),
                           "seconds":time.perf_counter()-began,"model":"scDALI-Het"})
    np.savez_compressed(args.output,feature_id=data["feature_id"],metadata=metadata,**native)


if __name__ == "__main__":
    main()
