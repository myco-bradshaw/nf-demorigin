#!/usr/bin/env python3
"""Time the computation GADMA repeats most: a 3-population moments SFS under a split model.

Run in the GADMA image and in a conda build of containers/environment.gadma.yml (CI's `images` job) to
compare their speed. Prints the CPUs the process sees, thread settings, package versions and the timing.
"""
import os
import platform
import time

import numpy as np

print("cpus seen:", os.cpu_count(), "| affinity:", len(os.sched_getaffinity(0)), "| machine:", platform.machine())
for v in ("DEMORIGIN_CPUS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "HOME", "MPLCONFIGDIR"):
    print(f"{v}={os.environ.get(v)}")
import moments  # noqa: E402

print("python", platform.python_version(), "| numpy", np.__version__, "| moments", moments.__version__)
try:
    import scipy
    print("scipy", scipy.__version__)
except ImportError:
    pass
try:
    from threadpoolctl import threadpool_info
    for t in threadpool_info():
        print("threadpool:", t.get("internal_api"), t.get("num_threads"), t.get("version"))
except ImportError:
    print("threadpool: threadpoolctl not installed")


def model(ns):
    fs = moments.Demographics1D.snm([sum(ns)])
    fs = fs.split(0, ns[0], ns[1] + ns[2])
    fs.integrate([1.0, 2.0], 0.3, m=[[0, 1.0], [1.0, 0]])
    fs = fs.split(1, ns[1], ns[2])
    fs.integrate([1.0, 2.0, 0.5], 0.2, m=np.ones((3, 3)) - np.eye(3))
    return fs


ns = [10, 10, 10]
model(ns)                                   # warm-up (imports, compiled code)
t0 = time.perf_counter()
n = 5
for _ in range(n):
    fs = model(ns)
dt = (time.perf_counter() - t0) / n
print(f"BENCH 3-population moments model, n={ns}: {dt:.3f} s per evaluation (sum {fs.S():.4f})")
