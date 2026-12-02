import os

os.environ["OMP_NUM_THREADS"] = "1"  # avant tout import de simcoon/fedoo
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

try:
    from scipy.sparse.linalg._dsolve.linsolve import useUmfpack as _scipy_uu

    if not hasattr(_scipy_uu, "u"):
        _scipy_uu.u = True  # active umfpack, évite le crash dans base.py
except Exception:
    pass
from pathlib import Path

import fedoo as fd
import numpy as np

# from fedoo.core.boundary_conditions import ListBC, BoundaryCondition
# import Pat
from simuEF.tools_fea import *
from tools_identification import *

run_linear_homogenization(
    cell="remeshed_gyroid_25_4",
    young_modulus=4.14450723e04,
    poisson_ratio=3.41537118e-01,
)
