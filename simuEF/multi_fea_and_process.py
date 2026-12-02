import os
import time

os.environ["OMP_NUM_THREADS"] = "1"  # avant tout import de simcoon/fedoo
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

try:
    from scipy.sparse.linalg._dsolve.linsolve import useUmfpack as _scipy_uu

    if not hasattr(_scipy_uu, "u"):
        _scipy_uu.u = True  # active umfpack, évite le crash dans base.py
except Exception:
    pass

import fedoo as fd

# from fedoo.core.boundary_conditions import ListBC, BoundaryCondition
# import Pat
from tools_fea import *

np.float_ = np.float64
cell = "remeshed_gyroid_25_4"
meshfile = f"cellules/{cell}.vtk"

material_law = "SMADI"

props = read_props("simuEF/params_sma_grabe_smadi.txt")

typesim_to_loads = define_typesim_to_loads(0.05)

for typesim in typesim_to_loads.keys():
    load = typesim_to_loads.get(typesim)
    t1 = time.time()
    cell_fea(props, material_law, typesim, load, cell)
    print("time simu =", time.time() - t1)
    process_data_fea(typesim, cell)
#     erase_fea_file(typesim)

plot_results_fea(cell, typesim_to_loads)
plt.show()
