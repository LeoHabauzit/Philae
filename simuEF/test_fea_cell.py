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
from tools_fea import *

material_law = "SMADI"
cell = "Diamond40"
meshfile = f"simuEF/cellules/{cell}.vtk"
typesim = "tension"

props_init = read_props("simuEF/params_sma_grabe.txt")

print("Running " + typesim + " FE computation")
results_dir = str(Path(__file__).parent) + "/fdz_files/" + typesim
print(results_dir)
output_file = typesim
if not (os.path.isdir(results_dir)):
    os.mkdir(results_dir)

output_file_ext: str = "fdz"
temp = 300.0

fd.ModelingSpace("3D")

mesh = fd.Mesh.read(meshfile)
bounds = mesh.bounding_box

center = mesh.nearest_node(mesh.bounding_box.center)
print(material_law)
material = fd.constitutivelaw.Simcoon(material_law, props_init)
weakform = fd.weakform.StressEquilibrium(material, nlgeom=False)
assembly = fd.Assembly.create(weakform, mesh)
if isinstance(temp, float):
    assembly.sv["Temp"] = temp * np.ones(assembly.n_gauss_points, order="F")

pb = fd.problem.NonLinear(assembly)
pb.set_solver("direct")
pb.add_output(
    results_dir + "/" + output_file,
    assembly,
    [
        "Disp",
        "Stress",
        "Strain",
        "Fext",
        "Statev",
        "MeanStrain",
        "Fext(MeanStrain)",
    ],
    file_format=output_file_ext,
    compressed=True,
)

pb.bc.add(fd.constraint.PeriodicBC(periodicity_type="small_strain", dim=3))

strain_components = ["E_xx", "E_yy", "E_xy"]
load = [0.05, 0, 0]
for comp, value in zip(strain_components, load):
    if value != 0:
        print(f"pb.bc.add(Dirichlet, {comp}, {value})")
        pb.bc.add("Dirichlet", comp, value)

center = mesh.nearest_node(mesh.bounding_box.center)
pb.bc.add("Dirichlet", center, "Disp", 0)

pb.nlsolve(dt=0.2, tmax=1, update_dt=True, print_info=1, interval_output=0.01)


