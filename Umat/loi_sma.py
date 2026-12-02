import os
from pathlib import Path

import simcoon as sim

basedir = str(Path(__file__).parent)


def umat_sma(props, typesim, umat_name, save_data=False):

    nstatev = 50  # The number of scalar variables required, only the initial temperature is stored here

    ##local orientation
    psi_rve = 0.0
    theta_rve = 0.0
    phi_rve = 0.0
    solver_type = 0
    corate_type = 3

    # path_data = basedir + "Umat/data"
    path_results = basedir + f"/results_{umat_name}/"

    path_data = "Umat/data"
    pathfile = f"path_{typesim}.json"
    blocks, T_init, _ = sim.solver.load_path_json(os.path.join(path_data, pathfile))
    # Run the simulation
    res = sim.solver.solve(
        blocks,
        umat_name,
        props,
        nstatev,
        T_init=T_init,
        solver_type=solver_type,
        corate=corate_type,
        orientation=(psi_rve, theta_rve, phi_rve),
    )
    if save_data == True:
        df = res.to_dataframe()
        df.to_csv(os.path.join(path_results, f"results_{typesim}.csv"))
    return res


def umat_sma_random(props, umat_name, filename="path_random.json", save_data=False):

    nstatev = 50  # The number of scalar variables required, only the initial temperature is stored here

    ##local orientation
    psi_rve = 0.0
    theta_rve = 0.0
    phi_rve = 0.0
    solver_type = 0
    corate_type = 3

    path_results = basedir + f"/results_{umat_name}/"

    path_data = "Umat/data"
    pathfile = "path_random.json"
    blocks, T_init, _ = sim.solver.load_path_json(os.path.join(path_data, pathfile))
    # Run the simulation
    res = sim.solver.solve(
        blocks,
        umat_name,
        props,
        nstatev,
        T_init=T_init,
        solver_type=solver_type,
        corate=corate_type,
        orientation=(psi_rve, theta_rve, phi_rve),
    )
    if save_data == True:
        df = res.to_dataframe()
        df.to_csv(os.path.join(path_results, "results_random.csv"))
    return res
