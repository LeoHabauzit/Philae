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

import sys
import time
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parent.parent))
from tools_database import generate_data_csv, read_data

from tools_identification import *


def vect_props(props_var, props_cubic):
    Hmax = props_var[0]
    sigmacrit = props_var[1]
    b_prager = props_var[2]
    n_prager = props_var[3]
    T0 = props_var[4]
    Dsf = props_var[5]
    F = props_var[6]
    L = props_var[7]
    K = props_var[8]

    #####Calcul des températures martensitiques
    Mf0 = T0 - Dsf - 5
    Mf = Mf0
    Ms = Dsf + Mf
    As = 2 * T0 - Ms
    Af = As + Dsf
    # print(Mf0_test + Dsf + 5)
    # print("Mf=", Mf, "Ms=", Ms, "As=", As, "Af=", Af)

    E = props_cubic[0]
    nu = props_cubic[1]
    G = props_cubic[2]
    #############################################
    flagT = 0  # Temperature extrapolation flag
    E_A = E  # Young's modulus of austenite (MPa)
    E_M = E  # Young's modulus of martensite (MPa)
    nu_A = nu  # Poisson's ratio of austenite
    nu_M = nu  # Poisson's ratio of martensite
    G_A = G
    G_M = G
    alphaA = 1.0e-6  # CTE of austenite
    alphaM = 1.0e-6  # CTE of martensite
    Hmin = 0  # Minimal transformation strain
    Hmax = Hmax  # Maximal transformation strain
    k1 = 0.021  # Exponential evolution parameter
    sigmacrit = sigmacrit  # Critical stress
    C_A = 10.0  # Clausius-Clapeyron slope (M -> A)
    C_M = 10.0  # Clausius-Clapeyron slope (A -> M)
    Ms0 = Ms  # Martensite start temperature (K)
    Mf0 = Mf  # Martensite finish temperature (K)
    As0 = As  # Austenite start temperature (K)
    Af0 = Af  # Austenite finish temperature (K)
    n1 = 0.2  # Martensite start smooth exponent
    n2 = 0.2  # Martensite finish smooth exponent
    n3 = 0.2  # Austenite start smooth exponent
    n4 = 0.2  # Austenite finish smooth exponent
    sigmacaliber = 300.0  # Calibration stress (MPa)
    # b_prager = 0.5  # Prager parameter
    # n_prager = 2.0  # Prager exponent
    c_lambda = 1.0e-6  # Penalty function start point
    p0_lambda = 1.0e-3  # Penalty function limit value
    n_lambda = 1.0  # Penalty function power law exponent
    alpha_lambda = 1.0e8  # Penalty function power law parameter

    F_dfa = F
    G_dfa = F_dfa
    H_dfa = F_dfa
    L_dfa = L
    M_dfa = L_dfa
    N_dfa = L_dfa
    K_dfa = K
    full_props = np.array(
        [
            flagT,
            E_A,
            E_M,
            nu_A,
            nu_M,
            G_A,
            G_M,
            alphaA,
            alphaM,
            Hmin,
            Hmax,
            k1,
            sigmacrit,
            C_A,
            C_M,
            Ms,
            Mf,
            As,
            Af,
            n1,
            n2,
            n3,
            n4,
            sigmacaliber,
            b_prager,
            n_prager,
            c_lambda,
            p0_lambda,
            n_lambda,
            alpha_lambda,
            F_dfa,
            G_dfa,
            H_dfa,
            L_dfa,
            M_dfa,
            N_dfa,
            K_dfa,
        ]
    )

    return full_props


# import matplotlib as mpl
t1 = time.time()
cell = "Gyroid25"
props_var = load_variable_props("results_params/params_smaac_Gyroid25_reo.txt")
# E, nu et G d'un gyroid 25% de densité donnés par "linear_homogeneisation.py"
props_cubic = [3.97615935e03, 3.23099492e-01, 1.72054815e03]
finalprops = vect_props(props_var, props_cubic)

# props = read_props("simuEF/params_sma_init.txt")
generate_data_csv(
    finalprops,
    3000,
    csv_file=f"lstm/dataset/{cell}_test_dataset.csv",
    strain_lim=0.05,
)
# read_data("lstm/train_dataset.csv", i=1)
t2 = time.time()
print(f"Time taken: {t2 - t1:.2f} seconds")
