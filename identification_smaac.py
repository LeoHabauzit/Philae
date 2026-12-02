# import numpy as np
# import pandas as pd

from functools import partial

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import interp1d
from scipy.optimize import differential_evolution
from sklearn.metrics import mean_squared_error

from tools_identification import *
from Umat.loi_sma import umat_sma

###############Paramètres#####################
evol_diff = False  # True to start the optimisation algorithm
name_params = "results_params_smaac_all.txt"  # File with the final parameters
cell = "remeshed_gyroid_25_5"
n_iter = 20

# Parameters found with a first optimisation with those variables
# E_init = 4.14450723e04
# nu_init = 3.41537118e-01
# sigmacrit_init = 6.30917661e-02
# Hmax_init = 4.65301060e-02
# b_prager_init = 7.92456238e-01
# n_prager_init = 2.43340335e00


# -----------------------------------------------------------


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
    # Ms0 = Ms  # Martensite start temperature (K)
    # Mf0 = Mf  # Martensite finish temperature (K)
    # As0 = As  # Austenite start temperature (K)
    # Af0 = Af  # Austenite finish temperature (K)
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


def calc_cost_smaac(props_var, props_cubic, list_typesim):
    losses = []
    data_simu_dir = f"datas_simu_tet10/{cell}"
    try:
        for typesim in list_typesim:
            results_dir = typesim
            props = vect_props(props_var, props_cubic)
            res = umat_sma(props, typesim, "SMAAC", save_data=False)

            e11, e22, e33, e12, e13, e23 = res["Strain"]
            s11, s22, s33, s12, s13, s23 = res["Stress"]

            # Définition des composantes à comparer
            if typesim == "shear":
                components = [("SXY", e12, s12)]
            elif typesim == "tencomp":
                components = [("SXX", e11, s11), ("SYY", e22, s22)]
            else:
                components = [("SXX", e11, s11)]

            for direction, strain_num, stress_num in components:
                stress_exp = np.loadtxt(
                    f"{data_simu_dir}/{direction}/data_{results_dir}/Stress_{results_dir}.txt"
                )
                strain_exp = np.loadtxt(
                    f"{data_simu_dir}/{direction}/data_{results_dir}/MeanStrain_{results_dir}.txt"
                )

                interp = interp1d(
                    strain_exp, stress_exp, kind="linear", fill_value="extrapolate"
                )

                stress_exp_interp = interp(strain_num)

                losses.append(mean_squared_error(stress_exp_interp, stress_num))

        loss = np.mean(losses)

        print(f"loss = {loss}")
    except RuntimeError as e:
        print(f"Simulation échouée : props_var = {props_var}, erreur : {e}")

        # Retourner une pénalité élevée
        return 1e10

    return loss


if evol_diff == True:
    """
    =============================================================================
    Partie Évolution Différentielle pour l'identification des paramètres du modèle SMAAC
    =============================================================================
    """
    bounds = [
        (0, 0.5),  # Hmax
        (0, 100),  # sigma crit
        (0, 2.0),  # b
        (0.1, 5),  # n
        (250, 300),  # T0
        (5, 50),  # dsf
        (0, 15),  # F
        (0, 15),  # L
        (0, 15),  # K
    ]

    all_params = {}
    typesim_to_loads = {
        "tension",
        "biaxial_tension",
        "compression",
        "biaxial_compression",
        "tencomp",
        "shear",
    }
    ###for gyroid 25% density E, nu, G parameters given by "linear_homogeneisation.py"
    props_cubic = [3.97615935e03, 3.23099492e-01, 1.72054815e03]
    loss = partial(
        calc_cost_smaac,
        list_typesim=typesim_to_loads,
        # cell=cell,
        props_cubic=props_cubic,
    )
    result = differential_evolution(
        func=loss,
        bounds=bounds,
        maxiter=n_iter,
        tol=1e-4,
        disp=True,
    )

    all_params["smaac"] = result.x
    df = pd.DataFrame(all_params)
    df.to_csv(
        name_params,
        index=False,
        sep=" ",
        float_format="%.8e",
    )

else:
    typesim_to_loads = {
        "tension",
        "biaxial_tension",
        "compression",
        "biaxial_compression",
        "tencomp",
        "shear",
    }
    props_var = np.loadtxt(name_params, delimiter=" ", skiprows=1, unpack=True)
    print("props_var = ", props_var)
    umat_name = "SMAAC"  # 5 character code for the SMA transformation model
    # E, nu et G d'un gyroid 25% de densité donnés par "linear_homogeneisation.py"
    props_cubic = [3.97615935e03, 3.23099492e-01, 1.72054815e03]
    props = vect_props(props_var, props_cubic)
    calc_cost_smaac(props_var, props_cubic, typesim_to_loads)
    fig, axes_strain = plt.subplots(2, 4, figsize=(13, 8))
    plot_stress_strain_loads(props, "SMAAC", cell, axes_strain)

    plt.show()
