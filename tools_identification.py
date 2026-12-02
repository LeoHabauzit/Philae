import os
import sys
from functools import partial

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator, interp1d
from scipy.optimize import Bounds, differential_evolution, root_scalar

from critere_contour.plot_criteria import *

# from simuEF.tools_fea import run_linear_homogenization
# parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
# sys.path.append(parent_dir)
from Umat.loi_sma import umat_sma


def setup_ax(ax, xlabel, ylabel):
    ax.spines["left"].set_position("zero")
    ax.spines["bottom"].set_position("zero")
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    ax.xaxis.set_ticks_position("bottom")
    ax.yaxis.set_ticks_position("left")
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    ax.text(280, 0, xlabel, fontsize=12, ha="right", va="bottom")
    ax.text(0, 280, ylabel, fontsize=12, ha="left", va="top")


def load_variable_props(filepath):
    """
    Lit un fichier texte et retourne un vecteur numpy
    contenant toutes les valeurs numériques trouvées.

    Ignore automatiquement les lignes non convertibles en float.
    """

    values = []

    with open(filepath, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                values.append(float(line))
            except ValueError:
                # Ignore les lignes texte comme "traction-compression"
                continue

    return np.array(values)


def get_martensite_temp(Mf, Dsf, T0):
    """@brief Calcule les températures de transformation martensitique à partir de Mf, Dsf et T0.
    # T0=Af+Ms / 2
    # Dtsf=Ms-Mf=Af-As

    Ms = Dsf + Mf
    Af = 2 * T0 - Ms
    As = Af - Dsf
    """
    # T0 = As + Ms / 2
    Ms = Dsf + Mf
    As = 2 * T0 - Ms
    Af = As + Dsf
    # Mf0 = T0 - Dsf - 5

    # Mf = Mf0
    # Ms = Dsf + Mf
    # As = 2 * T0 - Ms
    # Af = As + Dsf
    return Ms, As, Af


def calc_cost(props_var, list_typesim, umat, cell):
    losses = []
    data_simu_dir = f"simuEF/datas_simu/{cell}"
    vect_props = globals()[f"vect_props_{umat}"]

    for typesim in list_typesim:
        results_dir = typesim
        props = vect_props(props_var)
        res = umat_sma(props, typesim, umat)
        e11, e22, e33, e12, e13, e23 = res["Strain"]
        s11, s22, s33, s12, s13, s23 = res["Stress"]

        if typesim == "shear":
            strain_num = e12
            stress_num = s12
            stress_exp = np.loadtxt(
                f"{data_simu_dir}/SXY/data_{results_dir}/Stress_{results_dir}.txt"
            )
            strain_exp = np.loadtxt(
                f"{data_simu_dir}/SXY/data_{results_dir}/MeanStrain_{results_dir}.txt"
            )
        else:
            strain_num = e11
            stress_num = s11
            stress_exp = np.loadtxt(
                f"{data_simu_dir}/SXX/data_{results_dir}/Stress_{results_dir}.txt"
            )
            strain_exp = np.loadtxt(
                f"{data_simu_dir}/SXX/data_{results_dir}/MeanStrain_{results_dir}.txt"
            )

        interp = interp1d(
            strain_exp, stress_exp, kind="linear", fill_value="extrapolate"
        )
        stress_exp_interp = interp(strain_num)

        losses.append(np.mean((stress_exp_interp - stress_num) ** 2))
    loss = np.mean(losses)
    return loss


def vect_props_smaac(props_var, props_cubic):
    Hmax = props_var[0]
    sigmacrit = props_var[1]
    b_prager = props_var[2]
    n_prager = props_var[3]
    Mf0_test = props_var[4]
    Dsf = props_var[5]
    F = props_var[6]
    L = props_var[7]
    K = props_var[8]

    Ms0_test, As0_test, Af0_test = get_martensite_temp(
        Mf=Mf0_test, Dsf=Dsf, T0=Mf0_test + Dsf + 5
    )
    # print(Mf0_test + Dsf + 5)
    # print("Mf=", Mf0_test, "Ms=", Ms0_test, "As=", As0_test, "Af=", Af0_test)

    E = props_cubic[0]
    nu = props_cubic[1]
    G = props_cubic[2]

    alpha = 1.0e-4
    E_A = E
    E_M = E
    nu_A = nu
    nu_M = nu
    G_A = G
    G_M = G
    alphaA = alpha
    alphaM = alpha
    flagT = 0.0
    Hmin = 0.00
    k1 = 0.008
    C_A = 5.36
    C_M = 5.36
    sigmacaliber = 300.0
    n1 = 0.05
    n2 = 0.05
    n3 = 0.05
    n4 = 0.05
    c_lambda = 1.0e-6
    p0_lambda = 1.0e-3
    n_lambda = 1.0
    alpha_lambda = 1.0e8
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
            Ms0_test,
            Mf0_test,
            As0_test,
            Af0_test,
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


def vect_props_smrdi(props_var):
    Hmax = props_var[0]
    # sigmacrit = props_var[1]
    # Dsf = props_var[2]
    # T0 = props_var[3]
    YReo = props_var[1]
    HReo = props_var[2]
    # ETRmax = 3.52148833e-02
    b_prager = props_var[3]  # Prager parameter
    n_prager = props_var[4]
    lambda_Etr = props_var[5]  # Prager exponent

    if lambda_Etr >= Hmax:
        ETRmax = Hmax
    else:
        ETRmax = Hmax - lambda_Etr
    E = 4.14450723e04

    nu = 3.41537118e-01

    # h_max = 0.0418
    # sigma_crit = 0
    # Dsf = 12
    # T0 = 260

    sigmacrit = 6.30917661e-02
    Dsf = 4.70589705e00
    T0 = 2.60074757e02
    #####Calcul des températures martensitiques
    Mf0 = T0 - Dsf - 5
    Mf = Mf0
    Ms = Dsf + Mf
    As = 2 * T0 - Ms
    Af = As + Dsf
    #############################################
    flagT = 0  # Temperature extrapolation flag
    E_A = E  # Young's modulus of austenite (MPa)
    E_M = E  # Young's modulus of martensite (MPa)
    nu_A = nu  # Poisson's ratio of austenite
    nu_M = nu  # Poisson's ratio of martensite
    alphaA = 1.0e-6  # CTE of austenite
    alphaM = 1.0e-6  # CTE of martensite
    Hmin = Hmax  # Minimal transformation strain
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

    YReo = YReo
    HReo = HReo
    ETRmax = ETRmax
    c_lambdaReo = 1.0e-6
    p0_lambdaReo = 1.0e-3
    n_lambdaReo = 1.0e-3
    alpha_lambdaReo = 1.0e8

    full_props = np.array(
        [
            flagT,
            E_A,
            E_M,
            nu_A,
            nu_M,
            alphaA,
            alphaM,
            Hmin,
            Hmax,
            k1,
            sigmacrit,
            C_A,
            C_M,
            Ms0,
            Mf0,
            As0,
            Af0,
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
            YReo,
            HReo,
            ETRmax,
            c_lambdaReo,
            p0_lambdaReo,
            n_lambdaReo,
            alpha_lambdaReo,
        ]
    )

    return full_props


def vect_props_smadi(props_var):
    E = props_var[0]
    nu = props_var[1]
    Hmax = props_var[2]
    sigmacrit = props_var[3]
    Dsf = props_var[4]
    T0 = props_var[5]
    # E = 40538
    # nu = 0.349
    # h_max = 0.0418
    # sigma_crit = 0
    # Dsf = 12
    # T0 = 260
    #####Calcul des températures martensitiques
    Mf0 = T0 - Dsf - 5
    Mf = Mf0
    Ms = Dsf + Mf
    As = 2 * T0 - Ms
    Af = As + Dsf
    #############################################
    flagT = 0  # Temperature extrapolation flag
    E_A = E  # Young's modulus of austenite (MPa)
    E_M = E  # Young's modulus of martensite (MPa)
    nu_A = nu  # Poisson's ratio of austenite
    nu_M = nu  # Poisson's ratio of martensite
    alphaA = 1.0e-6  # CTE of austenite
    alphaM = 1.0e-6  # CTE of martensite
    Hmin = 0.0  # Minimal transformation strain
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
    b_prager = 0.5  # Prager parameter
    n_prager = 2.0  # Prager exponent
    c_lambda = 1.0e-6  # Penalty function start point
    p0_lambda = 1.0e-3  # Penalty function limit value
    n_lambda = 1.0  # Penalty function power law exponent
    alpha_lambda = 1.0e8  # Penalty function power law parameter
    full_props = np.array(
        [
            flagT,
            E_A,
            E_M,
            nu_A,
            nu_M,
            alphaA,
            alphaM,
            Hmin,
            Hmax,
            k1,
            sigmacrit,
            C_A,
            C_M,
            Ms0,
            Mf0,
            As0,
            Af0,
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
        ]
    )

    return full_props


def plot_isosurface_strut_material(full_props, xi_values, cell, axes, i=0):
    ax = axes[0]
    # -------------------------------------------Partie dans le plan (S11,S22)--------------------------------------
    typesim_to_loads = {
        "tension",
        "biaxial_tension",
        "compression",
        "biaxial_compression",
        "tencomp",
        # "shear",
    }
    for xi in xi_values:
        if i == 1:
            plot_drucker_radius(ax, full_props, xi, T=300.0, plane="s11-s22")
        else:
            plot_drucker_ani_radius(ax, full_props, xi, T=300.0, plane="s11-s22")
    # plot_drucker_ani_radius(ax, props, xi=0.01, T=300.0, plane="s11-s22")

    X_points = []
    Y_points = []

    for typesim in typesim_to_loads:
        coords_typesim = find_first_stress_at_xi_limit(typesim, xi_lim=0.01, cell=cell)

        if typesim in ["tension", "compression", "tencomp"]:
            X_points.append(coords_typesim[0])
            Y_points.append(coords_typesim[1])

            X_points.append(coords_typesim[1])
            Y_points.append(coords_typesim[0])

        else:
            X_points.append(coords_typesim[0])
            Y_points.append(coords_typesim[1])

    ax.scatter(X_points, Y_points, label=r"Cuboctahedron 40 $\xi=0.01$")

    setup_ax(ax, r"$\sigma_{11} [MPa]$", r"$\sigma_{22} [MPa]$")
    # ax.legend(fontsize=8)

    # -------------------------------------------Partie dans le plan (S11,S12)--------------------------------------

    typesim_to_loads = {
        "tension",
        # "biaxial_tension",
        "compression",
        # "biaxial_compression",
        # "tencomp",
        "shear",
    }
    ax = axes[1]
    # plot_drucker_radius(ax, full_props, xi=xi_modif, T=300.0, plane="s11-s12")
    for xi in xi_values:
        if i == 1:
            plot_drucker_radius(ax, full_props, xi, T=300.0, plane="s11-s12")
        else:
            plot_drucker_ani_radius(ax, full_props, xi, T=300.0, plane="s11-s12")

    # for typemat in materials_to_load:
    X_points = []
    Y_points = []

    for typesim in typesim_to_loads:
        coords_typesim = find_first_stress_at_xi_limit(typesim, xi_lim=0.01, cell=cell)

        if typesim in ["shear"]:
            X_points.append(coords_typesim[0])
            Y_points.append(coords_typesim[2])

            X_points.append(coords_typesim[0])
            Y_points.append(-coords_typesim[2])

        else:
            X_points.append(coords_typesim[0])
            Y_points.append(coords_typesim[2])

    ax.scatter(X_points, Y_points, label="Cubctahedron 40")

    setup_ax(ax, r"$\sigma_{11} [MPa]$", r"$\sigma_{12} [MPa]$")
    handles, labels = ax.get_legend_handles_labels()
    # ax.legend(
    #     dict(zip(labels, handles)).values(),
    #     dict(zip(labels, handles)).keys(),
    #     fontsize=8,
    #     bbox_to_anchor=(1.05, 1),
    #     loc="upper center",
    # )


def plot_stress_strain_loads(full_props, UMAT, cell, axs, color="orange"):
    data_simu_dir = f"datas_simu_tet10/{cell}"
    typesim_to_loads = {
        "tension",
        "biaxial_tension",
        "compression",
        "biaxial_compression",
        "tencomp",
        "shear",
    }

    for i, typesim in enumerate(sorted(typesim_to_loads)):
        losses = []
        row = i // 3
        col = i % 3

        ax = axs[row, col]

        res = umat_sma(full_props, typesim, UMAT)
        e11, e22, e33, e12, e13, e23 = res["Strain"]
        s11, s22, s33, s12, s13, s23 = res["Stress"]

        if typesim == "shear":
            strain_num = e12
            stress_num = s12
            stress_exp = np.loadtxt(
                f"{data_simu_dir}/SXY/data_{typesim}/Stress_{typesim}.txt"
            )
            strain_exp = np.loadtxt(
                f"{data_simu_dir}/SXY/data_{typesim}/MeanStrain_{typesim}.txt"
            )
            ax.set_xlabel(r"$\varepsilon_{12} [-]$")
            ax.set_ylabel(r"$\sigma_{12} [MPa]$")

        else:
            strain_num = e11
            stress_num = s11
            stress_exp = np.loadtxt(
                f"{data_simu_dir}/SXX/data_{typesim}/Stress_{typesim}.txt"
            )
            strain_exp = np.loadtxt(
                f"{data_simu_dir}/SXX/data_{typesim}/MeanStrain_{typesim}.txt"
            )
            ax.set_xlabel(r"$\varepsilon_{11} [-]$")
            ax.set_ylabel(r"$\sigma_{11} [MPa]$")

        ax.plot(
            strain_exp,
            stress_exp,
            label="Gyroid FEA",
            c="blue",
        )
        ax.plot(strain_num, stress_num, c=color, label="0D model", linestyle="--")

        ax.grid()
        ax.legend()
        ax.set_title(typesim)

        if typesim == "tencomp":
            ax = axs[0, 3]
            strain_num = e22
            stress_num = s22
            stress_exp = np.loadtxt(
                f"{data_simu_dir}/SYY/data_{typesim}/Stress_{typesim}.txt"
            )
            strain_exp = np.loadtxt(
                f"{data_simu_dir}/SYY/data_{typesim}/MeanStrain_{typesim}.txt"
            )
            ax.set_xlabel(r"$\varepsilon_{22} [-]$")
            ax.set_ylabel(r"$\sigma_{22} [MPa]$")
            ax.plot(
                strain_exp,
                stress_exp,
                label="Gyroid FEA",
                c="blue",
            )
            ax.plot(strain_num, stress_num, c=color, label="0D model", linestyle="--")

            ax.grid()
            ax.legend()
            ax.set_title(typesim)

    # plt.suptitle(f"{cell}")

    plt.tight_layout()

    # plt.title(f"Plot {typesim}")
    plt.legend(loc="upper left", fontsize=6)
    plt.grid(True)
    # plt.xlabel("E11[%]")
    # plt.ylabel("S11 [MPa]")


def evol_diff_smaac(bounds, cell, n_iter):
    all_params = {}
    typesim_to_loads = {
        "tension",
        "biaxial_tension",
        "compression",
        "biaxial_compression",
        "tencomp",
        "shear",
    }
    props_cubic = run_linear_homogenization(f"{cell}")
    loss = partial(
        calc_cost_smaac,
        list_typesim=typesim_to_loads,
        cell=cell,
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
        f"results_params/params_strain_{cell}.txt",
        index=False,
        sep=" ",
        float_format="%.8e",
    )


def evol_diff_smadi(bounds, cell, n_iter):
    all_params = {}
    typesim_to_loads = {
        "tension",
        "biaxial_tension",
        "compression",
        "biaxial_compression",
        "tencomp",
        "shear",
    }
    # props_cubic = run_linear_homogenization(f"{cell}")
    loss = partial(
        calc_cost_smadi,
        list_typesim=typesim_to_loads,
        cell=cell,
    )
    result = differential_evolution(
        func=loss,
        bounds=bounds,
        maxiter=n_iter,
        tol=1e-4,
        disp=True,
    )

    all_params["smadi"] = result.x
    df = pd.DataFrame(all_params)
    df.to_csv(
        f"results_params/params_smadi_{cell}.txt",
        index=False,
        sep=" ",
        float_format="%.8e",
    )


def run_homogeneisation_smaac(cell):
    bounds = [
        (0.02, 0.12),  # Hmax
        (0, 100),  # sigma crit
        (-2.0, 2.0),  # b
        (0.1, 5),  # n
        (250, 280),  # Mf0
        (20, 50),  # dsf
        (0, 10),  # F
        (0, 10),  # L
        (0, 10),  # K
    ]

    evol_diff_smaac(bounds, cell, n_iter=40)


def run_homogeneisation_smadi(cell):
    bounds = [
        (5000, 12000),  # E
        (1.0, 11.0),  # C_A C_M
        (0.02, 0.12),  # Hmax
        (0, 100),  # sigma crit
        (0, 80),  # dT
        (0, 400),  # sigma caliber
        (-2.0, 2.0),
        (0.1, 5),  # b  # n
    ]

    evol_diff_smadi(bounds, cell=cell, n_iter=40)
