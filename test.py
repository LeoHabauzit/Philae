from tools_identification import *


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

    T0 = Mf0_test + Dsf + 5
    Ms = Dsf + Mf0_test
    As = 2 * T0 - Ms
    Af = As + Dsf

    Ms0_test, As0_test, Af0_test = Ms, As, Af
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


props_var_smaac = load_variable_props("results_params/params_smaac_Cuboctahedron40.txt")

props_cubic = [1.14423862e04, 2.70170363e-01, 4.19913212e03]
props = vect_props_smaac(props_var_smaac, props_cubic)
fig, axes_strain = plt.subplots(2, 4, figsize=(10, 8))
# plot_stress_strain_loads(
#     props, UMAT="SMAAC", cell="remeshed_gyroid_25_5", axs=axes_strain, color="orange"
# )
plot_stress_strain_loads(
    props, UMAT="SMAAC", cell="remeshed_gyroid_25_5", axs=axes_strain, color="orange"
)
plt.show()
print(props)
