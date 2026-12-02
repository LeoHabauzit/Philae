import matplotlib.pyplot as plt
import numpy as np

u = [3, 4, 5, 7, 10, 20]
for i in u:
    try:
        cell = f"remeshed_gyroid_25_{i}"
        mean_stress = np.loadtxt(
            f"datas_simu_tet10/{cell}/SXX/data_tension/Stress_tension.txt"
        )
        mean_strain = np.loadtxt(
            f"datas_simu_tet10/{cell}/SXX/data_tension/MeanStrain_tension.txt"
        )
        plt.plot(mean_strain, mean_stress, linestyle="-", label=f"{i}_tet10")
    except FileNotFoundError:
        print("oua")

for i in u:
    try:
        cell = f"remeshed_gyroid_25_{i}"
        mean_stress = np.loadtxt(
            f"datas_simu/{cell}/SXX/data_tension/Stress_tension.txt"
        )
        mean_strain = np.loadtxt(
            f"datas_simu/{cell}/SXX/data_tension/MeanStrain_tension.txt"
        )
        plt.plot(mean_strain, mean_stress, linestyle="-.", label=f"{i}_tet4")
    except FileNotFoundError:
        print("ouo")

for i in u:
    try:
        cell = f"remeshed_gyroid_25_{i}"
        print(i)
        mean_stress = np.loadtxt(
            f"datas_simu_tet10r/{cell}/SXX/data_tension/Stress_tension.txt"
        )
        mean_strain = np.loadtxt(
            f"datas_simu_tet10r/{cell}/SXX/data_tension/MeanStrain_tension.txt"
        )
        plt.plot(mean_strain, mean_stress, linestyle="--", label=f"{i}_tet10r")
    except FileNotFoundError:
        print("ouee")
# cell = "remeshed_gyroid_25_035"
# mean_stress = np.loadtxt(f"datas_simu/{cell}/SXX/data_tension/Stress_tension.txt")
# mean_strain = np.loadtxt(f"datas_simu/{cell}/SXX/data_tension/MeanStrain_tension.txt")
# plt.plot(mean_strain, mean_stress, label="3,5")
# cell = "remeshed_gyroid_25_045"
# mean_stress = np.loadtxt(f"datas_simu/{cell}/SXX/data_tension/Stress_tension.txt")
# mean_strain = np.loadtxt(f"datas_simu/{cell}/SXX/data_tension/MeanStrain_tension.txt")
# plt.plot(mean_strain, mean_stress, label="4,5")

plt.legend()
plt.title("E11-S11")
plt.xlabel("E11[-]")
plt.ylabel("S11 [MPa]")
plt.grid(True)
plt.figure(figsize=(8, 5))
simu_time_tet4 = [
    2429.37,
    2034.14,
    523.68,
    313.20,
    215.14,
    125.37,
    97.91,
    111.01,
    92.91,
]
N_elts = [146730, 99351, 65278, 48715, 39019, 30265, 24845, 28458, 23654]
simu_time_tet4 = [
    2429.37,  # 3
    2034.14,  # 3,5
    523.68,  # 4
    313.20,  # 4,5
    215.14,  # 5
    125.37,  # 7
    97.91,  # 10
    111.01,  # 50
    92.91,  # 100
]
simu_time_tet4r = [
    433.889111995697,  # 4
    144.72532987594604,  # 5
    61.2311909198761,  # 7
    60.068723917007446,  # 10
    57.42691493034363,  # 50
    56.47597599029541,  # 100
]

simu_time_tet10r = [
    7981,  # 5
    2139,  # 7
    1928,  # 10
    1668,  # 20
]
simu_time_tet10 = [
    7462,  # 5
    2561,  # 7
    2238,  # 10
    1766, # 20
]
plt.plot(N_elts, simu_time_tet4, color="red", linestyle="--", marker="x")

plt.xlabel("Nombre d'éléments", fontsize=12)
plt.ylabel("Temps de calcul (s)", fontsize=12)
plt.title("Évolution du temps de calcul en fonction du nombre d'éléments")

# plt.grid(True, linestyle="--", alpha=0.5)
plt.tight_layout()
# plt.figure(3)
# erreur = []
list_elements = ["tet4", "tet10r", "tet10"]
# mean_stress_true = np.loadtxt(
#                         f"datas_simu_tet10/remeshed_gyroid_25_5/SXX/data_tension/Stress_tension.txt"
#                     )
# last_true = mean_stress_true[-1]
# for elt in list_elements:
#     for k in u:
#         try:
#             mean_stress = np.loadtxt(
#                         f"datas_simu_{elt}/{cell}/SXX/data_tension/Stress_tension.txt"
#                     )


plt.show()
