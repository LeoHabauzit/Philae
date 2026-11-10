import matplotlib.pyplot as plt
import numpy as np

u = [3, 4, 5, 7, 10, 50, 100]
for i in u:
    cell = f"remeshed_gyroid_25_{i}"
    mean_stress = np.loadtxt(f"datas_simu/{cell}/SXX/data_tension/Stress_tension.txt")
    mean_strain = np.loadtxt(
        f"datas_simu/{cell}/SXX/data_tension/MeanStrain_tension.txt"
    )
    plt.plot(mean_strain, mean_stress, label=f"{i}")
cell = "remeshed_gyroid_25_035"
mean_stress = np.loadtxt(f"datas_simu/{cell}/SXX/data_tension/Stress_tension.txt")
mean_strain = np.loadtxt(f"datas_simu/{cell}/SXX/data_tension/MeanStrain_tension.txt")
plt.plot(mean_strain, mean_stress, label="3,5")
cell = "remeshed_gyroid_25_045"
mean_stress = np.loadtxt(f"datas_simu/{cell}/SXX/data_tension/Stress_tension.txt")
mean_strain = np.loadtxt(f"datas_simu/{cell}/SXX/data_tension/MeanStrain_tension.txt")
plt.plot(mean_strain, mean_stress, label="4,5")

plt.legend()
plt.title("E11-S11")
plt.xlabel("E11[-]")
plt.ylabel("S11 [MPa]")
plt.grid(True)
plt.figure(figsize=(8, 5))
simu_time = [2429.37, 2034.14, 523.68, 313.20, 215.14, 125.37, 97.91, 111.01, 92.91]
N_elts = [146730, 99351, 65278, 48715, 39019, 30265, 24845, 28458, 23654]

plt.plot(N_elts, simu_time, color="red", linestyle="--", marker="x")

plt.xlabel("Nombre d'éléments", fontsize=12)
plt.ylabel("Temps de calcul (s)", fontsize=12)
plt.title("Évolution du temps de calcul en fonction du nombre d'éléments")

# plt.grid(True, linestyle="--", alpha=0.5)
plt.tight_layout()

plt.show()
