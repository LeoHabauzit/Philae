import matplotlib.pyplot as plt
import pandas as pd

# filename = "fea_gyroid_simulations/csv_files/fea_RandCell_SMRDI_2.csv"
filename = "lstm/dataset/0D_10k_G25_train_dataset.csv"
i = 5429
j = 101 * i
# e11, e22, e12, s11, s22, s12, time, sim_id = np.loadtxt(
#     filename,
#     delimiter=",",
#     skiprows=1,
#     max_rows=102,
#     usecols=(0, 1, 2),
#     unpack=True,
# )
df = pd.read_csv(filename)

e11 = df["total_strain_xx"].values[j : j + 101]
e22 = df["total_strain_yy"].values[j : j + 101]
e33 = df["total_strain_zz"].values[j : j + 101]
e12 = df["total_strain_xy"].values[j : j + 101]
e13 = df["total_strain_xz"].values[j : j + 101]
e23 = df["total_strain_yz"].values[j : j + 101]
s11 = df["stress_xx"].values[j : j + 101]
s22 = df["stress_yy"].values[j : j + 101]
s33 = df["stress_zz"].values[j : j + 101]
s12 = df["stress_xy"].values[j : j + 101]
s13 = df["stress_xz"].values[j : j + 101]
s23 = df["stress_yz"].values[j : j + 101]
time = df["timestep"].values[j : j + 101]

fig, axs = plt.subplots(2, 3, figsize=(15, 8))

axs[0, 0].plot(e11, s11, color="tab:blue")
axs[0, 0].set_title("E11-S11")
axs[0, 0].set_xlabel("E11[-]")
axs[0, 0].set_ylabel("S11 [MPa]")
axs[0, 0].grid(True)

axs[0, 1].plot(e22, s22, color="tab:orange")
axs[0, 1].set_title("E22-S22")
axs[0, 1].set_xlabel("E22[-]")
axs[0, 1].set_ylabel("S22 [MPa]")
axs[0, 1].grid(True)

axs[0, 2].plot(e33, s33, color="tab:green")
axs[0, 2].set_title("E33-S33")
axs[0, 2].set_xlabel("E33[-]")
axs[0, 2].set_ylabel("S33 [MPa]")
axs[0, 2].grid(True)

axs[1, 0].plot(e12, s12, color="tab:red")
axs[1, 0].set_xlabel("E12[-]")
axs[1, 0].set_title("E12-S12")
axs[1, 0].set_ylabel("S12 [MPa]")
axs[1, 0].grid(True)

axs[1, 1].plot(e13, s13, color="tab:purple")
axs[1, 1].set_title("E13-S13")
axs[1, 1].set_xlabel("E13[-]")
axs[1, 1].set_ylabel("S13 [MPa]")
axs[1, 1].grid(True)

axs[1, 2].plot(e23, s23, color="tab:brown")
axs[1, 2].set_title("E23-S23")
axs[1, 2].set_xlabel("E23[-]")
axs[1, 2].set_ylabel("S23 [MPa]")
axs[1, 2].grid(True)

fig.suptitle("Courbes contrainte-déformation", fontsize=16)
plt.tight_layout()
plt.show()
