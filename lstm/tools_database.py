import json
import os
import random
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.append(str(Path(__file__).resolve().parent.parent))

from Umat.loi_sma import umat_sma_random


def generer_path_json(
    filename,
    n_steps=2,
    Dn_inc=0.001,
    temperature_initiale=300.0,
    strain_lim=0.05,
    strain_target=None,
):
    # Génération des contraintes
    if strain_target is None:
        strain = np.random.uniform(-strain_lim, strain_lim, (1, 6))
    else:
        strain = np.asarray(strain_target).reshape(1, 6)

    # Premier step : chargement
    step_1 = {
        "thermomechanical": False,
        "mode": "linear",
        "time": 50.0,
        "ninc": 50,
        "Dn_init": 1.0,
        "Dn_mini": 1.0,
        "control": ["strain", "strain", "strain", "strain", "strain", "strain"],
        "value": strain[0].tolist(),
        "T_final": float(temperature_initiale),
    }

    # Deuxième step : retour à zéro
    step_2 = {
        "thermomechanical": False,
        "mode": "linear",
        "time": 50.0,
        "ninc": 50,
        "Dn_init": 1.0,
        "Dn_mini": 1.0,
        "control": ["strain", "strain", "strain", "strain", "strain", "strain"],
        "value": [0.0] * 6,
        "T_final": float(temperature_initiale),
    }

    # Structure complète du JSON
    data = {
        "initial_temperature": float(temperature_initiale),
        "corate": "logarithmic_R",
        "blocks": [
            {"control_type": "small_strain", "ncycle": 1, "steps": [step_1, step_2]}
        ],
    }

    # Écriture du fichier JSON
    with open(filename, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)


def add_zeros_to_arrays(variables):
    return [np.insert(v, 0, 0) for v in variables]


def generate_data_csv(
    props,
    n_simulations,
    umat_name="SMAAC",
    csv_file="lstm/dataset/train_dataset.csv",
    strain_lim=0.05,
):
    os.remove(csv_file) if os.path.exists(csv_file) else None

    sim_ids = np.random.choice(np.arange(1, 10001), size=n_simulations, replace=False)
    for k in range(n_simulations):
        print(k)
        generer_path_json(
            filename="Umat/data/path_random.json",
            temperature_initiale=300,
            Dn_inc=0.02,
            strain_lim=strain_lim,
        )
        res = umat_sma_random(props, umat_name)
        os.remove("Umat/data/path_random.json")
        outputfile_global = f"Umat/results_{umat_name}/results_random_global-0.txt"

        e11, e22, e33, e12, e13, e23 = res["Strain"]
        s11, s22, s33, s12, s13, s23 = res["Stress"]
        time = res["Time"]
        sim_id = np.full(len(time), sim_ids[k])
        (time, e11, e22, e33, e12, e13, e23, s11, s22, s33, s12, s13, s23, sim_id) = (
            add_zeros_to_arrays(
                [
                    time,
                    e11,
                    e22,
                    e33,
                    e12,
                    e13,
                    e23,
                    s11,
                    s22,
                    s33,
                    s12,
                    s13,
                    s23,
                    sim_id,
                ]
            )
        )

        df = pd.DataFrame(
            {
                "total_strain_xx": e11,
                "total_strain_yy": e22,
                "total_strain_zz": e33,
                "total_strain_xy": e12,
                "total_strain_xz": e13,
                "total_strain_yz": e23,
                "stress_xx": s11,
                "stress_yy": s22,
                "stress_zz": s33,
                "stress_xy": s12,
                "stress_xz": s13,
                "stress_yz": s23,
                "timestep": time,
                "simulation_load_id": sim_id,
            }
        )

        if not os.path.isfile(csv_file):
            df.to_csv(csv_file, index=False)
        else:
            # append sans réécrire les colonnes
            df.to_csv(csv_file, mode="a", header=False, index=False)

    print("Toutes les simulations ont été ajoutées.")


def read_data(filename, i=0):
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

    # ---------- Contraintes s ----------
    axs[0, 0].plot(time, s11, color="tab:blue")
    axs[0, 0].set_title("S11")
    axs[0, 0].set_ylabel("S11 [MPa]")
    axs[0, 0].set_xlabel("Time (s)")
    axs[0, 0].grid(True)

    axs[0, 1].plot(time, s22, color="tab:orange")
    axs[0, 1].set_title("S22")
    axs[0, 1].set_ylabel("S22 [MPa]")
    axs[0, 1].set_xlabel("Time (s)")
    axs[0, 1].grid(True)

    axs[0, 2].plot(time, s33, color="tab:green")
    axs[0, 2].set_title("S33")
    axs[0, 2].set_ylabel("S33 [MPa]")
    axs[0, 2].set_xlabel("Time (s)")
    axs[0, 2].grid(True)

    axs[1, 0].plot(time, s12, color="tab:red")
    axs[1, 0].set_title("S12 ")
    axs[1, 0].set_xlabel("Time (s)")
    axs[1, 0].set_ylabel("S12 [MPa]")
    axs[1, 0].grid(True)

    axs[1, 1].plot(time, s13, color="tab:purple")
    axs[1, 1].set_title("S13")
    axs[1, 1].set_xlabel("Time (s)")
    axs[1, 1].set_ylabel("S13 [MPa]")
    axs[1, 1].grid(True)

    axs[1, 2].plot(time, s23, color="tab:brown")
    axs[1, 2].set_title("S23")
    axs[1, 2].set_xlabel("Time (s)")
    axs[1, 2].set_ylabel("S23 [MPa]")
    axs[1, 2].grid(True)

    fig.suptitle("Contraintes S", fontsize=16)
    plt.tight_layout()
    plt.show()

    # ---------- Déformations e ----------’
    fig, axs = plt.subplots(2, 3, figsize=(15, 8), sharex=True)

    axs[0, 0].plot(time, e11, color="tab:blue")
    axs[0, 0].set_title("E11")
    axs[0, 0].set_ylabel("E [–]")
    axs[0, 0].grid(True)

    axs[0, 1].plot(time, e22, color="tab:orange")
    axs[0, 1].set_title("E22")
    axs[0, 1].grid(True)

    axs[0, 2].plot(time, e33, color="tab:green")
    axs[0, 2].set_title("E33")
    axs[0, 2].grid(True)

    axs[1, 0].plot(time, e12, color="tab:red")
    axs[1, 0].set_title("E12")
    axs[1, 0].set_xlabel("Temps (s)")
    axs[1, 0].set_ylabel("E [–]")
    axs[1, 0].grid(True)

    axs[1, 1].plot(time, e13, color="tab:purple")
    axs[1, 1].set_title("E13")
    axs[1, 1].set_xlabel("Temps (s)")
    axs[1, 1].grid(True)

    axs[1, 2].plot(time, e23, color="tab:brown")
    axs[1, 2].set_title("E23")
    axs[1, 2].set_xlabel("Temps (s)")
    axs[1, 2].grid(True)

    fig.suptitle("Déformations E", fontsize=16)
    # ---------- Déformations e-s ----------’
    fig, axs = plt.subplots(2, 3, figsize=(15, 8), sharex=True)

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


def read_multiple_data(dict_file=None, i=0):
    """
    dict_file={
    "simulation_ref.csv": {
        "color": "black",
        "linestyle": "-",
        "label": "Référence"
    },
    "simulation_lstm.csv": {
        "color": "red",
        "linestyle": "--",
        "label": "LSTM"
    }
    }
    """
    j = 101 * i
    components = [
        ("xx", 0, 0),
        ("yy", 0, 1),
        ("zz", 0, 2),
        ("xy", 1, 0),
        ("xz", 1, 1),
        ("yz", 1, 2),
    ]

    fig, axs = plt.subplots(2, 3, figsize=(15, 8))
    for filename, params in dict_file.items():
        if params["label"] == "sym1":
            print("qsdq")
            components = [
                ("xx", 0, 1),
                ("yy", 0, 0),
                ("zz", 0, 2),
                ("xy", 1, 0),
                ("xz", 1, 2),
                ("yz", 1, 1),
            ]
        elif params["label"] == "sym2":
            components = [
                ("xx", 0, 2),
                ("yy", 0, 1),
                ("zz", 0, 0),
                ("xy", 1, 2),
                ("xz", 1, 1),
                ("yz", 1, 0),
            ]
        elif params["label"] == "sym3":
            components = [
                ("xx", 0, 0),
                ("yy", 0, 2),
                ("zz", 0, 1),
                ("xy", 1, 1),
                ("xz", 1, 0),
                ("yz", 1, 2),
            ]

        df = pd.read_csv(filename)

        for comp, row, col in components:
            strain = df[f"total_strain_{comp}"].values[j : j + 101]
            stress = df[f"stress_{comp}"].values[j : j + 101]

            ax = axs[row, col]

            ax.plot(
                strain,
                stress,
                color=params["color"],
                linestyle=params["linestyle"],
                label=params["label"],
            )

            ax.set_title(f"{comp}")
            ax.set_xlabel(f"E{comp} [-]")
            ax.set_ylabel(f"S{comp} [MPa]")
            ax.grid(True)
            ax.legend()

        fig.suptitle("Courbes contrainte-déformation", fontsize=16)
        plt.tight_layout()

    plt.show()


def split_csv(csv_file, n_train, block_size=101):
    df = pd.read_csv(csv_file)

    split_idx = n_train * block_size

    train_df = df.iloc[:split_idx]
    test_df = df.iloc[split_idx:]
    os.remove(
        f"lstm/dataset/train_fea_dataset_{int(len(train_df) / block_size)}.csv"
    ) if os.path.exists(
        f"lstm/dataset/train_fea_dataset_{int(len(train_df) / block_size)}.csv"
    ) else None
    os.remove(
        f"lstm/dataset/test_fea_dataset_{int(len(test_df) / block_size)}.csv"
    ) if os.path.exists(
        f"lstm/dataset/test_fea_dataset_{int(len(test_df) / block_size)}.csv"
    ) else None

    train_df.to_csv(
        f"lstm/dataset/train_fea_dataset_{int(len(train_df) / block_size)}.csv",
        index=False,
    )
    test_df.to_csv(
        f"lstm/dataset/test_fea_dataset_{int(len(test_df) / block_size)}.csv",
        index=False,
    )

    print(f"Train : {len(train_df) // block_size} blocs")
    print(f"Test  : {len(test_df) // block_size} blocs")


def save_data_csv(
    mean_stress_array,
    mean_strain_array,
    time=None,
    sim_id=None,
    csv_file="simuEF/csv_files/default_csv_file.csv",
):
    os.remove(csv_file) if os.path.exists(csv_file) else None
    if time is None:
        time = np.linspace(0, 1, len(mean_strain_array))

    if sim_id is None:
        sim_id = np.full(len(time), 1)
    print(mean_strain_array[0, 0])
    if mean_strain_array[0, 0] != 0:
        add_zeros_to_arrays(
            [
                mean_strain_array[:, 0],
                mean_strain_array[:, 1],
                mean_strain_array[:, 2],
                mean_strain_array[:, 3],
                mean_strain_array[:, 4],
                mean_strain_array[:, 5],
                mean_stress_array[:, 0],
                mean_stress_array[:, 1],
                mean_stress_array[:, 2],
                mean_stress_array[:, 3],
                mean_stress_array[:, 4],
                mean_stress_array[:, 5],
                time,
                sim_id,
            ]
        )
    df = pd.DataFrame(
        {
            "total_strain_xx": mean_strain_array[:, 0],
            "total_strain_yy": mean_strain_array[:, 1],
            "total_strain_zz": mean_strain_array[:, 2],
            "total_strain_xy": mean_strain_array[:, 3],
            "total_strain_xz": mean_strain_array[:, 4],
            "total_strain_yz": mean_strain_array[:, 5],
            "stress_xx": mean_stress_array[:, 0],
            "stress_yy": mean_stress_array[:, 1],
            "stress_zz": mean_stress_array[:, 2],
            "stress_xy": mean_stress_array[:, 3],
            "stress_xz": mean_stress_array[:, 4],
            "stress_yz": mean_stress_array[:, 5],
            "timestep": time,
            "simulation_load_id": sim_id,
        }
    )

    if not os.path.isfile(csv_file):
        df.to_csv(csv_file, index=False)
    else:
        # append sans réécrire les colonnes

        df.to_csv(csv_file, mode="a", header=False, index=False)

    # return train_set, validation_set, test_set


def write_shuffled_csv(filename, dataset):
    os.remove(filename) if os.path.exists(filename) else None
    dataset = dataset.reshape(-1, 14)
    # print(train_set[:, -1])
    # print(train_set.shape)
    df_dataset = pd.DataFrame(
        {
            "total_strain_xx": dataset[:, 0],
            "total_strain_yy": dataset[:, 1],
            "total_strain_zz": dataset[:, 2],
            "total_strain_xy": dataset[:, 3],
            "total_strain_xz": dataset[:, 4],
            "total_strain_yz": dataset[:, 5],
            "stress_xx": dataset[:, 6],
            "stress_yy": dataset[:, 7],
            "stress_zz": dataset[:, 8],
            "stress_xy": dataset[:, 9],
            "stress_xz": dataset[:, 10],
            "stress_yz": dataset[:, 11],
            "timestep": dataset[:, 12],
            "simulation_load_id": dataset[:, 13],
        }
    )
    df_dataset.to_csv(filename, index=False)


def write_shuffled_repartition_dataset(
    filename, shuffle_id, train_repartition=70, validation_repartition=20
):
    df = pd.read_csv(filename)
    df.to_numpy()
    df = np.reshape(df, ((df.shape[0]) // 101, 101, df.shape[1]))
    np.random.shuffle(df)

    i = int(df.shape[0] // (100 / train_repartition))
    j = int(df.shape[0] // (100 / validation_repartition)) + i + 1
    train_set, validation_set, test_set = (
        df[: i + 1, :, :],
        df[i + 1 : j + 1, :, :],
        df[j + 1 :, :, :],
    )
    os.makedirs(f"lstm/dataset/datasets_{shuffle_id}", exist_ok=True)

    write_shuffled_csv(
        f"lstm/dataset/datasets_{shuffle_id}/train_shuffled_{shuffle_id}.csv", train_set
    )
    write_shuffled_csv(
        f"lstm/dataset/datasets_{shuffle_id}/validation_shuffled_{shuffle_id}.csv",
        validation_set,
    )
    write_shuffled_csv(
        f"lstm/dataset/datasets_{shuffle_id}/test_shuffled_{shuffle_id}.csv", test_set
    )
