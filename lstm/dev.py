# import os

# import numpy as np
# from tools_database import generer_path_json, load_variable_props

# from Umat.loi_sma import umat_sma_random

# cell = "gyroid_25"
# # def generate_data_csv(
# #     props,
# #     n_simulations,
# #     umat_name="SMAAC",
# #     csv_file="lstm/dataset/train_dataset.csv",
# #     stress_lim=150,
# props_var = load_variable_props(f"results_params/params_strain_{cell}.txt")
# # E, nu et G d'un gyroid 25% de densité donnés par "linear_homogeneisation.py"
# props_cubic = [3.97615935e03, 3.23099492e-01, 1.72054815e03]
# finalprops = vect_props(props_var, props_cubic)

# generer_path_json(
#     filename="Umat/data/path_random.json",
#     temperature_initiale=300,
#     Dn_inc=0.02,
#     strain_lim=0.05,
# )


# umat_sma_random(props, umat_name)
# # os.remove("Umat/data/path_random.txt")
# # outputfile_global = f"Umat/results_{umat_name}/results_random_global-0.txt"

# # time, e11, e22, e33, e12, e13, e23, s11, s22, s33, s12, s13, s23 = np.loadtxt(
# #     outputfile_global,
# #     usecols=(4, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19),
# #     unpack=True,
# # )
# # sim_id = np.full(len(time), sim_ids[k])
# # (time, e11, e22, e33, e12, e13, e23, s11, s22, s33, s12, s13, s23, sim_id) = (
# #     add_zeros_to_arrays(
# #         [
# #             time,
# #             e11,
# #             e22,
# #             e33,
# #             e12,
# #             e13,
# #             e23,
# #             s11,
# #             s22,
# #             s33,
# #             s12,
# #             s13,
# #             s23,
# #             sim_id,
# #         ]
# #     )
# # )

# # df = pd.DataFrame(
# #     {
# #         "total_strain_xx": e11,
# #         "total_strain_yy": e22,
# #         "total_strain_zz": e33,
# #         "total_strain_xy": e12,
# #         "total_strain_xz": e13,
# #         "total_strain_yz": e23,
# #         "stress_xx": s11,
# #         "stress_yy": s22,
# #         "stress_zz": s33,
# #         "stress_xy": s12,
# #         "stress_xz": s13,
# #         "stress_yz": s23,
# #         "timestep": time,
# #         "simulation_load_id": sim_id,
# #     }
# # )

# # if not os.path.isfile(csv_file):
# #     df.to_csv(csv_file, index=False)
# # else:
# #     # append sans réécrire les colonnes
# #     df.to_csv(csv_file, mode="a", header=False, index=False)
