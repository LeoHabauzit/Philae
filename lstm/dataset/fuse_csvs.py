import os

import pandas as pd

###############################Parameters#####################################
n_0 = 1
n_simus = 200
data_set_type = "test"  # "train", "test" or "validation"
filename = f"lstm/dataset/FE_{n_simus - n_0}_G25_Randcell_SMADI.csv"
############################################################################
os.remove(filename) if os.path.exists(filename) else None
print(
    "Attention a bien vérifier que les sets train, test et validation ne se chevauchent pas"
)
for k in range(n_0, n_0 + n_simus):
    df = pd.read_csv(
        f"lstm/dataset/200_simuEF_smadi_gyroid25/fea_Randcell_SMADI_{k}.csv"
    )
    if k == n_0:
        df.to_csv(
            filename,
            mode="w",
            header=True,
            index=False,
        )
    else:
        df.to_csv(
            filename,
            mode="a",
            header=False,
            index=False,
        )
    print(f"Simulation {k} ajoutée au fichier {filename}")
