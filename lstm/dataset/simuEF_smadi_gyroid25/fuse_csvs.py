import os

import pandas as pd

os.remove("lstm/dataset/simuEF_smadi_gyroid25/train_fea_Randcell_SMADI.csv")
n_simus = 20
for k in range(10, n_simus):
    df = pd.read_csv(f"lstm/dataset/simuEF_smadi_gyroid25/fea_Randcell_SMADI_{k}.csv")
    if k == 10:
        df.to_csv(
            "lstm/dataset/simuEF_smadi_gyroid25/train_fea_Randcell_SMADI.csv",
            mode="w",
            header=True,
            index=False,
        )
    else:
        df.to_csv(
            "lstm/dataset/simuEF_smadi_gyroid25/train_fea_Randcell_SMADI.csv",
            mode="a",
            header=False,
            index=False,
        )
    print(f"Simulation {k} ajoutée au fichier train_fea_Randcell_SMADI.csv")
