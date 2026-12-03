"""
find_best_worst.py
Charge le modèle entraîné (model.pth), prédit sur TOUTES les simulations
du jeu de test, calcule l'erreur (MSE) par simulation, puis affiche :
  - la MEILLEURE prédiction (MSE la plus faible)
  - la PIRE prédiction     (MSE la plus élevée)
"""

from pathlib import Path

import example_utils
import torch
from first_training import RNNModel

# ─────────────────────────────────────────────
# PARAMÈTRES À MODIFIER SI BESOIN
# ─────────────────────────────────────────────
shuffle_id = 4023
# AVANT GYROID TRAIN_CSV = Path("lstm") / "dataset" / "train_dataset.csv"
# AVANT GYROID  TEST_CSV = Path("lstm") / "dataset" / "test_fea_dataset_23_augmented.csv"
TRAIN_CSV = Path("lstm") / "dataset" / "Gyroid25_train_dataset.csv"
TEST_CSV = Path("lstm") / "dataset" / "Gyroid25_test_dataset.csv"
# TEST_CSV = (
#     Path("lstm")
#     / "dataset"
#     / f"datasets_{shuffle_id}"
#     / f"test_shuffled_{shuffle_id}.csv"
# )

# MODEL_PTH = f"lstm/models_cuboctahedron40/model_finetuned_test_{shuffle_id}.pth"
MODEL_PTH = "lstm/models_gyroid25/gyroid25_NO_FineTuning.pth"
# Architecture : doit être IDENTIQUE à celle utilisée à l'entraînement
INPUT_SIZE = 6
HIDDEN_SIZE = 32
OUTPUT_SIZE = 6
NUM_LAYERS = 2

COMPONENT_LABELS = ["xx", "yy", "zz", "xy", "xz", "zy"]
# ─────────────────────────────────────────────


def predict_all(model, x_norm, device):
    """Prédit toutes les simulations, renvoie un tenseur (N, T, 6)."""
    model.eval()
    all_preds = []
    with torch.no_grad():
        for i in range(x_norm.shape[0]):
            strain = x_norm[i].unsqueeze(0).to(device)  # (1, T, 6)
            pred, _ = model(strain)
            all_preds.append(pred.squeeze(0).cpu())  # (T, 6)
    return torch.stack(all_preds)  # (N, T, 6)


def mse_per_simulation(preds, targets):
    """Calcule le MSE pour chaque simulation. Retourne un tenseur (N,)."""
    # preds et targets : (N, T, 6)
    diff = preds - targets  # (N, T, 6)
    mse = (diff**2).mean(dim=[1, 2])  # (N,)  une valeur par simulation
    return mse


def main() -> None:
    # 1. Device
    if torch.backends.mps.is_available():
        device = "mps"
    elif torch.cuda.is_available():
        device = "cuda"
    else:
        device = "cpu"
    print(f"Using device = {device}")

    # 2. Chargement des données
    print("Chargement des données...")
    x_train, y_train, _ = example_utils.load_data(TRAIN_CSV.as_posix())
    x_test, y_test, sim_ids_test = example_utils.load_data(TEST_CSV.as_posix())

    # 3. Statistiques de normalisation (sur le train)
    x_mean, x_std = x_train.mean(), x_train.std()
    y_mean, y_std = y_train.mean(), y_train.std()

    # 4. Normalisation
    x_test_norm = (x_test - x_mean) / x_std
    y_test_norm = (y_test - y_mean) / y_std

    # 5. Chargement du modèle
    model = RNNModel(
        input_features_size=INPUT_SIZE,
        hidden_state_size=HIDDEN_SIZE,
        output_size=OUTPUT_SIZE,
        num_layers=NUM_LAYERS,
    )
    # model.load_state_dict(torch.load(MODEL_PTH, map_location=device, weights_only=True))
    checkpoint = torch.load(MODEL_PTH, map_location=device, weights_only=True)
    model.load_state_dict(checkpoint["model_state_dict"])
    model.to(device)
    print(f"Modèle chargé depuis '{MODEL_PTH}'")

    # 6. Prédictions sur tout le jeu de test
    print(f"Prédiction sur {x_test.shape[0]} simulations...")
    preds_norm = predict_all(model, x_test_norm, device)  # (N, T, 6) normalisé

    # 7. Calcul du MSE par simulation (en espace normalisé, c'est suffisant pour classer)
    mse = mse_per_simulation(preds_norm, y_test_norm)  # (N,)

    best_idx = mse.argmin().item()
    worst_idx = mse.argmax().item()

    print("\n─── Résultats ───────────────────────────────────────")
    for label, idx in [("MEILLEURE", best_idx), ("PIRE", worst_idx)]:
        sim_id = sim_ids_test[idx].item()
        print(
            f"  {label} prédiction : index={idx}, sim_id={sim_id}, MSE={mse[idx]:.6f}"
        )
    print("─────────────────────────────────────────────────────\n")

    # 8. Dénormalisation et affichage
    for label, idx in [("MEILLEURE", best_idx), ("PIRE", worst_idx)]:
        sim_id = sim_ids_test[idx].item()

        strain_sample = x_test[idx]  # valeurs réelles
        true_stress = y_test_norm[idx] * y_std + y_mean  # dénormalisé
        pred_stress = preds_norm[idx] * y_std + y_mean  # dénormalisé

        title = f"{label} prédiction – MSE={mse[idx]:.6f} - shuffle_id{shuffle_id}"
        print(f"Affichage : {title} (sim_id={sim_id})")

        example_utils.plot_stress_strain_sample_with_prediction(
            strain_sequence=strain_sample,
            true_stress_sequence=true_stress,
            predicted_stress_sequence=pred_stress,
            sim_id=int(sim_id),
            component_labels=COMPONENT_LABELS,
            title=title,
        )


if __name__ == "__main__":
    main()
