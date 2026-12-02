"""
StressLSTM
Copyright (C) 2025 Manuel Ricardo GUEVARA GARBAN

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
"""

from collections.abc import Callable
from pathlib import Path
from typing import Optional, Tuple

import example_utils
import torch
from torch import Tensor
from torch.utils.data import DataLoader, TensorDataset


class RNNModel(torch.nn.Module):
    def __init__(
        self,
        input_features_size: int,
        hidden_state_size: int,
        output_size: int,
        num_layers: int,
    ):
        super().__init__()
        self.input_features_size = input_features_size
        self.hidden_state_size = hidden_state_size
        self.output_size = output_size
        self.num_layers = num_layers
        self.rnn = torch.nn.LSTM(
            input_features_size,
            hidden_state_size,
            num_layers,
            batch_first=True,
        )
        self.mlp_output_layer = torch.nn.Linear(hidden_state_size, output_size)

    def forward(
        self,
        input_sequence: Tensor,
        hidden_states: Tensor | None = None,
        cell_state: Tensor | None = None,
    ) -> tuple[Tensor, tuple[Tensor, Tensor]]:
        if hidden_states is None or cell_state is None:
            output, (hidden_states, cell_state) = self.rnn(input_sequence)
        else:
            output, (hidden_states, cell_state) = self.rnn(
                input_sequence, (hidden_states, cell_state)
            )

        preds = self.mlp_output_layer(output)
        return preds, (hidden_states, cell_state)


class RNNModel_droppout(torch.nn.Module):
    def __init__(
        self,
        input_features_size: int,
        hidden_state_size: int,
        output_size: int,
        num_layers: int,
        dropout_p: float = 0.2,
    ):
        super().__init__()
        self.input_features_size = input_features_size
        self.hidden_state_size = hidden_state_size
        self.output_size = output_size
        self.num_layers = num_layers
        self.rnn = torch.nn.LSTM(
            input_features_size,
            hidden_state_size,
            num_layers,
            batch_first=True,
            dropout=dropout_p if num_layers > 1 else 0.0,
        )
        self.dropout = torch.nn.Dropout(p=dropout_p)
        self.mlp_output_layer = torch.nn.Linear(hidden_state_size, output_size)

    def forward(
        self,
        input_sequence: Tensor,
        hidden_states: Tensor | None = None,
        cell_state: Tensor | None = None,
    ) -> tuple[Tensor, tuple[Tensor, Tensor]]:
        if hidden_states is None or cell_state is None:
            output, (hidden_states, cell_state) = self.rnn(input_sequence)
        else:
            output, (hidden_states, cell_state) = self.rnn(
                input_sequence, (hidden_states, cell_state)
            )
        output = self.dropout(output)
        preds = self.mlp_output_layer(output)
        return preds, (hidden_states, cell_state)


def train(
    model: torch.nn.Module,
    criterion: Callable[[Tensor, Tensor], Tensor],
    optimizer: torch.optim.Optimizer,
    train_dataloader: DataLoader,
    test_dataloader: DataLoader,
    num_epochs: int = 100,
    device: str = "cuda",
    lr_patience: int = 20,
    lr_factor: float = 0.8,
    lr_min: float = 1e-6,
    early_stopping_patience: int = 50,
) -> tuple[list[float], list[float]]:
    model.to(device)
    # scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
    #     optimizer,
    #     mode="min",  # on surveille une loss (à minimiser)
    #     factor=lr_factor,  # nouveau_lr = lr * factor
    #     patience=lr_patience,
    #     min_lr=lr_min,
    # )

    # best_test_loss = float("inf")
    # epochs_without_improvement = 0
    # best_model_state = None

    train_losses: list[float] = []
    test_losses: list[float] = []
    for epoch in range(num_epochs):
        model.train()
        train_loss_total = 0.0

        for input_sequence, target_sequence in train_dataloader:
            input_sequence, target_sequence = (
                input_sequence.to(device),
                target_sequence.to(device),
            )
            optimizer.zero_grad()
            predicted_sequence, _ = model.forward(input_sequence)

            loss = criterion(predicted_sequence, target_sequence)
            loss.backward()
            optimizer.step()
            train_loss_total += loss.item()

        # Evaluation
        model.eval()
        test_loss_total = 0.0
        with torch.no_grad():
            for input_sequence, target_sequence in test_dataloader:
                input_sequence, target_sequence = (
                    input_sequence.to(device),
                    target_sequence.to(device),
                )
                predicted_sequence, _ = model(input_sequence)
                loss = criterion(predicted_sequence, target_sequence)
                test_loss_total += loss.item()

        avg_train_loss = train_loss_total / len(train_dataloader)
        avg_test_loss = test_loss_total / len(test_dataloader)

        # current_lr = optimizer.param_groups[0]["lr"]
        print(
            f"Epoch [{epoch + 1}/{num_epochs}] "
            f"Train Loss: {avg_train_loss:.6f} "
            f"Test Loss: {avg_test_loss:.6f}"
            # f" LR: {current_lr:.2e}"
        )
        train_losses.append(avg_train_loss)
        test_losses.append(avg_test_loss)

        # scheduler.step(avg_test_loss)

    #     if avg_test_loss < best_test_loss:
    #         best_test_loss = avg_test_loss
    #         epochs_without_improvement = 0
    #         # On sauvegarde le meilleur état en mémoire
    #         best_model_state = {k: v.clone() for k, v in model.state_dict().items()}
    #     else:
    #         epochs_without_improvement += 1
    #         if epochs_without_improvement >= early_stopping_patience:
    #             print(
    #                 f"\n⏹ Early stopping à l'époque {epoch + 1} "
    #                 f"(pas d'amélioration depuis {early_stopping_patience} époques)."
    #             )
    #             break

    # # On recharge le meilleur état trouvé pendant l'entraînement
    # if best_model_state is not None:
    #     model.load_state_dict(best_model_state)
    #     print(f"Meilleur modèle rechargé (test loss = {best_test_loss:.6f})")

    return train_losses, test_losses


def main() -> None:
    if torch.backends.mps.is_available():
        device = "mps"
    elif torch.cuda.is_available():
        device = "cuda"
    else:
        device = "cpu"

    print(f"Using device = {device}")
    train_dataset_path = (
        Path("lstm") / Path("dataset") / Path("Gyroid25_train_dataset.csv")
    )
    validation_dataset_path = (
        Path("lstm") / Path("dataset") / Path("Gyroid25_validation_dataset.csv")
    )
    # Load data
    x_train, y_train, sim_ids_train = example_utils.load_data(
        train_dataset_path.as_posix()
    )
    x_val, y_val, sim_ids_val = example_utils.load_data(
        validation_dataset_path.as_posix()
    )
    for i in range(3):
        example_utils.plot_stress_strain_sample(
            x_train, y_train, sim_ids_train, sim_index=i
        )
    # Normalize data using standardization
    x_mean, x_std = x_train.mean(), x_train.std()
    y_mean, y_std = y_train.mean(), y_train.std()
    x_train = (x_train - x_mean) / x_std
    y_train = (y_train - y_mean) / y_std
    x_val = (x_val - x_mean) / x_std
    y_val = (y_val - y_mean) / y_std
    # Datasets and loaders
    train_dataset = TensorDataset(x_train, y_train)
    test_dataset = TensorDataset(x_val, y_val)
    batch_size = 512
    train_dataloader = DataLoader(train_dataset, batch_size=batch_size, shuffle=True)
    test_dataloader = DataLoader(test_dataset, batch_size=batch_size)

    print(f"{x_train.shape=}")
    print(f"{y_train.shape=}")
    print(f"{sim_ids_train.shape=}")
    print(f"{x_val.shape=}")
    print(f"{y_val.shape=}")
    print(f"{sim_ids_val.shape=}")

    # Model, loss, optimizer
    model = RNNModel(
        input_features_size=6,
        hidden_state_size=32,
        output_size=6,
        num_layers=2,
    )
    criterion = torch.nn.MSELoss()
    optimizer = torch.optim.Adam(model.parameters(), lr=0.001)

    # Train model
    num_epochs = 5000
    train_loss_curve, test_loss_curve = train(
        model,
        criterion,
        optimizer,
        train_dataloader,
        test_dataloader,
        num_epochs=num_epochs,
        device=device,
    )
    # example_utils.plot_loss_curves(train_loss_curve, test_loss_curve)
    weights_path = "Gyroid25_NO_FineTuning.pth"
    torch.save(
        {
            "model_state_dict": model.state_dict(),
            "train_losses": train_loss_curve,
            "test_losses": test_loss_curve,
        },
        weights_path,
    )
    # Test the model with a sample from test dataset
    with torch.no_grad():
        checkpoint = torch.load(weights_path, map_location=device, weights_only=True)
        model.load_state_dict(checkpoint["model_state_dict"])
        model.eval()

        # Choose a sample from test set
        sample_index = 0
        strain_sample = x_val[sample_index].unsqueeze(0)  # Add batch dimension
        true_stress_sample = y_val[sample_index]

        # Predict
        model.eval()
        with torch.no_grad():
            # No need to normalize the input data because it is already normalized
            predicted_stress_sample, _ = model(strain_sample.to(device))

        # Remove batch dimension for plotting and send to cpu
        predicted_stress_sample = predicted_stress_sample.squeeze(0).cpu()
        strain_sample = strain_sample.squeeze(0)
        # Denormalize data
        strain_sample = (strain_sample * x_std) + x_mean
        true_stress_sample = (true_stress_sample * y_std) + y_mean
        predicted_stress_sample = (predicted_stress_sample * y_std) + y_mean

        # Plot comparison
        example_utils.plot_stress_strain_sample_with_prediction(
            strain_sequence=strain_sample,
            true_stress_sequence=true_stress_sample,
            predicted_stress_sequence=predicted_stress_sample,
            component_labels=["xx", "yy", "zz", "xy", "xz", "yz"],
        )


if __name__ == "__main__":
    main()
