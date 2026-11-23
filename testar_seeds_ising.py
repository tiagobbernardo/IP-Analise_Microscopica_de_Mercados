import argparse
from pathlib import Path
from typing import Tuple

import matplotlib.pyplot as plt
import numpy as np


GRID_SIZE = 70
STEPS = 1000
INITIAL_PRICE = 171.32
INITIAL_CAPITAL = 1000.0
J = 1.0
ALPHA = 10.0
BETA = 0.54
UPDATE_RATE = 0.30
LEVERAGE = 3.0
BASE_FRICTION = 0.0003
LIQUIDITY_FACTOR = 3.0
ORDER_FLOW_SENSITIVITY = 1.15
EXOGENOUS_NOISE = 0.004

BASE_COLOR = "#17B0B0"
DARK_COLOR = "#083F3F"
BLACK_COLOR = "#031717"
LIGHT_COLOR = "#97F2F2"


def simulate_ising(seed: int) -> Tuple[np.ndarray, np.ndarray, float, float]:
    rng = np.random.RandomState(seed)
    spins = rng.choice([-1, 1], size=(GRID_SIZE, GRID_SIZE))
    prices = np.zeros(STEPS)
    prices[0] = INITIAL_PRICE
    capital = np.full(GRID_SIZE * GRID_SIZE, INITIAL_CAPITAL)
    previous_magnetization = np.mean(spins)

    for step in range(1, STEPS):
        magnetization = np.mean(spins)
        neighbors = (
            np.roll(spins, 1, axis=0)
            + np.roll(spins, -1, axis=0)
            + np.roll(spins, 1, axis=1)
            + np.roll(spins, -1, axis=1)
        )
        local_field = J * neighbors - ALPHA * spins * np.abs(magnetization)
        probability_up = 1 / (1 + np.exp(-2 * BETA * local_field))

        active = rng.uniform(size=(GRID_SIZE, GRID_SIZE)) < UPDATE_RATE
        proposed_spins = np.where(
            rng.uniform(size=(GRID_SIZE, GRID_SIZE)) < probability_up, 1, -1
        )
        new_spins = np.where(active, proposed_spins, spins)

        new_magnetization = np.mean(new_spins)
        delta_magnetization = new_magnetization - previous_magnetization
        return_value = (
            ORDER_FLOW_SENSITIVITY * delta_magnetization
            + EXOGENOUS_NOISE * rng.standard_normal()
        )
        prices[step] = prices[step - 1] * np.exp(return_value)

        old_flat = spins.ravel()
        new_flat = new_spins.ravel()
        friction = BASE_FRICTION * (
            1 + LIQUIDITY_FACTOR * np.abs(new_magnetization)
        )
        flips = np.abs(new_flat - old_flat) / 2

        gross_returns = LEVERAGE * new_flat * return_value
        total_capital = np.sum(capital)
        weighted_mean_return = (
            np.sum(capital * gross_returns) / total_capital
            if total_capital > 0
            else 0.0
        )
        net_pnl = (
            gross_returns - weighted_mean_return - flips * friction * LEVERAGE
        )
        capital = np.maximum(capital * (1 + net_pnl), 0.0)

        spins = new_spins
        previous_magnetization = new_magnetization

    surviving_capital = capital[capital > 10]
    final_mean = float(np.mean(capital))
    dissipation = INITIAL_CAPITAL - final_mean
    return prices, surviving_capital, final_mean, dissipation


def save_graphs(
    seed: int,
    output_dir: Path,
    prices: np.ndarray,
    surviving_capital: np.ndarray,
    final_mean: float,
    dissipation: float,
) -> None:
    seed_dir = output_dir / f"seed_{seed:04d}"
    seed_dir.mkdir(parents=True, exist_ok=True)

    with plt.rc_context(
        {
            "axes.titlesize": 21.6,
            "axes.labelsize": 16,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "legend.fontsize": 12,
        }
    ):
        plt.figure(figsize=(10, 6))
        plt.plot(range(STEPS), prices, color=DARK_COLOR, linewidth=2)
        plt.title("Mecânica Estatística: Preço Gerado por Spins")
        plt.xlabel("Tempo Estocástico (Passos de Monte Carlo)")
        plt.ylabel("Preço Sintético ($S_t$)")
        plt.grid(alpha=0.3)
        plt.savefig(
            seed_dir / "15a_ising_preco.png", dpi=300, bbox_inches="tight"
        )
        plt.close()

        plt.figure(figsize=(10, 6))
        plt.hist(
            surviving_capital,
            bins=50,
            density=True,
            alpha=0.7,
            color=BASE_COLOR,
            edgecolor=BLACK_COLOR,
        )
        plt.axvline(
            INITIAL_CAPITAL,
            color=BLACK_COLOR,
            linestyle="--",
            linewidth=2,
            label="Capital Inicial ($E_0$)",
        )
        plt.axvline(
            final_mean,
            color=LIGHT_COLOR,
            linewidth=2.5,
            label=f"Média Final (Dissipação: {dissipation:.1f})",
        )
        plt.title("Distribuição de Capital (Termodinâmica de Portefólio)")
        plt.xlabel("Capital Acumulado dos Agentes")
        plt.ylabel("Densidade")
        plt.legend(loc="upper right")
        plt.grid(alpha=0.3)
        plt.savefig(
            seed_dir / "15b_ising_capital.png", dpi=300, bbox_inches="tight"
        )
        plt.close()


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Gera pares das figuras 15a/15b para seeds distintas do modelo de Ising."
    )
    parser.add_argument("--runs", type=int, default=10, help="Número de seeds.")
    parser.add_argument(
        "--seed-start", type=int, default=0, help="Primeira seed (inclusive)."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(__file__).resolve().parent
        / "Gráficos"
        / "testes_seeds_ising",
        help="Pasta onde serão guardados os pares de figuras.",
    )
    args = parser.parse_args()

    if args.runs < 1:
        parser.error("--runs tem de ser pelo menos 1.")
    max_seed = np.iinfo(np.uint32).max
    if args.seed_start < 0 or args.seed_start + args.runs - 1 > max_seed:
        parser.error("O intervalo de seeds tem de estar entre 0 e 4294967295.")

    for seed in range(args.seed_start, args.seed_start + args.runs):
        prices, survivors, final_mean, dissipation = simulate_ising(seed)
        save_graphs(
            seed,
            args.output_dir,
            prices,
            survivors,
            final_mean,
            dissipation,
        )
        print(
            f"Seed {seed}: média final={final_mean:.2f}, "
            f"dissipação={dissipation:.2f} | {args.output_dir / f'seed_{seed:04d}'}"
        )


if __name__ == "__main__":
    main()
