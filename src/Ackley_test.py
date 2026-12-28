import math
import time

import numpy as np

from GA_batch import ComputeNextGeneration_Storn, ComputeNextGeneration_Smith, ComputeBestKid

# ==================== 參數設定 ====================
NO_GEN = 50
NO_VAR = 2
NO_KIDS = 64
NUM_RUNS = 1000
SEED = None          # 填入整數即可重現結果；None 代表每次不同

# (solver, p1, p2, label, marker)   Smith: p1=FR, p2=SIGMA / Storn: p1=MF, p2=CR
CONFIGS = [
    ("Smith", 1.0, 1.0, "Proposed DE, FR = 1.0, \u03c3 = 1.0", "o"),
    ("Smith", 1.0, 1.5, "Proposed DE, FR = 1.0, \u03c3 = 1.5", "."),
    ("Smith", 1.5, 1.0, "Proposed DE, FR = 1.5, \u03c3 = 1.0", "s"),
    ("Smith", 1.5, 1.5, "Proposed DE, FR = 1.5, \u03c3 = 1.5", "+"),
    ("Smith", 2.0, 2.0, "Proposed DE, FR = 2.0, \u03c3 = 2.0", "p"),
    ("Storn", 0.25, 0.8, "DE, MF = 0.25, CR = 0.8", "<"),
    ("Storn", 0.25, 1.0, "DE, MF = 0.25, CR = 1.0", ">"),
    ("Storn", 0.5, 0.8, "DE, MF = 0.5, CR = 0.8", "^"),
    ("Storn", 0.5, 1.0, "DE, MF = 0.5, CR = 1.0", "v"),
]


def Computefitness_Ackley(DNA):
    """2D Ackley 函數，DNA 形狀 (..., 2)。全域最小值 f(0, 0) = 0。"""
    X, Y = DNA[..., 0], DNA[..., 1]
    term1 = -0.2 * np.sqrt((X * X + Y * Y) / 2)
    term2 = 0.5 * (np.cos(2 * math.pi * X) + np.cos(2 * math.pi * Y))
    return 20 + math.e - 20 * np.exp(term1) - np.exp(term2)


def simulate(solver, p1, p2, rng):
    """同時跑 NUM_RUNS 次模擬，回傳每次 run 各代的最佳 fitness：(NUM_RUNS, NO_GEN)。"""
    dna = rng.uniform(-5, 5, (NUM_RUNS, NO_KIDS, NO_VAR))
    fitness = Computefitness_Ackley(dna)
    best = ComputeBestKid(fitness)
    history = np.empty((NUM_RUNS, NO_GEN))
    for gen in range(NO_GEN):
        if solver == "Smith":
            dna, fitness = ComputeNextGeneration_Smith(
                dna, fitness, best, p1, p2, Computefitness_Ackley, rng)
        else:
            dna, fitness = ComputeNextGeneration_Storn(
                dna, fitness, p1, p2, Computefitness_Ackley, rng)
        best = ComputeBestKid(fitness)
        history[:, gen] = fitness[np.arange(NUM_RUNS), best]
    return history


def main():
    import matplotlib.pyplot as plt

    seed = np.random.SeedSequence(SEED).entropy
    print(f"Seed being used: {seed}")
    rng = np.random.default_rng(seed)

    t0 = time.perf_counter()
    means = [simulate(s, p1, p2, rng).mean(axis=0) for s, p1, p2, _, _ in CONFIGS]
    print(f"Elapsed: {time.perf_counter() - t0:.2f} s")

    fig, ax = plt.subplots(figsize=(10, 8))
    for (_, _, _, label, marker), mean in zip(CONFIGS, means):
        ax.semilogy(range(1, NO_GEN + 1), mean, marker=marker, markersize=6, label=label)
    ax.set(xlabel="Generation",
           ylabel="Mean Fittest Solution - |f(x_MIN, y_MIN)|",
           title="Comparison of DE Algorithm on Ackley's Function")
    ax.grid(True, which="both", ls="--")
    ax.legend(loc="lower left", fontsize=9)
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
