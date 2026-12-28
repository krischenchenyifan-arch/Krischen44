"""GA.py 的向量化版本：一次處理所有 run。

DNA 形狀     (NO_RUNS, NO_KIDS, NO_VAR)
FITNESS 形狀 (NO_RUNS, NO_KIDS)
ComputeFitness 必須接受 (..., NO_VAR) 並回傳 (...)
"""
import numpy as np


def ComputeBestKid(FITNESS):
    """每個 run 的最佳個體索引，形狀 (NO_RUNS,)。"""
    return np.argmin(np.abs(FITNESS), axis=1)


def _distinct_offsets(rng, n, count, shape):
    """抽 count 個互不相同、且不為 0 的位移量 (1..n-1)。

    父代索引 = (基準索引 + 位移) % n，因此必定不等於基準，彼此也不重複，
    機率分布與原本用 while 迴圈重抽相同。
    """
    chosen = []
    for k in range(count):
        o = rng.integers(1, n - k, size=shape)
        if chosen:
            for prev in np.sort(np.stack(chosen), axis=0):
                o += o >= prev
        chosen.append(o)
    return chosen


def ComputeNextGeneration_Storn(DNA, FITNESS, MF, CR, ComputeFitness, rng):
    R, N, V = DNA.shape
    run = np.arange(R)[:, None]
    me = np.arange(N)

    # A、B、C 互不相同，且都不等於 i
    A, B, C = [DNA[run, (me + o) % N] for o in _distinct_offsets(rng, N, 3, (R, N))]

    # Crossover：rand <= CR，或 j 為隨機指定的維度
    cross = rng.random((R, N, V)) <= CR
    cross |= rng.integers(0, V, (R, N))[..., None] == np.arange(V)
    trial = np.where(cross, A + MF * (B - C), DNA)

    trial_fitness = ComputeFitness(trial)
    better = trial_fitness < FITNESS
    return (np.where(better[..., None], trial, DNA),
            np.where(better, trial_fitness, FITNESS))


def ComputeNextGeneration_Smith(DNA, FITNESS, BESTINDEX, FR, SIGMA, ComputeFitness, rng):
    R, N, V = DNA.shape
    run = np.arange(R)[:, None]
    best = BESTINDEX[:, None]

    # A = 最佳個體；B、C 互不相同，且都不等於 A
    A = DNA[run, best]
    B, C = [DNA[run, (best + o) % N] for o in _distinct_offsets(rng, N, 2, (R, N))]

    u = rng.random((R, N, V))
    Gf = FR * np.maximum(u, 1 - u)                 # MaxMod
    Rnf = SIGMA * rng.standard_normal((R, N, V))
    trial = Gf * A + (1.0 - Gf) * B + Rnf * (B - C)

    trial_fitness = ComputeFitness(trial)
    better = np.abs(trial_fitness) < np.abs(FITNESS)
    return (np.where(better[..., None], trial, DNA),
            np.where(better, trial_fitness, FITNESS))
