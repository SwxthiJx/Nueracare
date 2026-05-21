# solve_qubo_dimod.py
import numpy as np
import dimod
from itertools import combinations

# -----------------------------
# PARAMETERS
# -----------------------------
T = 5          # Number of positions per body
gamma = 30     # One-hot penalty
NUM_SOLUTIONS = 10  # how many top minima to show

# -----------------------------
# LOAD PRECOMPUTED ENERGIES
# -----------------------------
E_A = np.load("energies/E_A.npy")
E_B = np.load("energies/E_B.npy")
E_C = np.load("energies/E_C.npy")

E_AB = np.load("energies/E_AB.npy")
E_AC = np.load("energies/E_AC.npy")
E_BC = np.load("energies/E_BC.npy")

# -----------------------------
# HELPER FUNCTIONS
# -----------------------------
def x(i): return i
def y(j): return T + j
def z(k): return 2*T + k

# -----------------------------
# BUILD QUBO
# -----------------------------
Q = {}

# Individual energies
for i in range(T):
    Q[(x(i), x(i))] = E_A[i]
    Q[(y(i), y(i))] = E_B[i]
    Q[(z(i), z(i))] = E_C[i]

# Pairwise interactions
for i in range(T):
    for j in range(T):
        Q[(x(i), y(j))] = E_AB[i][j]
        Q[(x(i), z(j))] = E_AC[i][j]
        Q[(y(i), z(j))] = E_BC[i][j]

# One-hot constraints
for body_func in [x, y, z]:
    for i in range(T):
        Q[(body_func(i), body_func(i))] += -gamma
    for i, j in combinations(range(T), 2):
        Q[(body_func(i), body_func(j))] = 2 * gamma

# -----------------------------
# SOLVE QUBO USING DIMOD
# -----------------------------
sampler = dimod.SimulatedAnnealingSampler()
sampleset = sampler.sample_qubo(Q, num_reads=5000)  # more reads for more minima

# -----------------------------
# COLLECT TOP UNIQUE SOLUTIONS
# -----------------------------
ENERGY_THRESHOLD = 1000  # include all
unique_solutions = []
seen_samples = set()

for rec in sampleset.record:
    bin_sample = tuple(rec['sample'])
    energy = rec['energy']
    if bin_sample not in seen_samples and energy <= ENERGY_THRESHOLD:
        seen_samples.add(bin_sample)
        unique_solutions.append((bin_sample, energy))

# Sort by energy (lowest first)
unique_solutions.sort(key=lambda x: x[1])

# -----------------------------
# DISPLAY TOP SOLUTIONS
# -----------------------------
grid_points = np.arange(T)  # or replace with actual coordinates if needed

print(f"Top {NUM_SOLUTIONS} solutions (global + local minima):")
for rank, (sample, energy) in enumerate(unique_solutions[:NUM_SOLUTIONS], 1):
    A_pos = [i for i in range(T) if sample[x(i)] == 1]
    B_pos = [i for i in range(T) if sample[y(i)] == 1]
    C_pos = [i for i in range(T) if sample[z(i)] == 1]

    print(f"\nRank {rank}: Total Energy = {energy:.5f}")
    for idx in A_pos:
        print(f"  A at grid {idx}, energy={E_A[idx]:.3f}")
    for idx in B_pos:
        print(f"  B at grid {idx}, energy={E_B[idx]:.3f}")
    for idx in C_pos:
        print(f"  C at grid {idx}, energy={E_C[idx]:.3f}")
