# save_energies.py
import numpy as np
import os

# Create folder to store energies
os.makedirs("energies", exist_ok=True)

# Number of positions per body
T = 5  # small for demo

# Simulate energies (replace with OpenMM output in real case)
E_A = np.random.uniform(-5, 0, T)
E_B = np.random.uniform(-5, 0, T)
E_C = np.random.uniform(-5, 0, T)

E_AB = np.random.uniform(-2, 2, (T, T))
E_AC = np.random.uniform(-2, 2, (T, T))
E_BC = np.random.uniform(-2, 2, (T, T))

# Save to npy files
np.save("energies/E_A.npy", E_A)
np.save("energies/E_B.npy", E_B)
np.save("energies/E_C.npy", E_C)

np.save("energies/E_AB.npy", E_AB)
np.save("energies/E_AC.npy", E_AC)
np.save("energies/E_BC.npy", E_BC)

print("Energy files saved in 'energies/' folder")
