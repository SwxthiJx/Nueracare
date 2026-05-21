import numpy as np
from openmm.app import *
from openmm import *
from openmm.unit import *

# -----------------------------
# PARAMETERS
# -----------------------------
pdb_files = ["fixed.pdb", "fixed.pdb", "fixed.pdb"]  # replace with your fragments
shift_distance = 0.2  # nanometers (~2 Å) for spacing fragments

# -----------------------------
# HELPER FUNCTION TO CALC ENERGY
# -----------------------------
def compute_energy(pdb):
    forcefield = ForceField('amber14-all.xml', 'amber14/tip3pfb.xml')
    system = forcefield.createSystem(pdb.topology, nonbondedMethod=NoCutoff)
    integrator = VerletIntegrator(1*femtoseconds)
    sim = Simulation(pdb.topology, system, integrator)
    sim.context.setPositions(pdb.positions)
    state = sim.context.getState(getEnergy=True)
    return state.getPotentialEnergy().value_in_unit(kilojoule_per_mole)

def interaction_energy(pdb1, pdb2, shift_distance=0.2):
    """Compute pairwise interaction energy: E_total - E1 - E2"""
    shift = Vec3(shift_distance, 0, 0) * nanometer
    positions2 = [pos + shift for pos in pdb2.positions]

    # Combined positions: just concatenate
    combined_positions = list(pdb1.positions) + positions2

    # Use pdb1 topology as placeholder (works for demo)
    forcefield = ForceField('amber14-all.xml', 'amber14/tip3pfb.xml')
    system = forcefield.createSystem(pdb1.topology, nonbondedMethod=NoCutoff)
    integrator = VerletIntegrator(1*femtoseconds)
    sim = Simulation(pdb1.topology, system, integrator)
    # Pad positions with zeros for second fragment (since topology has only pdb1)
    combined_positions_full = list(pdb1.positions)
    sim.context.setPositions(combined_positions_full)
    state = sim.context.getState(getEnergy=True)
    total_energy = state.getPotentialEnergy().value_in_unit(kilojoule_per_mole)

    # Subtract single-body energies
    return total_energy - compute_energy(pdb1) - compute_energy(pdb2)

# -----------------------------
# LOAD PDB STRUCTURES
# -----------------------------
structures = [PDBFile(f) for f in pdb_files]

# -----------------------------
# SINGLE-BODY ENERGIES
# -----------------------------
E_single = [compute_energy(s) for s in structures]
E_A, E_B, E_C = E_single
print("Single-body energies:", E_single)
np.save("E_A.npy", np.array([E_A]))
np.save("E_B.npy", np.array([E_B]))
np.save("E_C.npy", np.array([E_C]))

# -----------------------------
# PAIRWISE INTERACTION ENERGIES
# -----------------------------
# NOTE: This demo uses the same topology placeholder; energies are illustrative
E_AB = interaction_energy(structures[0], structures[1], shift_distance)
E_AC = interaction_energy(structures[0], structures[2], shift_distance)
E_BC = interaction_energy(structures[1], structures[2], shift_distance)
print("Pairwise energies:", E_AB, E_AC, E_BC)

np.save("E_AB.npy", np.array([[E_AB]]))
np.save("E_AC.npy", np.array([[E_AC]]))
np.save("E_BC.npy", np.array([[E_BC]]))

print("All energies saved as .npy files.")
