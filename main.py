from openmm.app import *
from openmm import *
from openmm.unit import *

# Load your cleaned file
pdb = PDBFile('fixed.pdb')  # or fixed_1crn.pdb

# Force field
forcefield = ForceField('amber14-all.xml', 'amber14/tip3pfb.xml')

# Create system
system = forcefield.createSystem(
    pdb.topology,
    nonbondedMethod=NoCutoff
)

# Simulation setup
integrator = VerletIntegrator(1.0 * femtoseconds)
simulation = Simulation(pdb.topology, system, integrator)

# Set positions
simulation.context.setPositions(pdb.positions)

# Get energy
state = simulation.context.getState(getEnergy=True)
energy = state.getPotentialEnergy()

print("Energy:", energy)
