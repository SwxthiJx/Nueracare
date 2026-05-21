from openmm.app import *
from openmm import *
from openmm.unit import *
from pdbfixer import PDBFixer
from openmm.app import PDBFile

fixer = PDBFixer(filename='pdb1hsg.pdb')

fixer.removeHeterogens(keepWater=False)  # removes MK1

fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens()

PDBFile.writeFile(fixer.topology, fixer.positions, open('fixed_clean.pdb', 'w'))
