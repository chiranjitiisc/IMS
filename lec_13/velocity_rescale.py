import numpy as np
from ase import units
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from ase.md.verlet import VelocityVerlet

# 1. Set up system
atoms = bulk("Cu", "fcc", a=3.61, cubic=True).repeat((2, 2, 2))
atoms.calc = EMT()

target_T = 300.0  # Target temperature in K
MaxwellBoltzmannDistribution(atoms, temperature_K=target_T)
Stationary(atoms)

dyn = VelocityVerlet(
    atoms,
    timestep=5.0 * units.fs,
    logfile="rescale.log",
    trajectory="rescale.traj",
)

def rescale_velocities(a=atoms, T_target=target_T):
  T_current = a.get_temperature()
  if T_current != target_T:
    scale_factor = np.sqrt(T_target / T_current)
    a.set_velocities(a.get_velocities() * scale_factor)

dyn.attach(rescale_velocities, interval=10)
dyn.run(2000)
