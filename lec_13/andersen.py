import numpy as np
from ase import units
from ase.build import bulk
from ase.calculators.emt import EMT
from ase.md.andersen import Andersen
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution

atoms = bulk("Cu", "fcc", a=3.61, cubic=True)
atoms.calc = EMT()
MaxwellBoltzmannDistribution(atoms, temperature_K=300, rng=np.random.default_rng(0))

dyn = Andersen(atoms, timestep=5.0*units.fs, temperature_K=300,
               andersen_prob=0.002,
               rng=np.random.default_rng(42),   # fixed seed -> reproducible
               logfile="md.log", trajectory="md.traj")

# 1) Print ALL random numbers (only first 2 steps, otherwise output is huge)
def show_full(d=dyn):
    if not hasattr(d, "andersen_chance"):   # observers also run before step 1
        return
    if d.nsteps > 2:
        return
    print(f"\n=== Step {d.nsteps}: random number for every velocity component ===")
    for i, X in enumerate(d.andersen_chance):
        print(f"Atom {i}: X = [{X[0]:.4f}, {X[1]:.4f}, {X[2]:.4f}]")

# 2) Print only the components that actually got bumped
def show_hits(d=dyn):
    if not hasattr(d, "andersen_chance"):
        return
    hit = d.andersen_chance <= d.andersen_prob
    for i, c in zip(*np.nonzero(hit)):
        newv = d.random_velocity[i, c] * units.fs        # convert to Å/fs
        print(f"Step {d.nsteps:5d}: atom {i}, component {'xyz'[c]}  "
              f"X = {d.andersen_chance[i, c]:.5f} <= {d.andersen_prob}  "
              f"-> new v = {newv:+.5f} Å/fs")

dyn.attach(show_full, interval=1)   # interval=1: check every step
dyn.attach(show_hits, interval=1)
dyn.run(10000)