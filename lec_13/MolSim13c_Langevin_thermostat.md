# The Langevin Thermostat Made Simple

*Friction plus random kicks on every atom*

Companion to **MolSim13_NVT_thermostats_complete.md** (Part 1), **MolSim13_part2_NoseHoover_velocity_Verlet.md** (Part 2) and **MolSim13b_CSVR_thermostat.md**.

---

## How to read this

- Every symbol is defined before it is used.
- Each concept builds on the one before.
- Number examples follow most formulas.
- All code was run and the results are shown.

## Contents

1. The big idea: an imaginary solvent around every atom
2. The Langevin equation
3. Why friction and noise must be linked (fluctuation–dissipation)
4. The exact friction-plus-noise step (the "O step")
5. Putting Langevin into velocity Verlet (code + test)
6. What Langevin does to momentum and to the dynamics
7. Choosing the friction γ
8. The conserved quantity, and Langevin in LAMMPS and ASE
9. How Langevin compares with the other thermostats
10. Self-test with answers

## Symbols

| Symbol | Meaning | Units |
|---|---|---|
| $N$ | number of atoms | none |
| $N_f$ | degrees of freedom; for Langevin $N_f = 3N$ (momentum is not conserved) | none |
| $m$, $\vec v$, $\vec f$ | mass, velocity, ordinary force from the potential | kg, m/s, N |
| $k_B$, $T_0$ | Boltzmann constant, target temperature | J/K, K |
| $\gamma$ | friction rate ("gamma") | 1/s |
| $t_{\text{damp}}$ | damping time, $= 1/\gamma$ (LAMMPS calls it `damp`) | s |
| $\vec R(t)$ | random force | N |
| $\Delta t$ | MD time step | s |
| $z$ | standard Gaussian random number (mean 0, variance 1) | none |
| $c_1$, $c_2$ | the two numbers in the O step (Concept 4) | none, m/s |

---

# 1. The big idea: an imaginary solvent around every atom

## Brownian motion

Put a pollen grain in water and look through a microscope. It jiggles randomly. Two things happen to it all the time:

1. **Drag (friction).** The water slows it down whenever it moves.
2. **Random kicks.** Water molecules hit it from random directions.

Drag alone would stop the grain. Kicks alone would make it go faster and faster. Together they balance. The grain ends up jiggling with exactly the thermal energy of the water.

## The Langevin thermostat

Give **every atom** an imaginary solvent like that:

- every atom, every time step, every direction,
- a small friction force that slows it,
- a small random force that kicks it.

The imaginary solvent is the heat bath. It is never simulated. It's just two extra forces.

## Compared with the thermostats you know

| Thermostat | How it touches velocities |
|---|---|
| Andersen | **rare, total** resets of a few atoms ("rare and violent") |
| CSVR | one **common** scaling factor for all atoms |
| Nosé–Hoover | one **common** friction from an extra variable |
| **Langevin** | **small, independent** friction + kick on every atom, every step ("constant and gentle") |

---

# 2. The Langevin equation

For each atom (and each of the x, y, z directions):

$$m\frac{dv}{dt} = \underbrace{f}_{\text{ordinary force}} \;\underbrace{-\;m\gamma\,v}_{\text{friction}} \;+\; \underbrace{R(t)}_{\text{random force}}$$

**Friction, $-m\gamma v$.**
- Always points against the velocity.
- $\gamma$ ("gamma") is the **friction rate**, in 1/time.
- $t_{\text{damp}} = 1/\gamma$ is the time over which friction alone would slow an atom down a lot. LAMMPS writes the friction as $-\frac{m}{\text{damp}}v$, which is the same thing.

**Random force, $R(t)$.**
- Mean zero: no preferred direction.
- Independent for every atom, every direction, every step.
- No memory: the kick this step has nothing to do with last step's kick.

**How big is the kick?** In a time step $\Delta t$, the random force changes the velocity by

$$\Delta v_{\text{kick}} = \sqrt{\frac{2\gamma k_BT_0\,\Delta t}{m}}\;z$$

The next concept explains where the "2" and the $\gamma$ come from.

**Units check:** $\gamma k_BT_0\Delta t/m$ is (1/s)(J)(s)/kg = J/kg = (m/s)². Its square root is m/s, a velocity ✓

---

# 3. Why friction and noise must be linked (fluctuation–dissipation)

## The balance

- Friction **removes** energy, faster when atoms are fast.
- Kicks **add** energy, at a steady rate.

The temperature settles where removal equals addition. For that to happen exactly at $T_0$, the kick size must be tied to $\gamma$ and $T_0$. This link is called the **fluctuation–dissipation relation**: the same bath that causes the drag also causes the kicks.

## Derivation (one free atom, one direction)

Ignore the ordinary force. One small step $\Delta t$ does:

$$v_{\text{new}} = (1 - \gamma\Delta t)\,v + b\,z$$

- $(1 - \gamma\Delta t)\,v$ is the friction, which shrinks $v$ a little.
- $b\,z$ is the kick, with an unknown size $b$.

**Requirement:** if $v$ already has the canonical spread $\langle v^2\rangle = k_BT_0/m$, it must keep it.

The friction and the kick are independent, so their variances add:

$$\langle v_{\text{new}}^2\rangle = (1-\gamma\Delta t)^2\,\frac{k_BT_0}{m} + b^2$$

Set this equal to $\frac{k_BT_0}{m}$ and solve:

$$b^2 = \big[1 - (1-\gamma\Delta t)^2\big]\frac{k_BT_0}{m} = (2\gamma\Delta t - \gamma^2\Delta t^2)\frac{k_BT_0}{m} \approx 2\gamma\Delta t\,\frac{k_BT_0}{m}$$

So $b = \sqrt{2\gamma k_BT_0\Delta t/m}$. That's the kick size from Concept 2 ✓

## Number example

$m = 1$, $k_BT_0 = 1.5$, $\gamma = 1$, $\Delta t = 0.004$:

- friction factor: $1 - \gamma\Delta t = 0.996$
- kick size: $b = \sqrt{2\times1\times1.5\times0.004} = 0.1095$

Each step, every velocity component shrinks by 0.4% and gets a random kick of typical size 0.11. Since $\sqrt{k_BT_0/m} = 1.22$, the kick is small compared with a typical velocity.

**What goes wrong without the link:**
- Friction only: atoms slow down and freeze.
- Kicks only: atoms heat up forever.
- Kick too big for the friction: the system settles at a temperature above $T_0$.

---

# 4. The exact friction-plus-noise step (the "O step")

Concept 3 used a small-step approximation. There's an **exact** version, valid for any step length $h$ (ignoring the ordinary force):

$$\boxed{v \;\leftarrow\; c_1\,v + c_2\,z, \qquad c_1 = e^{-\gamma h}, \qquad c_2 = \sqrt{(1 - c_1^2)\,\frac{k_BT_0}{m}}}$$

- $c_1 = e^{-\gamma h}$ is the exact friction over a time $h$ (exponential decay, as in Nosé–Hoover).
- $c_2$ is the matching kick size.

This is called the **O step** ("O" for Ornstein–Uhlenbeck, the name of this kind of random process).

## Why it's exact

If $\langle v^2\rangle = k_BT_0/m$ before the step, then after it:

$$c_1^2\,\frac{k_BT_0}{m} + (1 - c_1^2)\,\frac{k_BT_0}{m} = \frac{k_BT_0}{m} \ \checkmark$$

This holds for **any** $h$, not just small ones.

## Two limits

| Case | $c_1$ | What the O step becomes |
|---|---|---|
| weak friction, $\gamma h \ll 1$ | $\approx 1 - \gamma h$ | small friction + small kick (Concept 3) ✓ |
| very strong friction, $\gamma h \gg 1$ | $\approx 0$ | $v = \sqrt{k_BT_0/m}\;z$: a **fresh Maxwell–Boltzmann draw**, which is Andersen applied to every atom every step |

So Andersen and Langevin are relatives: Langevin is a gentle, continuous version of Andersen's resets.

## Numbers for a half step

$\gamma = 1$, $\Delta t = 0.004$, $h = \Delta t/2 = 0.002$, $m = 1$, $k_BT_0 = 1.5$:

- $c_1 = e^{-0.002} = 0.99800$
- $c_2 = \sqrt{(1 - 0.99800^2)\times1.5} = 0.0774$

---

# 5. Putting Langevin into velocity Verlet

## Where it goes: the same sandwich as Nosé–Hoover

The O step only changes velocities. So it goes on both sides of the ordinary velocity Verlet step, each covering $\Delta t/2$:

```
 ┌──────────────────────────────────────────┐
 │ O   v = c1·v + c2·z        (Δt/2)        │  ← friction + kick
 ├──────────────────────────────────────────┤
 │ B   v += (f/m)·Δt/2        half kick     │
 │ A   r += v·Δt  (+ PBC)     drift         │  ← ordinary velocity Verlet
 │     f = new forces                       │
 │ B   v += (f/m)·Δt/2        half kick     │
 ├──────────────────────────────────────────┤
 │ O   v = c1·v + c2·z        (Δt/2)        │  ← friction + kick
 └──────────────────────────────────────────┘
       with c1 = exp(−γΔt/2),  c2 = sqrt((1 − c1²)·kB·T0/m)
```

This scheme is called **OBABO** (B = kick, A = drift, O = thermostat). A popular alternative is **BAOAB** (half kick, half drift, full O step, half drift, half kick), which is known to give especially accurate configurational averages. Both are correct.

As with Nosé–Hoover, the thermostat never moves atoms, so forces are not recomputed after an O step.

## Working Python code (tested)

LJ units ($m = k_B = 1$), 108 atoms, $T_0 = 1.5$, density 0.8, $\gamma = 1$.

```python
import numpy as np

def fcc(nc, rho):
    a = (4/rho)**(1/3)
    basis = np.array([[0,0,0],[.5,.5,0],[.5,0,.5],[0,.5,.5]])
    cells = np.array([[i,j,k] for i in range(nc) for j in range(nc) for k in range(nc)])
    return ((cells[:,None,:] + basis[None]).reshape(-1,3))*a, a*nc

def forces(r, L, rc=2.5):
    d = r[:,None,:] - r[None,:,:]
    d -= L*np.round(d/L)                          # minimum image
    r2 = (d**2).sum(-1); np.fill_diagonal(r2, np.inf)
    inside = r2 < rc*rc
    inv2 = np.where(inside, 1/r2, 0); inv6 = inv2**3
    U = 0.5*np.sum(np.where(inside, 4*(inv6**2 - inv6), 0))
    f = ((48*inv6**2 - 24*inv6)*inv2)[:,:,None]*d
    return f.sum(1), U

# ---------- setup (LJ reduced units: m = kB = 1) ----------
T0, dt, gamma = 1.5, 0.004, 1.0      # target T, time step, friction rate (1/time)
nsteps, neq = 30000, 5000
rng = np.random.default_rng(11)

r, Lbox = fcc(3, 0.8); N = len(r)
v = rng.normal(0, np.sqrt(T0), (N,3))
f, U = forces(r, Lbox)
Nf = 3*N                              # momentum is NOT conserved, so all 3N fluctuate
c1 = np.exp(-gamma*dt/2)              # friction factor for half a step
c2 = np.sqrt((1 - c1**2)*T0)          # matching noise size (m = kB = 1)

E_thermo = 0.0                        # energy added by the thermostat (running total)

def O_half(v):                        # friction + random kick, exact for dt/2
    global E_thermo
    K_before = 0.5*(v**2).sum()
    v = c1*v + c2*rng.standard_normal(v.shape)
    E_thermo += 0.5*(v**2).sum() - K_before
    return v

Ts, Hs = [], []
for step in range(nsteps):
    v = O_half(v)                     # O: thermostat, dt/2
    v += 0.5*dt*f                     # B: half kick
    r += dt*v; r %= Lbox              # A: drift + PBC
    f, U = forces(r, Lbox)            #    new forces
    v += 0.5*dt*f                     # B: half kick
    v = O_half(v)                     # O: thermostat, dt/2

    K = 0.5*(v**2).sum(); T = 2*K/Nf
    H = K + U - E_thermo              # effective energy: should stay flat
    if step >= neq: Ts.append(T); Hs.append(H)

Ts, Hs = np.array(Ts), np.array(Hs)
print(f"<T> = {Ts.mean():.3f}  (target {T0})")
print(f"std(T)/<T> = {Ts.std()/Ts.mean():.4f}  (theory {np.sqrt(2/Nf):.4f})")
print(f"effective energy: mean {Hs.mean():.2f}, max-min = {Hs.max()-Hs.min():.3f}")
```

**Output:**

```
<T> = 1.499  (target 1.5)
std(T)/<T> = 0.0811  (theory 0.0786)
effective energy: mean -469.22, max-min = 2.865
```

Average on target, fluctuations within statistical error of canonical, and the effective energy flat to about 0.6%.

---

# 6. What Langevin does to momentum and to the dynamics

## Momentum is not conserved

Every atom gets its own independent random kick. The kicks don't add to zero, so the **total momentum** wanders. The whole box slowly random-walks.

- So all $3N$ velocity directions fluctuate: use $N_f = 3N$ (not $3N - 3$).
- The centre of mass diffuses with $D_{\text{cm}} = \dfrac{k_BT_0}{Nm\gamma}$. For 108 atoms, $k_BT_0 = 1.5$, $\gamma = 0.1$, that's 0.14, larger than the atoms' own diffusion coefficient. **Always remove the centre-of-mass drift before computing a mean-square displacement.**
- LAMMPS has a `zero yes` option that removes the net random force, which stops this drift.

## The dynamics depend on γ

Friction slows atoms down, so diffusion is reduced. For a free atom (no other forces):

$$D = \frac{k_BT_0}{m\gamma}$$

That's entirely the thermostat's number. In a liquid the effect is weaker but still there.

**Test** (108 LJ atoms, $T_0 = 1.5$, equilibrated first, centre-of-mass drift removed; uncertainty about ±0.005):

| Thermostat | $\langle\mathcal{T}\rangle$ | $D$ |
|---|---|---|
| CSVR, $\tau = 0.1$ (for reference) | 1.496 | 0.097 |
| Langevin, $\gamma = 0.1$ | 1.553* | 0.095 |
| Langevin, $\gamma = 1$ | 1.498 | 0.082 |
| Langevin, $\gamma = 10$ | 1.497 | **0.034** |

*With $\gamma = 0.1$ the coupling is weak, so this short run had not fully settled.

- Weak friction ($\gamma = 0.1$): diffusion about the same as CSVR.
- $\gamma = 1$: about 15% slower.
- Strong friction ($\gamma = 10$): about 3 times slower. The atoms move as if in a thick, viscous liquid.

Static properties (average energy, structure) are correct at every $\gamma$. Only time-dependent properties are affected.

## Ergodicity: Langevin is very robust (tested)

One harmonic oscillator ($m = k = k_BT_0 = 1$). Canonical values: $\langle x^2\rangle = 1$ and $\langle x^4\rangle/\langle x^2\rangle^2 = 3$.

| Thermostat | $\langle x^2\rangle$ | $\langle x^4\rangle/\langle x^2\rangle^2$ |
|---|---|---|
| Nosé–Hoover (single) | 0.792 ✗ | 1.54 ✗ |
| **Langevin**, $\gamma = 1$ | 0.989 ✓ | 2.97 ✓ |

Every atom gets its own random kicks, so the system explores everything. Langevin works even where Nosé–Hoover fails.

---

# 7. Choosing the friction γ

| Goal | Choice |
|---|---|
| fast, robust equilibration | larger $\gamma$ (e.g., $t_{\text{damp}}$ of about 0.1 ps in metal units) |
| static properties only (structure, energies, phase behaviour) | almost any reasonable $\gamma$ works |
| dynamics (diffusion, viscosity) | small $\gamma$, so $t_{\text{damp}}$ is much longer than how long an atom naturally remembers its velocity (about 0.1–1 ps in liquids). Better: use CSVR, Nosé–Hoover or NVE for the production run |
| implicit solvent (e.g., a polymer in "invisible" water) | choose $\gamma$ to mimic the real solvent's drag. Here the friction is physics, not just a thermostat |

**Always check:** static averages should not change when you change $\gamma$. If a diffusion coefficient does change, the thermostat is affecting it.

---

# 8. The conserved quantity, and Langevin in LAMMPS and ASE

## The effective energy

Each O step changes the kinetic energy. Keep a running total $E_{\text{thermo}}$ of those changes. Then

$$\tilde H = K + U - E_{\text{thermo}}$$

should stay nearly constant (only the Verlet error makes it wander). This is the same check as for CSVR.

## In LAMMPS

```
fix 1 all nve
fix 2 all langevin 300.0 300.0 0.1 48279 zero yes tally yes   # Tstart Tstop damp seed (metal: damp in ps)
```

- `damp` is $t_{\text{damp}} = 1/\gamma$. LAMMPS writes the friction as $F_f = -\frac{m}{\text{damp}}v$.
- `fix langevin` adds the friction and random forces but does **not** move atoms. Use it with `fix nve`.
- For speed, LAMMPS draws the random force from a **uniform** distribution with the correct variance, instead of a Gaussian. That's fine, because many small kicks add up to Gaussian behaviour.
- `zero yes` removes the net random force, which stops the centre-of-mass drift.
- `tally yes` keeps the running total of energy added or removed, so you can check the effective energy (thermo keywords `ecouple` and `econserve`).
- Newer LAMMPS versions (from 22 Jul 2025) provide a separate `fix gjf` with a more accurate Langevin integrator. It replaces the old `gjf` keyword.

## In ASE (version 3.29)

```python
from ase.md.langevin import Langevin
dyn = Langevin(atoms, timestep=1*units.fs, temperature_K=300, friction=0.01/units.fs)
```

`friction` is $\gamma$, in 1/time (here 0.01 fs⁻¹ = 10 ps⁻¹). ASE also has `LangevinBAOAB` in `ase.md.langevinbaoab`.

---

# 9. How Langevin compares with the other thermostats

| | Andersen | Nosé–Hoover | CSVR | **Langevin** |
|---|---|---|---|---|
| What it does | rare total resets of single atoms | common friction from an extra variable | common rescaling to a random $K$ | small friction + kick on every atom, every step |
| Random? | yes | no | yes | yes |
| Canonical? | ✓ | ✓ if ergodic | ✓ | ✓ |
| One oscillator OK? | ✓ | ✗ | ✓ | ✓ |
| Conserves total momentum? | no | yes | yes | no (unless `zero yes`) |
| Effect on diffusion | reduced, depends on $\nu$ | small | very small | reduced, depends on $\gamma$ |
| Parameter | $\nu$ | $Q$ (Tdamp) | $\tau$ (Tdamp) | $\gamma$ (damp) |
| LAMMPS | none built in | `fix nvt` | `fix temp/csvr` + `fix nve` | `fix langevin` + `fix nve` |
| Best use | equilibrium averages | production NVT | production NVT, also dynamics | robust equilibration, implicit solvent, hard-to-sample systems |

**In one line:** Langevin gives every atom its own tiny heat bath. That makes it the most robust thermostat for sampling, at the cost of slowing down the dynamics.

---

# 10. Self-test with answers

1. **What two extra forces does Langevin add to each atom?**
   A friction force $-m\gamma v$ and a random force $R(t)$.

2. **What are the units of $\gamma$, and how is it related to LAMMPS's `damp`?**
   1/time. $\gamma = 1/\text{damp}$.

3. **Why must the kick size depend on $\gamma$ and $T_0$?**
   Friction removes energy and kicks add it. They balance exactly at $T_0$ only if the kick variance is $2\gamma k_BT_0\Delta t/m$ (fluctuation–dissipation).

4. **$m = 1$, $k_BT_0 = 1.5$, $\gamma = 1$, $\Delta t = 0.004$. What is the kick size $b$?**
   $\sqrt{2\times1\times1.5\times0.004} = 0.1095$.

5. **In the exact O step, what are $c_1$ and $c_2$?**
   $c_1 = e^{-\gamma h}$ and $c_2 = \sqrt{(1 - c_1^2)k_BT_0/m}$, for a step of length $h$.

6. **What does the O step become when $\gamma h$ is very large?**
   A fresh Maxwell–Boltzmann velocity every step: Andersen applied to every atom.

7. **Where do the O steps go in velocity Verlet?**
   One half-step O before and one after the kick–drift–kick (OBABO), the same sandwich as Nosé–Hoover.

8. **Why is $N_f = 3N$ for Langevin but $3N - 3$ for CSVR and Nosé–Hoover?**
   Langevin's independent kicks change the total momentum, so all $3N$ directions fluctuate.

9. **What happens to the diffusion coefficient as $\gamma$ grows?**
   It decreases. For a free atom, $D = k_BT_0/(m\gamma)$. In the LJ test, $\gamma = 10$ cut $D$ by about 3 times.

10. **Does LAMMPS `fix langevin` move the atoms?**
    No. It only adds forces. Use it with `fix nve`.
