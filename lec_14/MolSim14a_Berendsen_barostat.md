# The Berendsen Barostat Made Simple

*Constant pressure by gently rescaling the box: the idea, the derivation, and working code*

Reference: H. J. C. Berendsen, J. P. M. Postma, W. F. van Gunsteren, A. DiNola and J. R. Haak, *J. Chem. Phys.* **81**, 3684 (1984).

Related notes: **MolSim13_NVT_thermostats_complete.md** (thermostats), **MolSim13c_Langevin_thermostat.md** (the thermostat used in the code here).

---

## How to read this

- Every symbol is defined before it is used.
- Sections 1–3 give the background you need (pressure, NPT, volume fluctuations).
- Section 4 is the Berendsen barostat itself.
- Section 5 is the code, with every change explained.
- All numbers in the tests come from runs of the code.

## Contents

1. What a barostat is for
2. How pressure is measured in MD (the virial)
3. How much the volume should fluctuate
4. The Berendsen barostat
5. Coding it: step by step
6. When to use it (and when not)
7. Self-test with answers

## Symbols

| Symbol | Meaning | Units |
|---|---|---|
| $N$ | number of atoms | none |
| $V$, $L$ | box volume and box length ($V = L^3$) | m³, m |
| $T_0$ | target temperature | K |
| $k_B$ | Boltzmann constant | J/K |
| $P_0$ | target (external) pressure | Pa or bar |
| $\mathcal{P}$ | instantaneous pressure inside the box | Pa or bar |
| $K$ | kinetic energy | J |
| $W$ | virial, $\sum_{i<j}\vec r_{ij}\cdot\vec f_{ij}$ | J |
| $\kappa_T$ | isothermal compressibility | 1/Pa |
| $\tau_P$ | barostat relaxation time | s |
| $\Delta t$ | MD time step | s |
| $\mu$ | factor that multiplies every box length and position | none |

---

# 1. What a barostat is for

## The picture

A gas sits in a cylinder under a **movable piston** with a fixed weight on top.

- The gas pushes harder than the weight: the piston rises, and the volume grows.
- The gas pushes less: the piston sinks, and the volume shrinks.
- On average, the push of the gas balances the weight.

A **barostat** is an algorithm that plays the role of that piston in MD. It changes the box size so that the average pressure inside equals a target $P_0$.

## The NPT ensemble

Fixed number of atoms $N$, fixed external pressure $P_0$, fixed temperature $T_0$. The **volume fluctuates**. A state with energy $E$ and volume $V$ has probability

$$\propto e^{-(E + P_0V)/k_BT_0}$$

The $P_0V$ term is the work needed to push back the outside to make room for the volume $V$.

**A barostat always works with a thermostat:** NPT needs both pressure and temperature control.

## Why we need it

- You often don't know the right density in advance (thermal expansion, a liquid at high temperature).
- Melting, freezing and condensation change the volume. A fixed box blocks them or builds up stress.
- A slightly wrong box size squeezes or stretches a crystal. A barostat relaxes that away.

## Ideal gas warm-up

For an ideal gas, $P = Nk_BT/V$. Halving the volume doubles the pressure. If the target $P_0$ stays the same, the barostat must then **expand** the box.

*Number:* 1000 argon atoms in $(10\ \text{nm})^3$ at 300 K give $P = \frac{1000\times1.38\times10^{-23}\times300}{10^{-24}} \approx 41$ bar.

---

# 2. How pressure is measured in MD (the virial)

Momentum crosses an imaginary wall in two ways:

1. atoms **carry** it across (the kinetic part, the only part an ideal gas has),
2. forces between atoms on either side **push or pull** across it (the virial part).

$$\boxed{\mathcal{P} = \frac{2K}{3V} + \frac{1}{3V}\sum_{i<j}\vec r_{ij}\cdot\vec f_{ij} = \frac{2K + W}{3V}}$$

- $\vec r_{ij} = \vec r_i - \vec r_j$ (minimum image in a periodic box)
- $\vec f_{ij}$ = force on $i$ from $j$
- $2K/3$ replaces $Nk_BT$ at each instant (equipartition)

**Sign of the virial:**

| Pair | $\vec r\cdot\vec f$ | Effect |
|---|---|---|
| squeezed (repulsive) | positive | raises $\mathcal{P}$ |
| stretched (attractive) | negative | lowers $\mathcal{P}$ |

LJ numbers: at $r = 1.0$, $r\,f(r) = +24$. At $r = 1.5$, $r\,f(r) = -1.74$.

**Measured** (108 LJ atoms, density 0.8, $T = 1.5$): kinetic part 1.19, virial part 2.73, total 3.93. The step-to-step spread of $\mathcal{P}$ was ±0.61, about ±260 bar in argon units. **The instantaneous pressure fluctuates a lot. Only its average should equal $P_0$.**

---

# 3. How much the volume should fluctuate

## The compressibility

$$\kappa_T = -\frac{1}{V}\left(\frac{\partial V}{\partial P}\right)_T$$

This is the fractional volume change per unit pressure change. A gas has a large $\kappa_T$ (soft). A liquid or solid has a small one (stiff). For an ideal gas, $\kappa_T = 1/P$. For water at 300 K, $\kappa_T = 4.5\times10^{-5}$ bar⁻¹.

## The correct NPT volume fluctuations

$$\text{Var}(V) = k_BT\,\langle V\rangle\,\kappa_T \qquad\Rightarrow\qquad \frac{\text{std}(V)}{\langle V\rangle} = \sqrt{\frac{k_BT\,\kappa_T}{\langle V\rangle}}$$

- Ideal gas: $\text{std}(V)/V = 1/\sqrt N$ (10% for 100 atoms, 32% for 10 atoms).
- Water in a $(3\ \text{nm})^3$ box: about 0.8%.

This is the **fingerprint of a correct barostat**, just as $\sqrt{2/(3N)}$ was for a thermostat. A correct barostat must give:

1. $\langle\mathcal{P}\rangle = P_0$
2. $\text{Var}(V) = k_BT\langle V\rangle\kappa_T$

---

# 4. The Berendsen barostat

## 4.1 The idea

Nudge the pressure gently toward the target, with a relaxation time $\tau_P$:

$$\frac{dP}{dt} = \frac{P_0 - P}{\tau_P}$$

This is the same idea as the Berendsen thermostat, applied to pressure.

## 4.2 We can only change the volume

We can't set the pressure directly. We change the box size, and the compressibility links the two:

$$\frac{\Delta V}{V} = -\kappa_T\,\Delta P$$

To **raise** the pressure, **shrink** the box. To **lower** it, **expand** the box.

## 4.3 Deriving the scaling factor

**Step 1: the pressure change we want in one step.**

$$\Delta P = (P_0 - \mathcal{P})\,\frac{\Delta t}{\tau_P}$$

**Step 2: the volume change that gives it.**

$$\frac{\Delta V}{V} = -\kappa_T\,(P_0 - \mathcal{P})\,\frac{\Delta t}{\tau_P}$$

**Step 3: write the new volume.** Since $V_{\text{new}} = V + \Delta V$:

$$\frac{V_{\text{new}}}{V} = 1 + \frac{\Delta V}{V}$$

**Step 4: link it to the length factor $\mu$.** If every box length is multiplied by $\mu$, then $V_{\text{new}} = (\mu L)^3 = \mu^3V$. So $V_{\text{new}}/V = \mu^3$.

**Step 5: put Steps 2–4 together.**

$$\boxed{\mu^3 = 1 - \kappa_T\,\frac{\Delta t}{\tau_P}\,(P_0 - \mathcal{P})}$$

Then take the cube root, and multiply **every box length and every atom position** by $\mu$.

*Number check:* $L = 10$, $V = 1000$, and suppose $\Delta V/V = 0.003$. Then $\mu^3 = 1.003$, $\mu = 1.000999$, $L_{\text{new}} = 10.00999$, and $L_{\text{new}}^3 = 1003.0$ ✓

## 4.4 Why scale the positions too?

So the atoms stay inside the box, in the same relative arrangement. Squeezing or stretching the distances between atoms is what changes the forces, the virial, and therefore the pressure.

## 4.5 Sign check

| Situation | $P_0 - \mathcal{P}$ | $\mu^3$ | Box |
|---|---|---|---|
| pressure too **high** | negative | > 1 | **expands** |
| pressure too **low** | positive | < 1 | **shrinks** |
| at target | 0 | 1 | unchanged |

## 4.6 Numbers (water)

$\kappa_T = 4.5\times10^{-5}$ bar⁻¹, $\Delta t = 2$ fs, $\tau_P = 1$ ps (so $\Delta t/\tau_P = 0.002$).

| Current $\mathcal{P}$ | Target $P_0$ | $\mu^3$ | $\mu$ | Box |
|---|---|---|---|---|
| 300 bar | 1 bar | $1 + 2.7\times10^{-5}$ | 1.000009 | expands |
| 50 bar | 1 bar | $1 + 4.4\times10^{-6}$ | 1.0000015 | expands |

Each step is tiny, but the steps all go in the same direction. To bring 50 bar down to 1 bar, the volume must grow by $\kappa_T\Delta P \approx 0.2\%$. The barostat gets most of the way there in about one $\tau_P$ (here about 500 steps).

## 4.7 You only need a rough κ_T

A wrong $\kappa_T$ just changes how fast the pressure relaxes: it acts like a different $\tau_P$. The average pressure still ends at $P_0$. Rough values:

| Material | $\kappa_T$ |
|---|---|
| ideal gas | $1/P$ |
| water | $4.5\times10^{-5}$ bar⁻¹ |
| typical solid | ~$10^{-6}$ bar⁻¹ |

(LAMMPS asks for the bulk modulus $B = 1/\kappa_T$, through the `modulus` keyword.)

## 4.8 Where it goes in velocity Verlet

The rescaling moves atoms, so it must come **after** the new positions and **before** the new forces:

```
half kick      v += (f/m)·Δt/2
drift          r += v·Δt
BAROSTAT       μ from the current pressure;  r *= μ;  L *= μ
new forces     f(r)              ← computed in the rescaled box
half kick      v += (f/m)·Δt/2
thermostat     (any)
```

## 4.9 The flaw: wrong volume fluctuations

It always pulls the pressure deterministically toward $P_0$, so it **suppresses** the natural volume fluctuations. It is not a true NPT ensemble.

**Test:** 108 LJ atoms, $T_0 = 1.5$, CSVR thermostat, target $P_0 = 3.93$. The true compressibility, measured separately from NVT runs at two densities, is $\kappa_T = 0.053$. So the correct value is $\text{std}(V)/V = \sqrt{1.5\times0.053/135} = 0.0244$.

| Barostat | $\tau_P$ | $\langle\mathcal{P}\rangle$ | std($V$)/$V$ (correct 0.0244) | $\kappa_T$ from fluctuations (true 0.053) |
|---|---|---|---|---|
| Berendsen | 0.5 | 3.930 ✓ | 0.013 ✗ | 0.016 ✗ |
| Berendsen | 5 | 3.928 ✓ | 0.007 ✗ | 0.005 ✗ |
| stochastic cell rescaling (correct method) | 0.5 | 3.951 | 0.024 ✓ | 0.051 ✓ |

- The **average pressure** is perfect.
- The **volume fluctuations** are 2–4 times too small, and they **depend on $\tau_P$**. A correct NPT result must not depend on a barostat setting.
- As $\tau_P \to \infty$ the box stops moving altogether, which is just NVT.

---

# 5. Coding it: step by step

We start from the Langevin NVT code (10 LJ atoms, reduced units) and add the barostat.

## 5.1 The five changes

| # | Change | Why |
|---|---|---|
| 1 | Make the box length `L` a **variable** | the barostat changes it |
| 2 | `forces()` also returns the **virial** $W$ | needed for the pressure |
| 3 | Add a `pressure()` function: $\mathcal{P} = (2K + W)/(3V)$ | kinetic part + virial part |
| 4 | Add the **Berendsen step**: compute $\mu$, scale positions and `L` | the barostat itself |
| 5 | Put it **after the new positions, before the new forces** | forces must be computed in the rescaled box |

Everything that uses the box (minimum image, wrapping) must use the **current** `L`.

## 5.2 The flow of one step

```
O   thermostat half step              v = c1·v + c2·z
    new positions                     r_new = r + v·Δt + ½(f_old/m)Δt²
B   BAROSTAT                          μ³ = 1 − κ(Δt/τP)(P0 − P);  r_new *= μ;  L *= μ
    wrap + new forces (new box)       f_new, W = forces(r_new, L)
    new velocities                    v = v + ½(f_old + f_new)/m·Δt
O   thermostat half step              v = c1·v + c2·z
    pressure for next step            P = (2K + W)/(3V)
```

## 5.3 The code (tested)

```python
import numpy as np

# ---------------- system ----------------
no_particles = 10
L = 20.0                     # box length: now a VARIABLE (it will change)
temp = 1.0                   # target temperature T0
kb = 1.0
mass = 1.0
sigma_mb = np.sqrt(kb*temp/mass)
sigma_lj = 1.0
epsilon = 1.0
del_t = 0.005
steps = 20000

# ---------------- thermostat (Langevin, from before) ----------------
gamma = 1.0
h = del_t/2
c1 = np.exp(-gamma*h)
c2 = np.sqrt((1 - c1**2)*kb*temp/mass)

# ---------------- barostat (Berendsen) ----------------
P0 = 0.01                    # target pressure
tau_P = 1.0                  # barostat relaxation time (200 steps here)
kappa = 1.0/P0               # compressibility guess (ideal gas: 1/P)

rn = np.random.default_rng(seed=10)
r = rn.uniform(0, L, size=(no_particles, 3))
v = rn.normal(0.0, sigma_mb, size=(no_particles, 3))

def forces(r, L):
    """returns potential energy, forces, and virial W = sum_{i<j} r_ij . f_ij"""
    f_tot = np.zeros_like(r)
    u_tot = 0.0
    W = 0.0
    for i in range(no_particles):
        for j in range(i+1, no_particles):
            r_vec = r[i] - r[j]
            r_vec = r_vec - L*np.round(r_vec/L)                # minimum image (uses current L)
            r_mod = np.linalg.norm(r_vec)
            coff = sigma_lj/r_mod
            u_tot += 4*epsilon*(coff**12 - coff**6)
            f_pair = (24*epsilon/r_mod**2)*(2*coff**12 - coff**6)*r_vec
            f_tot[i] += f_pair
            f_tot[j] -= f_pair
            W += np.dot(r_vec, f_pair)                       # NEW: virial
    return u_tot, f_tot, W

def pressure(v, W, L):
    V = L**3
    ke = 0.5*mass*np.sum(v**2)
    return (2*ke + W)/(3*V)                                  # kinetic part + virial part

u_old, f_old, W = forces(r, L)
P_inst = pressure(v, W, L)

L_list, P_list, T_list = [], [], []
for i in range(steps):
    # O: thermostat half step
    v = c1*v + c2*rn.standard_normal((no_particles, 3))

    # velocity Verlet: new positions
    r_new = r + v*del_t + 0.5*(f_old/mass)*del_t**2

    # BAROSTAT (Berendsen): rescale box and positions BEFORE computing new forces
    mu3 = 1.0 - kappa*(del_t/tau_P)*(P0 - P_inst)
    mu = mu3**(1/3)
    r_new = r_new*mu
    L = L*mu

    r_new = r_new % L                                        # wrap into the (new) box
    u_new, f_new, W = forces(r_new, L)                       # forces in the rescaled box
    v = v + (0.5/mass)*(f_old + f_new)*del_t

    # O: thermostat half step
    v = c1*v + c2*rn.standard_normal((no_particles, 3))

    r, f_old, u_old = r_new, f_new, u_new
    P_inst = pressure(v, W, L)                               # pressure for the next step

    T_list.append(np.sum(mass*v**2)/(3*no_particles*kb))
    L_list.append(L); P_list.append(P_inst)
    if i % 2000 == 0:
        print(f"step {i:6d}  L = {L:7.3f}  V = {L**3:8.1f}  P = {P_inst:.5f}  T = {T_list[-1]:.3f}")

L_arr = np.array(L_list[steps//2:]); V_arr = L_arr**3
P_arr = np.array(P_list[steps//2:]); T_arr = np.array(T_list[steps//2:])
print(f"\nsecond half:  <T> = {T_arr.mean():.3f}   <P> = {P_arr.mean():.5f} (target {P0})")
print(f"<V> = {V_arr.mean():.1f}  (ideal gas N*kT/P0 = {no_particles*kb*temp/P0:.0f})")
print(f"std(V)/<V> = {V_arr.std()/V_arr.mean():.3f}  (correct NPT for an ideal gas ~ 1/sqrt(N) = {1/np.sqrt(no_particles):.3f})")
```

## 5.4 What each new piece does

**The virial (inside `forces`):**
```python
W += np.dot(r_vec, f_pair)
```
For each pair, the dot product of the separation vector and the force. Positive for squeezed pairs, negative for stretched ones.

**The pressure:**
```python
return (2*ke + W)/(3*V)
```
That's $\mathcal{P} = (2K + W)/(3V)$ from Section 2. It is computed at the end of each step and used at the next step.

**The Berendsen step:**
```python
mu3 = 1.0 - kappa*(del_t/tau_P)*(P0 - P_inst)    # Section 4.3
mu = mu3**(1/3)                                    # length factor from volume factor
r_new = r_new*mu                                   # scale positions
L = L*mu                                           # scale the box
```

**Wrapping and forces with the new box:**
```python
r_new = r_new % L
u_new, f_new, W = forces(r_new, L)
```
Both use the updated `L`. The forces, and so the next pressure, now feel the new box size.

## 5.5 Output

```
step      0  L =  19.970  V =   7963.6  P = 0.00088  T = 0.709
step   2000  L =   9.411  V =    833.4  P = 0.00685  T = 0.669
step   4000  L =   9.651  V =    898.8  P = 0.00606  T = 0.789
step   6000  L =   9.711  V =    915.7  P = 0.00709  T = 0.774
step   8000  L =   9.675  V =    905.7  P = 0.00713  T = 0.690
step  10000  L =   9.382  V =    825.7  P = 0.01138  T = 1.146
step  12000  L =  10.374  V =   1116.4  P = 0.00932  T = 1.056
step  14000  L =   8.798  V =    681.1  P = 0.00583  T = 0.472
step  16000  L =   8.310  V =    573.8  P = 0.00934  T = 0.635
step  18000  L =   8.767  V =    673.7  P = 0.01203  T = 0.986

second half:  <T> = 0.939   <P> = 0.01006 (target 0.01)
<V> = 852.2  (ideal gas N*kT/P0 = 1000)
std(V)/<V> = 0.193  (correct NPT for an ideal gas ~ 1/sqrt(N) = 0.316)
```

## 5.6 Reading the output

1. **The box shrank** from L = 20 to about L = 9. At L = 20 the pressure was only 0.0009, far below the target 0.01, so the barostat squeezed the box.
2. **The average pressure hits the target:** 0.01006 vs 0.01 ✓
3. **The volume ends near 850**, a bit below the ideal-gas value of 1000. At $T = 1$ the LJ attraction is noticeable, so the gas packs a little tighter than an ideal gas.
4. **The volume fluctuations are too small:** 0.19, versus about 0.32 for a correct NPT ideal gas. That's the Berendsen flaw from Section 4.9.
5. **The single-step numbers jump around a lot** (T from 0.47 to 1.15, P from 0.006 to 0.012). With only 10 atoms, that is normal. Judge by the averages.

## 5.7 Choosing the three barostat numbers

| Parameter | Here | Rule of thumb |
|---|---|---|
| $P_0$ | 0.01 | your target pressure |
| $\tau_P$ | 1.0 (200 steps) | much longer than $\Delta t$; LAMMPS suggests about 1000 steps for its barostats. Too short makes the box jitter |
| $\kappa$ | $1/P_0 = 100$ | a rough guess is enough (Section 4.7). A wrong value only changes the speed |

## 5.8 A safety tip

If the pressure starts far from $P_0$, the first $\mu$ values can be large. Limit the change per step:

```python
mu3 = np.clip(mu3, 0.99, 1.01)    # at most 1% volume change per step
```

## 5.9 Common mistakes

| Mistake | What happens |
|---|---|
| keeping `L` fixed in the minimum image or wrapping | atoms interact with the wrong images; pressure is nonsense |
| scaling `L` but not the positions | atoms end up outside the box, or bunched in a corner |
| rescaling **after** the new forces | forces belong to the old box: an inconsistent step |
| forgetting the virial | pressure = kinetic part only, so a liquid's pressure is badly wrong |
| no thermostat | NPH, not NPT: the temperature drifts |
| too small $\tau_P$ | the box jitters wildly or the run blows up |

---

# 6. When to use it (and when not)

| Good for | Avoid for |
|---|---|
| fast, stable equilibration of the box size (no oscillations) | production NPT runs |
| getting a rough density before switching to a proper barostat | compressibility, or anything from volume fluctuations |
| systems that start far from equilibrium (big initial stress) | free energies, phase coexistence |

**The usual recipe:** equilibrate with Berendsen, then switch to a correct barostat for production. That's `fix npt` (MTK) in LAMMPS, or stochastic cell rescaling (`C-rescale` in GROMACS).

**In LAMMPS** (it only changes the box, so it needs `fix nve` and a thermostat):

```
fix 1 all nve
fix 2 all temp/csvr 300.0 300.0 $(100.0*dt) 54324
fix 3 all press/berendsen iso 1.0 1.0 $(1000.0*dt) modulus 22000   # P0 P0 Pdamp; B = 1/kappa in bar (water ≈ 22,000)
```

**In ASE:** `NPTBerendsen` in `ase.md.nptberendsen`.

---

# 7. Self-test with answers

1. **For an ideal gas at fixed N and T, what happens to P if V is halved? What does the barostat do?**
   P doubles. If $P_0$ is unchanged, the barostat expands the box.

2. **A dense liquid has mostly squeezed pairs. Is its virial positive or negative?**
   Positive, so its pressure is higher than an ideal gas at the same N, V, T.

3. **An ideal gas has 400 atoms. What is std(V)/V in correct NPT? And with 800 atoms?**
   $1/\sqrt{400} = 5\%$; with 800 it drops by $\sqrt2$ to 3.5%.

4. **How do $\Delta V/V$ and $\mu^3$ relate?**
   $\mu^3 = V_{\text{new}}/V = 1 + \Delta V/V$.

5. **$\mathcal{P} = 50$ bar, $P_0 = 1$ bar, $\kappa_T = 4.5\times10^{-5}$ bar⁻¹, $\Delta t/\tau_P = 0.002$. Does the box grow or shrink?**
   $\mu^3 = 1 + 4.4\times10^{-6} > 1$: it grows (slightly each step, but consistently).

6. **Why must positions be scaled along with the box?**
   To keep atoms inside the box in the same arrangement. Changing their separations is what changes the pressure.

7. **Why is the barostat step placed before the new force calculation?**
   The new forces must be computed in the rescaled box, with the rescaled positions.

8. **What does a wrong $\kappa_T$ guess do?**
   It only changes how fast the pressure relaxes, like a different $\tau_P$. The average pressure is still $P_0$.

9. **What does Berendsen get wrong, and how does it show?**
   Volume fluctuations are too small and depend on $\tau_P$. A compressibility computed from them comes out wrong.

10. **What should you use for production NPT in LAMMPS?**
    `fix npt` (or `fix nph` plus a good thermostat). Use `fix press/berendsen` only for equilibration.
