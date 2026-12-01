# NVT Molecular Dynamics: Thermostats Made Simple

*Velocity rescaling, Andersen, and Nosé–Hoover, explained step by step*

Based on the lecture notes "NVT Molecular Dynamics" (15 Feb 2022) and our study sessions. Section 8 now walks through the Nosé → Nosé–Hoover translation step by step, and Section 10 shows how it fits into velocity Verlet.

---

## How to read this

- Every symbol is defined before it is used.
- Each section builds on the one before it.
- Small number examples follow most formulas. Check them with a calculator.
- Sections marked **(proof)** can be skipped on a first read. The main ideas still make sense without them.

## Contents

1. The big picture: why we need thermostats
2. Temperature in MD
3. Why temperature must fluctuate: the 2/(3N) result
4. Thermostat 1: velocity rescaling
5. Thermostat 2: Andersen
6. The mechanics toolkit: Newton, Lagrange, Hamilton
7. Thermostat 3: Nosé (the extended system)
8. From Nosé to Nosé–Hoover (real variables)
9. Units in Nosé–Hoover: checking that everything is consistent
10. Putting Nosé–Hoover into velocity Verlet
11. Choosing Q, and Nosé–Hoover in real codes
12. All thermostats compared
13. Small corrections to the handwritten notes
14. Self-test with answers

---

## Master symbol list

| Symbol | Meaning | Units (SI) |
|---|---|---|
| $N$ | number of atoms | none |
| $m_i$ | mass of atom $i$ | kg |
| $\vec r_i$ | position of atom $i$ | m |
| $\vec v_i$ | velocity of atom $i$ | m/s |
| $\vec p_i$ | momentum of atom $i$ ($= m_i\vec v_i$ normally) | kg·m/s |
| $\vec f_i$ | force on atom $i$ | N = kg·m/s² |
| $U$ | potential energy of all atoms | J |
| $K$ | kinetic energy of all atoms | J |
| $k_B$ | Boltzmann constant, $1.380649\times10^{-23}$ | J/K |
| $T_0$ | target (bath) temperature | K |
| $\mathcal{T}$ | instantaneous temperature | K |
| $\beta$ | shorthand for $1/(k_BT_0)$ | 1/J |
| $\Delta t$ | MD time step | s |
| $\sigma$ | width of the Maxwell–Boltzmann Gaussian, $\sqrt{k_BT/m}$ | m/s |
| $\nu$ | Andersen collision rate | 1/s |
| $s$ | Nosé's thermostat variable | none |
| $Q$ | thermostat "mass" | J·s² |
| $L$ | number of degrees of freedom used by the thermostat | none |
| $\xi$ | Nosé–Hoover thermostat "position" ($=\ln s$) | none |
| $v_\xi$ | Nosé–Hoover friction rate ($=d\xi/dt$) | 1/s |

Dots mean time derivatives: $\dot x = dx/dt$ and $\ddot x = d^2x/dt^2$.

---

# 1. The big picture: why we need thermostats

## 1.1 A cup of tea in a room

A cup of tea sits in a room at 25 °C.

- The tea trades tiny amounts of energy with the air, all the time.
- Sometimes it gains a little. Sometimes it loses a little.
- On average it stays at 25 °C. But its energy is **never exactly fixed**.

The room is the **heat bath**. The tea is our **system** of atoms.

## 1.2 The rule a heat bath imposes

A state of the system with energy $E$ has probability proportional to

$$e^{-E/k_BT_0}$$

This is the **Boltzmann factor**. A system that follows it is in the **canonical ensemble**, also called **NVT** (fixed number of atoms $N$, volume $V$, temperature $T$).

**Toy example.** A system has three states, with energies 0, 1 and 2. Use units where $k_BT_0 = 1$.

| Energy $E$ | Weight $e^{-E}$ | Probability (weight ÷ 1.503) |
|---|---|---|
| 0 | 1.000 | 0.665 |
| 1 | 0.368 | 0.245 |
| 2 | 0.135 | 0.090 |

- Low-energy states are the most likely.
- High-energy states are rarer, but not impossible.
- The system keeps hopping between states. So its energy **fluctuates**.

If the bath is hotter ($k_BT_0 = 2$), the weights become 1, 0.607, 0.368. The chance of the top state rises from 0.090 to 0.186. A hotter bath makes high energies easier to reach.

## 1.3 Why plain MD is not enough

Plain MD solves Newton's equations. These keep the total energy $K + U$ **exactly constant**. So plain MD samples the **microcanonical ensemble (NVE)**: only states with one fixed energy.

In the toy example, an NVE system that starts with energy 1 stays at energy 1 forever. It never visits states 0 or 2. That is wrong for NVT.

(The instantaneous temperature still wobbles in NVE, because energy moves between $K$ and $U$. But the **total** never changes, so the wobbles have the wrong size.)

## 1.4 What a thermostat must do

A **thermostat** is an algorithm added to MD so that the atoms behave as if touching a heat bath at $T_0$. A good one should:

1. keep the **average** temperature at $T_0$,
2. give the **correct fluctuations** (truly canonical statistics),
3. disturb the natural motion of the atoms **as little as possible**.

| Thermostat | Goal 1 | Goal 2 | Goal 3 |
|---|---|---|---|
| Velocity rescaling | ✓ | ✗ | so-so |
| Andersen | ✓ | ✓ | ✗ |
| Nosé–Hoover | ✓ | ✓ | ✓ (mostly) |

---

# 2. Temperature in MD

## 2.1 Equipartition

The **equipartition theorem** says each squared term in the energy holds, on average, $\tfrac12 k_BT$. Each atom has 3 velocity components, so $N$ atoms have $3N$ such terms:

$$\langle K\rangle = \tfrac32 N k_BT$$

The angle brackets $\langle\;\rangle$ mean "average".

## 2.2 Instantaneous temperature

Turn the formula around and apply it at every moment. That defines the **instantaneous temperature**:

$$\mathcal{T}(t) = \frac{2K(t)}{3Nk_B} = \frac{1}{3Nk_B}\sum_{i=1}^N m_i|\vec v_i(t)|^2$$

The real thermodynamic temperature is its average: $T = \langle\mathcal{T}\rangle$.

Note: if the total momentum is held at zero, only $3N - 3$ velocity directions are free. Codes then use $3N - 3$ in place of $3N$.

## 2.3 The Maxwell–Boltzmann distribution

In the canonical ensemble, each velocity component (say $v_x$) follows a **Gaussian** (bell curve):

$$f(v_x) = \sqrt{\frac{m}{2\pi k_BT}}\;e^{-mv_x^2/2k_BT}$$

- Mean: 0. Moving left is as likely as moving right.
- Variance: $\sigma^2 = k_BT/m$. This comes from matching the exponent with a standard Gaussian, $e^{-x^2/2\sigma^2}$.

For all three components, multiply the three Gaussians together:

$$f(v_x,v_y,v_z) = \left(\frac{m}{2\pi k_BT}\right)^{3/2}e^{-m(v_x^2+v_y^2+v_z^2)/2k_BT}$$

Because it is a product, the three components are **independent**.

**Velocity vs speed.** The function above is for the velocity *vector*. For the *speed* $v = |\vec v|$, you count all vectors on a shell of radius $v$. That adds a factor $4\pi v^2$:

$$F(v) = 4\pi v^2\left(\frac{m}{2\pi k_BT}\right)^{3/2}e^{-mv^2/2k_BT}$$

The most likely speed is $\sqrt{2k_BT/m}$.

**Numbers for argon at 300 K** ($m = 6.63\times10^{-26}$ kg, $k_BT = 4.14\times10^{-21}$ J):

- $\sigma = \sqrt{k_BT/m} \approx 250$ m/s
- root-mean-square speed $= \sqrt{3}\,\sigma \approx 430$ m/s
- most likely speed $\approx 350$ m/s

---

# 3. Why temperature must fluctuate: the 2/(3N) result

**Claim.** In the canonical ensemble:

$$\frac{\text{Var}(\mathcal{T})}{\langle\mathcal{T}\rangle^2} = \frac{2}{3N}$$

So the relative size of the temperature wobbles is $\sqrt{2/(3N)}$. It is never zero for a finite system.

## 3.1 What variance means

Variance measures how much a quantity jumps around its average:

$$\text{Var}(X) = \langle X^2\rangle - \langle X\rangle^2$$

"Average of the square, minus square of the average."

*Example:* $X$ is 1 half the time and 3 half the time. Then $\langle X\rangle = 2$, $\langle X^2\rangle = 5$, and $\text{Var}(X) = 5 - 4 = 1$.

The **relative variance** is $\text{Var}(X)/\langle X\rangle^2$. It compares the jumps to the average.

## 3.2 Two facts about a Gaussian with mean 0

For a variable $x$ with mean 0 and variance $\sigma^2$:

- $\langle x^2\rangle = \sigma^2$ (this is just the definition of variance)
- $\langle x^4\rangle = 3\sigma^4$

**Where the 3 comes from (proof).** Let $a = 1/(2\sigma^2)$, so the Gaussian is $e^{-ax^2}$. The basic integral is

$$I(a) = \int_{-\infty}^{\infty}e^{-ax^2}dx = \sqrt{\pi}\,a^{-1/2}$$

Differentiating $e^{-ax^2}$ with respect to $a$ brings down $-x^2$. So:

- $\int x^2e^{-ax^2}dx = -\dfrac{dI}{da} = \tfrac12\sqrt\pi\,a^{-3/2}$
- $\int x^4e^{-ax^2}dx = \dfrac{d^2I}{da^2} = \tfrac34\sqrt\pi\,a^{-5/2}$

Divide each by $I(a)$:

- $\langle x^2\rangle = \dfrac{1}{2a} = \sigma^2$
- $\langle x^4\rangle = \dfrac{3}{4a^2} = 3\sigma^4$

This holds for **every** Gaussian with mean 0, because any such Gaussian is a stretched standard one ($x = \sigma z$, so $\langle x^4\rangle = \sigma^4\langle z^4\rangle = 3\sigma^4$). The general pattern is $\langle x^2\rangle = \sigma^2$, $\langle x^4\rangle = 3\sigma^4$, $\langle x^6\rangle = 15\sigma^6$, and so on. Odd moments are zero.

The 3 is a fingerprint of the Gaussian shape. A flat (uniform) distribution gives 1.8 instead, and a sharply peaked Laplace distribution gives 6.

## 3.3 One squared component

Take one velocity component $x$ (for example $v_x$ of one atom). Look at $x^2$:

- Mean: $\langle x^2\rangle = \sigma^2$
- Variance: $\text{Var}(x^2) = \langle x^4\rangle - \langle x^2\rangle^2 = 3\sigma^4 - \sigma^4 = 2\sigma^4$

## 3.4 Add up all 3N components

$\mathcal{T}$ is a constant times $S$, where

$$S = \sum_{i=1}^N\left(v_{x,i}^2 + v_{y,i}^2 + v_{z,i}^2\right)$$

(assuming equal masses). $S$ is a sum of $3N$ independent squared components.

**Step 1: the constant doesn't matter.** If $\mathcal{T} = cS$, then $\text{Var}(\mathcal{T}) = c^2\text{Var}(S)$ and $\langle\mathcal{T}\rangle^2 = c^2\langle S\rangle^2$. The $c^2$ cancels in the ratio.

**Step 2: means add, and variances add.** For independent terms:

- $\langle S\rangle = 3N\sigma^2$
- $\text{Var}(S) = 3N\times2\sigma^4 = 6N\sigma^4$

(Why variances add: $\text{Var}(A+B) = \text{Var}(A) + \text{Var}(B) + 2(\langle AB\rangle - \langle A\rangle\langle B\rangle)$. For independent $A$ and $B$, the last bracket is zero.)

**Step 3: divide.**

$$\frac{\text{Var}(S)}{\langle S\rangle^2} = \frac{6N\sigma^4}{9N^2\sigma^4} = \frac{2}{3N}$$

**In words:** one squared Gaussian component has relative variance 2. Averaging $3N$ independent ones divides that by $3N$.

## 3.5 A check by sampling

Two million random velocities (with $\sigma = 1$) gave: $\langle v_x^2\rangle = 0.9997$ (theory 1), $\langle v_x^4\rangle = 3.002$ (theory 3), $\langle v^2\rangle = 2.999$ (theory 3), $\langle v^4\rangle = 15.002$ (theory 15), and $\text{Var}(v^2) = 6.008$ (theory 6).

## 3.6 What it means in practice

| N | $\sqrt{2/(3N)}$ | Spread at 300 K |
|---|---|---|
| 100 | 8.2% | ± 24 K |
| 1,000 | 2.6% | ± 7.7 K |
| 10,000 | 0.8% | ± 2.4 K |
| $10^{23}$ | ~$10^{-11}$ | effectively 0 |

- A thermometer in a real beaker reads a steady value, because $N$ is huge.
- In a simulation of a few thousand atoms, the temperature column bouncing by a few kelvin is **correct physics, not a bug**.

These are the two **targets** for any thermostat:

1. velocities follow Maxwell–Boltzmann at $T_0$,
2. $\mathcal{T}$ fluctuates with relative size $\sqrt{2/(3N)}$.

---

# 4. Thermostat 1: velocity rescaling

## 4.1 The idea

Temperature is kinetic energy in disguise. So: if the system is too hot, slow every atom by the same factor. If it's too cold, speed every atom up.

## 4.2 The scaling factor

Multiply every velocity by $\lambda$ (lambda): $\vec v_i \to \lambda\vec v_i$. Kinetic energy depends on velocity squared, so

$$\mathcal{T}_{\text{new}} = \lambda^2\,\mathcal{T}_{\text{old}}$$

To hit the target exactly:

$$\lambda = \sqrt{\frac{T_0}{\mathcal{T}_{\text{old}}}}$$

## 4.3 The algorithm (every step)

1. Do one normal MD step.
2. Compute $\mathcal{T}$.
3. Compute $\lambda = \sqrt{T_0/\mathcal{T}}$.
4. Multiply every velocity by $\lambda$.

## 4.4 Toy example

Three atoms in 1D, with $m = k_B = 1$ (so $\mathcal{T} = \frac1N\sum v^2$). Velocities $(2, -1, 1)$:

- $\sum v^2 = 6$, so $\mathcal{T} = 2.0$
- Target $T_0 = 1.5$, so $\lambda = \sqrt{0.75} = 0.866$
- New velocities $(1.732, -0.866, 0.866)$, with $\sum v^2 = 4.5$, so $\mathcal{T} = 1.5$ ✓

Every speed drops by 13.4%, and the kinetic energy drops by 25%. Directions and ratios stay the same. Rescaling changes the **size** of the velocity distribution, not its **shape**.

## 4.5 Why it is wrong for production runs

After every step, $\mathcal{T}$ equals $T_0$ **exactly**. So $\text{Var}(\mathcal{T}) = 0$. But the canonical ensemble needs $2/(3N)$. Velocity rescaling produces the **isokinetic ensemble** (constant kinetic energy), not NVT.

- Averages come out right.
- Fluctuations are wrong. So anything computed from fluctuations, like heat capacity, is wrong.
- The sudden rescaling of all atoms also distorts the dynamics.

**Analogy:** a real bath is a busy market where your balance goes up and down. Rescaling is an accountant who resets your balance to exactly ₹10,000 every second.

**Good use:** fast equilibration, for example removing heat from bad initial contacts.

## 4.6 In LAMMPS

- `fix temp/rescale`: this crude method. Use only for equilibration.
- `fix temp/berendsen`: a gentler version. It still suppresses fluctuations.
- `fix temp/csvr` (Bussi): rescales to a kinetic energy drawn **at random** from the correct distribution. This version is canonical.

All three only change velocities, so they are used together with `fix nve`.

---

# 5. Thermostat 2: Andersen

Reference: H. C. Andersen, *J. Chem. Phys.* **72**, 2384 (1980).

## 5.1 The picture

Imagine your box of atoms surrounded by an invisible gas of "bath particles" at $T_0$. Now and then, a bath particle bumps into one of your atoms.

- **Between bumps:** atoms move by Newton's laws (normal MD).
- **At a bump:** the atom **forgets** its old velocity. It gets a fresh random velocity typical of $T_0$.

A hot atom usually comes out slower (energy goes to the bath). A cold atom usually comes out faster (energy comes from the bath). The exchange is **random**, and that randomness gives the right fluctuations.

**The bath particles are imaginary.** They are never simulated. A "bump" is just one action in the code: replace a velocity with a new Maxwell–Boltzmann draw. The real physics between atoms still comes only from the potential $U$.

## 5.2 The collision rate ν

- $\nu$ (nu) = the average number of bumps one atom gets per unit time. Units: 1/time.
- $1/\nu$ = the average time between bumps for one atom.
- Bumps are **uncorrelated**: a bump now doesn't make another bump more or less likely later.

## 5.3 Probability of a bump in one step

In one time step $\Delta t$:

$$P_{\text{bump}} = \nu\,\Delta t \qquad (\text{valid when } \nu\Delta t \ll 1)$$

Rate × time = expected number of bumps. When this is tiny, it equals the probability of one bump. (The exact formula is $1 - e^{-\nu\Delta t}$.)

**Important:** $\nu\Delta t$ is **not** the time step. It is a pure number, a **probability**.

*Numbers:* $\Delta t = 1$ fs and $\nu = 1$ ps⁻¹ $= 0.001$ fs⁻¹ give $\nu\Delta t = 0.001$. Each atom is bumped about once every 1000 steps. With 1000 atoms, about 1 atom per step gets a new velocity.

## 5.4 Two different random numbers

| | $X$ | $z$ |
|---|---|---|
| Distribution | **uniform** between 0 and 1 | **standard Gaussian** (mean 0, variance 1) |
| Job | decides **whether** to bump | decides the **new value** |

The number compared with $\nu\Delta t$ must be the **uniform** one. A uniform number lands below 0.002 exactly 0.2% of the time. A Gaussian number would land below 0.002 about half the time.

## 5.5 The new velocity

$$v_{\text{new}} = \sqrt{\frac{k_BT_0}{m}}\;z$$

Here $z$ is a **fresh** Gaussian draw. In reduced units ($k_B = m = 1$) this is just $\sqrt{T_0}\,z$. In real units the mass matters: lighter atoms get larger velocities.

## 5.6 Per atom, or per component?

**Textbook (Andersen's original):** one $X$ per atom. If $X < \nu\Delta t$, replace **all three** components with three fresh Gaussian draws $(z_x, z_y, z_z)$. An atom is either fully refreshed or untouched.

**ASE (`ase.md.andersen`):** one $X$ per **component**, so $3N$ uniform numbers per step. Each component that passes is replaced on its own. In one step, an atom can have 0, 1, 2 or 3 components replaced. If only $v_y$ passes, only $v_y$ changes; $v_x$ and $v_z$ keep their old values.

Both are valid, because in the canonical ensemble the three components are independent.

Watch out: the same number means different things. In ASE, `andersen_prob=0.002` is per component, so the chance that *some* component of an atom is bumped is about $3\times0.002 = 0.006$ per step.

## 5.7 The full algorithm (velocity Verlet + Andersen, textbook version)

**Set up:** choose $N$, the box, the potential $U$, masses, $T_0$, $\Delta t$, and $\nu$ (with $\nu\Delta t \ll 1$).

**Initialize:** positions (for example a lattice), velocities from Maxwell–Boltzmann at $T_0$, and the first forces.

**Each step:**

1. Half kick: $\vec v_i \leftarrow \vec v_i + \dfrac{\vec f_i}{m_i}\dfrac{\Delta t}{2}$
2. Drift: $\vec r_i \leftarrow \vec r_i + \vec v_i\Delta t$, then apply periodic boundaries.
3. Compute new forces.
4. Half kick again with the new forces.
5. **Andersen:** for each atom, draw $X_i$. If $X_i < \nu\Delta t$, set $\vec v_i = \sqrt{k_BT_0/m_i}\,(z_x, z_y, z_z)$.
6. Measure $\mathcal{T}$, $U$, and so on.

Forces depend only on positions, so they don't need recomputing after a bump.

**Analyse:** throw away the equilibration part, average the rest, and check that $\langle\mathcal{T}\rangle = T_0$ and $\text{std}(\mathcal{T})/\langle\mathcal{T}\rangle \approx \sqrt{2/(3N)}$. Use block averaging for error bars.

**Toy example** (5 argon atoms, 300 K, so $\sigma \approx 250$ m/s; $\nu\Delta t = 0.2$ to make bumps visible):

| Atom | $X$ | $X < 0.2$? | Action |
|---|---|---|---|
| 1 | 0.53 | No | keep |
| 2 | 0.11 | **Yes** | new velocity |
| 3 | 0.87 | No | keep |
| 4 | 0.34 | No | keep |
| 5 | 0.05 | **Yes** | new velocity |

For atom 2 with $z = (0.4, -1.2, 0.7)$: $\vec v_2 = 250\times(0.4, -1.2, 0.7) = (100, -300, 175)$ m/s.

## 5.8 Minimal Python (Lennard-Jones, reduced units)

```python
import numpy as np
T0, dt, nu = 1.5, 0.004, 1.0
nsteps, neq = 50000, 5000
rng = np.random.default_rng(1)

def fcc(nc, rho):
    a = (4/rho)**(1/3)
    basis = np.array([[0,0,0],[.5,.5,0],[.5,0,.5],[0,.5,.5]])
    cells = np.array([[i,j,k] for i in range(nc) for j in range(nc) for k in range(nc)])
    return ((cells[:,None,:] + basis[None]).reshape(-1,3))*a, a*nc

def forces(r, L, rc=2.5):
    d = r[:,None,:] - r[None,:,:]
    d -= L*np.round(d/L)                          # minimum image
    r2 = (d**2).sum(-1); np.fill_diagonal(r2, np.inf)
    inv2 = np.where(r2 < rc*rc, 1/r2, 0); inv6 = inv2**3
    return (((48*inv6**2 - 24*inv6)*inv2)[:,:,None]*d).sum(1)

r, L = fcc(3, 0.8); N = len(r)                     # 108 atoms
v = rng.normal(0, np.sqrt(T0), (N,3)); v -= v.mean(0)
f = forces(r, L); Ts = []
for step in range(nsteps):
    v += 0.5*dt*f                                  # half kick
    r += dt*v; r %= L                              # drift + PBC
    f = forces(r, L)                               # new forces
    v += 0.5*dt*f                                  # half kick
    hit = rng.random(N) < nu*dt                    # Andersen: who is bumped?
    v[hit] = rng.normal(0, np.sqrt(T0), (hit.sum(),3))
    T = (v**2).sum()/(3*N)
    if step >= neq: Ts.append(T)
Ts = np.array(Ts)
print(Ts.mean(), Ts.std()/Ts.mean(), np.sqrt(2/(3*N)))
```

Delete the two Andersen lines and you have plain NVE MD.

## 5.9 Why Andersen gives the canonical ensemble (proof)

The canonical distribution is $\rho_c \propto e^{-\beta H}$. It **factorizes**: each atom's momentum has its own Maxwell–Boltzmann factor, independent of everything else.

We show that each of the two moves leaves $\rho_c$ unchanged:

- **Newton steps** conserve $H$, and (by **Liouville's theorem**) move a cloud of states like an incompressible fluid. The density at each point after the step equals the density where that point came from. That point had the same $H$, so $e^{-\beta H}$ is unchanged.
- **A bump** throws away one atom's momentum and draws a new one from exactly its canonical distribution. In $\rho_c$ that momentum was already independent and Maxwell–Boltzmann. Replacing it with a fresh draw from the same distribution changes nothing. (Like swapping a random card for another random card from the same deck.)

Newton steps alone would stay on one energy surface forever. Bumps change the energy, so all energies can be reached. Together the process converges to $\rho_c$ from any start. Then the velocities are independent Maxwell–Boltzmann Gaussians, and Section 3 gives $\sqrt{2/(3N)}$. Note that $\nu$ does not appear: it controls **how fast** you get there, not **where**.

**Simple special case:** with no forces, velocities change only at bumps. After every atom is bumped once, all $3N$ components are independent Gaussians. That is exactly the input to Section 3.

**Simulation check** (108 LJ atoms, $T_0 = 1.5$; theory 0.0786):

| Thermostat | Steps | $\langle\mathcal{T}\rangle$ | std/mean |
|---|---|---|---|
| Andersen, $\nu = 0.5$ | 100,000 | 1.494 | 0.0798 |
| Andersen, $\nu = 5$ | 50,000 | 1.491 | 0.0773 |
| Velocity rescaling | 25,000 | 1.500 | 0.0000 |

A shorter $\nu = 0.5$ run first gave 0.069. With small $\nu$, consecutive samples are strongly correlated, so a short run has few truly independent samples. Run longer, and use block averaging.

## 5.10 The catch: dynamics are wrong

Each bump erases an atom's velocity memory at a rate you chose. So time-dependent properties depend on $\nu$:

- velocity autocorrelation functions decay too fast,
- transport coefficients (diffusion, viscosity) are distorted.

**Extreme example:** non-interacting atoms should fly forever (infinite diffusion). With Andersen bumps they random-walk, with

$$D = \frac{k_BT_0}{m\nu}$$

Double $\nu$ and $D$ halves. That's the thermostat's number, not the physics.

## 5.11 Choosing ν

**Rule 0:** $\nu\Delta t$ must be small, typically $10^{-4}$ to $10^{-2}$.

**Andersen's physical choice.** Match the bump rate to real heat conduction:

$$\nu = \frac{2a\,\kappa}{3\,k_B\,\rho^{1/3}N^{2/3}}$$

- $\kappa$ = thermal conductivity (W/(m·K))
- $\rho$ = number density (atoms/m³)
- $a$ = a number of order 1 that depends on the box shape

Units: $\kappa/(k_B\rho^{1/3})$ is $\frac{\text{J/(s·m·K)}}{\text{J/K}\cdot\text{1/m}} = $ 1/s ✓. In words, $\nu$ is about one over the time heat takes to cross the box. Bigger boxes need smaller $\nu$ (the $N^{-2/3}$).

*Liquid argon, 1000 atoms:* $\kappa \approx 0.12$ W/(m·K) and $\rho^{1/3}\approx 2.8\times10^9$ m⁻¹ give $\nu \approx 0.02$ ps⁻¹. With $\Delta t = 2$ fs, $\nu\Delta t \approx 4\times10^{-5}$. That's a very gentle thermostat.

**Practical choice.** Compare $1/\nu$ with how long an atom naturally remembers its velocity (about 0.1–1 ps in liquids):

| Goal | Typical $\nu$ |
|---|---|
| fast equilibration | 1–10 ps⁻¹ |
| static averages only | 0.1–1 ps⁻¹ |
| keep dynamics nearly natural | ≲ 0.01–0.1 ps⁻¹ |

**Checks:** static properties (RDF, average $U$) should not change with $\nu$. If a diffusion coefficient changes with $\nu$, the thermostat is contaminating it.

## 5.12 Andersen in software

**ASE (version 3.29):**

```python
dyn = Andersen(atoms, timestep=5*units.fs, temperature_K=300,
               andersen_prob=0.002, rng=np.random.default_rng(42))
```

- Per-component bumps (Section 5.6).
- The bump happens after the first half kick, before the drift.
- With `fixcm=True` (default), the centre-of-mass motion is removed.
- After each step you can inspect `dyn.andersen_chance` (the uniform numbers, shape (N, 3)) and `dyn.random_velocity` (the candidate Gaussian velocities). A component is replaced where `andersen_chance <= andersen_prob`.
- `andersen_prob` $=\nu\Delta t$. For 0.002 and 5 fs: $\nu = 0.4$ ps⁻¹ per component.
- `bulk("Cu", "fcc", a=3.61, cubic=True)` has only 4 atoms, so $\mathcal{T}$ fluctuates by $\sqrt{2/12}\approx 41\%$. Use `.repeat((4,4,4))` for 256 atoms (about 5%).

**LAMMPS:** has **no** built-in Andersen fix. Options:

- `fix langevin` (closest relative): every step, every atom gets a friction force $-\frac{m}{t_{\text{damp}}}v$ plus a random force. "Constant and gentle" instead of Andersen's "rare and violent". Also canonical, also distorts dynamics.
- "Massive Andersen": redraw all velocities every M steps with `velocity all create T seed dist gaussian` inside a loop. By default this also zeroes total momentum and rescales to exactly T, so it is close to, but not exactly, a true Maxwell–Boltzmann draw.
- Write a custom C++ fix.

---

# 6. The mechanics toolkit: Newton, Lagrange, Hamilton

Nosé–Hoover adds a made-up variable $s$ that is not a position in space. Newton's law can't tell us how it moves ("what is the force on $s$?"). We need a method that turns **energies** into **equations of motion** for **any** variable.

## 6.1 Newton

$$m\ddot x = f, \qquad f = -\frac{dU}{dx}$$

Force pushes **downhill** on the energy landscape. The minus sign matters: for $U = 3x^2$ at $x = 2$, the force is $-12$, pointing back toward $x = 0$.

In 3D: $\vec f_i = -\nabla_{\vec r_i}U$, where $\nabla$ is shorthand for the three partial derivatives $\partial/\partial x_i$, $\partial/\partial y_i$, $\partial/\partial z_i$.

## 6.2 Lagrange

**Lagrangian:** $\mathcal{L} = K - U$, a function of positions $q$ and velocities $\dot q$.

**Lagrange's equation**, one for each coordinate:

$$\frac{d}{dt}\left(\frac{\partial\mathcal{L}}{\partial\dot q}\right) = \frac{\partial\mathcal{L}}{\partial q}$$

**Rule:** when taking these partial derivatives, treat $q$ and $\dot q$ as independent.

*Check (spring, $m = 1$, $k = 2$, $U = x^2$):* $\mathcal{L} = \tfrac12\dot x^2 - x^2$. Left side: $\frac{d}{dt}(\dot x) = \ddot x$. Right side: $-2x$. So $\ddot x = -2x$, which is Newton's law.

**The advantage:** it works for any **generalized coordinates** $q$. For a pendulum (length $\ell$, angle $\theta$, gravity $g$): $\mathcal{L} = \tfrac12m\ell^2\dot\theta^2 + mg\ell\cos\theta$ gives $\ddot\theta = -(g/\ell)\sin\theta$ without ever finding the string tension.

## 6.3 Hamilton

**Generalized momentum (a definition):**

$$p \equiv \frac{\partial\mathcal{L}}{\partial\dot q}$$

For a normal particle this is $m\dot q$. It's called momentum because it matches the usual one, it obeys $\dot p = \partial\mathcal{L}/\partial q$ (a "Newton-like" law), and it is conserved when $\mathcal{L}$ doesn't depend on $q$.

**Hamiltonian (Legendre transform):**

$$H = \sum_k p_k\dot q_k - \mathcal{L}$$

then rewrite everything with $p$ instead of $\dot q$. There is **one** $p\dot q$ term for **every** coordinate. (For 2 atoms in 3D: 6 terms. For Nosé's system with 2 atoms: 7, because $s$ adds one.) For ordinary systems $\sum p\dot q = 2K$, so $H = 2K - (K - U) = K + U$, the total energy.

**Hamilton's equations:**

$$\dot q = +\frac{\partial H}{\partial p} \qquad\qquad \dot p = -\frac{\partial H}{\partial q}$$

The minus sign is on the **momentum** equation. It's the same minus as in "force = minus slope". For $H = p^2/2 + 4x$: $\dot x = p$ and $\dot p = -4$ (not $+4$).

**H is conserved:**

$$\frac{dH}{dt} = \frac{\partial H}{\partial q}\dot q + \frac{\partial H}{\partial p}\dot p = \frac{\partial H}{\partial q}\frac{\partial H}{\partial p} - \frac{\partial H}{\partial p}\frac{\partial H}{\partial q} = 0$$

## 6.4 Worked example: 2 particles in 3D

$m_1 = 1$, $m_2 = 2$, spring $U = |\vec r_1 - \vec r_2|^2$. Positions $(0,0,0)$ and $(1,1,0)$. Velocities $(1,0,2)$ and $(0,1,-1)$.

- $K = 2.5 + 2.0 = 4.5$, $U = 2$, $\mathcal{L} = 2.5$
- Momenta: $(1, 0, 2)$ and $(0, 2, -2)$
- $\sum p\dot q = 1 + 0 + 4 + 0 + 2 + 2 = 9 = 2K$
- $H = 9 - 2.5 = 6.5 = K + U$ ✓
- Forces: $-2(\vec r_1 - \vec r_2) = (2, 2, 0)$ on particle 1, and the opposite on particle 2.

## 6.5 The machine

| Step | Do | Formula |
|---|---|---|
| 1 | Lagrangian | $\mathcal{L} = K - U$ |
| 2 | momenta | $p = \partial\mathcal{L}/\partial\dot q$ |
| 3 | Hamiltonian | $H = \sum p\dot q - \mathcal{L}$ |
| 4 | equations | $\dot q = \partial H/\partial p$, $\dot p = -\partial H/\partial q$ |

Bonuses: $H$ is conserved (Section 6.3), and phase-space volume is conserved (Liouville's theorem).

*Practice on $s$ alone:* $\mathcal{L} = \tfrac32\dot s^2 - 2\ln s$ gives $p_s = 3\dot s$, $H = \frac{p_s^2}{6} + 2\ln s$, $\dot s = p_s/3$, and $\dot p_s = -2/s$. The potential $2\ln s$ rises with $s$, so it pushes $s$ toward smaller values.

**Phase space** is the space of all $(q, p)$ values. For $N$ atoms it has $6N$ dimensions. One point is a complete snapshot. NVE means "all points with $H = E$". NVT means "points weighted by $e^{-\beta H}$".

---

# 7. Thermostat 3: Nosé (the extended system)

References: S. Nosé, *J. Chem. Phys.* **81**, 511 (1984); S. Nosé, *Mol. Phys.* **52**, 255 (1984).

## 7.1 The idea: one extra variable plays the heat bath

Add **one** extra variable $s$.

- **Atoms + $s$:** a closed system. Total energy conserved. (Tea + room.)
- **Atoms alone:** not closed. They trade energy with $s$.

**Flywheel picture.** $s$ is a heavy flywheel geared to every atom. Atoms with too much energy spin it up (and slow down). When the atoms have too little, it hands energy back.

| Moment | Atoms | $s$ | Total |
|---|---|---|---|
| 1 | 90 | 10 | 100 |
| 2 | 84 | 16 | 100 |
| 3 | 93 | 7 | 100 |

$s$ must be able to (1) **connect** to the atoms, (2) **store** energy with some inertia, and (3) **know** the target temperature.

## 7.2 The extended Lagrangian

$$\mathcal{L} = \underbrace{\sum_{i=1}^{3N}\frac{m_is^2\dot q_i^2}{2}}_{\text{A: link}} - \underbrace{U}_{\text{B}} + \underbrace{\frac{Q}{2}\dot s^2}_{\text{C: inertia}} - \underbrace{\frac{L}{\beta}\ln s}_{\text{D: knows } T_0}$$

- $q_i$: the $3N$ atom coordinates
- $s$: no units, usually near 1
- $Q$: the "mass" of $s$ (you choose it)
- $\frac{L}{\beta} = L\,k_BT_0$, where $L$ is a constant number fixed later

| Term | Job |
|---|---|
| A | every atom velocity is scaled by $s$ (a "speed dial"). The **only** place atoms and $s$ meet. Remove it and there's no thermostat. |
| B | ordinary potential, unchanged |
| C | kinetic energy of $s$. Large $Q$ = slow, lazy thermostat. Small $Q$ = fast, jumpy one. |
| D | potential energy of $s$, $L\,k_BT_0\ln s$. Rises with $s$, so it pushes $s$ down. The only place $T_0$ enters. |

If $s = 1$ and $\dot s = 0$ forever, C and D vanish and A becomes ordinary kinetic energy. You get plain NVE MD.

*Number:* $m = 1$, $\dot q = 0.5$, $s = 2$ give term A $= \tfrac12\times1\times4\times0.25 = 0.5$ (instead of 0.125 at $s = 1$).

## 7.3 Momenta

Only term A contains $\dot q_i$. Treat $m_is^2/2$ as a constant:

$$p_i = \frac{\partial\mathcal{L}}{\partial\dot q_i} = m_is^2\dot q_i \qquad\Rightarrow\qquad \dot q_i = \frac{p_i}{m_is^2}$$

Only term C contains $\dot s$:

$$p_s = Q\dot s \qquad\Rightarrow\qquad \dot s = \frac{p_s}{Q}$$

Note: this $p_i$ is **not** the atom's ordinary momentum. It is a "virtual" momentum (Section 8).

## 7.4 The Nosé Hamiltonian

$$H = \sum_ip_i\dot q_i + p_s\dot s - \mathcal{L}$$

Rewrite each piece with momenta. For term A: $\frac{m_is^2}{2}\cdot\frac{p_i^2}{m_i^2s^4} = \frac{p_i^2}{2m_is^2}$. Each kinetic term gives "full minus half = half":

$$\boxed{H_{\text{Nosé}} = \sum_i\frac{p_i^2}{2m_is^2} + U + \frac{p_s^2}{2Q} + \frac{L}{\beta}\ln s}$$

Atom kinetic + atom potential + $s$ kinetic + $s$ potential. It is conserved.

*Number check:* $m = 1$, $s = 2$, $\dot q = 0.5$ (so $p = 2$), $U = 0.2$, $Q = 3$, $\dot s = 0.1$ (so $p_s = 0.3$), $L/\beta = 2$:
$H = 0.5 + 0.2 + 0.015 + 1.386 = 2.101$.

## 7.5 Nosé's equations of motion

Apply Hamilton's equations:

$$\begin{aligned}
(1)\quad\dot q_i &= \frac{\partial H}{\partial p_i} = \frac{p_i}{m_is^2}\\[2pt]
(2)\quad\dot s &= \frac{\partial H}{\partial p_s} = \frac{p_s}{Q}\\[2pt]
(3)\quad\dot p_i &= -\frac{\partial H}{\partial q_i} = -\frac{\partial U}{\partial q_i} = f_i\\[2pt]
(4)\quad\dot p_s &= -\frac{\partial H}{\partial s} = \frac1s\left[\sum_i\frac{p_i^2}{m_is^2} - \frac{L}{\beta}\right]
\end{aligned}$$

**How (4) comes out.** $s$ appears in two terms of $H$:

- $\frac{\partial}{\partial s}\left(\frac{p_i^2}{2m_is^2}\right) = \frac{p_i^2}{2m_i}(-2s^{-3}) = -\frac{p_i^2}{m_is^3}$
- $\frac{\partial}{\partial s}\left(\frac{L}{\beta}\ln s\right) = \frac{L}{\beta s}$

So $\frac{\partial H}{\partial s} = -\sum\frac{p_i^2}{m_is^3} + \frac{L}{\beta s}$. Hamilton's law puts a minus in front, and a minus in front of a bracket flips every sign inside: $-[-a + b] = a - b$. That gives (4). The **Lagrange** route ($\dot p_s = \partial\mathcal{L}/\partial s = \sum m_is\dot q_i^2 - \frac{L}{\beta s}$, then $\dot q_i = p_i/m_is^2$) gives the same result with no minus sign at all, which confirms it.

## 7.6 The feedback loop

The sum $\sum\frac{p_i^2}{m_is^2}$ is twice the atom kinetic energy, $2K$. So

$$\dot p_s = \frac1s\Big[2K - L\,k_BT_0\Big]$$

| Atoms | Bracket | $p_s$ | $s$ | Atom KE $\frac{p^2}{2ms^2}$ |
|---|---|---|---|---|
| too hot | + | rises | grows | shrinks → **cools** |
| too cold | − | falls | shrinks | grows → **heats** |
| at target | 0 | no push | coasts | — |

$s$ sits in the denominator of the kinetic energy. **$s$ down means hotter; $s$ up means cooler.** (With $p = 2$: $s = 2$ gives $2K = 1$; $s = 1$ gives $2K = 4$.)

When the bracket is zero there's no push on $s$, but $s$ can still be moving, like a ball rolling through the bottom of a valley. So it overshoots, and $\mathcal{T}$ swings past $T_0$ and back. This oscillation is part of how the natural fluctuations arise.

*Numbers* ($N = 108$, $L = 324$, $k_BT_0 = 1.5$, so $L\,k_BT_0 = 486$; $s = 1$):

| $2K$ | $\mathcal{T}$ | $\dot p_s$ |
|---|---|---|
| 648 | 2.0 | +162 (too hot) |
| 486 | 1.5 | 0 |
| 400 | 1.23 | −86 (too cold) |

## 7.7 Proof that the atoms are canonical (proof)

**Goal:** an atom state with energy $E_{\text{atoms}}$ has probability $\propto e^{-\beta E_{\text{atoms}}}$.

**Tool 1, ergodicity.** $H_{\text{Nosé}}$ is conserved. Assume the system visits every state with $H_{\text{Nosé}} = E$, equally often.

**Tool 2, the delta function.** $\delta(x)$ is a spike at 0 with area 1.
- $\int f(x)\,\delta(x-a)\,dx = f(a)$
- $\int f(x)\,\delta(g(x))\,dx = \dfrac{f(x_0)}{|g'(x_0)|}$, where $g(x_0) = 0$. A steeper $g$ crosses zero faster, so the spike is narrower.
- *Example:* $\int x^2\delta(2x-4)\,dx$: fires at $x_0 = 2$, slope 2, answer $4/2 = 2$.

**Tool 3, rescaling.** If $p = s\,p'$, each component gives $dp = s\,dp'$. With $3N$ components: $dp^{3N} = s^{3N}dp'^{3N}$ (like a cube whose volume grows as $s^3$ when each side grows by $s$).

**Why integrate over $s$ and $p_s$?** We want the probability of an atom state **whatever** $s$ and $p_s$ are. So we add up over the variables we don't watch, as with two dice: $P(\text{red} = 3) = \sum_{\text{blue}}\frac1{36} = \frac16$.

**Step 1, count allowed states:**

$$Z = \int dp^{3N}dr^{3N}dp_s\,ds\;\delta(H_{\text{Nosé}} - E)$$

**Step 2, switch to $p' = p/s$.** Then $\frac{p_i^2}{2m_is^2} = \frac{p_i'^2}{2m_i}$, so the atom energy is ordinary: $H' = \sum\frac{p_i'^2}{2m_i} + U$. And

$$Z = \int dp'^{3N}dr^{3N}dp_s\,ds\;s^{3N}\,\delta\!\Big(H' + \frac{p_s^2}{2Q} + \frac{L}{\beta}\ln s - E\Big)$$

**Step 3, the $s$ integral.** The spike fires at

$$s_0 = \exp\!\Big[\frac{\beta}{L}\Big(E - H' - \frac{p_s^2}{2Q}\Big)\Big]$$

(whatever energy the atoms and $p_s$ don't use, $s$ must soak up). The slope there is $L/(\beta s_0)$. So

$$\int ds\;s^{3N}\delta(\cdots) = \frac{s_0^{3N}}{L/(\beta s_0)} = \frac{\beta}{L}s_0^{3N+1}$$

The **+1** comes from dividing by the slope, which has $1/s_0$ in it.

**Step 4, split.** $s_0^{3N+1} = \exp\!\Big[\frac{(3N+1)\beta}{L}\big(E - \frac{p_s^2}{2Q}\big)\Big]\times\exp\!\Big[-\frac{3N+1}{L}\beta H'\Big]$. The first factor has no atom variables. After the $p_s$ integral it is a constant $C$.

**Step 5, choose $L = 3N+1$:**

$$Z = C\int dp'^{3N}dr^{3N}\,e^{-\beta H'}$$

That is the canonical partition function. ✓

**Seeing it with numbers.** Take $3N+1 = L = 4$, $\beta = 1$, $E = 10$, $p_s = 0$. Then $\ln s_0 = (10 - H')/4$ and the weight is $s_0^4 = e^{10-H'}$:

| $H'$ | weight |
|---|---|
| 1 | $e^9$ |
| 2 | $e^8$ |
| 3 | $e^7$ |

Each extra unit of atom energy multiplies the weight by $e^{-1}$. That's the Boltzmann factor.

**In plain words:** if the atoms take more energy, $s$ must be smaller. Fewer states fit, and because $s$ entered through $\ln s$, "fewer" becomes "exponentially fewer". That's why Nosé chose $\ln s$.

If $L$ were chosen wrongly, say $L = 2(3N+1)$, the weight would be $e^{-\beta H'/2}$: the atoms would sit at $2T_0$.

**Ergodicity caveat.** The proof assumes every state with $H_{\text{Nosé}} = E$ is visited. This is fine for big, messy systems like liquids. It fails for small or very regular systems, a single harmonic oscillator being the classic case. This is why Nosé–Hoover **chains** were invented.

---

# 8. From Nosé to Nosé–Hoover (real variables)

Reference: W. G. Hoover, *Phys. Rev. A* **31**, 1695 (1985).

## 8.0 The goal of this section: a translation

Nosé's equations (Section 7.5) are correct, but they are written in **Nosé's own variables**:

1. **The momentum is virtual.** $p_i$ is not mass × velocity.
2. **The clock is virtual.** One Nosé time step equals a real time of $\Delta t/s$, and $s$ keeps changing. With a 1 fs Nosé step and $s$ wobbling between 0.9 and 1.1, the real steps wobble between 1.11 fs and 0.91 fs. Snapshots end up unevenly spaced in real time.

So we **translate** Nosé's equations into ordinary variables: real positions, real velocities, and real time with a fixed step. The result looks like Newton's law **plus a small extra piece**. Velocity Verlet already does Newton. We only add code for the extra piece.

**The map: what connects to what**

| Nosé's equation | Translated (Nosé–Hoover) | Who handles it in code |
|---|---|---|
| (1) $\dot q_i = \dfrac{p_i}{m_is^2}$ | $\dfrac{dr_i}{dt} = v_i$ | velocity Verlet (drift) |
| (2) $\dot s = \dfrac{p_s}{Q}$ | $\dfrac{d\xi}{dt} = v_\xi$ | thermostat: `xi += vxi*dt/2` |
| (3) $\dot p_i = f_i$ | $\dfrac{dv_i}{dt} = \dfrac{f_i}{m_i} \boxed{- v_\xi v_i}$ | Verlet does $f/m$; thermostat does the box: `v *= exp(-vxi*dt/2)` |
| (4) $\dot p_s = \dfrac1s\Big[\sum\dfrac{p_i^2}{m_is^2} - Lk_BT_0\Big]$ | $\dfrac{dv_\xi}{dt} = G$ | thermostat: `vxi += G*dt/4` |

Plain MD has only $\frac{dr}{dt} = v$ and $\frac{dv}{dt} = \frac fm$. The translation adds just three things: the friction term, an equation for $\xi$, and an equation for $v_\xi$.

**The translation in steps** (each step is one subsection below, and Section 8.6 repeats them slowly with numbers):

| Step | Job |
|---|---|
| 1 | swap the virtual momentum for the real one, $p'_i = p_i/s$ |
| 2 | swap the virtual clock for the real one, $dt' = dt/s$ |
| 3 | learn the clock rule $\frac{d}{dt'} = s\frac{d}{dt}$ |
| 4 | rename the thermostat: $\xi = \ln s$, $v_\xi = p_s/Q$ |
| 5 | translate equation (3), which gives the friction term |
| 6 | translate equation (4), which gives $G$ |
| 7 | turn the result into code (Section 10) |

## 8.1 The puzzle: Nosé's variables are "virtual"

The proof showed that the canonical weight appears for $p' = p/s$, not for $p$. So $p'$ is the atom's **real** momentum, and its real velocity should be $p'/m = p/(ms)$.

But Nosé's equation (1) says $\dot q = p/(ms^2)$. There's an extra $1/s$.

**The fix: Nosé's time is stretched.** Let $t$ be Nosé's time ("virtual time") and $t'$ be real time, related by

$$dt' = \frac{dt}{s}$$

Check: the real velocity is $\frac{dq}{dt'} = \frac{dq}{dt}\cdot\frac{dt}{dt'} = \frac{p}{ms^2}\cdot s = \frac{p}{ms} = \frac{p'}{m}$ ✓

| Virtual | Real |
|---|---|
| $p_i$ | $p_i' = p_i/s$ |
| $q_i$ | $r_i' = q_i$ (positions are the same) |
| $s$ | $s' = s$ |
| $p_s$ | $p_s' = p_s/s$ |
| $dt$ | $dt' = dt/s$ |

**Why this matters in practice:** equal steps in virtual time are **unequal** steps in real time, because $s$ keeps changing. That's awkward for MD and for computing time-dependent properties. Hoover rewrote everything in real time.

## 8.2 Real-time averages, and why L becomes 3N (proof)

A virtual time interval $dt$ equals a real interval $dt' = dt/s$. So a **real-time** average is

$$\langle A\rangle_{\text{real}} = \frac{\int A\,dt'}{\int dt'} = \frac{\int A\,\frac1s\,dt}{\int\frac1s\,dt} = \frac{\langle A/s\rangle_{\text{virtual}}}{\langle 1/s\rangle_{\text{virtual}}}$$

Virtual-time averages are the "equally often" averages of Section 7.7. The only change is an extra $1/s$ inside the $s$ integral:

$$\int ds\;s^{3N}\cdot\frac1s\cdot\delta(\cdots) = \frac{s_0^{3N-1}}{L/(\beta s_0)} = \frac{\beta}{L}s_0^{3N}$$

So the atom part becomes $\exp\!\big[-\frac{3N}{L}\beta H'\big]$. The same factor appears in the numerator and denominator, so constants cancel. To get $e^{-\beta H'}$:

$$\boxed{L = 3N \quad\text{(real-time sampling)}}$$

| How you average | Correct $L$ |
|---|---|
| over Nosé's virtual time | $3N + 1$ |
| over real time (what MD codes do) | $3N$ |

In practice: Nosé–Hoover keeps the total momentum fixed (the friction scales all velocities equally). If it starts at zero, only $3N - 3$ directions are free, so codes use $L = 3N - 3$. In general, $L$ = the number of degrees of freedom that actually fluctuate.

## 8.3 Converting the equations to real time

Rule: $\dfrac{d}{dt'} = s\,\dfrac{d}{dt}$.

**(a) Positions.**

$$\frac{dr_i}{dt'} = s\cdot\frac{p_i}{m_is^2} = \frac{p_i'}{m_i}$$

**(b) Momenta.**

$$\frac{dp_i'}{dt'} = s\,\frac{d}{dt}\Big(\frac{p_i}{s}\Big) = s\left[\frac{\dot p_i}{s} - \frac{p_i\dot s}{s^2}\right] = \dot p_i - \frac{p_i}{s}\dot s = f_i - p_i'\,\dot s$$

Using $\dot s = p_s/Q$ and $p_s = s\,p_s'$:

$$\frac{dp_i'}{dt'} = f_i - \frac{s\,p_s'}{Q}\,p_i'$$

**(c) The thermostat variable.**

$$\frac{d\ln s}{dt'} = \frac1s\frac{ds}{dt'} = \frac1s\cdot s\,\dot s = \dot s = \frac{p_s}{Q} = \frac{s\,p_s'}{Q}$$

**(d) The thermostat's rate of change.** The combination $\frac{s\,p_s'}{Q} = \frac{p_s}{Q}$ keeps appearing, so follow it directly:

$$\frac{d}{dt'}\Big(\frac{p_s}{Q}\Big) = \frac{s}{Q}\,\dot p_s = \frac{s}{Q}\cdot\frac1s\left[\sum\frac{p_i^2}{m_is^2} - \frac{L}{\beta}\right] = \frac1Q\left[\sum\frac{p_i'^2}{m_i} - \frac{L}{\beta}\right]$$

(using $\frac{p_i^2}{s^2} = p_i'^2$).

## 8.4 Hoover's variables, and the final equations

Define two new thermostat variables:

- $\xi = \ln s$ (the thermostat "position", no units)
- $v_\xi = \dfrac{d\xi}{dt'} = \dfrac{p_s}{Q}$ (the thermostat "velocity", units 1/time)

Write $\vec v_i = \vec p_i'/m_i$ for the real velocity, and drop all the primes. The **Nosé–Hoover equations**:

$$\boxed{\begin{aligned}
\frac{d\vec r_i}{dt} &= \vec v_i\\[2pt]
\frac{d\vec v_i}{dt} &= \frac{\vec f_i}{m_i} - v_\xi\,\vec v_i\\[2pt]
\frac{d\xi}{dt} &= v_\xi\\[2pt]
\frac{dv_\xi}{dt} &= \frac1Q\Big[\sum_im_i|\vec v_i|^2 - L\,k_BT_0\Big]
\end{aligned}}$$

**Reading them:**

- Atoms obey Newton's law **plus a friction term** $-v_\xi\vec v_i$.
- $v_\xi > 0$ acts as a **brake**. $v_\xi < 0$ acts as an **accelerator**.
- $v_\xi$ is not set directly. It changes according to $\sum m v^2 - Lk_BT_0 = 2K - Lk_BT_0$, which is $Lk_B(\mathcal{T} - T_0)$. It responds to the **accumulated** temperature error, like a hand slowly turning a shower tap. So it overshoots, and $\mathcal{T}$ oscillates around $T_0$.

*One step by hand* ($N = 108$, $L = 324$, $T_0 = 1.5$, $Q = 10$, $\Delta t = 0.004$, current $\mathcal{T} = 2.0$):
$2K = 648$, $Lk_BT_0 = 486$, so $dv_\xi/dt = 16.2$, and $v_\xi$ rises by 0.065 in one step. If $v_\xi = 1$, the friction multiplies every velocity by $e^{-0.004} = 0.996$, removing about 0.8% of the kinetic energy per step.

## 8.5 The conserved quantity

Write $H_{\text{Nosé}}$ in the new variables:

- $\sum\frac{p_i^2}{2m_is^2} = \sum\frac{p_i'^2}{2m_i} = \tfrac12\sum m_i|\vec v_i|^2$
- $\frac{p_s^2}{2Q} = \tfrac12Q\Big(\frac{p_s}{Q}\Big)^2 = \tfrac12Qv_\xi^2$
- $\frac{L}{\beta}\ln s = L\,k_BT_0\,\xi$

$$\boxed{H_{\text{NH}} = \tfrac12\sum_im_i|\vec v_i|^2 + U + \tfrac12Qv_\xi^2 + L\,k_BT_0\,\xi}$$

**Direct check that it's constant.** Take the time derivative of each part, using the equations above:

- $\frac{d}{dt}\big(\tfrac12\sum mv^2\big) = \sum\vec v\cdot\vec f - v_\xi\sum mv^2$
- $\frac{dU}{dt} = -\sum\vec f\cdot\vec v$
- $\frac{d}{dt}\big(\tfrac12Qv_\xi^2\big) = v_\xi\big(\sum mv^2 - Lk_BT_0\big)$
- $\frac{d}{dt}\big(Lk_BT_0\xi\big) = Lk_BT_0\,v_\xi$

Add them: everything cancels, giving 0 ✓

**Notes:**

- $K + U$ alone is **not** conserved. The thermostat adds and removes energy. Only the full $H_{\text{NH}}$ is.
- $H_{\text{NH}}$ is **not a Hamiltonian**. You cannot get the real-variable equations from it with Hamilton's equations (the time stretching spoils that). It's just a conserved number.
- Its main use is **debugging**. If it drifts steadily, your time step is too big or there's a bug.

## 8.6 The same translation, slowly, with numbers

**Step 1: the real momentum.** Nosé's atom kinetic energy is $\frac{p_i^2}{2m_is^2} = \frac{(p_i/s)^2}{2m_i}$. That's the ordinary kinetic energy with $p_i/s$ as the momentum. The proof (Section 7.7) also gave the Boltzmann factor for $p_i/s$. So the real momentum is $p'_i = p_i/s$, and the real velocity is $v_i = p'_i/m_i$.

*Numbers:* $m = 1$, $s = 2$, $p = 2$. Then $p' = 1$, $v = 1$, and the kinetic energy is $\frac{1^2}{2} = 0.5$. Nosé's form gives $\frac{4}{2\times1\times4} = 0.5$ ✓

**Step 2: two clocks.** With the same numbers, Nosé's equation (1) says the atom moves at $\dot q = \frac{p}{ms^2} = 0.5$. But the real velocity is 1. Same atom, same distance, so the **time** must differ. Speed = distance ÷ time. Nosé's clock ticks $s$ times for every real tick:

$$dt' = \frac{dt}{s}$$

*Analogy:* a runner covers 10 m. A stopwatch that runs twice as fast reads 4 s (speed 2.5 m/s). A correct one reads 2 s (speed 5 m/s).

| | Rule | With $s = 1.25$ |
|---|---|---|
| time | real = virtual ÷ $s$ | 1 fs → 0.8 fs |
| speed (any rate) | real = virtual × $s$ | 0.4 → 0.5 |

**Step 3: the clock rule.** If a quantity $A$ changes by $dA$ in one virtual tick $dt$, that tick lasts $dt/s$ in real time. So

$$\frac{dA}{dt'} = s\,\frac{dA}{dt}$$

*Numbers:* $s = 2$, and $A$ grows by 0.3 in one virtual tick of length 1. The tick is 0.5 real units long, so the real rate is $0.3/0.5 = 0.6 = 2\times0.3$ ✓

*First use, equation (1):* $\frac{dq_i}{dt'} = s\cdot\frac{p_i}{m_is^2} = \frac{p_i/s}{m_i} = v_i$. That's ordinary $\frac{dr}{dt} = v$, the drift in velocity Verlet.

**Step 4: ξ and v_ξ.** The clock rule on equation (2) gives $\frac{ds}{dt'} = s\frac{p_s}{Q}$, which is messy. Hoover used $\xi = \ln s$ instead:

$$\frac{d\xi}{dt'} = \frac1s\frac{ds}{dt'} = \frac1s\cdot s\frac{p_s}{Q} = \frac{p_s}{Q} \equiv v_\xi$$

*Numbers:* $s = 2$ and $\dot s = 0.3$. Then $v_\xi = 0.3$. The long way: $\frac{ds}{dt'} = 0.6$, so $\frac{d\xi}{dt'} = 0.6/2 = 0.3$ ✓. With $p_s = 2$ and $Q = 10$, $v_\xi = 0.2$.

**Step 5: the friction term.** The real momentum $p_i/s$ is a fraction. It changes if the top changes **or** the bottom changes (quotient rule):

$$\frac{d}{dt}\Big(\frac{p_i}{s}\Big) = \frac{\dot p_i}{s} - \frac{p_i\dot s}{s^2}$$

*Number check:* $p = 2$, $s = 2$, $\dot p = 0.5$, $\dot s = 0.3$. Over 0.01: $p/s$ goes from 1 to $2.005/2.003 = 1.00100$, a rate of 0.100. Formula: $0.25 - 0.15 = 0.100$ ✓

Multiply by $s$ (clock rule), then substitute $\dot p_i = f_i$, $p_i/s = p'_i$, and $\dot s = v_\xi$:

$$\frac{dp'_i}{dt'} = \dot p_i - \frac{p_i}{s}\dot s = f_i - v_\xi\,p'_i \quad\Rightarrow\quad \frac{dv_i}{dt} = \frac{f_i}{m_i} - v_\xi\,v_i$$

The friction comes from "the bottom $s$ changes". When $s$ grows, the same virtual momentum means a smaller real one, so the atoms slow down with no force at all. That's the bath taking energy.

*Number:* $v = 2$, $f/m = 0.5$, $v_\xi = 0.1$ give $\frac{dv}{dt} = 0.5 - 0.2 = +0.3$. The force wins, so the atom speeds up.

**Step 6: G.** Clock rule on $v_\xi = p_s/Q$ ($Q$ is a constant), then equation (4):

$$\frac{dv_\xi}{dt'} = \frac sQ\dot p_s = \frac sQ\cdot\frac1s\Big[\sum\frac{p_i^2}{m_is^2} - Lk_BT_0\Big] = \frac1Q\Big[\sum m_iv_i^2 - Lk_BT_0\Big] \equiv G$$

using $\frac{p_i^2}{m_is^2} = \frac{(p_i/s)^2}{m_i} = m_iv_i^2$ (check: $m = 1$, $s = 2$, $p = 2$ gives 1 on both sides).

$G$ is the thermostat's **acceleration**, a temperature sensor: $G = \frac{Lk_B}{Q}(\mathcal{T} - T_0)$.

*Numbers* ($L = 321$, $T_0 = 1.5$, $Q = 10$, $m = 1$):

| $\sum v^2$ | $G$ | meaning |
|---|---|---|
| 648 | $(648 - 481.5)/10 = +16.65$ | too hot: $v_\xi$ rises, brake |
| 400 | $(400 - 481.5)/10 = -8.15$ | too cold: $v_\xi$ falls, accelerator |

**The feedback chain:** $\mathcal{T}$ sets $G$ → $G$ changes $v_\xi$ → $v_\xi$ changes the velocities → velocities change $\mathcal{T}$. $G$ changes the **rate** of $v_\xi$, so $v_\xi$ is still non-zero when $\mathcal{T}$ reaches $T_0$. It overshoots, which is why the temperature oscillates.

---

# 9. Units in Nosé–Hoover: checking that everything is consistent

Every term that is added to another must have the same units. Here is the full check, in SI units.

## 9.1 Units of each quantity

| Quantity | Units | Why |
|---|---|---|
| $s$ | none | it scales velocities: $s\dot q$ must be a velocity |
| $\ln s$, $\xi$ | none | log of a pure number |
| $L$ | none | a count of degrees of freedom |
| $k_BT_0$, $L/\beta$ | J | thermal energy |
| $\dot s$ | 1/s | rate of change of a pure number |
| $Q$ | **J·s²** | so that $\tfrac12Q\dot s^2$ is an energy |
| $p_i = m_is^2\dot q_i$ | kg·m/s | $s^2$ adds no units |
| $p_s = Q\dot s$ | J·s | (J·s²)(1/s) |
| $v_\xi = p_s/Q$ | 1/s | (J·s)/(J·s²) |
| $dt' = dt/s$ | s | $s$ adds no units |

$Q$ is called a "mass" only because it plays the role of $m$ in $\tfrac12mv^2$. It is **not** in kilograms.

## 9.2 The extended Lagrangian and Hamiltonian

| Term | Units | Result |
|---|---|---|
| $\tfrac12m_is^2\dot q_i^2$ | kg·(m/s)² | J ✓ |
| $U$ | J | J ✓ |
| $\tfrac12Q\dot s^2$ | J·s²·(1/s)² | J ✓ |
| $\frac{L}{\beta}\ln s$ | J × (none) | J ✓ |
| $\frac{p_i^2}{2m_is^2}$ | (kg·m/s)²/kg | J ✓ |
| $\frac{p_s^2}{2Q}$ | (J·s)²/(J·s²) | J ✓ |

## 9.3 The Nosé–Hoover equations

| Equation | Left side | Right side |
|---|---|---|
| $\frac{d\vec v}{dt} = \frac{\vec f}{m} - v_\xi\vec v$ | m/s² | N/kg = m/s² ✓ and (1/s)(m/s) = m/s² ✓ |
| $\frac{d\xi}{dt} = v_\xi$ | 1/s | 1/s ✓ |
| $\frac{dv_\xi}{dt} = \frac{\sum mv^2 - Lk_BT_0}{Q}$ | 1/s² | J/(J·s²) = 1/s² ✓ |
| velocity scaling $e^{-v_\xi\Delta t/2}$ | — | exponent (1/s)(s) = no units ✓ |

## 9.4 The conserved quantity

| Term | Units |
|---|---|
| $\tfrac12\sum mv^2$ | J ✓ |
| $U$ | J ✓ |
| $\tfrac12Qv_\xi^2$ | J·s²·(1/s)² = J ✓ |
| $Lk_BT_0\,\xi$ | J × (none) = J ✓ |

## 9.5 A useful way to think about Q

Since $Q$ has units J·s², write it as an energy times a time squared:

$$Q = L\,k_BT_0\,\tau^2$$

where $\tau$ is a time you choose: roughly how fast the thermostat responds. The oscillation period of the temperature is then about

$$\tau_{\text{NH}} \approx 2\pi\sqrt{\frac{Q}{2Lk_BT_0}} = \frac{2\pi}{\sqrt2}\,\tau \approx 4.4\,\tau$$

Units: $\sqrt{\text{J·s}^2/\text{J}} = $ s ✓

## 9.6 Worked example in LAMMPS "metal" units

Metal units: energy in eV, time in ps, mass in g/mol, velocity in Å/ps, $k_B = 8.617\times10^{-5}$ eV/K.

1000 atoms at 300 K, $L \approx 3000$:

- $k_BT_0 = 8.617\times10^{-5}\times300 = 0.02585$ eV
- $Lk_BT_0 = 3000\times0.02585 = 77.6$ eV
- Choose $\tau = 0.1$ ps: $Q = 77.6\times0.01 = 0.776$ eV·ps²
- If the atoms are 1% too hot, $\sum mv^2 - Lk_BT_0 = 0.776$ eV, so $\frac{dv_\xi}{dt} = \frac{0.776\text{ eV}}{0.776\text{ eV·ps}^2} = 1$ ps⁻²
- Over one 1 fs step (0.001 ps), $v_\xi$ grows by 0.001 ps⁻¹.

**A common unit trap.** In metal units, $m\,v^2$ comes out in (g/mol)·(Å/ps)², not eV. You must convert:

$$1\ \text{(g/mol)·(Å/ps)}^2 = 1.0364\times10^{-4}\ \text{eV}$$

(LAMMPS calls this factor `mvv2e`.) Going the other way, $\sqrt{k_BT/m}$ needs $1\ \text{eV/(g/mol)} = 9648.5\ \text{(Å/ps)}^2$. For copper at 300 K: $\sqrt{0.02585/63.55\times9648.5} = 1.98$ Å/ps $= 0.00198$ Å/fs.

In LJ reduced units ($m = k_B = \varepsilon = \sigma_{LJ} = 1$) these factors are all 1, which is why the example codes look so simple.

---

# 10. Putting Nosé–Hoover into velocity Verlet

## 10.1 Why velocity Verlet uses half kicks

**The problem.** In one step we must move the atom and update its velocity. But the force **changes during the step**, because the atom moves. At the start it is $f_{\text{old}}$. At the end it is $f_{\text{new}}$. Which one should update the velocity?

**Naive (Euler):** use only the old force, $v_{\text{new}} = v + \frac{f_{\text{old}}}{m}\Delta t$. Errors pile up.

**Fair (velocity Verlet):** use the average of old and new:

$$v_{\text{new}} = v + \frac12\,\frac{f_{\text{old}} + f_{\text{new}}}{m}\,\Delta t \qquad x_{\text{new}} = x + v\,\Delta t + \frac12\,\frac{f_{\text{old}}}{m}\,\Delta t^2$$

(Units check: $\frac fm$ is an acceleration. Acceleration × Δt² is a distance, and acceleration × Δt is a velocity.)

**Does it matter?** A spring ($m = k = 1$, $\Delta t = 0.1$, start $x = 1$, $v = 0$). The energy should stay at 0.5 forever:

| Steps | Euler | Velocity Verlet |
|---|---|---|
| 10 | 0.552 | 0.499 |
| 50 | 0.822 | 0.499 |
| 100 | **1.352** | **0.500** |

Euler's energy keeps growing. Velocity Verlet stays correct.

**Splitting the average into two half kicks.** The average is $\tfrac12 f_{\text{old}} + \tfrac12 f_{\text{new}}$. So give the velocity half of each push, at different moments:

| Step | Name | Formula | Meaning |
|---|---|---|---|
| 1 | half kick | $v \leftarrow v + \dfrac{f_{\text{old}}}{m}\dfrac{\Delta t}{2}$ | half the old push, **before** moving |
| 2 | drift | $x \leftarrow x + v\,\Delta t$ | move with the half-updated velocity |
| 3 | new force | $f_{\text{new}} = -\partial U/\partial x$ | only known after moving |
| 4 | half kick | $v \leftarrow v + \dfrac{f_{\text{new}}}{m}\dfrac{\Delta t}{2}$ | half the new push, **after** moving |

**It's the same as the two formulas.** After step 1, $v_{\text{half}} = v + \frac{f_{\text{old}}}{m}\frac{\Delta t}{2}$. Step 2 gives $x + v_{\text{half}}\Delta t = x + v\Delta t + \frac12\frac{f_{\text{old}}}{m}\Delta t^2$ ✓. Steps 1 and 4 together add $\frac{f_{\text{old}} + f_{\text{new}}}{2m}\Delta t$ ✓.

*Numbers* (spring, $x = 1$, $v = 0$, $\Delta t = 0.1$): half kick $v = -0.05$; drift $x = 0.995$; new force $f = -0.995$; half kick $v = -0.09975$. The two formulas give $x = 1 + 0 + \frac12(-1)(0.01) = 0.995$ ✓ and $v = \frac12(-1 - 0.995)(0.1) = -0.09975$ ✓.

## 10.2 Where Nosé–Hoover goes: the sandwich

The thermostat changes **only velocities** (plus its own $\xi$ and $v_\xi$). It never moves atoms and never needs new forces. We use the same "fair splitting" idea as the half kicks, one level up: half the thermostat **before** the Newton step and half **after**.

```
 ┌───────────────────────────┐
 │ thermostat  (Δt/2)        │  ← friction on v, update ξ, v_ξ
 ├───────────────────────────┤
 │   half kick   (old f)     │
 │   drift                   │  ← ordinary velocity Verlet
 │   new force               │
 │   half kick   (new f)     │
 ├───────────────────────────┤
 │ thermostat  (Δt/2)        │  ← friction on v, update ξ, v_ξ
 └───────────────────────────┘
```

**In the two-formula form of velocity Verlet:**

1. thermostat half-step on $v$; call the result $v^*$
2. $x_{\text{new}} = x + v^*\Delta t + \frac12\frac{f_{\text{old}}}{m}\Delta t^2$
3. compute $f_{\text{new}}$
4. $v_{\text{new}} = v^* + \frac12\frac{f_{\text{old}} + f_{\text{new}}}{m}\Delta t$
5. thermostat half-step on $v_{\text{new}}$

The Verlet formulas don't change. They just start from the thermostatted velocity.

## 10.3 The full step, line by line

**Before the first step (once):** set $r_i$, $v_i$ (Maxwell–Boltzmann), $\xi = 0$, $v_\xi = 0$; choose $T_0$, $Q$, $L$; compute $U$ and $f_i(0)$.

**One full time step, from $t$ to $t + \Delta t$:**

```
┌──────────────────────────────────────────────────────────────┐
│ THERMOSTAT HALF-STEP (Δt/2)                                  │
├──────────────────────────────────────────────────────────────┤
│ 1. G   = ( Σ mᵢvᵢ² − L k_B T₀ ) / Q                          │
│ 2. v_ξ = v_ξ + G · Δt/4                                      │
│ 3. ξ   = ξ + v_ξ · Δt/2                                      │
│ 4. vᵢ  = vᵢ · exp(−v_ξ · Δt/2)          (every atom)         │
│ 5. G   = ( Σ mᵢvᵢ² − L k_B T₀ ) / Q     (with new vᵢ)        │
│ 6. v_ξ = v_ξ + G · Δt/4                                      │
├──────────────────────────────────────────────────────────────┤
│ VELOCITY VERLET (Δt)                                         │
├──────────────────────────────────────────────────────────────┤
│ 7.  vᵢ = vᵢ + (fᵢ(t)/mᵢ) · Δt/2         half kick, old force │
│ 8.  rᵢ = rᵢ + vᵢ · Δt                   drift                │
│ 9.  apply periodic boundaries to rᵢ                          │
│ 10. U  = U(r(t+Δt))                     new potential energy │
│ 11. fᵢ(t+Δt) = −∂U/∂rᵢ                  new force            │
│ 12. vᵢ = vᵢ + (fᵢ(t+Δt)/mᵢ) · Δt/2      half kick, new force │
├──────────────────────────────────────────────────────────────┤
│ THERMOSTAT HALF-STEP (Δt/2)                                  │
├──────────────────────────────────────────────────────────────┤
│ 13. G   = ( Σ mᵢvᵢ² − L k_B T₀ ) / Q                         │
│ 14. v_ξ = v_ξ + G · Δt/4                                     │
│ 15. ξ   = ξ + v_ξ · Δt/2                                     │
│ 16. vᵢ  = vᵢ · exp(−v_ξ · Δt/2)         (every atom)         │
│ 17. G   = ( Σ mᵢvᵢ² − L k_B T₀ ) / Q    (with new vᵢ)        │
│ 18. v_ξ = v_ξ + G · Δt/4                                     │
├──────────────────────────────────────────────────────────────┤
│ MEASURE                                                      │
├──────────────────────────────────────────────────────────────┤
│ 19. K    = ½ Σ mᵢvᵢ²                                         │
│ 20. 𝒯    = 2K / (L k_B)                                      │
│ 21. H_NH = K + U + ½ Q v_ξ² + L k_B T₀ ξ   (should stay flat)│
└──────────────────────────────────────────────────────────────┘
                     ↓  go back to step 1
```

**What each step changes:**

| Steps | Changes | Doesn't touch |
|---|---|---|
| 1–6, 13–18 | $v_i$, $\xi$, $v_\xi$ | $r_i$, $f_i$, $U$ |
| 7, 12 | $v_i$ | $r_i$, $\xi$, $v_\xi$ |
| 8–9 | $r_i$ | $v_i$, $\xi$, $v_\xi$ |
| 10–11 | $U$, $f_i$ | $v_i$, $\xi$, $v_\xi$ |
| 19–21 | nothing (measurement only) | everything |

Since the thermostat never moves atoms, $f_i(t)$ is still correct after steps 1–6. No extra force calculation is needed.

**Each thermostat line solves one equation from Section 8:**

| Line | Equation | Why |
|---|---|---|
| $v_\xi$ += $G\,\Delta t/4$ | $\dot v_\xi = G$ | the sensor updates the friction |
| $\xi$ += $v_\xi\,\Delta t/2$ | $\dot\xi = v_\xi$ | tracks $\xi$; needed only for $H_{\text{NH}}$ |
| $v_i$ ×= $e^{-v_\xi\Delta t/2}$ | $\dot v = -v_\xi v$ | with $v_\xi$ fixed, the exact solution is $v(0)e^{-v_\xi t}$ (exponential decay) |
| recompute $G$, then $v_\xi$ += $G\,\Delta t/4$ | $\dot v_\xi = G$ | the velocities just changed, so the temperature did too |

**Why $\Delta t/4$?** One thermostat half lasts $\Delta t/2$. The $v_\xi$ update is split into two equal pieces of $\Delta t/4$, one on each side of the middle, to keep it symmetric.

*One thermostat half-step with numbers, too hot* ($L = 321$, $T_0 = 1.5$, $Q = 10$, $\Delta t = 0.004$, $\sum v^2 = 648$, $v_\xi = 0$): $G = 16.65$ → $v_\xi = 0.0167$ → $\xi = 0.000033$ → velocities × 0.99997 → new $G \approx 16.65$ → $v_\xi = 0.0333$. The brake is on.

*Too cold* ($\sum v^2 = 400$): $G = -8.15$ → $v_\xi = -0.00815$ → $\xi = -0.0000163$ → velocities × 1.0000163 (faster) → $\sum v^2 = 400.013$, new $G = -8.149$ → $v_\xi = -0.0163$. The "friction" is an accelerator.

## 10.4 Why the thermostat is applied twice (half before, half after)

**Reason 1: the temperature changes during the step.** The thermostat's push depends on the temperature, through $G$. During the Verlet step, energy moves between kinetic and potential, so the temperature changes. One thermostat before Verlet would use only the start temperature. One after would use only the end temperature. Half before + half after uses both, like the average force in Section 10.1.

**Reason 2: symmetry makes the step reversible.** Newton's laws, and the Nosé–Hoover equations, are time-reversible: flip every velocity (and $v_\xi$) and the system retraces its path. The step keeps this property only if it reads the same forwards and backwards:

```
symmetric:      thermostat ½ → Verlet → thermostat ½     (same both ways)
not symmetric:  thermostat 1 → Verlet                    (backwards: Verlet → thermostat 1)
```

**Test** (one spring, $m = k = T_0 = Q = L = 1$, start $x = 1$, $v = 1.5$).

*A: reversibility.* Run 200 steps, flip $v$ and $v_\xi$, run 200 more. A reversible method returns exactly to $x = 1$, $v = 1.5$, $\xi = 0$:

| Placement | Back at start? |
|---|---|
| **½ before + ½ after** | $x = 1.000000$, $v = 1.500000$, $\xi = 0.000000$ ✓ exact |
| all before | $x = 1.211$, $v = 1.319$, $\xi = 0.016$ ✗ |
| all after | $x = 0.730$, $v = 1.616$, $\xi = 0.022$ ✗ |

*B: accuracy.* Largest error in $H_{\text{NH}}$ over a run of length 20:

| Placement | Δt = 0.1 | Δt = 0.05 |
|---|---|---|
| **½ before + ½ after** | 0.0029 | 0.0007 |
| all before | 0.0078 | 0.0020 |
| all after | 0.0088 | 0.0021 |

The split version is about 3 times more accurate at the same time step.

**Cost:** almost nothing. A thermostat half-step is a sum over velocities and one multiplication. The force calculation (step 11), which is the expensive part, still happens once per step.

**In one line:** split each push in half and put the halves symmetrically around the middle. That's true for the force (two half kicks) and for the thermostat (two half-steps).

## 10.5 Following one full step with numbers

One particle on a spring in 1D: $m = 1$, $k = 1$ (so $U = \tfrac12x^2$, $f = -x$), $T_0 = 1$, $k_B = 1$, $L = 1$, $Q = 1$, $\Delta t = 0.1$. Start: $x = 1$, $v = 1.5$, $\xi = 0$, $v_\xi = 0$. Then $f = -1$, $2K = 2.25 > Lk_BT_0 = 1$, so it is too hot and $G = 1.25$.

(One spring with one thermostat is the classic non-ergodic case, so don't use it for statistics. It's fine for following the steps.)

| Sub-step | What it does | $x$ | $v$ | $f$ | $\xi$ | $v_\xi$ |
|---|---|---|---|---|---|---|
| start | | 1.00000 | 1.50000 | −1.00000 | 0 | 0 |
| 1–2 | $v_\xi$ += $1.25\times0.025$ | 1.00000 | 1.50000 | −1.00000 | 0 | 0.03125 |
| 3 | $\xi$ += $0.03125\times0.05$ | 1.00000 | 1.50000 | −1.00000 | 0.00156 | 0.03125 |
| 4 | $v$ × 0.99844 | 1.00000 | 1.49766 | −1.00000 | 0.00156 | 0.03125 |
| 5–6 | $v_\xi$ += $1.243\times0.025$ | 1.00000 | 1.49766 | −1.00000 | 0.00156 | 0.06232 |
| 7 | half kick | 1.00000 | 1.44766 | −1.00000 | 0.00156 | 0.06232 |
| 8 | drift | 1.14477 | 1.44766 | −1.00000 | 0.00156 | 0.06232 |
| 10–11 | new force | 1.14477 | 1.44766 | −1.14477 | 0.00156 | 0.06232 |
| 12 | half kick | 1.14477 | 1.39042 | −1.14477 | 0.00156 | 0.06232 |
| 13–14 | $v_\xi$ += $0.933\times0.025$ | 1.14477 | 1.39042 | −1.14477 | 0.00156 | 0.08566 |
| 15 | $\xi$ += $0.08566\times0.05$ | 1.14477 | 1.39042 | −1.14477 | 0.00585 | 0.08566 |
| 16 | $v$ × 0.99573 | 1.14477 | 1.38448 | −1.14477 | 0.00585 | 0.08566 |
| 17–18 | $v_\xi$ += $0.917\times0.025$ | 1.14477 | 1.38448 | −1.14477 | 0.00585 | 0.10858 |

**What to notice:**

- The thermostat steps never change $x$ or $f$. The Verlet steps never change $\xi$ or $v_\xi$.
- Started too hot, so $v_\xi$ keeps rising: 0 → 0.031 → 0.062 → 0.086 → 0.109. The brake gets stronger (factor 0.99844, then 0.99573).
- $G$ is recalculated after each velocity scaling (1.250 at step 1, 1.243 at step 5).

**The check at the end of the step:**

| | $K$ | $U$ | $\tfrac12Qv_\xi^2$ | $Lk_BT_0\xi$ | $H_{\text{NH}}$ |
|---|---|---|---|---|---|
| start | 1.12500 | 0.50000 | 0 | 0 | **1.62500** |
| after step 1 | 0.95839 | 0.65524 | 0.00589 | 0.00585 | **1.62537** |

Only compare $H_{\text{NH}}$ at the end of full steps. Mid-step, some variables are updated and others aren't.

**Running on:**

| Step | $K$ | $U$ | $K + U$ | $v_\xi$ | $H_{\text{NH}}$ |
|---|---|---|---|---|---|
| 5 | 0.280 | 1.244 | 1.525 | +0.189 | 1.6268 |
| 10 | 0.006 | 1.509 | 1.515 | −0.227 | 1.6275 |
| 15 | 0.564 | 1.050 | 1.614 | −0.521 | 1.6263 |
| 20 | 1.643 | 0.243 | 1.886 | +0.131 | 1.6246 |
| 25 | 0.973 | 0.012 | 0.984 | +1.073 | 1.6224 |
| 30 | 0.188 | 0.209 | 0.397 | +1.087 | 1.6234 |
| 40 | 0.045 | 0.284 | 0.329 | +0.166 | 1.6237 |

$K + U$ swings from 1.89 to 0.33, because the thermostat really adds and removes energy. $v_\xi$ changes sign (brake ↔ accelerator). $H_{\text{NH}}$ stays near 1.625, which shows the code is correct.

## 10.6 The formal reason for the order: Liouville and Trotter (plain words)

This explains pages 4–6 of the notes.

**The Liouville operator.** Any quantity $f$ that depends on the state changes as

$$\frac{df}{dt} = \sum\Big[\dot r\frac{\partial f}{\partial r} + \dot p\frac{\partial f}{\partial p}\Big] \equiv iL\,f$$

$iL$ is just shorthand for "the rule that moves everything forward in time". The formal solution is $f(t) = e^{iLt}f(0)$.

**Split into easy pieces.** $iL = iL_r + iL_p$, where $iL_r$ only moves positions and $iL_p$ only changes momenta. Each piece alone is easy to apply exactly:

- $e^{iL_r\Delta t}$: shift positions, $r \to r + \dot r\,\Delta t$ (a drift)
- $e^{iL_p\Delta t}$: shift momenta, $p \to p + \dot p\,\Delta t$ (a kick)

**The pieces don't commute.** Drift-then-kick is not the same as kick-then-drift. **Trotter's identity** says a symmetric split is accurate for small $\Delta t$:

$$e^{(iL_r + iL_p)\Delta t} \approx e^{iL_p\Delta t/2}\,e^{iL_r\Delta t}\,e^{iL_p\Delta t/2}$$

That is "half kick, drift, half kick", which is velocity Verlet. Because it's symmetric, running it with $-\Delta t$ exactly undoes it. So it is **time-reversible**. It also preserves phase-space volume, which keeps energy stable over long runs.

**Nosé–Hoover adds a thermostat piece** $iL_C$ (friction on velocities, and the updates of $\xi$ and $v_\xi$). The same trick gives:

$$e^{iL\Delta t} \approx e^{iL_C\Delta t/2}\;\big[\text{velocity Verlet}\big]\;e^{iL_C\Delta t/2}$$

and inside each thermostat half:

$$e^{iL_C\Delta t/2} \approx e^{iL_G\Delta t/4}\;e^{(iL_{Cv} + iL_\xi)\Delta t/2}\;e^{iL_G\Delta t/4}$$

- $e^{iL_G\Delta t/4}$: update $v_\xi$ by $G\Delta t/4$
- $e^{iL_{Cv}\Delta t/2}$: scale velocities by $e^{-v_\xi\Delta t/2}$
- $e^{iL_\xi\Delta t/2}$: update $\xi$ by $v_\xi\Delta t/2$

The middle two can be done in either order, because neither changes $v_\xi$. This is exactly the list in Section 10.3. This systematic method is due to Tuckerman, Berne and Martyna, *J. Chem. Phys.* **97**, 1990 (1992).

## 10.7 Working Python code (tested)

```python
import numpy as np

# ---------- setup (LJ reduced units: m = kB = 1) ----------
T0, dt, Q = 1.5, 0.004, 10.0
nsteps, neq = 30000, 5000
rng = np.random.default_rng(3)

def fcc(nc, rho):
    a = (4/rho)**(1/3)
    basis = np.array([[0,0,0],[.5,.5,0],[.5,0,.5],[0,.5,.5]])
    cells = np.array([[i,j,k] for i in range(nc) for j in range(nc) for k in range(nc)])
    return ((cells[:,None,:] + basis[None]).reshape(-1,3))*a, a*nc

def forces(r, L, rc=2.5):
    d = r[:,None,:] - r[None,:,:]
    d -= L*np.round(d/L)                       # minimum image
    r2 = (d**2).sum(-1); np.fill_diagonal(r2, np.inf)
    inside = r2 < rc*rc
    inv2 = np.where(inside, 1/r2, 0); inv6 = inv2**3
    U = 0.5*np.sum(np.where(inside, 4*(inv6**2 - inv6), 0))
    f = ((48*inv6**2 - 24*inv6)*inv2)[:,:,None]*d
    return f.sum(1), U

r, Lbox = fcc(3, 0.8); N = len(r)
v = rng.normal(0, np.sqrt(T0), (N,3)); v -= v.mean(0)
f, U = forces(r, Lbox)
g = 3*N - 3                 # degrees of freedom (total momentum stays 0)
xi, vxi = 0.0, 0.0          # thermostat "position" and "velocity"

def G(v):                   # thermostat acceleration
    return ((v**2).sum() - g*T0) / Q

def thermostat_half(v, xi, vxi):        # covers dt/2
    vxi += G(v)*dt/4
    xi  += vxi*dt/2
    v    = v*np.exp(-vxi*dt/2)
    vxi += G(v)*dt/4
    return v, xi, vxi

Ts, Hs = [], []
for step in range(nsteps):
    v, xi, vxi = thermostat_half(v, xi, vxi)   # steps 1-6: thermostat, dt/2
    v += 0.5*dt*f                              # step 7: half kick
    r += dt*v; r %= Lbox                       # steps 8-9: drift + PBC
    f, U = forces(r, Lbox)                     # steps 10-11: new U, forces
    v += 0.5*dt*f                              # step 12: half kick
    v, xi, vxi = thermostat_half(v, xi, vxi)   # steps 13-18: thermostat, dt/2

    K = 0.5*(v**2).sum(); T = 2*K/g
    H = K + U + 0.5*Q*vxi**2 + g*T0*xi         # conserved quantity
    if step >= neq: Ts.append(T); Hs.append(H)

Ts, Hs = np.array(Ts), np.array(Hs)
print(f"<T> = {Ts.mean():.3f}  (target {T0})")
print(f"std(T)/<T> = {Ts.std()/Ts.mean():.4f}  (theory {np.sqrt(2/g):.4f})")
print(f"H_NH: mean {Hs.mean():.3f}, max-min = {Hs.max()-Hs.min():.3f}")
```

**Output:**

```
<T> = 1.500  (target 1.5)
std(T)/<T> = 0.0758  (theory 0.0789)
H_NH: mean -439.743, max-min = 2.144
```

Average on target, fluctuations within statistical error of canonical, and the conserved quantity flat to about 0.5%.

---

# 11. Choosing Q, and Nosé–Hoover in real codes

## 11.1 The effect of Q

Same 108-atom system, starting at $T_0$, 50,000 production steps (theory 0.0789):

| $Q$ | $\langle\mathcal{T}\rangle$ | std/mean | oscillation period |
|---|---|---|---|
| 10 | 1.500 | 0.075 | 0.64 |
| 100 | 1.500 | 0.076 | 2.0 |
| 1000 | 1.499 | **0.238** ✗ | 6.4 |

- Moderate $Q$: correct average and correct fluctuations.
- Too large $Q$: a slow, weakly damped temperature oscillation never dies out. The fluctuations come out wrong, and equilibration is very slow.
- Too small $Q$: very fast oscillations, which can need a smaller time step.

Starting far from $T_0$ shows the "shower" effect clearly. With $Q = 10$, starting at $\mathcal{T} \approx 0.4$, the temperature swung up to 4.6, down to 0.4, up to 3.1, and so on, gradually settling around 1.5.

## 11.2 In LAMMPS

```
fix 1 all nvt temp 300.0 300.0 $(100.0*dt)
```

- The last number is `Tdamp`, a time. The LAMMPS docs suggest about 100 time steps. LAMMPS turns it into $Q$ for you.
- `fix nvt` does the time integration itself. Don't add `fix nve`.
- By default it uses a **chain** of 3 thermostats (`tchain 3`).

## 11.3 In ASE

ASE 3.29 provides `NoseHooverChainNVT` in `ase.md.nose_hoover_chain`.

## 11.4 Chains and ergodicity

The proof in Section 7.7 assumed the system visits every allowed state. For small or very regular systems this can fail. A single harmonic oscillator with one Nosé–Hoover thermostat is the classic failure: it does **not** sample the canonical distribution.

**Nosé–Hoover chains** fix this by thermostatting the thermostat: a second variable controls the first, a third controls the second, and so on. This makes the dynamics more chaotic, so they explore properly. That's why LAMMPS uses chains by default.

---

# 12. All thermostats compared

| | Velocity rescaling | Andersen | Nosé–Hoover |
|---|---|---|---|
| Idea | force KE to target each step | random velocity resets | one extra dynamical variable (friction) |
| Random numbers? | no | yes | no |
| Average $\mathcal{T}$ correct | ✓ | ✓ | ✓ |
| Fluctuations correct (canonical) | ✗ (zero) | ✓ | ✓ (if ergodic) |
| Static properties | some wrong | ✓ | ✓ |
| Dynamics | distorted | distorted, depends on $\nu$ | gently perturbed, depends on $Q$ |
| Conserved quantity to check | none | none | $H_{\text{NH}}$ |
| Parameter you choose | none | $\nu$ (via $\nu\Delta t$) | $Q$ (via Tdamp) |
| LAMMPS | `fix temp/rescale` | none built in | `fix nvt` |
| ASE | — | `Andersen` | `NoseHooverChainNVT` |
| Best use | quick equilibration | equilibrium averages | production NVT runs |

Related stochastic options in LAMMPS: `fix langevin` (friction + random force on every atom, every step) and `fix temp/csvr` (canonical stochastic rescaling).

---

# 13. Small corrections to the handwritten notes

| Page | Notes say | Correct form |
|---|---|---|
| 2 | $H = \tfrac12\sum\frac{p_i^2}{2m_i} + U$ | $H = \sum\frac{p_i^2}{2m_i} + U$ (extra ½) |
| 3 | $H' = \sum\frac{\lvert p_i'\rvert^2}{m_i} + U$ | $H' = \sum\frac{\lvert p_i'\rvert^2}{2m_i} + U$ (missing 2) |
| 3–4 | $\langle A\rangle$ equals canonical with $L$ unspecified | $L = 3N+1$ for virtual-time averages; $L = 3N$ for real-time averages (in practice $3N-3$ if momentum is conserved) |
| 4 | integrator "should conserve the Hamiltonian" | for Nosé–Hoover, it should conserve $H_{\text{NH}}$, which is a conserved quantity but not a Hamiltonian |

---

# 14. Self-test with answers

1. **If $k_BT_0$ rises from 1 to 2 in the 3-state toy, does the probability of the $E = 2$ state go up or down?**
   Up, from 0.090 to 0.186. Temperature sits inside the exponent.

2. **In NVE, is the instantaneous temperature fixed?**
   No. $K + U$ is fixed, but energy moves between $K$ and $U$.

3. **Doubling $N$ from 1000 to 2000: by what factor does the temperature spread shrink?**
   By $\sqrt2$. The spread goes as $\sqrt{2/(3N)}$.

4. **What is $\langle x^4\rangle$ for any Gaussian with mean 0?**
   $3\sigma^4$.

5. **2000 atoms, $\Delta t = 2$ fs, $\nu = 0.5$ ps⁻¹ (textbook Andersen). How many bumps per step, and how many steps between bumps for one atom?**
   $\nu\Delta t = 0.001$. About 2 atoms per step. About 1000 steps (2 ps) between bumps for one atom.

6. **In Andersen, which random number is compared with $\nu\Delta t$?**
   The uniform one, $X$. The Gaussian $z$ sets the new value.

7. **For $U = 3x^2$ at $x = 2$, what is the force?**
   $-12$, pointing toward $-x$.

8. **For $H = p^2/2 + 4x$ (mass 1), what are $\dot x$ and $\dot p$?**
   $\dot x = p$, $\dot p = -4$.

9. **How many $p\dot q$ terms for Nosé's system with 2 atoms in 3D?**
   7 (6 atom coordinates + 1 for $s$).

10. **$s = 2$, $2K = 500$, $Lk_BT_0 = 486$. What is $\dot p_s$? Too hot or too cold?**
    $\frac12(14) = +7$. Too hot.

11. **$p = 2$, $m = 1$. $s$ falls from 2 to 1. What happens to $2K$?**
    It rises from 1 to 4. The atom gets **hotter** ($s$ is in the denominator).

12. **Why do we integrate over $s$ and $p_s$ in the proof?**
    To get the probability of an atom state whatever the bath variables are, like summing over the blue die.

13. **Where does the +1 in $s_0^{3N+1}$ come from?**
    From dividing by the slope of the delta function's argument, $L/(\beta s_0)$, which brings an extra factor $s_0$.

14. **Why is $L = 3N$ in real-time MD instead of $3N+1$?**
    Real time runs as $dt' = dt/s$, which adds a $1/s$ weight and removes one power of $s$.

15. **What are the units of $Q$ and $v_\xi$?**
    $Q$: J·s² (energy × time²). $v_\xi$: 1/s.

16. **Which quantity should stay constant in a correct Nosé–Hoover run?**
    $H_{\text{NH}} = \tfrac12\sum mv^2 + U + \tfrac12Qv_\xi^2 + Lk_BT_0\xi$. Not $K + U$.

17. **Why does velocity Verlet use two half kicks?**
    They split the average force $\tfrac12(f_{\text{old}} + f_{\text{new}})$ into two pieces, each applied when that force is known. Using only the old force (Euler) makes the energy drift.

18. **Why don't we recompute forces after the first thermostat half-step?**
    The thermostat changes only velocities, never positions. Forces depend only on positions.

19. **Why apply the thermostat as two halves instead of once?**
    The temperature changes during the Verlet step, so half before + half after uses both. It also makes the step symmetric, so it is exactly time-reversible and about 3 times more accurate, at almost no extra cost.

20. **Which part of the Nosé–Hoover velocity equation does velocity Verlet handle, and which does the thermostat handle?**
    Verlet handles $f/m$ (the half kicks). The thermostat handles $-v_\xi v$ (the $e^{-v_\xi\Delta t/2}$ scaling).
