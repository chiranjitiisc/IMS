# The CSVR Thermostat Made Simple

*Canonical Sampling through Velocity Rescaling (the "Bussi thermostat")*

Reference: G. Bussi, D. Donadio and M. Parrinello, *J. Chem. Phys.* **126**, 014101 (2007).

Companion to **MolSim13_NVT_thermostats_complete.md** (Part 1: why thermostats, the 2/(3N) result, velocity rescaling, Andersen, Nosé) and **MolSim13_part2_NoseHoover_velocity_Verlet.md** (Part 2: Nosé–Hoover and velocity Verlet).

---

## How to read this

- Every symbol is defined before it is used.
- Each concept builds on the one before.
- Number examples follow most formulas.
- All code was run and the results are shown.

## Contents

1. The big idea
2. How kinetic energy is distributed in the canonical ensemble
3. The simplest version: a fresh kinetic energy every step
4. Making it smooth: a time constant τ plus a little noise
5. The exact update formula (what the code does)
6. Special cases, and choosing τ
7. Putting CSVR into velocity Verlet (code + test)
8. The conserved quantity, and CSVR in LAMMPS and ASE
9. How CSVR compares with the other thermostats
10. Self-test with answers

## Symbols

| Symbol | Meaning | Units |
|---|---|---|
| $N$ | number of atoms | none |
| $N_f$ | number of degrees of freedom (independent velocity components): $3N$, or $3N-3$ if total momentum is fixed at zero | none |
| $m_i$, $\vec v_i$ | mass and velocity of atom $i$ | kg, m/s |
| $K$ | current kinetic energy, $\tfrac12\sum m_iv_i^2$ | J |
| $k_B$ | Boltzmann constant | J/K |
| $T_0$ | target temperature | K |
| $\bar K$ | average kinetic energy at $T_0$: $\bar K = \tfrac12 N_f k_BT_0$ | J |
| $K_t$ | a random target kinetic energy | J |
| $\alpha$ | the factor that multiplies every velocity | none |
| $\tau$ | thermostat time constant (how fast $K$ relaxes) | s |
| $\Delta t$ | MD time step | s |
| $c$ | shorthand for $e^{-\Delta t/\tau}$ | none |
| $z$, $R_1$ | standard Gaussian random numbers (mean 0, variance 1) | none |

---

# 1. The big idea

## The flaw of plain velocity rescaling

Plain velocity rescaling multiplies every velocity by $\sqrt{T_0/\mathcal{T}}$. That forces the kinetic energy to **exactly** $\bar K$ every step. So the temperature never fluctuates. But in the canonical ensemble it must fluctuate, with relative size $\sqrt{2/N_f}$.

## Bussi's fix: rescale to a *random* target

In the canonical ensemble, $K$ is not one fixed number. It follows a known probability distribution (Concept 2). So:

> Don't rescale to the fixed average $\bar K$. Rescale to a target $K_t$ **drawn at random from the correct canonical distribution**.

## One rescaling

1. Measure the current kinetic energy $K$.
2. Draw a random target $K_t$.
3. Multiply every velocity by

$$\alpha = \sqrt{\frac{K_t}{K}}$$

Kinetic energy goes as velocity squared. Multiplying velocities by $\alpha$ multiplies $K$ by $\alpha^2 = K_t/K$. So the new kinetic energy is exactly $K_t$.

## Number example

LJ units, $N = 108$, $N_f = 321$, $T_0 = 1.5$:

- $\bar K = \tfrac12\times321\times1.5 = 240.75$
- typical spread of $K$: $\bar K\sqrt{2/N_f} = 240.75\times0.0789 \approx 19$

Current $K = 250$. The draw gives $K_t = 233$. Then $\alpha = \sqrt{233/250} = 0.9654$. Every velocity is multiplied by 0.9654.

Another example: $K = 200$ and $K_t = 242$ give $\alpha = \sqrt{1.21} = 1.1$. The atoms speed up by 10%.

## Why it is gentle

Every atom is multiplied by the **same** $\alpha$. Directions and ratios between atoms are unchanged. No atom's velocity is scrambled. (Compare Andersen, which throws away individual atoms' velocities.)

---

# 2. How kinetic energy is distributed in the canonical ensemble

## Build K from Gaussians

Each velocity component is Gaussian with variance $k_BT/m$. So we can write it as $v_x = \sqrt{k_BT/m}\;z$, where $z$ is a standard Gaussian. Then

$$\tfrac12 m v_x^2 = \tfrac12 m\cdot\frac{k_BT}{m}z^2 = \frac{k_BT}{2}\,z^2$$

Adding up all $N_f$ components:

$$K = \frac{k_BT}{2}\sum_{j=1}^{N_f}z_j^2$$

A sum of $N_f$ squared standard Gaussians has a name: a **chi-squared** variable with $N_f$ degrees of freedom, written $\chi^2_{N_f}$.

## Its mean and spread

From the 2/(3N) derivation (Part 1, Section 3): each $z^2$ has mean 1 and variance 2. For $N_f$ independent terms, means add and variances add:

- $\langle\sum z^2\rangle = N_f$, so $\langle K\rangle = \dfrac{k_BT}{2}N_f = \bar K$ ✓ (equipartition)
- $\text{Var}(\sum z^2) = 2N_f$, so $\text{Var}(K) = \left(\dfrac{k_BT}{2}\right)^2 2N_f$
- Relative variance: $\dfrac{\text{Var}(K)}{\bar K^2} = \dfrac{2}{N_f}$ ✓ (the same result as before)

## The shape

$$P(K) \propto K^{N_f/2\,-\,1}\;e^{-K/k_BT}$$

Where it comes from:

- $e^{-K/k_BT}$ is the Boltzmann factor.
- $K^{N_f/2-1}$ counts how many velocity states have kinetic energy $K$. In $N_f$ dimensions, the shell of radius $v$ has a surface that grows like $v^{N_f-1}$. Since $K \propto v^2$, this becomes $K^{N_f/2-1}$. (For $N_f = 3$ it's $K^{1/2}$, the familiar Maxwell result.)

For large $N_f$ the curve is a narrow bump centred near $\bar K$, with width about $\bar K\sqrt{2/N_f}$.

## How to draw it in code

```python
K_t = 0.5*kB*T0 * rng.chisquare(Nf)       # one random canonical kinetic energy
```

*Numbers:* $N_f = 321$, $k_BT_0 = 1.5$. Draws land mostly within $240.75 \pm 19$.

---

# 3. The simplest version: a fresh kinetic energy every step

**Algorithm:** every step, draw a fresh $K_t$ from Concept 2, and rescale with $\alpha = \sqrt{K_t/K}$.

**Good:** the kinetic energy has exactly the canonical distribution.

**Problem:** $K$ jumps to a brand-new, unrelated value every step. It has **no memory**. In a real system, the kinetic energy changes smoothly over many steps. Jumping every step is a violent disturbance to the dynamics.

We want something in between: keep the correct distribution, but let $K$ change **gradually**. That's Concept 4.

---

# 4. Making it smooth: a time constant τ plus a little noise

## Step 1: the smooth part alone (Berendsen)

The Berendsen thermostat relaxes $K$ gently toward $\bar K$:

$$\frac{dK}{dt} = \frac{\bar K - K}{\tau}$$

$\tau$ is a time you choose. It sets how fast $K$ approaches $\bar K$.

*Number:* $K = 250$, $\bar K = 240.75$, $\tau = 0.1$, $\Delta t = 0.004$. In one step $K$ changes by $(240.75 - 250)\times0.004/0.1 = -0.37$. A small, gentle nudge.

**Problem:** this has no randomness. It pulls $K$ toward $\bar K$ and **suppresses** the fluctuations. So Berendsen is not canonical either.

## Step 2: Bussi adds exactly the right noise

$$dK = \underbrace{(\bar K - K)\frac{dt}{\tau}}_{\text{pull toward the average}} \;+\; \underbrace{2\sqrt{\frac{K\bar K}{N_f}}\;\frac{dW}{\sqrt\tau}}_{\text{random kick}}$$

- $dW$ is a tiny random number: Gaussian, mean 0, variance $dt$. So $dW = \sqrt{dt}\;z$.
- The first term pulls $K$ back toward $\bar K$.
- The second term kicks it randomly.

**The key point:** the size of the kick is chosen so that the balance between pulling and kicking gives **exactly** the canonical distribution of Concept 2. Bussi proved this. We also checked it numerically:

| $c = e^{-\Delta t/\tau}$ | $\langle K\rangle$ (theory 240.75) | std/mean (theory 0.0789) |
|---|---|---|
| 0 | 240.79 | 0.0790 |
| 0.9 | 240.91 | 0.0791 |
| 0.99 | 240.40 | 0.0775 |

(200,000 updates of $K$ alone, $N_f = 321$, $k_BT_0 = 1.5$.)

**Picture:** a dog on a leash. The leash (first term) pulls it back toward its owner ($\bar K$). The dog jumps around randomly (second term). The dog ends up spread around the owner by exactly the right amount.

**Units check:** $dK$ is J. $(\bar K - K)\,dt/\tau$ is J × s/s = J ✓. $\sqrt{K\bar K/N_f}$ is J, and $dW/\sqrt\tau$ is $\sqrt{\text{s}}/\sqrt{\text{s}}$ = no units, so the kick is J ✓.

---

# 5. The exact update formula (what the code does)

The equation in Concept 4 can be solved **exactly** over one time step $\Delta t$, with no small-step error. Bussi's result (Appendix of the paper, eq. A7) is:

$$\boxed{\alpha^2 = c + (1-c)\,\frac{\bar K}{N_fK}\left(R_1^2 + S\right) + 2R_1\sqrt{c\,(1-c)\,\frac{\bar K}{N_fK}}}$$

- $c = e^{-\Delta t/\tau}$
- $R_1$ = one standard Gaussian number
- $S$ = a sum of $N_f - 1$ squared standard Gaussians, i.e., a $\chi^2_{N_f-1}$ number. In code: `rng.chisquare(Nf - 1)`
- Then $\alpha = \sqrt{\alpha^2}$, and every velocity is multiplied by $\alpha$.

($R_1$ is drawn separately from the other $N_f - 1$ Gaussians because it appears twice, also in the last term.)

## The same thing written as the new kinetic energy

Multiply by $K$ to see what happens to $K$:

$$K_{\text{new}} = \underbrace{c\,K}_{\text{memory of old }K} + \underbrace{(1-c)\,\frac{\bar K}{N_f}(R_1^2 + S)}_{\text{a fresh canonical draw}} + \underbrace{2R_1\sqrt{c(1-c)\frac{K\bar K}{N_f}}}_{\text{cross term}}$$

The middle term is a fresh canonical kinetic energy (Concept 2), because $\frac{\bar K}{N_f}\chi^2_{N_f} = \frac{k_BT_0}{2}\chi^2_{N_f}$.

So **the new kinetic energy is mostly the old one (weight $c$) plus a little of a fresh random one (weight $1-c$)**. The cross term keeps the mixture's spread exactly right.

## Number example

$N_f = 321$, $\bar K = 240.75$, current $K = 250$, $\Delta t = 0.004$, $\tau = 0.1$. Suppose the draws are $R_1 = 0.5$ and $S = 318$.

| Quantity | Calculation | Value |
|---|---|---|
| $c$ | $e^{-0.04}$ | 0.96079 |
| $1-c$ | | 0.03921 |
| fresh draw | $0.75\times(0.25 + 318)$ | 238.69 |
| memory term | $0.96079\times250$ | 240.20 |
| fresh term | $0.03921\times238.69$ | 9.36 |
| cross term | $2(0.5)\sqrt{0.96079\times0.03921\times250\times0.75}$ | 2.66 |
| $K_{\text{new}}$ | sum | **252.21** |
| $\alpha$ | $\sqrt{252.21/250}$ | **1.0044** |

Using the $\alpha^2$ formula directly gives $\alpha^2 = 1.00886$, so $\alpha = 1.0044$ ✓. Every velocity is multiplied by 1.0044: a tiny, smooth change.

---

# 6. Special cases, and choosing τ

| Setting | $c$ | What CSVR becomes |
|---|---|---|
| $\tau \to \infty$ | 1 | $\alpha = 1$: **no thermostat** (plain NVE) |
| $\tau \to 0$ | 0 | $K_{\text{new}}$ = fresh canonical draw every step (Concept 3) |
| remove the noise | — | **Berendsen** (smooth, but not canonical) |
| anything in between | $0 < c < 1$ | canonical **and** smooth ✓ |

## Choosing τ

- $\tau$ is how fast the kinetic energy relaxes toward its average.
- A common starting point is about **100 time steps** (for example $\tau = 0.1$ ps with $\Delta t = 1$ fs), the same rule of thumb as `Tdamp` for `fix nvt`.
- Because CSVR is canonical for **any** $\tau$, the choice mainly affects how fast you equilibrate, not the averages.

## Effect on the dynamics (tested)

108 LJ atoms, $T_0 = 1.5$, all equilibrated first. Diffusion coefficient $D$ from the mean-square displacement (centre-of-mass drift removed). Statistical uncertainty is about ±0.005.

| Thermostat | $\langle\mathcal{T}\rangle$ | std/mean (theory 0.079) | $D$ |
|---|---|---|---|
| CSVR, $\tau = 0.01$ | 1.499 | 0.078 | 0.102 |
| CSVR, $\tau = 0.1$ | 1.496 | 0.080 | 0.097 |
| CSVR, $\tau = 1$ | 1.490 | 0.082 | 0.099 |

$D$ barely changes, even with a very short $\tau$. CSVR only touches the **total** kinetic energy, and only by a common factor, so single-atom motion is hardly disturbed.

## Ergodicity (tested)

One harmonic oscillator ($m = k = k_BT_0 = 1$). In the canonical ensemble $\langle x^2\rangle = 1$ and $\langle x^4\rangle/\langle x^2\rangle^2 = 3$.

| Thermostat | $\langle x^2\rangle$ | $\langle x^4\rangle/\langle x^2\rangle^2$ |
|---|---|---|
| Nosé–Hoover (single) | 0.792 ✗ | 1.54 ✗ |
| **CSVR** | 0.992 ✓ | 3.01 ✓ |

Single Nosé–Hoover fails on this classic test. CSVR passes, because its randomness lets it explore everything.

---

# 7. Putting CSVR into velocity Verlet

## Where it goes

CSVR only rescales velocities, so it slots in exactly like the Nosé–Hoover thermostat did.

**Option A (simple, as in LAMMPS and ASE):** one CSVR rescaling per step, covering the full $\Delta t$.

```
 ┌──────────────────────────────────┐
 │ half kick   v += (f/m)·Δt/2      │
 │ drift       r += v·Δt  (+ PBC)   │  ← ordinary velocity Verlet
 │ new forces  f(r)                 │
 │ half kick   v += (f/m)·Δt/2      │
 ├──────────────────────────────────┤
 │ CSVR        K = ½Σmv²            │
 │             α from Concept 5     │  ← thermostat (uses c = e^{−Δt/τ})
 │             v *= α               │
 └──────────────────────────────────┘
```

(ASE applies the rescaling just before the Verlet step; LAMMPS applies it at the end. Either is fine.)

**Option B (symmetric sandwich):** a CSVR half-step with $c = e^{-\Delta t/(2\tau)}$ before Verlet and another after, the same pattern as the Nosé–Hoover integrator.

Forces don't change when velocities are rescaled, so no extra force calculation is needed.

## Working Python code (tested)

LJ units ($m = k_B = 1$), 108 atoms, $T_0 = 1.5$, density 0.8.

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
T0, dt, tau = 1.5, 0.004, 0.1        # target T, time step, thermostat time
nsteps, neq = 30000, 5000
rng = np.random.default_rng(7)

r, Lbox = fcc(3, 0.8); N = len(r)
v = rng.normal(0, np.sqrt(T0), (N,3)); v -= v.mean(0)
f, U = forces(r, Lbox)
Nf = 3*N - 3                          # degrees of freedom (total momentum stays 0)
Kbar = 0.5*Nf*T0                      # target average kinetic energy
c = np.exp(-dt/tau)

def csvr_alpha(K):
    R1 = rng.standard_normal()                 # one Gaussian
    S  = rng.chisquare(Nf - 1)                 # sum of Nf-1 squared Gaussians
    a2 = c + (1-c)*Kbar/(Nf*K)*(R1**2 + S) + 2*R1*np.sqrt(c*(1-c)*Kbar/(Nf*K))
    return np.sqrt(a2)

E_thermo = 0.0                        # energy added by the thermostat (running total)
Ts, Hs = [], []
for step in range(nsteps):
    v += 0.5*dt*f                     # half kick
    r += dt*v; r %= Lbox              # drift + PBC
    f, U = forces(r, Lbox)            # new forces
    v += 0.5*dt*f                     # half kick

    K = 0.5*(v**2).sum()              # CSVR: rescale all velocities once
    alpha = csvr_alpha(K)
    v *= alpha
    E_thermo += (alpha**2 - 1)*K      # bookkeeping for the check

    K = 0.5*(v**2).sum(); T = 2*K/Nf
    H = K + U - E_thermo              # "effective energy": should stay flat
    if step >= neq: Ts.append(T); Hs.append(H)

Ts, Hs = np.array(Ts), np.array(Hs)
print(f"<T> = {Ts.mean():.3f}  (target {T0})")
print(f"std(T)/<T> = {Ts.std()/Ts.mean():.4f}  (theory {np.sqrt(2/Nf):.4f})")
print(f"effective energy: mean {Hs.mean():.2f}, max-min = {Hs.max()-Hs.min():.3f}")
```

**Output:**

```
<T> = 1.501  (target 1.5)
std(T)/<T> = 0.0795  (theory 0.0789)
effective energy: mean -482.55, max-min = 1.992
```

Average on target, canonical fluctuations, and the effective energy flat to about 0.4%.

**Why $N_f = 3N - 3$ here:** multiplying all velocities by one factor keeps the total momentum at zero if it starts at zero. So 3 directions never fluctuate.

---

# 8. The conserved quantity, and CSVR in LAMMPS and ASE

## The effective energy

The thermostat adds or removes energy each step: $\Delta K = (\alpha^2 - 1)K$. Keep a running total $E_{\text{thermo}}$ of these changes. Then

$$\tilde H = K + U - E_{\text{thermo}}$$

should stay nearly constant. Only the Verlet time-step error makes it wander. If it drifts steadily, the time step is too large or there's a bug. This plays the same role as $H_{\text{NH}}$ for Nosé–Hoover.

## In LAMMPS

```
fix 1 all nve
fix 2 all temp/csvr 300.0 300.0 0.1 54324     # Tstart Tstop Tdamp seed  (metal units: Tdamp in ps)
```

- `fix temp/csvr` only rescales velocities. It does **not** move atoms, so it must be used with `fix nve`.
- `Tdamp` is $\tau$.
- The fix's global scalar `f_2` is its cumulative energy change. The LAMMPS docs define the effective energy as "total energy **plus** the accumulated kinetic energy changes", so this scalar counts the energy the thermostat has **taken out** (the opposite sign to our $E_{\text{thermo}}$). Print it with `thermo_style custom step temp pe etotal f_2`, and check once that `etotal + f_2` stays flat.

## In ASE (version 3.29)

```python
from ase.md.bussi import Bussi
dyn = Bussi(atoms, timestep=1*units.fs, temperature_K=300, taut=100*units.fs)
```

`taut` is $\tau$. ASE applies the rescaling (eq. A7) just before each velocity Verlet step and tracks the transferred energy in `dyn.transferred_energy`.

---

# 9. How CSVR compares with the other thermostats

| | Velocity rescaling | Berendsen | Andersen | Nosé–Hoover | **CSVR** |
|---|---|---|---|---|---|
| What it does | scale all to $\bar K$ | nudge $K$ toward $\bar K$ | replace some atoms' velocities | friction from an extra variable | scale all to a random, smoothly varying $K$ |
| Random? | no | no | yes | no | yes |
| Canonical? | ✗ | ✗ | ✓ | ✓ if ergodic | ✓ |
| Works on one oscillator? | — | — | ✓ | ✗ | ✓ |
| Dynamics disturbed? | yes | mildly | strongly (depends on $\nu$) | mildly (depends on $Q$) | very little |
| Conserved check | none | — | — | $H_{\text{NH}}$ | $K + U - E_{\text{thermo}}$ |
| Parameter | none | $\tau$ | $\nu$ | $Q$ (Tdamp) | $\tau$ (Tdamp) |
| LAMMPS | `temp/rescale` | `temp/berendsen` | none built in | `nvt` | `temp/csvr` |

**In one line:** CSVR is "velocity rescaling done correctly". It is as simple and gentle as Berendsen, but it samples the true canonical ensemble.

---

# 10. Self-test with answers

1. **Current $K = 200$, drawn target $K_t = 242$. What is $\alpha$?**
   $\sqrt{242/200} = \sqrt{1.21} = 1.1$. The atoms speed up by 10%.

2. **Why must $\alpha$ be a square root?**
   Kinetic energy goes as velocity squared, so scaling velocities by $\alpha$ scales $K$ by $\alpha^2$.

3. **What distribution does $K$ follow in the canonical ensemble?**
   $K = \frac{k_BT}{2}\chi^2_{N_f}$, i.e., $P(K) \propto K^{N_f/2-1}e^{-K/k_BT}$. Mean $\bar K$, relative variance $2/N_f$.

4. **Why not just draw a fresh $K_t$ every step?**
   It gives the right distribution, but $K$ would jump to an unrelated value every step. That's a violent disturbance; real $K$ changes smoothly.

5. **What does Berendsen get wrong?**
   It pulls $K$ toward $\bar K$ with no randomness, so it suppresses the fluctuations. Not canonical.

6. **In the CSVR update, what are the weights of the "old" and the "fresh" kinetic energy?**
   $c = e^{-\Delta t/\tau}$ for the old one and $1 - c$ for the fresh canonical draw (plus a cross term).

7. **What happens when $\tau \to \infty$? When $\tau \to 0$?**
   $\tau \to \infty$: $c = 1$, $\alpha = 1$, no thermostat (NVE). $\tau \to 0$: a fresh canonical draw every step.

8. **Why is $N_f = 3N - 3$ in the code?**
   Scaling all velocities by one factor keeps zero total momentum at zero, so 3 directions never fluctuate.

9. **Does LAMMPS `fix temp/csvr` move the atoms?**
   No. It only rescales velocities. Use it with `fix nve`.

10. **Which quantity should stay flat in a correct CSVR run?**
    The effective energy $K + U - E_{\text{thermo}}$, where $E_{\text{thermo}}$ is the running total of energy the thermostat has added.
