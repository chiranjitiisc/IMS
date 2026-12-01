# Thermostats Compared: Which One, and When

*A side-by-side guide to velocity rescaling, Berendsen, Andersen, Nosé–Hoover (single and chains), CSVR and Langevin*

Companion to:
- **MolSim13_NVT_thermostats_complete.md** (Part 1: why thermostats, 2/(3N), rescaling, Andersen, Nosé)
- **MolSim13_part2_NoseHoover_velocity_Verlet.md** (Part 2: Nosé–Hoover and velocity Verlet)
- **MolSim13b_CSVR_thermostat.md**
- **MolSim13c_Langevin_thermostat.md**

---

## Contents

1. The one-page summary
2. Each thermostat in one card
3. Head-to-head: correctness, dynamics, robustness
4. What our own tests showed
5. Which one should I use? (decision guide)
6. Ready-to-use LAMMPS recipes
7. Choosing the parameter (cheat sheet)
8. Common mistakes
9. Self-test with answers

## Symbols used here

| Symbol | Meaning |
|---|---|
| $N$, $N_f$ | number of atoms; number of degrees of freedom ($3N$ or $3N-3$) |
| $K$, $\bar K$ | current kinetic energy; its canonical average $\tfrac12N_fk_BT_0$ |
| $T_0$, $\mathcal{T}$ | target temperature; instantaneous temperature |
| $\Delta t$ | time step |
| $\tau$ | relaxation time (Berendsen, CSVR) |
| $\nu$ | Andersen collision rate |
| $Q$ | Nosé–Hoover thermostat "mass" (set through `Tdamp` in LAMMPS) |
| $\gamma$ | Langevin friction rate, $= 1/t_{\text{damp}}$ |
| $v_\xi$ | Nosé–Hoover friction variable |
| $z$, $X$ | standard Gaussian number; uniform number between 0 and 1 |

**"Canonical"** means the atoms visit states with probability $\propto e^{-E/k_BT_0}$. Then both the average temperature **and** its fluctuations are right: $\text{std}(\mathcal{T})/\langle\mathcal{T}\rangle = \sqrt{2/N_f}$.

---

# 1. The one-page summary

| | Rescaling | Berendsen | Andersen | Nosé–Hoover | NH chains | CSVR | Langevin |
|---|---|---|---|---|---|---|---|
| **Idea** | scale all $v$ so $K = \bar K$ exactly | nudge $K$ toward $\bar K$ | randomly reset single atoms' $v$ | friction $-v_\xi v$ from one extra variable | NH with the thermostat itself thermostatted | scale all $v$ to a random, smoothly varying $K$ | friction + random kick on every atom |
| **Random?** | no | no | yes | no | no | yes | yes |
| **Canonical?** | ✗ | ✗ | ✓ | ✓ only if ergodic | ✓ | ✓ | ✓ |
| **Temperature fluctuations** | zero | too small | correct | correct (large systems) | correct | correct | correct |
| **Disturbs dynamics?** | yes | mildly | strongly | mildly | mildly | very little | yes, grows with $\gamma$ |
| **Conserves total momentum?** | yes | yes | no | yes | yes | yes | no (unless `zero yes`) |
| **Small / stiff systems** | — | — | ✓ | ✗ can fail | ✓ mostly | ✓ | ✓ |
| **Conserved check** | none | none | none | $H_{\text{NH}}$ | extended energy | effective energy | effective energy |
| **Parameter** | none | $\tau$ | $\nu$ | $Q$ (`Tdamp`) | $Q$, chain length | $\tau$ (`Tdamp`) | $\gamma$ (`damp`) |
| **LAMMPS** | `temp/rescale` | `temp/berendsen` | none built in | `nvt … tchain 1` | `nvt` (default `tchain 3`) | `temp/csvr` | `langevin` |
| **Needs `fix nve`?** | yes | yes | — | no (integrates itself) | no | yes | yes |
| **ASE** | — | `NVTBerendsen` | `Andersen` | — | `NoseHooverChainNVT` | `Bussi` | `Langevin`, `LangevinBAOAB` |
| **Best for** | crude early equilibration | quick equilibration | static averages | production (big, messy systems) | production NVT | production NVT, incl. dynamics | robust equilibration, implicit solvent, surfaces |

**If you remember only one line:** for production NVT use **CSVR** or **Nosé–Hoover chains**. Use **Langevin** when you need robustness or a local heat bath. Use **rescaling or Berendsen** only to get to temperature, never for production.

---

# 2. Each thermostat in one card

## 2.1 Velocity rescaling

- **Rule:** every step, $\vec v_i \leftarrow \lambda\vec v_i$ with $\lambda = \sqrt{T_0/\mathcal{T}}$.
- **Result:** $K$ is pinned exactly at $\bar K$. This is the **isokinetic** ensemble, not canonical.
- **Good for:** removing a burst of heat at the very start (bad contacts, a freshly built structure).
- **Avoid for:** anything you measure.

## 2.2 Berendsen

- **Rule:** relax $K$ smoothly: $\dfrac{dK}{dt} = \dfrac{\bar K - K}{\tau}$. In practice, $\lambda^2 = 1 + \dfrac{\Delta t}{\tau}\left(\dfrac{T_0}{\mathcal{T}} - 1\right)$.
- **Result:** gentle and stable, but the fluctuations are suppressed. Not canonical. With small $\tau$ it can also cause the "flying ice cube" artefact, where kinetic energy slowly drains into overall motion of the whole system.
- **Good for:** fast, gentle equilibration.
- **Avoid for:** production, and especially fluctuation-based quantities (heat capacity, free energies).

## 2.3 Andersen

- **Rule:** each step, each atom (or each component, in ASE) is bumped with probability $\nu\Delta t$. A bumped velocity is replaced by a fresh Maxwell–Boltzmann draw: $v = \sqrt{k_BT_0/m}\;z$.
- **Result:** canonical. But every bump erases that atom's velocity memory, so transport depends on $\nu$ (a free atom has $D = k_BT_0/(m\nu)$).
- **Good for:** static averages (structure, energies, phase behaviour). Teaching.
- **Avoid for:** diffusion, viscosity, time-correlation functions. Not built into LAMMPS.

## 2.4 Nosé–Hoover (single)

- **Rule:** $\dfrac{d\vec v_i}{dt} = \dfrac{\vec f_i}{m_i} - v_\xi\vec v_i$ and $\dfrac{dv_\xi}{dt} = \dfrac{1}{Q}\left[\sum m_iv_i^2 - Lk_BT_0\right]$.
- **Result:** deterministic and smooth. Canonical **if** the dynamics explore all states (ergodicity). Has a conserved quantity $H_{\text{NH}}$ for checking the code.
- **Weak spot:** small, stiff or very regular systems can be non-ergodic. A single harmonic oscillator is the classic failure. Too large a $Q$ gives slow, persistent temperature oscillations.
- **Good for:** large liquids and solids.

## 2.5 Nosé–Hoover chains

- **Rule:** the thermostat variable $v_\xi$ gets its own Nosé–Hoover thermostat, which gets another, and so on (a chain of 3 is the LAMMPS default).
- **Result:** the extra variables make the dynamics more chaotic. That largely fixes the ergodicity problem of a single Nosé–Hoover thermostat, while keeping it smooth and deterministic.
- **Good for:** standard production NVT and NPT (`fix nvt`, `fix npt`).

## 2.6 CSVR (Bussi)

- **Rule:** scale all velocities by $\alpha$, where $\alpha^2 = c + (1-c)\dfrac{\bar K}{N_fK}(R_1^2 + S) + 2R_1\sqrt{c(1-c)\dfrac{\bar K}{N_fK}}$ and $c = e^{-\Delta t/\tau}$.
- **Result:** canonical for **any** $\tau$. Touches only the total kinetic energy, so single-atom dynamics are barely disturbed. Robust even for tiny systems.
- **Good for:** production NVT, including runs where you also want dynamics. A very safe default.

## 2.7 Langevin

- **Rule (O step, length $h$):** $v \leftarrow c_1v + c_2z$, with $c_1 = e^{-\gamma h}$ and $c_2 = \sqrt{(1 - c_1^2)k_BT_0/m}$, applied to every atom and every direction.
- **Result:** canonical and extremely robust, because each atom has its own heat bath. But friction slows the dynamics ($D$ drops as $\gamma$ grows), and total momentum is not conserved.
- **Good for:** robust equilibration; implicit solvent; local heat baths (a thermostatted region of a surface or substrate); systems that are hard to sample.
- **Avoid for:** transport properties, unless $\gamma$ is very small.

---

# 3. Head-to-head

## 3.1 Correctness (is it really NVT?)

| Thermostat | Average $\mathcal{T}$ | Fluctuations | Canonical distribution |
|---|---|---|---|
| Rescaling | ✓ | ✗ zero | ✗ |
| Berendsen | ✓ | ✗ too small | ✗ |
| Andersen | ✓ | ✓ | ✓ |
| Nosé–Hoover | ✓ | ✓ if ergodic | ✓ if ergodic |
| NH chains | ✓ | ✓ | ✓ |
| CSVR | ✓ | ✓ | ✓ |
| Langevin | ✓ | ✓ | ✓ |

## 3.2 Dynamics (can I trust diffusion, viscosity, spectra?)

| Thermostat | How it disturbs motion | Transport properties |
|---|---|---|
| Rescaling | sudden global jumps every step | unreliable |
| Berendsen | smooth global nudges | roughly OK, not rigorous |
| Andersen | erases single atoms' velocities | ✗ depend on $\nu$ |
| Nosé–Hoover / chains | smooth global friction | ✓ for moderate $Q$ |
| CSVR | tiny random global scaling | ✓ nearly independent of $\tau$ |
| Langevin | friction + kicks on every atom | ✗ unless $\gamma$ is small |

**Safest of all for dynamics:** equilibrate with any canonical thermostat, then run **NVE** for the time-dependent analysis (if the system is big enough that the temperature stays steady).

## 3.3 Robustness and practical points

| Thermostat | Small/stiff systems | Momentum | Overall drift of the box | Ease of choosing the parameter |
|---|---|---|---|---|
| Rescaling | — | conserved | none | nothing to choose |
| Berendsen | — | conserved | flying ice cube possible | easy |
| Andersen | ✓ | not conserved | random walk | moderate |
| Nosé–Hoover | ✗ | conserved | none | $Q$ matters (too large → slow oscillations) |
| NH chains | ✓ mostly | conserved | none | easy (`Tdamp` ≈ 100 steps) |
| CSVR | ✓ | conserved | none | easy, forgiving |
| Langevin | ✓ | not conserved | random walk (use `zero yes`) | easy; trade-off with dynamics |

---

# 4. What our own tests showed

All tests used Lennard-Jones atoms in reduced units at $T_0 = 1.5$ (density 0.8), except the oscillator test.

## 4.1 Temperature fluctuations (108 atoms)

| Thermostat | $\langle\mathcal{T}\rangle$ | std/mean | Theory |
|---|---|---|---|
| Velocity rescaling | 1.500 | **0.000** ✗ | 0.079 |
| Andersen, $\nu = 0.5$ | 1.494 | 0.080 | 0.079 |
| Nosé–Hoover, $Q = 10$ | 1.500 | 0.075 | 0.079 |
| Nosé–Hoover, $Q = 1000$ | 1.499 | **0.238** ✗ | 0.079 |
| CSVR, $\tau = 0.1$ | 1.501 | 0.080 | 0.079 |
| Langevin, $\gamma = 1$ | 1.499 | 0.081 | 0.079 |

## 4.2 The oscillator test (one particle on a spring)

Canonical values: $\langle x^2\rangle = 1$ and $\langle x^4\rangle/\langle x^2\rangle^2 = 3$.

| Thermostat | $\langle x^2\rangle$ | $\langle x^4\rangle/\langle x^2\rangle^2$ |
|---|---|---|
| Nosé–Hoover (single) | 0.792 ✗ | 1.54 ✗ |
| CSVR | 0.992 ✓ | 3.01 ✓ |
| Langevin | 0.989 ✓ | 2.97 ✓ |

## 4.3 Effect on diffusion (108 atoms, centre-of-mass drift removed, ±0.005)

| Thermostat | $D$ |
|---|---|
| CSVR, $\tau = 0.01$ | 0.102 |
| CSVR, $\tau = 0.1$ | 0.097 |
| CSVR, $\tau = 1$ | 0.099 |
| Langevin, $\gamma = 0.1$ | 0.095 |
| Langevin, $\gamma = 1$ | 0.082 |
| Langevin, $\gamma = 10$ | **0.034** |

CSVR leaves $D$ essentially unchanged. Strong Langevin friction cuts it by about 3 times.

---

# 5. Which one should I use?

## 5.1 Quick decision path

```
What is the run for?
│
├─ Getting a new structure to temperature (first few ps)?
│      → rescaling or Berendsen briefly, or Langevin with strong friction
│
├─ Production run for STATIC properties
│  (structure, RDF, energies, phase behaviour, free energies)?
│      → CSVR  or  Nosé–Hoover chains   (Langevin also fine)
│
├─ Production run for DYNAMIC properties
│  (diffusion, viscosity, conductivity, spectra, correlation functions)?
│      → equilibrate (any canonical thermostat), then NVE
│        or CSVR / NH chains with a gentle coupling (Tdamp ≥ ~100 steps)
│        ✗ avoid Andersen and strong Langevin
│
├─ Small, stiff or nearly harmonic system
│  (crystal at low T, a few molecules, a gas of rigid molecules)?
│      → CSVR or Langevin   (✗ avoid a single Nosé–Hoover)
│
├─ Constant pressure (NPT)?
│      → fix npt (Nosé–Hoover chains + barostat)
│        or fix nph + fix temp/csvr  (barostat + CSVR thermostat)
│
├─ Only PART of the system should touch a heat bath
│  (substrate under deposition, reservoirs in heat-flow runs, a surface slab)?
│      → Langevin or CSVR on that group only; the rest runs NVE
│
└─ Particles in an implicit solvent (polymer, colloid, protein without water)?
       → Langevin, with γ chosen to mimic the solvent's drag
```

## 5.2 The same advice as a table

| Situation | First choice | Also fine | Avoid |
|---|---|---|---|
| Initial heat-up / bad contacts | Berendsen or rescaling (short) | Langevin (strong) | using these results |
| Static properties, large system | CSVR | NH chains, Langevin | rescaling, Berendsen |
| Diffusion, viscosity, spectra | NVE after equilibration | CSVR, NH chains (gentle) | Andersen, strong Langevin |
| Small or stiff system | CSVR | Langevin | single Nosé–Hoover |
| NPT | `fix npt` | `fix nph` + `fix temp/csvr` | Berendsen barostat for production |
| Local heat bath (substrate, reservoir) | Langevin on that region | CSVR on that region | thermostatting the whole system |
| Implicit solvent | Langevin | — | — |
| Heating/cooling ramps, annealing | CSVR or NH chains (`Tstart` ≠ `Tstop`) | Langevin | rescaling |

## 5.3 Deposition and surface simulations (e.g., vapour depositing on a substrate)

These need special care, because the incoming molecules should **not** feel an artificial friction while they fly and land.

- **Split the system into groups:** a frozen bottom layer of the substrate (holds it in place), a thermostatted middle layer (the heat bath), and everything else free.
- **Thermostat only the substrate's middle layer**, with Langevin or CSVR. Run the depositing molecules and the top of the substrate with plain `fix nve`. The landing energy then flows into the substrate naturally and is removed by its "bath" region, as in a real experiment.
- **Don't thermostat the vapour with a global thermostat** during impact. It would damp the incoming molecules and distort sticking and diffusion on the surface.
- **A dilute gas of a few rigid molecules** has few, poorly mixing degrees of freedom. A single Nosé–Hoover thermostat may be non-ergodic there. If the vapour reservoir itself needs a temperature, CSVR or Langevin is safer.
- Use a temperature compute for **that group only** (e.g., `compute Tsub substrate temp` and `fix_modify ... temp Tsub`), so the thermostat reads the right temperature.

---

# 6. Ready-to-use LAMMPS recipes

Metal units: time in ps. With `timestep 0.001` (1 fs), 100 steps = 0.1 ps.

**Initial heat-up (not for measurement):**
```
fix 1 all nve
fix 2 all temp/berendsen 300.0 300.0 0.1
```

**Production NVT with Nosé–Hoover chains:**
```
fix 1 all nvt temp 300.0 300.0 0.1          # integrates itself: no fix nve
```

**Production NVT with CSVR:**
```
fix 1 all nve
fix 2 all temp/csvr 300.0 300.0 0.1 54324
```

**Robust NVT with Langevin:**
```
fix 1 all nve
fix 2 all langevin 300.0 300.0 0.1 48279 zero yes tally yes
```

**NPT:**
```
fix 1 all npt temp 300.0 300.0 0.1 iso 1.0 1.0 1.0
# or: barostat + CSVR thermostat
fix 1 all nph iso 1.0 1.0 1.0
fix 2 all temp/csvr 300.0 300.0 0.1 54324
```

**Thermostat only a substrate region (deposition-style):**
```
region rfrozen block INF INF INF INF INF 3.0      # placeholder: bottom layer (set your z values)
region rbath   block INF INF INF INF 3.0 8.0      # placeholder: middle substrate layer
group frozen  region rfrozen
group bath    region rbath
group mobile  subtract all frozen

fix freeze   frozen setforce 0.0 0.0 0.0
velocity     frozen set 0.0 0.0 0.0
fix move     mobile nve
compute Tbath bath temp
fix bathT    bath langevin 300.0 300.0 0.1 48279 zero yes
fix_modify   bathT temp Tbath
```

**Transport properties:**
```
fix 1 all temp/csvr 300.0 300.0 0.1 54324   # equilibrate (with fix nve)
fix 2 all nve
run 500000
unfix 1                                       # then measure in NVE
run 2000000
```

**Rules that apply to every recipe:**
- **One thermostat per atom.** Never put two thermostat fixes on the same atoms.
- **One integrator per atom.** `fix nvt` / `fix npt` already integrate: don't add `fix nve` to the same atoms. `temp/*` and `langevin` do **not** integrate: they need `fix nve`.

---

# 7. Choosing the parameter (cheat sheet)

| Thermostat | Parameter | Meaning | Typical starting value |
|---|---|---|---|
| Berendsen | $\tau$ (`Tdamp`) | relaxation time of $K$ | ~100 Δt (0.1 ps at 1 fs) |
| Andersen | $\nu\Delta t$ | bump probability per step | $10^{-4}$–$10^{-2}$ |
| Nosé–Hoover / chains | `Tdamp` (sets $Q$) | period of the temperature oscillation | ~100 Δt; too large → slow oscillations, too small → jittery |
| CSVR | $\tau$ (`Tdamp`) | how fast $K$ relaxes | ~100 Δt; results barely depend on it |
| Langevin | `damp` $= 1/\gamma$ | friction time | 0.1 ps for equilibration; much longer if dynamics matter |

**How to check any choice:**
1. $\langle\mathcal{T}\rangle$ should match $T_0$.
2. $\text{std}(\mathcal{T})/\langle\mathcal{T}\rangle$ should match $\sqrt{2/N_f}$ (use the right $N_f$: $3N$ for Langevin and Andersen, $3N - 3$ when momentum is conserved).
3. The conserved quantity ($H_{\text{NH}}$ or the effective energy) should stay flat.
4. Static averages should not change when you change the parameter.
5. If a transport property changes with the parameter, the thermostat is affecting it.

---

# 8. Common mistakes

| Mistake | What happens | Fix |
|---|---|---|
| Using rescaling or Berendsen for production | correct average, wrong fluctuations | switch to CSVR or NH chains after heat-up |
| Reusing the same random numbers (Langevin/Andersen) | atoms pushed together; box drifts; $\mathcal{T}$ blows up or fluctuates far too much | fresh random numbers every step, one per atom per direction |
| Random array of the wrong shape (e.g., `size=3` for all atoms) | every atom gets the same kick, so the whole box shakes | `size=(N, 3)` |
| Computing the thermostat update but using the old velocity | thermostat silently works at half strength | use the thermostatted velocity in the next lines |
| `fix nvt` + `fix nve` on the same atoms | atoms integrated twice: wrong dynamics | `fix nvt` alone |
| `fix temp/csvr` or `fix langevin` without `fix nve` | velocities change, atoms never move | add `fix nve` |
| Two thermostats on the same atoms | fight each other; wrong temperature | one thermostat per group |
| Wrong $N_f$ when checking fluctuations | false alarm, or a missed bug | $3N$ (Langevin, Andersen) or $3N-3$ (others, zero momentum) |
| Nosé–Hoover with a huge $Q$ | slow, persistent temperature oscillations | smaller `Tdamp` (≈ 100 Δt) |
| Single Nosé–Hoover on a small/stiff system | non-ergodic; wrong distributions | chains, CSVR or Langevin |
| Measuring $D$ with Langevin without removing the centre-of-mass drift | $D$ far too large | subtract centre-of-mass motion, or use `zero yes` |
| Measuring $D$ with strong Langevin or Andersen | $D$ too small, set by the thermostat | NVE or gentle CSVR / NH for that run |
| Panicking about big temperature swings in a small system | — | expected: $\sqrt{2/N_f}$ is 26% for 10 atoms |
| Thermostatting depositing molecules during impact | artificial damping of landing and surface motion | thermostat only a substrate region |

---

# 9. Self-test with answers

1. **Which thermostats give correct temperature fluctuations?**
   Andersen, Nosé–Hoover (if ergodic), NH chains, CSVR, Langevin. Not rescaling or Berendsen.

2. **You want a diffusion coefficient. Which thermostats should you avoid during the measurement?**
   Andersen and Langevin with strong friction. Best: NVE after equilibration, or CSVR / NH chains with gentle coupling.

3. **Why can a single Nosé–Hoover thermostat fail on a harmonic oscillator, while CSVR and Langevin don't?**
   Its smooth deterministic motion can get stuck on a limited set of orbits (non-ergodic). Randomness in CSVR and Langevin lets the system reach every state.

4. **Which thermostats do not conserve total momentum, and why does that matter?**
   Andersen and Langevin. The box random-walks, so you must use $N_f = 3N$ and remove centre-of-mass motion before computing diffusion.

5. **In LAMMPS, which thermostat fixes need `fix nve`?**
   `temp/rescale`, `temp/berendsen`, `temp/csvr` and `langevin`. Not `nvt` or `npt`, which integrate by themselves.

6. **You simulate molecules depositing onto a substrate. Where should the thermostat act?**
   Only on a bath region of the substrate (often a middle layer above a frozen bottom layer). The incoming molecules run in NVE.

7. **What is a safe default for production NVT if you're unsure?**
   CSVR (or NH chains), with `Tdamp` about 100 time steps.

8. **Your Nosé–Hoover temperature shows a slow oscillation that never dies out. What do you change?**
   Decrease `Tdamp` (i.e., decrease $Q$). Or switch to CSVR.

9. **A 10-atom simulation shows the temperature swinging between 0.7 and 1.4 with $T_0 = 1$. Is the thermostat broken?**
   Not necessarily: $\sqrt{2/30} \approx 26\%$ is expected. Check the average and compare std/mean with 0.26.

10. **How do you build an NPT run with CSVR in LAMMPS?**
    `fix nph` for the barostat and integration, plus `fix temp/csvr` for the thermostat.
