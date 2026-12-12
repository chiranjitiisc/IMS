# Ewald summation: the reciprocal-space part

Step-by-step notes, from the problem to the potential of each wave, with every number worked out.

**Units used throughout:** the Coulomb constant is 1, so two charges $q_1, q_2$ at distance $r$ have energy $q_1q_2/r$ and Poisson's equation is $\nabla^2\phi = -4\pi\rho$. In SI, replace $4\pi$ by $1/\varepsilon_0$ in Poisson's equation and $q_1q_2/r$ by $q_1q_2/(4\pi\varepsilon_0 r)$.

---

## Contents

1. The problem: why $1/r$ in a periodic box is hard
2. The Ewald split: why there is a reciprocal part at all
3. Waves that fit the box ($x$, $k$, $\cos(kx)$)
4. Building a repeating Gaussian out of waves
5. Finding the amounts of each wave (5.1 to 5.4)
6. The amounts for a Gaussian: $e^{-k^2\sigma^2/2}$
7. How many waves do we need?
8. Grids and PPPM
9. The potential of each wave: divide by $k^2$
10. Completing the picture: sine waves, 3D, energy, choosing $\sigma$ (short versions)
11. Cheat sheet
12. Common pitfalls
13. Appendix: Python checks (including a full Ewald check on NaCl)

---

## Notation

| Symbol | Meaning |
|---|---|
| $x$ | position along the box (distance from its left edge) |
| $L$ | box length; the box repeats every $L$. $V$ = box volume in 3D |
| $q$ | charge of an atom |
| $\sigma$ | width of the Ewald Gaussian cloud |
| $\alpha$ | Ewald splitting parameter (LAMMPS `g_ewald`), $\alpha = 1/(\sqrt{2}\,\sigma)$ |
| $m$ | wave number (whole number): how many wavelengths fit in the box |
| $\lambda$ | wavelength $= L/m$ |
| $k_m$ | wiggle rate of wave $m$: $k_m = 2\pi/\lambda = 2\pi m/L$ (radians per unit length) |
| $a_m$ | amount (height) of wave $m$ in a function |
| $\rho(x)$, $f(x)$ | charge density (the function we break into waves) |
| $\phi(x)$ | electrostatic potential (energy per unit charge) |
| $\langle g\rangle$ | average of $g$ over one box |
| $N$ | number of grid / sample points |
| $\varepsilon$ | accuracy tolerance |

---

## 1. The problem: why $1/r$ in a periodic box is hard

In MD with periodic boundaries the box repeats forever, so every charge interacts with every other charge **and all of their periodic copies**. The energy is a sum of $q_iq_j/r$ over infinitely many pairs.

**Toy example: 1D chain** $+1, -1, +1, -1, \dots$ with spacing 1. Energy of the centre $+1$ charge:

$$E = -2\left(1 - \tfrac{1}{2} + \tfrac{1}{3} - \tfrac{1}{4} + \dots\right) = -2\ln 2 = -1.386$$

| Cutoff (neighbours each side) | Running total |
|---|---|
| 1 | −2.000 |
| 2 | −1.000 |
| 3 | −1.667 |
| 4 | −1.167 |
| 9 | −1.491 |
| 10 | −1.291 |
| 12 | −1.306 |
| ∞ (exact) | −1.386 |

- Convergence is slow: the error shrinks only like $1/N$.
- The answer depends on where you cut off: 9 gives −1.491, 10 gives −1.291.
- In 3D it is worse: a shell at distance $r$ holds about $4\pi r^2$ charges, each contributing about $1/r$, so far shells do not get smaller. The sum is **conditionally convergent**: its value depends on the order of summation.

A plain Coulomb cutoff in MD therefore gives wrong, cutoff-dependent energies. Ewald fixes this.

---

## 2. The Ewald split: why there is a reciprocal part at all

On top of every point charge $q$, place a Gaussian cloud of $-q$ **and** a Gaussian cloud of $+q$ (net change zero). A 3D Gaussian cloud of total charge $q$:

$$\rho_{\text{cloud}}(r) = q\,(2\pi\sigma^2)^{-3/2}\,e^{-r^2/2\sigma^2}$$

Its potential (from Gauss's law) is $q\,\mathrm{erf}\!\left(r/\sqrt{2}\sigma\right)/r$. Regroup:

$$\underbrace{\frac{q\,\mathrm{erfc}(r/\sqrt{2}\sigma)}{r}}_{\text{A: point charge + }(-q)\text{ cloud}} \;+\; \underbrace{\frac{q\,\mathrm{erf}(r/\sqrt{2}\sigma)}{r}}_{\text{B: }(+q)\text{ cloud}} \;=\; \frac{q}{r}$$

with $\mathrm{erfc} = 1 - \mathrm{erf}$.

| $r$ (units of $\sigma$) | A: erfc/r | B: erf/r | point charge 1/r |
|---|---|---|---|
| 1 | 0.317 | 0.683 | 1.000 |
| 2 | 0.023 | 0.477 | 0.500 |
| 3 | 0.0009 | 0.332 | 0.333 |
| 5 | 0.0000001 | 0.200 | 0.200 |

- **Group A** is neutral from far away and dies within about $3\sigma$. It is summed in **real space** with a short cutoff.
- **Group B** keeps the full $1/r$ tail. Summing it in real space is **the original problem again**.

**Proof with the 1D chain ($\sigma = 1$).** Replace each point-charge term $2q/n$ with the cloud term $2q\,\mathrm{erf}(n/\sqrt{2})/n$:

| $n$ | point-charge term | cloud term | running total (clouds) |
|---|---|---|---|
| 1 | −2.000 | −1.365 | −1.365 |
| 2 | +1.000 | +0.954 | −0.411 |
| 3 | −0.667 | −0.665 | −1.076 |
| 4 | +0.500 | +0.500 | −0.576 |
| 10 | +0.200 | +0.200 | −0.700 |
| 11 | −0.182 | −0.182 | −0.882 |
| 12 | +0.167 | +0.167 | −0.716 |
| ∞ | | | −0.795 |

From $n = 3$ the cloud terms equal the point-charge terms, so the sum jumps by about ±0.18 per step, just as before.

**What is good about Group B is its shape, not its tail:** all the clouds together form a *smooth* repeating pattern, and smooth repeating patterns can be described by a few waves.

| Kind of function | Real space | Wave (reciprocal) space |
|---|---|---|
| Short-range, sharp (Group A) | cheap: few neighbours | expensive: many waves |
| Long-range, smooth (Group B) | expensive: many neighbours | cheap: few waves |
| Long-range and sharp (bare point charge) | expensive | expensive |

Splitting sends each piece to the space where it is cheap.

---

## 3. Waves that fit the box

### 3.1 What $x$, $k$ and $\cos(kx)$ are

- $x$ is a **position** (a distance). $\cos$ needs an **angle**.
- $k$ converts distance to angle: **how many radians the wave turns per unit length**.
- $kx$ = total angle turned after travelling a distance $x$.
- $\cos(kx)$ = where the wave is in its cycle at $x$: +1 crest, −1 trough, 0 crossing.

Picture a clock hand that turns as you walk along the box. One wavelength $\lambda$ = one full turn ($2\pi$ rad = 360°):

$$k = \frac{2\pi}{\lambda}$$

| Wave | $\lambda$ | $k$ (rad per unit) | $k$ (° per unit) | Turns in box ($L = 10$) |
|---|---|---|---|---|
| $m = 1$ | 10 | 0.6283 | 36° | 1 |
| $m = 2$ | 5 | 1.2566 | 72° | 2 |

Example: $m = 2$ at $x = 3$: angle $= 72° \times 3 = 216°$ ($= 3.770$ rad), $\cos 216° = -0.809$.

> **numpy pitfall:** `np.cos` always takes radians. `k = 2*np.pi*m/L` is already in radians, so use `np.cos(k*x)`. Do **not** apply `np.rad2deg` to `k` (that gives `k = 72`, read as 72 rad per unit). In degrees use `np.cos(np.deg2rad(72*x))`.

### 3.2 Which waves are allowed

The charge pattern repeats every $L$, so every wave must too: a **whole number of wavelengths** must fit in the box.

$$\lambda = \frac{L}{m}, \qquad k_m = \frac{2\pi m}{L}, \qquad m = 1, 2, 3, \dots$$

A wave that does not fit (e.g. $\lambda = 4$ in $L = 10$: 2.5 turns) ends the box at −1, while the copy in the next box starts at +1. That puts a fake jump at every boundary. The allowed waves join smoothly into every periodic image.

The spacing between allowed $k$ values is $2\pi/L$: a bigger box packs the allowed waves closer together.

### 3.3 Fact 1: every allowed wave averages to zero over the box

Average over the box, using $N$ evenly spaced points $x_j$:

$$\langle g\rangle \approx \frac{1}{N}\sum_{j=0}^{N-1} g(x_j)$$

(Stop at $x = L - \Delta x$: $x = L$ is the next box's $x = 0$.)

$m = 1$ at $x = 0,\dots,9$ (36° per unit):

| $x$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| $\cos(k_1x)$ | 1 | 0.809 | 0.309 | −0.309 | −0.809 | −1 | −0.809 | −0.309 | 0.309 | 0.809 |

Sum = 0. For $m = 2$ (72° per unit): $1, 0.309, -0.809, -0.809, 0.309, 1, 0.309, -0.809, -0.809, 0.309$, sum $= 2 + 4(0.309) - 4(0.809) = 0$.

$$\langle \cos(k_m x)\rangle = 0 \qquad (m \ge 1)$$

Reason: a whole number of wavelengths fits, so hills and valleys are equal. **Zero average is a consequence of fitting the box; fitting is the selection rule.**

---

## 4. Building a repeating Gaussian out of waves

One Gaussian bump (1D toy, total charge 1, width $\sigma = 1$) at $x = 0$, repeated every $L = 10$:

$$g(x) = \frac{1}{\sqrt{2\pi}\,\sigma}\,e^{-x^2/2\sigma^2}, \qquad \text{peak} = \frac{1}{\sqrt{2\pi}} = 0.3989$$

Written as waves:

$$f(x) = a_0 + a_1\cos(k_1x) + a_2\cos(k_2x) + \dots$$

| $m$ | $\lambda$ | $k$ | amount $a_m$ |
|---|---|---|---|
| 0 | flat | 0 | 0.1000 |
| 1 | 10 | 0.628 | 0.1642 |
| 2 | 5 | 1.257 | 0.0908 |
| 3 | 3.33 | 1.885 | 0.0338 |
| 4 | 2.5 | 2.513 | 0.0085 |
| 5 | 2 | 3.142 | 0.0014 |
| 6 | 1.67 | 3.770 | 0.0002 |
| 7 | 1.43 | 4.398 | 0.00001 |

- **At $x = 0$** all cosines are +1 (crests line up), so the amounts simply add:
  $0.1000 + 0.1642 + 0.0908 + 0.0338 + 0.0085 + 0.0014 + 0.0002 = 0.3989$, the peak.
- **At $x = 5$** $\cos(\pi m)$ alternates ±1, so the terms cancel:
  $0.1 - 0.1642 + 0.0908 - 0.0338 + 0.0085 - 0.0014 + 0.0002 \approx 0$.
- **Elsewhere** partial cancellation traces the sides of the bump.

**"A Gaussian in Fourier space"** = this short list of amounts $\{a_0, a_1, a_2, \dots\}$ instead of thousands of values $f(x)$. About 7 numbers describe the whole repeating Gaussian, including every periodic image.

---

## 5. Finding the amounts of each wave

**Goal:** given $f(x)$, find $a_0, a_1, a_2, \dots$ in $f = a_0 + \sum_m a_m\cos(k_mx)$.
**Difficulty:** at every point all waves are mixed together (like tasting a fruit-juice mix), so one value of $f$ only gives a total.

**Mystery function used for practice** ($L = 10$; built in advance so the answer can be checked):

$$f(x) = 0.3 + 0.5\cos(k_1x) + 0.2\cos(k_2x)$$

| $x$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| $f(x)$ | 1.0000 | 0.7663 | 0.2927 | −0.0163 | −0.0427 | 0 | −0.0427 | −0.0163 | 0.2927 | 0.7663 |

e.g. $f(1) = 0.3 + 0.5\cos 36° + 0.2\cos 72° = 0.3 + 0.4045 + 0.0618 = 0.7663$.

In Ewald, $f$ is the real charge density of the $+q$ clouds; the mystery function is just practice with a known answer.

### 5.1 The flat part: $a_0$ is the average

Average both sides; by Fact 1 every wave drops out:

$$\langle f\rangle = a_0 + a_1\underbrace{\langle\cos k_1x\rangle}_{0} + a_2\underbrace{\langle\cos k_2x\rangle}_{0} + \dots = a_0$$

$$\langle f\rangle = \frac{1.0000 + 0.7663 + 0.2927 - 0.0163 - 0.0427 + 0 - 0.0427 - 0.0163 + 0.2927 + 0.7663}{10} = \frac{3.0}{10} = 0.3 = a_0 \;\checkmark$$

For the Ewald clouds, $a_0$ = total charge / $L$. A real neutral box has $a_0 = 0$.

Plain averaging cannot give $a_1, a_2, \dots$ (they all average to zero), so we need a filter.

### 5.2 Two facts about multiplying waves

**Why multiply at all:** to stop the wave we want from cancelling while every other wave still cancels. Multiplying a wave by itself flips its valleys into hills.

| $x$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | avg |
|---|---|---|---|---|---|---|---|---|---|---|---|
| wave 1 | 1 | 0.809 | 0.309 | −0.309 | −0.809 | −1 | −0.809 | −0.309 | 0.309 | 0.809 | 0 |
| wave 1 × wave 1 | 1 | 0.654 | 0.095 | 0.095 | 0.654 | 1 | 0.654 | 0.095 | 0.095 | 0.654 | 0.5 |
| wave 2 × wave 1 | 1 | 0.25 | −0.25 | 0.25 | −0.25 | −1 | −0.25 | 0.25 | −0.25 | 0.25 | 0 |

Two trig formulas:

$$\cos(A+B) = \cos A\cos B - \sin A\sin B, \qquad \cos(A-B) = \cos A\cos B + \sin A\sin B$$

**Fact 2a (same wave → ½).** With $A = B = \theta$: $\cos 2\theta = 2\cos^2\theta - 1$, so

$$\cos^2(k_mx) = \tfrac12 + \tfrac12\cos(k_{2m}x) \quad\Rightarrow\quad \langle\cos^2(k_mx)\rangle = \tfrac12$$

(The square can't go negative; it swings between 0 and 1, so it averages ½.) Check at $m = 1$, $x = 1$: $0.809^2 = 0.6545 = 0.5 + 0.5\cos 72°$ ✓.

**Fact 2b (different waves → 0).** Adding the two formulas:

$$\cos(k_mx)\cos(k_nx) = \tfrac12\Big[\cos(k_{m-n}x) + \cos(k_{m+n}x)\Big]$$

For $m \neq n$ both are allowed waves, so both average to 0. Check at $m = 2$, $n = 1$, $x = 1$: $0.309 \times 0.809 = 0.25 = \tfrac12[\cos 36° + \cos 108°]$ ✓.
Example: $\cos(k_3x)\cos(k_1x) = \tfrac12[\cos(k_2x) + \cos(k_4x)]$.

$$\boxed{\langle\cos(k_mx)\cos(k_nx)\rangle = \begin{cases}\tfrac12 & m = n \ge 1\\ 0 & m \ne n\end{cases}}$$

The flat term ($m = 0$, the number 1): $\langle 1\cdot 1\rangle = 1$ (not ½) and $\langle 1\cdot\cos k_nx\rangle = 0$. That is why $a_0$ has no factor 2.

### 5.3 The trick: multiply by a test wave and average

$$\langle f\cos(k_1x)\rangle = a_0\cdot 0 + a_1\cdot\tfrac12 + a_2\cdot 0 + a_3\cdot 0 + \dots = \frac{a_1}{2}$$

$$\boxed{a_0 = \langle f\rangle, \qquad a_m = 2\,\langle f\cos(k_mx)\rangle \quad (m \ge 1)}$$

The test wave is a filter: it only lets through its own wave.

**Worked, $m = 1$:**

| $x$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| $f \times \cos(k_1x)$ | 1.0000 | 0.6200 | 0.0905 | 0.0050 | 0.0345 | 0 | 0.0345 | 0.0050 | 0.0905 | 0.6200 |

Sum $= 1 + 2(0.6200 + 0.0905 + 0.0050 + 0.0345) = 2.5$, average $= 0.25$, so $a_1 = 0.5$ ✓.

**Worked, $m = 2$:**

| $x$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| $f \times \cos(k_2x)$ | 1.0000 | 0.2368 | −0.2368 | 0.0132 | −0.0132 | 0 | −0.0132 | 0.0132 | −0.2368 | 0.2368 |

Sum $= 1.0$, average $= 0.1$, so $a_2 = 0.2$ ✓.

**Worked, $m = 3$** (test wave $1, -0.309, -0.809, 0.809, 0.309, -1, 0.309, 0.809, -0.809, -0.309$):

| $x$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| $f \times \cos(k_3x)$ | 1.0000 | −0.2368 | −0.2368 | −0.0132 | −0.0132 | 0 | −0.0132 | −0.0132 | −0.2368 | −0.2368 |

Sum $= 0$, so $a_3 = 0$ (f contains no $m = 3$ wave).

**Recovered:** $f = 0.3 + 0.5\cos(k_1x) + 0.2\cos(k_2x)$, exactly as built.

### 5.4 From sample points to the integral, and why the number of points matters

With $N$ points, spacing $\Delta x = L/N$, and $1/N = \Delta x/L$:

$$\langle g\rangle \approx \frac{1}{L}\sum_j g(x_j)\,\Delta x \;\xrightarrow{N\to\infty}\; \frac{1}{L}\int_0^L g(x)\,dx \qquad (\text{average = area ÷ length})$$

Any full box works ($0$ to $L$ or $-L/2$ to $L/2$). So:

$$\boxed{a_0 = \frac{1}{L}\int_{-L/2}^{L/2} f(x)\,dx, \qquad a_m = \frac{2}{L}\int_{-L/2}^{L/2} f(x)\cos(k_mx)\,dx}$$

**Too few points cannot tell waves apart (aliasing).** With 10 points, $m = 1$ (36°/unit) and $m = 9$ (324° = −36°/unit) take identical values at $x = 0..9$. Likewise $m = 2$ and $m = 8$. A 10-point "$m = 1$ detector" really measures $a_1 + a_9 + a_{11} + \dots$

**Rule: $N$ points can only resolve waves up to $m = N/2$.**

$a_1$ of the Gaussian ($\sigma = 1$, $L = 10$) from $N$ points:

| $N$ | $a_1$ estimate | note |
|---|---|---|
| 4 | 0.1995 | also counts $a_3$, $a_5$ (21 % high) |
| 6 | 0.1656 | also counts $a_5$ (0.9 % high) |
| 10 | 0.16417 | lookalikes ~$10^{-7}$ |
| 1000 | 0.16417 | |
| integral | 0.16417 | exact |

Two faces of the same recipe: **integral** on paper (exact formulas); **sum on a grid** in a computer (PPPM/FFT).

---

## 6. The amounts for a Gaussian: $e^{-k^2\sigma^2/2}$

With $\sigma = 1$, $L = 10$ the bump lies inside the box, so the integral can run to $\pm\infty$. (This stays exact even when bumps overlap: what neighbours put into the box equals what our bump puts out, shifted by $L$, and $\cos(k_mx)$ repeats every $L$.)

$$a_m = \frac{2}{L}\,I(k_m), \qquad I(k) = \int_{-\infty}^{\infty} g(x)\cos(kx)\,dx$$

**Intuition:** a long wave sees $\cos \approx 1$ across the bump, so $I \approx 1$ (the full charge). A short wave flips sign inside the bump, so $I \approx 0$.

**Derivation** ($I(0) = 1$):

1. $\dfrac{dI}{dk} = -\displaystyle\int x\,g(x)\sin(kx)\,dx$
2. Gaussian property: $\dfrac{dg}{dx} = -\dfrac{x}{\sigma^2}g$, so $x\,g = -\sigma^2\dfrac{dg}{dx}$, giving $\dfrac{dI}{dk} = \sigma^2\displaystyle\int \frac{dg}{dx}\sin(kx)\,dx$
3. Integrate by parts (boundary term 0): $\dfrac{dI}{dk} = -\sigma^2 k\,I(k)$
4. Solve with $I(0) = 1$: $\boxed{I(k) = e^{-k^2\sigma^2/2}}$

$$\boxed{a_0 = \frac{1}{L}, \qquad a_m = \frac{2}{L}\,e^{-k_m^2\sigma^2/2}}$$

| $m$ | $k_m$ | $k_m^2\sigma^2/2$ | $e^{-k_m^2\sigma^2/2}$ | $a_m = 0.2\times$ |
|---|---|---|---|---|
| 1 | 0.628 | 0.197 | 0.8209 | 0.1642 |
| 2 | 1.257 | 0.790 | 0.4540 | 0.0908 |
| 3 | 1.885 | 1.777 | 0.1692 | 0.0338 |
| 4 | 2.513 | 3.158 | 0.0425 | 0.0085 |
| 5 | 3.142 | 4.935 | 0.0072 | 0.0014 |
| 6 | 3.770 | 7.106 | 0.0008 | 0.0002 |

A Gaussian in $x$ stays a Gaussian in $k$ (width $1/\sigma$). Because $k^2$ is in the exponent, the amounts collapse, so few waves are needed.

---

## 7. How many waves do we need?

Keep waves until $e^{-k^2\sigma^2/2}$ drops below a tolerance $\varepsilon$:

$$k_{\max} = \frac{\sqrt{2\ln(1/\varepsilon)}}{\sigma}, \qquad m_{\max} = \left\lfloor \frac{k_{\max}L}{2\pi}\right\rfloor$$

$\sigma = 1$:

| $\varepsilon$ | $k_{\max}$ | $m_{\max}$ ($L = 10$) | $m_{\max}$ ($L = 20$) |
|---|---|---|---|
| $10^{-3}$ | 3.72 | 5 | 11 |
| $10^{-4}$ | 4.29 | 6 | 13 |
| $10^{-5}$ | 4.80 | 7 | 15 |

- **Tighter accuracy:** a few more waves (the decay is steep).
- **Wider clouds (bigger $\sigma$):** fewer waves ($k_{\max} \propto 1/\sigma$).
- **Bigger box:** $k_{\max}$ is unchanged, but allowed $k$ values are spaced $2\pi/L$, so more of them fit below it.
- **3D:** all combinations $(m_x, m_y, m_z)$ inside the cutoff: roughly $\tfrac43\pi m_{\max}^3$ wave vectors.

---

## 8. Grids and PPPM

### 8.1 Grid points

A **grid** (= **mesh**) is a fixed set of evenly spaced positions where values are stored, the "pixels" of the box. Our $x = 0, 1, \dots, 9$ was a 1D grid of 10 points. In 3D: e.g. $24\times24\times24$ points.

### 8.2 Spreading charge onto the grid

Atoms sit anywhere; the FFT needs values on the grid. Each atom shares its charge with the nearest grid points (closer gets more; weight $= 1 - $ distance for the simplest 2-point sharing):

| Atom | Shares |
|---|---|
| +1 at $x = 3.3$ | point 3: 0.7, point 4: 0.3 |
| −1 at $x = 7.6$ | point 7: −0.4, point 8: −0.6 |
| +1 at $x = 5.8$ | point 5: 0.2, point 6: 0.8 |

Total charge is conserved. LAMMPS `stencil order = 5` = smoother sharing over 5 points per direction.

### 8.3 What PPPM means

**PPPM = Particle–Particle Particle–Mesh.**

| Part | Ewald group | How |
|---|---|---|
| Particle–particle | A (erfc/r, short-range) | directly, pair by pair within the real-space cutoff |
| Particle–mesh | B (smooth clouds, long-range) | via the grid |

Particle–mesh steps each timestep:

1. **Spread** point charges onto the grid.
2. **FFT:** test-wave recipe for all waves at once, giving point-charge wave amounts.
3. **Solve:** multiply each amount by $e^{-k^2\sigma^2/2}$ (this is where the charges become Gaussian clouds), then by $4\pi/k^2$ (Section 9).
4. **Interpolate** potential and forces back to the atoms with the same weights.

`kspace_style ewald` computes the wave amounts directly from atom positions (every atom × every wave: exact but slow for large systems). `kspace_style pppm` uses the grid + FFT (much faster). Log lines like `grid = 24 24 24` and `stencil order = 5` describe the mesh and the sharing.

### 8.4 Spreading is not the Ewald Gaussian

| | Grid sharing | Ewald Gaussian |
|---|---|---|
| Job | bookkeeping: put charge on the grid | physics: split $1/r$ |
| Shape | small tent over 2 (or 5) points | Gaussian of width $\sigma$ (`g_ewald`) |
| Applied | step 1 (spread) | step 3, as a factor per wave |

Point charge $q$ at $x_0$ versus a Gaussian cloud of the same charge centred at $x_0$ (cos part shown; see 10.1 for the sin part):

$$\text{point: } a_m = \frac{2}{L}\,q\cos(k_mx_0) \qquad\qquad \text{Gaussian: } a_m = \frac{2}{L}\,q\,e^{-k_m^2\sigma^2/2}\cos(k_mx_0)$$

A point charge has every wave at full strength. **A Gaussian is a point charge with its short waves turned down by $e^{-k^2\sigma^2/2}$.** Because that factor kills short waves, the grid only needs to resolve up to $k_{\max}$. (The tent sharing also smooths slightly; LAMMPS corrects for this in step 3.)

---

## 9. The potential of each wave: divide by $k^2$

**Goal:** the potential $\phi(x)$ (energy of charge $q$ at $x$ is $q\phi$; force is $-q\,d\phi/dx$), without summing $q/r$ over all charges.

**Poisson's equation from Gauss's law.** Thin slice between $x$ and $x + dx$, area $A$:

$$\big[E(x+dx) - E(x)\big]A = 4\pi\rho A\,dx \;\Rightarrow\; \frac{dE}{dx} = 4\pi\rho, \qquad E = -\frac{d\phi}{dx} \;\Rightarrow\; \boxed{\frac{d^2\phi}{dx^2} = -4\pi\rho}$$

(Positive charge, so the potential curves downward into a hill.)

**One wave.** $\rho = A\cos(kx)$, guess $\phi = B\cos(kx)$:

$$\frac{d^2\phi}{dx^2} = -k^2B\cos(kx) = -4\pi A\cos(kx) \;\Rightarrow\; \boxed{B = \frac{4\pi}{k^2}A}$$

A wave of charge gives a wave of potential with the same shape and the same $k$, scaled by $4\pi/k^2$: **one division per wave, no sum over atoms**.

- Long waves (small $k$): large regions of the same sign give a big potential.
- Short waves: + and − alternate closely and cancel, giving a small potential.

**Our Gaussian clouds ($\sigma = 1$, $L = 10$):**

| $m$ | $k^2$ | $4\pi/k^2$ | charge amount $a_m$ | potential amount |
|---|---|---|---|---|
| 1 | 0.395 | 31.83 | 0.1642 | 5.226 |
| 2 | 1.579 | 7.958 | 0.0908 | 0.723 |
| 3 | 3.553 | 3.537 | 0.0338 | 0.120 |
| 4 | 6.317 | 1.989 | 0.0085 | 0.0169 |
| 5 | 9.870 | 1.273 | 0.0014 | 0.0018 |

$$\phi(x) = \sum_{m \ne 0} \frac{4\pi}{k_m^2}\,a_m\cos(k_mx)$$

Two shrinking factors ($e^{-k^2\sigma^2/2}$ and $1/k^2$) make the potential converge even faster than the charge.

**The $k = 0$ term:** $4\pi/0$ would blow up, but $a_0$ = average charge = 0 in a neutral box, so it is left out. Ewald/PPPM require a neutral box (or add a uniform neutralising background).

---

## 10. Completing the picture (short versions)

These pieces finish the derivation. They are given briefly here; each can be expanded step by step like the sections above.

### 10.1 Charges not at $x = 0$: cosine and sine waves

A bump centred at $x_0$ needs both cosines and sines:

$$\cos\big(k(x - x_0)\big) = \cos(kx)\cos(kx_0) + \sin(kx)\sin(kx_0)$$

For many atoms, the cosine amount $\propto \sum_j q_j\cos(kx_j)$ and the sine amount $\propto \sum_j q_j\sin(kx_j)$. Both are packed into one complex number, the **structure factor**:

$$S(k) = \sum_j q_j\,e^{ikx_j} = \sum_j q_j\cos(kx_j) + i\sum_j q_j\sin(kx_j), \qquad |S(k)|^2 = \Big(\sum_j q_j\cos kx_j\Big)^2 + \Big(\sum_j q_j\sin kx_j\Big)^2$$

### 10.2 3D: wave vectors

$$\mathbf{k} = 2\pi\left(\frac{m_x}{L_x}, \frac{m_y}{L_y}, \frac{m_z}{L_z}\right), \qquad \text{wave } \cos(\mathbf{k}\cdot\mathbf{r}), \qquad k^2 = |\mathbf{k}|^2$$

Since $\nabla^2\cos(\mathbf{k}\cdot\mathbf{r}) = -|\mathbf{k}|^2\cos(\mathbf{k}\cdot\mathbf{r})$, Poisson again gives $\phi_{\mathbf{k}} = \dfrac{4\pi}{|\mathbf{k}|^2}\rho_{\mathbf{k}}$.

### 10.3 The energy

Energy of each point charge in the potential of all the $+q$ clouds, with ½ to avoid double counting pairs:

$$E_{\text{recip}} = \frac{1}{2V}\sum_{\mathbf{k}\ne 0} \underbrace{\frac{4\pi}{k^2}}_{\text{Poisson}}\;\underbrace{e^{-k^2\sigma^2/2}}_{\text{Gaussian clouds}}\;\underbrace{|S(\mathbf{k})|^2}_{\text{atom positions}}, \qquad S(\mathbf{k}) = \sum_j q_j\,e^{i\mathbf{k}\cdot\mathbf{r}_j}$$

(sum over all $\mathbf{k} \ne 0$, both $\mathbf{k}$ and $-\mathbf{k}$; the $1/V$ comes from the box average). Using $\alpha = 1/(\sqrt2\sigma)$: $e^{-k^2\sigma^2/2} = e^{-k^2/4\alpha^2}$, which is the textbook form.

This includes each charge sitting in **its own** $+q$ cloud, which is not a real interaction, so it is removed:

$$E_{\text{self}} = -\frac{1}{\sqrt{2\pi}\,\sigma}\sum_j q_j^2 = -\frac{\alpha}{\sqrt\pi}\sum_j q_j^2$$

The real-space part (Group A), with ′ meaning skip $i = j$ in the home box:

$$E_{\text{real}} = \frac12\sum_i\sum_j\sum_{\mathbf{n}}{}' \frac{q_iq_j\,\mathrm{erfc}\!\left(|\mathbf{r}_{ij} + \mathbf{n}L|/\sqrt2\sigma\right)}{|\mathbf{r}_{ij} + \mathbf{n}L|}$$

$$\boxed{E = E_{\text{real}} + E_{\text{recip}} + E_{\text{self}}}$$

### 10.4 Choosing $\sigma$ (the trade-off)

- **Small $\sigma$:** Group A dies fast (short real-space cutoff), but $k_{\max} \propto 1/\sigma$, so many waves are needed.
- **Large $\sigma$:** few waves, but a long real-space cutoff.
- **The total does not depend on $\sigma$**, only the split between the parts does. $\sigma$ is chosen to balance cost.

**Check: NaCl (rock salt), nearest-neighbour distance 1, 8-ion cubic cell ($L = 2$)** (script in the appendix):

| $\sigma$ | $E_{\text{real}}$ | $E_{\text{recip}}$ | $E_{\text{self}}$ | total | Madelung $= -E/4$ |
|---|---|---|---|---|---|
| 0.3 | −0.0205 | 3.6687 | −10.6385 | −6.9903 | 1.747565 |
| 0.5 | −0.9426 | 0.3354 | −6.3831 | −6.9903 | 1.747565 |

Reference Madelung constant for NaCl: 1.747565 ✓. The parts change with $\sigma$; the total does not.

In LAMMPS, `kspace_style pppm 1e-5` (or `ewald 1e-5`) sets the accuracy; LAMMPS then picks `g_ewald` ($\alpha = 1/\sqrt2\sigma$) and the wave/grid limits to meet it, given your real-space cutoff.

---

## 11. Cheat sheet

| What | Formula |
|---|---|
| Allowed waves | $k_m = 2\pi m/L$ (3D: $\mathbf{k} = 2\pi(m_x/L_x, m_y/L_y, m_z/L_z)$) |
| Average over box | $\langle g\rangle = \frac1L\int_0^L g\,dx \approx \frac1N\sum_j g(x_j)$ |
| Fact 1 | $\langle\cos k_mx\rangle = 0$ for $m \ge 1$ |
| Facts 2a, 2b | $\langle\cos k_mx\cos k_nx\rangle = \tfrac12$ if $m = n \ge 1$, else 0 |
| Amounts (recipe) | $a_0 = \langle f\rangle$, $a_m = 2\langle f\cos k_mx\rangle$ |
| Gaussian amounts | $a_m = \frac2L e^{-k_m^2\sigma^2/2}$, $a_0 = \frac1L$ |
| Point vs Gaussian | Gaussian amount = point amount × $e^{-k^2\sigma^2/2}$ |
| How many waves | $k_{\max} = \sqrt{2\ln(1/\varepsilon)}/\sigma$, $m_{\max} = \lfloor k_{\max}L/2\pi\rfloor$ |
| Grid resolution | $N$ points resolve $m \le N/2$ |
| Poisson | $d^2\phi/dx^2 = -4\pi\rho$ |
| Potential per wave | $\phi_k = \frac{4\pi}{k^2}\rho_k$ ($k \ne 0$) |
| Reciprocal energy | $E_{\text{recip}} = \frac1{2V}\sum_{\mathbf{k}\ne0}\frac{4\pi}{k^2}e^{-k^2\sigma^2/2}|S(\mathbf{k})|^2$ |
| Self energy | $E_{\text{self}} = -\frac{1}{\sqrt{2\pi}\sigma}\sum_j q_j^2$ |
| Splitting parameter | $\alpha = 1/(\sqrt2\sigma)$ (LAMMPS `g_ewald`) |

---

## 12. Common pitfalls

1. **Radians vs degrees:** `np.cos(k*x)` with `k = 2*np.pi*m/L`. Never `np.rad2deg(k)`.
2. **Waves that don't fit the box** create fake jumps at boundaries; only $k = 2\pi m/L$ is allowed.
3. **$k = 0$:** excluded; requires a neutral box.
4. **Too coarse a grid:** short waves masquerade as long ones (aliasing, $m \le N/2$).
5. **Grid sharing ≠ Ewald Gaussian:** the Gaussian enters as $e^{-k^2\sigma^2/2}$ in wave space.
6. **Factor 2:** in the cosine form $a_m$ has a factor 2 (because $\langle\cos^2\rangle = \tfrac12$); $a_0$ does not. In the complex form ($e^{ikx}$, summing over $\pm k$) the factor 2 disappears because $k$ and $-k$ each carry half. Both are the same thing written differently.
7. **Self term:** forgetting $E_{\text{self}}$ gives a large error (it is the biggest term in the NaCl check).

---

## 13. Appendix: Python checks

### A1. Recover the mystery amounts from 10 points

```python
import numpy as np

L = 10
x = np.arange(10)                 # grid points 0..9 (x = 10 is the next box)
k = lambda m: 2 * np.pi * m / L   # radians per unit length

f = 0.3 + 0.5 * np.cos(k(1) * x) + 0.2 * np.cos(k(2) * x)

a0 = f.mean()
print("a0 =", round(a0, 4))
for m in [1, 2, 3, 4]:
    am = 2 * np.mean(f * np.cos(k(m) * x))
    print(f"a{m} = {am:.4f}")
# a0 = 0.3, a1 = 0.5, a2 = 0.2, a3 = 0.0, a4 = 0.0
```

### A2. Gaussian amounts: numerical vs formula, and aliasing

```python
import numpy as np

L, sigma = 10, 1.0
k = lambda m: 2 * np.pi * m / L

def f(x):   # repeating Gaussian bump, total charge 1 per box
    return sum(np.exp(-(x - n * L)**2 / (2 * sigma**2))
               for n in range(-3, 4)) / (np.sqrt(2 * np.pi) * sigma)

for N in [4, 6, 10, 1000]:
    x = np.arange(N) * L / N
    a1 = 2 / N * np.sum(f(x) * np.cos(k(1) * x))
    print(N, round(a1, 5))
print("formula", 2 / L * np.exp(-k(1)**2 * sigma**2 / 2))   # 0.16417
```

### A3. Full Ewald check on NaCl (real + reciprocal + self)

```python
import numpy as np
from scipy.special import erfc

def ewald_energy(pos, q, L, sigma, rcut, mmax):
    """Ewald energy (Coulomb constant = 1) for a cubic box of side L."""
    V = L**3
    # real space: point charge + its -q cloud -> q erfc(r/(sqrt2 sigma))/r
    E_real = 0.0
    nimg = int(np.ceil(rcut / L))
    shifts = np.array([[i, j, k] for i in range(-nimg, nimg + 1)
                       for j in range(-nimg, nimg + 1)
                       for k in range(-nimg, nimg + 1)]) * L
    for i in range(len(q)):
        for j in range(len(q)):
            d = pos[j] - pos[i] + shifts
            r = np.linalg.norm(d, axis=1)
            mask = (r > 1e-12) & (r < rcut)
            E_real += 0.5 * q[i] * q[j] * np.sum(
                erfc(r[mask] / (np.sqrt(2) * sigma)) / r[mask])
    # reciprocal space: (1/2V) sum_k (4pi/k^2) exp(-k^2 sigma^2/2) |S(k)|^2
    E_recip = 0.0
    rng = range(-mmax, mmax + 1)
    for mx in rng:
        for my in rng:
            for mz in rng:
                if mx == my == mz == 0:
                    continue                       # k = 0 left out (neutral box)
                kvec = 2 * np.pi * np.array([mx, my, mz]) / L
                k2 = kvec @ kvec
                S = np.sum(q * np.exp(1j * pos @ kvec))   # structure factor
                E_recip += (4 * np.pi / k2) * np.exp(-k2 * sigma**2 / 2) * abs(S)**2
    E_recip /= (2 * V)
    # self term: each charge with its own +q cloud
    E_self = -np.sum(q**2) / (np.sqrt(2 * np.pi) * sigma)
    return E_real, E_recip, E_self

# rock salt: 8-ion cubic cell, nearest-neighbour distance 1, L = 2
base = np.array([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], float)
pos = np.vstack([base, base + [1, 0, 0]])
q = np.array([1, 1, 1, 1, -1, -1, -1, -1], float)

for sigma in [0.3, 0.5]:
    Er, Ek, Es = ewald_energy(pos, q, 2.0, sigma,
                              rcut=6 * sigma, mmax=int(np.ceil(4.5 / sigma)))
    E = Er + Ek + Es
    print(f"sigma={sigma}: real={Er:.4f} recip={Ek:.4f} self={Es:.4f} "
          f"total={E:.4f} Madelung={-E/4:.6f}")
# Madelung = 1.747565 for both sigma values (reference 1.747565)
```
