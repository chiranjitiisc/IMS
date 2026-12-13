# Ewald summation: the real-space part (SI units)

Step-by-step notes, written with the splitting parameter $\alpha$ and in **SI units throughout**: where the real-space term comes from, every derivation in small steps (using integration by parts and Gauss's law), worked numbers, forces, the cutoff and the self term. Companion to *Ewald_reciprocal_space_notes.md*.

---

## Contents

0. Constants and two tools (integration by parts, the error function)
1. Where the real-space part comes from
2. The Gaussian charge cloud
3. Charge inside radius $r$ of a cloud
4. Field of a cloud (Gauss's law)
5. Potential of a cloud: $\dfrac{q\,\mathrm{erf}(\alpha r)}{4\pi\varepsilon_0 r}$
6. The screened charge: $\dfrac{q\,\mathrm{erfc}(\alpha r)}{4\pi\varepsilon_0 r}$
7. How fast erfc dies
8. The real-space energy (worked 1D example)
9. The self term
10. Real-space forces
11. Choosing the cutoff and $\alpha$
12. Cheat sheet
13. Common pitfalls
14. Appendix: Python checks (all in SI)

---

## Notation

| Symbol | Meaning | SI unit |
|---|---|---|
| $q, q_i, q_j$ | charges | C |
| $r$, $r_{ij}$ | distance; distance between atoms $i$ and $j$ | m |
| $\alpha$ | Ewald splitting parameter (LAMMPS `g_ewald`). Large $\alpha$ = narrow cloud | m⁻¹ |
| $\rho_G(r)$ | charge density of the Gaussian cloud | C m⁻³ |
| $Q(r)$ | charge of a cloud inside a sphere of radius $r$ | C |
| $E(r)$ | electric field (radial) | V m⁻¹ = N C⁻¹ |
| $\phi(r)$ | electrostatic potential | V |
| $U$ | energy | J |
| $\mathbf F$ | force | N |
| $\varepsilon_0$ | vacuum permittivity | F m⁻¹ |
| $r_c$ | real-space cutoff | m |
| $L$, $\mathbf{n}$ | box length; image shift (whole-number vector) | m; – |

(Energy is written $U$ here so it doesn't clash with the field $E$.)

---

## 0. Constants and two tools

### 0.1 Constants

| Quantity | Value |
|---|---|
| Vacuum permittivity $\varepsilon_0$ | $8.854\times10^{-12}$ F m⁻¹ |
| Coulomb factor $\dfrac{1}{4\pi\varepsilon_0}$ | $8.988\times10^{9}$ N m² C⁻² |
| Elementary charge $e$ | $1.602\times10^{-19}$ C |
| $\dfrac{e^2}{4\pi\varepsilon_0\cdot 1\,\text{Å}}$ | $2.307\times10^{-18}$ J $= 14.400$ eV |
| $\dfrac{e}{4\pi\varepsilon_0\cdot 1\,\text{Å}}$ | $14.400$ V |

Coulomb's law between two point charges: $U = \dfrac{q_1q_2}{4\pi\varepsilon_0 r}$, $\;F = \dfrac{q_1q_2}{4\pi\varepsilon_0 r^2}$.

### 0.2 Integration by parts

Recall:

$$\boxed{\int f\,dg = fg - \int g\,df}$$

With limits: $\displaystyle\int_a^b f\,dg = \Big[fg\Big]_a^b - \int_a^b g\,df$.

How to use it: split the integrand into a piece $f$ that gets simpler when differentiated ($df$) and a piece $dg$ that you can integrate ($g$). Here $f$ and $g$ are just placeholder names for this formula.

### 0.3 The error function

The integral of a bell curve has no formula in elementary functions, so it gets its own name:

$$\boxed{\mathrm{erf}(z) = \frac{2}{\sqrt\pi}\int_0^z e^{-t^2}\,dt}$$

- It is the area under the bell curve $e^{-t^2}$ from $0$ to $z$, scaled so the total area from $0$ to $\infty$ is 1.
- So $\mathrm{erf}(0) = 0$ and $\mathrm{erf}(\infty) = 1$: a smooth switch from 0 to 1.
- Its slope is the bell curve itself: $\dfrac{d}{dz}\mathrm{erf}(z) = \dfrac{2}{\sqrt\pi}e^{-z^2}$.
- For small $z$: $\mathrm{erf}(z) \approx \dfrac{2}{\sqrt\pi}z$.
- Rearranged: $\displaystyle\int_0^z e^{-t^2}\,dt = \frac{\sqrt\pi}{2}\,\mathrm{erf}(z)$.

The argument $z$ is always dimensionless. In these notes it is $z = \alpha r$ (m⁻¹ × m).

The **complementary** error function is what is left over:

$$\boxed{\mathrm{erfc}(z) = 1 - \mathrm{erf}(z) = \frac{2}{\sqrt\pi}\int_z^\infty e^{-t^2}\,dt}$$

| $z$ | 0 | 0.25 | 0.5 | 1 | 1.5 | 2 | 2.5 | 3 |
|---|---|---|---|---|---|---|---|---|
| erf$(z)$ | 0 | 0.2763 | 0.5205 | 0.8427 | 0.9661 | 0.9953 | 0.9996 | 0.99998 |
| erfc$(z)$ | 1 | 0.7237 | 0.4795 | 0.1573 | 0.0339 | 0.0047 | 0.0004 | 0.000022 |

---

## 1. Where the real-space part comes from

In a periodic box, the direct sum of $\dfrac{q_iq_j}{4\pi\varepsilon_0 r}$ over all charges and images converges slowly and depends on where you cut it off. (1D chain of $\pm e$ with spacing 1 Å: the exact energy of one ion is $-2\ln2 \times 14.400$ eV $= -19.962$ eV, but stopping after 9 neighbours gives $-21.47$ eV and after 10 gives $-18.59$ eV.)

**Ewald's trick:** on top of every point charge $q$, add a Gaussian cloud of $-q$ **and** a Gaussian cloud of $+q$. Together they add zero charge, so nothing physical changes. Then regroup:

| Group | What it contains | Potential | Where it is summed |
|---|---|---|---|
| **A** | point charge $q$ + its $-q$ cloud | $\dfrac{q\,\mathrm{erfc}(\alpha r)}{4\pi\varepsilon_0 r}$, dies fast | **real space** (this file) |
| **B** | the $+q$ clouds | $\dfrac{q\,\mathrm{erf}(\alpha r)}{4\pi\varepsilon_0 r}$, smooth, long-range | reciprocal space |

$$\frac{q\,\mathrm{erfc}(\alpha r)}{4\pi\varepsilon_0 r} + \frac{q\,\mathrm{erf}(\alpha r)}{4\pi\varepsilon_0 r} = \frac{q}{4\pi\varepsilon_0 r}$$

The rest of this file derives where erf and erfc come from, why group A dies fast, and how to use it.

---

## 2. The Gaussian charge cloud

Its charge density is

$$\boxed{\rho_G(r) = q\left(\frac{\alpha}{\sqrt\pi}\right)^3 e^{-\alpha^2r^2}}$$

Let's understand the terms:

- $q$: total charge of the cloud (C).
- $r$: distance from the centre of the Gaussian (m).
- $\alpha$: parameter controlling the width of the Gaussian (m⁻¹). The cloud's size is about $1/\alpha$: **large $\alpha$ = narrow cloud, small $\alpha$ = wide cloud.**
- $e^{-\alpha^2r^2}$: determines how the charge density decreases with distance. It is 1 at the centre, $e^{-1} = 0.37$ at $r = 1/\alpha$, and $e^{-4} = 0.018$ at $r = 2/\alpha$.
- $(\alpha/\sqrt\pi)^3$: units m⁻³, so $\rho_G$ is in C m⁻³. It is the normalisation that makes the total charge exactly $q$ (checked in Section 3 by letting $r \to \infty$).

**Notice something important: how $\alpha$ relates to the width $\sigma$.** The same cloud is often written with a width $\sigma$ as $e^{-r^2/2\sigma^2}$ (this is how the reciprocal-space notes write it). Matching the exponents:

$$\alpha^2 r^2 = \frac{r^2}{2\sigma^2} \quad\Rightarrow\quad \boxed{\alpha = \frac{1}{\sqrt2\,\sigma}}, \qquad \sigma = \frac{1}{\sqrt2\,\alpha}$$

The $\sqrt\pi$ appears only in the prefactor $(\alpha/\sqrt\pi)^3$, not in the link between $\alpha$ and $\sigma$. Check that the prefactors agree:

$$\left(\frac{\alpha}{\sqrt\pi}\right)^3 = \left(\frac{1}{\sqrt2\,\sigma\sqrt\pi}\right)^3 = (2\pi\sigma^2)^{-3/2} \;\checkmark$$

**Why a Gaussian?** Its potential has a closed form (erf, below), and its wave amounts are also Gaussian (reciprocal notes). Both halves of Ewald become simple.

---

## 3. Charge inside radius $r$ of a cloud

Add up the charge in thin spherical shells (shell at radius $s$, thickness $ds$, volume $4\pi s^2ds$):

$$Q(r) = \int_0^r \rho_G(s)\,4\pi s^2\,ds = \frac{4\pi q\,\alpha^3}{\pi^{3/2}}\underbrace{\int_0^r s^2 e^{-\alpha^2s^2}\,ds}_{J(r)} = \frac{4q\alpha^3}{\sqrt\pi}\,J(r)$$

**Step 1: choose $f$ and $dg$.** Write $s^2e^{-\alpha^2s^2} = s\cdot\big(s\,e^{-\alpha^2s^2}\big)$:

$$f = s, \quad df = ds, \qquad dg = s\,e^{-\alpha^2s^2}\,ds, \quad g = -\frac{e^{-\alpha^2s^2}}{2\alpha^2}$$

(Check $g$: $\dfrac{d}{ds}\left[-\dfrac{e^{-\alpha^2s^2}}{2\alpha^2}\right] = -\dfrac{-2\alpha^2 s}{2\alpha^2}e^{-\alpha^2s^2} = s\,e^{-\alpha^2s^2}$ ✓.)

**Step 2: apply $\int f\,dg = fg - \int g\,df$.**

$$J(r) = \left[-\frac{s\,e^{-\alpha^2s^2}}{2\alpha^2}\right]_0^r + \frac{1}{2\alpha^2}\int_0^r e^{-\alpha^2s^2}\,ds = -\frac{r\,e^{-\alpha^2r^2}}{2\alpha^2} + \frac{1}{2\alpha^2}\int_0^r e^{-\alpha^2s^2}\,ds$$

**Step 3: turn the last integral into erf.** We need

$$\frac{1}{2\alpha^2}\int_0^r e^{-\alpha^2s^2}\,ds$$

*3a. Substitute* $t = \alpha s$. Then $ds = \dfrac{dt}{\alpha}$, and the limits change from $s = 0 \to t = 0$ and $s = r \to t = \alpha r$:

$$\int_0^r e^{-\alpha^2s^2}\,ds = \frac{1}{\alpha}\int_0^{\alpha r} e^{-t^2}\,dt$$

*3b. Use the definition of erf* (Section 0.3), rearranged as $\displaystyle\int_0^z e^{-t^2}\,dt = \frac{\sqrt\pi}{2}\,\mathrm{erf}(z)$, with $z = \alpha r$:

$$\int_0^r e^{-\alpha^2s^2}\,ds = \frac{1}{\alpha}\cdot\frac{\sqrt\pi}{2}\,\mathrm{erf}(\alpha r) = \frac{\sqrt\pi}{2\alpha}\,\mathrm{erf}(\alpha r)$$

*3c. Multiply by* $\dfrac{1}{2\alpha^2}$:

$$\frac{1}{2\alpha^2}\int_0^r e^{-\alpha^2s^2}\,ds = \frac{1}{2\alpha^2}\cdot\frac{\sqrt\pi}{2\alpha}\,\mathrm{erf}(\alpha r) = \frac{\sqrt\pi}{4\alpha^3}\,\mathrm{erf}(\alpha r)$$

*3d. Put it back into* $J(r)$:

$$J(r) = \frac{\sqrt\pi}{4\alpha^3}\,\mathrm{erf}(\alpha r) - \frac{r\,e^{-\alpha^2r^2}}{2\alpha^2}$$

**Step 4: multiply by the prefactor** $4q\alpha^3/\sqrt\pi$, term by term:

$$\frac{4q\alpha^3}{\sqrt\pi}\cdot\frac{\sqrt\pi}{4\alpha^3}\,\mathrm{erf}(\alpha r) = q\,\mathrm{erf}(\alpha r), \qquad \frac{4q\alpha^3}{\sqrt\pi}\cdot\frac{r\,e^{-\alpha^2r^2}}{2\alpha^2} = \frac{2q\alpha r}{\sqrt\pi}\,e^{-\alpha^2r^2}$$

$$\boxed{Q(r) = q\left[\mathrm{erf}(\alpha r) - \frac{2\alpha r}{\sqrt\pi}\,e^{-\alpha^2r^2}\right]}$$

**Check:** as $r \to \infty$, erf $\to 1$ and $r\,e^{-\alpha^2r^2} \to 0$, so $Q(\infty) = q$ ✓. The prefactor $(\alpha/\sqrt\pi)^3$ is exactly right. (No $\varepsilon_0$ appears here: this is just counting charge.)

| $\alpha r$ | 0.25 | 0.5 | 1 | 1.5 | 2 | 2.5 | 3 |
|---|---|---|---|---|---|---|---|
| $Q(r)/q$ (fraction of cloud inside) | 0.011 | 0.081 | 0.428 | 0.788 | 0.954 | 0.994 | 0.9996 |

---

## 4. Field of a cloud (Gauss's law)

Gauss's law in SI:

$$\boxed{\oint \vec E\cdot d\vec s = \frac{Q_{enc}}{\varepsilon_0}}$$

where $d\vec s$ is an outward area element of a closed surface and $Q_{enc}$ is the charge enclosed.

The cloud is spherical, so its field points radially and has the same size everywhere on a sphere of radius $r$. On that sphere $\vec E\cdot d\vec s = E\,ds$, and the total area is $4\pi r^2$:

$$\oint \vec E\cdot d\vec s = E(r)\cdot 4\pi r^2 = \frac{Q(r)}{\varepsilon_0} \quad\Rightarrow\quad \boxed{E(r) = \frac{Q(r)}{4\pi\varepsilon_0\,r^2}}$$

Only the charge **inside** radius $r$ matters. Far away ($Q \to q$) the field is $\dfrac{q}{4\pi\varepsilon_0 r^2}$, like a point charge. Close in, it is much weaker, because most of the cloud is still outside.

---

## 5. Potential of a cloud: $\dfrac{q\,\mathrm{erf}(\alpha r)}{4\pi\varepsilon_0 r}$

### 5.1 Where the integration limits come from

The field is the slope of the potential, $E = -\dfrac{d\phi}{ds}$. Integrating a slope between two points gives the **change** in potential between them:

$$\phi(b) - \phi(a) = -\int_a^b E(s)\,ds$$

The only place where the potential is known in advance is far away, where the cloud has no effect: $\phi(\infty) = 0$. So take $a = r$ and $b = \infty$:

$$0 - \phi(r) = -\int_r^\infty E(s)\,ds \quad\Rightarrow\quad \phi(r) = \int_r^\infty E(s)\,ds = \frac{1}{4\pi\varepsilon_0}\int_r^\infty \frac{Q(s)}{s^2}\,ds$$

(using $E = Q/4\pi\varepsilon_0 s^2$ from Section 4). Integrating from $0$ to $r$ instead would only give the **drop** $\phi(0) - \phi(r)$, and $\phi(0)$ is not known in advance.

### 5.2 Step 1: get $Q'$ by differentiating $Q$

From Section 3:

$$Q(s) = q\left[\mathrm{erf}(\alpha s) - \frac{2\alpha s}{\sqrt\pi}e^{-\alpha^2s^2}\right]$$

Differentiate term by term. For the first term use $\dfrac{d}{ds}\mathrm{erf}(\alpha s) = \dfrac{2\alpha}{\sqrt\pi}e^{-\alpha^2s^2}$; for the second use the product rule:

$$Q'(s) = q\left[\frac{2\alpha}{\sqrt\pi}e^{-\alpha^2s^2} - \frac{2\alpha}{\sqrt\pi}e^{-\alpha^2s^2} - \frac{2\alpha s}{\sqrt\pi}\left(-2\alpha^2 s\right)e^{-\alpha^2s^2}\right]$$

The first two terms cancel:

$$\boxed{Q'(s) = \frac{4q\alpha^3}{\sqrt\pi}\,s^2e^{-\alpha^2s^2}}$$

### 5.3 Step 2: integration by parts

Choose

$$f = Q(s), \quad df = Q'(s)\,ds = \frac{4q\alpha^3}{\sqrt\pi}s^2e^{-\alpha^2s^2}\,ds, \qquad dg = \frac{ds}{s^2}, \quad g = -\frac1s$$

and apply $\int f\,dg = fg - \int g\,df$:

$$\int_r^\infty \frac{Q(s)}{s^2}\,ds = \Big[-\frac{Q(s)}{s}\Big]_r^\infty + \int_r^\infty \frac{1}{s}\cdot\frac{4q\alpha^3}{\sqrt\pi}s^2e^{-\alpha^2s^2}\,ds$$

### 5.4 Step 3: the boundary term

At $s = \infty$, $Q \to q$ (the whole cloud), so $Q/s = q/\infty = 0$. At $s = r$ the bracket gives $-\left(-Q(r)/r\right)$:

$$\Big[-\frac{Q(s)}{s}\Big]_r^\infty = 0 - \left(-\frac{Q(r)}{r}\right) = \frac{Q(r)}{r}$$

### 5.5 Step 4: the remaining integral

One $s$ cancels, leaving an integral we can do exactly (the same $g$ as in Section 3):

$$\frac{4q\alpha^3}{\sqrt\pi}\int_r^\infty s\,e^{-\alpha^2s^2}\,ds = \frac{4q\alpha^3}{\sqrt\pi}\left[-\frac{e^{-\alpha^2s^2}}{2\alpha^2}\right]_r^\infty = \frac{4q\alpha^3}{\sqrt\pi}\cdot\frac{e^{-\alpha^2r^2}}{2\alpha^2} = \frac{2q\alpha}{\sqrt\pi}\,e^{-\alpha^2r^2}$$

### 5.6 Step 5: add the two pieces

$$\int_r^\infty \frac{Q(s)}{s^2}\,ds = \frac{q}{r}\left[\mathrm{erf}(\alpha r) - \frac{2\alpha r}{\sqrt\pi}e^{-\alpha^2r^2}\right] + \frac{2q\alpha}{\sqrt\pi}e^{-\alpha^2r^2}$$

Expand the first bracket: its second term is $-\dfrac{2q\alpha}{\sqrt\pi}e^{-\alpha^2r^2}$, which cancels the last term exactly. What remains is $q\,\mathrm{erf}(\alpha r)/r$. Multiply by $\dfrac{1}{4\pi\varepsilon_0}$:

$$\boxed{\phi_G(r) = \frac{q\,\mathrm{erf}(\alpha r)}{4\pi\varepsilon_0\,r}}$$

### 5.7 Checks

**Slope check:**

$$\frac{d\phi_G}{dr} = \frac{q}{4\pi\varepsilon_0}\left[\frac{2\alpha}{\sqrt\pi}\frac{e^{-\alpha^2r^2}}{r} - \frac{\mathrm{erf}(\alpha r)}{r^2}\right] = -\frac{Q(r)}{4\pi\varepsilon_0 r^2} = -E \;\checkmark$$

**Far away:** $\phi_G \to \dfrac{q}{4\pi\varepsilon_0 r}$ ✓ (a point charge).

**Numbers** ($q = e$, $\alpha = 1$ Å⁻¹, $r = 1$ Å, using $\dfrac{e}{4\pi\varepsilon_0\cdot1\,\text{Å}} = 14.400$ V):

| Piece | Value |
|---|---|
| $Q'(1\,\text{Å}) = \frac{4}{\sqrt\pi}(1)^2e^{-1}$ | $0.830\ e$/Å |
| $\dfrac{1}{4\pi\varepsilon_0}\dfrac{Q(r)}{r}$, with $Q(1\,\text{Å}) = 0.4276\,e$ | $0.4276 \times 14.400 = 6.157$ V |
| $\dfrac{1}{4\pi\varepsilon_0}\dfrac{2q\alpha}{\sqrt\pi}e^{-\alpha^2r^2}$ | $0.4151 \times 14.400 = 5.977$ V |
| Sum $= \phi_G(1\,\text{Å})$ | $12.134$ V $= \mathrm{erf}(1)\times14.400 = 0.8427\times14.400$ ✓ |

### 5.8 Potential at the centre

As $r \to 0$, $\mathrm{erf}(\alpha r) \approx 2\alpha r/\sqrt\pi$, so

$$\phi_G(0) = \frac{2\alpha}{\sqrt\pi}\cdot\frac{q}{4\pi\varepsilon_0}$$

It is finite, with no $1/r$ spike. Example: $q = e$, $\alpha = 1$ Å⁻¹ gives $1.128 \times 14.400$ V $= 16.25$ V. This number reappears in the self term (Section 9).

### 5.9 Side note (optional): what the two pieces mean physically

- $Q'(s) = 4\pi s^2\rho_G(s)$: the charge in a thin shell of radius $s$ is (shell area $4\pi s^2$) × (thickness $ds$) × (density $\rho_G$), so $Q'$ is the charge per unit thickness. Step 1 gives the same expression by plain differentiation.
- $\dfrac{Q(r)}{4\pi\varepsilon_0 r}$: the shells **inside** $r$ act like a single point charge $Q(r)$ at the centre (Gauss's law).
- $\dfrac{1}{4\pi\varepsilon_0}\displaystyle\int_r^\infty \frac{Q'(s)\,ds}{s}$: each shell **outside** $r$ contributes only its own surface potential, (shell charge)/($4\pi\varepsilon_0 s$), because a uniform shell produces no field inside itself.

---

## 6. The screened charge: $\dfrac{q\,\mathrm{erfc}(\alpha r)}{4\pi\varepsilon_0 r}$

Group A = point charge $q$ + a cloud of $-q$. Add the potentials:

$$\phi_A(r) = \frac{q}{4\pi\varepsilon_0 r} - \frac{q\,\mathrm{erf}(\alpha r)}{4\pi\varepsilon_0 r} = \boxed{\frac{q\,\mathrm{erfc}(\alpha r)}{4\pi\varepsilon_0\,r}}$$

**Physical picture: screening.** Seen from radius $r$, the net charge inside is the point charge minus the part of the negative cloud already enclosed:

$$q_{\text{net}}(r) = q - Q(r) = q\left[\mathrm{erfc}(\alpha r) + \frac{2\alpha r}{\sqrt\pi}e^{-\alpha^2r^2}\right]$$

| $\alpha r$ | 0.25 | 0.5 | 1 | 1.5 | 2 | 2.5 | 3 |
|---|---|---|---|---|---|---|---|
| $q_{\text{net}}/q$ | 0.989 | 0.919 | 0.572 | 0.212 | 0.046 | 0.006 | 0.0004 |

Close in, you see almost the full point charge. By $\alpha r = 2$ the negative blanket has cancelled 95 % of it. From far away the bundle is **neutral**, so it stops interacting. That's why group A can be cut off.

Field of the screened charge (Gauss again, with $Q_{enc} = q - Q(r)$):

$$E_A(r) = \frac{q - Q(r)}{4\pi\varepsilon_0\,r^2} = \frac{q}{4\pi\varepsilon_0\,r^2}\left[\mathrm{erfc}(\alpha r) + \frac{2\alpha r}{\sqrt\pi}e^{-\alpha^2r^2}\right]$$

---

## 7. How fast erfc dies

Potential of a charge $q = e$, with $\alpha = 1$ Å⁻¹:

| $r$ (Å) | bare $\dfrac{e}{4\pi\varepsilon_0 r}$ (V) | screened $\dfrac{e\,\mathrm{erfc}(\alpha r)}{4\pi\varepsilon_0 r}$ (V) |
|---|---|---|
| 0.5 | 28.80 | 13.81 |
| 1 | 14.40 | 2.265 |
| 2 | 7.200 | 0.0337 |
| 3 | 4.800 | 0.000106 |
| 4 | 3.600 | 0.00000006 |

**Why so fast:** in $\mathrm{erfc}(z) = \frac{2}{\sqrt\pi}\int_z^\infty e^{-t^2}dt$ the integrand falls off so steeply that almost all the area sits just past $t = z$. For large $z$:

$$\mathrm{erfc}(z) \approx \frac{e^{-z^2}}{z\sqrt\pi}$$

($z = 3$: exact $2.21\times10^{-5}$, estimate $2.32\times10^{-5}$.) The decay is **Gaussian, $e^{-\alpha^2r^2}$**, not the slow $1/r$, so a few $1/\alpha$ is enough.

---

## 8. The real-space energy

Each point charge $i$ sits in the screened potential of every other charge $j$ and of all periodic images:

$$\boxed{U_{\text{real}} = \frac{1}{4\pi\varepsilon_0}\cdot\frac12\sum_i\sum_j\sum_{\mathbf{n}}{}'\;\frac{q_iq_j\,\mathrm{erfc}\!\left(\alpha|\mathbf{r}_{ij} + \mathbf{n}L|\right)}{|\mathbf{r}_{ij} + \mathbf{n}L|}}$$

- $\mathbf{r}_{ij} = \mathbf{r}_j - \mathbf{r}_i$; $\mathbf{n}L$ shifts to a periodic image ($\mathbf{n}$ a whole-number vector).
- **½** because each pair $(i,j)$ appears twice.
- **′** means: skip $i = j$ in the home box ($\mathbf{n} = 0$), since a charge doesn't interact with itself.
- In practice only pairs with distance $< r_c$ are kept (neighbour lists). If $r_c \le L/2$, each pair has at most one image inside $r_c$: the **minimum-image** pair.
- Cost: each atom has a fixed number of neighbours within $r_c$, so the real-space part scales like $N$.

### Worked example: 1D chain of $+e, -e, +e, \dots$, spacing $a = 1$ Å, $\alpha = 1$ Å⁻¹

Energy of the centre $+e$ ion from its screened neighbours (two at each distance $na$):

$$\text{term}_n = 2\cdot\frac{(-1)^n e^2\,\mathrm{erfc}(\alpha n a)}{4\pi\varepsilon_0\,na}, \qquad \frac{e^2}{4\pi\varepsilon_0\cdot 1\,\text{Å}} = 14.400 \text{ eV}$$

| $n$ | term (eV) | running total (eV) |
|---|---|---|
| 1 | −4.5301 | −4.5301 |
| 2 | +0.0674 | −4.4627 |
| 3 | −0.0002 | −4.4630 |
| 4 | ≈ 0 | −4.4630 |

**Converged after 3 neighbours** (the bare sum never settles).

The other part, the centre ion in the potential of all other $+q$ clouds, is $\sum_n 2(-1)^n\dfrac{e^2\,\mathrm{erf}(\alpha na)}{4\pi\varepsilon_0\,na} = -15.499$ eV. It converges slowly, which is why Ewald computes it in reciprocal space. Together:

$$\underbrace{-4.463 \text{ eV}}_{\text{real space (A)}} + \underbrace{-15.499 \text{ eV}}_{\text{clouds (B)}} = -19.962 \text{ eV} = -2\ln2\cdot\frac{e^2}{4\pi\varepsilon_0 a} \;\checkmark$$

---

## 9. The self term

The reciprocal part computes the potential of **all** $+q$ clouds, including each atom's **own** cloud, at each atom. A charge sitting in its own cloud is not a real interaction; it only appears because we added that cloud ourselves. Its value is the cloud potential at the centre (Section 5), $\dfrac{2\alpha}{\sqrt\pi}\cdot\dfrac{q_i}{4\pi\varepsilon_0}$, so it is removed with the usual ½:

$$U_{\text{self}} = -\frac12\sum_i q_i\cdot\frac{2\alpha}{\sqrt\pi}\cdot\frac{q_i}{4\pi\varepsilon_0} = \boxed{-\frac{1}{4\pi\varepsilon_0}\cdot\frac{\alpha}{\sqrt\pi}\sum_i q_i^2}$$

Example: one ion with $q = e$, $\alpha = 1$ Å⁻¹: $-\dfrac{14.400}{\sqrt\pi}$ eV $= -8.124$ eV.

(The ′ in Section 8 already removes the charge's own point + negative cloud from the real-space part.) The self term is a constant: it doesn't depend on positions, so it gives no force, but it matters for the total energy. In LAMMPS it is included in the kspace energy (`elong`), while the erfc part is in the pair energy (`ecoul`).

$$\boxed{U_{\text{total}} = U_{\text{real}} + U_{\text{recip}} + U_{\text{self}}}$$

---

## 10. Real-space forces

The force on $i$ from $j$ is $-\dfrac{d}{dr}$ of the pair energy $\dfrac{q_iq_j\,\mathrm{erfc}(\alpha r)}{4\pi\varepsilon_0 r}$. Product rule, with $\dfrac{d}{dr}\mathrm{erfc}(\alpha r) = -\dfrac{2\alpha}{\sqrt\pi}e^{-\alpha^2r^2}$:

$$-\frac{d}{dr}\left[\frac{\mathrm{erfc}(\alpha r)}{r}\right] = \frac{\mathrm{erfc}(\alpha r)}{r^2} + \frac{2\alpha}{\sqrt\pi}\frac{e^{-\alpha^2r^2}}{r}$$

$$\boxed{\mathbf{F}_i = \frac{q_iq_j}{4\pi\varepsilon_0}\left[\frac{\mathrm{erfc}(\alpha r)}{r^2} + \frac{2\alpha}{\sqrt\pi}\frac{e^{-\alpha^2r^2}}{r}\right]\frac{\mathbf{r}_i - \mathbf{r}_j}{r}}$$

(Repulsive for like charges, attractive for opposite; $\mathbf{F}_j = -\mathbf{F}_i$.)

**Number check** ($q_i = q_j = e$, $r = 1$ Å, $\alpha = 1$ Å⁻¹):

$$\text{bracket} = \frac{\mathrm{erfc}(1) + \frac{2}{\sqrt\pi}e^{-1}}{(1\,\text{Å})^2} = \frac{0.1573 + 0.4151}{(1\,\text{Å})^2} = \frac{0.5724}{(1\,\text{Å})^2}$$

$$F = 0.5724\times\frac{e^2}{4\pi\varepsilon_0(1\,\text{Å})^2} = 0.5724\times 2.307\times10^{-8}\text{ N} = 1.321\times10^{-8}\text{ N} \;(= 8.242 \text{ eV/Å})$$

The bare Coulomb force would be $2.307\times10^{-8}$ N (14.400 eV/Å). The missing fraction $0.4276$ is exactly $Q(1\,\text{Å})/q$, the part of the cloud inside $r$ (Section 3), and the reciprocal part supplies it. The bracket is just $[q - Q(r)]/(q\,r^2)$ written out (Section 6).

---

## 11. Choosing the cutoff and $\alpha$

The neglected terms are roughly the size of $\mathrm{erfc}(\alpha r_c)$:

| $\alpha r_c$ | 2 | 2.5 | 3 | 3.5 | 4 |
|---|---|---|---|---|---|
| $\mathrm{erfc}(\alpha r_c)$ | $4.7\times10^{-3}$ | $4.1\times10^{-4}$ | $2.2\times10^{-5}$ | $7.4\times10^{-7}$ | $1.5\times10^{-8}$ |

Rule of thumb: $\alpha r_c \approx 3$ to $3.5$ for typical MD accuracy.

**Example:** $r_c = 10$ Å $= 1.0\times10^{-9}$ m with $\alpha r_c = 3$ gives $\alpha = 0.3$ Å⁻¹ $= 3\times10^{9}$ m⁻¹ (cloud width $\sigma = 1/\sqrt2\alpha = 2.36$ Å).

**The trade-off with the reciprocal part:**

| Choice | Real space | Reciprocal space |
|---|---|---|
| large $\alpha$ (narrow cloud) | short cutoff, cheap | many waves ($k_{\max} \propto \alpha$), expensive |
| small $\alpha$ (wide cloud) | long cutoff, expensive | few waves, cheap |

The **total energy does not depend on $\alpha$**; only the split does. NaCl check in SI (8-ion cubic cell, Na–Cl distance $a = 2.82$ Å, charges $\pm e$; script in A4):

| $\alpha$ (Å⁻¹) | $U_{\text{real}}$ (eV) | $U_{\text{recip}}$ (eV) | $U_{\text{self}}$ (eV) | total (eV) | Madelung $M$ |
|---|---|---|---|---|---|
| 0.5 | −4.8727 | 1.6752 | −32.4965 | −35.6941 | 1.747565 |
| 0.9 | −0.0406 | 22.8402 | −58.4937 | −35.6941 | 1.747565 |

The cell holds 4 ion pairs, so the Coulomb (Madelung) energy is $-35.694/4 = -8.924$ eV per NaCl pair $= -M\dfrac{e^2}{4\pi\varepsilon_0 a}$, which is about $-861$ kJ mol⁻¹. $M = 1.747565$ matches the reference value ✓.

**In LAMMPS:** `pair_style lj/cut/coul/long 10.0` (or `coul/long`) computes exactly this erfc real-space part up to $r_c$. `kspace_style pppm 1e-5` (or `ewald`) computes the reciprocal part and the self term. You choose $r_c$ and the accuracy, and LAMMPS picks `g_ewald` ($= \alpha$) to meet it. LAMMPS applies $\dfrac{1}{4\pi\varepsilon_0}$ internally as a conversion constant: $14.3996$ eV·Å/$e^2$ in `metal` units and $332.06$ kcal mol⁻¹·Å/$e^2$ in `real` units.

---

## 12. Cheat sheet (SI)

| What | Formula |
|---|---|
| Integration by parts | $\int f\,dg = fg - \int g\,df$ |
| Gauss's law | $\oint \vec E\cdot d\vec s = Q_{enc}/\varepsilon_0$ |
| Gaussian cloud | $\rho_G = q(\alpha/\sqrt\pi)^3 e^{-\alpha^2r^2}$ |
| Link to width | $\alpha = 1/(\sqrt2\sigma)$ |
| Error function | $\mathrm{erf}(z) = \frac{2}{\sqrt\pi}\int_0^z e^{-t^2}dt$, $\mathrm{erfc} = 1 - \mathrm{erf}$ |
| Gaussian integral | $\int_0^r e^{-\alpha^2s^2}ds = \frac{\sqrt\pi}{2\alpha}\mathrm{erf}(\alpha r)$ |
| Charge inside $r$ | $Q(r) = q[\mathrm{erf}(\alpha r) - (2\alpha r/\sqrt\pi)e^{-\alpha^2r^2}]$ |
| Cloud field | $E = \dfrac{Q(r)}{4\pi\varepsilon_0 r^2}$ |
| Cloud potential | $\phi_G = \dfrac{q\,\mathrm{erf}(\alpha r)}{4\pi\varepsilon_0 r}$; centre $\dfrac{2\alpha}{\sqrt\pi}\dfrac{q}{4\pi\varepsilon_0}$ |
| Screened potential | $\phi_A = \dfrac{q\,\mathrm{erfc}(\alpha r)}{4\pi\varepsilon_0 r}$ |
| Large-$z$ erfc | $\mathrm{erfc}(z) \approx e^{-z^2}/(z\sqrt\pi)$ |
| Real-space energy | $U_{\text{real}} = \dfrac{1}{4\pi\varepsilon_0}\dfrac12\sum_i\sum_j\sum_{\mathbf{n}}{}' \dfrac{q_iq_j\,\mathrm{erfc}(\alpha r)}{r}$ |
| Real-space force | $\dfrac{q_iq_j}{4\pi\varepsilon_0}\left[\dfrac{\mathrm{erfc}(\alpha r)}{r^2} + \dfrac{2\alpha}{\sqrt\pi}\dfrac{e^{-\alpha^2r^2}}{r}\right]\hat{\mathbf{r}}$ |
| Self term | $U_{\text{self}} = -\dfrac{1}{4\pi\varepsilon_0}\dfrac{\alpha}{\sqrt\pi}\sum_i q_i^2$ |
| Cutoff | error $\sim \mathrm{erfc}(\alpha r_c)$; $\alpha r_c \approx 3$ to $3.5$ |
| Handy constant | $\dfrac{e^2}{4\pi\varepsilon_0\cdot1\,\text{Å}} = 14.400$ eV |

---

## 13. Common pitfalls

1. **Keep $\dfrac{1}{4\pi\varepsilon_0}$ on every energy, potential, field and force.** It is absent only from $Q(r)$, which just counts charge.
2. **$\alpha$ vs $\sigma$:** $\alpha = 1/(\sqrt2\sigma)$. The $\sqrt\pi$ belongs only to the normalisation $(\alpha/\sqrt\pi)^3$.
3. **Large $\alpha$ means narrow:** the cloud size is about $1/\alpha$, so increasing $\alpha$ shrinks the cloud (shorter real-space cutoff, more reciprocal work).
4. **erf vs erfc:** erf is the smooth long-range cloud (reciprocal space); **erfc** is the short-range screened charge (real space).
5. **Units inside erf/erfc:** the argument $\alpha r$ must be dimensionless. Use the same length unit for $\alpha$ and $r$ (m⁻¹ with m, or Å⁻¹ with Å).
6. **Double counting:** keep the ½ when looping over all $i, j$, or loop over pairs $i < j$ without it.
7. **Self-interaction:** skip $i = j$ in the home box in the real-space sum, and include $U_{\text{self}}$ in the total.
8. **Images:** if $r_c > L/2$, more than one image of a pair can lie inside the cutoff. Loop over images, not just the minimum image.
9. **Neutral box:** Ewald assumes total charge zero (or adds a uniform neutralising background).

---

## 14. Appendix: Python checks (all in SI)

### A1. Cloud charge, field and potential

```python
import numpy as np
from scipy.constants import e, epsilon_0, pi
from scipy.special import erf

k_e = 1 / (4 * pi * epsilon_0)       # 8.988e9 N m^2 C^-2
ANG = 1e-10                           # 1 angstrom in m
q, alpha = e, 1.0 / ANG               # charge e, alpha = 1 / angstrom (in 1/m)

Q = lambda r: q * (erf(alpha * r) - 2 * alpha * r / np.sqrt(pi) * np.exp(-(alpha * r)**2))
E = lambda r: k_e * Q(r) / r**2                     # Gauss's law
phi = lambda r: k_e * q * erf(alpha * r) / r        # cloud potential (V)

for x in [0.25, 0.5, 1, 1.5, 2, 2.5, 3]:            # x = alpha * r
    r = x / alpha
    print(f"alpha*r={x}: Q/q={Q(r)/q:.4f}  screened net={1 - Q(r)/q:.4f}")

# Section 5.2: Q'(s) from the formula vs numerical derivative of Q
for r_A in [0.5, 1, 2]:
    r = r_A * ANG; h = 1e-6 * ANG
    Qp_formula = 4 * q * alpha**3 / np.sqrt(pi) * r**2 * np.exp(-(alpha * r)**2)
    Qp_numeric = (Q(r + h) - Q(r - h)) / (2 * h)
    print(f"r={r_A} A: Q' formula={Qp_formula*ANG/e:.4f} e/A  numeric={Qp_numeric*ANG/e:.4f} e/A")

# Section 5.6 result: (1/4 pi eps0)[Q/r + (2 q alpha/sqrt(pi)) exp(-alpha^2 r^2)] = q erf(alpha r)/(4 pi eps0 r)
for r_A in [0.5, 1, 2]:
    r = r_A * ANG
    via_parts = k_e * (Q(r) / r + 2 * q * alpha / np.sqrt(pi) * np.exp(-(alpha * r)**2))
    print(f"r={r_A} A: by parts={via_parts:.6f} V  erf form={phi(r):.6f} V")

# check E = -dphi/dr numerically
h = 1e-6 * ANG
for r_A in [0.5, 1, 2]:
    r = r_A * ANG
    print(f"r={r_A} A: -dphi/dr={-(phi(r+h) - phi(r-h))/(2*h):.6e} V/m  E={E(r):.6e} V/m")

print("potential at centre:", 2 * alpha / np.sqrt(pi) * k_e * q, "V")   # 16.25 V
```

### A2. 1D chain: real-space part converges in 3 terms (energies in eV)

```python
import numpy as np
from scipy.constants import e, epsilon_0, pi
from scipy.special import erf, erfc

k_e = 1 / (4 * pi * epsilon_0)
ANG = 1e-10
a, alpha = 1.0 * ANG, 1.0 / ANG       # spacing 1 A, alpha = 1 / A

U_A = 0.0
for n in range(1, 6):
    term = 2 * (-1)**n * k_e * e**2 * erfc(alpha * n * a) / (n * a)
    U_A += term
    print(n, f"{term/e:.4f} eV", f"{U_A/e:.4f} eV")      # -> -4.4630 eV

n = np.arange(1, 400001)
U_B = np.sum(2 * (-1.0)**n * k_e * e**2 * erf(alpha * n * a) / (n * a))   # slow part
exact = -2 * np.log(2) * k_e * e**2 / a
print(f"A + B = {(U_A + U_B)/e:.5f} eV   exact = {exact/e:.5f} eV")
# agree to ~4e-5 eV; the gap is from stopping the slow B sum at 400,000 terms
```

### A3. Force check and cutoff table

```python
import numpy as np
from scipy.constants import e, epsilon_0, pi
from scipy.special import erf, erfc

k_e = 1 / (4 * pi * epsilon_0)
ANG = 1e-10
alpha, r = 1.0 / ANG, 1.0 * ANG

F = k_e * e**2 * (erfc(alpha * r) / r**2
                  + 2 * alpha / np.sqrt(pi) * np.exp(-(alpha * r)**2) / r)
F_bare = k_e * e**2 / r**2
Q_frac = erf(alpha * r) - 2 * alpha * r / np.sqrt(pi) * np.exp(-(alpha * r)**2)
print(f"real-space force = {F:.4e} N = {F*ANG/e:.3f} eV/A")      # 1.321e-08 N
print(f"bare force       = {F_bare:.4e} N = {F_bare*ANG/e:.3f} eV/A")
print("ratio:", F / F_bare, "  1 - Q/q:", 1 - Q_frac)            # both 0.5724

for x in [2, 2.5, 3, 3.5, 4]:
    print(f"alpha*rc = {x}: erfc = {erfc(x):.2e}")
```

### A4. Full Ewald energy in SI (NaCl, $a = 2.82$ Å)

```python
import numpy as np
from scipy.constants import e, epsilon_0, pi
from scipy.special import erfc

k_e = 1 / (4 * pi * epsilon_0)          # 8.988e9 N m^2 / C^2
ANG = 1e-10                              # 1 angstrom in metres

def ewald_SI(pos, q, L, alpha, rcut, mmax):
    """Ewald energy in SI: pos, L, rcut in m; q in C; alpha in 1/m. Returns joules."""
    V = L**3
    nimg = int(np.ceil(rcut / L))
    shifts = np.array([[i, j, k] for i in range(-nimg, nimg + 1)
                       for j in range(-nimg, nimg + 1)
                       for k in range(-nimg, nimg + 1)]) * L
    # real space: (1/4 pi eps0) (1/2) sum' q_i q_j erfc(alpha r)/r
    U_real = 0.0
    for i in range(len(q)):
        for j in range(len(q)):
            r = np.linalg.norm(pos[j] - pos[i] + shifts, axis=1)
            keep = (r > 1e-20) & (r < rcut)            # skips i = j in the home box
            U_real += 0.5 * q[i] * q[j] * np.sum(erfc(alpha * r[keep]) / r[keep])
    U_real *= k_e
    # reciprocal space: (1 / 2 V eps0) sum_k exp(-k^2/4 alpha^2)/k^2 |S(k)|^2
    U_recip = 0.0
    rng = range(-mmax, mmax + 1)
    for mx in rng:
        for my in rng:
            for mz in rng:
                if mx == my == mz == 0:
                    continue
                kvec = 2 * pi * np.array([mx, my, mz]) / L
                k2 = kvec @ kvec
                S = np.sum(q * np.exp(1j * pos @ kvec))
                U_recip += np.exp(-k2 / (4 * alpha**2)) / k2 * abs(S)**2
    U_recip /= (2 * V * epsilon_0)
    # self term: -(1/4 pi eps0) (alpha/sqrt(pi)) sum q^2
    U_self = -k_e * alpha / np.sqrt(pi) * np.sum(q**2)
    return U_real, U_recip, U_self

a = 2.82 * ANG                      # Na-Cl nearest-neighbour distance
L = 2 * a                           # 8-ion cubic cell
base = np.array([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], float)
pos = np.vstack([base, base + [1, 0, 0]]) * a
q = np.array([1, 1, 1, 1, -1, -1, -1, -1], float) * e

for alpha_inv_A in [0.5, 0.9]:                       # alpha in 1/angstrom
    alpha = alpha_inv_A / ANG
    Ur, Uk, Us = ewald_SI(pos, q, L, alpha, rcut=4.5 / alpha,
                          mmax=int(np.ceil(3 * alpha * a)) + 2)
    U = Ur + Uk + Us
    M = -U * a / (4 * k_e * e**2)                    # 4 ion pairs in the cell
    print(f"alpha={alpha_inv_A} 1/A: real={Ur/e:.4f} eV  recip={Uk/e:.4f} eV  "
          f"self={Us/e:.4f} eV  total={U/e:.4f} eV  Madelung={M:.6f}")
# total -35.6941 eV (= -8.924 eV per NaCl pair), Madelung 1.747565 for both alpha
```
