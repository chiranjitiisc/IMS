# Ewald summation: the real-space part

Step-by-step notes: where the real-space term comes from, every derivation in small steps, worked numbers, forces, the cutoff, and the self term. Companion to *Ewald_reciprocal_space_notes.md*.

**Units used throughout:** the Coulomb constant is 1, so two charges $q_1, q_2$ at distance $r$ have energy $q_1q_2/r$, and Gauss's law reads *flux = 4π × charge enclosed*. In SI, replace $q_1q_2/r$ by $q_1q_2/(4\pi\varepsilon_0 r)$.

---

## Contents

1. Where the real-space part comes from
2. The Gaussian cloud
3. The error function, from scratch
4. Charge inside radius $r$ of a cloud
5. Field of a cloud (Gauss's law)
6. Potential of a cloud: $q\,\mathrm{erf}(r/\sqrt2\sigma)/r$
7. The screened charge: $q\,\mathrm{erfc}(r/\sqrt2\sigma)/r$
8. How fast erfc dies
9. The real-space energy (worked 1D example)
10. The self term: where it comes from
11. Real-space forces
12. Choosing the cutoff (and $\sigma$)
13. Cheat sheet
14. Common pitfalls
15. Appendix: Python checks

---

## Notation

| Symbol | Meaning |
|---|---|
| $q, q_i, q_j$ | charges |
| $r$, $r_{ij}$ | distance; distance between atoms $i$ and $j$ |
| $\sigma$ | width of the Ewald Gaussian cloud |
| $\alpha$ | Ewald splitting parameter (LAMMPS `g_ewald`), $\alpha = 1/(\sqrt2\,\sigma)$ |
| $u$ | scaled distance $u = r/(\sqrt2\sigma) = \alpha r$ |
| $Q(r)$ | charge of a cloud inside a sphere of radius $r$ |
| $E(r)$ | electric field (radial) |
| $\phi(r)$ | potential |
| $r_c$ | real-space cutoff |
| $L$, $\mathbf{n}$ | box length; image shift (whole-number vector) |

---

## 1. Where the real-space part comes from

The direct sum of $q_iq_j/r$ over a periodic box converges slowly and depends on the cutoff (1D chain $+1,-1,+1,\dots$: exact $-1.386$, but cutoff 9 gives $-1.491$, cutoff 10 gives $-1.291$).

**Ewald's trick:** on top of every point charge $q$, add a Gaussian cloud of $-q$ **and** a Gaussian cloud of $+q$. Together they add zero charge, so nothing physical changes. Then regroup:

| Group | What it contains | Potential | Where it is summed |
|---|---|---|---|
| **A** | point charge $q$ + its $-q$ cloud | $q\,\mathrm{erfc}(r/\sqrt2\sigma)/r$, dies fast | **real space** (this file) |
| **B** | the $+q$ clouds | $q\,\mathrm{erf}(r/\sqrt2\sigma)/r$, smooth, long-range | reciprocal space |

$$\frac{q\,\mathrm{erfc}(r/\sqrt2\sigma)}{r} + \frac{q\,\mathrm{erf}(r/\sqrt2\sigma)}{r} = \frac{q}{r}$$

The rest of this file derives where erf and erfc come from, why group A dies fast, and how to use it.

---

## 2. The Gaussian cloud

A spherical cloud of total charge $q$ and width $\sigma$, centred on the atom:

$$\rho(r) = \frac{q}{(2\pi\sigma^2)^{3/2}}\,e^{-r^2/2\sigma^2}$$

- $r$ = distance from the centre.
- $\sigma$ sets the size: most of the charge lies within about $2$ to $3\sigma$ (Section 4 gives the exact fractions).
- The prefactor $(2\pi\sigma^2)^{-3/2}$ makes the total charge exactly $q$ (checked in Section 4 by letting $r \to \infty$).
- Many texts write the same cloud as $\propto e^{-\alpha^2r^2}$; matching exponents gives $\alpha = 1/(\sqrt2\sigma)$.

**Why a Gaussian?** Two lucky facts: its potential has a closed form (erf, below), and its wave amounts are also Gaussian ($e^{-k^2\sigma^2/2}$, reciprocal file). Both halves of Ewald become simple.

---

## 3. The error function, from scratch

The integral of a bell curve has no formula in elementary functions, so it gets its own name:

$$\boxed{\mathrm{erf}(z) = \frac{2}{\sqrt\pi}\int_0^z e^{-t^2}\,dt}$$

- It is the **area under the bell curve $e^{-t^2}$ from $0$ to $z$**, scaled so that the total area from $0$ to $\infty$ is 1.
- So $\mathrm{erf}(0) = 0$ and $\mathrm{erf}(\infty) = 1$: a smooth switch from 0 to 1.
- Its slope is the bell curve itself: $\dfrac{d}{dz}\mathrm{erf}(z) = \dfrac{2}{\sqrt\pi}e^{-z^2}$.
- For small $z$: $\mathrm{erf}(z) \approx \dfrac{2}{\sqrt\pi}z$.

The **complementary** error function is what is left over:

$$\boxed{\mathrm{erfc}(z) = 1 - \mathrm{erf}(z) = \frac{2}{\sqrt\pi}\int_z^\infty e^{-t^2}\,dt}$$

| $z$ | 0 | 0.25 | 0.5 | 0.7071 | 1 | 1.5 | 2 | 2.5 | 3 |
|---|---|---|---|---|---|---|---|---|---|
| erf$(z)$ | 0 | 0.2763 | 0.5205 | 0.6827 | 0.8427 | 0.9661 | 0.9953 | 0.9996 | 0.99998 |
| erfc$(z)$ | 1 | 0.7237 | 0.4795 | 0.3173 | 0.1573 | 0.0339 | 0.0047 | 0.0004 | 0.000022 |

---

## 4. Charge inside radius $r$ of a cloud

Add up the charge in thin spherical shells (shell at radius $s$, thickness $ds$, volume $4\pi s^2ds$):

$$Q(r) = \int_0^r \rho(s)\,4\pi s^2\,ds = \frac{4\pi q}{(2\pi\sigma^2)^{3/2}}\underbrace{\int_0^r s^2 e^{-s^2/2\sigma^2}\,ds}_{J(r)}$$

**Step 1: integrate $J(r)$ by parts.** Write $s^2e^{-s^2/2\sigma^2} = s\cdot\big(s\,e^{-s^2/2\sigma^2}\big)$ and use $\int s\,e^{-s^2/2\sigma^2}ds = -\sigma^2e^{-s^2/2\sigma^2}$:

$$J(r) = \Big[-\sigma^2 s\,e^{-s^2/2\sigma^2}\Big]_0^r + \sigma^2\int_0^r e^{-s^2/2\sigma^2}\,ds = -\sigma^2 r\,e^{-r^2/2\sigma^2} + \sigma^2\int_0^r e^{-s^2/2\sigma^2}\,ds$$

**Step 2: turn the last integral into erf.** Substitute $t = s/(\sqrt2\sigma)$, so $ds = \sqrt2\sigma\,dt$:

$$\int_0^r e^{-s^2/2\sigma^2}\,ds = \sqrt2\sigma\int_0^{r/\sqrt2\sigma} e^{-t^2}\,dt = \sqrt2\sigma\cdot\frac{\sqrt\pi}{2}\,\mathrm{erf}\!\left(\frac{r}{\sqrt2\sigma}\right) = \sigma\sqrt{\frac{\pi}{2}}\,\mathrm{erf}\!\left(\frac{r}{\sqrt2\sigma}\right)$$

$$J(r) = \sigma^3\sqrt{\frac\pi2}\,\mathrm{erf}\!\left(\frac{r}{\sqrt2\sigma}\right) - \sigma^2 r\,e^{-r^2/2\sigma^2}$$

**Step 3: multiply by the prefactor** $\dfrac{4\pi q}{(2\pi)^{3/2}\sigma^3}$, using $(2\pi)^{3/2} = 2\pi\sqrt{2\pi}$:

$$\frac{4\pi\sqrt{\pi/2}}{2\pi\sqrt{2\pi}} = 1, \qquad \frac{4\pi}{2\pi\sqrt{2\pi}} = \sqrt{\frac2\pi}$$

$$\boxed{Q(r) = q\left[\mathrm{erf}\!\left(\frac{r}{\sqrt2\sigma}\right) - \sqrt{\frac2\pi}\,\frac{r}{\sigma}\,e^{-r^2/2\sigma^2}\right]}$$

**Check:** as $r \to \infty$, erf $\to 1$ and the second term $\to 0$, so $Q(\infty) = q$ ✓ (the cloud holds exactly $q$).

| $r$ | $0.5\sigma$ | $\sigma$ | $2\sigma$ | $3\sigma$ | $4\sigma$ |
|---|---|---|---|---|---|
| $Q(r)/q$ (fraction of cloud inside) | 0.031 | 0.199 | 0.739 | 0.971 | 0.999 |

---

## 5. Field of a cloud (Gauss's law)

The cloud is spherical, so its field points radially and has the same size everywhere on a sphere of radius $r$. Gauss's law on that sphere:

$$E(r)\cdot 4\pi r^2 = 4\pi\,Q(r) \quad\Rightarrow\quad \boxed{E(r) = \frac{Q(r)}{r^2}}$$

Only the charge **inside** radius $r$ matters. Far away ($Q \to q$) the field is $q/r^2$, the same as a point charge. Close in, it is much weaker, because most of the cloud is still outside the sphere.

---

## 6. Potential of a cloud: $q\,\mathrm{erf}(r/\sqrt2\sigma)/r$

The potential is fixed by two conditions: $E = -d\phi/dr$, and $\phi \to 0$ at $r \to \infty$. Claim:

$$\boxed{\phi_{\text{cloud}}(r) = \frac{q\,\mathrm{erf}(u)}{r}, \qquad u = \frac{r}{\sqrt2\sigma}}$$

**Check $E = -d\phi/dr$.** Use the product rule with $\dfrac{d\,\mathrm{erf}(u)}{dr} = \dfrac{2}{\sqrt\pi}e^{-u^2}\cdot\dfrac{1}{\sqrt2\sigma} = \sqrt{\dfrac2\pi}\,\dfrac{1}{\sigma}\,e^{-r^2/2\sigma^2}$:

$$\frac{d\phi}{dr} = q\left[\sqrt{\frac2\pi}\frac{e^{-r^2/2\sigma^2}}{\sigma\,r} - \frac{\mathrm{erf}(u)}{r^2}\right] = -\frac{q}{r^2}\left[\mathrm{erf}(u) - \sqrt{\frac2\pi}\frac{r}{\sigma}e^{-r^2/2\sigma^2}\right] = -\frac{Q(r)}{r^2} = -E(r) \;\checkmark$$

**Check the far end:** erf $\to 1$, so $\phi \to q/r \to 0$ ✓.

Both conditions hold, so this is the potential.

**At the centre** ($r \to 0$, using $\mathrm{erf}(u) \approx 2u/\sqrt\pi$):

$$\phi_{\text{cloud}}(0) = q\cdot\frac{2}{\sqrt\pi}\cdot\frac{1}{\sqrt2\sigma} = \sqrt{\frac2\pi}\,\frac{q}{\sigma} \approx 0.798\,\frac{q}{\sigma}$$

It is finite, with no $1/r$ spike: the cloud is smooth. (This number reappears in the self term, Section 10.)

---

## 7. The screened charge: $q\,\mathrm{erfc}(r/\sqrt2\sigma)/r$

Group A = point charge $q$ + a cloud of $-q$. Add the two potentials:

$$\phi_A(r) = \frac{q}{r} - \frac{q\,\mathrm{erf}(u)}{r} = \boxed{\frac{q\,\mathrm{erfc}(u)}{r}}$$

**Physical picture: screening.** Seen from radius $r$, the net charge inside is the point charge minus the part of the negative cloud already enclosed:

$$q_{\text{net}}(r) = q - Q(r)$$

| $r$ | $0.5\sigma$ | $\sigma$ | $2\sigma$ | $3\sigma$ | $4\sigma$ |
|---|---|---|---|---|---|
| $q_{\text{net}}/q$ | 0.969 | 0.801 | 0.262 | 0.029 | 0.001 |

Close in, you see almost the full point charge. By $3\sigma$ the negative blanket has cancelled 97 % of it. From far away the bundle is **neutral**, so it stops interacting. That's why group A can be cut off.

The field of the screened charge follows from Gauss's law again:

$$E_A(r) = \frac{q - Q(r)}{r^2} = \frac{q}{r^2}\left[\mathrm{erfc}(u) + \sqrt{\frac2\pi}\frac{r}{\sigma}e^{-r^2/2\sigma^2}\right]$$

---

## 8. How fast erfc dies

$\sigma = 1$, $q = 1$:

| $r$ | bare $1/r$ | screened $\mathrm{erfc}(r/\sqrt2)/r$ |
|---|---|---|
| 0.5 | 2.000 | 1.234 |
| 1 | 1.000 | 0.317 |
| 2 | 0.500 | 0.023 |
| 3 | 0.333 | 0.0009 |
| 4 | 0.250 | 0.000016 |
| 5 | 0.200 | 0.0000001 |

**Why so fast:** in $\mathrm{erfc}(z) = \frac{2}{\sqrt\pi}\int_z^\infty e^{-t^2}dt$ the integrand falls off so steeply that almost all the area sits just past $t = z$. For large $z$:

$$\mathrm{erfc}(z) \approx \frac{e^{-z^2}}{z\sqrt\pi}$$

($z = 3$: exact $2.21\times10^{-5}$, estimate $2.32\times10^{-5}$.) The decay is **Gaussian, $e^{-r^2/2\sigma^2}$**, not the slow $1/r$, so a few $\sigma$ is enough.

---

## 9. The real-space energy

Each point charge $i$ sits in the screened potential of every other charge $j$ and of all periodic images:

$$\boxed{E_{\text{real}} = \frac12\sum_i\sum_j\sum_{\mathbf{n}}{}'\;\frac{q_iq_j\,\mathrm{erfc}\!\left(|\mathbf{r}_{ij} + \mathbf{n}L|/\sqrt2\sigma\right)}{|\mathbf{r}_{ij} + \mathbf{n}L|}}$$

- $\mathbf{r}_{ij} = \mathbf{r}_j - \mathbf{r}_i$; $\mathbf{n}L$ shifts to a periodic image ($\mathbf{n}$ a whole-number vector).
- **½** because each pair $(i,j)$ appears twice.
- **′** means: skip $i = j$ in the home box ($\mathbf{n} = 0$), since a charge doesn't interact with itself.
- In practice only pairs with distance $< r_c$ are kept (neighbour lists). If $r_c \le L/2$, each pair has at most one image inside $r_c$: the **minimum-image** pair.
- Cost: each atom has a fixed number of neighbours within $r_c$, so the real-space part scales like $N$.

### Worked example: the 1D chain ($+1, -1, +1, \dots$, spacing 1, $\sigma = 1$)

Energy of the centre $+1$ charge from its screened neighbours. Two neighbours at each distance $n$:

| $n$ | term $2(-1)^n\,\mathrm{erfc}(n/\sqrt2)/n$ | running total |
|---|---|---|
| 1 | −0.6346 | −0.6346 |
| 2 | +0.0455 | −0.5891 |
| 3 | −0.0018 | −0.5909 |
| 4 | +0.00003 | −0.5909 |
| 5 | ≈ 0 | −0.5909 |

**Converged after 3 neighbours** (compare: the bare sum never settles).

The other part, the centre charge in the potential of all the other $+q$ clouds, is $\sum_n 2(-1)^n\,\mathrm{erf}(n/\sqrt2)/n = -0.7954$. That part converges slowly, which is why Ewald computes it in reciprocal space. Together:

$$\underbrace{-0.5909}_{\text{real space (A)}} + \underbrace{-0.7954}_{\text{clouds (B)}} = -1.3863 = -2\ln 2 \;\checkmark$$

---

## 10. The self term: where it comes from

The reciprocal part computes the potential of **all** $+q$ clouds, including each atom's **own** cloud, at each atom. But a charge sitting in its own cloud is not a real interaction; it only appears because we added that cloud ourselves. Its value is the cloud potential at the centre (Section 6), $\sqrt{2/\pi}\,q_i/\sigma$, so it is removed:

$$E_{\text{self}} = -\frac12\sum_i q_i\cdot\sqrt{\frac2\pi}\frac{q_i}{\sigma} = \boxed{-\frac{1}{\sqrt{2\pi}\,\sigma}\sum_i q_i^2 = -\frac{\alpha}{\sqrt\pi}\sum_i q_i^2}$$

(The ′ in Section 9 already removes the charge's own point + negative cloud from the real-space part.) The self term is a constant: it doesn't depend on positions, so it gives no force, but it matters for the total energy. In LAMMPS it is included in the kspace energy (`elong`), while the erfc part is in the pair energy (`ecoul`).

$$\boxed{E_{\text{total}} = E_{\text{real}} + E_{\text{recip}} + E_{\text{self}}}$$

---

## 11. Real-space forces

The force on $i$ from $j$ is $-\dfrac{d}{dr}$ of the pair energy $q_iq_j\,\mathrm{erfc}(u)/r$. Product rule, with $\dfrac{d\,\mathrm{erfc}(u)}{dr} = -\sqrt{\dfrac2\pi}\dfrac{1}{\sigma}e^{-r^2/2\sigma^2}$:

$$-\frac{d}{dr}\left[\frac{\mathrm{erfc}(u)}{r}\right] = \frac{\mathrm{erfc}(u)}{r^2} + \sqrt{\frac2\pi}\,\frac{e^{-r^2/2\sigma^2}}{\sigma\,r}$$

$$\boxed{\mathbf{F}_i = q_iq_j\left[\frac{\mathrm{erfc}(\alpha r)}{r^2} + \frac{2\alpha}{\sqrt\pi}\frac{e^{-\alpha^2r^2}}{r}\right]\frac{\mathbf{r}_i - \mathbf{r}_j}{r}}$$

(Repulsive for like charges, attractive for opposite; $\mathbf{F}_j = -\mathbf{F}_i$.)

**Number check** ($q_iq_j = 1$, $r = 1$, $\sigma = 1$):

$$\mathrm{erfc}(0.7071) + \sqrt{2/\pi}\,e^{-0.5} = 0.3173 + 0.4839 = 0.8013$$

The bare Coulomb force would be $1/r^2 = 1$. The missing $0.1987$ is exactly $Q(1)/q$, the part of the cloud inside $r = 1$ (Section 4), and the reciprocal part supplies it. The bracket is just $[q - Q(r)]/r^2$ written out (Section 7).

---

## 12. Choosing the cutoff (and $\sigma$)

The neglected terms are roughly the size of $\mathrm{erfc}(\alpha r_c)$:

| $\alpha r_c = r_c/\sqrt2\sigma$ | 2 | 2.5 | 3 | 3.5 | 4 |
|---|---|---|---|---|---|
| $\mathrm{erfc}(\alpha r_c)$ | $4.7\times10^{-3}$ | $4.1\times10^{-4}$ | $2.2\times10^{-5}$ | $7.4\times10^{-7}$ | $1.5\times10^{-8}$ |

Rule of thumb: $\alpha r_c \approx 3$ to $3.5$ for typical MD accuracy.

**Example:** $r_c = 10$ Å with $\alpha r_c = 3$ gives $\alpha = 0.3$ Å⁻¹ and $\sigma = 1/(\sqrt2\cdot0.3) = 2.36$ Å.

**The trade-off with the reciprocal part:**

| Choice | Real space | Reciprocal space |
|---|---|---|
| small $\sigma$ (large $\alpha$) | short cutoff, cheap | many waves ($k_{\max} \propto 1/\sigma$), expensive |
| large $\sigma$ (small $\alpha$) | long cutoff, expensive | few waves, cheap |

The **total energy does not depend on $\sigma$**; only the split does. NaCl check (8-ion cell, nearest-neighbour distance 1, $L = 2$; full script in the reciprocal notes):

| $\sigma$ | $E_{\text{real}}$ | $E_{\text{recip}}$ | $E_{\text{self}}$ | total | Madelung |
|---|---|---|---|---|---|
| 0.3 | −0.0205 | 3.6687 | −10.6385 | −6.9903 | 1.747565 |
| 0.5 | −0.9426 | 0.3354 | −6.3831 | −6.9903 | 1.747565 |

**In LAMMPS:** `pair_style lj/cut/coul/long 10.0` (or `coul/long`) computes exactly this erfc real-space part up to $r_c$. `kspace_style pppm 1e-5` (or `ewald`) computes the reciprocal part and the self term. You choose $r_c$ and the accuracy, and LAMMPS picks `g_ewald` ($= \alpha$) to meet it, then sizes the reciprocal side.

---

## 13. Cheat sheet

| What | Formula |
|---|---|
| Gaussian cloud | $\rho = q(2\pi\sigma^2)^{-3/2}e^{-r^2/2\sigma^2}$ |
| Splitting parameter | $\alpha = 1/(\sqrt2\sigma)$, $u = \alpha r$ |
| Error function | $\mathrm{erf}(z) = \frac{2}{\sqrt\pi}\int_0^z e^{-t^2}dt$, $\mathrm{erfc} = 1 - \mathrm{erf}$ |
| Charge inside $r$ | $Q(r) = q[\mathrm{erf}(u) - \sqrt{2/\pi}\,(r/\sigma)\,e^{-r^2/2\sigma^2}]$ |
| Cloud field | $E = Q(r)/r^2$ |
| Cloud potential | $\phi = q\,\mathrm{erf}(u)/r$; centre $\sqrt{2/\pi}\,q/\sigma$ |
| Screened potential | $\phi_A = q\,\mathrm{erfc}(u)/r$ |
| Large-$z$ erfc | $\mathrm{erfc}(z) \approx e^{-z^2}/(z\sqrt\pi)$ |
| Real-space energy | $E_{\text{real}} = \frac12\sum_i\sum_j\sum_{\mathbf{n}}{}' q_iq_j\,\mathrm{erfc}(\alpha r)/r$ |
| Real-space force | $q_iq_j[\mathrm{erfc}(\alpha r)/r^2 + (2\alpha/\sqrt\pi)e^{-\alpha^2r^2}/r]\,\hat{\mathbf{r}}$ |
| Self term | $E_{\text{self}} = -(\alpha/\sqrt\pi)\sum_i q_i^2$ |
| Cutoff | error $\sim \mathrm{erfc}(\alpha r_c)$; $\alpha r_c \approx 3$ to $3.5$ |

---

## 14. Common pitfalls

1. **erf vs erfc:** erf/r is the smooth long-range cloud (reciprocal space); **erfc/r** is the short-range screened charge (real space).
2. **The $\sqrt2$ convention:** with clouds written as $e^{-r^2/2\sigma^2}$, the argument is $r/(\sqrt2\sigma)$. With $e^{-\alpha^2r^2}$, it is $\alpha r$. Same thing, $\alpha = 1/\sqrt2\sigma$.
3. **Double counting:** keep the ½ when looping over all $i, j$, or loop over pairs $i < j$ without it.
4. **Self-interaction:** skip $i = j$ in the home box in the real-space sum, and include $E_{\text{self}}$ in the total.
5. **Images:** if $r_c > L/2$, more than one image of a pair can lie inside the cutoff. Loop over images, not just the minimum image.
6. **Units of $\alpha$:** $\alpha$ is 1/length (Å⁻¹ in LAMMPS `real`/`metal` units); $\sigma$ is a length.
7. **Neutral box:** Ewald assumes total charge zero (or adds a uniform neutralising background).

---

## 15. Appendix: Python checks

### A1. Cloud charge, field and potential

```python
import numpy as np
from scipy.special import erf, erfc

sigma, q = 1.0, 1.0
Q = lambda r: q * (erf(r / (np.sqrt(2) * sigma))
                   - np.sqrt(2 / np.pi) * (r / sigma) * np.exp(-r**2 / (2 * sigma**2)))
phi = lambda r: q * erf(r / (np.sqrt(2) * sigma)) / r

for r in [0.5, 1, 2, 3, 4]:
    print(f"r={r}: Q/q={Q(r):.4f}  screened net={1 - Q(r):.4f}")

# check E = -dphi/dr = Q/r^2 numerically
h = 1e-6
for r in [0.5, 1, 2]:
    E_num = -(phi(r + h) - phi(r - h)) / (2 * h)
    print(f"r={r}: -dphi/dr={E_num:.6f}  Q/r^2={Q(r)/r**2:.6f}")

print("potential at centre:", np.sqrt(2 / np.pi) * q / sigma)   # 0.7979
```

### A2. 1D chain: real-space part converges in 3 terms

```python
import numpy as np
from scipy.special import erf, erfc

total_A = 0.0
for n in range(1, 7):
    term = 2 * (-1)**n * erfc(n / np.sqrt(2)) / n
    total_A += term
    print(n, round(term, 6), round(total_A, 6))      # -> -0.590889

n = np.arange(1, 400001)
total_B = np.sum(2 * (-1)**n * erf(n / np.sqrt(2)) / n)   # slow part, brute force
print("A + B =", total_A + total_B, "  exact =", -2 * np.log(2))
# agree to ~2.5e-6; the gap is from stopping the slow B sum at 400,000 terms
```

### A3. Force check and cutoff table

```python
import numpy as np
from scipy.special import erf, erfc

sigma, r = 1.0, 1.0
alpha = 1 / (np.sqrt(2) * sigma)
F = erfc(alpha * r) / r**2 + 2 * alpha / np.sqrt(np.pi) * np.exp(-(alpha * r)**2) / r
Q1 = erf(alpha * r) - np.sqrt(2 / np.pi) * (r / sigma) * np.exp(-r**2 / (2 * sigma**2))
print("real-space force:", F, "  (1 - Q(1))/1^2:", 1 - Q1)    # both 0.80125

for x in [2, 2.5, 3, 3.5, 4]:
    print(f"alpha*rc = {x}: erfc = {erfc(x):.2e}")
```

### A4. Real-space energy with periodic images (NaCl)

```python
import numpy as np
from scipy.special import erfc

def real_space_energy(pos, q, L, sigma, rcut):
    """(1/2) sum_i sum_j sum_n' q_i q_j erfc(r/(sqrt2 sigma)) / r, cubic box."""
    nimg = int(np.ceil(rcut / L))
    shifts = np.array([[i, j, k] for i in range(-nimg, nimg + 1)
                       for j in range(-nimg, nimg + 1)
                       for k in range(-nimg, nimg + 1)]) * L
    E = 0.0
    for i in range(len(q)):
        for j in range(len(q)):
            d = pos[j] - pos[i] + shifts
            r = np.linalg.norm(d, axis=1)
            keep = (r > 1e-12) & (r < rcut)       # skips i = j in the home box
            E += 0.5 * q[i] * q[j] * np.sum(erfc(r[keep] / (np.sqrt(2) * sigma)) / r[keep])
    return E

base = np.array([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], float)
pos = np.vstack([base, base + [1, 0, 0]])
q = np.array([1, 1, 1, 1, -1, -1, -1, -1], float)
for sigma in [0.3, 0.5]:
    print(sigma, round(real_space_energy(pos, q, 2.0, sigma, rcut=6 * sigma), 4))
# 0.3 -> -0.0205,  0.5 -> -0.9426  (add reciprocal + self for the full energy)
```
