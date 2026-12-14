# Ewald Summation: Derivation of the Reciprocal-Space Energy

*SI units, splitting parameter $\alpha$. Every symbol is defined where it first appears, and no step is skipped.*

---

## 0. Notation

| Symbol | Meaning | SI unit |
|---|---|---|
| $N$ | number of charged particles in the simulation box | – |
| $q_j$ | charge of particle $j$ | C |
| $\mathbf r_j$ | position of particle $j$ inside the box | m |
| $\mathbf r$ | observation point (any point in space) | m |
| $L$ | side length of the cubic box | m |
| $V = L^3$ | volume of the box | m³ |
| $\mathbf n = (n_x, n_y, n_z)$ | integers labelling a periodic copy of the box; the copy of particle $j$ sits at $\mathbf r_j + \mathbf nL$ | – |
| $\alpha$ | Ewald splitting parameter (LAMMPS `g_ewald`). The Gaussian cloud has size about $1/\alpha$ | m⁻¹ |
| $\varepsilon_0$ | vacuum permittivity, $8.854\times10^{-12}$ | F m⁻¹ = C² J⁻¹ m⁻¹ |
| $\mathbf k = (k_x, k_y, k_z)$ | wave vector of a plane wave | m⁻¹ |
| $k = \lvert\mathbf k\rvert$ | its length; $k^2 = k_x^2 + k_y^2 + k_z^2$ | m⁻¹ |
| $\rho(\mathbf r)$ | charge density at $\mathbf r$ | C m⁻³ |
| $\hat\rho(\mathbf k)$ | Fourier coefficient of $\rho$: the amount of wave $\mathbf k$ in $\rho$ | C |
| $\phi(\mathbf r)$ | electrostatic potential | V = J C⁻¹ |
| $S(\mathbf k)$ | structure factor | C |
| $i$ | imaginary unit, $i^2 = -1$ | – |
| $z^*$ | complex conjugate of $z$ (flip the sign of the imaginary part) | – |

---

## 1. Why Ewald summation, and what the reciprocal part must compute

### 1.1 The Coulomb energy of a periodic system

In a simulation with periodic boundaries, the box is repeated in all three directions forever. Every particle interacts with every other particle **and with all of their periodic copies**:

$$U = \frac{1}{4\pi\varepsilon_0}\cdot\frac12\sum_{i=1}^{N}\sum_{j=1}^{N}\sum_{\mathbf n}{}'\;\frac{q_iq_j}{|\mathbf r_j - \mathbf r_i + \mathbf nL|}$$

- $\dfrac{1}{4\pi\varepsilon_0}$: Coulomb constant in SI.
- $\tfrac12$: each pair $(i, j)$ appears twice in the double sum ($i$–$j$ and $j$–$i$).
- $\sum_{\mathbf n}$: sum over all periodic copies.
- The prime ′: leave out $i = j$ when $\mathbf n = \mathbf 0$ (a particle does not interact with itself).

**The problem.** The terms fall off only like $1/r$, while the number of copies at distance $r$ grows like $r^2$. The sum converges very slowly, and its value depends on the order of summation (it is *conditionally convergent*). Simply cutting it off gives wrong, cutoff-dependent energies.

### 1.2 The Gaussian screening cloud

Ewald places a smooth Gaussian charge cloud on each particle. A unit cloud centred at the origin is

$$\boxed{g(\mathbf r) = \left(\frac{\alpha}{\sqrt\pi}\right)^3 e^{-\alpha^2r^2}}, \qquad r = |\mathbf r|$$

- $e^{-\alpha^2r^2}$: the density falls off smoothly with distance $r$. It is 1 at the centre and $e^{-1} \approx 0.37$ at $r = 1/\alpha$.
- $\alpha$: controls the width. **Large $\alpha$ = narrow cloud.** (If written with a width $\sigma$ as $e^{-r^2/2\sigma^2}$, then $\alpha = 1/(\sqrt2\sigma)$.)
- $(\alpha/\sqrt\pi)^3$: normalisation, so that the cloud holds exactly one unit of charge (proved next). Units m⁻³.

**Normalisation.** Since $r^2 = x^2 + y^2 + z^2$, the exponential splits into three factors:

$$\int_{\mathbb R^3} g\,dV = \left(\frac{\alpha}{\sqrt\pi}\right)^3\int e^{-\alpha^2x^2}dx\int e^{-\alpha^2y^2}dy\int e^{-\alpha^2z^2}dz = \left(\frac{\alpha}{\sqrt\pi}\right)^3\left(\frac{\sqrt\pi}{\alpha}\right)^3 = 1$$

using the Gaussian integral $\int_{-\infty}^{\infty}e^{-\alpha^2x^2}dx = \sqrt\pi/\alpha$ (derived in Section 5.6). So a cloud $q_j\,g$ carries total charge $q_j$.

**Potential of a cloud** (derived with Gauss's law in the real-space notes):

$$\phi_G(r) = \frac{q\,\mathrm{erf}(\alpha r)}{4\pi\varepsilon_0\,r}, \qquad \mathrm{erf}(z) = \frac{2}{\sqrt\pi}\int_0^z e^{-t^2}\,dt$$

### 1.3 The splitting identity

Because $\mathrm{erf} + \mathrm{erfc} = 1$, every Coulomb term can be split exactly:

$$\frac{1}{r} = \underbrace{\frac{\mathrm{erfc}(\alpha r)}{r}}_{\text{short-range}} + \underbrace{\frac{\mathrm{erf}(\alpha r)}{r}}_{\text{smooth, long-range}}$$

Physically:
- $\dfrac{q\,\mathrm{erfc}(\alpha r)}{4\pi\varepsilon_0r}$ is the potential of a point charge plus a cloud of $-q$ on top of it. From far away this bundle is neutral, so the term dies within a few $1/\alpha$. It is summed directly in **real space**.
- $\dfrac{q\,\mathrm{erf}(\alpha r)}{4\pi\varepsilon_0r}$ is the potential of a cloud of $+q$. It still has the full $1/r$ tail, but it is smooth. It is summed with Fourier series in **reciprocal space** (this document).

### 1.4 Bookkeeping: where the three energy terms come from

Write the energy as each charge times the potential at its position from all *other* charges:

$$U = \frac12\sum_i q_i\,\phi^{(i)}(\mathbf r_i), \qquad \phi^{(i)}(\mathbf r_i) = \frac{1}{4\pi\varepsilon_0}\sum_j\sum_{\mathbf n}{}'\frac{q_j}{r_{ij,\mathbf n}}, \qquad r_{ij,\mathbf n} = |\mathbf r_j - \mathbf r_i + \mathbf nL|$$

Split every $1/r$ with the identity of Section 1.3:

$$\phi^{(i)}(\mathbf r_i) = \frac{1}{4\pi\varepsilon_0}\sum_{j,\mathbf n}{}'\frac{q_j\,\mathrm{erfc}(\alpha r_{ij,\mathbf n})}{r_{ij,\mathbf n}} + \frac{1}{4\pi\varepsilon_0}\sum_{j,\mathbf n}{}'\frac{q_j\,\mathrm{erf}(\alpha r_{ij,\mathbf n})}{r_{ij,\mathbf n}}$$

The second (erf) sum is the potential of all the $+q$ clouds **except particle $i$'s own cloud**. Add and subtract the own-cloud term:

$$\sum_{j,\mathbf n}{}'\frac{q_j\,\mathrm{erf}(\alpha r)}{r} = \underbrace{\sum_{j,\mathbf n}\frac{q_j\,\mathrm{erf}(\alpha r)}{r}}_{\text{all clouds, own included}} - \underbrace{\lim_{r\to0}\frac{q_i\,\mathrm{erf}(\alpha r)}{r}}_{\text{own cloud at its own centre}}$$

Define $\phi_B(\mathbf r)$ as the potential of **all** $+q$ clouds (all particles, all copies). Then

$$U = \underbrace{\frac{1}{4\pi\varepsilon_0}\cdot\frac12\sum_{i,j,\mathbf n}{}'\frac{q_iq_j\,\mathrm{erfc}(\alpha r_{ij,\mathbf n})}{r_{ij,\mathbf n}}}_{U_{\text{real}}} + \underbrace{\frac12\sum_i q_i\,\phi_B(\mathbf r_i)}_{U_{\text{recip}}} - \underbrace{\frac12\sum_i q_i\cdot\frac{1}{4\pi\varepsilon_0}\lim_{r\to0}\frac{q_i\,\mathrm{erf}(\alpha r)}{r}}_{U_{\text{self}}}$$

$$\boxed{U = U_{\text{real}} + U_{\text{recip}} - U_{\text{self}}}$$

**Key point:** $U_{\text{recip}}$ is the energy of the **point charges** $q_i$ sitting in the potential $\phi_B$ of the **clouds**. It is *not* the energy of the clouds interacting with the clouds (see Section 7.6).

The rest of this document computes $\phi_B$ with Fourier series and then $U_{\text{recip}}$ and $U_{\text{self}}$.

---

## 2. Fourier series in a periodic simulation box

### 2.1 The expansion and what each term means

A function $\rho(\mathbf r)$ that repeats with the box can be written as a sum of plane waves:

$$\boxed{\rho(\mathbf r) = \frac1V\sum_{\mathbf k}\hat\rho(\mathbf k)\,e^{i\mathbf k\cdot\mathbf r}}$$

- $e^{i\mathbf k\cdot\mathbf r}$ is a **plane wave**. By Euler's formula $e^{i\theta} = \cos\theta + i\sin\theta$, it is a cosine wave plus $i$ times a sine wave with angle $\theta = \mathbf k\cdot\mathbf r = k_xx + k_yy + k_zz$. Its crests are flat planes perpendicular to $\mathbf k$, spaced by the wavelength $\lambda = 2\pi/k$.
- $\hat\rho(\mathbf k)$ is the **amount** of wave $\mathbf k$ in $\rho$. It is a complex number: its size says how much, its angle says where the crests sit.
- $\dfrac1V$ is a normalisation chosen so that $\hat\rho$ has simple units and meaning (Section 2.5).
- $\sum_{\mathbf k}$ runs over all **allowed** wave vectors (Section 2.2).

### 2.2 Why the wave vectors are discrete

The function must repeat with the box, so each wave must too. In the x direction:

$$e^{ik_x(x+L)} = e^{ik_xx}$$

Write the left side as $e^{ik_xx}\,e^{ik_xL}$ and divide both sides by $e^{ik_xx}$ (never zero):

$$e^{ik_xL} = 1$$

$e^{i\theta} = \cos\theta + i\sin\theta = 1$ only when $\theta$ is a whole number of turns, $\theta = 2\pi m_x$. So

$$k_xL = 2\pi m_x \quad\Rightarrow\quad k_x = \frac{2\pi m_x}{L}, \qquad m_x = 0, \pm1, \pm2, \dots$$

The same argument holds for y and z:

$$\boxed{\mathbf k = \frac{2\pi}{L}(m_x, m_y, m_z)}$$

### 2.3 Orthogonality of the waves

**In one dimension.** For allowed $k = 2\pi m/L$ and $k' = 2\pi m'/L$:

$$\int_0^L e^{i(k-k')x}\,dx$$

*Case $k = k'$:* the integrand is $e^0 = 1$, so the integral is $L$.

*Case $k \neq k'$:* integrate the exponential directly:

$$\int_0^L e^{i(k-k')x}\,dx = \left[\frac{e^{i(k-k')x}}{i(k-k')}\right]_0^L = \frac{e^{i(k-k')L} - 1}{i(k-k')}$$

Here $(k - k')L = 2\pi(m - m')$ is a whole number of turns, so $e^{i(k-k')L} = 1$ and the integral is $0$.

$$\int_0^L e^{i(k-k')x}\,dx = \begin{cases}L, & k = k'\\ 0, & k \neq k'\end{cases}$$

**In three dimensions.** $e^{i(\mathbf k-\mathbf k')\cdot\mathbf r} = e^{i(k_x-k_x')x}\,e^{i(k_y-k_y')y}\,e^{i(k_z-k_z')z}$, and the box integral is a product of three 1D integrals. It is $L\cdot L\cdot L = V$ only if all three components match; otherwise at least one factor is 0:

$$\boxed{\int_V e^{i(\mathbf k-\mathbf k')\cdot\mathbf r}\,dV = V\,\delta_{\mathbf k\mathbf k'}}$$

where $\delta_{\mathbf k\mathbf k'} = 1$ if $\mathbf k = \mathbf k'$ and $0$ otherwise.

### 2.4 Deriving the Fourier coefficient

Start from the expansion (renaming the summation index to $\mathbf k$):

$$\rho(\mathbf r) = \frac1V\sum_{\mathbf k}\hat\rho(\mathbf k)\,e^{i\mathbf k\cdot\mathbf r}$$

Multiply both sides by $e^{-i\mathbf k'\cdot\mathbf r}$ and integrate over the box:

$$\int_V\rho(\mathbf r)\,e^{-i\mathbf k'\cdot\mathbf r}\,dV = \frac1V\sum_{\mathbf k}\hat\rho(\mathbf k)\int_V e^{i(\mathbf k-\mathbf k')\cdot\mathbf r}\,dV$$

By orthogonality (Section 2.3), only the $\mathbf k = \mathbf k'$ term survives and its integral is $V$:

$$\int_V\rho(\mathbf r)\,e^{-i\mathbf k'\cdot\mathbf r}\,dV = \frac1V\,\hat\rho(\mathbf k')\cdot V = \hat\rho(\mathbf k')$$

$$\boxed{\hat\rho(\mathbf k) = \int_V\rho(\mathbf r)\,e^{-i\mathbf k\cdot\mathbf r}\,dV}$$

The $V$ produced by orthogonality cancels the $1/V$ in the expansion.

### 2.5 Units, the zero mode, and the reality condition

- **Units:** $\rho$ is in C m⁻³ and $dV$ in m³, so $\hat\rho$ is in **C**.
- **Zero mode:** at $\mathbf k = \mathbf 0$, $e^0 = 1$ and $\hat\rho(\mathbf 0) = \int_V\rho\,dV = Q_{\text{total}}$, the total charge in the box. For a neutral system, $\hat\rho(\mathbf 0) = 0$.
- **Reality condition:** take the complex conjugate of the coefficient formula. $\rho$ is real, and $(e^{-i\mathbf k\cdot\mathbf r})^* = e^{+i\mathbf k\cdot\mathbf r}$, so

$$\hat\rho(\mathbf k)^* = \int_V\rho\,e^{+i\mathbf k\cdot\mathbf r}\,dV = \hat\rho(-\mathbf k)$$

The amounts of $\mathbf k$ and $-\mathbf k$ are conjugates; together they rebuild a real cosine and sine wave.

---

## 3. The two charge densities

### 3.1 Point charges and the structure factor

The point charges in the box, and their copies:

$$\rho_q(\mathbf r) = \sum_j q_j\sum_{\mathbf n}\delta(\mathbf r - \mathbf r_j - \mathbf nL)$$

$\delta(\mathbf r - \mathbf a)$ is the Dirac delta: zero everywhere except at $\mathbf a$, with $\int\delta(\mathbf r - \mathbf a)\,dV = 1$, and the *sifting property* $\int f(\mathbf r)\,\delta(\mathbf r - \mathbf a)\,dV = f(\mathbf a)$ when $\mathbf a$ lies inside the region of integration.

Its Fourier coefficient: inside the box $V$ only the home copy $\mathbf n = \mathbf 0$ of each particle lies, so sifting gives

$$\hat\rho_q(\mathbf k) = \int_V\rho_q(\mathbf r)\,e^{-i\mathbf k\cdot\mathbf r}\,dV = \sum_j q_j\,e^{-i\mathbf k\cdot\mathbf r_j}$$

This is the **charge-weighted structure factor**:

$$\boxed{S(\mathbf k) = \sum_j q_j\,e^{-i\mathbf k\cdot\mathbf r_j}}$$

- Each particle contributes an arrow of length $q_j$ in the complex plane, turned by the angle $\mathbf k\cdot\mathbf r_j$.
- $S(\mathbf k)$ is the sum of these arrows: how strongly the arrangement of charges contains wave $\mathbf k$.
- $S(\mathbf 0) = \sum_j q_j = Q_{\text{total}}$.
- Charges are real, so $S(-\mathbf k) = S(\mathbf k)^*$ (each arrow turned the other way).

### 3.2 The periodic Gaussian charge density

Put a cloud $q_j\,g$ on every particle and every copy:

$$\boxed{\rho_B(\mathbf r) = \sum_j q_j\sum_{\mathbf n} g(\mathbf r - \mathbf r_j - \mathbf nL)}$$

- $j$ labels particles; $\mathbf r_j$ is the fixed position of particle $j$.
- $\mathbf r$ is the observation point.
- $\mathbf n$ labels the periodic copy; the term with $\mathbf n$ is a cloud centred at $\mathbf r_j + \mathbf nL$.
- $g(\mathbf r - \mathbf r_j - \mathbf nL)$ is the unit Gaussian moved to that centre.

$\rho_B$ is **periodic** (shifting $\mathbf r$ by a box vector only relabels $\mathbf n$) and **smooth** (made of Gaussians of size about $1/\alpha$). These two properties are why a Fourier series describes it with few waves. $\phi_B$ is the potential produced by $\rho_B$.

---

## 4. Fourier coefficient of the periodic Gaussian density

We want

$$\hat\rho_B(\mathbf k) = \int_V\rho_B(\mathbf r)\,e^{-i\mathbf k\cdot\mathbf r}\,dV$$

Substitute $\rho_B$ and exchange the order of sums and integral:

$$\hat\rho_B(\mathbf k) = \sum_j q_j\sum_{\mathbf n}\int_V g(\mathbf r - \mathbf r_j - \mathbf nL)\,e^{-i\mathbf k\cdot\mathbf r}\,dV$$

### 4.1 Unfolding the periodic copies

For each copy $\mathbf n$, introduce the shifted coordinate

$$\mathbf r' = \mathbf r - \mathbf nL, \qquad \mathbf r = \mathbf r' + \mathbf nL, \qquad dV = dV'$$

(a shift does not change volumes). As $\mathbf r$ runs over the home box $V$, $\mathbf r'$ runs over the box displaced by $-\mathbf nL$; call it $V_{\mathbf n}$.

**The Gaussian:**

$$g(\mathbf r - \mathbf r_j - \mathbf nL) = g(\mathbf r' - \mathbf r_j)$$

**The wave:**

$$e^{-i\mathbf k\cdot\mathbf r} = e^{-i\mathbf k\cdot(\mathbf r' + \mathbf nL)} = e^{-i\mathbf k\cdot\mathbf r'}\,e^{-i\mathbf k\cdot\mathbf nL}$$

**The extra factor is 1.** With $\mathbf k = \frac{2\pi}{L}(m_x, m_y, m_z)$ and integer $\mathbf n$:

$$\mathbf k\cdot\mathbf nL = \frac{2\pi}{L}(m_xn_x + m_yn_y + m_zn_z)\,L = 2\pi(m_xn_x + m_yn_y + m_zn_z)$$

a whole number of turns, so $e^{-i\mathbf k\cdot\mathbf nL} = 1$. (This only works for allowed $\mathbf k$. For a wave that does not fit the box, the copies would come in with the wrong phase.)

So each copy's term is

$$\int_V g(\mathbf r - \mathbf r_j - \mathbf nL)\,e^{-i\mathbf k\cdot\mathbf r}\,dV = \int_{V_{\mathbf n}} g(\mathbf r' - \mathbf r_j)\,e^{-i\mathbf k\cdot\mathbf r'}\,dV'$$

**The displaced boxes tile all of space.** Every point of space lies in exactly one box $V_{\mathbf n}$, so adding the integrals over all $\mathbf n$ gives one integral over all space $\mathbb R^3$:

$$\sum_{\mathbf n}\int_{V_{\mathbf n}}(\dots)\,dV' = \int_{\mathbb R^3}(\dots)\,dV'$$

$$\boxed{\hat\rho_B(\mathbf k) = \sum_j q_j\int_{\mathbb R^3} g(\mathbf r' - \mathbf r_j)\,e^{-i\mathbf k\cdot\mathbf r'}\,dV'}$$

The periodic copies have disappeared: instead of *all copies over one box*, we now integrate *one copy over all space*.

### 4.2 Shifting the Gaussian centre to the origin

Introduce the coordinate measured from particle $j$:

$$\mathbf u = \mathbf r' - \mathbf r_j, \qquad \mathbf r' = \mathbf u + \mathbf r_j, \qquad dV' = dV_u$$

Then $g(\mathbf r' - \mathbf r_j) = g(\mathbf u)$ and

$$e^{-i\mathbf k\cdot\mathbf r'} = e^{-i\mathbf k\cdot\mathbf u}\,e^{-i\mathbf k\cdot\mathbf r_j}$$

The factor $e^{-i\mathbf k\cdot\mathbf r_j}$ does not depend on $\mathbf u$, so it moves outside the integral:

$$\hat\rho_B(\mathbf k) = \sum_j q_j\,e^{-i\mathbf k\cdot\mathbf r_j}\int_{\mathbb R^3}g(\mathbf u)\,e^{-i\mathbf k\cdot\mathbf u}\,dV_u$$

Define the **Fourier transform of the unit Gaussian**,

$$\hat g(\mathbf k) = \int_{\mathbb R^3}g(\mathbf u)\,e^{-i\mathbf k\cdot\mathbf u}\,dV_u$$

and recognise the structure factor $S(\mathbf k)$ from Section 3.1:

$$\boxed{\hat\rho_B(\mathbf k) = \hat g(\mathbf k)\,S(\mathbf k)}$$

This separates the **shape of one cloud** ($\hat g$, depends only on $\alpha$) from the **positions and charges of the particles** ($S$). Comparing with Section 3.1, $\hat\rho_B = \hat g\,\hat\rho_q$: the clouds are the point charges with each wave multiplied by $\hat g$.

---

## 5. Fourier transform of the three-dimensional Gaussian

### 5.1 Factorisation into three 1D integrals

$$\hat g(\mathbf k) = \left(\frac{\alpha}{\sqrt\pi}\right)^3\int_{\mathbb R^3}e^{-\alpha^2(u_x^2+u_y^2+u_z^2)}\,e^{-i(k_xu_x+k_yu_y+k_zu_z)}\,du_x\,du_y\,du_z$$

An exponential of a sum is a product of exponentials, so the integrand splits into an x part, a y part and a z part, and the triple integral is a product:

$$\hat g(\mathbf k) = \left[\frac{\alpha}{\sqrt\pi}\int_{-\infty}^{\infty}e^{-\alpha^2u_x^2}e^{-ik_xu_x}du_x\right]\left[\frac{\alpha}{\sqrt\pi}\int_{-\infty}^{\infty}e^{-\alpha^2u_y^2}e^{-ik_yu_y}du_y\right]\left[\frac{\alpha}{\sqrt\pi}\int_{-\infty}^{\infty}e^{-\alpha^2u_z^2}e^{-ik_zu_z}du_z\right]$$

All three brackets have the same form, so it is enough to evaluate

$$I(k) = \int_{-\infty}^{\infty}e^{-\alpha^2u^2}\,e^{-iku}\,du$$

### 5.2 The odd sine term vanishes

By Euler's formula, $e^{-iku} = \cos(ku) - i\sin(ku)$, so

$$I(k) = \int_{-\infty}^{\infty}e^{-\alpha^2u^2}\cos(ku)\,du - i\int_{-\infty}^{\infty}e^{-\alpha^2u^2}\sin(ku)\,du$$

Look at the second integrand, $h(u) = e^{-\alpha^2u^2}\sin(ku)$. Replacing $u$ by $-u$: the Gaussian is unchanged (even) and $\sin(-ku) = -\sin(ku)$ (odd), so $h(-u) = -h(u)$. The area for $u < 0$ exactly cancels the area for $u > 0$, and the integral is zero.

$$\boxed{I(k) = \int_{-\infty}^{\infty}e^{-\alpha^2u^2}\cos(ku)\,du}$$

### 5.3 Differentiate with respect to $k$

The integrand is smooth and decays fast, so we may differentiate under the integral sign. Since $\dfrac{\partial}{\partial k}\cos(ku) = -u\sin(ku)$:

$$I'(k) = -\int_{-\infty}^{\infty}u\,e^{-\alpha^2u^2}\sin(ku)\,du$$

Use the derivative of the Gaussian:

$$\frac{d}{du}e^{-\alpha^2u^2} = -2\alpha^2u\,e^{-\alpha^2u^2} \quad\Rightarrow\quad u\,e^{-\alpha^2u^2} = -\frac{1}{2\alpha^2}\frac{d}{du}e^{-\alpha^2u^2}$$

Substituting:

$$I'(k) = \frac{1}{2\alpha^2}\int_{-\infty}^{\infty}\left(\frac{d}{du}e^{-\alpha^2u^2}\right)\sin(ku)\,du$$

### 5.4 Integrate by parts

Recall integration by parts:

$$\int f\,dg = fg - \int g\,df, \qquad\text{equivalently}\qquad \int_{-\infty}^{\infty}f'(u)\,h(u)\,du = \Big[f\,h\Big]_{-\infty}^{\infty} - \int_{-\infty}^{\infty}f(u)\,h'(u)\,du$$

Choose

$$f(u) = e^{-\alpha^2u^2}, \qquad h(u) = \sin(ku), \qquad h'(u) = k\cos(ku)$$

**Boundary term:** $f(u)\,h(u) = e^{-\alpha^2u^2}\sin(ku) \to 0$ as $u \to \pm\infty$, because the Gaussian goes to zero while $|\sin| \le 1$. So $\big[fh\big]_{-\infty}^{\infty} = 0$.

$$I'(k) = \frac{1}{2\alpha^2}\left[0 - \int_{-\infty}^{\infty}e^{-\alpha^2u^2}\,k\cos(ku)\,du\right] = -\frac{k}{2\alpha^2}\int_{-\infty}^{\infty}e^{-\alpha^2u^2}\cos(ku)\,du$$

The remaining integral is exactly $I(k)$:

$$\boxed{I'(k) = -\frac{k}{2\alpha^2}\,I(k)}$$

### 5.5 Solve the differential equation

Separate variables (divide by $I$, multiply by $dk$):

$$\frac{dI}{I} = -\frac{k}{2\alpha^2}\,dk$$

Integrate both sides:

$$\ln|I| = -\frac{k^2}{4\alpha^2} + C$$

Exponentiate, writing $A = \pm e^C$:

$$I(k) = A\,e^{-k^2/4\alpha^2}$$

Set $k = 0$: $I(0) = A$, and $I(0) = \int_{-\infty}^{\infty}e^{-\alpha^2u^2}\,du$ (since $\cos 0 = 1$).

### 5.6 The Gaussian integral

Let $J = \int_{-\infty}^{\infty}e^{-\alpha^2x^2}dx$. Multiply two copies, using $x$ and $y$ as the variables:

$$J^2 = \int_{-\infty}^{\infty}\int_{-\infty}^{\infty}e^{-\alpha^2(x^2+y^2)}\,dx\,dy$$

Switch to polar coordinates in the plane ($x^2 + y^2 = s^2$, $dx\,dy = s\,ds\,d\theta$):

$$J^2 = \int_0^{2\pi}d\theta\int_0^\infty e^{-\alpha^2s^2}\,s\,ds = 2\pi\left[-\frac{e^{-\alpha^2s^2}}{2\alpha^2}\right]_0^\infty = 2\pi\cdot\frac{1}{2\alpha^2} = \frac{\pi}{\alpha^2}$$

$$\boxed{J = \int_{-\infty}^{\infty}e^{-\alpha^2x^2}dx = \frac{\sqrt\pi}{\alpha}}$$

So $A = I(0) = \sqrt\pi/\alpha$ and

$$\boxed{I(k) = \frac{\sqrt\pi}{\alpha}\,e^{-k^2/4\alpha^2}}$$

### 5.7 Include the one-dimensional normalisation

Each bracket in Section 5.1 is $\dfrac{\alpha}{\sqrt\pi}I(k)$:

$$G(k) = \frac{\alpha}{\sqrt\pi}\cdot\frac{\sqrt\pi}{\alpha}\,e^{-k^2/4\alpha^2} = \boxed{e^{-k^2/4\alpha^2}}$$

### 5.8 Combine x, y and z

$$\hat g(\mathbf k) = G(k_x)\,G(k_y)\,G(k_z) = e^{-k_x^2/4\alpha^2}\,e^{-k_y^2/4\alpha^2}\,e^{-k_z^2/4\alpha^2} = e^{-(k_x^2+k_y^2+k_z^2)/4\alpha^2}$$

$$\boxed{\hat g(\mathbf k) = e^{-k^2/4\alpha^2}}$$

**Check:** $\hat g(\mathbf 0) = 1$, the total charge of a unit cloud ✓.

Therefore the Fourier coefficient of the periodic Gaussian density is

$$\boxed{\hat\rho_B(\mathbf k) = e^{-k^2/4\alpha^2}\,S(\mathbf k) = e^{-k^2/4\alpha^2}\sum_j q_j\,e^{-i\mathbf k\cdot\mathbf r_j}}$$

**Meaning of $e^{-k^2/4\alpha^2}$:** a wave much longer than the cloud sees the cloud as a point ($\hat g \approx 1$). A wave much shorter than the cloud has crests and troughs inside the cloud that cancel ($\hat g \approx 0$). This suppression of large $k$ is why the reciprocal sum converges quickly.

---

## 6. Poisson's equation in Fourier space

### 6.1 Poisson's equation from Gauss's law

**Gauss's law (integral form, SI):**

$$\oint\mathbf E\cdot d\mathbf s = \frac{Q_{\text{enc}}}{\varepsilon_0}$$

$\mathbf E$ is the electric field, $d\mathbf s$ an outward area element of a closed surface, $Q_{\text{enc}}$ the enclosed charge.

**Apply it to a tiny box** with sides $dx, dy, dz$ around a point. The enclosed charge is $\rho\,dx\,dy\,dz$. Through the two faces perpendicular to x (area $dy\,dz$ each), the outward flux is $E_x(x+dx)$ on the right face minus $E_x(x)$ on the left face:

$$\big[E_x(x+dx) - E_x(x)\big]\,dy\,dz = \frac{\partial E_x}{\partial x}\,dx\,dy\,dz$$

Adding the y and z faces in the same way:

$$\left(\frac{\partial E_x}{\partial x} + \frac{\partial E_y}{\partial y} + \frac{\partial E_z}{\partial z}\right)dx\,dy\,dz = \frac{\rho\,dx\,dy\,dz}{\varepsilon_0} \quad\Rightarrow\quad \nabla\cdot\mathbf E = \frac{\rho}{\varepsilon_0}$$

**Field from potential.** The field points downhill in potential: $\mathbf E = -\nabla\phi$, i.e. $E_x = -\partial\phi/\partial x$, etc. Substituting:

$$\boxed{\nabla^2\phi(\mathbf r) = -\frac{\rho(\mathbf r)}{\varepsilon_0}}, \qquad \nabla^2 = \frac{\partial^2}{\partial x^2} + \frac{\partial^2}{\partial y^2} + \frac{\partial^2}{\partial z^2}$$

Applied to the clouds: $\nabla^2\phi_B = -\rho_B/\varepsilon_0$.

### 6.2 The Laplacian of a plane wave

Write $e^{i\mathbf k\cdot\mathbf r} = e^{ik_xx}\,e^{ik_yy}\,e^{ik_zz}$. Differentiating with respect to x brings down a factor $ik_x$ each time:

$$\frac{\partial}{\partial x}e^{i\mathbf k\cdot\mathbf r} = ik_x\,e^{i\mathbf k\cdot\mathbf r}, \qquad \frac{\partial^2}{\partial x^2}e^{i\mathbf k\cdot\mathbf r} = (ik_x)^2\,e^{i\mathbf k\cdot\mathbf r} = -k_x^2\,e^{i\mathbf k\cdot\mathbf r}$$

Adding the three directions:

$$\boxed{\nabla^2e^{i\mathbf k\cdot\mathbf r} = -(k_x^2 + k_y^2 + k_z^2)\,e^{i\mathbf k\cdot\mathbf r} = -k^2\,e^{i\mathbf k\cdot\mathbf r}}$$

A plane wave keeps its shape under $\nabla^2$; it is only multiplied by $-k^2$.

### 6.3 Expand the density and the potential

Both $\rho_B$ and $\phi_B$ repeat with the box, so both have Fourier series:

$$\rho_B(\mathbf r) = \frac1V\sum_{\mathbf k}\hat\rho_B(\mathbf k)\,e^{i\mathbf k\cdot\mathbf r}, \qquad \phi_B(\mathbf r) = \frac1V\sum_{\mathbf k}\hat\phi_B(\mathbf k)\,e^{i\mathbf k\cdot\mathbf r}$$

Substitute into Poisson's equation and apply Section 6.2 term by term:

$$\frac1V\sum_{\mathbf k}\hat\phi_B(\mathbf k)\,(-k^2)\,e^{i\mathbf k\cdot\mathbf r} = -\frac{1}{\varepsilon_0V}\sum_{\mathbf k}\hat\rho_B(\mathbf k)\,e^{i\mathbf k\cdot\mathbf r}$$

### 6.4 Equate the coefficients of each wave

Multiply both sides by $e^{-i\mathbf k'\cdot\mathbf r}$ and integrate over the box. By orthogonality only $\mathbf k = \mathbf k'$ survives on each side, giving (after renaming $\mathbf k' \to \mathbf k$)

$$-k^2\,\hat\phi_B(\mathbf k) = -\frac{\hat\rho_B(\mathbf k)}{\varepsilon_0}$$

For $\mathbf k \neq \mathbf 0$:

$$\boxed{\hat\phi_B(\mathbf k) = \frac{\hat\rho_B(\mathbf k)}{\varepsilon_0\,k^2} = \frac{e^{-k^2/4\alpha^2}\,S(\mathbf k)}{\varepsilon_0\,k^2}}$$

Solving Poisson's equation has become **one division per wave**.

### 6.5 The zero mode

At $\mathbf k = \mathbf 0$ the equation reads $0\cdot\hat\phi_B(\mathbf 0) = -\hat\rho_B(\mathbf 0)/\varepsilon_0$, with $\hat\rho_B(\mathbf 0) = \hat g(\mathbf 0)S(\mathbf 0) = Q_{\text{total}}$.
- For a **neutral** system, $Q_{\text{total}} = 0$, so the equation is $0 = 0$ and $\hat\phi_B(\mathbf 0)$ is free. It is just the average value of the potential (an arbitrary constant), and we set it to zero. It would not change the energy anyway: it adds (constant) $\times\sum_iq_i = 0$.
- Omitting $\mathbf k = \mathbf 0$ corresponds to "tin-foil" (conducting) boundary conditions at infinity, the usual MD default.

The potential of the clouds is therefore

$$\boxed{\phi_B(\mathbf r) = \frac{1}{V\varepsilon_0}\sum_{\mathbf k\neq0}\frac{e^{-k^2/4\alpha^2}}{k^2}\,S(\mathbf k)\,e^{i\mathbf k\cdot\mathbf r}}$$

---

## 7. Deriving the reciprocal-space electrostatic energy

### 7.1 The energy to compute

From Section 1.4, the reciprocal energy is the energy of the **point charges** in the potential of the **clouds**:

$$\boxed{U_{\text{recip}} = \frac12\sum_{i=1}^N q_i\,\phi_B(\mathbf r_i)}$$

- $q_i\,\phi_B(\mathbf r_i)$: energy of point charge $i$ in the potential of all clouds.
- $\tfrac12$: the erf part of each pair interaction appears twice (charge $i$ in cloud $j$, and charge $j$ in cloud $i$).

Equivalently, using the sifting property, $U_{\text{recip}} = \tfrac12\int_V\rho_q(\mathbf r)\,\phi_B(\mathbf r)\,dV$: the point-charge density $\rho_q$ times the cloud potential $\phi_B$.

### 7.2 Substitute the potential

Insert $\phi_B$ from Section 6.5 at $\mathbf r = \mathbf r_i$:

$$U_{\text{recip}} = \frac12\sum_i q_i\;\frac{1}{V\varepsilon_0}\sum_{\mathbf k\neq0}\frac{e^{-k^2/4\alpha^2}}{k^2}\,S(\mathbf k)\,e^{i\mathbf k\cdot\mathbf r_i}$$

### 7.3 Exchange the order of the sums

The factors $\dfrac{1}{V\varepsilon_0}$, $\dfrac{e^{-k^2/4\alpha^2}}{k^2}$ and $S(\mathbf k)$ do not depend on $i$, so the sum over particles moves inside:

$$U_{\text{recip}} = \frac{1}{2V\varepsilon_0}\sum_{\mathbf k\neq0}\frac{e^{-k^2/4\alpha^2}}{k^2}\,S(\mathbf k)\left[\sum_i q_i\,e^{+i\mathbf k\cdot\mathbf r_i}\right]$$

### 7.4 Recognise the complex conjugate

The charges $q_i$ are real, and $(e^{-i\mathbf k\cdot\mathbf r_i})^* = e^{+i\mathbf k\cdot\mathbf r_i}$, so

$$\sum_i q_i\,e^{+i\mathbf k\cdot\mathbf r_i} = \left(\sum_i q_i\,e^{-i\mathbf k\cdot\mathbf r_i}\right)^* = S(\mathbf k)^*$$

A complex number times its conjugate is its squared length: $S\,S^* = |S|^2 = (\mathrm{Re}\,S)^2 + (\mathrm{Im}\,S)^2$.

### 7.5 The result

$$\boxed{U_{\text{recip}} = \frac{1}{2V\varepsilon_0}\sum_{\mathbf k\neq0}\frac{e^{-k^2/4\alpha^2}}{k^2}\,\big|S(\mathbf k)\big|^2, \qquad S(\mathbf k) = \sum_j q_j\,e^{-i\mathbf k\cdot\mathbf r_j}}$$

**Units check:** $|S|^2$ is in C², $1/k^2$ in m², $V$ in m³, $\varepsilon_0$ in C² J⁻¹ m⁻¹:

$$\frac{\text{C}^2\cdot\text{m}^2}{\text{m}^3\cdot\text{C}^2\,\text{J}^{-1}\,\text{m}^{-1}} = \text{J}\;\checkmark$$

**Same result via Fourier orthogonality.** Write $U_{\text{recip}} = \tfrac12\int_V\rho_q\,\phi_B\,dV$ with $\rho_q = \frac1V\sum_{\mathbf k'}\hat\rho_q(\mathbf k')e^{i\mathbf k'\cdot\mathbf r}$ and $\phi_B = \frac1V\sum_{\mathbf k}\hat\phi_B(\mathbf k)e^{i\mathbf k\cdot\mathbf r}$. The box integral $\int_Ve^{i(\mathbf k+\mathbf k')\cdot\mathbf r}dV = V\delta_{\mathbf k',-\mathbf k}$ keeps only $\mathbf k' = -\mathbf k$:

$$U_{\text{recip}} = \frac{1}{2V}\sum_{\mathbf k\neq0}\hat\rho_q(-\mathbf k)\,\hat\phi_B(\mathbf k) = \frac{1}{2V}\sum_{\mathbf k\neq0}S(\mathbf k)^*\,\frac{e^{-k^2/4\alpha^2}S(\mathbf k)}{\varepsilon_0k^2}$$

which is the same boxed formula.

### 7.6 Why $e^{-k^2/4\alpha^2}$ and not $e^{-k^2/2\alpha^2}$

A tempting shortcut is to use the energy of the clouds with themselves, $\tfrac12\int_V\rho_B\,\phi_B\,dV$. That replaces $\hat\rho_q = S$ by $\hat\rho_B = \hat g\,S$ in Section 7.5 and gives

$$\frac{1}{2V\varepsilon_0}\sum_{\mathbf k\neq0}\frac{|\hat\rho_B(\mathbf k)|^2}{k^2} = \frac{1}{2V\varepsilon_0}\sum_{\mathbf k\neq0}\frac{e^{-k^2/2\alpha^2}}{k^2}\,|S(\mathbf k)|^2 \qquad\text{(not the Ewald term)}$$

This is the energy of **cloud–cloud** interactions. Two clouds of parameter $\alpha$ interact like a point charge with a cloud of parameter $\alpha/\sqrt2$, i.e. through $\mathrm{erf}(\alpha r/\sqrt2)/r$, and $e^{-k^2/4(\alpha/\sqrt2)^2} = e^{-k^2/2\alpha^2}$. But the splitting identity of Section 1.3 produces $\mathrm{erf}(\alpha r)/r$, which is **point–cloud**. Using $e^{-k^2/2\alpha^2}$ together with the standard $U_{\text{real}}$ (with $\mathrm{erfc}(\alpha r)$) and $U_{\text{self}}$ is inconsistent: the total then depends on $\alpha$ (numbers in Section 9).

### 7.7 Interpretation

$$U_{\text{recip}} = \frac{1}{2\varepsilon_0V}\sum_{\mathbf k\neq0}\underbrace{\frac{1}{k^2}}_{\text{Poisson}}\;\underbrace{e^{-k^2/4\alpha^2}}_{\text{Gaussian cloud}}\;\underbrace{\Big|\sum_jq_je^{-i\mathbf k\cdot\mathbf r_j}\Big|^2}_{\text{structure factor}}$$

| Factor | Origin | Role |
|---|---|---|
| $1/k^2$ | Poisson's equation (Section 6.4) | long waves carry the most energy |
| $e^{-k^2/4\alpha^2}$ | Fourier transform of one cloud (Section 5) | suppresses short waves, so few $\mathbf k$ are needed |
| $\lvert S(\mathbf k)\rvert^2$ | charges and positions (Section 3.1) | how strongly the configuration contains wave $\mathbf k$ |
| $1/V$ | Fourier normalisation (Section 2) | |
| $1/2$ | double counting of pairs (Section 7.1) | |
| $1/\varepsilon_0$ | SI form of Poisson's equation | |

$\alpha$ shifts work between the real-space and reciprocal-space sums. It changes their convergence and cost, but not the total energy when all three terms are used consistently.

---

## 8. The self term and the total energy

### 8.1 Potential of a cloud at its own centre

From Section 1.2, $\phi_G(r) = \dfrac{q\,\mathrm{erf}(\alpha r)}{4\pi\varepsilon_0r}$. For small $z$, $e^{-t^2} \approx 1$ on $0 \le t \le z$, so $\mathrm{erf}(z) \approx \dfrac{2}{\sqrt\pi}z$. With $z = \alpha r$:

$$\phi_G(0) = \lim_{r\to0}\frac{q}{4\pi\varepsilon_0}\cdot\frac{2\alpha r/\sqrt\pi}{r} = \frac{q}{4\pi\varepsilon_0}\cdot\frac{2\alpha}{\sqrt\pi}$$

It is finite: a smooth cloud has no $1/r$ spike.

### 8.2 The self energy

$U_{\text{recip}}$ includes each point charge $q_i$ sitting at the centre of its own cloud. This is not a physical interaction; it is removed with the same $\tfrac12$:

$$U_{\text{self}} = \frac12\sum_i q_i\,\phi_{G,i}(0) = \frac12\sum_i q_i\cdot\frac{q_i}{4\pi\varepsilon_0}\cdot\frac{2\alpha}{\sqrt\pi}$$

$$\boxed{U_{\text{self}} = \frac{1}{4\pi\varepsilon_0}\,\frac{\alpha}{\sqrt\pi}\sum_i q_i^2}$$

It does not depend on positions, so it contributes no force.

### 8.3 The total Ewald energy

$$\boxed{U = \underbrace{\frac{1}{4\pi\varepsilon_0}\cdot\frac12\sum_{i,j}\sum_{\mathbf n}{}'\frac{q_iq_j\,\mathrm{erfc}(\alpha r_{ij,\mathbf n})}{r_{ij,\mathbf n}}}_{U_{\text{real}}} + \underbrace{\frac{1}{2V\varepsilon_0}\sum_{\mathbf k\neq0}\frac{e^{-k^2/4\alpha^2}}{k^2}|S(\mathbf k)|^2}_{U_{\text{recip}}} - \underbrace{\frac{1}{4\pi\varepsilon_0}\frac{\alpha}{\sqrt\pi}\sum_iq_i^2}_{U_{\text{self}}}}$$

---

## 9. Numerical check

Three particles in a cubic box, $L = 10$ Å (all at $z = 2$ Å): $q_1 = +e$ at $(1.0, 2.0, 2.0)$ Å, $q_2 = -2e$ at $(2.5, 3.0, 2.0)$ Å, $q_3 = +e$ at $(9.0, 2.5, 2.0)$ Å. The box is neutral. All quantities are computed in SI (script in the appendix) and reported in eV.

| $\alpha$ (Å⁻¹) | $U_{\text{real}}$ (eV) | $U_{\text{recip}}$ (eV) | $U_{\text{self}}$ (eV) | $U = U_{\text{real}} + U_{\text{recip}} - U_{\text{self}}$ (eV) |
|---|---|---|---|---|
| 0.4 | −3.5880 | 5.0045 | 19.4979 | **−18.0814** |
| 0.6 | −1.4758 | 12.6413 | 29.2469 | **−18.0814** |
| 0.8 | −0.5242 | 21.4387 | 38.9958 | **−18.0814** |

The three parts change with $\alpha$, but the total does not.

**With the incorrect factor $e^{-k^2/2\alpha^2}$** (Section 7.6) and the same real and self terms, the totals are −21.3986, −24.8930 and −28.2972 eV for $\alpha$ = 0.4, 0.6, 0.8 Å⁻¹. They depend on $\alpha$, so that version is inconsistent.

The same formulas applied to NaCl (8-ion cell, Na–Cl distance 2.82 Å) give the Madelung constant 1.747565, the textbook value.

---

## 10. Reciprocal-space force

The force on particle $i$ is $\mathbf F_i = -\nabla_{\mathbf r_i}U_{\text{recip}}$. Only $|S(\mathbf k)|^2$ depends on $\mathbf r_i$.

**Step 1: derivative of $S$.** Only the $j = i$ term of $S$ depends on $\mathbf r_i$:

$$\nabla_{\mathbf r_i}S(\mathbf k) = \nabla_{\mathbf r_i}\big(q_i\,e^{-i\mathbf k\cdot\mathbf r_i}\big) = -i\mathbf k\,q_i\,e^{-i\mathbf k\cdot\mathbf r_i}$$

**Step 2: derivative of $|S|^2 = S\,S^*$.** By the product rule, and because the second term is the conjugate of the first:

$$\nabla_{\mathbf r_i}|S|^2 = (\nabla_{\mathbf r_i}S)\,S^* + S\,(\nabla_{\mathbf r_i}S)^* = 2\,\mathrm{Re}\big[(\nabla_{\mathbf r_i}S)\,S^*\big] = 2q_i\mathbf k\,\mathrm{Re}\big[-i\,e^{-i\mathbf k\cdot\mathbf r_i}S^*\big]$$

**Step 3: simplify.** For any complex $w$, $\mathrm{Re}(-iw) = \mathrm{Im}(w)$. With $w = e^{-i\mathbf k\cdot\mathbf r_i}S^*$, and $\mathrm{Im}(w) = -\mathrm{Im}(w^*) = -\mathrm{Im}\big(S\,e^{i\mathbf k\cdot\mathbf r_i}\big)$:

$$\nabla_{\mathbf r_i}|S|^2 = -2q_i\mathbf k\,\mathrm{Im}\big[S(\mathbf k)\,e^{i\mathbf k\cdot\mathbf r_i}\big]$$

**Step 4: the force.**

$$\boxed{\mathbf F_i = -\frac{1}{2V\varepsilon_0}\sum_{\mathbf k\neq0}\frac{e^{-k^2/4\alpha^2}}{k^2}\nabla_{\mathbf r_i}|S|^2 = \frac{q_i}{V\varepsilon_0}\sum_{\mathbf k\neq0}\mathbf k\,\frac{e^{-k^2/4\alpha^2}}{k^2}\,\mathrm{Im}\big[S(\mathbf k)\,e^{i\mathbf k\cdot\mathbf r_i}\big]}$$

**Check** (3-particle box, $\alpha = 0.6$ Å⁻¹): the formula gives $\mathbf F_1 = (5.36164, 1.83909, 0)$ eV/Å, $\mathbf F_2 = (-5.09980, -2.61440, 0)$ eV/Å, $\mathbf F_3 = (-0.26184, 0.77531, 0)$ eV/Å, identical to a finite-difference derivative of $U_{\text{recip}}$.

---

## 11. Key results collected

**Allowed wave vectors**
$$\mathbf k = \frac{2\pi}{L}(m_x, m_y, m_z)$$

**Fourier series and coefficient**
$$\rho(\mathbf r) = \frac1V\sum_{\mathbf k}\hat\rho(\mathbf k)e^{i\mathbf k\cdot\mathbf r}, \qquad \hat\rho(\mathbf k) = \int_V\rho(\mathbf r)e^{-i\mathbf k\cdot\mathbf r}\,dV$$

**Normalised Gaussian and its transform**
$$g(\mathbf r) = \left(\frac{\alpha}{\sqrt\pi}\right)^3e^{-\alpha^2r^2}, \qquad \hat g(\mathbf k) = e^{-k^2/4\alpha^2}$$

**Structure factor**
$$S(\mathbf k) = \sum_jq_je^{-i\mathbf k\cdot\mathbf r_j}$$

**Gaussian charge-density coefficient**
$$\hat\rho_B(\mathbf k) = e^{-k^2/4\alpha^2}\,S(\mathbf k)$$

**Fourier-space potential**
$$\hat\phi_B(\mathbf k) = \frac{\hat\rho_B(\mathbf k)}{\varepsilon_0k^2}, \qquad \mathbf k\neq\mathbf 0$$

**Reciprocal-space energy**
$$\boxed{U_{\text{recip}} = \frac{1}{2V\varepsilon_0}\sum_{\mathbf k\neq0}\frac{e^{-k^2/4\alpha^2}}{k^2}\left|\sum_jq_je^{-i\mathbf k\cdot\mathbf r_j}\right|^2}$$

**Self energy**
$$U_{\text{self}} = \frac{1}{4\pi\varepsilon_0}\frac{\alpha}{\sqrt\pi}\sum_iq_i^2$$

**Total**
$$U = U_{\text{real}} + U_{\text{recip}} - U_{\text{self}}$$

**Reciprocal force**
$$\mathbf F_i = \frac{q_i}{V\varepsilon_0}\sum_{\mathbf k\neq0}\mathbf k\,\frac{e^{-k^2/4\alpha^2}}{k^2}\,\mathrm{Im}\big[S(\mathbf k)\,e^{i\mathbf k\cdot\mathbf r_i}\big]$$

---

## Appendix: Python check (SI units)

```python
import numpy as np
from scipy.constants import e, epsilon_0, pi
from scipy.special import erfc

k_e = 1 / (4 * pi * epsilon_0)          # 8.988e9 N m^2 C^-2
ANG = 1e-10

# 3 atoms in a 10 A cubic box (SI units)
L = 10 * ANG
V = L**3
pos = np.array([[1.0, 2.0, 2.0], [2.5, 3.0, 2.0], [9.0, 2.5, 2.0]]) * ANG
q = np.array([1.0, -2.0, 1.0]) * e

def kvecs(alpha, nsig=4.5):
    kmax = 2 * alpha * nsig                       # exp(-kmax^2/4a^2) ~ exp(-nsig^2)
    M = int(np.ceil(kmax * L / (2 * pi))) + 1
    out = []
    for mx in range(-M, M + 1):
        for my in range(-M, M + 1):
            for mz in range(-M, M + 1):
                if mx == my == mz == 0:
                    continue
                out.append(2 * pi * np.array([mx, my, mz]) / L)
    return np.array(out)

def S_of(k):                                       # S(k) = sum_j q_j exp(-i k.r_j)
    return np.sum(q[None, :] * np.exp(-1j * k @ pos.T), axis=1)

def U_real(alpha, rcut):
    nimg = int(np.ceil(rcut / L))
    sh = np.array([[a, b, c] for a in range(-nimg, nimg + 1)
                   for b in range(-nimg, nimg + 1) for c in range(-nimg, nimg + 1)]) * L
    U = 0.0
    for i in range(3):
        for j in range(3):
            r = np.linalg.norm(pos[j] - pos[i] + sh, axis=1)
            keep = (r > 1e-20) & (r < rcut)
            U += 0.5 * q[i] * q[j] * np.sum(erfc(alpha * r[keep]) / r[keep])
    return k_e * U

def U_recip(alpha, factor=4):
    k = kvecs(alpha); k2 = np.sum(k * k, axis=1)
    S = S_of(k)
    return np.sum(np.exp(-k2 / (factor * alpha**2)) / k2 * np.abs(S)**2) / (2 * V * epsilon_0)

def U_self(alpha):                                 # positive; subtracted
    return k_e * alpha / np.sqrt(pi) * np.sum(q**2)

def F_recip(alpha, i):
    k = kvecs(alpha); k2 = np.sum(k * k, axis=1)
    S = S_of(k)
    w = np.exp(-k2 / (4 * alpha**2)) / k2 * np.imag(S * np.exp(1j * k @ pos[i]))
    return q[i] / (V * epsilon_0) * np.sum(k * w[:, None], axis=0)

print("correct reciprocal factor exp(-k^2/4a^2):")
for a_inv_A in [0.4, 0.6, 0.8]:
    a = a_inv_A / ANG
    Ur, Uk, Us = U_real(a, 4.5 / a), U_recip(a), U_self(a)
    print(f"  alpha={a_inv_A}: real={Ur/e:8.4f}  recip={Uk/e:8.4f}  self={Us/e:8.4f}  "
          f"total=real+recip-self={(Ur+Uk-Us)/e:9.4f} eV")

print("wrong factor exp(-k^2/2a^2) (cloud-cloud energy) with the same real and self terms:")
for a_inv_A in [0.4, 0.6, 0.8]:
    a = a_inv_A / ANG
    Ur, Uk, Us = U_real(a, 4.5 / a), U_recip(a, factor=2), U_self(a)
    print(f"  alpha={a_inv_A}: recip={Uk/e:8.4f}  total={(Ur+Uk-Us)/e:9.4f} eV")

# force check (alpha = 0.6 / A)
a = 0.6 / ANG
h = 1e-5 * ANG
for i in range(3):
    num = np.zeros(3)
    for d in range(3):
        p0 = pos.copy()
        pos[i, d] += h; up = U_recip(a)
        pos[i, d] -= 2 * h; um = U_recip(a)
        pos[:] = p0
        num[d] = -(up - um) / (2 * h)
    f = F_recip(a, i)
    print(f"  atom {i+1}: formula {np.round(f*ANG/e,5)} eV/A   finite difference {np.round(num*ANG/e,5)} eV/A")
```

Output:

```
correct reciprocal factor exp(-k^2/4a^2):
  alpha=0.4: real= -3.5880  recip=  5.0045  self= 19.4979  total=real+recip-self= -18.0814 eV
  alpha=0.6: real= -1.4758  recip= 12.6413  self= 29.2469  total=real+recip-self= -18.0814 eV
  alpha=0.8: real= -0.5242  recip= 21.4387  self= 38.9958  total=real+recip-self= -18.0814 eV
wrong factor exp(-k^2/2a^2) (cloud-cloud energy) with the same real and self terms:
  alpha=0.4: recip=  1.6873  total= -21.3986 eV
  alpha=0.6: recip=  5.8297  total= -24.8930 eV
  alpha=0.8: recip= 11.2229  total= -28.2972 eV
  atom 1: formula [5.36164 1.83909 0.     ] eV/A   finite difference [ 5.36164  1.83909 -0.     ] eV/A
  atom 2: formula [-5.0998 -2.6144  0.    ] eV/A   finite difference [-5.0998 -2.6144 -0.    ] eV/A
  atom 3: formula [-0.26184  0.77531  0.     ] eV/A   finite difference [-0.26184  0.77531  0.     ] eV/A
```
