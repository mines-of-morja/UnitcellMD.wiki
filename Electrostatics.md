# Electrostatics

Long-range Coulomb interactions dominate the physics of an electrolyte. This page gives the three
methods of the engine's `force-field` provider: the direct sum, classic Ewald and smooth
particle-mesh Ewald (PME). The provider key is `coulomb = "direct" | "ewald" | "pme"`; PME is the
default for periodic systems and direct for non-periodic ones.

## Direct sum (non-periodic systems)

All pairs, no cutoff:

```math
U_\mathrm{Coul}=k_e\sum_{(i,j)\in\mathcal N}\frac{q_iq_j}{r_{ij}}
+f_\mathrm C\,k_e\sum_{(i,j)\in\mathcal Q}\frac{q_iq_j}{r_{ij}},\qquad
\mathbf F_i=\sum_j k_e\,\frac{q_iq_j}{r_{ij}^3}\,\mathbf r_{ij}
```

with the factor $`f_\mathrm C`$ for 1-4 partners and the pair classes $`\mathcal N`$ (normal),
$`\mathcal E`$ (excluded), $`\mathcal Q`$ (1-4) of [Potential-energy model](Potential-Energy-Model#pair-classes-exclusions-and-1-4-pairs).
It is exact, and serves molecules and clusters.

## Ewald splitting

In a periodic system the Coulomb sum over all images converges only conditionally. Ewald's method
writes $`1/r=\mathrm{erfc}(\alpha r)/r+\mathrm{erf}(\alpha r)/r`$. The first part is short-ranged
and summed in real space; the second is smooth and summed in reciprocal space.

- **Neutrality.** Periodic systems must be neutral, $`\lvert\sum_iq_i\rvert\le10^{-6}e`$ (spec
  `E_NET_CHARGE`). No neutralizing background charge is added.
- **Boundary.** The $`\mathbf k=0`$ term is omitted: conducting ("tin-foil") boundary conditions.

The energy has five parts,

```math
U_\mathrm{Coul}=U_\mathrm{real}+U_\mathrm{rec}+U_\mathrm{self}+U_\mathrm{excl}+U_{14}.
```

**Real space** (normal pairs within $`r_c`$, minimum image):

```math
U_\mathrm{real}=k_e\sum_{(i,j)\in\mathcal N,\ r_{ij}\lt r_c}q_iq_j\,\frac{\mathrm{erfc}(\alpha r_{ij})}{r_{ij}},
\qquad
\mathbf F_i=k_eq_iq_j\left[\frac{\mathrm{erfc}(\alpha r_{ij})}{r_{ij}}
+\frac{2\alpha}{\sqrt\pi}e^{-\alpha^2r_{ij}^2}\right]\frac{\mathbf r_{ij}}{r_{ij}^2}.
```

**Self energy** (each Gaussian charge interacting with itself in the reciprocal sum):

```math
U_\mathrm{self}=-\frac{k_e\,\alpha}{\sqrt\pi}\sum_iq_i^2 .
```

**Excluded pairs.** The reciprocal sum contains every pair, so excluded pairs are subtracted
again:

```math
U_\mathrm{excl}=-k_e\sum_{(i,j)\in\mathcal E}q_iq_j\,\frac{\mathrm{erf}(\alpha r_{ij})}{r_{ij}} .
```

**1-4 pairs** get the same subtraction with the unscaled charges, plus the scaled bare
interaction:

```math
U_{14}=k_e\sum_{(i,j)\in\mathcal Q}q_iq_j\left[\frac{f_\mathrm C}{r_{ij}}-\frac{\mathrm{erf}(\alpha r_{ij})}{r_{ij}}\right].
```

For very short distances ($`\alpha r\lt 0.01`$, for example a Drude particle sitting on its core) the
subtraction uses a series, so no nearly equal numbers are subtracted.

**Splitting parameter.** From the tolerance $`\delta`$ (`ewald_tolerance`, default 10⁻⁵) with
OpenMM's rule,

```math
\alpha=\frac{\sqrt{-\ln(2\delta)}}{r_c},
```

so that matched comparisons with OpenMM are exact; or set directly with `ewald_alpha_per_nm`.
The tolerance has the OpenMM meaning (GROMACS's `ewald-rtol` is defined differently, by
$`\mathrm{erfc}(\alpha r_c)=\delta`$). Lehnert's PPPM accuracy of 10⁻⁵ is a relative force
accuracy, so equal numbers are comparable, not identical.

## Reciprocal space: classic Ewald

With the structure factor $`S(\mathbf k)=\sum_jq_je^{\mathrm i\mathbf k\cdot\mathbf r_j}`$ and
$`\mathbf k=2\pi\,\mathbf h^{-\top}\mathbf n`$, $`\mathbf n\in\mathbb Z^3`$:

```math
U_\mathrm{rec}=\frac{2\pi k_e}{V}\sum_{\mathbf k\ne0}\frac{e^{-k^2/4\alpha^2}}{k^2}\,\lvert S(\mathbf k)\rvert^2,
```

```math
\mathbf F_j=\frac{4\pi k_e}{V}\,q_j\sum_{\mathbf k\ne0}\frac{e^{-k^2/4\alpha^2}}{k^2}\,\mathbf k\;
\mathrm{Im}\big[e^{\mathrm i\mathbf k\cdot\mathbf r_j}S^*(\mathbf k)\big],
```

```math
\mathsf W=\sum_{\mathbf k\ne0}U_{\mathbf k}\left[\mathsf 1-2\left(\frac1{k^2}+\frac1{4\alpha^2}\right)\mathbf k\otimes\mathbf k\right],
```

where $`U_{\mathbf k}`$ is the summand of $`U_\mathrm{rec}`$ including its prefactor. The default
range per direction is $`\lvert n_d\rvert\le\lceil2\alpha\sqrt{-\ln\delta}\,H_d/2\pi\rceil`$, with
$`H_d`$ the perpendicular cell heights, unless `ewald_kmax` is given. Classic Ewald costs
$`O(N^{3/2})`$ at best and serves as the reference for PME.

## Reciprocal space: smooth particle-mesh Ewald

PME (Essmann et al., *J. Chem. Phys.* 103, 8577 (1995)) interpolates the charges onto a grid of
$`K_1\times K_2\times K_3`$ points with cardinal B-splines $`M_p`$ of order $`p`$ (`pme_order`,
default 5, allowed 4–6), and replaces the structure-factor sums by FFTs. The cost is $`O(N\log N)`$.

**B-splines:**

```math
M_2(u)=1-\lvert u-1\rvert\ \ (0\le u\le2),\qquad
M_n(u)=\frac{u\,M_{n-1}(u)+(n-u)\,M_{n-1}(u-1)}{n-1},\qquad
M_n'(u)=M_{n-1}(u)-M_{n-1}(u-1).
```

**Charge grid.** With the reciprocal vectors $`\mathbf a_d^*`$ (rows of $`\mathbf h^{-1}`$) and
the scaled fractional coordinates $`u_{id}=K_d\,\mathrm{frac}(\mathbf a_d^*\cdot\mathbf r_i)`$, the
charge at grid node $`\mathbf g`$ is (periodically wrapped)

```math
Q(\mathbf g)=\sum_iq_i\prod_{d=1}^3M_p(u_{id}-g_d),\qquad
\hat Q(\mathbf n)=\sum_{\mathbf g}Q(\mathbf g)\,e^{-2\pi\mathrm i\sum_dn_dg_d/K_d}.
```

**Energy.** With $`\mathbf m=\sum_d\tilde n_d\mathbf a_d^*`$, where $`\tilde n_d`$ is the signed
frequency ($`n_d`$ if $`n_d\le K_d/2`$, else $`n_d-K_d`$):

```math
U_\mathrm{rec}=\frac{k_e}{2\pi V}\sum_{\mathbf m\ne0}\frac{e^{-\pi^2m^2/\alpha^2}}{m^2}\,B(\mathbf n)\,\lvert\hat Q(\mathbf n)\rvert^2,
\qquad
B(\mathbf n)=\prod_{d=1}^3\left\lvert\sum_{k=0}^{p-2}M_p(k+1)\,e^{2\pi\mathrm in_dk/K_d}\right\rvert^{-2}.
```

Where a modulus vanishes (below 10⁻⁷), the mean of its two neighbours is used, as OpenMM does.

**Forces** are the exact gradient of this discrete energy. With the grid potential

```math
\phi(\mathbf g)=\mathrm{Re}\sum_{\mathbf m\ne0}\frac{k_e}{\pi V}\,\frac{e^{-\pi^2m^2/\alpha^2}}{m^2}\,B(\mathbf n)\,\hat Q(\mathbf n)\,e^{+2\pi\mathrm i\sum_dn_dg_d/K_d},
```

```math
\mathbf F_i=-q_i\sum_{\mathbf g}\phi(\mathbf g)\,\nabla_{\mathbf r_i}\prod_dM_p(u_{id}-g_d),\qquad
\nabla u_{id}=K_d\,\mathbf a_d^* .
```

**Virial:**

```math
\mathsf W=\sum_{\mathbf m\ne0}U_{\mathbf m}\left[\mathsf 1-2\left(\frac1{m^2}+\frac{\pi^2}{\alpha^2}\right)\mathbf m\otimes\mathbf m\right].
```

**Grid.** Either `pme_grid = [nx, ny, nz]`, or the smallest number with prime factors 2, 3, 5, 7
that is at least $`\lceil2\alpha h_d/(3\delta^{1/5})\rceil`$, with $`h_d`$ the diagonal elements of
$`\mathbf h`$ (OpenMM's rule). The grid is fixed at the first evaluation and then kept, also when a
barostat changes the cell (typically by a few per cent), as in GROMACS. Any reduced triclinic cell
is supported.

**Momentum.** As with any smooth PME, $`\sum_i\mathbf F_i`$ is small but not exactly zero, so
total momentum is not strictly conserved. Periodic centre-of-mass removal takes care of it.

**Determinism.** The 3-D FFT uses rustfft's scalar planner along each axis (no CPU-specific SIMD
paths), and the charges are spread plane by plane, each plane adding its atoms in index order, so
PME results are bit-identical on every
machine ([Reproducibility](Reproducibility)).

## Validation

| Test | Result |
|---|---|
| NaCl Madelung constant with classic Ewald | 1.747564594633, relative error 8.9 × 10⁻¹⁶ (criterion 10⁻⁸) |
| Coulomb energy independent of the splitting parameter α | to 10⁻⁷ relative; 10⁻⁹ in the test with Drude particles |
| PME against converged classic Ewald | rms relative force error ≤ 10⁻⁵ at default settings, converging with grid and order |
| PME against OpenMM PME with matched α, grid and order, 7036-atom electrolyte | energy relative error ≤ 1.6 × 10⁻¹³, forces ≈ 10⁻¹³ |
| finite-difference forces and strain virial | pass (test kit) |

Reports: [Validation](Validation).

## Charges in an electrolyte model

The fixed-charge OPLS models scale the ion charges by a factor ζ (0.75 for LiPF₆ in EC:EMC, after
Lehnert 2025). ζ is an approximate way to include the electronic screening that a non-polarizable
model lacks. The polarizable model drops ζ and keeps the ions at ±1 e, with explicit Drude
dipoles instead. See [Force-field models](Force-Field-Models#ion-charge-scaling-ζ) and
[Drude polarization](Drude-Polarization).
