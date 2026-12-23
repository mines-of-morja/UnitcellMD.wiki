# Potential-energy model

This page states the classical force field that the engine's `force-field` provider computes (the
independent `ucmd-ff` provider computes the same terms, but without PME, neighbour list, LJ
shift, tail correction, pair overrides and species scale): the functional forms, their forces and
their virials. It follows the engine's [theory document](https://github.com/mines-of-morja/ucmd-engine/blob/main/docs/theory.md),
which is written from the source code. Electrostatics are on [Electrostatics](Electrostatics), the
polarizable extension on [Drude polarization](Drude-Polarization).

## Overview

The engine propagates $`N`$ classical point particles on a potential-energy surface
$`U(\mathbf r_1,\dots,\mathbf r_N;\mathbf h)`$, with $`\mathbf h`$ the cell matrix. For an OPLS-AA
class force field

```math
U=\underbrace{U_\mathrm{bond}+U_\mathrm{angle}+U_\mathrm{dihedral}+U_\mathrm{improper}}_{U_\mathrm{bonded}}
+\underbrace{U_\mathrm{LJ}+U_\mathrm{LJ,14}+U_\mathrm{Coul}}_{U_\mathrm{nb}} .
```

Bonded terms act within a molecule along the bond graph. Nonbonded terms act between all pairs
that are not excluded. Every term returns energy, forces $`\mathbf F_i=-\partial U/\partial\mathbf r_i`$
and virial $`\mathsf W=-\partial U/\partial\boldsymbol\varepsilon`$, and every term passes the
finite-difference test kit ([Force-provider contract](Force-Provider-Contract#conformance-tests)).
The one exception is the dispersion tail correction, whose virial is not the strain derivative of
its energy and is left out of the virial check ([below](#long-range-dispersion-tail-correction)).

Notation: $`\mathbf r_{ij}=\mathbf r_i-\mathbf r_j`$, $`r_{ij}=\lvert\mathbf r_{ij}\rvert`$,
$`\mathbf a\otimes\mathbf b`$ the outer product, $`(\mathbf a\otimes\mathbf b)_{ab}=a_ab_b`$.

## Bonded interactions

Bonded terms use the unwrapped positions directly; molecules are whole, so no minimum image is
needed. The energy terms are reported as `bond`, `angle`, `dihedral` and `improper`. The forces of
each term sum to zero, so the virial does not depend on the origin.

### Bonds

For a bond $`(i,j)`$ with $`\mathbf d=\mathbf r_j-\mathbf r_i`$ and $`r=\lvert\mathbf d\rvert`$:

```math
U=\tfrac12k_b(r-r_0)^2,\qquad
\mathbf F_i=k_b(r-r_0)\,\frac{\mathbf d}{r},\qquad \mathbf F_j=-\mathbf F_i,\qquad
\mathsf W=(\mathbf r_i-\mathbf r_j)\otimes\mathbf F_i .
```

### Angles

For an angle $`i`$–$`j`$–$`k`$ with vertex $`j`$, let $`\mathbf u=\mathbf r_i-\mathbf r_j`$,
$`\mathbf v=\mathbf r_k-\mathbf r_j`$ and $`\mathbf w=\mathbf u\times\mathbf v`$. The angle is
computed with `atan2`, which stays accurate near 0 and π:

```math
\theta=\mathrm{atan2}\big(\lvert\mathbf w\rvert,\ \mathbf u\cdot\mathbf v\big),\qquad
U=\tfrac12k_\theta(\theta-\theta_0)^2,
```

```math
\mathbf F_i=\frac{U'(\theta)}{\lvert\mathbf w\rvert\,u^2}\,\mathbf w\times\mathbf u,\qquad
\mathbf F_k=-\frac{U'(\theta)}{\lvert\mathbf w\rvert\,v^2}\,\mathbf w\times\mathbf v,\qquad
\mathbf F_j=-\mathbf F_i-\mathbf F_k,\qquad
\mathsf W=\mathbf u\otimes\mathbf F_i+\mathbf v\otimes\mathbf F_k .
```

In a linear arrangement the force direction is undefined. If $`U'(\theta)`$ vanishes there (for
example $`\theta_0=180°`$), the energy is counted and no force is added; otherwise it is an error.

### Torsion angle

For four atoms $`i,j,k,l`$:

```math
\mathbf r_{ij}=\mathbf r_i-\mathbf r_j,\quad
\mathbf r_{kj}=\mathbf r_k-\mathbf r_j,\quad
\mathbf r_{kl}=\mathbf r_k-\mathbf r_l,\quad
\mathbf m=\mathbf r_{ij}\times\mathbf r_{kj},\quad
\mathbf n=\mathbf r_{kj}\times\mathbf r_{kl},
```

```math
\varphi=\mathrm{atan2}\big(\lvert\mathbf r_{kj}\rvert\,\mathbf r_{ij}\cdot\mathbf n,\ \ \mathbf m\cdot\mathbf n\big)\in(-\pi,\pi],
```

with the IUPAC sign convention (trans $`=\pi`$), as in GROMACS and OpenMM.

### Torsion energy forms

| Form | $`U(\varphi)`$ | Used for |
|---|---|---|
| periodic | $`k\,[1+\cos(n\varphi-\varphi_0)]`$ | proper and improper |
| OPLS Fourier | $`\tfrac12[V_1(1+\cos\varphi)+V_2(1-\cos2\varphi)+V_3(1+\cos3\varphi)+V_4(1-\cos4\varphi)]`$ | proper |
| Ryckaert–Bellemans | $`\sum_{n=0}^{5}C_n\cos^n\psi`$, with $`\psi=\varphi-\pi`$ | proper |
| harmonic | $`\tfrac12k\,\Delta^2`$, $`\Delta=\varphi-\xi_0`$ wrapped into $`[-\pi,\pi)`$ | improper |

Several entries with the same four atoms add up (for example periodic terms with $`n=1,2,3`$).

### Torsion forces

With $`U'=\mathrm dU/\mathrm d\varphi`$ (Blondel–Karplus form):

```math
\mathbf F_i=-U'\,\frac{\lvert\mathbf r_{kj}\rvert}{m^2}\,\mathbf m,\qquad
\mathbf F_l=+U'\,\frac{\lvert\mathbf r_{kj}\rvert}{n^2}\,\mathbf n,
```

```math
\mathbf s=\frac{\mathbf r_{ij}\cdot\mathbf r_{kj}}{r_{kj}^2}\,\mathbf F_i
-\frac{\mathbf r_{kl}\cdot\mathbf r_{kj}}{r_{kj}^2}\,\mathbf F_l,\qquad
\mathbf F_j=\mathbf s-\mathbf F_i,\qquad
\mathbf F_k=-\mathbf s-\mathbf F_l .
```

The virial is taken relative to atom $`j`$, which avoids cancellation between large unwrapped
coordinates:

```math
\mathsf W=\sum_{a\in\lbrace i,k,l\rbrace}(\mathbf r_a-\mathbf r_j)\otimes\mathbf F_a .
```

Collinear triples ($`m^2`$, $`n^2`$ or $`r_{kj}^2\le10^{-24}`$ in nm units) are an error.

## Nonbonded interactions

### Pair classes: exclusions and 1-4 pairs

Let $`d_{ij}`$ be the shortest path length between atoms $`i`$ and $`j`$ in the bond graph of one
molecule (found by breadth-first search; in rings a pair counts by its shortest path):

| $`d_{ij}`$ | Class | Treatment |
|---|---|---|
| 1 or 2 | excluded, $`\mathcal E`$ | no direct LJ or Coulomb interaction |
| 3 | 1-4 pair, $`\mathcal Q`$ | LJ scaled by $`f_\mathrm{LJ}`$, Coulomb by $`f_\mathrm C`$; no cutoff, no shift |
| ≥ 4, or different molecules | normal, $`\mathcal N`$ | full interaction |

The package keys are `scale_14_lj` ($`f_\mathrm{LJ}`$) and `scale_14_coulomb` ($`f_\mathrm C`$);
OPLS-AA uses $`f_\mathrm{LJ}=f_\mathrm C=0.5`$. This is the behaviour of LAMMPS `special_bonds` and
OpenMM `createExceptionsFromBonds`.

### Combination rules

```math
\epsilon_{ij}=\sqrt{\epsilon_i\epsilon_j},\qquad
\sigma_{ij}=\begin{cases}\sqrt{\sigma_i\sigma_j}&\text{geometric (OPLS)}\\
\tfrac12(\sigma_i+\sigma_j)&\text{Lorentz–Berthelot (AMBER, OpenFF)}\end{cases}
```

**Pair overrides** (spec 0.1.2, ADR 0015, the CHARMM `NBFIX` form). A package may give its own
$`(\sigma_{ij},\epsilon_{ij})`$ for single pairs of atom types. An override applies to every pair of
those types, 1-4 pairs included (which are then scaled by $`f_\mathrm{LJ}`$ as usual), and the tail
correction uses it. It is how an ion–solvent correction becomes an ordinary package.

**Species ε scale** (spec 0.2.0). A factor $`K(A,B)`$ per pair of molecule types multiplies the
well depth, $`\epsilon_{ij}^\mathrm{eff}=K(m(i),m(j))\,\epsilon_{ij}`$, with $`\sigma_{ij}`$ unchanged,
in every LJ pair (1-4 pairs, then also scaled by $`f_\mathrm{LJ}`$, and the tail correction
included). It is OPLS&Pol's $`K_\mathrm{LJ}`$, which removes the polarization that a fixed-charge
LJ already contains ([Drude polarization](Drude-Polarization#species-lennard-jones-scale)).

### Lennard-Jones

```math
u_{ij}(r)=4\epsilon_{ij}\left[\left(\frac{\sigma_{ij}}{r}\right)^{12}-\left(\frac{\sigma_{ij}}{r}\right)^{6}\right],
```

```math
U_\mathrm{LJ}=\sum_{(i,j)\in\mathcal N,\ r_{ij}\lt r_c}\big[u_{ij}(r_{ij})-s_{ij}\big],\qquad
s_{ij}=\begin{cases}0&\text{truncate}\\u_{ij}(r_c)&\text{potential shift}\end{cases}
```

The key is `lj_cutoff_mode = "truncate"` (default) or `"potential-shift"`.

With $`x=(\sigma_{ij}/r_{ij})^6`$ the force and virial of a pair are

```math
\mathbf F_i=\frac{24\epsilon_{ij}\,(2x^2-x)}{r_{ij}^2}\,\mathbf r_{ij},\qquad
\mathbf F_j=-\mathbf F_i,\qquad \mathsf W_{ij}=\mathbf r_{ij}\otimes\mathbf F_i ,
```

and the 1-4 term is $`U_\mathrm{LJ,14}=f_\mathrm{LJ}\sum_{(i,j)\in\mathcal Q}u_{ij}(r_{ij})`$.

One neighbour list serves LJ and real-space Coulomb with one cutoff (1.2–1.4 nm for the
electrolyte). A truncated LJ potential and its force are both discontinuous at $`r_c`$; the
potential shift makes the energy continuous and leaves the force unchanged.

### Long-range dispersion (tail) correction

Optional (`dispersion_correction = true`); the OPLS-AA protocols switch it on, because OPLS-AA was
parameterized with it (ADR 0009). It assumes a homogeneous fluid, $`g(r)=1`$, beyond $`r_c`$. With
$`N_\alpha`$ the number of atoms of type $`\alpha`$ and $`x_{\alpha\beta}=\sigma_{\alpha\beta}/r_c`$,
summed over all ordered type pairs:

```math
U_\mathrm{tail}=\frac{8\pi}{3V}\sum_{\alpha,\beta}N_\alpha N_\beta\,\epsilon_{\alpha\beta}\sigma_{\alpha\beta}^3
\left(\frac{x_{\alpha\beta}^9}{3}-x_{\alpha\beta}^3\right),
```

```math
\mathsf W_\mathrm{tail}=\mathsf 1\,\frac{16\pi}{3V}\sum_{\alpha,\beta}N_\alpha N_\beta\,\epsilon_{\alpha\beta}\sigma_{\alpha\beta}^3
\left(\frac{2x_{\alpha\beta}^9}{3}-x_{\alpha\beta}^3\right).
```

$`U_\mathrm{tail}`$ belongs to the `lj` energy term. It does not add back the shift $`s_{ij}`$ of a
potential-shifted cutoff. Because $`\mathrm{tr}\,\mathsf W_\mathrm{tail}/3V`$ is not
$`-\mathrm dU_\mathrm{tail}/\mathrm dV`$ for a truncated potential, the conserved quantity of an NPT
run cannot be exactly conserved with the tail correction. The effect on the electrolyte is not
small: at 1.4 nm it lowers the pressure of a 1 M EC:EMC box by about 158 bar, which raises NPT
densities by roughly 1 %.

### Coulomb

Point charges interact by $`k_eq_iq_j/r_{ij}`$, with the Coulomb constant
$`k_e=e^2N_A/(4\pi\varepsilon_0)=138.935\,457\,644`$ kJ mol⁻¹ nm e⁻², and $`f_\mathrm C`$ for 1-4
pairs. In a non-periodic system all pairs are summed directly. In a periodic system the sum is
split by Ewald's method and evaluated by classic Ewald or smooth particle-mesh Ewald
([Electrostatics](Electrostatics)). The energy term `coulomb` contains the real-space,
reciprocal, self and exclusion parts and the scaled 1-4 Coulomb.

## Conventions of the OPLS-AA working horse

| Convention | Value |
|---|---|
| combination rule | geometric for σ and ε |
| 1-4 scaling | 0.5 (LJ), 0.5 (Coulomb) |
| harmonic forms | $`\tfrac12k(\dots)^2`$ in the package; $`k=2K`$ from sources that write $`K(\dots)^2`$ |
| dihedrals | Ryckaert–Bellemans or periodic (ADR 0009); the `opls-aa-carbonates` set has Ryckaert–Bellemans dihedrals and periodic impropers |
| cutoff | 1.4 nm for LJ and real-space Coulomb, as in Lehnert 2025 |
| long-range Coulomb | PME, tolerance 10⁻⁵ |
| tail correction | on (energy and pressure) |

The parameter sets themselves are described on [Force-field models](Force-Field-Models).

## Neighbour list

A half Verlet list ($`i\lt j`$) holds all pairs within $`r_c+r_\mathrm{skin}`$ (default skin 0.2 nm for
`force-field`, 0.1 nm for `lennard-jones`). It is rebuilt when any atom has moved more than
$`r_\mathrm{skin}/2`$ since the last build, or when the cell changes. A cell grid in fractional
coordinates is used when every direction fits at least three grid cells; otherwise all pairs are
tested. The list affects only the cost: interactions are cut at $`r_c`$. Partners with
$`d_{ij}\le3`$ (excluded and 1-4 pairs) are stored per atom in a sorted list and skipped in the
pair loop; the 1-4 pairs
are evaluated from their own list with precomputed $`\sigma_{ij}`$, $`f_\mathrm{LJ}\epsilon_{ij}`$
and $`f_\mathrm Cq_iq_j`$.

The pair loop runs over chunks of rows whose boundaries depend only on the atom count, with
per-chunk force buffers summed in chunk order, so results are bit-identical for any thread count
and across restarts ([Reproducibility](Reproducibility)).
