# Pressure and observables

This page defines the mechanical and thermodynamic quantities that the engine reports in the
thermo table and the H5MD observables, and the subtleties that matter for molecular liquids at a
finite time step.

## Kinetic energy and temperature

```math
K=\sum_i\tfrac12m_i\lvert\mathbf v_i\rvert^2,\qquad
\mathsf K=\sum_i\tfrac12m_i\,\mathbf v_i\otimes\mathbf v_i,\qquad
T_\mathrm{kin}=\frac{2K}{N_fk_B},\qquad
N_f=3N-N_\mathrm{constraints}-N_\mathrm{removed}.
```

All velocities are on-step velocities $`\mathbf v(t_n)`$.

## The virial

The virial is minus the strain derivative of the energy, under the homogeneous deformation
$`\mathbf r^\top\to\mathbf r^\top(\mathsf 1+\boldsymbol\varepsilon)`$ of positions and lattice
vectors alike:

```math
W_{ab}=-\left.\frac{\partial U}{\partial\varepsilon_{ab}}\right\rvert_{\boldsymbol\varepsilon=0}.
```

For pair forces in a periodic system this is $`\mathsf W=\sum_{i\lt j}\mathbf r_{ij}\otimes\mathbf F_{ij}`$,
with $`\mathbf r_{ij}=\mathbf r_i-\mathbf r_j`$ and $`\mathbf F_{ij}`$ the force on $`i`$ due to $`j`$;
the reciprocal-space parts of Ewald and PME have their own analytic expressions
([Electrostatics](Electrostatics)). Every provider is checked against this definition by finite
differences of the energy under strain. The total virial contains the provider virial and the
constraint virial $`\mathsf W_c`$.

## Atomic pressure

```math
\mathsf P=\frac{2\mathsf K+\mathsf W}{V},\qquad p=\tfrac13\mathrm{tr}\,\mathsf P .
```

This is the `pressure_bar` column. With `pressure_tensor = true` the thermo table adds the six
components of $`\tfrac12(\mathsf P+\mathsf P^\top)`$ at every row, for Green–Kubo viscosity
([Transport theory](Transport-Theory#shear-viscosity)).

## Molecular pressure

Let $`G`$ be a group of atoms connected by bonds or constraints, with mass $`M_G`$, centre of mass
$`\mathbf R_G`$ and centre-of-mass velocity $`\mathbf V_G`$; an unconnected atom is a group of its
own. With $`\mathbf F_i`$ the provider forces and $`\mathsf W_c`$ the constraint virial:

```math
\mathsf W_\mathrm{mol}=\mathsf W-\mathsf W_c-\sum_G\sum_{i\in G}(\mathbf r_i-\mathbf R_G)\otimes\mathbf F_i,
\qquad
\mathsf K_\mathrm{mol}=\sum_G\tfrac12M_G\,\mathbf V_G\otimes\mathbf V_G,
```

```math
p_\mathrm{mol}=\frac{\mathrm{tr}(2\mathsf K_\mathrm{mol}+\mathsf W_\mathrm{mol})}{3V}.
```

$`p_\mathrm{mol}`$ is conjugate to a scaling of the group centres, so it is the pressure that drives
the barostat. In equilibrium and as $`\Delta t\to0`$ it has the same average as $`p`$. Without bonds
and constraints $`p_\mathrm{mol}=p`$. Column: `pressure_molecular_bar`, with
`pressure_molecular = true` in `[output.thermo]` (spec 0.1.3).

### Why the two differ at a finite time step

At finite $`\Delta t`$ the average of $`p`$ computed from velocity-Verlet on-step velocities is lower
than $`p_\mathrm{mol}`$. For harmonic internal motion the difference is

```math
\langle p_\mathrm{mol}\rangle-\langle p\rangle\approx\frac{1}{3V}\Big\langle\sum_i\frac{\Delta t^2\lvert\mathbf F_i\rvert^2}{4m_i}\Big\rangle
```

less the part that belongs to the group centres. The fast X–H vibrations of a flexible model
make this large at 1 fs. The molecular pressure, which sees only the slow centre-of-mass motion,
does not carry this bias. The same $`\Delta t^2\lvert\mathbf F\rvert^2/4m`$ term sets the temperature
offset described on [Time step and temperature](Time-Step-and-Temperature).

## Conserved quantity

```math
H=K+U+U_\mathrm{bath}+\big[P_0V-W_\mathrm{baro}\big]_\mathrm{NPT},
```

with $`U_\mathrm{bath}`$ the Nosé–Hoover chain energy; for CSVR and Langevin the bath term is minus
the accumulated heat, $`-\sum\Delta K_\mathrm{O}`$. Details on [Thermostats and barostats](Thermostats-and-Barostats#the-conserved-quantity).
Reported as `conserved_energy_kjmol`. Its drift, in $`k_BT`$ per ns per degree of freedom, is the
figure of merit for integration accuracy.

## Observables with Drude particles

A polarizable atom $`i`$ is a core (mass $`M_i-m_{D,i}`$, velocity $`\mathbf v_c`$) and a Drude particle
(mass $`m_{D,i}`$, velocity $`\mathbf v_D`$). Its centre-of-mass velocity, relative velocity and
reduced mass are

```math
\mathbf V_i=\frac{(M_i-m_{D,i})\mathbf v_c+m_{D,i}\mathbf v_D}{M_i},\qquad
\mathbf u_i=\mathbf v_D-\mathbf v_c,\qquad
\mu_i=\frac{(M_i-m_{D,i})\,m_{D,i}}{M_i}.
```

- **Temperature** $`T`$ uses the atoms: $`K_\mathrm{atoms}=\sum_i\tfrac12M_i\lvert\mathbf V_i\rvert^2`$
  with the $`N_f`$ above ($`N`$ = number of atoms). It is the temperature of `[thermostat]`.
- **Drude temperature** $`T_D=2K_\mathrm{rel}/(3N_Dk_B)`$, with
  $`K_\mathrm{rel}=\sum_i\tfrac12\mu_i\lvert\mathbf u_i\rvert^2`$ over the $`N_D`$ Drude particles. It
  is the temperature of the `[drude]` thermostat (≈ 1 K).
- **Kinetic energy** $`K=K_\mathrm{atoms}+K_\mathrm{rel}`$. The pressure tensor and the virial run
  over all particles, cores and Drude particles alike, so they are the exact mechanical ones of the
  extended system.
- The molecular pressure counts a Drude particle in the group of its atom.

## Pressure on the GPU (ADR 0022)

OpenMM has no virial. The bridge therefore computes $`W_{ab}=-\partial E/\partial\varepsilon_{ab}`$
by **central differences over six affine strains** at $`\varepsilon=10^{-3}`$, in a context that
never steps:

```math
W_{ab}\approx-\frac{E(\boldsymbol\varepsilon=+\epsilon\,\mathbf e_{ab})-E(\boldsymbol\varepsilon=-\epsilon\,\mathbf e_{ab})}{2\epsilon}.
```

The energy is that of a probe system: the model with its truncated LJ (and, with Drude particles,
the Thole and damping kernels and PME's real-space Coulomb) shifted to end at zero at the cutoff,
so the strain derivative has no cutoff jumps; the tail correction is added analytically. A tensor
costs twelve energy evaluations. Bridge and engine agree within 1 bar per component on liquid
single points in double precision; mixed precision adds white noise of a few bar, which does not
bias Green–Kubo integrals. With Drude particles mixed precision differs by 5–14 bar, so Drude
production tensors run in double.

Without the tensor, the bridge's pressure column is the molecular pressure of OpenMM's Monte Carlo
barostat, evaluated every `--pressure-every` steps (`nan` in the other rows).

## Thermodynamic quantities derived from runs

| Quantity | Estimator |
|---|---|
| density | $`\rho=\langle M_\mathrm{total}/V\rangle`$ from NPT (mean of the per-frame density) |
| isothermal compressibility | $`\kappa_T=\langle\delta V^2\rangle/(k_BT\langle V\rangle)`$ (computed in study scripts; not an `ucmd-analyze` command) |
| enthalpy of vaporization | $`\Delta H_\mathrm{vap}=\langle U_\mathrm{gas}\rangle-\langle U_\mathrm{liq}\rangle/N+RT`$ |
| static dielectric constant | $`\varepsilon=1+(\langle M^2\rangle-\langle\mathbf M\rangle^2)/(3\varepsilon_0\langle V\rangle k_BT)`$ |

Details: [Structure, thermodynamics and spectra](Structure-Thermodynamics-and-Spectra).
