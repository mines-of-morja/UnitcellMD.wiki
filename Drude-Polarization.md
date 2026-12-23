# Drude polarization

A fixed-charge force field cannot respond to its electrostatic environment. In the carbonate
electrolytes the fixed-charge models give a liquid that is too viscous and conducts too little; the
evidence so far places the error in the linear carbonates, and their pair energies, checked against
quantum chemistry, do not explain it. That points to many-body effects, which the polarizable model
tests, and to the liquid's structure ([Science programme](Science-Programme#where-the-models-stand)). Iteration 2
of the project adds **explicit electronic polarization**, which brings its own charges and scaled
Lennard-Jones well depths, through Drude oscillators in the functional form of
OPLS&Pol (C. Wang, Q. Wu, *npj Comput. Mater.* 12, 248 (2026), Supplementary Note 2, Eqs. 8–24),
which follows Lamoureux & Roux (CHARMM Drude) and Goloviznina et al. (CL&Pol).

Normative sources: [`spec/system-package.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/spec/system-package.md)
§5.4–§5.5, [`spec/units.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/spec/units.md)
§4–§5, `run-config.md` `[drude]`; ADR 0026 (the model in the spec, 0.2.0) and ADR 0028 (barostats,
0.2.1).

## The Drude oscillator

A polarizable atom is a **core** at the atom's position $`\mathbf r_i`$ and a charged **Drude
particle** (DP) at $`\mathbf r_i+\mathbf d_i`$, bound to the core by an isotropic harmonic spring:

```math
U_\mathrm{spring}=\sum_i\tfrac12k_i\lvert\mathbf d_i\rvert^2 .
```

**Polarizability.** In a uniform field $`\mathbf E`$ (force per unit charge) the force on the Drude
particle is $`q_\mathrm{DP}\mathbf E`$. The spring balances it at $`\mathbf d=q_\mathrm{DP}\mathbf E/k`$,
so the induced dipole is $`\boldsymbol\mu=q_\mathrm{DP}\mathbf d=(q_\mathrm{DP}^2/k)\mathbf E`$. The
polarizability *volume* is defined as for a point charge $`Q`$, whose field is $`E=k_eQ/r^2`$:
$`\mu=\alpha Q/r^2=\alpha E/k_e`$ (the Gaussian-unit α, the "Å³" of the literature). Hence

```math
\alpha=\frac{k_e\,q_\mathrm{DP}^2}{k}\qquad(\alpha\ \text{in nm}^3,\ k_e\ \text{in kJ mol}^{-1}\,\text{nm}\,e^{-2},\ q_\mathrm{DP}\ \text{in}\ e,\ k\ \text{in kJ mol}^{-1}\,\text{nm}^{-2}),
```

independent of the sign of $`q_\mathrm{DP}`$. Conversely $`\lvert q_\mathrm{DP}\rvert=\sqrt{\alpha k/k_e}`$;
for $`\alpha`$ = 1 Å³ and $`k`$ = 418 400 kJ mol⁻¹ nm⁻² this is 1.735359 e. The package stores the
charge and the spring, not α, so the two can never disagree.

**Spring convention.** The spec uses $`\tfrac12kd^2`$ like every harmonic form and like OpenMM.
OPLS&Pol prints $`K_Dd^2`$, so $`k=2K_D`$: $`K_D`$ = 500 kcal mol⁻¹ Å⁻² gives $`k`$ = 418 400 kJ mol⁻¹ nm⁻²,
exactly. Taking $`k=K_D`$ would double every polarizability. (OPLS&Pol SI Eq. 13 prints
$`q_D=\sqrt{\alpha\cdot2K_D}`$, which holds in units with $`k_e=1`$.)

**Charges and masses.** The atom keeps its `charge_e` as its **permanent charge** $`q'`$ and its
`mass_amu` as its **total mass** $`M`$. The core carries $`q'-q_\mathrm{DP}`$ and mass $`M-m_D`$; the
Drude particle carries $`q_\mathrm{DP}`$ and mass $`m_D`$. Net charges, formal charges and the
conductivity analysis therefore see $`q'`$ only, and the engine still never guesses a mass.

**What a Drude particle does.** It carries charge and its spring. It has no Lennard-Jones
interaction and no bonded term; LJ, bonded terms and constraints act on the cores.

## Electrostatic energy

The total energy is

```math
U=U_\mathrm{bonded}+U_\mathrm{spring}+U_\mathrm{LJ}+U_\mathrm{elec}.
```

$`U_\mathrm{elec}`$ is a sum over unordered pairs $`\lbrace i,j\rbrace`$ of different atoms. An atom's
core and its own Drude particle interact only through the spring. Give every atom up to three
**charge sites**:

| Site | Position | Charge | Exists for |
|---|---|---|---|
| permanent $`p_i`$ | $`\mathbf r_i`$ | $`q'_i`$ | every atom |
| core dipole $`c_i`$ | $`\mathbf r_i`$ | $`\delta_i=-q_{\mathrm{DP},i}`$ | polarizable atoms |
| Drude dipole $`D_i`$ | $`\mathbf r_i+\mathbf d_i`$ | $`-\delta_i=q_{\mathrm{DP},i}`$ | polarizable atoms |

The pair energy is

```math
\begin{aligned}
U_{ij}=k_e\Big[\;&w_{ij}\frac{q'_iq'_j}{r_{ij}}
+w_{ij}\sum_{\beta\in\lbrace c_j,D_j\rbrace}f_{ij}(r_{p_i\beta})\frac{q'_iq_\beta}{r_{p_i\beta}}
+w_{ij}\sum_{\alpha\in\lbrace c_i,D_i\rbrace}f_{ij}(r_{\alpha p_j})\frac{q_\alpha q'_j}{r_{\alpha p_j}}\\
&+\sum_{\alpha\in\lbrace c_i,D_i\rbrace}\sum_{\beta\in\lbrace c_j,D_j\rbrace}g_{ij}(r_{\alpha\beta})\frac{q_\alpha q_\beta}{r_{\alpha\beta}}\Big],
\end{aligned}
```

where $`r_{xy}`$ is the distance between two sites, sums over absent sites are empty, and $`w_{ij}`$
is the Coulomb weight of the atom pair (0 for 1-2 and 1-3, `scale_14_coulomb` for 1-4, 1
otherwise). Without Drude particles $`U_{ij}`$ reduces to plain Coulomb.

### Thole screening of the dipole–dipole terms

Two induced dipoles at short range would polarize each other without limit (the "polarization
catastrophe"). Thole's smeared-charge screening prevents this:

```math
g_{ij}(r)=\begin{cases}S_{ij}(r)&r\lt r_\mathrm{Thole}\\ w_{ij}&r\ge r_\mathrm{Thole}\end{cases},\qquad
S_{ij}(r)=1-\Big(1+\frac{s_{ij}r}{2}\Big)e^{-s_{ij}r},\qquad
s_{ij}=\frac{a_{ij}}{(\alpha_i\alpha_j)^{1/6}},\quad a_{ij}=\frac{a_i+a_j}{2}.
```

$`a_i`$ is the atom's dimensionless Thole parameter (2.6 in OPLS&Pol) and $`r_\mathrm{Thole}`$ the
`thole_cutoff_nm` (1.2 nm). Under `"all-drude-pairs"` **every** pair of polarizable atoms is
screened, intra- and intermolecular, **whatever its exclusion**: inside the cutoff the
dipole–dipole terms of a 1-2, 1-3 or 1-4 pair carry $`S_{ij}`$ with weight 1, not $`w_{ij}`$. Their
permanent–permanent and permanent–dipole terms keep $`w_{ij}`$. (The printed equations of the SI
multiply the Thole term by the special-bond weight; its text says "regardless of connectivity".
OpenMM's documented use and LAMMPS's `pair_style thole` agree with the text, which the spec
follows. The literal reading binds Li⁺ to EC, EMC and DMC 2.2–2.8 kcal/mol more weakly in the gas
phase.)

### Tang–Toennies damping of the Li⁺ permanent–dipole terms

The small, hard Li⁺ ion would polarize its neighbours too strongly at contact. The
permanent–dipole terms of pairs involving a damped core type are multiplied by

```math
f_\mathrm{TT}(r)=1-c\,e^{-br}\sum_{n=0}^{N}\frac{(br)^n}{n!},
```

with $`b`$ = 45 nm⁻¹ (4.5 Å⁻¹), $`c`$ = 1.0, $`N`$ = 4 in OPLS&Pol. $`f_{ij}=f_\mathrm{TT}`$ when both atoms
are polarizable, at least one is of a damped type, and $`r\lt r_\mathrm{Thole}`$; otherwise
$`f_{ij}=1`$. It acts on both cross terms. A pair with a non-polarizable atom (Li⁺–H) is not damped.

### Periodic systems

An implementation splits $`U_{ij}`$ into the plain Coulomb sum $`k_ew_{ij}q_xq_y/r`$ over every pair of
charge sites, evaluated with Ewald or PME, plus short-range corrections within the Thole cutoff in
the minimum image:

```math
k_e\,q_\alpha q_\beta\,\frac{S_{ij}-w_{ij}}{r}\quad\text{(dipole–dipole)},\qquad
k_e\,w_{ij}\,q'\,q_\beta\,\frac{f_\mathrm{TT}-1}{r}\quad\text{(damped permanent–dipole)}.
```

Both decay exponentially: with OPLS&Pol's parameters $`(1-S)`$ is at most 1.2 × 10⁻⁹ at 1.2 nm
(two PF₆⁻ phosphorus atoms, α = 2.46 Å³, so $`s`$ = 19.3 nm⁻¹) and $`(1-f_\mathrm{TT})`$ below
2 × 10⁻¹⁸, so the cutoff costs nothing measurable. The engine evaluates
$`S-w`$ and $`f-1`$ without subtracting nearly equal numbers.

A Drude particle inherits the exclusions of its atom: its Coulomb interactions with another atom's
sites carry that pair's $`w_{ij}`$, except for the screened dipole–dipole terms. In OpenMM these are
`NonbondedForce` exceptions for every core/Drude combination of an excluded or 1-4 pair.

## Species Lennard-Jones scale

`forcefield.lj_species_scale` is a list of `{molecule_types: [A, B], epsilon_scale: K}`: OPLS&Pol's
pair-specific scaling $`K_\mathrm{LJ}`$ (SI Eq. 14, Table 10). A fixed-charge LJ potential contains
part of the polarization energy implicitly; once polarization is explicit, that part must be taken
out of the dispersion:

```math
\epsilon_{ij}^\mathrm{eff}=K\big(m(i),m(j)\big)\,\epsilon_{ij},\qquad \sigma_{ij}\ \text{unchanged},
```

for **every** LJ pair, including intramolecular ones (their pair is $`(A,A)`$; 1-4 pairs are then
also scaled by `scale_14_lj`), and in the tail correction. Unlisted pairs have $`K=1`$; OPLS&Pol
leaves every Li⁺ pair at 1. Examples from OPLS&Pol: EMC–EMC 0.976, DMC–DMC 0.964, EC–EC 0.452
(its ring is stiff). The scale needs no Drude particles, so a fixed-charge package may use it.

## OPLS&Pol values

| Quantity | Value |
|---|---|
| spring | $`k=2K_D`$ = 418 400 kJ mol⁻¹ nm⁻² |
| Drude mass | $`m_D`$ = 0.4 amu |
| Thole parameter | $`a`$ = 2.6 on every polarizable atom |
| Thole cutoff | 1.2 nm |
| Tang–Toennies on Li⁺ cores | $`b`$ = 45 nm⁻¹, $`c`$ = 1.0, $`N`$ = 4 |
| Drude sites | every non-hydrogen atom (hydrogen α lumped into the heavy atom), Li⁺ included (α = 0.019 Å³) |
| ions | ±1 e, no charge scaling |

## Dynamics

**Extended Lagrangian with a dual thermostat.** The Drude particles move as light particles. Two
thermostats act on different coordinates:

- `[thermostat]` acts on the atoms, i.e. on the centre-of-mass motion of every core–Drude pair and
  on the non-polarizable atoms, at $`T`$;
- `[drude]` acts on the relative motion $`\mathbf u_i=\mathbf v_{D,i}-\mathbf v_{c,i}`$ at
  $`T_D\approx1`$ K (OPLS&Pol: cores 200 fs, Drude particles 1 K and 50 fs).

The cold relative motion keeps the Drude particles close to the instantaneous minimum of the
energy, i.e. close to the self-consistent induced dipoles (the adiabatic, Born–Oppenheimer-like
limit), at the cost of one force evaluation per step. With `nose-hoover-chain` this is OpenMM's
`DrudeNoseHooverIntegrator`; with `langevin` the dual Langevin scheme, which the OpenMM bridge
refuses (it runs `nose-hoover-chain`, or NVE without a thermostat). CSVR has no Drude
counterpart and is refused. Self-consistent (massless, SCF) Drude dynamics are not part of spec 0.2
(ADR 0026). Temperatures are defined on
[Pressure and observables](Pressure-and-Observables#observables-with-drude-particles).

**Start state.** Without a checkpoint the Drude particles start **relaxed**: at the minimum of the
potential energy with respect to their positions, all atoms fixed, with their core's velocity. A
start at zero separation is not allowed: the particles then fall into the local field, and the
cold Drude thermostat diverged (the 7036-atom box went to NaN at step 22).

**Hard wall.** `max_distance_nm` optionally reflects a Drude particle that would move farther from
its core. Every reflection is counted (`drude_wall_events` in the thermo table and the checkpoint).
A backend that cannot count wall events refuses the option; a wall that acts silently is not
allowed. The OpenMM bridge cannot count them: it switches OpenMM's silent default wall (0.02 nm)
off and refuses `max_distance_nm`.

**Outputs are cores-only.** Trajectory positions and velocities are those of the cores, and a
trajectory force is the sum of the forces on the core and its Drude particle. The Drude state lives
only in checkpoints and in the extended particle order of the provider contract (atoms in canonical
order, then one Drude particle per polarizable atom).

## Barostats and Drude particles

**Rule (spec 0.2.1, ADR 0028): a barostat never changes a core–Drude vector**
$`\mathbf d_i=\mathbf r_{D,i}-\mathbf r_{c,i}`$. A volume move displaces each Drude particle exactly as
its core.

Why. Let the core have mass $`M_c`$, the Drude particle $`m`$, $`M=M_c+m`$, $`\mu=M_cm/M`$, centre of mass
$`\mathbf R`$, and $`\mathbf F_d=(M_c\mathbf F_D-m\mathbf F_c)/M=-\partial E/\partial\mathbf d`$ at fixed
$`\mathbf R`$. The all-particle pressure tensor splits into atom centres of mass and relative
coordinates:

```math
\sum_k m_k\mathbf v_k\otimes\mathbf v_k+\sum_k\mathbf r_k\otimes\mathbf F_k
=\Big[\sum M\,\mathbf V\otimes\mathbf V+\sum\mathbf R\otimes(\mathbf F_c+\mathbf F_D)\Big]
+\sum\big(\mu\,\mathbf u\otimes\mathbf u+\mathbf d\otimes\mathbf F_d\big).
```

1. The bracket is conjugate to the rule (scale $`\mathbf R`$, keep $`\mathbf d`$); the left side is
   conjugate to scaling every particle (LAMMPS `fix tgnpt/drude`, which made OPLS&Pol's reference
   densities). In a steady state $`\langle\mu u^2\rangle+\langle\mathbf d\cdot\mathbf F_d\rangle`$
   equals a Drude-thermostat friction term, and the difference vanishes identically in the
   adiabatic limit. So **both choices give the same mean pressure** for barostats that use the
   instantaneous kinetic energy. Each part is about $`N_Dk_BT_D/V`$ (6.4 bar on a 7036-atom box).
2. A **Monte Carlo barostat** assumes that every scaled unit is at the barostat's temperature
   (the $`-nk_BT\ln(V'/V)`$ term). If the Drude coordinates at 1 K were scaled, the atoms would sit
   at a mechanical pressure lower than the target by $`N_Dk_B(T-T_D)/V`$: **about 1870 bar** on the
   R0 box at 293 K.

For an ideal gas of $`N`$ polarizable atoms with mean spring energy $`\langle U_s\rangle`$, a Monte Carlo
barostat that scales $`n`$ units gives

```math
\langle V\rangle=\frac{(n+1)k_BT-\tfrac23\langle U_s\rangle}{P},
```

where the spring term enters only if the core–Drude vectors are among the scaled units. This is the
ideal gas $`(N+1)k_BT/P`$ only if the $`n`$ scaled units are the $`N`$ atoms (or if the oscillators
were at $`T`$: $`n=2N`$ and $`\langle U_s\rangle=\tfrac32Nk_BT`$).

Check with OpenMM 8.6.1 (64 polarizable atoms, 300 K, 1000 bar): scaling molecules gives
$`\langle V\rangle/V_\mathrm{ideal}`$ = 1.0007 ± 0.0012; scaling every particle gives
1.9620 ± 0.0021, against 1.9632 predicted. The rule is therefore correct for every barostat type,
and it keeps the Drude particles on the adiabatic surface during a move. A backend whose barostat
would change a core–Drude vector refuses NPT with Drude particles.

## Implementation status

| Part | Status |
|---|---|
| spec 0.2.0/0.2.1 (format, energy, run keys, barostat rule) | approved; tagged `spec-v0.2.0`, `spec-v0.2.1` |
| builder source `opls-pol` (EC, EMC, DMC, Li⁺, PF₆⁻) | tested |
| CPU engine: energies, forces, virial (`ucmd singlepoint --positions`) | validated: finite differences ≤ 2 × 10⁻⁷; against OpenMM on 10 744 particles, energy to 1.1 × 10⁻¹² (2 × 10⁻⁹ with the dispersion correction), forces to 10⁻¹³ |
| GPU dynamics, NVT and NPT, through the OpenMM bridge | experimental; runs in double precision, because mixed precision fails the start check |
| Drude dynamics in the CPU engine | planned |

The parameter stages R0 (OPLS&Pol as published), R1 (recalibrated from our own QM) and R2 (every
parameter from QM) are on [Force-field models](Force-Field-Models#iteration-2-the-polarizable-model).
