# Units and conventions

Normative source: [`spec/units.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/spec/units.md),
decided in ADR 0001. They hold for every file, protocol and component.

## Unit system

| Quantity | Unit | Suffix in config keys |
|---|---|---|
| length | nm | `_nm` |
| time | ps (time steps in configs may be in fs) | `_ps`, `_fs` |
| mass | g/mol, labelled `amu` | `_amu` |
| energy | kJ/mol | `_kjmol` |
| charge | elementary charge e | `_e` |
| temperature | K | `_K` |
| pressure | bar in files, configs and logs; kJ mol⁻¹ nm⁻³ internally | `_bar` |
| angle | degree in files; radian internally | `_deg`, `_rad` |
| velocity | nm/ps | — |
| force | kJ mol⁻¹ nm⁻¹ | — |
| force constants | kJ mol⁻¹ nm⁻² (bonds), kJ mol⁻¹ rad⁻² (angles) | `_kjmol_nm2`, `_kjmol_rad2` |
| compressibility | bar⁻¹ | `_per_bar` |
| friction, rate | ps⁻¹ | `_per_ps` |
| inverse length | nm⁻¹ | `_per_nm` |
| polarizability volume | nm³ (1 Å³ = 10⁻³ nm³) | `_nm3` |

**Why these units.** Defining the mass unit as g/mol makes the set exactly self-consistent:

```math
1\ \mathrm{g\,mol^{-1}\,nm^2\,ps^{-2}} = 1\ \mathrm{kJ\,mol^{-1}},
```

so $`\mathbf F=m\mathbf a`$ needs no conversion factor. GROMACS and OpenMM, the validation oracle,
use the same set. Ångström appears only in importers and in the GUI display.

**Key-naming rule.** Every numeric key with a unit ends with the unit suffix. Keys without a
suffix are dimensionless: counts, indices, factors, periodicities.

## Constants

Each language derives its constants in **one module** from CODATA 2018; no other code may contain
a rounded literal.

| Symbol | Value | Status |
|---|---|---|
| $`e`$ | 1.602176634 × 10⁻¹⁹ C | exact |
| $`N_A`$ | 6.02214076 × 10²³ mol⁻¹ | exact |
| $`k_B`$ | 1.380649 × 10⁻²³ J K⁻¹ | exact |
| $`h`$ | 6.62607015 × 10⁻³⁴ J s | exact |
| $`\varepsilon_0`$ | 8.8541878128 × 10⁻¹² F m⁻¹ | CODATA 2018 |
| $`E_h`$ (hartree) | 4.3597447222071 × 10⁻¹⁸ J | CODATA 2018 |
| $`a_0`$ (bohr) | 5.29177210903 × 10⁻¹¹ m | CODATA 2018 |

Derived values, for checking implementations:

| Quantity | Value |
|---|---|
| $`k_B N_A`$ | 0.00831446261815324 kJ mol⁻¹ K⁻¹ |
| Coulomb constant $`k_e=e^2N_A/(4\pi\varepsilon_0)`$ | 138.93545764438196 kJ mol⁻¹ nm e⁻² |
| 1 kJ mol⁻¹ nm⁻³ | 16.605390671738466 bar |
| 1 hartree | 2625.4996394798254 kJ/mol |
| 1 bohr | 0.0529177210903 nm |
| atomic unit of time $`\hbar/E_h`$ | 2.4188843265857193 × 10⁻⁵ ps |
| 1 eV | 96.48533212331002 kJ/mol |
| 1 kcal (thermochemical) | 4.184 kJ, exact |
| 1 Å | 0.1 nm, exact |

## Geometry

### Cell

The file stores the cell as a 3×3 matrix whose **rows** are the lattice vectors
$`\mathbf a,\mathbf b,\mathbf c`$ in nm, in reduced lower-triangular form:

```math
\mathbf a=(a_x,0,0),\qquad \mathbf b=(b_x,b_y,0),\qquad \mathbf c=(c_x,c_y,c_z),
```

with $`a_x,b_y,c_z\gt 0`$, $`\lvert b_x\rvert\le a_x/2`$, $`\lvert c_x\rvert\le a_x/2`$,
$`\lvert c_y\rvert\le b_y/2`$. The volume is $`V=a_xb_yc_z`$. The builder reduces general cells to
this form (the GROMACS form), rotating the system if needed.

The theory pages use $`\mathbf h`$, the matrix with the lattice vectors as **columns**
($`\mathbf h=\text{cell}^\top`$), so that Cartesian and fractional coordinates are related by
$`\mathbf r=\mathbf h\,\mathbf s`$. The perpendicular heights are
$`H_a=V/\lvert\mathbf b\times\mathbf c\rvert`$ and cyclically.

### Minimum image

The spec prescribes no algorithm; this is the engine's
([`cell.rs`](https://github.com/mines-of-morja/ucmd-engine/blob/main/crates/ucmd-core/src/cell.rs)).
A separation $`\mathbf d`$ is reduced along $`\mathbf c`$, then $`\mathbf b`$, then $`\mathbf a`$,
skipping non-periodic directions:

```math
\mathbf d\leftarrow\mathbf d-\mathbf c\,\mathrm{round}(d_z/c_z),\quad
\mathbf d\leftarrow\mathbf d-\mathbf b\,\mathrm{round}(d_y/b_y),\quad
\mathbf d\leftarrow\mathbf d-\mathbf a\,\mathrm{round}(d_x/a_x).
```

This gives the true minimum image whenever that image is shorter than $`\tfrac12\min_kH_k`$, the
minimum over the periodic directions. Neighbour-list providers therefore require
$`r_c+r_\mathrm{skin}\le\tfrac12\min_kH_k`$ and refuse the run otherwise.

### Positions

Positions are Cartesian, in nm, in canonical atom order, and **unwrapped**: every molecule is
whole and atoms may lie outside the primary cell. Wrapping happens only inside periodic kernels
and is never written back. Bonded terms therefore need no minimum image, external providers always
see whole molecules, and trajectories need no image flags.

### Angles

The bond angle $`\theta_{ijk}`$ lies in $`[0°,180°]`$. Dihedral and improper angles follow the IUPAC
convention: $`\varphi`$ is the angle between the planes $`(i,j,k)`$ and $`(j,k,l)`$, trans = 180°, range
$`(-180°,180°]`$.

## Mechanics

**Forces:** $`\mathbf F_i=-\partial E/\partial\mathbf r_i`$.

**Virial tensor** (kJ/mol), minus the strain derivative of the energy:

```math
W_{ab}=-\left.\frac{\partial E}{\partial\varepsilon_{ab}}\right\rvert_{\boldsymbol\varepsilon=0},
\qquad r_b\to r_b+\sum_a\varepsilon_{ab}\,r_a ,
```

the row-vector form $`\mathbf r^\top\to\mathbf r^\top(\mathsf 1+\boldsymbol\varepsilon)`$ (ASE's
convention), applied to positions and lattice vectors alike. For an isolated system
$`\mathsf W=\sum_i\mathbf r_i\otimes\mathbf F_i`$. With periodic boundaries the pair form is used,

```math
\mathsf W=\sum_{i\lt j}\mathbf r_{ij}\otimes\mathbf F_{ij},\qquad \mathbf r_{ij}=\mathbf r_i-\mathbf r_j ,
```

with $`\mathbf F_{ij}`$ the force on $`i`$ due to $`j`$. $`\mathsf W`$ is symmetric for rotation-invariant
potentials; only external fields make it asymmetric, and only then does the strain convention
matter. (The column form $`(\mathsf 1+\boldsymbol\varepsilon)\mathbf r`$ gives $`\mathsf W^\top`$; the
provider test kit found this.)

**Pressure tensor and pressure:**

```math
\mathsf P=\frac{1}{V}\Big(\sum_i m_i\,\mathbf v_i\otimes\mathbf v_i+\mathsf W\Big),\qquad p=\tfrac13\mathrm{tr}\,\mathsf P .
```

**Kinetic energy and temperature:**

```math
K=\sum_i\tfrac12 m_i\lvert\mathbf v_i\rvert^2,\qquad T=\frac{2K}{N_\mathrm{dof}\,k_B},\qquad
N_\mathrm{dof}=3N-N_\mathrm{constraints}-N_\mathrm{removed},
```

with $`N_\mathrm{removed}=3`$ if the centre-of-mass momentum is removed, plus 3 if the angular
momentum is removed (non-periodic systems only).

The molecular pressure, the Drude temperatures and the conserved quantity are defined on
[Pressure and observables](Pressure-and-Observables).

## Conversions at importers

- **Harmonic force constants.** The package uses $`\tfrac12k(r-r_0)^2`$. Sources that write
  $`K(r-r_0)^2`$ (LAMMPS, AMBER, many OPLS tables) have $`k=2K`$.
- **Drude springs.** The package uses $`\tfrac12k\lvert\mathbf d\rvert^2`$. OPLS&Pol's
  $`K_D=500`$ kcal mol⁻¹ Å⁻² (written $`K_Dd^2`$) becomes
  $`k=2K_D=1000\times4.184\times100=418\,400`$ kJ mol⁻¹ nm⁻², exactly.
- **Polarizability.** A Drude oscillator of charge $`q_\mathrm{DP}`$ and spring $`k`$ has the
  polarizability volume $`\alpha=k_eq_\mathrm{DP}^2/k`$ (derivation on
  [Drude polarization](Drude-Polarization#the-drude-oscillator)).
- **Wire units.** The i-PI protocol carries atomic units (bohr, hartree); the engine converts at
  the socket ([Force-provider contract](Force-Provider-Contract#the-i-pi-socket-profile)).
