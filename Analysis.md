# Analysis (`ucmd-analysis`)

The analysis reads system packages and H5MD trajectories and computes structure, diffusion,
Onsager transport coefficients, conductivity, transference numbers, the thermodynamic factor,
viscosity and spectra, each with an uncertainty. It does not depend on the engine that produced the
trajectory: an OpenMM or GROMACS trajectory converted to the H5MD profile works the same.
Repository: [ucmd-analysis](https://github.com/mines-of-morja/ucmd-analysis). Language: Python
(NumPy, h5py).

The equations are on [Transport theory](Transport-Theory) and
[Structure, thermodynamics and spectra](Structure-Thermodynamics-and-Spectra).

## Commands

| Command | What it gives |
|---|---|
| `ucmd-analyze transport TRAJ.h5 --temperature-K T [--viscosity-mPa-s η] [--nu-e-cm3-per-mol ν_e] [--tdf TDF]` | D of every species (Yeh–Hummer-corrected with η); Onsager L₊₊, L₋₋, L₊₋; κ, κ_NE, ionicity; t₊ in the COM and SOL frames and, with ν_e, in the VOL frame (conventions A and B); κ split into self and distinct parts; with the TDF, the salt diffusion coefficient D± (SOL frame; VOL frame with ν_e) |
| `ucmd-analyze diffusion TRAJ.h5 --temperature-K T [--species A,B] [--viscosity-mPa-s η]` | D of neutral species such as pure solvents |
| `ucmd-analyze onsager-gk TRAJ.h5 --temperature-K T --plateau-ps LO HI --max-lag-ps M` | L_ij, κ, t₊ from velocities (Green–Kubo) next to the Einstein form over the same lags: a check of the analysis |
| `ucmd-analyze stefan-maxwell TRAJ.h5 --temperature-K T [--merge solvent=EC,EMC]` | the Onsager matrix of all species and the Stefan–Maxwell diffusivities Đ_ij with the frictions 1/Đ_ij |
| `ucmd-analyze tdf TRAJ.h5 --k-max-per-nm K [--form matrix]` | thermodynamic factor (Newman) of a 1:1 salt from partial structure factors at small k; refuses blocks shorter than five (default) relaxation times of the slowest mode |
| `ucmd-analyze viscosity THERMO.tsv --temperature-K T` | Green–Kubo shear viscosity from the pressure-tensor columns, with the running integral |
| `ucmd-analyze rdf TRAJ.h5 --a Li:Li --b EC:O:1` | g(r), first peak, coordination number |
| `ucmd-analyze density TRAJ.h5` | density |
| `ucmd-analyze clusters TRAJ.h5` | Li⁺–PF₆⁻ cluster populations (free, pairs, triple ions, …) |
| `ucmd-analyze shell TRAJ.h5 --b EC:O:1 --b EMC:O:1 --b PF6:P` | first-shell composition of Li⁺ |
| `ucmd-analyze residence TRAJ.h5 --b EC:O:1` | intermittent and continuous residence times |
| `ucmd-analyze dielectric TRAJ.h5 --temperature-K 298.15` | static ε from the total dipole of the neutral molecules |
| `ucmd-analyze hvap --liquid L.tsv --molecules N --gas G.tsv --temperature-K T` | ΔH_vap from a liquid and a gas-phase thermo table |
| `ucmd-analyze spectra …`, `ucmd-analyze raman …` | VDOS, IR absorption, Raman (experimental) |

Library functions: `gruber` (the conductivity models of Gruber et al. 2026 fitted to simulated
c, η, ρ, σ, with bootstrap errors) and `point` (one campaign state point in one dictionary).

## Conventions

- **Output is JSON.** Every number carries a block standard error (`--blocks`, default 5); keys name
  their unit (`D_Li_m2_per_s`, `kappa_S_per_m`) and, for t₊, their frame (`t_plus_COM`,
  `t_plus_SOL`, `t_plus_VOL_A`). A `_meta` block records the inputs: temperature, frame interval,
  blocks, fit window and the external values.
- **Atom groups** are `MOLECULE:ELEMENT[:BONDS]`, where `BONDS` counts bond partners; `EC:O:1` is
  the oxygen of EC with one bond partner, the carbonyl oxygen.
- **Contact cutoffs** default to the first minimum of g(r) and are reported.
- **Temperature.** The analysis uses the physical target temperature $`T_0`$, never a shifted
  thermostat target ([Time step and temperature](Time-Step-and-Temperature)).
- **Charges.** Conductivity uses formal charges by default; `--charges scaled` uses the force field's
  (ζ-scaled) charges.
- **Neutral species** are refused by `transport` with a pointer to `diffusion`.
- **External inputs** (η for Yeh–Hummer, ν_e for the VOL frame, a TDF) are recorded in `_meta`; their
  sources are for the caller to record. For t₊ in the VOL frame, the error parts from ν_e and from the
  ion-volume convention are reported separately from the block error.

## Validation of the analysis

- synthetic trajectories with known answers (uncorrelated random walkers: L₊₋ → 0 and κ = κ_NE;
  the FFT MSD against the direct sum, and the ballistic case; prescribed Stefan–Maxwell diffusivities);
- the RDF of an ideal gas is 1, and coordination numbers count the neighbours; units against hand
  calculations;
- Green–Kubo against Einstein for every Onsager coefficient;
- the reference-frame algebra and the published COM → SOL conversion;
- the TDF on a binary Lennard-Jones mixture (Cheng 2022; report in
  `ucmd-analysis/validation/a17-lj/REPORT.md`);
- a κ check of the IR current and the VDOS sum rule.

## Planned

t₊ in per-solvent frames (EC and EMC separately), once production runs resolve them.
