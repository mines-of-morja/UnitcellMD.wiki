# Science programme

UnitcellMD is built to answer a scientific question: can a molecular model predict what an
electrochemist will measure for a battery electrolyte (density, viscosity, conductivity,
transference number, thermodynamic factor, diffusion) before the experiment is done, and say why?
This page describes the targets, the protocol, how results are judged, and where the models stand
(as of 2026-12-23). Live results are in
[`docs/STATUS.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/docs/STATUS.md).

## Step 1: reproduce a published benchmark

**Lehnert et al., *J. Electrochem. Soc.* 172, 050523 (2025)** (open access) simulated LiPF₆ in
EC:EMC (3:7 w:w) with a non-polarizable OPLS force field and computed κ and t₊ from Onsager
coefficients, validated against electrophoretic NMR. Their MD protocol, from the supplementary
information:

| Item | Setting |
|---|---|
| engine | LAMMPS (set-up adapted from Ringsby et al. 2021) |
| force field | OPLS; solvent parameters from Schrödinger Maestro 2021-1 (commercial); Li⁺ Jensen & Jorgensen 2006; PF₆⁻ CL&P |
| ion charge scaling | ζ = 0.75 for EC:EMC, fitted to experimental κ at 1 M averaged over −20…20 °C, then used for all c and T |
| nonbonded | LJ 12-6 and real-space Coulomb with a 1.4 nm cutoff; geometric mixing; PPPM, accuracy 10⁻⁵ |
| preparation | Packmol; minimization; velocities at 25 °C |
| equilibration | 3 ns NPT at 1 atm and 25 °C; 3 ns cooling to the target T; 3.5 ns more; volume averaged over the last 0.5 ns |
| production | NVT at that volume for 50–170 ns; the last 40–160 ns evaluated |
| thermostat, barostat | Nosé–Hoover, damping 100 fs and 1000 fs |
| integrator | velocity Verlet, 1 fs |
| statistics | three independent simulations per state point |
| Onsager analysis | Fong et al.'s MSD code; Fickian regime by $`\beta(t)=d\ln\mathrm{MSD}/d\ln t\approx1`$ |

Particle numbers (500 solvent molecules; doubled at 0.1 M):

| c (M) | Li⁺ | PF₆⁻ | EC | EMC | atoms |
|---|---|---|---|---|---|
| 0.1 | 9 | 9 | 336 | 664 | 13 392 |
| 0.5 | 23 | 23 | 168 | 332 | 6 844 |
| **1.0** | **47** | **47** | **168** | **332** | **7 036** |
| 1.5 | 74 | 74 | 168 | 332 | 7 252 |
| 2.0 | 103 | 103 | 168 | 332 | 7 484 |
| 2.5 | 134 | 134 | 168 | 332 | 7 732 |
| 3.0 | 168 | 168 | 168 | 332 | 8 004 |

UnitcellMD reproduces this set-up with open parameters
([Force-field models](Force-Field-Models#m0-the-working-horse-adr-0009)) and the same protocol,
except for the thermostat set-up at 1 fs that ADR 0020 changes
([Time step and temperature](Time-Step-and-Temperature#protocols-adr-0020)). The
transport study follows Landesfeind & Gasteiger 2019: one state point end to end first (1 M, 20 °C),
then a grid subset (0.5, 1, 2 M at −10, 20, 50 °C), then the full grid (0.1–3 M, −10…50 °C) as compute
allows. One state point costs up to 3 × 170 ns at 1 fs, about 5 × 10⁸ steps of a 7000-atom box with
PME, which is why production runs on the GPU.

## Step 2: a polarizable model for the measurable set

The fixed-charge models get the density right but miss the dynamics. The author's direction
(2026-12-09): add polarizability to the force field, recalibrate, and re-run the dynamics until the
model reproduces the measurable quantities: transport parameters, density, thermodynamic factor,
conductivity, viscosity and their temperature dependence. The model, its three parameter stages and
the target bands T1–T8 are on [Force-field models](Force-Field-Models#iteration-2-the-polarizable-model);
the physics is on [Drude polarization](Drude-Polarization).

## Step 3: prediction of an unseen electrolyte

**Gruber et al., *J. Electrochem. Soc.* 173, 120518 (2026)** measured LiPF₆ in EC:DMC:EMC
(30:35:35 vol %) with 1.5 wt % VC over 0.25–3.00 mol/L: density and viscosity on a 10 × 17 grid
(−20 to 60 °C), conductivity on a 10 × 11 grid (−20 to 45 °C). The *Gruber campaign* (−20 to 45 °C)
asks what the polarizable model,
built from QM with nothing fitted to this electrolyte, predicts for

| Quantity | Measured for this electrolyte? |
|---|---|
| ρ(c, T), η(c, T), σ(c, T) | yes |
| equation of state P(ρ, T), κ_T, α_P | ρ(T) at 1 atm only |
| t₊, TDF, D±, self-diffusion coefficients | no (gaps; proxies only) |
| Stefan–Maxwell Đ_ij | no measurement exists |
| ion-pair fraction and its T dependence | only as Gruber's fitted association constant |

The fixed-charge M1 model runs beside it as the control (set A1: 1 M at −20, −5, 10, 25 and 45 °C,
three packings, 3 ns NPT, 30 ns NVT and 6 × 1–2 ns Green–Kubo runs per point). Of the polarizable
campaign, only the anchor point (R1, 1 M, 25 °C) is committed; the rest is decided step by step
after its report. Gruber's two empirical
conductivity models are targets to compare with, not things to fit
([Structure, thermodynamics and spectra](Structure-Thermodynamics-and-Spectra#thermodynamic-quantities)).

## How results are judged

- **Experiment is the test, never the fit target** (ADR 0027). Transport quantities are never
  fitted. The one exception allowed is a declared calibration to neat-solvent ρ and ΔH_vap after
  a miss of R1 ([Force-field models](Force-Field-Models#ab-initio-first-adr-0027)).
- **Criteria are fixed before the runs.** Studies commit their plan, predictions and pass rules
  before the results are read, and say so. A contested choice is decided by a *trial*: both options
  run, and a test fixed in advance decides.
- **Every number has an error bar and a frame.** A t₊ is never quoted without its reference frame,
  a temperature never without the kinetic energy it refers to.
- **Every literature number gets a ledger entry** with its source and the version read; every
  entry is checked against the version of record before submission.
- **Systematic bands are stated**, for example the 1 fs time-step band and the thermostat offset
  ([Time step and temperature](Time-Step-and-Temperature)).
- **Comparisons with Lehnert's model numbers are "agreement", not validation**: their MD carries
  its own errors.

## Where the models stand

### The fixed-charge model M1

The dynamics run and the density is right, but the liquid is too slow, and it is too slow already
without salt.

| System (M1) | Quantity | M1 | measured | M1 / measured |
|---|---|---|---|---|
| Gruber electrolyte, 1 M, 25 °C | ρ (g cm⁻³) | 1.2304 | 1.2292 | 1.001 |
| | η (mPa s) | 7.2 ± 1.4 | 2.83 | **2.5** |
| | σ (mS cm⁻¹) | 5.45 ± 0.71 | 11.09 | **0.49** |
| Gruber electrolyte, 1 M, 0 °C | η (mPa s) | 22.1 ± 3.3 | 5.31 | **4.2** |
| | σ (mS cm⁻¹) | 1.74 ± 0.30 | 6.51 | **0.27** |
| neat EMC, 25 °C | ΔH_vap (kJ mol⁻¹) | 54.56 ± 0.05 | 40.5 ± 1.0 | **1.35** |
| | η (mPa s) | 1.80 ± 0.13 | 0.65 | **2.8** |
| neat DMC, 25 °C | ΔH_vap (kJ mol⁻¹) | 50.23 ± 0.03 | 38.02 ± 0.19 | **≥ 1.32** |

For the benchmark electrolyte (1 M LiPF₆ in EC:EMC 3:7, 20 °C) the picture is the same: η ×4.2,
κ about 41 % of experiment even with Lehnert's ζ = 0.75, density within +0.2 % (M0) to +1.1 % (M1)
of the Landesfeind fit. The Li⁺ first shell of M1 holds about 1 EC carbonyl oxygen, against an upper
bound of 2.2 ± 0.1 from dielectric spectroscopy.

### Diagnosis so far

- **The engine is not the cause.** Neat EMC run again in plain OpenMM with the same model gives
  $`D_\mathrm{OpenMM}/D_\mathrm{ucmd}`$ = 1.018 ± 0.014. The check resolves about 3 % and covers
  neat EMC with a Nosé–Hoover chain; ions, the barostat and the Green–Kubo pressure tensor are not
  part of it.
- **The error sits in the linear carbonates,** in the combination of Lennard-Jones and charges.
  72 % of EMC's cohesion is LJ; in the 1 M scan the Nernst–Einstein conductivity
  $`\kappa_\mathrm{NE}`$ scales as $`\epsilon_\mathrm{EMC}^{-4.0\pm0.6}`$, with
  $`\epsilon_\mathrm{EMC}`$ EMC's LJ well depth. Other published charges at the same LJ raise the
  diffusion of EMC and DMC substantially.
- **Pair energies against QM.** Over 12 EMC–EMC contact pairs taken from M1's liquid,
  $`\sum E_\mathrm{M1}/\sum E_\mathrm{SAPT2+/aDZ}`$ = 1.154 ± 0.052: M1 overbinds the pairs by
  7–15 % (SAPT2+/aDZ itself underbinds by up to about 8 %), against 31–35 % in ΔH_vap. The DMC–DMC
  and EC–EC pairs (set B, 12 pairs each, EC as the control) agree within the band fixed before the
  run: 1.188 ± 0.099 (DMC) and 0.803 ± 0.120 (M1's Caleman EC). Pair energies therefore do not
  explain the excess cohesion; many-body effects and the liquid's structure are the next suspects.
- **Torsions.** M1 misses the QM conformer energy gaps of EMC and DMC by 6–16 kJ/mol, mostly in the
  C–O–C–O term; probably not the cause of the over-cohesion.
- **Not the cause:** the ion charges (neat EMC, without ions, is already wrong), though they are a
  strong lever on κ ($`\kappa_\mathrm{NE}\propto\zeta^{-3.6\pm0.5}`$). Ion pairing (M1's association
  constant is 4–7 times Gruber's fitted one) has not been varied.

### Next

1. Many-body effects and structure, now that the pair energies are ruled out as the explanation;
   R1 on neat EMC and DMC is part of that test.
2. The polarizable model: R0 (OPLS&Pol as published) through its reproduction gate, then R1
   (charges, polarizabilities and Li⁺ pair terms from our QM), run on neat EMC and DMC before the
   electrolyte.
3. The Gruber campaign with R1, starting with its anchor point, M1 as the control.

These steps are decided one at a time, with criteria written down first. Nothing in this list fixes
a parameter.
