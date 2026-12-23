# Force-field models

This page describes where the parameters of the simulated models come from, which models exist,
and the strategy that decides what comes next. The functional forms are on
[Potential-energy model](Potential-Energy-Model) and [Drude polarization](Drude-Polarization).

## Principles

- **Every parameter cites a source. None is invented.** The author approves every source; gaps are
  never filled by guessing. Rahman's argon and SPC/Fw water are pre-approved for test fixtures.
- **Parameters come from pluggable sources** (ADR 0008). A *parameter source* in the builder turns
  a molecule graph (canonical atom order, formal charge, optional coordinates) into explicit
  parameters in spec units, the conventions (combination rule, 1-4 scales) and citations. Sources
  register through the Python entry-point group `ucmd_builder.forcefield_sources`; a new generator
  is an installable plug-in, not a change to the builder.
- **Transforms are separate, recorded steps.** The ion charge scaling ζ, for example, is applied
  after parameterization and written into the package's provenance. No source applies a transform
  silently.
- **One convention set per package.** The builder refuses to mix sources whose combination rules
  or 1-4 scales differ.
- **Physics the spec cannot express goes through the force pipe** (an external provider) until a
  spec extension exists. ADR 0008 names Drude polarization as such a case; in the event it was
  prototyped in standalone OpenMM scripts (`tools/ffcheck`, `tools/abinitio`) and then written into
  spec 0.2.0.

Built-in sources: `library` (curated, cited data sets matched by graph isomorphism),
`gromacs-top` (GROMACS `.top`/`.itp` import, e.g. from LigParGen, ATB, ACPYPE, OpenFF Interchange,
CHARMM-GUI), `opls-pol` (OPLS&Pol as published, with Drude sites) and `qm-pol` (QM-derived
polarizable parameters, in progress).

## The benchmark's model and why it could not be copied

Lehnert et al. 2025 used OPLS with solvent parameters and partial charges from Schrödinger Maestro
2021-1, Li⁺ from Jensen & Jorgensen 2006, PF₆⁻ from CL&P, ion charges scaled by ζ = 0.75, a 1.4 nm
cutoff with geometric mixing and PPPM. The Maestro parameters are commercial, so the project uses
an open OPLS-AA parameterization of the same family and confines the deviation to the solvent
parameters.

## M0: the working horse (ADR 0009)

The library set `opls-aa-carbonates` uses OPLS-AA conventions throughout: geometric combination
rule, 1-4 scales 0.5/0.5, harmonic bonds and angles in the ½k form, Ryckaert–Bellemans or periodic
dihedrals, LJ tail correction on.

| Species | Parameters | Source |
|---|---|---|
| EC, EMC (and DMC, PC, MP, FEC, VC) | OPLS-AA types, LJ, bonded terms; 1.14·CM1A-LBCC charges | LigParGen 3.0.1 (BOSS 5.1), run from the SMILES with net charge 0. Dodda et al. 2017 (*Nucleic Acids Res.*; *J. Phys. Chem. B*); Jorgensen & Tirado-Rives 2005 |
| Li⁺ | σ = 0.287 nm, ε = 0.002092 kJ/mol, q = +1, m = 6.941 | Jensen & Jorgensen, *J. Chem. Theory Comput.* 2, 1499 (2006), as in Lehnert |
| PF₆⁻ | P: q +1.34, σ 0.374 nm, ε 0.8368 kJ/mol; F: q −0.39, σ 0.312 nm, ε 0.2552 kJ/mol; P–F 0.1606 nm; F–P–F 90° (12 cis angles, the trans angles removed as CL&P's `fftool` does) | CL&P database (Canongia Lopes & Pádua 2004; MIT licence), citing Kaminski & Jorgensen 1999 |
| ζ | 0.75 for Li⁺ and PF₆⁻ in EC:EMC | Lehnert 2025 SI Table S3, a recorded transform |

Details that matter in practice: LigParGen numbers its types per molecule, so the builder prefixes
every type with its molecule-type name (`EC.opls_800`); charges of symmetry-equivalent atoms differ
in the sixth decimal, so the template check uses 10⁻⁴ e for charges; no third-party file is
committed, the values are transcribed with their citations.

## M1: the fixed-charge control (ADR 0014)

M0 has Li⁺ binding EC no more strongly than the linear carbonates in the gas phase, while MP2/aug-cc-pVTZ
says EC binds 6.24 kcal/mol more strongly than EMC. Trial T2 (1 M, 3 seeds per model, a rule fixed
before the runs) counted EC carbonyl oxygens within 0.28 nm of Li⁺: M0 0.44 ± 0.01, M1 0.97 ± 0.01,
against an upper bound of 2.2 ± 0.1 from dielectric spectroscopy. **M1** therefore takes EC from the
OPLS-AA atom types of Caleman et al., *J. Chem. Theory Comput.* 8, 61 (2012); every other solvent
stays LigParGen. Costs: ΔH_vap of neat EC +5.6 % (M0: +1.7 %), the 1 M density +1.1 % against the
Landesfeind fit (M0: +0.2 %); κ unchanged within the precision.

M1 is now **frozen as the control arm**: every new model is compared with it on identical systems,
so that the effect of a change is measured, not assumed. One caveat: the polarizable stages R0 and R1
build EC on the LigParGen bonded terms and LJ, M1 on Caleman's, so for EC the difference is not
polarization alone, and every comparison table says so.

## Pair overrides (ADR 0015)

Spec 0.1.2 lets a package give its own σ and ε for single pairs of atom types (CHARMM's `NBFIX`).
An override applies to every LJ pair of those types, 1-4 pairs included, and to the tail
correction. NBFIX-type ion corrections thus become ordinary packages that run in the CPU engine
and the GPU bridge alike. The builder applies an override as a recorded transform with a mandatory
citation.

## Ion charge scaling (ζ)

A fixed-charge model has no electronic polarization. In a medium of electronic permittivity
$`\varepsilon_\mathrm{el}`$, the electronic continuum correction (ECC; Leontyev & Stuchebrukhov 2011,
Kirby & Jungwirth 2019) screens ionic charges by

```math
\zeta=\frac{1}{\sqrt{\varepsilon_\mathrm{el}}}=\frac1n ,
```

with $`n`$ the optical refractive index of the solvent. Lehnert's ζ = 0.75 was instead **fitted** to
experimental conductivity at 1 M (−20 to 20 °C). Fitting ζ to transport would make the conductivity
a calibration rather than a prediction, so the project fixed how ζ is *derived*:

**ADR 0024 (refractive index).** $`n_D`$ at 589 nm of the liquid solvents comes from the literature
ledger. Mixtures follow the volume-fraction Lorentz–Lorenz rule (linear $`n^2`$ as a check):

```math
\frac{n^2-1}{n^2+2}=\sum_s\phi_s\,\frac{n_s^2-1}{n_s^2+2}.
```

A supercooled solvent (EC below 36 °C) is extrapolated from a liquid value with a named slope.
Result: $`\zeta_\mathrm{ECC}`$ = 0.721 at 25 °C for EC:EMC 3:7 (w:w) and EC:DMC:EMC 30:35:35 (vol %).
The ADR fixes the method, not the ζ of any run. No run is planned with 0.721: the ζ_ECC trial (M3)
was dropped in favour of the polarizable model, and M1 keeps 0.75 as the control.

**ADR 0025 (QM).** The same formula with $`n`$ from QM molecular polarizabilities $`\alpha_s`$
(M06-2X/aug-cc-pVTZ, finite field, static, mean over 10 liquid snapshots) and the Lorentz–Lorenz
local field,

```math
\frac{n^2-1}{n^2+2}=\frac{4\pi}{3}\sum_sN_s\,\alpha_s ,
```

with $`N_s`$ the number densities (ledger densities of the pure solvents). It is a **reported number
only** (accepted 2026-12-22 under the author's delegation): it sets no charge in any run, and ζ is
never moved toward κ whatever the difference.

The polarizable model drops ζ: ions carry ±1 e and polarization is explicit. If κ came out right
only with a scaled charge, the polarizable iteration would have failed at that point, and that would
be reported.

## Ab initio first (ADR 0027)

Since 2026-12-19 the project's rule is: **the predictive model takes no experimental number in any
parameter.** Every parameter cites a QM calculation (method, basis, code and version). Experiment
(ρ, ΔH_vap, $`n_D`$, η, κ, D±, t₊, TDF, Raman band ratios) is **held-out validation**, with pass bands
fixed before the runs.

- **One exception:** a declared method calibration, fixed in advance, on disjoint systems, with the
  uncalibrated result beside it. It is limited to neat-solvent ρ and ΔH_vap, and only after a miss
  of R1; never electrolyte κ, η or t₊.
- **Allowed inputs that are not our QM:** physical constants, the state point (including a
  composition fixed from a measured density), the QM method, and functional forms with their
  published form constants adopted unchanged (Drude spring, Thole a, Tang–Toennies b and c, the
  constants c₀ and c₁ of the $`K_\mathrm{LJ}`$ formula, OPLS&Pol SI Eq. 14, Drude mass).
- **One QM level per quantity,** named and fixed in advance; Psi4 is pinned at 1.9.1 in Docker.
- **The label "ab initio"** is reserved for a model whose every parameter is QM (stage R2). Stage R1
  is "QM-recalibrated, mixed origin".

What enters the baseline from outside today, and its QM replacement:

| Input today | Origin | QM replacement |
|---|---|---|
| solvent LJ and bonded terms | OPLS-AA via LigParGen (historically fitted to liquid ρ and ΔH_vap) | LJ/dispersion from QM dimer scans (stage R2; the hardest part) |
| solvent charges | 1.14·CM1A-LBCC, semi-empirical | RESP fit to the QM electrostatic potential |
| ζ = 0.75 | fitted to κ by Lehnert | none: ions at ±1 with Drude polarization |
| Li⁺ LJ | Jensen–Jorgensen (fitted to ion data) | Li⁺–solvent and Li⁺–PF₆⁻ pair terms fitted to QM binding curves |
| PF₆⁻ | CL&P | charges and LJ from the same QM route |

## Iteration 2: the polarizable model

The fixed-charge models miss viscosity, conductivity and, for EMC, density and ΔH_vap together: no
single LJ scaling meets both ρ and ΔH_vap (the refit SC-7 left the map). That is the typical
signature of missing polarization. The plan (approved 2026-12-09) adds Drude polarization in the
OPLS&Pol form, with ions at ±1, and recalibrates in three stages, each a builder source:

| Stage | What | Where the numbers come from |
|---|---|---|
| **R0** published | OPLS&Pol as printed | Wang & Wu 2026: q′, α and $`K_\mathrm{LJ}`$ from SI Tables 7–10, LJ from SI Fig. 2 (transcribed and checked; Li⁺ LJ after Dang; for EC, EMC, DMC and PF₆⁻ equal to our base set's LJ); bonded terms of our base set `opls-aa-carbonates` (PF₆⁻ from CL&P). Gate: reproduce their neat densities and diffusion coefficients |
| **R1** recalibrated | the same workflow from our own QM | Psi4: RESP charges, atomic α, $`K_\mathrm{LJ}`$ from their Eq. 14 with our descriptors, Li⁺–X pair terms fitted to our Li⁺ binding curves; VC and PC added |
| **R2** QM-derived | dispersion and repulsion from SAPT components | about a CPU-year at the passing QM level; the destination |

State on 2026-12-22: R0 is built and its neat-liquid runs (C0) are queued behind their gate jobs. R1's
QM is almost complete; its parameter file and the author's review are still missing. R2 is a design.

**QM levels in use** (`tools/qm`, `tools/ffcheck`): Li⁺ binding energies at DF-MP2/aug-cc-pVTZ, which
reproduce Olguin et al.'s MP2/aug-cc-pVTZ values to 0.35 kcal/mol (EC) and lie within 0.6 kcal/mol
of their G4 values; the Li⁺ binding curves for R1 at MP2/CBS with the Li⁺ core correlated, plus a
CCSD(T)/aug-cc-pVDZ correction at three points (`li_scan.py`; level `cbs-cv` at the minimum);
dimer interaction energies by SAPT (SAPT2+(3)δMP2/aug-cc-pVTZ is the level that
passed the accuracy gate, hours per dimer point; SAPT2+/aug-cc-pVDZ for screening);
polarizabilities at M06-2X/aug-cc-pVTZ by finite field.

**The measurable set** against which the model is judged (bands confirmed by the author on 2026-12-09,
before any production run; for T4 and T5 the reference values themselves spread by about the band
width):

| # | Quantity | Reference | Band |
|---|---|---|---|
| T1 | density ρ | Landesfeind 2019 fit | ±1 % |
| T2 | viscosity η | Logan 2018 (Landesfeind 2019 measured none) | ±20 % |
| T3 | conductivity κ (full Onsager, ions at ±1) | Landesfeind 2019 Eq. 15 | ±15 % |
| T4 | transference number t₊ (solvent frame) | Landesfeind 2019, measured 0.16 at 1 M, 20 °C | ±0.1 |
| T5 | thermodynamic factor | Landesfeind 2019 Eq. 21 | ±25 % |
| T6 | self-diffusion D₊, D₋, solvents | literature ledger, neat EC and DMC only; no D₊, D₋ for this electrolyte yet | ±20 % |
| T7 | neat solvents: ρ(T), ΔH_vap, η | literature ledger | ρ ±1 %, ΔH_vap ±1 kJ/mol, η ±20 % |
| T8 | static dielectric constant of the neat solvents | literature ledger | ±15 % |

Order: neat solvents first, then 1 M at 20 °C, then t₊, then concentration and temperature, then the
TDF. Each step only after the previous one is reported. Since 2026-12-21 every variant also passes
cheap gates first: molecules and pairs against QM, then neat ρ and ΔH_vap, then neat η, and only then
an electrolyte point ([`forcefield-iteration.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/docs/design/forcefield-iteration.md) §4).

## What QM can and cannot check

| Parameters | From QM? | In R1 |
|---|---|---|
| solvent charges | yes | new, from QM |
| polarizabilities | the molecular total yes; the split over atoms depends on the scheme | new, from QM |
| Li⁺–O(carbonyl), Li⁺–F pair terms | yes (curves complete for EC, DMC, EMC, VC, PF₆⁻) | fitted to QM |
| PF₆⁻ charges | yes | new, from QM |
| torsions, 1-4 terms | yes, but only conformer minima exist so far | unchanged from M1 (and they miss the QM conformer gaps by 6–16 kJ/mol) |
| bonds, angles | yes | unchanged from M1 |
| solvent–solvent LJ | partly: pair energies omit many-body effects, and 12-6 is a coarse form | almost unchanged (EMC × 0.976, DMC × 0.964) |
| PF₆⁻ LJ | partly | almost unchanged |

Only the last two may ever need experiment. For the solvent LJ the declared-calibration rule above
applies; the PF₆⁻ LJ is not covered by it (it names neat solvents only) and would need a new
decision.
**Viscosity, conductivity and t₊ are never fitted.** They are the test; fitting them would stop a
match from showing that the model is right. The current diagnosis of the fixed-charge model is on
[Science programme](Science-Programme#where-the-models-stand).

## Other systems

| System | Source | Use |
|---|---|---|
| argon | Rahman 1964: σ = 0.34 nm, ε/k_B = 120 K | engine validation |
| SPC/Fw water (flexible) | Wu, Tepper, Voth 2006 | fixture, water validation |
| SPC/E water (rigid) with Joung–Cheatham NaCl | Berendsen et al. 1987; Joung & Cheatham | constraint tests, TDF target |
