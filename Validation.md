# Validation

Evidence over claims. Physics capabilities are validated against an independent reference: an
analytic result, finite differences, OpenMM on the identical system, or a literature value. (Some, such
as RATTLE and FIRE, are so far covered by tests rather than a validation case; [Engine](Engine) marks
them.) The cases record the numbers, the commands and the versions used in `REPORT.md` files, in
[`ucmd-engine/validation/`](https://github.com/mines-of-morja/ucmd-engine/tree/main/validation) and
the other repositories' `validation/` folders. Tolerances are never loosened, and failing tests are
never skipped, to get a green run.

## Generic checks for every force provider

Every provider, at every rung of the ladder, passes the test kit
([Force-provider contract](Force-Provider-Contract#conformance-tests)): finite-difference forces
(10⁻⁵ relative at the best step), finite-difference strain virial (10⁻⁵), energy terms summing to the
total, momentum conservation, finiteness and determinism. The test kit itself must fail on
deliberately broken providers (sign flip, missing factor 2, off-by-one index). NVE drift must be no
worse than the oracle's.

## The oracle

`tools/oracle/` converts any system package into an OpenMM 8.6 system and computes reference
energies, forces, virials and trajectories (ADR 0005). Oracle v1 was itself validated against
OpenMM's GROMACS reader to 10⁻¹². References are computed once and committed, so the engine's tests
need no OpenMM.

## The ladder

| # | System | What it checks | Reference | Result |
|---|---|---|---|---|
| 1 | 1D/3D harmonic oscillator | velocity Verlet order and shadow energy, reversibility, degrees of freedom | analytic: $`\max\lvert E-E_0\rvert/E_0\approx(\omega\Delta t)^2/4`$ ([exact form](Integrators#operator-splitting-and-velocity-verlet)); halving Δt → ¼ | pass; reversibility to 10⁻¹⁰ |
| 1b | 3-particle harmonic system | the predecessor code's integrator | NumPy transcription of NeNePo `VV_8_12.py`, atomic units, 1000 steps | agrees to 10⁻¹⁰ relative |
| 2 | liquid argon, 864 atoms (Rahman 1964) | LJ, PBC, neighbour list, CSVR, pressure, diffusion, drift | OpenMM, identical set-up; Rahman's D | pass (table below) |
| 3 | NaCl crystal | Ewald, PME, virial | Madelung constant 1.747565 | Ewald: 1.747564594633, 8.9 × 10⁻¹⁶ relative (criterion 10⁻⁸); PME (oracle): within 2 × 10⁻⁶ |
| 4 | water: SPC/Fw (flexible), SPC/E (rigid) | bonded terms, PME, RATTLE, NHC, barostat | SPC/Fw: CPU against GPU (OpenMM), three seeds; Wu 2006 | SPC/Fw: pass, judged against the barostats' pressure definitions ([Time step and temperature](Time-Step-and-Temperature#the-barostat-sees-it-too); E2.7 decision 4); against Wu 2006, structure, dipole, ΔH_vap, ε and D agree, density −0.47 % (unexplained). SPC/E: open |
| 5 | single EC, EMC, PF₆⁻ molecules | each bonded form, exclusions, 1-4 scaling | OpenMM, per term | 10⁻⁸ relative per term |
| 6 | 1 M LiPF₆ in EC:EMC 3:7, 7036 atoms | full electrolyte, PME, threads, restart | OpenMM with matched PME | energies to 1.6 × 10⁻¹³ (table below) |
| 7 | argon via ASE Lennard-Jones over the socket | external transport, units on the wire | in-process LJ | forces to 4 × 10⁻¹³; trajectories agree |
| 8 | argon NPT | C-rescale barostat | OpenMM Monte Carlo barostat | −0.15 % (1.0 combined SE) |
| 9 | GPU backend | OpenMM model identity, precision tiers | CPU reference | double passes; mixed admitted statistically |
| 10 | Drude model | spring, Thole, Tang–Toennies, species scale | finite differences; OpenMM `DrudeForce` | 1.1 × 10⁻¹² (energy; 2 × 10⁻⁹ with the dispersion correction), 10⁻¹³ (forces) |
| 11 | Ag₄ thesis trajectory | QC adapters, provider state | thesis runs | planned (E3.9) |

## Liquid argon

Rahman 1964 state point: 864 atoms, 94.4 K, 1.374 g cm⁻³, σ = 0.34 nm, ε/k_B = 120 K. CSVR
equilibration, then 100 ps NVE from the same state in both codes.

| Quantity | ucmd | OpenMM 8.6.1 |
|---|---|---|
| ⟨U⟩ (kJ/mol) | −4279.26 ± 0.62 | −4279.97 ± 0.83 |
| ⟨T⟩ (K) | 94.33 ± 0.06 | 94.46 ± 0.08 |
| ⟨P⟩ (bar, no tail) | 335.0 ± 2.4 | 338.1 ± 2.6 |
| D (10⁻⁵ cm²/s) | 2.342 | 2.566 (Rahman 1964: 2.43) |
| energy drift (kT/ns/DOF) | −9.8 × 10⁻⁵ | −1.4 × 10⁻⁴ |

The two radial distribution functions overlap; the largest difference, 0.053, is statistical noise.

![g(r) of liquid argon from ucmd and OpenMM](https://raw.githubusercontent.com/mines-of-morja/UnitcellMD/main/docs/img/argon-gr.png)

## The electrolyte box (milestone M2a)

A builder-made 1 M LiPF₆ in EC:EMC 3:7 package (47 Li⁺, 47 PF₆⁻, 168 EC, 332 EMC; 7036 atoms) is
minimized and runs NVT with PME and Nosé–Hoover chains. Reference: OpenMM 8.6.1, Reference platform,
double precision; PME α = 2.349531 nm⁻¹, grid 70³, order 5, cutoff 1.4 nm.

| Check | Result |
|---|---|
| single point of the packed box, every energy term | ≤ 1.6 × 10⁻¹³ relative |
| forces, packed box (max \|F\| = 18 838 kJ mol⁻¹ nm⁻¹) | rms error 1.8 × 10⁻¹⁵ of rms \|F\| |
| forces, minimized box | rms error 9.7 × 10⁻¹⁴ of rms \|F\| |
| virial pressure against OpenMM's energy derivative under box scaling | 4464.440 vs 4464.434 bar (10⁻⁶) |
| FIRE minimization | 618 steps, max \|F\| 18 838 → 99.9 kJ mol⁻¹ nm⁻¹ |
| restart in the middle of a run | bitwise identical |
| 1, 4 and 16 threads | bitwise identical |

## GPU backend

| Precision (OpenCL, Radeon VII) | energy (relative) | forces (max relative) | speed |
|---|---|---|---|
| double | 1.3 × 10⁻⁸ | 8.7 × 10⁻⁸ | 34 ns/day |
| mixed | 1.3 × 10⁻⁷ | 5.5 × 10⁻⁵ (thermal configuration) | 77 ns/day |
| CPU reference, 16 threads | — | — | ≈ 1 ns/day |

Double passes the start check of ADR 0010. Mixed precision fails the 10⁻⁵ force tolerance, so ADR
0012 gives it a force tolerance of 2 × 10⁻⁴ at start and admits it through a statistical comparison
with double (NPT averages, RDF peak, drift).
The GPU pressure tensor agrees with the engine within 1 bar per component in double precision
(≤ 0.25 bar with Drude particles). An independent run of neat EMC in plain OpenMM, outside the bridge,
gives the same self-diffusion as the engine: $`D_\mathrm{OpenMM}/D_\mathrm{ucmd}`$ = 1.018 ± 0.014.

## Drude polarization

| Test | Result | Criterion |
|---|---|---|
| package without Drude particles, against a fingerprint recorded before the change | bit-identical, 1 and 7 threads | bit-identical |
| finite differences: spring / Thole / Tang–Toennies / whole model with PME | forces 1.3 × 10⁻¹³ / 1.7 × 10⁻⁷ / 2.3 × 10⁻⁹ / 2.1 × 10⁻⁸ | 10⁻⁶ |
| two-particle closed forms (Thole, Tang–Toennies) | pass | 10⁻¹³ |
| energy independent of the Ewald α | pass | 10⁻⁹ |
| against OpenMM, 1 M box with test charges and $`K_\mathrm{LJ}`$, 10 744 particles | energy 1.1 × 10⁻¹² (2 × 10⁻⁹ with dispersion correction), forces 10⁻¹³ | — |
| barostat rule, ideal polarizable gas | $`\langle V\rangle/V_\mathrm{ideal}`$ = 1.0007 ± 0.0012 | 1 |

## The theory document checked against the binary

The equations of the engine's
[theory document](https://github.com/mines-of-morja/ucmd-engine/blob/main/docs/theory.md) were
implemented independently and compared with `ucmd` (`validation/theory/`). They reproduce its single
points to round-off, and its short trajectories and minimization to the printed precision.

## Reproducibility

A golden-hash test runs a fixed simulation and compares the SHA-256 of the final state with a
committed value, in CI on GitHub's machines and locally. A second computer on the same network,
running the same study through the queue, produced a byte-identical thermo table
([Reproducibility](Reproducibility)).

## What validation does not cover yet

- Ensemble agreement of the electrolyte (density, RDFs, diffusion) between engine and OpenMM on the
  full ladder (E2.9) is partly done; reports are added per rung.
- The thesis regression (Ag₄ with quantum-chemistry forces) needs the cluster.
- The TDF has passed a Lennard-Jones target but no electrolyte target.
- Drude dynamics run only on the GPU and are experimental.
