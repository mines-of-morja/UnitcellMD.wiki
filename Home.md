# UnitcellMD

**UnitcellMD** is a modular molecular-dynamics (MD) ecosystem for large periodic systems of
10³–10⁵ atoms. Its first scientific target is the liquid electrolyte of lithium-ion batteries, for
example 1 M LiPF₆ in a mixture of ethylene carbonate (EC) and ethyl methyl carbonate (EMC). The
workflow is: build the simulation box, run classical MD, and compute the transport properties that
electrochemists measure. These are conductivity, transference numbers, Onsager coefficients, salt
diffusion and viscosity, each reported with an uncertainty.

> **The one rule.** The engine owns the dynamics, force providers own the physics, the builder
> owns the initial system, and the analysis owns the interpretation. Nothing crosses these lines
> except through the formats and protocols defined in the [specification](Specification).

## AI statement

**The code of UnitcellMD is fully AI-generated.** The results are reviewed by AI and by humans.
This wiki was also written by AI, from the repositories.

## What makes it different

- **Forces from anywhere.** The integrator never knows where the forces come from. It could be
  the built-in classical force field, a machine-learned potential, a quantum-chemistry program or
  OpenMM on a GPU. Changing the force source means editing one table in `run.toml`
  ([Force-provider contract](Force-Provider-Contract)).
- **Thermostats, barostats and constraints are operators.** Each one is composed with velocity
  Verlet by operator splitting, never written into it ([Integrators](Integrators)).
- **Reproducible to the bit.** Every random number comes from a seeded, checkpointed generator.
  The CPU engine gives bit-identical trajectories on any machine, for any thread count and across
  restarts ([Reproducibility](Reproducibility)).
- **Errors propagate.** A failed force evaluation is never replaced by zero or by an old value.
  The engine writes an emergency checkpoint and stops.
- **Every number carries its provenance and its error bar.** Outputs record the tool versions,
  git hashes, the resolved configuration and the hash of the system. Analysis results carry block
  standard errors.
- **Prediction, not fitting.** The long-term goal is a model whose parameters all come from
  quantum chemistry. Experiment is used only as a held-out test
  ([Force-field models](Force-Field-Models), ADR 0027).

## The components

| Repository | Language | Role | Wiki page |
|---|---|---|---|
| [UnitcellMD](https://github.com/mines-of-morja/UnitcellMD) | docs, JSON Schema, Python tools | plan, shared specification, fixtures, validator, OpenMM oracle, study driver, job queue, QM tools | [Architecture](Architecture) |
| [ucmd-engine](https://github.com/mines-of-morja/ucmd-engine) | Rust (+ Python bridge) | the MD engine `ucmd`: integrators, thermostats, barostat, constraints, force providers, I/O, checkpoints; OpenMM GPU backend | [Engine](Engine) |
| [ucmd-builder](https://github.com/mines-of-morja/ucmd-builder) | Python (PySide6 GUI) | system preparation: molecules, composition, packing, force-field sources, GUI | [Builder](Builder) |
| [ucmd-analysis](https://github.com/mines-of-morja/ucmd-analysis) | Python | structure, diffusion, Onsager coefficients, conductivity, t₊, thermodynamic factor, viscosity, spectra | [Analysis](Analysis) |
| [ucmd-ff](https://github.com/mines-of-morja/ucmd-ff) | Rust, no dependencies | a second, independently written classical force field, used for cross-checks | [Engine](Engine#the-ucmd-ff-provider) |

All repositories are public and licensed under Apache-2.0.

## The scientific programme

1. **Reproduce a published benchmark.** The MD part of Lehnert et al., *J. Electrochem. Soc.*
   172, 050523 (2025): LiPF₆ in EC:EMC 3:7 (w:w), OPLS-AA with scaled ion charges, conductivity κ
   and transference number t₊ from Onsager coefficients.
2. **Iteration 2: a polarizable model.** The fixed-charge models give the right density but a
   liquid that is too viscous and conducts too little. Drude polarization is added to the force
   field ([Drude polarization](Drude-Polarization)) and tested against the full measurable set:
   density, viscosity, conductivity, t₊, the thermodynamic factor and self-diffusion, over
   concentration and temperature.
3. **Ab initio prediction.** Every model parameter is to come from quantum chemistry. The
   electrolyte of Gruber et al., *J. Electrochem. Soc.* 173, 120518 (2026), LiPF₆ in
   EC:DMC:EMC with VC, is the held-out prediction test ([Science programme](Science-Programme)).

## Status (as of 2026-12-23)

- **Specification** v0.2.1 (Drude particles since 0.2.0; barostat rule for Drude particles
  since 0.2.1).
- **Approved gates:** 0 (spec and design), E1 (minimal engine), E2 core (molecular force field and
  PME), B1a (headless builder), B2a (GUI preview). The analysis core (A1) and the later engine work
  (barostat, constraints, GPU backend, Drude single points) are on `main`.
- **Engine:** validated against OpenMM. Single-point energies of a 7036-atom electrolyte agree to
  1.6 × 10⁻¹³ relative; argon dynamics and NPT densities agree within statistical error
  ([Validation](Validation)). Production runs use OpenMM on the GPU, checked against the CPU engine
  at every start.
- **Science:** the fixed-charge control model M1 gets the density of the Gruber electrolyte right
  to 0.1 %. Its viscosity is 2.5× too high and its conductivity half the measured value at 25 °C,
  and neat EMC is already too cohesive. An independent OpenMM run rules out the engine as the
  cause. Against SAPT2+ quantum chemistry, M1 overbinds EMC–EMC contact pairs by 7–15 %, while its
  DMC–DMC and EC–EC pairs agree within the band, so pair energies do not explain the excess
  cohesion. Many-body effects and structure are next, with the polarizable model (stages R0 → R1)
  ([Science programme](Science-Programme#where-the-models-stand)).

Live progress is in [`docs/STATUS.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/docs/STATUS.md)
and the roadmap in [`PLAN.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/PLAN.md).

## Where to read next

| If you want to … | read |
|---|---|
| try it in ten minutes | [Getting started](Getting-Started) |
| understand how the pieces fit | [Architecture](Architecture) |
| know the file formats and units | [Specification](Specification), [Units and conventions](Units-and-Conventions) |
| see the equations the engine solves | [Potential-energy model](Potential-Energy-Model), [Electrostatics](Electrostatics), [Integrators](Integrators), [Thermostats and barostats](Thermostats-and-Barostats), [Constraints and minimization](Constraints-and-Minimization), [Pressure and observables](Pressure-and-Observables) |
| understand the polarizable model | [Drude polarization](Drude-Polarization) |
| see how κ, t₊, D± and η are computed | [Transport theory](Transport-Theory), [Structure, thermodynamics and spectra](Structure-Thermodynamics-and-Spectra) |
| understand why the time step changes the temperature | [Time step and temperature](Time-Step-and-Temperature) |
| know which force fields exist and where their numbers come from | [Force-field models](Force-Field-Models) |
| check the evidence | [Validation](Validation) |
| contribute | [Development process](Development-Process) |
| look up a term or a paper | [Glossary](Glossary), [References](References) |

## Background

UnitcellMD succeeds the author's MSc code
[NeNePo_builder](https://github.com/PyProgMo/NeNePo_builder), an on-the-fly Ag₄ dynamics code for
NeNePo (negative–neutral–positive) pump–probe spectroscopy. That code was a Python velocity Verlet
with Gaussian and ORCA adapters. UnitcellMD ports its behaviour, not its code: the
integrator is reimplemented from the equations, with tests, and the Wigner sampling of initial
conditions and the quantum-chemistry adapters are planned the same way (PLAN.md B1b and E3). A
NumPy transcription of the thesis integrator is one of the engine's golden tests
([Validation](Validation#the-ladder)).

Development is agent-assisted. Coding agents work task by task under written rules, and the author
approves every phase at a gate ([Development process](Development-Process)).
