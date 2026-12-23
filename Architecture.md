# Architecture

UnitcellMD is a set of independent tools that together run MD of large periodic systems, with
forces from any source, without the integrator knowing which.

## The one rule

> The engine owns the dynamics, force providers own the physics, the builder owns the initial
> system, analysis owns the interpretation. Nothing crosses these lines except through the formats
> and protocols defined in `spec/`.

The components never import each other's code. They share files (system package, `run.toml`, H5MD
trajectory) and one protocol (the force-provider contract). Two agents, or two people, can
therefore develop the engine and the builder in parallel. They meet only in the spec.

## Data flow

```mermaid
flowchart LR
    recipe["build.toml (recipe)"] --> builder["ucmd-builder"]
    builder --> pkg[("system package *.ucsys")]
    runcfg["run.toml"] --> engine["ucmd-engine (ucmd)"]
    pkg --> engine
    profile["machine profile"] -. "hardware, paths" .-> engine
    engine --> traj[("H5MD trajectory, thermo.tsv, checkpoint")]
    traj --> analysis["ucmd-analysis"]
    analysis --> results["JSON results with block errors"]
    engine <-->|"ForceProvider trait (in-process)"| classical["force-field, ucmd-ff, lennard-jones"]
    engine <-->|"i-PI socket (out-of-process)"| external["ASE calculators, ML potentials, QM programs"]
    engine -->|"backend hand-over"| openmm["OpenMM bridge (GPU)"]
```

- The **system package** says *what* is simulated: atoms, molecules, topology, cell, initial
  state and, optionally, force-field parameters.
- **`run.toml`** says *how* it is simulated: integrator, ensemble, force providers, outputs. The
  same package runs with classical, ML or QM forces by changing `run.toml` only.
- The **machine profile** says *where* it runs: threads, scratch space, executables, GPU backend.
  Nothing in a package or in `run.toml` names hardware.

## Components

| Component | Where | Language | Owns | Must not |
|---|---|---|---|---|
| Spec | `UnitcellMD/spec/` | Markdown, JSON Schema, Python validator `ucmd-spec` | formats, units, provider contract, fixtures | contain component code |
| Builder | `ucmd-builder` | Python (RDKit, ASE, Packmol, PySide6) | molecules, composition, packing, force-field assignment, initial conditions, GUI | run MD |
| Engine | `ucmd-engine` | Rust, plus a Python bridge for OpenMM | state, integrators, thermostats, barostats, constraints, providers, I/O, checkpoints | depend on builder internals; name a force method inside the integrator |
| Analysis | `ucmd-analysis` | Python (NumPy, h5py) | RDF, MSD, Onsager coefficients, κ, t₊, TDF, η, spectra, error bars | import engine or builder code |
| Oracle | `UnitcellMD/tools/oracle/` | Python (OpenMM 8.6) | reference energies, forces and trajectories for validation | become a runtime dependency |
| Study driver, queue | `UnitcellMD/tools/study/`, `tools/queue/` | Python (stdlib only) | many runs per question; GPU and CPU job scheduling; dashboard | contain physics |
| QM and force-field checks | `UnitcellMD/tools/qm/`, `tools/ffcheck/` | Python, Psi4 1.9.1 in Docker | QM reference data and parameter inputs | be imported by components |

`ucmd-launch`, a thin layer that runs campaigns through pluggable executors (`local` first, SLURM
later), is planned (PLAN.md A2.2). Until it exists, the job queue does that work
([Execution, studies and queue](Execution-Studies-and-Queue)).

## Two tiers of force providers, plus backends

1. **In-process Rust providers**, for speed: the classical force field (`force-field`), its
   independent twin (`ucmd-ff`), Lennard-Jones, harmonic test potentials. They implement the
   `ForceProvider` trait.
2. **Out-of-process providers over the i-PI socket protocol**, for everything else. The engine is
   the i-PI *server*. ASE's `SocketClient` turns any ASE calculator into a provider: ML
   potentials, xTB, quantum-chemistry calculators.
3. **Alternative backends** run the *same model* somewhere else. The OpenMM bridge takes a whole
   run to the GPU. It starts only if a single point agrees with the CPU engine
   (energy 10⁻⁶, forces 10⁻⁵ relative in double precision). See
   [Engine](Engine#the-openmm-backend).

Several providers can be summed in one run (`Composite`). Every result passes a guard
(`Guarded`) that checks length and finiteness before use.

## Engine crates and the dependency rule

```
ucmd-engine/crates/
  ucmd-core/                 units (CODATA 2018), cell, immutable system, state
  ucmd-force/                ForceProvider trait, Guarded, Composite, observers, provider test kit
  ucmd-providers-classical/  harmonic, LJ, neighbour lists, bonded, nonbonded, Ewald, PME, Drude terms
  ucmd-providers-ipi/        i-PI socket server provider
  ucmd-providers-ff/         adapter to the external ucmd-ff library
  ucmd-md/                   operators, integrators, thermostats, barostat, constraints, FIRE, run loop
  ucmd-io/                   package and run.toml readers, NPY, thermo/XYZ/H5MD writers, checkpoints
  ucmd-cli/                  the `ucmd` binary; provider registry (name → constructor)
bridge/                      Python package ucmd-bridge: the OpenMM backend
validation/                  physics validation cases, each with a REPORT.md
```

**Dependency rule, enforced by Cargo:** `ucmd-md` depends only on `ucmd-core` and `ucmd-force`,
never on a provider crate. Only `ucmd-cli` knows the concrete providers.
`scripts/check-architecture.sh` checks this in CI. In the Python repos,
`tests/test_architecture.py` checks the import boundaries.

## Architecture invariants

Changing any of these needs an architecture decision record (ADR) approved by the author.

1. `ucmd-md` depends only on `ucmd-core` and `ucmd-force`. Providers are wired by name in
   `ucmd-cli`.
2. Components never import each other's code. They communicate only through the spec'd files and
   the provider protocol.
3. **Units** inside and in every file: nm, ps, amu, kJ/mol, e, K; pressure in bar in configs and
   logs. Conversions happen only at boundaries (importers, external providers, GUI display).
   Constants are derived from CODATA 2018 in one module per language. Config keys carry their
   unit (`timestep_fs`, `cutoff_nm`, `temperature_K`, `pressure_bar`).
4. **Atom order is canonical:** components in manifest order → instances → template atom order.
   Outputs always use it, even if a kernel reorders atoms internally.
5. Topology, masses and charges are immutable during a run and come from the system package. The
   engine has no element table and never guesses a mass.
6. Forces are $`\mathbf F=-\partial E/\partial\mathbf r`$; the virial is
   $`\mathsf W=-\partial E/\partial\boldsymbol\varepsilon`$. The engine checks the length and
   finiteness of every provider result.
7. **Errors propagate.** A failed or missing evaluation is never replaced by zero, stale or default
   values. On a provider error the engine writes an emergency checkpoint of the last good state and
   exits non-zero.
8. Every random number comes from a seeded, checkpointable RNG. A single-threaded run is bitwise
   reproducible, also across a checkpoint restart. (ADR 0010 extends this to any thread count.)
9. Every output records its provenance: tool version and git hash, spec version, the fully
   resolved config, the system-package hash, the provider identities.
10. Thermostats, barostats and constraints are operators composed with the integrator, never code
    inside velocity Verlet.
11. **Local-first, cluster-capable** (ADR 0002). A classical run needs only `ucmd`, a system
    package and `run.toml`. Scheduler code lives only in the execution layer. Machine-specific
    paths and settings live in the machine profile.

## Design decisions behind the architecture

| # | Decision | Why |
|---|---|---|
| D1 | One umbrella repo for plan and spec; three component repos cloned inside it and ignored by it | independence where it matters, without five CI set-ups before anything runs |
| D2 | Contract first: spec, fixtures and validator before component code | every component runs the fixtures as contract tests |
| D3 | Units nm, ps, amu, kJ/mol, e, K | self-consistent: 1 amu nm² ps⁻² = 1 kJ/mol, so $`F=ma`$ needs no factor; same as GROMACS and OpenMM |
| D4 | JSON + NPY packages, TOML configs, H5MD trajectories; no YAML | implicit typing in YAML causes silent errors |
| D5 | Topology as molecule type × count | compact, and it carries the molecule identity the Onsager analysis needs |
| D6 | System and run are separate | the same package runs with any force source |
| D7 | Two provider tiers: Rust trait and i-PI socket | speed for classical terms, universality for everything else |
| D8 | The integrator is a composition of splitting operators | thermostats and barostats can be added and validated one by one |
| D9 | Builder headless first, GUI later | agents can test it; recipe + seed always gives the same package; works on clusters |
| D10 | Validation by oracle (OpenMM) and finite differences | catches unit and sign errors at the module boundaries |
| D11 | Unwrapped positions in f64 | molecules stay whole for external providers; no image flags in trajectories |
| D12 | Capabilities and virial in the provider contract from day one | cheap now, expensive to retrofit |
| D13 | Local-first, cluster-capable | the same input files scale from a laptop to a campaign |

## Workspace layout

```
UnitcellMD/            umbrella git repo: plan, spec, fixtures, cross-repo tools
├── CLAUDE.md  PLAN.md  CONTRIBUTING.md
├── docs/              STATUS.md, decisions/ (ADRs), design/ (one note per task), gates/, research/
├── spec/              formats, units, provider contract, JSON Schemas, fixtures, validator
├── tools/oracle/      OpenMM reference calculations (validation only)
├── tools/study/       study driver (ADR 0011)
├── tools/queue/       job queue, workers, dashboard
├── tools/qm/          Psi4 in Docker: QM reference data
├── tools/ffcheck/     force field against QM (Li⁺ binding, LJ maps)
├── studies/           one folder per question; plans in git, data local
├── ucmd-engine/       own git repo (ignored by the umbrella)
├── ucmd-builder/      own git repo
└── ucmd-analysis/     own git repo
```
