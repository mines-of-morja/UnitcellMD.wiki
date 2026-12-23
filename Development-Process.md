# Development process

UnitcellMD is developed by the author with coding agents. The code is fully AI-generated; the
results are reviewed by AI and by humans ([AI statement](Home#ai-statement)). The agents work task
by task under written rules ([`CLAUDE.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/CLAUDE.md)), and
the author approves every phase at a gate. The same rules apply to human contributors
([`CONTRIBUTING.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/CONTRIBUTING.md)).

## Phases and gates

Task IDs (P0.3, E1.5, …) are stable and are referenced in commits, the status file and ADRs. The
roadmap with every acceptance criterion is
[`PLAN.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/PLAN.md).

| ID | Track | Deliverable | Exit evidence | State |
|---|---|---|---|---|
| P0 | all | spec v0.1, fixtures, validator, repo skeletons, four spikes, E1 design | author approval (Gate 0) | approved |
| E1 | engine | NVE/NVT engine, LJ, PBC, H5MD, checkpoints, CLI | argon matches OpenMM; bitwise restart | approved |
| B1a | builder | headless builder, CLI, force-field sources, composition, packing | recipe → valid package → OpenMM runs it | approved |
| E2 core | engine | bonded terms, PME, NHC/Langevin, minimizer, threads | electrolyte single points match OpenMM (M2a) | approved |
| B2a | builder | GUI preview: build, view, short local runs | the author builds and runs a small electrolyte box in the GUI only | approved |
| E2 rest | engine | barostat, constraints, molecular validation ladder, performance | densities and RDFs match OpenMM | largely done (barostat, constraints validated) |
| A1 | analysis | RDF, MSD, Onsager L_ij, κ, t₊, error bars | synthetic tests, OpenMM cross-checks | on `main` |
| E3 | engine | i-PI providers, OpenMM backend, ported QC adapters, ML providers | one package runs with three provider kinds; thesis Ag₄ regression | i-PI and OpenMM backend done; QC adapters and ML open |
| B1b, B2b | builder | crystals, Wigner sampling, LAMMPS export; complete GUI | per task | planned |
| A2 | analysis | the Lehnert 2025 reproduction | κ and t₊ within the paper's uncertainty | in progress |
| POL | all | iteration 2: Drude polarization (spec 0.2.0, builder source, bridge, reference forces), parameter stages R0 → R1, campaign | the measurable-set report against the bands | in progress |

Milestones: **M1** "first light" (fixture → engine → H5MD → RDF), **M2a** "core stands" (a
builder-made electrolyte runs NVT with PME and matches OpenMM single points), **M2** "electrolyte
box" (same density and RDFs as OpenMM), **M3** "any force" (classical, socket and ML providers by
editing `run.toml` only), **M4** "paper".

## How a task is done

1. **Design first.** Each phase starts with a design note `docs/design/<phase>.md`: types,
   interfaces, files touched, acceptance tests, open questions. Nothing is implemented before the
   author approves it.
2. **Test first for physics.** The validation test is written before or together with the
   implementation: a finite-difference force check, energy conservation, an analytic case, an oracle
   comparison.
3. **Never loosen a tolerance, skip a test or delete a failing test** to get a green run. If a
   criterion looks wrong, report it with numbers and ask.
4. **Evidence over claims.** Validation results go into `<repo>/validation/<case>/REPORT.md`, with
   the numbers, the commands and the versions.
5. **Record decisions.** Interface and convention decisions become short ADRs in
   `docs/decisions/NNNN-title.md`. At the end of each task, `docs/STATUS.md` is updated (done,
   evidence, next, open questions).
6. **Small commits per task:** `<area>: <what>`, with the why in the body.
7. **Phase ends are gates.** Stop and report what was built, the evidence for each criterion,
   deviations and open questions (`docs/gates/gate-*.md`).
8. **From the predecessor code, port behaviour, not code.** Reimplement from the equations, with
   tests; never copy files with third-party author headers.

**Ask the author before:** changing a tagged spec; choosing a physical parameter (every parameter
must cite a source, never invent one); adding a dependency that needs system packages or sudo, or a
heavy Python dependency; deviating from an acceptance criterion or the phase order; removing or
changing behaviour that came from the thesis code.

**Delegated decisions.** The author sometimes delegates open questions to an agent ("pick the best
solutions and continue", ADR 0015). Each such decision is logged (`docs/decisions/delegated-*.md`) with its
reason and what would change it, and stays open to the author's overrule.

## Conventions

**Rust (`ucmd-engine`, `ucmd-ff`):** stable toolchain via rustup, pinned in each repository's
`rust-toolchain.toml`, edition 2024;
`cargo fmt`, `cargo clippy --all-targets -- -D warnings`, `cargo test`; `thiserror` in libraries,
`anyhow` only in the CLI; no `unwrap`/`expect` in library code outside tests; `unsafe_code = "deny"`;
every public item documents its units; physics in f64; benchmarks with criterion; slow validation
tests are `#[ignore]` and run explicitly. `ucmd-ff` has no dependencies at all, by design.

**Python (builder, analysis, validator, bridge, tools):** Python ≥ 3.12; one virtual environment per
repository; ruff (lint and format), pytest, type hints on the public API; NumPy float64 arrays in spec
units; constants in one module.

**External programs** (Packmol, ORCA, Gaussian, Psi4 …) are called by absolute path from the machine
profile and probed at start-up. `PATH` is never searched.

**CI:** each component repository runs the same checks in `.github/workflows/ci.yml`. Python
repositories enforce their import boundaries in `tests/test_architecture.py`; the engine runs
`scripts/check-architecture.sh`.

**Repositories** are public on GitHub in the organization
[mines-of-morja](https://github.com/mines-of-morja), under Apache-2.0. Pushes happen only when the
author asks or after an approved gate; published history is never rewritten; no secrets, copyrighted
papers, large binary outputs or absolute paths from the author's machine are committed.

## Contributing

- Open tasks are GitHub issues with the label `task`, in all repositories of the organization
  ([all open tasks](https://github.com/issues?q=is%3Aopen+label%3Atask+org%3Amines-of-morja)). The list
  of record is `docs/tasks.toml`.
- **Claim** a task before you start. Labels: `needs-design` (the first deliverable is a design note as
  a draft pull request), `blocked` (do not start), `literature` (sources for the literature ledger,
  no code), `discussion` (a contested choice decided by a trial with a test fixed in advance).
- Branch `<your-name>/<issue-number>-<short-title>` from the current `main`; pull request into `main`
  with `Closes #<n>`. `main` is protected by convention: the author or the author's agent merges after
  review, with `--no-ff`.
- Do not touch the author's working files: study run folders, `docs/STATUS.md`, queue and machine
  profiles.

## Architecture decision records

| # | Decision |
|---|---|
| 0001 | Units: nm, ps, amu, kJ/mol, e, K |
| 0002 | Local-first, cluster-capable execution |
| 0003 | Spec v0.1 formats |
| 0004 | H5MD from Rust: hdf5-metno, bundled static HDF5 |
| 0005 | OpenMM 8.6 as validation oracle |
| 0006 | GUI viewer: PySide6 + pyvistaqt |
| 0007 | i-PI wire conventions; ASE as universal provider |
| 0008 | Force-field parameters and forces come from pluggable sources |
| 0009 | Working horse for carbonate electrolytes: OPLS-AA from open sources |
| 0010 | Swappable hardware, reproducible results |
| 0011 | Studies: one folder per question, one place per run, views as links |
| 0012 | Precision tiers for GPU backends |
| 0013 | Reference frames for t₊ |
| 0014 | EC model: OPLS-AA atom types of Caleman 2012 (M1) |
| 0015 | Per-pair Lennard-Jones overrides in the system package (spec 0.1.2) |
| 0016 | The GUI reads the queue's state over HTTP, read-only |
| 0017 | 1 fs time step for the flexible OPLS-AA electrolyte, with a measured band |
| 0018 | Spec releases: when a version is tagged, what goes into it, what CI pins |
| 0019 | Queue clients: trust levels, what each may touch, how their results are checked |
| 0020 | Temperature at 1 fs: what the thermostat holds decides the liquid's temperature |
| 0022 | The GPU bridge's pressure tensor: strain differences of a continuous energy |
| 0023 | i-PI provider behaviour; degrees of freedom of a start state |
| 0024 | How the ECC charge scaling is derived from refractive indices |
| 0025 | ζ from the QM electronic permittivity, not from dynamics |
| 0026 | Drude polarization in the spec (0.2.0) |
| 0027 | Ab initio first: all model parameters from quantum chemistry, experiment only as held-out validation |
| 0028 | Barostats and Drude particles (spec 0.2.1) |
| 0029 | Drude packages: the start-up energy is checked in double precision (draft, not proposed; the number is provisional) |

There is no 0021. The full texts, with status and review history, are in
[`docs/decisions/`](https://github.com/mines-of-morja/UnitcellMD/tree/main/docs/decisions).

## The wiki

This wiki summarizes the repositories as of 2026-12-23. Where it and the repositories disagree, the
repositories are right: the spec is normative for formats, the source code and the engine's theory
document for equations, and `docs/STATUS.md` for the current state.
