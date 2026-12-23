# Engine (`ucmd-engine`)

The MD engine of UnitcellMD propagates a system package with interchangeable force providers.
Repository: [ucmd-engine](https://github.com/mines-of-morja/ucmd-engine). Language: Rust (edition
2024), plus a Python bridge for OpenMM. Binary: `ucmd`.

The equations it solves are on the theory pages: [Potential-energy model](Potential-Energy-Model),
[Electrostatics](Electrostatics), [Integrators](Integrators),
[Thermostats and barostats](Thermostats-and-Barostats),
[Constraints and minimization](Constraints-and-Minimization),
[Pressure and observables](Pressure-and-Observables). The engine's own
[theory document](https://github.com/mines-of-morja/ucmd-engine/blob/main/docs/theory.md) is
written from the source code, and an independent implementation of its equations reproduces the
binary's single points to round-off.

## Commands

```sh
cargo build --release
ucmd=target/release/ucmd
$ucmd check path/to/system.ucsys            # validate a package (same codes as ucmd-spec)
$ucmd check run.toml                         # validate a run configuration and its package
$ucmd singlepoint run.toml [--forces f.npy]  # energy, terms, virial of the initial state (JSON)
$ucmd singlepoint run.toml --positions x.npy --particle-forces p.npy  # Drude packages
$ucmd minimize run.toml --out minimized.ucsys  # FIRE until max |F| < 100 kJ/mol/nm
$ucmd run run.toml                           # run; outputs in [output] of run.toml
$ucmd run run.toml --restart out/checkpoint.ucchk   # continue bitwise identically
$ucmd export run.toml --checkpoint out/checkpoint.ucchk --out equilibrated.ucsys
$ucmd rerun run.toml --trajectory out/trajectory.h5 --out energies.tsv
```

- **Graceful stop.** Ctrl-C or SIGTERM lets the step complete, writes the checkpoint, closes the
  outputs and exits with status 130 or 143. A second Ctrl-C ends it at once.
- **Restarts** are recorded in the H5MD trajectory under `/parameters/ucmd/restarts/NNN` (step,
  time, engine, hardware, the run configuration; with `--force` also the overridden differences).
- **`rerun`** evaluates a provider on every frame of a trajectory; it replaces the predecessor
  code's scripts for vertical (cation) energies along a neutral trajectory.
- **`export`** writes a package from a checkpoint, for example an equilibrated box at its NPT
  volume.
- **Threads** come from the machine profile (`threads`, default all logical cores). They change
  only the speed.

## What it can do

| Capability | Status |
|---|---|
| velocity Verlet; CSVR, Nosé–Hoover chains, Langevin BAOAB | validated |
| C-rescale barostat (isotropic) | validated |
| RATTLE constraints in every mode | tested |
| FIRE minimizer | tested |
| classical force field: bonds, angles, dihedrals, impropers, LJ with exclusions, 1-4 scaling, pair overrides, species ε scale, tail correction; Coulomb direct, Ewald, PME | validated |
| second, independent force-field implementation (`ucmd-ff`) | validated |
| external providers over i-PI | validated with ASE |
| exact checkpoints, bitwise restarts, thread-count independence | validated |
| OpenMM GPU backend (HIP or OpenCL; double or mixed precision) | validated |
| pressure tensor on the GPU | validated |
| Drude energies and forces (CPU, single points) | validated |
| Drude dynamics NVT and NPT (GPU) | experimental |
| Drude dynamics on the CPU, anisotropic barostat, multiple time stepping, QM/MM | not implemented |

## Choosing the force field

Both classical providers read the same package parameters; one `[[providers]]` table selects one:

```toml
[[providers]]
kind = "force-field"        # the engine's own: neighbour lists, PME, threads
cutoff_nm = 1.2
coulomb = "pme"             # "direct" (non-periodic), "ewald" or "pme"
ewald_tolerance = 1e-5      # sets α and the PME grid; or ewald_alpha_per_nm, pme_grid, pme_order
dispersion_correction = true
# lj_cutoff_mode = "truncate" | "potential-shift"; neighbor_skin_nm = 0.2
```

`bonded` and `nonbonded` are the two halves as separate kinds, for modular mixing (for example
`bonded` plus an ML provider for everything else).

### The `ucmd-ff` provider

```toml
[[providers]]
kind = "ucmd-ff"            # all pairs, or minimum image + classic Ewald
cutoff_nm = 1.2
ewald_tolerance = 1e-5
```

[ucmd-ff](https://github.com/mines-of-morja/ucmd-ff) is a separately developed, dependency-free
Rust library for the same terms (227 tests). Its pair loops are $`O(N^2)`$ and it has no PME, LJ shift
or dispersion correction, so it is meant for checks and small systems. It agrees with the OpenMM
molecule references to 10⁻⁸ per term and with the engine's classic Ewald to about 10⁻¹².

## The OpenMM backend

Production runs of the 7036–13 000-atom electrolyte boxes need hundreds of nanoseconds per state
point. The CPU reference engine runs about 1.24 ns/day for 7036 atoms with 16 threads, so the
**machine profile** can hand a run to OpenMM on a GPU (ADR 0010, task E3.7). Packages and
`run.toml` stay unchanged:

```toml
[executables]
ucmd-openmm = "/abs/path/to/ucmd-engine/bridge/docker/ucmd-openmm-docker.sh"

[backend]
kind = "openmm"
platform = "OpenCL"      # or HIP; "CPU" or "Reference" without a GPU
precision = "double"     # or "mixed" (thermostatted runs only)
```

What happens on `ucmd run`:

1. `ucmd` evaluates a **reference single point** with the CPU engine, at the start positions
   displaced by a seeded 0.01 nm so that forces have thermal size.
2. It hands over to `ucmd-openmm` (exec, so stop signals reach it).
3. `ucmd-openmm` **refuses to run** unless energy and forces agree with the reference: energy within
   10⁻⁶ relative for every precision; forces within 10⁻⁵ in double and 2 × 10⁻⁴ in mixed precision
   (ADR 0012). A wrong parameter changes them by orders of magnitude more, so the check guards the
   model's identity.
4. It runs the engine's own integrators as OpenMM `CustomIntegrator`s: velocity Verlet, Nosé–Hoover
   chain, Langevin BAOAB, all with on-step velocities, and RATTLE where needed. C-rescale becomes
   `MonteCarloBarostat` (same ensemble).
5. It writes the spec's thermo table and H5MD or XYZ trajectory, and its own checkpoint. Any output
   it cannot write is refused before the run starts.
6. It writes positions in canonical order. On the GPU, OpenMM's output once exchanged identical
   molecules; `identity.py` tracks the molecules at least every 250 steps and every 0.025 ps and
   undoes it, and an ambiguous match stops the run.

Differences from the CPU engine:

| Aspect | CPU reference | OpenMM backend |
|---|---|---|
| CSVR thermostat | yes | refused |
| barostat | C-rescale | Monte Carlo barostat |
| pressure | atomic, every output | molecular (Monte Carlo barostat's), every 500 steps (the bridge's `--pressure-every` default, which `ucmd run` does not change); the full tensor by strain differences on request |
| Coulomb | direct, Ewald, PME order 4–6 | direct, PME order 5 |
| conserved energy | complete | no heat term for Langevin and no barostat work |
| precision | double | double; mixed or single only with a thermostat |
| trajectory | bitwise reproducible | statistically equivalent, reproducible within one pinned software stack |

**Precision tiers (ADR 0012).** On a Radeon VII, OpenCL mixed precision ran 77 ns/day against 34 in
double for the 7036-atom box; later production runs on the GPU reached 108–135 ns/day at 1 fs (ADR 0020).
Mixed precision is admitted for
thermostatted production after a statistical comparison with double on the same stack: NPT averages
of ρ, U, T and P within 3 combined standard errors, the first RDF peak within 3 combined standard
errors, NVT conserved-energy drift at most 2× that of double plus 1 kJ/mol/ps. Drude runs use double
precision, because mixed precision fails their start check. Every output records the GPU, platform,
ROCm and OpenMM versions, the container image and the precision.

**Drude packages** run with `DrudeNoseHooverIntegrator`. The bridge builds springs (`DrudeForce`),
PME over all charges, a `CustomNonbondedForce` for Thole screening on every Drude pair and the Li⁺
damping, a `CustomBondForce` for Thole on excluded and 1-4 pairs, and the species ε scale on the LJ.
A fresh run first relaxes the Drude particles with the atoms fixed. The barostat moves each molecule
rigidly with its Drude particles (checked at start). Refused: the hard wall (OpenMM does not count
wall events), Langevin, CSVR, constraints.

## External force programs (i-PI)

```toml
[[providers]]
kind = "i-pi"
socket = "/tmp/ipi_mycalc"   # ASE: SocketClient(unixsocket="mycalc"); or host and port
timeout_ms = 600000
```

Start `ucmd run`, then the client; the engine waits `timeout_ms` for it. Periodic ASE clients need
`use_stress=True`. For round-off agreement set ASE to CODATA 2018 with the bohr and hartree of the
spec. Protocol details: [Force-provider contract](Force-Provider-Contract#the-i-pi-socket-profile).

## Outputs

| Output | Format | Content |
|---|---|---|
| thermo table | TSV | step, time, energies and terms, T, p, V, conserved energy; optional pressure tensor, molecular pressure, Drude columns |
| trajectory | H5MD (HDF5) or extended XYZ (Å, for viewers) | unwrapped positions, optional velocities and forces, box, observables, provenance |
| checkpoint | private binary, atomic writes | complete state for a bitwise restart |
| run log | text | what was done, convergence of start-state relaxations, refusals |

Without the default `h5md` feature (`cargo build --no-default-features`) the engine builds without
HDF5 and writes XYZ trajectories only. The default feature builds a bundled static HDF5 (cmake and a C
compiler, about a minute once; ADR 0004), so no system HDF5 headers are needed.

## Errors

The engine checks every provider result (length, finiteness, requested quantities). On a provider
error during a run it writes the emergency checkpoint of the last completed step and exits
non-zero. Other failures during a run (a non-converged constraint, an output that cannot be
written) also exit non-zero. An unreadable package or a refused configuration (`E_UNSUPPORTED`,
`E_INCOMPATIBLE`) stops before the first step; it never silently runs something else.
