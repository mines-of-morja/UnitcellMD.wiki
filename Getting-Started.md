# Getting started

This page takes you from a fresh clone to a running electrolyte simulation and its analysis. A
step-by-step version with the expected output of every command is in
[`docs/testing.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/docs/testing.md).

## Requirements

- git, a stable Rust toolchain ([rustup](https://rustup.rs); edition 2024, MSRV 1.85), cmake and
  a C compiler (for the bundled static HDF5). The engine pins its compiler in
  `rust-toolchain.toml` (1.100.0); rustup installs it on the first build;
- Python ≥ 3.12, with `venv`;
- no sudo, no GPU, no external MD program. Packmol comes as a PyPI wheel with the builder.

On Debian the system Python is "externally managed": always work in a virtual environment and
never use `pip install --break-system-packages`.

## Clone the workspace

The component repositories are cloned *inside* the umbrella repository, which ignores them:

```sh
git clone https://github.com/mines-of-morja/UnitcellMD.git
cd UnitcellMD
git clone https://github.com/mines-of-morja/ucmd-engine.git
git clone https://github.com/mines-of-morja/ucmd-builder.git
git clone https://github.com/mines-of-morja/ucmd-analysis.git
```

The contract tests of each component read the spec fixtures from `../spec`, or from
`$UCMD_SPEC_DIR` if it is set.

## 1. Liquid argon in 20 ps

The first build takes about two minutes; the run takes about ten seconds.

```sh
cd ucmd-engine
cargo build --release
target/release/ucmd run examples/argon-quickstart/run.toml
# done: 5000 steps in … s, final T = 95.88 K
```

The final temperature is exactly 95.88 K on every machine: same seed, same result. The thermo
table and an extended-XYZ trajectory are in `examples/argon-quickstart/out/`.

The run file shows the structure every run has:

```toml
spec_version = "0.1.0"
system = "../../../spec/fixtures/valid/argon-864"   # relative to this file
title = "Quickstart: argon NVT, 20 ps"

[run]
integrator = "velocity-verlet"
timestep_fs = 4.0
steps = 5000
seed = 42                       # master seed of every random stream

[velocities]
generate = "maxwell-boltzmann"
temperature_K = 94.4

[thermostat]
kind = "csvr"                   # Bussi–Donadio–Parrinello velocity rescaling
temperature_K = 94.4
tau_ps = 0.5

[[providers]]
kind = "lennard-jones"
cutoff_nm = 0.85
cutoff_mode = "potential-shift"
dispersion_correction = true

[output]
directory = "out"
[output.thermo]
file = "thermo.tsv"
every = 50
[output.trajectory]
file = "trajectory.xyz"         # a .h5 name gives H5MD
every = 50
[output.checkpoint]
file = "checkpoint.ucchk"
every = 2500
```

## 2. The electrolyte box: build, minimize, run

The builder's Python packages, Packmol included, take about 1.5 GB.

```sh
cd ../ucmd-builder
python3 -m venv .venv && .venv/bin/pip install -e '.[dev]'
cd ../ucmd-engine/examples/electrolyte
../../../ucmd-builder/.venv/bin/ucmd-build build ../../../ucmd-builder/examples/lp57-1M.toml -o box.ucsys
../../target/release/ucmd minimize minimize.toml --out minimized.ucsys
../../target/release/ucmd run run.toml
```

This is 1 M LiPF₆ in EC:EMC 3:7 (w:w) as in Lehnert 2025: 47 Li⁺, 47 PF₆⁻, 168 EC and 332 EMC,
7036 atoms. The recipe:

```toml
format = "ucmd-build"
version = "0.1"
name = "lipf6-ec-emc-1M"
seed = 20261112

[forcefield]
source = "library"
set = "opls-aa-carbonates"           # the working horse of ADR 0009

[composition]
salt = ["Li", "PF6"]
solvent = { EC = 0.3, EMC = 0.7 }
basis = "mass"
molarity_mol_L = 1.0
solvent_molecules = 500
density_g_cm3 = { value = 1.2, source = "placeholder …" }

[[component]]
name = "Li"
molecule = { smiles = "[Li+]" }
charge_scale = 0.75                  # ζ, a recorded transform

[[component]]
name = "PF6"
molecule = { smiles = "F[P-](F)(F)(F)(F)F" }
charge_scale = 0.75

[[component]]
name = "EC"
molecule = { library = "EC" }

[[component]]
name = "EMC"
molecule = { smiles = "CCOC(=O)OC" }

[packing]
method = "packmol"
tolerance_nm = 0.2
```

The run is NVT with a Nosé–Hoover chain, PME electrostatics and a 1.4 nm cutoff, as in the
benchmark:

```toml
[run]
integrator = "velocity-verlet"
timestep_fs = 1.0
steps = 2000
seed = 7

[thermostat]
kind = "nose-hoover-chain"
temperature_K = 298.15
tau_ps = 0.1
chain_length = 3

[[providers]]
kind = "force-field"
cutoff_nm = 1.4
coulomb = "pme"
ewald_tolerance = 1e-5
```

The CPU engine runs this box at about 1.24 ns/day with 16 threads (an 8-core Ryzen 7 2700X).
Production uses the OpenMM GPU
backend ([Engine](Engine#the-openmm-backend)).

## 3. The GUI

From the workspace root (the `UnitcellMD` folder):

```sh
cd ucmd-builder
./start-gui.sh                          # or: ./start-gui.sh examples/lp57-1M.toml
```

The first start creates `.venv` and installs PySide6, PyVista, VTK, h5py and Packmol (no sudo).
In the GUI you build a box, look at it in 3D, run it with the engine (**Run…**) while temperature
and energies plot live, and play the trajectory afterwards. The first run asks for the engine
binary: pick `ucmd-engine/target/release/ucmd`.

## 4. Analyse the trajectory

From the workspace root. `TRAJ.h5` stands for an H5MD trajectory, for example the one of step 2,
`../ucmd-engine/examples/electrolyte/out/trajectory.h5` as seen from `ucmd-analysis`:

```sh
cd ucmd-analysis
python3 -m venv .venv && .venv/bin/pip install -e '.[dev]'
.venv/bin/ucmd-analyze rdf      TRAJ.h5 --a Li:Li --b EC:O:1        # Li–O(carbonyl) g(r)
.venv/bin/ucmd-analyze transport TRAJ.h5 --temperature-K 298.15     # D, L_ij, κ, t₊
.venv/bin/ucmd-analyze density  TRAJ.h5
```

Output is JSON; every number carries a block standard error. Atom groups are written
`MOLECULE:ELEMENT[:BONDS]`, where `BONDS` is the number of bonds of the atom in the topology;
`EC:O:1` is the oxygen of EC with one bond, the carbonyl oxygen. A 2 ps run is
far too short for transport. Lehnert 2025 used 3 replicas of up to 170 ns per state point.

## 5. Validate files

From the workspace root:

```sh
cd spec/validator
python3 -m venv .venv && .venv/bin/pip install -e '.[dev]'
.venv/bin/ucmd-spec validate ../fixtures/valid/argon-864            # a system package
.venv/bin/ucmd-spec validate-run ../fixtures/runs/argon-nvt.toml     # a run configuration
```

`ucmd check PACKAGE` and `ucmd check run.toml` report the same error codes.

## Build, test and lint commands

| Repo | Set-up / build | Test | Checks |
|---|---|---|---|
| spec validator | `cd spec/validator && python3 -m venv .venv && .venv/bin/pip install -e '.[dev]'` | `.venv/bin/pytest` | `.venv/bin/ruff check .` |
| ucmd-engine | `cargo build --workspace` | `UCMD_REQUIRE_SPEC=1 cargo test --workspace` (≈ 2 min) | `cargo fmt --all --check`; `cargo clippy --workspace --all-targets -- -D warnings`; `scripts/check-architecture.sh`; `cargo build --workspace --no-default-features` (without HDF5) |
| ucmd-builder | `python3 -m venv .venv && .venv/bin/pip install -e '.[dev]'`; GUI tests: `'.[dev,gui-test]'` | `.venv/bin/pytest` | `.venv/bin/ruff check .`; `.venv/bin/ruff format --check .` |
| ucmd-analysis | `python3 -m venv .venv && .venv/bin/pip install -e '.[dev]'` | `.venv/bin/pytest` | `.venv/bin/ruff check .`; `.venv/bin/ruff format --check .` |
| tools/oracle | `python3 -m venv .venv && .venv/bin/pip install -r requirements.txt` | `.venv/bin/python -m pytest test_oracle.py` | — |
| tools/study, tools/queue | stdlib only | `ucmd-builder/.venv/bin/pytest tools/study tools/queue` | `ucmd-builder/.venv/bin/ruff check --line-length 100 tools/study tools/queue` |

The physics validations (`ucmd-engine/validation/*/run.sh`) need OpenMM from `tools/oracle` and
take minutes to hours ([Validation](Validation)).
