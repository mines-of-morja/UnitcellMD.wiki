# Specification

The specification in [`spec/`](https://github.com/mines-of-morja/UnitcellMD/tree/main/spec) is
the contract between `ucmd-builder`, `ucmd-engine`, `ucmd-analysis` and every force provider. The
components share these files and protocols and nothing else. This page summarizes it. The spec
documents are normative.

| Document | Content |
|---|---|
| [units.md](https://github.com/mines-of-morja/UnitcellMD/blob/main/spec/units.md) | units, constants, geometry and mechanics conventions → [Units and conventions](Units-and-Conventions) |
| [system-package.md](https://github.com/mines-of-morja/UnitcellMD/blob/main/spec/system-package.md) | system package: `system.json`, molecule types, force field, state arrays, error codes |
| [run-config.md](https://github.com/mines-of-morja/UnitcellMD/blob/main/spec/run-config.md) | `run.toml` and the machine profile |
| [trajectory-h5md.md](https://github.com/mines-of-morja/UnitcellMD/blob/main/spec/trajectory-h5md.md) | H5MD trajectory profile |
| [checkpoint.md](https://github.com/mines-of-morja/UnitcellMD/blob/main/spec/checkpoint.md) | required checkpoint content |
| [force-provider.md](https://github.com/mines-of-morja/UnitcellMD/blob/main/spec/force-provider.md) | provider contract, i-PI profile, conformance tests → [Force-provider contract](Force-Provider-Contract) |
| `schemas/`, `fixtures/`, `validator/` | JSON Schemas, normative valid and invalid examples, the reference validator `ucmd-spec` |

**Version:** 0.2.1 (git tag `spec-v0.2.1`). 0.1.0 was approved at Gate 0; 0.1.2 added
pair Lennard-Jones overrides; 0.1.1 and 0.1.3 added the pressure-tensor and molecular-pressure
columns; 0.2.0 added Drude polarization and the species ε scale; 0.2.1 the barostat rule for
Drude particles.

## System package (`*.ucsys/`)

A package describes **what** is simulated. It is a self-contained, location-independent directory:

| File | Required | Content |
|---|---|---|
| `system.json` | yes | metadata, cell, molecule types, components, optional force field, provenance |
| `positions.npy` | yes | float64, shape (atom_count, 3), nm, unwrapped |
| `velocities.npy` | no | float64, shape (atom_count, 3), nm/ps |

### `system.json`

```json
{
  "format": "ucmd-system",
  "spec_version": "0.2.0",
  "name": "argon-864",
  "units": {"length": "nm", "time": "ps", "mass": "amu", "energy": "kJ/mol",
            "charge": "e", "temperature": "K", "angle": "deg"},
  "periodicity": [true, true, true],
  "cell_nm": [[3.4686, 0, 0], [0, 3.4686, 0], [0, 0, 3.4686]],
  "molecule_types": {"Ar": { "formal_charge_e": 0, "atoms": [ … ], "bonds": [] }},
  "components": [{"molecule_type": "Ar", "count": 864}],
  "atom_count": 864,
  "forcefield": { … },
  "provenance": {"created_by": "…", "created_utc": "2026-11-12T00:00:00Z"}
}
```

- **Molecule type × count.** Everything that repeats lives in a molecule type, instantiated `count`
  times. A molecule type has a `formal_charge_e` (the ionic charge number $`z`$, used by the analysis
  and by QM providers), `atoms` (name, element, `mass_amu`, `charge_e`, `type`), `bonds`, and
  optionally `angles`, `dihedrals`, `impropers` and `constraints`.
- **Canonical order.** Components in list order → instances → atoms in molecule-type order. Every
  array, trajectory and force vector uses this order.
- **Parameterized or not.** With a `forcefield` section every atom has a type and a charge and
  every interaction has a functional form and parameters; classical providers need this. Without
  it, the package serves QM and ML providers.
- **Units are not a choice.** The `units` block must be exactly the one above; it documents them.

### The force-field section

```json
"forcefield": {
  "name": "OPLS-AA (…)",
  "combination_rule": "geometric",
  "scale_14_lj": 0.5,
  "scale_14_coulomb": 0.5,
  "atom_types": {"EC.opls_800": {"sigma_nm": 0.375, "epsilon_kjmol": 0.43932}},
  "pair_overrides": [{"types": ["Li.li", "EC.o_c"], "sigma_nm": 0.21, "epsilon_kjmol": 0.9}],
  "lj_species_scale": [{"molecule_types": ["EMC", "EMC"], "epsilon_scale": 0.976}],
  "drude": { "thole_screening": "all-drude-pairs", "thole_cutoff_nm": 1.2, "damping": [ … ] }
}
```

(Placeholder numbers.) The functional forms are an enumerated set:

| Interaction | `form` | Energy |
|---|---|---|
| bond | `harmonic` | $`\tfrac12 k(r-r_0)^2`$ |
| angle | `harmonic` | $`\tfrac12 k(\theta-\theta_0)^2`$ |
| dihedral, improper | `periodic` | $`k[1+\cos(n\varphi-\varphi_0)]`$ |
| dihedral | `opls-fourier` | $`\tfrac12[V_1(1+\cos\varphi)+V_2(1-\cos2\varphi)+V_3(1+\cos3\varphi)+V_4(1-\cos4\varphi)]`$ |
| dihedral | `ryckaert-bellemans` | $`\sum_{n=0}^5 C_n\cos^n\psi`$, $`\psi=\varphi-180°`$ |
| improper | `harmonic` | $`\tfrac12 k(\xi-\xi_0)^2`$, $`\xi-\xi_0`$ wrapped to (−180°, 180°] |
| nonbonded | — | LJ 12-6 with `geometric` or `lorentz-berthelot` mixing, per-pair overrides, species ε scale; Coulomb; exclusions from the bond graph (1-2 and 1-3 excluded, 1-4 scaled) |
| polarization | `drude` block per atom | Drude oscillator, Thole screening, Tang–Toennies damping |

The equations are on [Potential-energy model](Potential-Energy-Model) and
[Drude polarization](Drude-Polarization). Cutoffs, long-range electrostatics and dispersion
corrections are **run settings**, not part of the package.

### Validation and error codes

Every reader, in every language, reports the same stable code for the first error. The checks run
in this order:

`E_JSON → E_FORMAT → E_VERSION → E_UNITS → E_SCHEMA → E_REFERENCE → E_PAIR_OVERRIDE →
E_SPECIES_SCALE → E_INDEX → E_ATOM_COUNT → E_CELL → E_PARAMETERS → E_DRUDE → E_NET_CHARGE →
positions (E_ARRAY_MISSING, E_ARRAY_FORMAT, E_NONFINITE) → velocities → E_MOLECULE_SPLIT`

Examples: `E_NET_CHARGE` for a periodic package whose charges do not sum to zero within 10⁻⁶ e;
`E_MOLECULE_SPLIT` when two bonded or constrained atoms are farther apart than half the smallest
perpendicular cell height (the molecule is not whole); `E_CELL` for a cell that is not in reduced
form. `W_FORMAL_CHARGE` is a warning. Each invalid fixture in `spec/fixtures/invalid/` carries the
code a reader must report.

## Run configuration (`run.toml`)

`run.toml` says **how** a package is simulated. All paths are relative to the file that contains
them; absolute paths and `~` are refused (`E_PATH`).

| Table | Keys |
|---|---|
| top level | `spec_version`, `system` (package path), `title` |
| `[run]` | `integrator` (`velocity-verlet`, `langevin-baoab`), `timestep_fs`, `steps`, `seed` |
| `[velocities]` | `generate = "maxwell-boltzmann"`, `temperature_K` |
| `[momentum]` | `remove_com_every` (steps; 0 = once), `remove_angular` (non-periodic only) |
| `[thermostat]` | `kind` = `csvr` (`temperature_K`, `tau_ps`), `nose-hoover-chain` (+ `chain_length`, default 3), `langevin` (`temperature_K`, `friction_per_ps`; only with `langevin-baoab`) |
| `[barostat]` | `kind = "c-rescale"`, `pressure_bar`, `tau_ps`, `compressibility_per_bar`, `every` (default 10), `coupling` (`isotropic`, the default, or `anisotropic`, which the engine refuses as not yet implemented) |
| `[drude]` | Drude thermostat `temperature_K`, `tau_ps` or `friction_per_ps`; optional hard wall `max_distance_nm`; required exactly for packages with Drude particles |
| `[[providers]]` | `kind` (registry name), optional `name`; all other keys belong to the provider |
| `[output]` | `directory`; `[output.trajectory]` (`file`, `every`, `velocities`, `forces`, `precision`); `[output.thermo]` (`file`, `every`, `pressure_tensor`, `pressure_molecular`); `[output.checkpoint]` (`file`, `every`) |

Validation codes: `E_TOML`, `E_VERSION`, `E_PATH`, `E_SCHEMA`, `E_INCOMPATIBLE` (for example a
Langevin thermostat without the BAOAB integrator, a barostat for a non-periodic system, or a
`[drude]` table with CSVR).

### The thermo table

A tab-separated table with step, `time_ps`, energies, `temperature_K`, `pressure_bar`,
`volume_nm3` and `conserved_energy_kjmol`. Optional extra columns:

- `pressure_tensor = true`: six columns of $`\tfrac12(\mathsf P+\mathsf P^\top)`$, for Green–Kubo
  viscosity;
- `pressure_molecular = true`: `pressure_molecular_bar`
  ([Pressure and observables](Pressure-and-Observables#molecular-pressure));
- Drude runs: `drude_temperature_K`, `drude_max_distance_nm`, `drude_wall_events`.

A backend that evaluates a pressure less often than it writes rows writes `nan` in the other rows
("not evaluated here"). A pressure that was evaluated and is not finite is an error.

## Machine profile

Machine-specific settings live in a TOML file outside every package and run directory:
`$UCMD_MACHINE_PROFILE`, else `$XDG_CONFIG_HOME/ucmd/machine.toml`, else
`~/.config/ucmd/machine.toml`.

```toml
spec_version = "0.1.0"
threads = 16
scratch_dir = "/tmp/ucmd"
author_name = "Jane Doe"          # written to H5MD /h5md/author

[executables]                     # absolute paths, probed when a provider starts
packmol = "/opt/packmol/packmol"
ucmd-openmm = "/abs/path/to/ucmd-engine/bridge/docker/ucmd-openmm-docker.sh"

[backend]                         # optional: hand runs to OpenMM
kind = "openmm"
platform = "OpenCL"
precision = "double"
```

The `[backend]` table is engine behaviour that the spec does not describe yet (ADR 0018), like
the restart records in the trajectory. A run never searches `PATH` for an external program. (On
the author's workstation, `orca` on `PATH` is the GNOME screen reader, not the quantum-chemistry
program.)

## Trajectory (H5MD 1.1 profile)

Trajectories are HDF5 files following H5MD 1.1 (de Buyl et al. 2014), readable with h5py and
MDAnalysis. They are self-contained: they carry a copy of `system.json`.

```
/h5md                      version, author, creator (ucmd + version)
/particles/all
  box/edges                time-dependent [n,3,3], rows a, b, c (also at constant volume)
  position                 [n, N, 3] nm, unwrapped
  velocity, force          optional
  mass, charge, species, molecule_index
/observables
  potential_energy, kinetic_energy, conserved_energy, temperature,
  pressure, pressure_tensor, volume, energy_terms/<name>, provider/<name>
/parameters/ucmd           spec_version, engine_version, engine_git_hash, system_sha256,
                           system_json, run_config_toml, restarts/NNN (engine, not yet in the spec)
```

Every `value` and `time` dataset has a `unit` attribute. Values are float64 by default (float32 on
request). Drude particles are not in the trajectory: positions are those of the cores, and the
force on an atom is the sum over its core and its Drude particle.

## Checkpoints

A checkpoint lets a run continue **bitwise identically** to an uninterrupted run. The format is
private to the engine; its content is fixed by the spec:

1. the magic `UCMDCHK\0`, format version, spec and engine versions;
2. the SHA-256 of `system.json` and of the resolved run configuration. A mismatch on restart is
   `E_RESTART_MISMATCH` unless `--force` is given, which is recorded;
3. step and time;
4. positions, velocities and cell in f64 (with Drude particles: in the extended order);
5. every operator's internal state: thermostat chain variables, barostat state, accumulated bath
   energy, and the state of every random stream;
6. opaque provider state (planned);
7. the last step written by every output. On restart, outputs are truncated to the checkpoint step
   and appended.

Writes are atomic (`<file>.tmp`, flush, rename). On a provider error the engine writes
`<file>.emergency` with the last good state and exits non-zero.

## Versioning

- `spec_version` follows semver. While the major version is 0, every minor version may break
  compatibility.
- A 0.1.x reader accepts only 0.1.x files and fails closed on 0.2 files (`E_VERSION`). A 0.2.x
  reader accepts 0.1.x and 0.2.x; the keys added in 0.2.0 are refused in a file that declares
  0.1.x.
- A change needs an ADR, a changelog entry, updated schemas and fixtures, and updates of every
  reader in one coordinated change. The author approves it, and tags the version (ADR 0018).
