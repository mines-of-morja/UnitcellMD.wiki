# Reproducibility

On other hardware, UnitcellMD should "run the same program and get the same results (just running
faster or slower)" (the author, ADR 0010). Because MD is chaotic, a difference in the last bit grows
until two trajectories are unrelated after some picoseconds. "The same results" therefore has to be defined per level, and each
level has a test.

## Three levels

| Level | Applies to | Promise | Test |
|---|---|---|---|
| **bitwise** | the CPU reference backend | the same `ucmd` version gives bit-identical trajectories on any machine, for any thread count, and across checkpoint restarts | golden-hash test in CI on GitHub's machines and locally; thread tests (1, 4, 16); restart tests |
| **numerical** | other backends (OpenMM on a GPU) | the same model: a start-up single point agrees with the CPU reference (energy 10⁻⁶; forces 10⁻⁵ in double, 2 × 10⁻⁴ in mixed precision), or the run does not start | the conformance check at every GPU start |
| **statistical** | all backends | ensemble results (ρ, κ, t₊, RDFs, D) agree within their error bars | precision-tier comparison (ADR 0012); cross-backend studies |

Physics and hardware are separate: the system package and `run.toml` describe the physics, the
machine profile the hardware. Switching hardware never edits a package or a run file.

## How the CPU engine is made bitwise reproducible

- **Random numbers.** ChaCha8, with one independent stream per purpose (initial velocities,
  thermostat, barostat, backend check), all derived from the run's `seed`. Uniform deviates with 53
  bits; normal deviates by Marsaglia's polar method; gamma deviates by Marsaglia–Tsang; a χ²
  deviate with $`k`$ degrees of freedom is twice a gamma deviate of shape $`k/2`$. Own samplers,
  built on `libm`, replace `rand_distr`, so that no platform math function enters the random
  numbers.
- **Transcendental functions** in physics and sampling come from the pure-Rust `libm`, never from the
  platform's math library, which differs between systems and versions. (`libm` also provides an
  accurate `erfc`, which Rust's standard library lacks.)
- **No CPU-dependent code paths:** the FFT uses rustfft's scalar planner; no `target-cpu=native`, no
  fast-math, no FMA contraction.
- **Deterministic parallelism:** loops run over fixed-size chunks with per-chunk buffers, and the
  reductions run in a fixed order, so the thread count cannot change a result. Constraint iterations
  run single-threaded in a fixed order.
- **Atomic steps:** a step is computed in spare buffers and committed only when it succeeded, so an
  error never leaves a half-updated state.

Evidence: the 7036-atom electrolyte gives bit-identical results on 1, 4 and 16 threads and across a
restart; a second computer on the network, running a study from the queue, wrote a thermo table
byte-identical to the original run (SHA-256 equal).

## Checkpoints and restarts

A checkpoint holds positions, velocities and cell in f64, step and time, the state of every random
stream, the Nosé–Hoover chain positions and velocities $`(\xi_j,\nu_j)`$, the barostat state and
the accumulated thermostat and barostat work, the SHA-256 of the package's `system.json` and of the resolved run
configuration, and the last step written to every output. A restarted run is bitwise identical to an
uninterrupted one: running $`2N`$ steps equals running $`N`$, restarting and running $`N`$.

- A restart with a different package or configuration is refused (`E_RESTART_MISMATCH`) unless
  `--force` is given; the override and the differences are recorded in the trajectory.
- Writes are atomic (temporary file, flush, rename). On a provider error the engine writes
  `<file>.emergency` with the last completed step.
- On restart, outputs are truncated to the checkpoint step and appended, so a trajectory has no
  duplicated or missing frames.

## GPU runs

GPU trajectories reproduce within one pinned software stack only. Every output records the backend,
device name and architecture, platform, ROCm and OpenMM versions, container image and ID, and the
precision (H5MD `/parameters/ucmd/backend`). Mixed precision is admitted per stack through a
statistical comparison with double (ADR 0012) and re-checked when the stack changes.

## Provenance

Every output file records:

- tool version and git hash; spec version;
- the fully resolved configuration (`run_config_toml`) and the `system.json` of the run;
- the SHA-256 of the package's `system.json`;
- provider identities, backend, thread count, CPU model;
- every restart, with its time, engine, hardware and configuration.

The system package itself records the builder version, the recipe, the seeds, the parameter sources
with citations, and every transform (for example ζ). A result can therefore be traced from a number
in a report back to the exact inputs and code that produced it.

## Studies

Studies (one folder per question, ADR 0011) keep the plan (`study.toml`, `README.md`) in git and the
data local. The driver refuses to mix two protocols in one folder: once runs exist, the plan is fixed.
See [Execution, studies and queue](Execution-Studies-and-Queue).
