# Force-provider contract

A force provider maps a configuration to an energy and forces. **The integrators see forces only
through this contract.** They never learn whether a provider is an analytic force field, an ML
potential, a QM program or a combination. Normative source:
[`spec/force-provider.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/spec/force-provider.md).

Mathematically a provider is the map

```math
\big(\lbrace\mathbf r_i\rbrace,\ \mathbf h\big)\ \longmapsto\ \big(U,\ \lbrace\mathbf F_i\rbrace,\ \mathsf W\big),
\qquad \mathbf F_i=-\frac{\partial U}{\partial\mathbf r_i},\qquad
\mathsf W=-\frac{\partial U}{\partial\boldsymbol\varepsilon}.
```

There are two realizations of the same contract: the Rust trait `ForceProvider` (in-process) and
the i-PI socket protocol (out-of-process).

## The Rust trait

```rust
pub struct Capabilities {
    pub periodic: bool,       // accepts a periodic cell
    pub virial: bool,         // can return W (needed for pressure and NPT)
    pub energy_terms: bool,   // returns an energy decomposition
    pub deterministic: bool,  // same input → bitwise same output (false for SCF codes)
}

pub struct ForceResult {
    pub energy: Option<f64>,                    // kJ/mol; None when not requested
    pub forces: Vec<Vec3>,                      // kJ mol⁻¹ nm⁻¹, canonical order, F = −∂E/∂r
    pub virial: Option<Mat3>,                   // kJ/mol, W = −∂E/∂ε
    pub energy_terms: Vec<(String, f64)>,       // optional; must sum to `energy`
    pub observables: Vec<Observable>,           // name, unit, value: dipole, state energies …
}

pub trait ForceProvider: Send {
    fn name(&self) -> &str;
    fn capabilities(&self) -> Capabilities;
    fn initialize(&mut self, system: &System) -> Result<(), ForceError>;
    fn evaluate(&mut self, positions: &[Vec3], cell: Option<&Cell>,
                req: &EvalRequest, out: &mut ForceResult) -> Result<(), ForceError>;
    fn finalize(&mut self) -> Result<(), ForceError> { Ok(()) }
}
```

### Lifecycle

1. `initialize(system)` once, with the immutable system: masses, charges, elements, formal
   charges, molecule index, topology, force-field parameters, periodicity.
2. `evaluate(positions, cell, request)` once per force evaluation. Positions are unwrapped, in nm,
   in canonical order; the request says whether the energy and the virial are needed.
3. `finalize()` once at the end; it must also be safe after an error.

### Output rules

- Energy, forces and virial of one evaluation refer to the **same** configuration.
- Energy terms sum to the energy within 10⁻¹⁰ relative.
- The engine checks every result (`Guarded`): $`N`$ forces, all values finite, a requested energy
  and virial present. A failed check is an error, never a silent repair.
- With Drude particles, positions and forces are in the extended order (atoms, then one Drude
  particle per polarizable atom), length $`N+N_D`$.

### Composition

`Composite` sums several providers $`k`$:
$`U=\sum_kU_k`$, $`\mathbf F_i=\sum_k\mathbf F_i^{(k)}`$, $`\mathsf W=\sum_k\mathsf W^{(k)}`$. Each
child has its own buffer, and energy terms are prefixed with the child's name. The virial is
available only if every child returns one. This is how a classical force field is assembled from
its parts, and how QM/MM will be.

### Errors

An evaluation either succeeds completely or fails with one of six categories:

| Category | Example |
|---|---|
| `unsupported` | periodic cell given to a gas-phase provider |
| `invalid_input` | NaN coordinates, overlapping atoms |
| `not_converged` | SCF did not converge |
| `external` | external program exited non-zero (program, status, last lines of stderr) |
| `protocol` | socket closed, malformed message, timeout |
| `parse` | output missing, wrongly shaped, or stale (belongs to another geometry) |

The engine adds a seventh variant, `Contract`, which `Guarded` raises for a result that breaks the
output rules.

**Engine policy:** abort the step, write an emergency checkpoint of the last good state, exit
non-zero. A provider never substitutes zero, stale or default values. These rules come from
lessons in the predecessor code NeNePo_builder, where a missing QM gradient could silently become
a stale one.

## Available providers

| `kind` | Content | Notes |
|---|---|---|
| `force-field` | bonded + nonbonded terms of a parameterized package; Coulomb direct, Ewald or PME | production CPU path; neighbour lists; deterministic threads |
| `bonded`, `nonbonded` | the two halves alone | for combining sources, e.g. `bonded` + an ML provider |
| `ucmd-ff` | independent implementation of the same terms | all pairs, or minimum image with classic Ewald; $`O(N^2)`$; for cross-checks |
| `lennard-jones` | LJ only | refuses systems with bonds |
| `harmonic-tether` | $`U=\tfrac12k\sum_i\lvert\mathbf r_i-\mathbf r_i^0\rvert^2`$ | tests |
| `i-pi` | external program over a socket | no energy terms; not bitwise reproducible |

## The i-PI socket profile

The engine is the i-PI **server**; the provider process is the **client**, for example ASE's
`SocketClient` wrapping any ASE calculator. (The spec also names `ucmd-bridge` as a client; the
`ucmd-bridge` of today is the OpenMM backend and contains no i-PI client.)

- **Transport:** a Unix domain socket (local) or TCP (other nodes). Message headers are 12-byte
  ASCII strings padded with spaces.
- **Sequence** (steps 1–4 for every force evaluation):
  1. `STATUS` → client answers `READY` (or `NEEDINIT`, then `INIT`);
  2. `POSDATA`: cell (9 f64), its inverse (9 f64), $`N`$ (i32), positions (3N f64);
  3. `STATUS` → `HAVEDATA`;
  4. `GETFORCE` → `FORCEREADY`, energy (f64), $`N`$ (i32), forces (3N f64), virial (9 f64), length
     of the extra string (i32), extra string;
  5. `EXIT` at the end.
- **Extra string:** empty or a single zero byte (ASE always sends one) means no extras. Anything
  else must be a JSON object whose members are numbers or arrays of numbers; each member becomes
  an observable without a unit (ADR 0023). Units and energy terms in the extra string are not
  defined yet.
- **Units on the wire:** atomic units. With $`a_0`$ in nm and $`E_hN_A`$ in kJ/mol:

```math
\mathbf r[a_0]=\frac{\mathbf r[\mathrm{nm}]}{a_0},\qquad U=U[E_h]\,E_hN_A,\qquad
\mathbf F=\mathbf F[E_h/a_0]\,\frac{E_hN_A}{a_0}.
```

- **Matrix orientation** (ADR 0007, verified against ASE 3.29): the cell goes out as
  $`\mathbf h=\text{cell}^\top`$ (lattice vectors as columns), row-major, in bohr. The virial comes
  back as $`\mathsf W^\top`$, row-major, in hartree, and is transposed on receipt. On the wire
  $`\mathsf W=-V\boldsymbol\sigma=-\partial E/\partial\boldsymbol\varepsilon`$.
- **Constants:** clients we control use the CODATA 2018 constants of
  [Units and conventions](Units-and-Conventions#constants). ASE must be switched to CODATA 2018
  with bohr and hartree pinned; then the transport is exact to round-off.
- **Limits:** the protocol carries no point charges (electrostatic-embedding QM/MM needs an
  extension), and in spec 0.2 it carries atoms only, so it cannot serve a Drude package.

Example `run.toml` table:

```toml
[[providers]]
kind = "i-pi"
socket = "/tmp/ipi_mycalc"   # ASE: SocketClient(unixsocket="mycalc"); or host and port
timeout_ms = 600000          # default 30000; for the connection and for each answer
# virial = false             # a client without stress: no pressure, no barostat
```

A closed connection, an unexpected answer or a timeout is an error and ends the run with an
emergency checkpoint. Validation: ASE's Lennard-Jones over the socket reproduces the engine's
forces to 4 × 10⁻¹³ ([Validation](Validation#the-ladder)).

## Conformance tests

Every provider, in-process or external, passes the engine's provider test kit
([`crates/ucmd-force/src/testkit.rs`](https://github.com/mines-of-morja/ucmd-engine/blob/main/crates/ucmd-force/src/testkit.rs)):

1. **Finite-difference forces.** Central differences of the energy along every coordinate, with
   the step $`h`$ scanned over $`10^{-3}\dots10^{-7}`$ nm. At the best $`h`$ the largest relative
   error on components with $`\lvert F\rvert\gt 10^{-3}`$ kJ mol⁻¹ nm⁻¹ is at most 10⁻⁵.
2. **Finite-difference virial.** Central differences of the energy under homogeneous strain
   $`\pm\varepsilon`$ reproduce $`\mathsf W`$ to 10⁻⁵ relative. The diagonal and the lower components
   (1,0), (2,0), (2,1) are probed, which keeps a lower-triangular cell lower-triangular.
3. **Energy terms** sum to the energy.
4. **Momentum conservation:** without external fields,
   $`\lvert\sum_i\mathbf F_i\rvert\le10^{-8}\sum_i\lvert\mathbf F_i\rvert`$.
5. **Finiteness and shape.**
6. **Determinism:** two evaluations of the same input are bitwise identical, if declared.

The test kit itself is tested: it must fail on deliberately broken providers (a sign flip, a
missing factor 2, an off-by-one atom index).
