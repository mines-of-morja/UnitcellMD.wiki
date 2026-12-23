# Time step and temperature

With flexible X–H bonds and a 1 fs step, the slow degrees of freedom of a liquid (the molecular
centres, which carry density, diffusion and viscosity) run several kelvin **warmer** than the
temperature the thermostat displays. This page explains why, gives the measured numbers, and
states the protocols that remove the effect. Sources: ADR 0017 and ADR 0020, study
`studies/2026-11-28_v3-thermo-consistency` (task V-3; plan and predictions committed before the
runs).

## Mechanism

Velocity Verlet samples its **shadow Hamiltonian**, not the true one
([Integrators](Integrators#operator-splitting-and-velocity-verlet)). One consequence concerns the
kinetic energy. The half-step velocities $`\mathbf v^{n+1/2}=\mathbf v^n+\Delta t\,\mathbf F^n/(2m)`$
carry, on average, more kinetic energy than the on-step velocities $`\mathbf v^n`$. The cross term
$`\langle\mathbf v\cdot\mathbf F\rangle`$ vanishes in a stationary state, so

```math
\langle K_\mathrm{half}\rangle-\langle K_\mathrm{on}\rangle=\Big\langle\sum_i\frac{\Delta t^2\lvert\mathbf F_i\rvert^2}{8m_i}\Big\rangle,
\qquad
\Delta T_\mathrm{half}\equiv T_\mathrm{half}-T_\mathrm{on}=\frac{\Delta t^2}{N_fk_B}\Big\langle\sum_i\frac{\lvert\mathbf F_i\rvert^2}{4m_i}\Big\rangle .
```

The stiff X–H vibrations make $`\lvert\mathbf F\rvert^2/m`$ large, so $`\Delta T_\mathrm{half}`$ is
several kelvin at 1 fs. The temperature $`T^*`$ of the slow modes (the one a configurational
thermometer or the molecular centres of mass measure) lies between the two:

```math
T^*=T_\mathrm{on}+\tfrac23\Delta T_\mathrm{half}=T_\mathrm{half}-\tfrac13\Delta T_\mathrm{half}.
```

The factor 2/3 comes from the shadow Hamiltonian of velocity Verlet to order $`\Delta t^2`$,

```math
\tilde H=H+\Delta t^2\Big[\tfrac1{12}\,\mathbf p\cdot\mathsf M^{-1}\,\nabla\nabla U\,\mathsf M^{-1}\mathbf p-\tfrac1{24}\,\nabla U\cdot\mathsf M^{-1}\nabla U\Big],
```

with $`\mathsf M`$ the diagonal mass matrix. Sampling its momenta at $`T^*`$ and using
$`\langle\partial^2U/\partial x_k^2\rangle=\langle(\partial U/\partial x_k)^2\rangle/k_BT^*`$ for every
coordinate gives $`2\langle K_\mathrm{on}\rangle=N_fk_BT^*-\tfrac{\Delta t^2}{6}\big\langle\sum_i\lvert\mathbf F_i\rvert^2/m_i\big\rangle`$,
which is the relation above (derivation in the
[V-3 README](https://github.com/mines-of-morja/UnitcellMD/blob/main/studies/2026-11-28_v3-thermo-consistency/README.md),
"Why").

A thermostat that holds the on-step kinetic energy at $`T_0`$ (the engine's and the bridge's
Nosé–Hoover chain) therefore leaves the slow modes at $`T_0+\tfrac23\Delta T_\mathrm{half}`$:
+3.6 K in the 1 M electrolyte box, +4.0 K in neat EMC and +6.1 K in water at 1 fs. A thermostat
on the half-step kinetic energy leaves them at $`T_0-\tfrac13\Delta T_\mathrm{half}`$.

## Measured (1 M M1 box, molecule-centre temperature from stored velocities)

| Arm | $`T_\mathrm{com}-T_\mathrm{on}`$ (K) | prediction (K) |
|---|---|---|
| NHC τ = 0.025 / 0.1 / 1 ps, 1 fs | 3.00 ± 0.31 / 3.40 ± 0.24 / 3.75 ± 0.33 | 3.60 |
| NVE, 1 fs (no thermostat) | 4.56 ± 0.32 | 3.57 |
| NHC τ = 0.1 ps, 0.5 fs | 1.72 ± 0.29 | 0.88 |
| Langevin BAOAB γ = 1 ps⁻¹, 1 fs | $`T_\mathrm{com}-T_0`$ = +0.22 ± 0.32 | 0 |
| NHC with target $`T_0-\tfrac23\Delta T_\mathrm{half}`$, 1 fs | $`T_\mathrm{com}-T_0`$ = +0.50 ± 0.49 | 0 |

- **The coupling strength plays no part:** −0.23 ± 0.16 K over τ = 0.025–1 ps (inverse-variance
  mean of the residual against the prediction).
- **The offset needs no thermostat:** NVE shows it too. It is a property of the integrator.
- **What decides is the definition of temperature the thermostat uses:** on-step kinetic energy
  (Nosé–Hoover) or the mid-step O operator (BAOAB, which thermostats the velocities between the two
  half drifts).
- **The density follows without a free parameter.** Predicted
  $`\rho(0.5\ \mathrm{fs})-\rho(1\ \mathrm{fs})`$ = +0.233 % (1 M) and +0.314 % (EMC), against the
  separately measured +0.227 ± 0.039 % and +0.308 ± 0.030 %.
- **Effect on transport.** A +3.4 K error on the slow modes raises D by
  $`\exp(E_a\Delta T/RT^2)-1`$ = 8–13 % at activation energies of 16–25 kJ/mol (293.15 K), and lowers
  η accordingly.
- **Still open:** NVE at 1 fs and NHC at 0.5 fs exceed the prediction by about +1 K each (3σ by
  their block errors), and the six NHC and NVE arms scatter twice as much as their errors allow.
  With the errors scaled, all agree. The protocols below do not rest on the 0.5 fs value.

## The barostat sees it too

OpenMM's Monte Carlo barostat accepts volume moves with the target $`T_0`$ and does not look at the
velocities ([Thermostats and barostats](Thermostats-and-Barostats#monte-carlo-barostat-gpu-backend)).
With the slow modes at $`T^*`$, it holds the true pressure at

```math
P_\mathrm{true}=P_0+\rho_\mathrm{mol}k_B\,(T^*-T_0),
```

+3.8 bar in the 1 M box and +28 bar in water at 1 fs. The CPU engine's molecular C-rescale uses
the centre-of-mass kinetic energy, which is at $`T^*`$, so it has no such term. A C-rescale on the
atomic on-step pressure (the CPU engine's earlier barostat) instead holds a true pressure about
$`N_fk_B\Delta T_\mathrm{half}/(3V)`$ above $`P_0`$, +127 bar in water
([Pressure and observables](Pressure-and-Observables#why-the-two-differ-at-a-finite-time-step)).
Predicted before the results were read, and measured on water (512 SPC/Fw, 1 fs, three seeds):

| Comparison | predicted | measured |
|---|---|---|
| GPU (MC barostat) − CPU (molecular C-rescale), density | +0.0013 g/cm³ | +0.0017 ± 0.0006 g/cm³ |
| CPU atomic − CPU molecular C-rescale, density | +0.0057 g/cm³ | +0.0052 g/cm³ |

So an apparent CPU–GPU density difference was this thermostat–barostat term, not a code
difference.

## Protocols (ADR 0020)

1. **Statics** (density, ΔH_vap, structure) at 1 fs: Langevin BAOAB, γ = 1 ps⁻¹, with the barostat.
   Its slow modes sit at $`T_0`$, so the barostat's $`T_0`$ is right. The displayed on-step
   temperature then reads $`T_0-\Delta T_\mathrm{half}`$ (about 287.8 K for 293.15 K), which is
   expected. Check: the 1 M density with BAOAB at 1 fs is 1.19822 ± 0.00036 g/cm³, +0.027 ± 0.047 %
   from the $`\Delta t\to0`$ extrapolation, so BAOAB at 1 fs gives the $`\Delta t\to0`$ density.
2. **Transport** (D, η, κ, t₊): NVT at the mean volume of a statics NPT run, velocity Verlet with
   the Nosé–Hoover chain (τ = 0.1 ps as Lehnert), with the target lowered to
   $`T_\mathrm{set}=T_0-\tfrac23\Delta T_\mathrm{half}`$ for a thermostat on the on-step kinetic
   energy, or raised to $`T_0+\tfrac13\Delta T_\mathrm{half}`$ for one on the half-step kinetic energy
   (OpenMM's own `NoseHooverIntegrator`, a "middle" leapfrog scheme; amendment of 2026-12-22).
   - $`\Delta T_\mathrm{half}`$ is measured on at least 20 frames with forces of the same system
     (1 M M1 box at 1 fs: $`T_\mathrm{set}`$ = 289.554 K for 293.15 K).
   - Every production run stores velocities. The molecule-centre temperature $`T_\mathrm{com}`$
     must be within 2 SE or 0.5 K of $`T_0`$, or the run is flagged.
   - The analysis always uses $`T_0`$, never the thermostat target.
   - Langevin is not used for transport: D came out 15–25 % lower with it in these tests (friction,
     perhaps partly the noise of 1 ns runs).
3. **Drude packages** run with OpenMM's `DrudeNoseHooverIntegrator`, a half-step scheme. Their
   targets are set from a measured $`T_\mathrm{com}`$ at the anchor state, not from the formula.

Comparisons with Lehnert's numbers keep in mind that their protocol (velocity Verlet at 1 fs,
Nosé–Hoover on the on-step kinetic energy, flexible bonds) carries the same +3.4 K on the slow
modes.

## Alternatives that were not taken

- **0.5 fs everywhere:** half the throughput.
- **X–H constraints:** a model change against the benchmark, and not enough on their own:
  constrained Nosé–Hoover arms still left the molecule centres 1.09 ± 0.34 K warm at 1 fs and
  5.14 ± 0.57 K at 2 fs.
- **A thermostat on $`\tfrac23K_\mathrm{half}+\tfrac13K_\mathrm{on}`$**, unbiased at
  $`\mathcal O(\Delta t^2)`$: a clean operator change, not built yet. It would replace the target
  shift.
