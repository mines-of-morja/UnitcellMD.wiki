# Thermostats and barostats

Thermostats (operator O) and the barostat (operator P) are composed with velocity Verlet by
operator splitting ([Integrators](Integrators)). Each one accumulates the energy it exchanges with
its bath, so every run reports a **conserved quantity** whose drift measures the integration
error. Run-file keys: `[thermostat]` and `[barostat]`
([Specification](Specification#run-configuration-runtoml)).

## Canonical targets

In the canonical ensemble the kinetic energy of $`N_f`$ degrees of freedom has

```math
\langle K\rangle=\tfrac12N_fk_BT,\qquad \mathrm{Var}(K)=\tfrac12N_f(k_BT)^2 .
```

Both are acceptance tests for every thermostat. The tests use argon-mass particles: 100 harmonic
oscillators for CSVR, and 64 particles in quartic traps joined by springs into a ring for the
Nosé–Hoover chain and Langevin BAOAB.

## CSVR: canonical sampling through velocity rescaling

Bussi, Donadio, Parrinello, *J. Chem. Phys.* 126, 014101 (2007). With the coupling time $`\tau`$
(`tau_ps`), the kinetic energy follows the stochastic differential equation

```math
\mathrm dK=(\bar K-K)\frac{\mathrm dt}{\tau}+2\sqrt{\frac{K\bar K}{N_f\,\tau}}\,\mathrm dW_t,
\qquad\bar K=\tfrac12N_fk_BT .
```

Over an interval $`\delta`$ ($`\Delta t/2`$ in the step) it is resampled **exactly**. With
$`c=e^{-\delta/\tau}`$, $`R_1\sim\mathcal N(0,1)`$ and $`S\sim\chi^2(N_f-1)`$:

```math
K'=K+(1-c)\left[\frac{\bar K\,(R_1^2+S)}{N_f}-K\right]+2R_1\sqrt{\frac{c\,(1-c)\,K\bar K}{N_f}},
\qquad
\mathbf v_i\leftarrow\sqrt{K'/K}\;\mathbf v_i .
```

The scale factor is taken positive, as in GROMACS. Nothing happens if $`K=0`$. The heat
$`\Delta K_\mathrm O=K'-K`$ of every application is booked in the conserved quantity. The
$`\chi^2`$ deviate $`S`$ is drawn as $`2\,\Gamma\big((N_f-1)/2\big)`$ with Marsaglia–Tsang's gamma
sampler.

## Nosé–Hoover chains

Martyna, Tuckerman, Tobias, Klein, *Mol. Phys.* 87, 1117 (1996). A chain of $`M`$ thermostat
variables with positions $`\xi_j`$ and velocities $`\nu_j`$ (`chain_length` $`M`$, default 3,
allowed 1–10):

```math
\begin{aligned}
\dot{\mathbf v}_i&=\mathbf F_i/m_i-\nu_1\mathbf v_i,\\
\dot\nu_j&=G_j-\nu_j\nu_{j+1}\quad(j\lt M),\qquad\dot\nu_M=G_M,\\
\dot\xi_j&=\nu_j,
\end{aligned}
```

```math
G_1=\frac{2K-N_fk_BT}{Q_1},\qquad
G_j=\frac{Q_{j-1}\nu_{j-1}^2-k_BT}{Q_j}\quad(j\ge2),
```

with the thermostat masses

```math
Q_1=N_fk_BT\tau^2,\qquad Q_{j\ge2}=k_BT\tau^2 .
```

This is LAMMPS's `fix nvt` with Tdamp = τ, so Lehnert's 100 fs damping is `tau_ps = 0.1`.

**Integration.** The chain is propagated over $`\delta=\Delta t/2`$ in one pass, without further
sub-steps (no inner multiple time stepping), with the five-stage, fourth-order Suzuki–Yoshida
composition,

```math
w_1=w_2=w_4=w_5=\frac1{4-4^{1/3}},\qquad w_3=1-4w_1 .
```

For each stage $`s=1,\dots,5`$, with $`t=w_s\delta`$:

1. $`\nu_M\leftarrow\nu_M+\tfrac t2G_M`$;
2. for $`j=M-1`$ down to 1: $`\nu_j\leftarrow\nu_je^{-t\nu_{j+1}/4}`$, then
   $`\nu_j\leftarrow\nu_j+\tfrac t2G_j`$, then $`\nu_j\leftarrow\nu_je^{-t\nu_{j+1}/4}`$;
3. $`\lambda\leftarrow\lambda\,e^{-t\nu_1}`$ and $`K\leftarrow K\,e^{-2t\nu_1}`$;
4. $`\xi_j\leftarrow\xi_j+t\,\nu_j`$ for all $`j`$;
5. for $`j=1`$ up to $`M-1`$: the same three operations as in 2;
6. $`\nu_M\leftarrow\nu_M+\tfrac t2G_M`$.

Each $`G_j`$ uses the current values. After the five stages the particle velocities are multiplied
by the accumulated factor $`\lambda`$ (initially 1).

**Extended-system energy:**

```math
U_\mathrm{bath}=\sum_{j=1}^M\tfrac12Q_j\nu_j^2+N_fk_BT\,\xi_1+k_BT\sum_{j=2}^M\xi_j .
```

The chain variables go into the checkpoint, so restarts stay bitwise identical.

## Langevin dynamics (BAOAB)

With the friction $`\gamma`$ (`friction_per_ps`):

```math
\mathrm d\mathbf v_i=\frac{\mathbf F_i}{m_i}\mathrm dt-\gamma\,\mathbf v_i\,\mathrm dt
+\sqrt{\frac{2\gamma k_BT}{m_i}}\,\mathrm d\mathbf W_i .
```

The O operator is the exact Ornstein–Uhlenbeck solution over a full step, with
$`c=e^{-\gamma\Delta t}`$ and $`\mathbf R_i`$ three independent standard normal numbers:

```math
\mathbf v_i\leftarrow c\,\mathbf v_i+\sqrt{(1-c^2)\frac{k_BT}{m_i}}\;\mathbf R_i .
```

BAOAB places the O step in the middle of the drift, which gives very accurate configurational
sampling: for a harmonic oscillator it samples the positions exactly. With constraints, R follows
O, and the heat taken up in O is the change of the kinetic energy **along the constraint
surface**,

```math
\Delta K_\mathrm O=K\big(\mathcal R\,\mathbf v_\mathrm{after\ O}\big)-K\big(\mathcal R\,\mathbf v_\mathrm{before\ O}\big),
```

with $`\mathcal R`$ the velocity projection. Noise along the constraints is removed again and is not
heat. `langevin` requires `integrator = "langevin-baoab"` and vice versa.

The project uses BAOAB with $`\gamma=1`$ ps⁻¹ for static properties (density, ΔH_vap, structure),
because its mid-step O operator puts the slow modes at the target temperature at 1 fs. It is not
used for transport: diffusion coefficients came out 15–25 % lower with it in the time-step tests
([Time step and temperature](Time-Step-and-Temperature#protocols-adr-0020)).

## C-rescale barostat

Isotropic stochastic cell rescaling, Bernetti & Bussi, *J. Chem. Phys.* 153, 114107 (2020). With
$`\ell=\ln V`$, isothermal compressibility $`\beta_T`$ (`compressibility_per_bar`), coupling time
$`\tau_P`$ (`tau_ps`) and target pressure $`P_0`$ (`pressure_bar`):

```math
\mathrm d\ell=-\frac{\beta_T}{\tau_P}\left(P_0-p_\mathrm{int}-\frac{k_BT}{V}\right)\mathrm dt
+\sqrt{\frac{2k_BT\,\beta_T}{V\,\tau_P}}\,\mathrm dW_t .
```

Every $`n_P`$ steps (`every`, default 10) one Euler–Maruyama step over $`\delta=n_P\Delta t`$ is made:

```math
\Delta\ell=-\frac{\beta_T}{\tau_P}\left(P_0-p_\mathrm{int}-\frac{k_BT}{V}\right)\delta
+\sqrt{\frac{2k_BT\,\beta_T\,\delta}{V\,\tau_P}}\;R,\qquad R\sim\mathcal N(0,1).
```

$`p_\mathrm{int}`$ is the **molecular** pressure of the state at the start of the step
([Pressure and observables](Pressure-and-Observables#molecular-pressure)); its kinetic part is that
of the group centres of mass only. $`T`$ is the thermostat's temperature; a barostat without a
thermostat is refused.

With $`\mu=e^{\Delta\ell/3}`$ the cell matrix $`\mathbf h`$, the drifted positions and the
half-kicked velocities are rescaled. Atoms connected by bonds or constraints are moved with their
group's centre of mass $`\mathbf R_G`$ (velocity $`\mathbf V_G`$), so molecular geometry is
unchanged:

```math
\mathbf h\leftarrow\mu\,\mathbf h,\qquad
\begin{aligned}
\text{atom in a group }G:\quad&\mathbf r_i\leftarrow\mathbf r_i+(\mu-1)\mathbf R_G,&
\mathbf v_i\leftarrow\mathbf v_i+(\mu^{-1}-1)\mathbf V_G,\\
\text{unconnected atom}:\quad&\mathbf r_i\leftarrow\mu\,\mathbf r_i,&
\mathbf v_i\leftarrow\mathbf v_i/\mu .
\end{aligned}
```

- **Ensemble independence.** In the Bernetti–Bussi equation $`\beta_T/\tau_P`$ multiplies both the
  drift and the noise variance, so the stationary distribution does not depend on $`\beta_T`$ or
  $`\tau_P`$; their ratio sets only how fast the volume relaxes. The project uses
  $`\beta_T=4.5\times10^{-5}`$ bar⁻¹ and $`\tau_P=1`$ ps as coupling settings. The models' own
  compressibilities from volume fluctuations, $`\kappa_T=\langle\delta V^2\rangle/(k_BT\langle V\rangle)`$,
  are 4.4–6.1 × 10⁻⁵ bar⁻¹.
- The $`k_BT/V`$ term assumes the centre-of-mass momentum is removed. If it is kept, the mean
  volume of an ideal gas of $`N`$ particles is too large by $`(N+2)/(N+1)`$; this was measured.
- The new cell is committed only after a successful force evaluation (double buffering).
- Only isotropic coupling is implemented; `coupling = "anisotropic"` is refused. Anisotropic
  coupling waits for a crystal or interface system.
- Why molecular scaling: atomic scaling followed by constraint projection broke the energy
  bookkeeping (17.5 kJ/mol against 0.16 kJ/mol for a stiff bond); molecular scaling gives
  0.012 kJ/mol. The molecular pressure also has no time-step bias from bond vibrations
  ([Pressure and observables](Pressure-and-Observables#why-the-two-differ-at-a-finite-time-step)).

Validation: argon density under C-rescale agrees with OpenMM's Monte Carlo barostat to −0.15 %
(1.0 combined standard errors), volume fluctuations within 2 %.

## Monte Carlo barostat (GPU backend)

The OpenMM backend replaces C-rescale by OpenMM's `MonteCarloBarostat`, which samples the same
NPT ensemble. It takes `pressure_bar` and `every` from `[barostat]`; $`\tau_P`$ and $`\beta_T`$ do
not enter. It acts at the start of the step (OpenMM's convention). It proposes a volume change
$`V\to V'`$ that scales the centres of the $`N_\mathrm{mol}`$ molecules and accepts it with
probability

```math
\min\big(1,\,e^{-\Delta\mathcal W/k_BT_0}\big),\qquad
\Delta\mathcal W=\Delta U+P_0\,\Delta V-N_\mathrm{mol}k_BT_0\ln(V'/V).
```

The acceptance uses the target temperature $`T_0`$ (the thermostat's), not a measured kinetic
energy, and the move does not scale velocities (checked in OpenMM 8.6.1). When the slow modes run
warmer than $`T_0`$, at $`T^*`$ (flexible bonds at 1 fs with an on-step thermostat), it holds the
true pressure at $`P_0+\rho_\mathrm{mol}k_B(T^*-T_0)`$, with $`\rho_\mathrm{mol}`$ the number
density of molecules: +3.8 bar in the 1 M box, +28 bar in water
([Time step and temperature](Time-Step-and-Temperature#the-barostat-sees-it-too)). For Drude
particles, the barostat must never change a core–Drude vector
([Drude polarization](Drude-Polarization#barostats-and-drude-particles)).

## The conserved quantity

The column `conserved_energy_kjmol` monitors the accuracy of the integration:

```math
H=K+U+\begin{cases}0&\text{NVE}\\
U_\mathrm{bath}&\text{Nosé–Hoover chain}\\
-\sum\Delta K_\mathrm{O}&\text{CSVR, Langevin}\end{cases}
\ \ +\ \ \Big[P_0V-W_\mathrm{baro}\Big]_\text{NPT}
```

- $`\Delta K_\mathrm O`$ is the change of kinetic energy made by one application of the thermostat.
- $`W_\mathrm{baro}`$ accumulates, for every barostat move, $`\Delta K+P_0\,\Delta V+\Delta U`$.
  $`\Delta U`$ is estimated by the trapezoid rule from the virial conjugate to the molecular scaling,
  before and after the move:

```math
\Delta U\approx-\tfrac12\big(\mathrm{tr}\,\mathsf W_\mathrm{mol}^\mathrm{before}
+\mathrm{tr}\,\mathsf W_\mathrm{mol}^\mathrm{after}\big)\,\frac{\Delta\ell}3 .
```

A one-sided estimate drifts strongly for molecules with stiff bonds (+88 or −97 kJ/mol/ps in the
electrolyte, depending on the end used); the trapezoid rule removes this. With the LJ tail
correction $`H`$ cannot be exactly conserved at changing volume (see [Potential-energy model](Potential-Energy-Model#long-range-dispersion-tail-correction)).

On the GPU backend the column holds only $`K+U`$, plus $`U_\mathrm{bath}`$ for the chain and
$`P_0V`$ under NPT. It has no heat term for Langevin and no barostat work, so it is not conserved
there ([Engine](Engine#the-openmm-backend)).

The predecessor code noted that "E_kin + E_pot diverges with Berendsen". That is expected: every
thermostat exchanges energy with a bath. The conserved quantity is the check that answers it.

## Which thermostat for which purpose

| Purpose | Protocol (ADR 0020) |
|---|---|
| statics: density, ΔH_vap, structure | Langevin BAOAB, $`\gamma=1`$ ps⁻¹, with the barostat (CPU: C-rescale, GPU: Monte Carlo) |
| transport: D, η, κ, t₊ | NVT at the mean NPT volume, velocity Verlet + Nosé–Hoover chain, τ = 0.1 ps, target lowered by $`\tfrac23\Delta T_\mathrm{half}`$; velocities stored; molecule-centre temperature checked |
| Drude packages | OpenMM's dual Nosé–Hoover, `DrudeNoseHooverIntegrator` (core–Drude centres of mass and other atoms at T, core–Drude relative motion at $`T_D\approx1`$ K); targets set from a measured molecule-centre temperature, not from the $`\Delta T_\mathrm{half}`$ formula (ADR 0020, review of 2026-12-22) |

The reasons are on [Time step and temperature](Time-Step-and-Temperature).
