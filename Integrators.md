# Integrators

The engine solves Newton's equations on the potential-energy surface, optionally coupled to a heat
bath (NVT) and a pressure bath (NPT):

```math
m_i\ddot{\mathbf r}_i=\mathbf F_i+\text{(bath terms)}+\text{(constraint forces)},\qquad
\mathbf F_i=-\frac{\partial U}{\partial\mathbf r_i}.
```

One time step is a **composition of independent operators**. Thermostats, barostats and
constraints are operators of their own, never code inside velocity Verlet (architecture
invariant 10). Each can therefore be added, tested and replaced on its own.

| Symbol | Operator | Page |
|---|---|---|
| B | kick: velocities change by the forces | this page |
| A | drift: positions change by the velocities | this page |
| F | force evaluation (any provider) | [Force-provider contract](Force-Provider-Contract) |
| O | thermostat: velocities exchange energy with a bath | [Thermostats and barostats](Thermostats-and-Barostats) |
| P | barostat: cell, positions and velocities are rescaled | [Thermostats and barostats](Thermostats-and-Barostats#c-rescale-barostat) |
| S, R | constraint projections of positions (S) and velocities (R) | [Constraints and minimization](Constraints-and-Minimization) |
| COM | removal of the centre-of-mass velocity | this page |

## Operator splitting and velocity Verlet

For Hamiltonian dynamics the Liouville operator splits into a drift and a kick part,

```math
\mathrm iL=\mathrm iL_A+\mathrm iL_B,\qquad
\mathrm iL_A=\sum_i\mathbf v_i\cdot\frac{\partial}{\partial\mathbf r_i},\qquad
\mathrm iL_B=\sum_i\frac{\mathbf F_i}{m_i}\cdot\frac{\partial}{\partial\mathbf v_i}.
```

The symmetric Trotter factorization

```math
e^{\mathrm iL\Delta t}=e^{\mathrm iL_B\Delta t/2}\,e^{\mathrm iL_A\Delta t}\,e^{\mathrm iL_B\Delta t/2}+\mathcal O(\Delta t^3)
```

is velocity Verlet (Swope et al. 1982; Tuckerman, Berne, Martyna 1992):

```math
\begin{aligned}
\text{B:}\quad&\mathbf v_i^{n+1/2}=\mathbf v_i^n+\frac{\Delta t}{2m_i}\mathbf F_i^n\\
\text{A:}\quad&\mathbf r_i^{n+1}=\mathbf r_i^n+\Delta t\,\mathbf v_i^{n+1/2}\\
\text{F:}\quad&\mathbf F_i^{n+1}=\mathbf F_i(\mathbf r^{n+1})\\
\text{B:}\quad&\mathbf v_i^{n+1}=\mathbf v_i^{n+1/2}+\frac{\Delta t}{2m_i}\mathbf F_i^{n+1}
\end{aligned}
```

It is time-reversible, symplectic and second-order accurate. Because it is symplectic, it
conserves a nearby **shadow Hamiltonian** $`\tilde H=H+\mathcal O(\Delta t^2)`$ up to exponentially
small terms (exactly for a harmonic system). The error of $`K+U`$ therefore oscillates with bounded
amplitude instead of accumulating. For a harmonic oscillator of angular frequency $`\omega`$ started
at $`q=0`$ the relative amplitude is

```math
\frac{\max\lvert E-E_0\rvert}{E_0}=\frac{(\omega\Delta t)^2/4}{1-(\omega\Delta t)^2/4}\approx\frac{(\omega\Delta t)^2}{4},
```

and halving $`\Delta t`$ reduces it by a factor of 4. Both are acceptance tests of the engine
(within 5 % and $`4.0\pm0.2`$), together with reversibility (N steps, negate $`\mathbf v`$, N steps:
the start is recovered to 10⁻¹⁰) and a golden comparison with a NumPy transcription of the
predecessor code's integrator ([Validation](Validation#the-ladder)).

The shadow Hamiltonian has a physical consequence for flexible molecules at 1 fs: the
on-step kinetic temperature is not the temperature of the slow modes. See
[Time step and temperature](Time-Step-and-Temperature).

## The complete step

Square brackets mark operators that act only if configured; O(½) is the thermostat applied for
$`\Delta t/2`$.

**Velocity Verlet** (NVE, CSVR or Nosé–Hoover chain):

```
[O(½)]  B(½)  A(1)  [S]  [P]  F  B(½)  [O(½)]  [COM]  [R]
```

**Langevin BAOAB** (Leimkuhler & Matthews 2013, 2016):

```
B(½)  A(½)  [S]  O(1)  [R]  A(½)  [S]  [P]  F  B(½)  [COM]  [R]
```

As schemes, in fractions of $`\Delta t`$:

| Scheme | Step |
|---|---|
| velocity Verlet (NVE) | B(½) A(1) F B(½) |
| CSVR thermostat (Bussi 2007) | O(½) B(½) A(1) F B(½) O(½) |
| Langevin BAOAB (Leimkuhler–Matthews) | B(½) A(½) O(1) A(½) F B(½) |
| Nosé–Hoover chains (Martyna–Klein–Tuckerman) | O(½) B(½) A(1) F B(½) O(½), O = chain update (PLAN.md calls it N) |
| + RATTLE constraints | S after every A; R after O in BAOAB and after the last velocity change |
| + C-rescale barostat (Bernetti–Bussi 2020) | P every $`n_P`$ steps, between the last drift and F |

- The barostat acts between the last drift and the force evaluation, so the forces always belong
  to the scaled configuration.
- **COM** removes the centre-of-mass velocity every `remove_com_every` steps:
  $`\mathbf v_i\leftarrow\mathbf v_i-\sum_jm_j\mathbf v_j/M`$, with $`M`$ the total mass. The
  kinetic energy removed is not booked in the conserved quantity.
- **The step is atomic.** New positions, velocities, forces and cell are built in spare buffers
  and committed only after the whole step succeeded. On a provider error, the last completed state
  is written to an emergency checkpoint and the run stops.
- All reported velocities are **on-step** velocities $`\mathbf v(t_n)`$, at the same time as the
  positions.
- The GPU backend runs the same splittings as OpenMM `CustomIntegrator`s (CSVR is refused; Drude
  packages use OpenMM's `DrudeNoseHooverIntegrator`). OpenMM's Monte Carlo barostat and its COM
  removal act at the start of the step
  ([Thermostats and barostats](Thermostats-and-Barostats#monte-carlo-barostat-gpu-backend)).

## Degrees of freedom

```math
N_f=3N-N_\mathrm{constraints}-N_\mathrm{removed}.
```

$`N_\mathrm{removed}=3`$ when the centre-of-mass momentum is held at zero. That is always the case
except for Langevin dynamics without periodic COM removal, where the noise thermalizes the centre
of mass. With `remove_angular` (non-periodic systems only, not Langevin), 3 more are removed. $`N_f`$
is computed in exactly one place. (The predecessor code divided by $`3N`$ although translation and
rotation were removed, so its reported temperature for Ag₄ was low by a factor 2.)

## Initial conditions

With `[velocities]`, each Cartesian component is drawn from the Maxwell–Boltzmann distribution,

```math
v_{ia}\sim\mathcal N\big(0,\ k_BT/m_i\big),
```

from a seeded stream. The start velocities are then prepared in this order:

1. the centre-of-mass velocity is removed;
2. with `[velocities]`, they are scaled by $`\sqrt{T/T_\mathrm{kin}}`$, so the start temperature is
   exact;
3. with `remove_angular`, rigid rotation is removed;
4. with constraints, the velocity along every constraint is removed (R);
5. with `[velocities]` and step 3 or 4, they are scaled again.

The temperature reported at step 0 is then the requested $`T`$, except for Langevin dynamics: its
run counts the centre of mass (without periodic COM removal) and the rotation (with
`remove_angular`), 3 degrees of freedom each, that the start removed.

Rotation removal (non-periodic systems only), with $`\mathbf d_i=\mathbf r_i-\mathbf R`$:

```math
\mathbf L=\sum_im_i\,\mathbf d_i\times\mathbf v_i,\quad
\mathsf I=\sum_im_i\big(d_i^2\,\mathsf 1-\mathbf d_i\otimes\mathbf d_i\big),\quad
\boldsymbol\omega=\mathsf I^{-1}\mathbf L,\quad
\mathbf v_i\leftarrow\mathbf v_i-\boldsymbol\omega\times\mathbf d_i .
```

Rigid rotation lies along the constraint surface and constraint impulses carry no momentum, so
steps 1, 3 and 4 do not undo each other. Atoms on one line have only two rotational degrees of
freedom; `remove_angular` is refused for them.

Without `[velocities]`, the package velocities (or zero) are used unscaled. With Drude particles,
velocities are drawn for the atoms with their total mass, and the Drude particles start with their
core's velocity at their relaxed positions ([Drude polarization](Drude-Polarization#dynamics)).

## Time-step choice for the electrolyte

All bonds of the OPLS-AA electrolyte models are flexible, including X–H bonds. The project runs
them at **1 fs** (ADR 0017), the benchmark's step, after measuring the effect against 0.5 fs
(three seeds each):

| Quantity | Measured |
|---|---|
| density, 1 M box, 20 °C: ρ(0.5 fs) − ρ(1 fs) | +0.227 ± 0.039 % |
| density, neat EMC, 25 °C: ρ(0.5 fs) − ρ(1 fs) | +0.308 ± 0.030 % |
| configurational − kinetic temperature | +3.7 ± 0.5 K at 1 fs, +1.7 ± 0.9 K at 0.5 fs |
| self-diffusion at 0.5 fs against 1 fs | 6–13 % lower |

The origin of this band, and the thermostat protocols that remove its temperature part, are on
[Time step and temperature](Time-Step-and-Temperature). RATTLE constraints on X–H bonds exist
([Constraints and minimization](Constraints-and-Minimization)), but production stays flexible,
because the benchmark model has no constraints.
