# Constraints and minimization

## Holonomic constraints (RATTLE)

Constraints fix distances that belong to a model (rigid water from a GROMACS `[ settles ]`,
published results computed with constrained bonds) or that a protocol adds (all bonds to H, made
by `ucmd-build constrain`). Each constraint $`c`$ fixes the distance between atoms $`i`$ and $`j`$ in
the minimum image, with $`\mathbf r_{ij}=\mathbf r_i-\mathbf r_j`$,

```math
\sigma_c=\lvert\mathbf r_{ij}\rvert^2-d_c^2=0 .
```

The algorithm is RATTLE (Andersen, *J. Comput. Phys.* 52, 24 (1983)), solved iteratively
(Gauss–Seidel, in package order, single-threaded so that results stay bitwise reproducible), with
inverse masses $`w_i=1/m_i`$ and relative tolerance $`10^{-10}`$. A constraint that does not converge
within 1000 iterations is an error that names the constraint. A state that already satisfies the
constraints is left bit for bit unchanged.

### Positions (operator S)

After a drift of duration $`\delta`$ ($`\Delta t`$, or $`\Delta t/2`$ in BAOAB), with
$`\mathbf r^0_{ij}`$ the bond vector at the start of that drift, iterate over all constraints with
$`\big\lvert\lvert\mathbf r_{ij}\rvert-d_c\big\rvert\gt 10^{-10}d_c`$:

```math
g=\frac{d_c^2-r_{ij}^2}{2\,(w_i+w_j)\,\mathbf r_{ij}\cdot\mathbf r_{ij}^0},\qquad
\Delta\mathbf r_i=+g\,w_i\,\mathbf r_{ij}^0,\qquad\Delta\mathbf r_j=-g\,w_j\,\mathbf r_{ij}^0,
```

```math
\mathbf r\leftarrow\mathbf r+\Delta\mathbf r,\qquad\mathbf v\leftarrow\mathbf v+\Delta\mathbf r/\delta .
```

### Velocities (operator R)

The time derivative of the constraint requires $`\mathbf r_{ij}\cdot\mathbf v_{ij}=0`$. Iterate with

```math
\kappa=\frac{\mathbf r_{ij}\cdot\mathbf v_{ij}}{(w_i+w_j)\,r_{ij}^2},\qquad
\mathbf v_i\leftarrow\mathbf v_i-\kappa\,w_i\,\mathbf r_{ij},\qquad
\mathbf v_j\leftarrow\mathbf v_j+\kappa\,w_j\,\mathbf r_{ij},
```

until $`\lvert\mathbf r_{ij}\cdot\mathbf v_{ij}\rvert\le10^{-10}\,d_c\cdot(1\ \mathrm{nm/ps})`$.

### Place in the step

- Velocity Verlet with NHC or CSVR: `O(½) B(½) A(1) S F B(½) O(½) R`. Thermostat scaling preserves
  $`\mathbf v_{ij}\cdot\mathbf r_{ij}=0`$; the final R handles COM removal and rounding.
- Langevin BAOAB: S after each A(½), R after O and at the end of the step (constrained BAOAB of
  Leimkuhler & Matthews, *Proc. R. Soc. A* 472, 20160138 (2016)).
- Start: the package positions are projected (S) and the generated velocities projected (R). A
  correction above 1 % of a constraint length is an error: the package geometry does not fit its
  constraints.
- Barostat: every group of atoms connected by bonds or constraints is scaled by its centre of mass,
  so no constraint is disturbed by a volume move ([Thermostats and barostats](Thermostats-and-Barostats#c-rescale-barostat)).
- Each constraint removes one degree of freedom from $`N_f`$.

### Instantaneous constraint forces and the constraint virial

Differentiating the constraint twice gives, with $`\mathbf a_i=(\mathbf F_i+\mathbf g_i)/m_i`$ and
$`\mathbf g_i`$ the total constraint force on $`i`$,

```math
\lvert\mathbf v_{ij}\rvert^2+\mathbf r_{ij}\cdot(\mathbf a_i-\mathbf a_j)=0 .
```

Each constraint exerts $`+\lambda_c\mathbf r_{ij}`$ on $`i`$ and $`-\lambda_c\mathbf r_{ij}`$ on $`j`$; the
multipliers $`\lambda_c`$ are solved from this linear system. The constraint virial,

```math
\mathsf W_c=\sum_c\mathbf r_{ij}\otimes\lambda_c\mathbf r_{ij},
```

is computed from the instantaneous forces of the state, independently of the integrator, and added
to the provider virial. (An estimate from the final velocity stage caught only half the
centripetal force in BAOAB: rigid dimers gave 130.8 bar against 98.2 bar exact.)

**Check:** an ideal gas of rigid dimers has $`\langle P\rangle=N_\mathrm{mol}k_BT/V`$ exactly; the
atomic kinetic pressure alone would give $`\tfrac53N_\mathrm{mol}k_BT/V`$ (three translational and two
rotational degrees of freedom per molecule), and the constraint virial must remove the difference.
Measured: the atomic pressure with $`\mathsf W_c`$ equals the molecular pressure at every step to
1.5 × 10⁻¹⁵; Langevin $`P=98.25\pm0.23`$ bar against 98.18 bar exact.

### Evidence

| Test | Result |
|---|---|
| rigid dimers and triangles in NVE | every constraint to 10⁻¹⁰ after every step; energy to 10⁻⁴ over 20 000 steps at 2 fs |
| bitwise restart with constraints | pass |
| OpenMM bridge with RATTLE in its CustomIntegrators | same start, both backends agree to 3.8 × 10⁻⁷ kJ/mol over 200 fs |
| FIRE with constraints | a rigid dimer reaches the analytic constrained minimum |

SETTLE (analytic rigid water) and angle constraints are not implemented; RATTLE converges for
water in a few iterations.

## Energy minimization (FIRE 2.0)

A freshly packed box has overlapping atoms and forces of order 10⁴ kJ mol⁻¹ nm⁻¹. `ucmd minimize`
relaxes it with FIRE 2.0 (Guénolé et al., *Comput. Mater. Sci.* 175, 109584 (2020)), the fast
inertial relaxation engine, with a semi-implicit Euler integrator at fixed cell. It works with
any force provider, ML and QM included.

```sh
ucmd minimize run.toml --out minimized.ucsys [--max-force F] [--max-steps N]
```

It uses the package and providers of `run.toml` and writes a **new package** with provenance
(start and end energy, max |F|, steps). If it does not converge, it exits non-zero and writes
nothing.

Below, $`\mathbf v`$ and $`\mathbf F`$ are $`3N`$-component vectors. Convergence:
$`\max_i\lvert\mathbf F_i\rvert\le F_\mathrm{tol}`$ (default 100 kJ mol⁻¹ nm⁻¹). At every
iteration, with the power $`\mathcal P=\mathbf F\cdot\mathbf v`$:

1. **If $`\mathcal P\gt 0`$:** count a downhill step. After more than $`N_\mathrm{delay}`$ consecutive
   ones, $`\Delta t\leftarrow\min(\Delta t f_\mathrm{inc},\Delta t_\mathrm{max})`$ and
   $`\alpha\leftarrow\alpha f_\alpha`$.
2. **Else:** count an uphill step. From iteration $`N_\mathrm{delay}`$ on, set $`\alpha=\alpha_0`$,
   and $`\Delta t\leftarrow\Delta t f_\mathrm{dec}`$ unless this falls below
   $`\Delta t_\mathrm{min}`$. Move back half a step, $`\mathbf r\leftarrow\mathbf r-\tfrac12\Delta t\,\mathbf v`$,
   and set $`\mathbf v=0`$.
3. Kick: $`\mathbf v_i\leftarrow\mathbf v_i+\Delta t\,\mathbf F_i/m_i`$.
4. Mix: $`\mathbf v\leftarrow(1-\alpha)\,\mathbf v+\alpha\,\lvert\mathbf v\rvert\,\hat{\mathbf F}`$.
5. Move: $`\mathbf r\leftarrow\mathbf r+s\,\Delta t\,\mathbf v`$, with
   $`s=\min\big(1,\ d_\mathrm{max}/(\Delta t\max_i\lvert\mathbf v_i\rvert)\big)`$.
6. Evaluate $`U`$ and $`\mathbf F`$.

| $`\Delta t_0`$ | $`\Delta t_\mathrm{max}`$ | $`\Delta t_\mathrm{min}`$ | $`N_\mathrm{delay}`$ | $`f_\mathrm{inc}`$ | $`f_\mathrm{dec}`$ | $`\alpha_0`$ | $`f_\alpha`$ | $`d_\mathrm{max}`$ |
|---|---|---|---|---|---|---|---|---|
| 0.001 ps | $`10\,\Delta t_0`$ | $`0.02\,\Delta t_0`$ | 20 | 1.1 | 0.5 | 0.25 | 0.99 | 0.01 nm |

It stops without converging after 10 000 iterations (default) or more than 2000 consecutive
uphill steps. With constraints, the forces are projected onto the constraint manifold, S follows
every move, and R acts on the FIRE velocity.

**Tests:** the LJ₇ and LJ₁₃ clusters reach their known global minima, −16.505384 ε and
−44.326801 ε (Wales & Doye 1997); the packed 7036-atom electrolyte goes from
max |F| ≈ 1.7 × 10⁴ to below 100 kJ mol⁻¹ nm⁻¹.

No engine minimizes a package with Drude particles. Such a package takes the positions of its
minimized fixed-charge twin (`ucmd-build positions`), and the Drude particles are relaxed at the
start of the run ([Drude polarization](Drude-Polarization#dynamics)).
