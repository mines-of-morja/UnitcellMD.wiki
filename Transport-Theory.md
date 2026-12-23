# Transport theory

This page states how `ucmd-analysis` turns trajectories into transport coefficients: self-diffusion,
Onsager coefficients, conductivity, transference numbers in several reference frames, salt
diffusion, Stefan–Maxwell diffusivities and shear viscosity. Trajectories are read in spec units
(nm, ps, amu, e, K); results are reported in SI (m²/s, S/m) and lab units (cm²/s, mS/cm). Every
coefficient carries a block standard error.

## Mean squared displacement

For a series $`x(t)`$ of $`N`$ equally spaced frames, the MSD averaged over all time origins is

```math
\mathrm{MSD}(m)=\frac{1}{N-m}\sum_{k=0}^{N-1-m}\lvert x(k+m)-x(k)\rvert^2 .
```

It is computed in $`O(N\log N)`$ as $`S_1(m)-2S_2(m)`$, with $`S_2`$ the autocorrelation by FFT
(Wiener–Khinchin) and $`S_1`$ a running sum (Calandrini et al. 2011). The positions are the
**molecular centres of mass**, unwrapped, in the **barycentric frame** (the system's centre of mass
subtracted).

## Self-diffusion

```math
D=\lim_{t\to\infty}\frac{\mathrm{MSD}(t)}{6t}.
```

The slope is fitted on a window where the motion is diffusive, checked by the local exponent

```math
\beta(t)=\frac{\mathrm d\ln\mathrm{MSD}}{\mathrm d\ln t}\approx1
```

(ballistic motion gives 2, caging less than 1). The default window is 10–50 % of the longest lag
of a block, as a fraction fixed before the analysis.

### Finite-size correction (Yeh–Hummer)

Hydrodynamic interactions with the periodic images slow diffusion in a box of edge $`L`$. For a cubic
box,

```math
D_\infty=D_\mathrm{PBC}+\frac{k_BT\,\xi}{6\pi\eta L},\qquad \xi=2.837297
```

(Yeh & Hummer, *J. Phys. Chem. B* 108, 15873 (2004)). The viscosity η is an input whose source is
recorded. Collective coefficients $`L_{ij}`$ are not corrected.

## Onsager coefficients

In linear irreversible thermodynamics the flux of species $`i`$ (molecules per area and time)
responds to the gradients of the (electro)chemical potentials per molecule of all species,
$`\mathbf J_i=\sum_jL_{ij}\,(-\nabla\tilde\mu_j)`$. The Green–Kubo / Einstein theory gives the
coefficients from equilibrium fluctuations. UnitcellMD uses the Einstein form of Fong et al.
(*Macromolecules* 53, 9503 (2020)), Eq. 3 of Lehnert 2025, in the barycentric frame:

```math
L_{ij}=\frac{1}{6k_BTV}\lim_{t\to\infty}\frac{\mathrm d}{\mathrm dt}
\Big\langle\sum_{a\in i}\Delta\mathbf r_a(t)\cdot\sum_{b\in j}\Delta\mathbf r_b(t)\Big\rangle ,
```

with $`\Delta\mathbf r_a(t)`$ the displacement of molecule $`a`$ over the lag $`t`$. $`L_{ij}`$ is symmetric,
in 1/(J m s). The cross MSD of two collective displacements $`A`$ and $`B`$ is evaluated as
$`\tfrac14[\mathrm{MSD}(A+B)-\mathrm{MSD}(A-B)]`$.

**Green–Kubo form** (a check of the implementation, not an independent estimate): with the species
currents $`\mathbf J_i(t)=\sum_{a\in i}\mathbf v_a(t)`$ in the barycentric frame (summed velocities,
not the flux above) and the collective displacements $`\Delta\mathbf R_i=\sum_{a\in i}\Delta\mathbf r_a`$,

```math
L_{ij}=\frac{1}{3k_BTV}\int_0^\infty\big\langle\mathbf J_i(0)\cdot\mathbf J_j(t)\big\rangle\,\mathrm dt,
\qquad
\frac{\mathrm d}{\mathrm dt}\langle\Delta\mathbf R_i\cdot\Delta\mathbf R_j\rangle=2\int_0^t\langle\mathbf J_i(0)\cdot\mathbf J_j(t')\rangle\,\mathrm dt' .
```

The value is the mean of the running integral over a plateau window fixed before the comparison;
the Einstein slope is refitted over the same window, so the two forms agree in the limit of
continuous sampling. It needs velocities in the trajectory at a fine stride.

## Conductivity and transference number

For a binary salt with charge numbers $`z_+`$, $`z_-`$:

```math
\kappa=e^2\sum_{ij}z_iz_jL_{ij}=e^2\big(z_+^2L_{++}+z_-^2L_{--}+2z_+z_-L_{+-}\big),
```

```math
t_+^\mathrm{COM}=\frac{z_+^2L_{++}+z_+z_-L_{+-}}{z_+^2L_{++}+z_-^2L_{--}+2z_+z_-L_{+-}} .
```

$`\kappa`$ does not depend on the reference frame; $`t_+`$ does (below).

**Nernst–Einstein and ionicity.** If ions moved independently, only the self terms would remain:

```math
\kappa_\mathrm{NE}=\frac{e^2}{Vk_BT}\sum_iN_iz_i^2D_i,\qquad
\text{ionicity}=\kappa/\kappa_\mathrm{NE}.
```

**Self–distinct decomposition.** Splitting each diagonal coefficient into the per-ion MSD (self)
and the cross terms $`a\ne b`$ (distinct),

```math
L_{ii}=\frac{N_iD_i}{k_BTV}+L_{ii}^d,\qquad
\kappa=\kappa_\mathrm{NE}+e^2\big(z_+^2L_{++}^d+z_-^2L_{--}^d+2z_+z_-L_{+-}\big)
```

exactly, block by block, with the same fit window. A negative distinct sum (ionicity below 1) means
that correlated ion motion lowers κ. Which term dominates distinguishes ion pairing ($`L_{+-}\gt 0`$)
from like-ion anticorrelation.

**Which charges.** $`z`$ are the formal charges (±1) unless `charges="scaled"`, in which case the
force field's (ζ-scaled) charges are used. A fixed-charge model with ζ = 0.75 propagates with
scaled charges; whether a reference evaluates κ with formal or scaled charges must be checked
before comparing.

## Reference frames for t₊

$`t_+`$ depends on the reference velocity. The experiments and papers that the project compares with
use different frames (ADR 0013):

| Frame | Reference velocity | Compared with |
|---|---|---|
| COM (barycentric) | mass-weighted mean velocity | other MD (Lehnert SI Table S5) |
| SOL (solvent) | mass-weighted velocity of EC + EMC as one solvent | Newman's $`t_+^0`$ (Landesfeind & Gasteiger 2019): the headline value |
| VOL (volume-average) | $`\sum_jc_j\nu_j\mathbf v_j`$ | electrophoretic NMR in a fixed-volume cell (Lehnert 2025) |

With species weights $`\Psi_j`$, $`\sum_j\Psi_j=1`$ (COM: mass fractions $`\omega_j`$; VOL: $`c_j\nu_j`$;
a single species $`s`$: $`\delta_{js}`$), the reference velocity is
$`\mathbf v_\Psi=\sum_j\Psi_j\mathbf v_j`$ and the transference number is linear in Ψ. With
electroneutrality and $`t_++t_-=1`$:

```math
t_+^\Psi=\sum_s\Psi_s\,t_+^{(s)}+\Psi_- ,
```

where $`t_+^{(s)}`$ is $`t_+`$ referred to the velocity of solvent $`s`$ alone (sum over the solvents).
Two special cases are used:

```math
t_+^\mathrm{SOL}=\frac{t_+^\mathrm{COM}-\omega_-}{\omega_0},\qquad
t_+^\mathrm{VOL}=c_0\nu_0\,t_+^\mathrm{SOL}+c_-\nu_- ,
```

with $`\omega_0`$ the solvent mass fraction and $`\omega_-`$ the anion's. The first relation is exact
for the mass-weighted solvent velocity, and it is a test in the code (SOL computed from
displacements equals it to 10⁻⁹, block by block). Applied to Lehnert's COM fit it reproduces their
SOL fit (0.3315 against 0.331). The second treats the solvents as one species, of volume fraction
$`c_0\nu_0`$, that moves with the mass-weighted solvent velocity, as the code does. For EC and EMC
this equals the volume-average velocity only if both solvents move together or have the same
partial specific volume.

**Partial molar volumes** come from a density fit $`\rho(c_e)`$ at fixed $`T`$, with
$`\rho'=\mathrm d\rho/\mathrm dc_e`$:

```math
\nu_0=\frac{M_0}{\rho-c_e\rho'},\qquad \nu_e=\frac{M_e-\rho'}{\rho-c_e\rho'} .
```

The split of $`\nu_e`$ into ions is extrathermodynamic. Convention A (central value) takes
$`\nu_+=-9`$ cm³/mol, the single-ion scale of Marcus & Hefter (2004), which includes
electrostriction; convention B ($`\nu_+=1.1`$ cm³/mol, the intrinsic volume) is the stated band.
The two differ by 0.010 in $`t_+^\mathrm{VOL}`$ at 1 M. A $`t_+`$ is never quoted without its frame.

## Salt diffusion coefficient

With the Onsager coefficients in the solvent-fixed frame, zero current, and
$`\mu_\mathrm{salt}=\mu_++\mu_-=2k_BT\ln(cf_\pm)`$, the salt flux is $`\mathbf J_\mathrm{salt}=-D_\pm\nabla c`$ with

```math
D_\pm=\frac{2k_BT\cdot\mathrm{TDF}}{c}\;
\frac{L_{++}^0L_{--}^0-(L_{+-}^0)^2}{L_{++}^0+L_{--}^0-2L_{+-}^0},
\qquad \mathrm{TDF}=1+\frac{\mathrm d\ln f_\pm}{\mathrm d\ln c},
```

$`c`$ the salt number concentration. For ideal uncorrelated ions ($`L_{ii}^0=cD_i/k_BT`$, $`L_{+-}^0=0`$,
TDF = 1) this reduces to the Nernst–Hartley value $`2D_+D_-/(D_++D_-)`$.

The trajectory gives $`L`$ in the barycentric frame. With the solvent merged into one mass-weighted
pseudo-species 0, the solvent-frame block is $`L^0=T\,L^M\,T^\top`$ with
$`T_{ij}=\delta_{ij}+\omega_j/\omega_0`$ for a 1:1 salt. Relative to the volume-average velocity,

```math
D_\pm^\mathrm{VOL}=(1-c_e\nu_e)\,D_\pm^\mathrm{SOL},
```

with $`c_e`$ the salt concentration in mol/cm³: 5.7 % at 1 M with $`\nu_e`$ = 56.8 cm³/mol. The
thermodynamic factor comes from
[structure factors](Structure-Thermodynamics-and-Spectra#thermodynamic-factor). Given one TDF per
block (as the campaign's state-point analysis `point` passes it; the CLI's `--tdf` takes one value),
$`D_\pm`$ uses that block's TDF, so its error and its correlation with $`L`$ are in the standard
error.

## Stefan–Maxwell diffusivities

For a multicomponent liquid (Li⁺, PF₆⁻, EC, EMC, …) the Stefan–Maxwell form describes transport
as a pairwise friction balance (Fong et al. 2020; Wheeler & Newman 2004). Species $`i`$ has number
density $`c_i`$, molecular mass $`M_i`$ and velocity $`\mathbf u_i`$ relative to the barycentre. In the
barycentric frame

```math
\mathbf J_i=c_i\mathbf u_i=\sum_jL_{ij}\,\mathbf f_j,\qquad \mathbf f_j=-\nabla\mu_j,\qquad \sum_iM_iL_{ij}=0,
```

and the Stefan–Maxwell equations read

```math
c_i\mathbf f_i=\sum_{j\ne i}K_{ij}(\mathbf u_i-\mathbf u_j),\qquad
K_{ij}=K_{ji}=\frac{k_BT\,c_ic_j}{c_T\,Đ_{ij}},\qquad c_T=\sum_ic_i .
```

Writing this as $`\mathbf f=F\mathbf J`$ gives $`F_{ij}=\delta_{ij}\sum_kK_{ik}/c_i^2-K_{ij}/(c_ic_j)`$,
with $`Fc=0`$ (a common velocity costs no friction). On the flux subspace $`\sum_iM_iJ_i=0`$ and with
Gibbs–Duhem $`\sum_ic_if_i=0`$, $`L`$ and $`F`$ are each other's inverse. The code inverts this exactly
(pseudo-inverse of $`L`$ plus the symmetric terms that $`Fc=0`$ fixes) and reads $`K_{ij}`$, hence
$`Đ_{ij}`$, from the off-diagonal of $`F`$. The measured $`L`$ is first symmetrized and projected onto
$`\sum_iM_iL_{ij}=0`$; how far it was from that constraint is reported. With $`n`$ species there are
$`n(n-1)/2`$ values. Solvent–solvent values are small differences of large numbers and noisy. Average
the frictions $`1/Đ_{ij}`$, not $`Đ_{ij}`$: $`Đ`$ has a pole where a coupling changes sign.

Validated on a round trip $`Đ\to L\to Đ`$, on a synthetic trajectory with prescribed $`Đ`$ whose $`L`$
is built by an independent route (recovered within 3 block errors), and by Green–Kubo against
Einstein for every $`L_{ij}`$.

## Shear viscosity

By Green–Kubo from the pressure tensor:

```math
\eta=\frac{V}{k_BT}\int_0^\infty\big\langle P_{ab}(0)\,P_{ab}(t)\big\rangle\,\mathrm dt ,
```

averaged over the five independent components of the traceless symmetric tensor:
$`P_{xy}`$, $`P_{xz}`$, $`P_{yz}`$, $`(P_{xx}-P_{yy})/2`$ and $`(P_{yy}-P_{zz})/2`$. In an isotropic fluid each
has the same correlation integral.

- **Input:** the thermo table with `pressure_tensor = true` (bar). With flexible bonds the fastest
  oscillation of the tensor is about 10 fs, so rows every 1–2 steps of 1 fs.
- **Integration** up to `max_lag_ps`. The running integral $`\eta(t)`$ is returned so that its
  plateau can be checked.
- **Errors:** η as mean ± SEM over blocks, each with its own correlation function. Several
  independent runs (6 × 1–2 ns per state point in the campaigns) are averaged.
- **Validity:** the study analysis (V-1) leaves out runs whose molecule-centre temperature fails
  the check of [Time step and temperature](Time-Step-and-Temperature#protocols-adr-0020);
  `ucmd-analyze viscosity` itself does not check it.

On the GPU the tensor comes from strain differences of the energy
([Pressure and observables](Pressure-and-Observables#pressure-on-the-gpu-adr-0022)). Water's
Green–Kubo η agrees with the published SPC/Fw value (Wu, Tepper, Voth 2006).

## Uncertainties

- **Block averaging.** The trajectory is split into $`n_b`$ blocks (default 5). Every coefficient is
  computed per block, with the block's own lags and mean volume, and reported as mean ± standard
  error, $`s/\sqrt{n_b}`$.
- **Replicas.** Independent runs with different seeds and packings are combined.
- **Fit-window sensitivity** is reported where it matters; windows are fixed before the comparison.
- Errors of the external inputs $`\nu_e`$ and $`\nu_+`$ are reported as separate parts (partial
  derivative × input error), not added in silently. The error of the viscosity used for Yeh–Hummer
  is not propagated.
- Cost: the Onsager cross terms are noisy. A $`t_+`$ to ±10 % needs about 300 ns per state point
  (estimate of 2026-11-28); Lehnert used 3 replicas of 40–160 ns of evaluated production.

## Validation of the analysis

- Synthetic tests with known answers: for uncorrelated random walkers $`L_{+-}\to0`$ and
  $`\kappa=\kappa_\mathrm{NE}`$; the FFT MSD against the direct sum, and the ballistic case.
- The RDF of an ideal gas is 1, and coordination numbers count the neighbours.
- Green–Kubo against Einstein for the Onsager coefficients and the full Stefan–Maxwell matrix.
- The frame algebra: $`t_++t_-=1`$ and the same κ in every frame; the exact $`t_+`$ of species moving
  at prescribed constant velocities; the published COM → SOL conversion.
