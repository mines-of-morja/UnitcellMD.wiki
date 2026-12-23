# Structure, thermodynamics and spectra

The non-transport part of `ucmd-analysis`: liquid structure and ion association, the thermodynamic
factor, thermodynamic quantities, and vibrational spectra. Transport coefficients are on
[Transport theory](Transport-Theory).

## Radial distribution functions and coordination

For atom groups $`a`$ and $`b`$, $`g_{ab}(r)`$ is the histogram of minimum-image pair distances
(any reduced triclinic cell, through fractional coordinates), normalized by the ideal-gas pair
density of each frame's volume:

```math
g_{ab}(r)=\frac{\big\langle\#\lbrace(i,j):\ r\le r_{ij}\lt r+\Delta r\rbrace\big\rangle}{\langle N_{ab}/V\rangle\,\tfrac43\pi\big[(r+\Delta r)^3-r^3\big]},
```

with $`N_{ab}`$ the number of pairs $`(i,j)`$ with $`i\in a`$, $`j\in b`$, $`i\ne j`$, and
$`\langle\cdot\rangle`$ the average over frames. The coordination number up to a cutoff $`r_c`$ is

```math
n_{ab}(r_c)=4\pi\rho_b\int_0^{r_c}g_{ab}(r)\,r^2\,\mathrm dr ,
```

with $`\rho_b`$ the number density of $`b`$. Contact cutoffs default to the first minimum of $`g(r)`$ and
are always reported. Atom groups are written `MOLECULE:ELEMENT[:BONDS]`, e.g. `EC:O:1` for the
carbonyl oxygen of EC (the oxygen with one bond).

## Ion association, solvation shells, residence times

Each molecule is represented by one atom: Li for Li⁺, P for PF₆⁻, the carbonyl O for a carbonate.
Two molecules are in contact when these atoms are closer than $`r_\mathrm{cut}`$.

- **Clusters.** Cations and anions are the nodes of a graph whose edges are cation–anion contacts.
  Each connected component is a cluster $`(n_+,n_-)`$ with charge $`n_+z_++n_-z_-`$: free ions, contact
  pairs (1,1), triple ions (2,1) and (1,2), larger aggregates. Reported: the fraction of ions in
  each cluster type, in charged clusters (which carry current) and free.
- **Shell composition.** For each Li⁺ the number of contacts with each partner group, and the
  populations of the combinations, e.g. "EC:O:1=2 EMC:O:1=1 PF6:P=1".
- **Residence times.** With $`h_{ij}(t)=1`$ while cation $`i`$ and partner $`j`$ are in contact:
  - intermittent correlation $`C_I(t)=\langle h(0)h(t)\rangle/\langle h\rangle`$ (contacts that break
    and reform count);
  - continuous survival $`C_C(t)`$: the fraction of contact time that stays unbroken for at least
    $`t`$, after gaps up to $`t^*`$ are filled (Impey, Madden & McDonald 1983);
  - τ is where $`C`$ falls to $`1/e`$; if it has not fallen within the longest lag, τ is reported as a
    lower bound.

## Thermodynamic factor

The thermodynamic factor of a binary salt (Newman's normalisation, 1 at infinite dilution) is

```math
\mathrm{TDF}=1+\frac{\mathrm d\ln f_\pm}{\mathrm d\ln c}\qquad\text{(fixed }T,\ p\text{ and solvent ratio)},
```

with $`f_\pm`$ the mean molar activity coefficient (Landesfeind & Gasteiger 2019, Eq. 5). Lehnert
2025 define it with the chemical potential of the neutral salt, so their TDF is twice Newman's.
Experiments measure $`a=\mathrm{TDF}\,(1-t_+)`$, so the like-for-like test of an MD TDF is $`a(c)`$ with
the model's own $`t_+^\mathrm{SOL}`$.

**Route: partial structure factors at small k** (Kirkwood–Buff theory in reciprocal space; Cheng
2022, Wang et al. 2026). From molecular centres of mass, on the reciprocal lattice of the mean box
and in scaled coordinates (so NPT runs can be used):

```math
S_{\alpha\beta}(k)=\frac{\langle\rho_\alpha(\mathbf k)\,\rho_\beta(-\mathbf k)\rangle}{\sqrt{N_\alpha N_\beta}},\qquad
\rho_\alpha(\mathbf k)=\sum_{a\in\alpha}e^{\mathrm i\mathbf k\cdot\mathbf r_a}.
```

$`k\to0`$ itself is never sampled (the particle number is fixed in the box), so the limit is taken
from fits linear in $`k^2`$, weighted by the number of modes: of each $`1/S_{\alpha\beta}`$ alone
(scalar form) or of the inverse matrix, $`S^{-1}=C_0+k^2C_2`$ (Ornstein–Zernike matrix form, the
default). For charged species kept apart, the bare-Coulomb form is
$`S^{-1}=C_0+k^2C_2+\mathbf w\mathbf w^\top\kappa^2/(\mathbf w^\top\mathbf w\,k^2)`$, with
$`\mathbf w=\sqrt{x}\,z`$ ($`x`$ the number fractions, $`z`$ the charges) and $`\kappa^2`$ a fitted
screening constant.

The species are {ions together, solvent 1, solvent 2, …}; cation and anion form one species with
density $`c_1=2c_e`$. The fluctuation matrix at $`k\to0`$ is
$`B_{\alpha\beta}=\langle\delta N_\alpha\delta N_\beta\rangle/V=\sqrt{c_\alpha c_\beta}\,S^0_{\alpha\beta}`$.
With $`A=B^{-1}`$, $`\mathbf u=A\mathbf c`$ and $`w=\mathbf c\cdot\mathbf u`$:

```math
\mathrm{TDF}_m=c_1\Big(A_{11}-\frac{u_1^2}{w}\Big),\qquad
\bar V_\alpha=\frac{u_\alpha}{w},\qquad
\mathrm{TDF}=\frac{\mathrm{TDF}_m}{1-c_1\bar V_1}.
```

$`\mathrm{TDF}_m`$ is the derivative by molality, TDF by molarity; for one solvent this is Gee et al.
2011, Eq. 10. By-products are the partial molar volumes of the salt and of each solvent.

**The solvents are never lumped.** Lumping EC and EMC lets their ratio relax around the ions, which
is a different derivative and biased low as soon as the ions prefer either solvent (on a toy
matrix, 0.85 instead of 1.03).

**Validation state.** The binary Lennard-Jones mixture of Cheng 2022 passed; it tests the
normalisation, the $`k\to0`$ fit and the sampling, not the TDF of a non-ideal mixture. The
NaCl/SPC/E target was cancelled. No electrolyte target has passed yet, so electrolyte TDFs are
reported as unvalidated. Blocks shorter than five (default) relaxation times of the slowest density
mode at the smallest $`k`$ are refused.

## Thermodynamic quantities

**Density** from NPT: $`\rho=\langle M_\mathrm{total}/V\rangle`$, the mean of the per-frame density.

**Enthalpy of vaporization** per mole of molecules, from a liquid run with $`N`$ molecules and a
gas-phase run of one molecule (non-periodic, thermostatted):

```math
\Delta H_\mathrm{vap}=\langle U_\mathrm{gas}\rangle-\frac{\langle U_\mathrm{liq}\rangle}{N}+RT .
```

$`RT`$ is $`p\Delta V`$ for an ideal gas with the liquid volume neglected; intramolecular energy cancels
to the extent it is the same in both phases. No polarization correction is applied; a reference
that applies one is compared with the correction added on our side. Both phases must use the same
thermostat scheme ([Time step and temperature](Time-Step-and-Temperature)).

**Static dielectric constant** from the fluctuation of the total dipole of the **neutral**
molecules, $`\mathbf M=\sum_\mathrm{mol}\sum_iq_i\mathbf r_i`$, with Ewald/PME's conducting boundaries
(Neumann 1983):

```math
\varepsilon=1+\frac{\langle M^2\rangle-\langle\mathbf M\rangle^2}{3\varepsilon_0\langle V\rangle k_BT}.
```

Ions are left out: their contribution grows with time (it is the current, part of the
conductivity) and has no static fluctuation. Water needs several ns to converge.

**Equation of state.** The isothermal compressibility follows from NPT volume fluctuations,
$`\kappa_T=\langle\delta V^2\rangle/(k_BT\langle V\rangle)`$; the thermal expansion from
$`\rho(T)`$. Neither is a function of `ucmd-analysis`; study scripts compute them.

**Conductivity models of Gruber et al. 2026.** Because MD predicts $`c`$, η, ρ and σ at every state
point, the parameters of the paper's two empirical models can be fitted to simulated numbers and
compared with the paper's fit to experiment. Here σ is the conductivity (κ on
[Transport theory](Transport-Theory#conductivity-and-transference-number)), in the paper's units: σ in
mS/cm, $`c`$ in mol/L, η in mPa s, ρ in g/cm³, $`K_a`$ in L/mol.

- density-corrected Walden (DCW): $`\log_{10}\sigma=A+\alpha\log_{10}(c/\eta)+\gamma\log_{10}\rho`$;
- mass action: $`K_a=(1-\alpha_d)/(\alpha_d^2c)`$, $`\sigma=\Lambda_\infty\,c\,\alpha_d\,\eta^{-\alpha_W}`$,
  with the dissociation degree $`\alpha_d=(-1+\sqrt{1+4K_ac})/(2K_ac)`$. With the free-Li⁺ fraction
  of the simulation as $`\alpha_d`$, this gives an MD association constant $`K_a^\mathrm{MD}`$.

## Vibrational spectra

All spectra use the same core: an unbiased autocorrelation by zero-padded FFT, a one-sided Hann
taper, and a cosine transform normalized so that $`(1/2\pi)\int S\,\mathrm d\omega=C(0)`$. Wavenumbers
are $`\tilde\nu=\omega/(2\pi c)`$.

**Vibrational density of states.** For atoms $`g`$, the mass-weighted velocity autocorrelation
$`C_g(t)=\sum_{a\in g}m_a\langle\mathbf v_a(0)\cdot\mathbf v_a(t)\rangle`$ is transformed to the
two-sided $`S_g(\tilde\nu)`$. Reported is

```math
g_g(\tilde\nu)=\frac{2c\,S_g(\tilde\nu)}{k_BT},\qquad \int_0^\infty g_g(\tilde\nu)\,\mathrm d\tilde\nu=3n_g ,
```

the classical degrees-of-freedom count, by equipartition. No mean is subtracted from the velocities:
an atom's block-mean velocity is its displacement over the block divided by the block length, and
removing it would remove part of $`g(\tilde\nu\to0)`$, which carries the self-diffusion.

**Infrared absorption.** The cell dipole of ions in a periodic box is ill-defined, but its time
derivative, the charge current $`\mathbf J(t)=\sum_aq_a\mathbf v_a`$, is not. With
$`\omega^2\langle MM\rangle(\omega)=\langle JJ\rangle(\omega)`$ (integration by parts of the dipole
autocorrelation):

```math
\alpha(\tilde\nu)\,n(\tilde\nu)=\frac{\beta\,S_J(\tilde\nu)}{6c\,\varepsilon_0V}
=\frac{\beta}{3c\,\varepsilon_0V}\int_0^\infty\langle\mathbf J(0)\cdot\mathbf J(t)\rangle\cos(\omega t)\,\mathrm dt ,
\qquad \beta=\frac{1}{k_BT},
```

and the frequency-dependent conductivity $`\sigma(\tilde\nu)=\beta S_J(\tilde\nu)/(6V)`$, whose
low-frequency end is the ionic conduction. Molecular dipoles that relax more slowly than the
longest lag add to it there; the output compares $`\sigma(0)`$ with the Green–Kubo κ of the ionic
currents on the same blocks. This classical expression already contains the
harmonic quantum correction (Chen et al. 2008), so no extra factor is applied. $`n(\omega)`$ is taken
constant, so the reported quantity is $`\alpha n`$. For a Drude package the trajectory holds cores
with charges $`q'`$ only, so its IR is the fixed-charge IR of those charges.

**Raman.** From a time series of the system polarizability tensor $`\boldsymbol\alpha(t)`$ (built from
QM polarizability derivatives per molecule), with $`\bar\alpha=\mathrm{Tr}\,\boldsymbol\alpha/3`$ and
$`\boldsymbol\beta=\boldsymbol\alpha-\bar\alpha\mathsf 1`$:

```math
I_\mathrm{iso}\leftarrow\langle\delta\bar\alpha(0)\,\delta\bar\alpha(t)\rangle,\qquad
I_\mathrm{VH}\leftarrow\tfrac1{10}\langle\mathrm{Tr}\,\delta\boldsymbol\beta(0)\,\delta\boldsymbol\beta(t)\rangle,\qquad
I_\mathrm{VV}=I_\mathrm{iso}+\tfrac43I_\mathrm{VH}.
```

The harmonic column multiplies by $`\beta\hbar\omega/(1-e^{-\beta\hbar\omega})`$. Li⁺-bound and free
solvent molecules are separated with a fixed membership per block. The Raman assembly waits for
the polarizable model, because the fixed-charge bands neither sit at the measured positions nor
shift on Li⁺ binding.
