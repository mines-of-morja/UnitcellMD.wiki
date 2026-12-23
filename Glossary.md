# Glossary

| Term | Meaning |
|---|---|
| **ADR** | architecture decision record, `docs/decisions/NNNN-title.md`: one decision, its context and consequences |
| **amu** | the mass unit of UnitcellMD, defined as g/mol, so that 1 amu nm² ps⁻² = 1 kJ/mol |
| **BAOAB** | a splitting of Langevin dynamics (kick, drift, Ornstein–Uhlenbeck, drift, kick) with accurate configurational sampling (Leimkuhler & Matthews) |
| **barycentric frame** | the centre-of-mass frame of the whole system; Onsager coefficients are computed in it |
| **block error** | standard error of the mean over $`n_b`$ blocks of a trajectory (default 5) |
| **bridge** | `ucmd-bridge`, the Python package in `ucmd-engine/bridge` that runs a model on OpenMM |
| **C-rescale** | stochastic cell rescaling barostat (Bernetti & Bussi 2020) |
| **canonical order** | atom order components → instances → template atoms, used by every array and output |
| **CL&P** | the Canongia Lopes–Pádua force field for ionic liquids; source of the PF₆⁻ parameters |
| **CM1A-LBCC** | semi-empirical charge model used by LigParGen, scaled by 1.14 for liquids |
| **COM, SOL, VOL** | reference frames for t₊: centre of mass, solvent velocity, volume-average velocity |
| **conserved quantity** | $`H=K+U`$ plus the integrated bath and barostat work; its drift measures integration error |
| **CSVR** | canonical sampling through velocity rescaling, the Bussi–Donadio–Parrinello thermostat |
| **Đ_ij** | Stefan–Maxwell diffusivity of the species pair (i, j) |
| **D±** | Fickian salt diffusion coefficient of a binary salt |
| **DCW** | density-corrected Walden model of conductivity (Gruber et al. 2026) |
| **Drude oscillator / particle** | a charged auxiliary particle on a harmonic spring to an atom's core, representing electronic polarizability |
| **EC, EMC, DMC, PC, VC, FEC, MP** | ethylene carbonate, ethyl methyl carbonate, dimethyl carbonate, propylene carbonate, vinylene carbonate, fluoroethylene carbonate, methyl propionate |
| **ECC** | electronic continuum correction: ion charges scaled by $`1/\sqrt{\varepsilon_\mathrm{el}}`$ |
| **eNMR** | electrophoretic NMR, which measures ion mobilities in a fixed-volume cell |
| **extended order** | atoms in canonical order, then one Drude particle per polarizable atom |
| **FIRE** | fast inertial relaxation engine, the minimizer (version 2.0) |
| **gate** | the end of a phase: the author approves what was built on the evidence |
| **Green–Kubo** | transport coefficients as time integrals of equilibrium current autocorrelations |
| **H5MD** | an HDF5 layout standard for MD data; the trajectory format |
| **i-PI** | a socket protocol for exchanging positions and forces between a dynamics server and force clients |
| **κ (kappa), σ** | ionic conductivity (both symbols are used; σ as in Gruber et al. 2026) |
| **K_LJ** | OPLS&Pol's per-species-pair scaling of the Lennard-Jones well depth |
| **L_ij** | Onsager transport coefficient of species i and j |
| **LigParGen** | web server that generates OPLS-AA parameters with 1.14·CM1A-LBCC charges |
| **M0, M1** | the fixed-charge OPLS-AA models: M0 with every solvent from LigParGen (ADR 0009); M1 with EC from Caleman 2012 (ADR 0014; the control arm) |
| **machine profile** | per-machine TOML file with threads, paths, executables and the GPU backend |
| **molecular pressure** | the pressure conjugate to a scaling of molecular centres of mass; drives the barostat |
| **NeNePo** | negative–neutral–positive pump–probe spectroscopy; NeNePo_builder is the predecessor code |
| **NHC** | Nosé–Hoover chain thermostat |
| **oracle** | OpenMM, used as an independent reference for validation only |
| **OPLS-AA, OPLS&Pol** | the OPLS all-atom force field; its polarizable Drude extension (Wang & Wu 2026) |
| **PME** | smooth particle-mesh Ewald summation |
| **provider** | anything that returns energy, forces and virial for a configuration |
| **R0, R1, R2** | parameter stages of the polarizable model: published, recalibrated from our QM, fully QM-derived |
| **RATTLE** | constraint algorithm for positions (SHAKE step) and velocities |
| **RESP** | restrained electrostatic potential fit of atomic charges to a QM potential |
| **SAPT** | symmetry-adapted perturbation theory: QM interaction energies split into electrostatics, exchange, induction, dispersion |
| **shadow Hamiltonian** | the modified energy that a symplectic integrator conserves exactly |
| **study** | one folder answering one question with many runs (ADR 0011) |
| **system package** | `*.ucsys` directory: `system.json`, `positions.npy`, optional `velocities.npy` |
| **t₊** | cation transference number: the fraction of current carried by the cation in a given frame |
| **TDF** | thermodynamic factor, $`1+\mathrm d\ln f_\pm/\mathrm d\ln c`$ |
| **Thole screening** | damping of the interaction of two induced dipoles at short range |
| **Tang–Toennies damping** | damping function applied to the Li⁺ charge–dipole terms |
| **trial** | a contested choice decided by running both options against a test fixed in advance |
| **ucmd** | the engine binary |
| **virial** | $`\mathsf W=-\partial E/\partial\boldsymbol\varepsilon`$, the strain derivative of the energy |
| **Yeh–Hummer correction** | finite-size correction of self-diffusion coefficients in periodic boxes |
| **ζ (zeta)** | ion charge scaling factor of fixed-charge electrolyte models |
