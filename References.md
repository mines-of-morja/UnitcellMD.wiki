# References

The papers and resources that the methods, models and targets of UnitcellMD are based on, as cited
in the repositories. Reference values used in comparisons are tracked with their sources in the
project's literature ledger,
[`docs/research/summary/literature.json`](https://github.com/mines-of-morja/UnitcellMD/blob/main/docs/research/summary/literature.json).

## Targets and experimental data

- L. Lehnert et al., *J. Electrochem. Soc.* 172, 050523 (2025), doi:10.1149/1945-7111/add381, and
  its supplementary information. The first reproduction target.
- M. Gruber, D. Rutz, F. Hofmann, A. Weber, *J. Electrochem. Soc.* 173, 120518 (2026),
  doi:10.1149/1945-7111/ae7d5b. The held-out prediction target (LiPF₆ in EC:DMC:EMC + VC).
- J. Landesfeind, H. A. Gasteiger, *J. Electrochem. Soc.* 166, A3079 (2019). Transport, density and
  thermodynamic factor of LiPF₆ in EC:EMC.
- E. R. Logan et al., *J. Electrochem. Soc.* 165, A21 (2018), doi:10.1149/2.0271802jes. Viscosity
  tables of carbonate electrolytes (Tables II–V), the viscosity reference.
- E. R. Logan, E. M. Tonita, K. L. Gering, J. R. Dahn, *J. Electrochem. Soc.* 165, A3350 (2018).
  The Advanced Electrolyte Model against measured η and κ; the Logan paper Lehnert cites, with the
  EC:EMC data as figures only.
- Ringsby et al., *J. Electrochem. Soc.* 168, 080501 (2021). The set-up Lehnert adapted.
- A. Rahman, *Phys. Rev.* 136, A405 (1964). Liquid argon; the first validation case.

## Force fields

- W. L. Jorgensen, J. Tirado-Rives, *J. Comput. Chem.* 26, 1689 (2005); L. S. Dodda et al.,
  *Nucleic Acids Res.* 45, W331 (2017) and *J. Phys. Chem. B* 121, 3864 (2017). OPLS-AA and
  LigParGen with 1.14·CM1A-LBCC charges.
- J. L. Banks et al., *J. Comput. Chem.* 26, 1752 (2005). OPLS as used by Lehnert.
- K. P. Jensen, W. L. Jorgensen, *J. Chem. Theory Comput.* 2, 1499 (2006). Li⁺.
- J. N. Canongia Lopes, A. A. H. Pádua, *J. Phys. Chem. B* 108, 16893 (2004); CL&P database
  (github.com/paduagroup/clandp). PF₆⁻.
- C. Caleman et al., *J. Chem. Theory Comput.* 8, 61 (2012). OPLS-AA atom types of EC (model M1).
- C. Wang, Q. Wu, *npj Comput. Mater.* 12, 248 (2026), doi:10.1038/s41524-026-02118-6. OPLS&Pol, the
  polarizable Drude form and parameters.
- G. Lamoureux, B. Roux, *J. Chem. Phys.* 119, 3025 (2003). Drude oscillators in MD.
- Y. Wu, H. L. Tepper, G. A. Voth, *J. Chem. Phys.* 124, 024503 (2006). SPC/Fw water.
- H. J. C. Berendsen, J. R. Grigera, T. P. Straatsma, *J. Phys. Chem.* 91, 6269 (1987). SPC/E water.
- I. V. Leontyev, A. A. Stuchebrukhov, *Phys. Chem. Chem. Phys.* 13, 2613 (2011),
  doi:10.1039/c0cp01971b; B. J. Kirby, P. Jungwirth, *J. Phys. Chem. Lett.* 10, 7531 (2019),
  doi:10.1021/acs.jpclett.9b02652. Electronic continuum correction.
- Y. Marcus, G. Hefter, *Chem. Rev.* 104, 3405 (2004). Partial molar volumes of ions.

## Integration, thermostats, barostats, constraints, minimization

- W. C. Swope, H. C. Andersen, P. H. Berens, K. R. Wilson, *J. Chem. Phys.* 76, 637 (1982).
- M. Tuckerman, B. J. Berne, G. J. Martyna, *J. Chem. Phys.* 97, 1990 (1992).
- G. Bussi, D. Donadio, M. Parrinello, *J. Chem. Phys.* 126, 014101 (2007). CSVR.
- G. J. Martyna, M. E. Tuckerman, D. J. Tobias, M. L. Klein, *Mol. Phys.* 87, 1117 (1996).
  Nosé–Hoover chains.
- B. Leimkuhler, C. Matthews, *Appl. Math. Res. Express* 2013, 34; *Proc. R. Soc. A* 472, 20160138
  (2016). BAOAB, with constraints.
- M. Bernetti, G. Bussi, *J. Chem. Phys.* 153, 114107 (2020). C-rescale.
- H. C. Andersen, *J. Comput. Phys.* 52, 24 (1983). RATTLE.
- J. Guénolé et al., *Comput. Mater. Sci.* 175, 109584 (2020). FIRE 2.0.
- D. J. Wales, J. P. K. Doye, *J. Phys. Chem. A* 101, 5111 (1997). Lennard-Jones cluster minima.
- G. Marsaglia, W. W. Tsang, *ACM Trans. Math. Softw.* 26, 363 (2000). Gamma sampler.

## Electrostatics

- U. Essmann et al., *J. Chem. Phys.* 103, 8577 (1995). Smooth particle-mesh Ewald.
- M. Neumann, *Mol. Phys.* 50, 841 (1983). Dielectric constant from dipole fluctuations.

## Transport and thermodynamics

- K. D. Fong et al., *Macromolecules* 53, 9503 (2020); code github.com/kdfong/transportcoefficients-MSD.
  Onsager coefficients from MSDs; Stefan–Maxwell conventions.
- J. Newman, N. P. Balsara, *Electrochemical Systems*, 4th ed. Transference frames, partial molar
  volumes, concentrated-solution theory.
- I.-C. Yeh, G. Hummer, *J. Phys. Chem. B* 108, 15873 (2004). Finite-size correction of diffusion.
- Gee et al. (2011, PMC3141341), Eq. 10; Cheng, *J. Chem. Phys.* 157, 121101 (2022), Eqs. 12–19;
  Wang, Savoj, Ahmed, Cheng, "Chemical potentials from structure factors: II" (2026, preprint
  arXiv 2608.30060), Eqs. 17–24. Kirkwood–Buff and structure-factor routes to the thermodynamic
  factor.
- Kilchert et al., *PCCP* 25, 25965 (2023); Fang et al., *Chem. Sci.* 14, 5332 (2023). Reference
  frames of transference numbers.
- R. W. Impey, P. A. Madden, I. R. McDonald, *J. Phys. Chem.* 87, 5071 (1983). Residence times.
- V. Calandrini et al., *Collection SFN* 12, 201 (2011). MSD by FFT.

## Spectroscopy

- K. Joll, P. Schienbein, K. M. Rosso, J. Blumberger, *Nat. Commun.* 15, 8192 (2024), Eq. 9;
  W. Chen, M. Sharma, R. Resta, G. Galli, R. Car, *Phys. Rev. B* 77, 245114 (2008), Eq. 1. IR
  absorption from the charge current, the harmonic approximation.
- D. A. Long, *The Raman Effect*, Wiley (2002). Isotropic and anisotropic Raman intensities.

## Formats and software

- P. de Buyl, P. H. Colberg, F. Höfling, *Comput. Phys. Commun.* 185, 1546 (2014). H5MD.
- OpenMM 8.6.1 (validation oracle) and, in the GPU backend's images, OpenMM 8.3 (OpenCL) and 8.5
  (HIP); ASE (i-PI clients); Packmol (packing); RDKit;
  Psi4 1.9.1 (quantum chemistry, in Docker); rustfft, libm, rayon (engine).
- The predecessor code: NeNePo_builder, https://github.com/PyProgMo/NeNePo_builder (MIT).
