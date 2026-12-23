# Builder (`ucmd-builder`)

The builder prepares molecular liquids and electrolytes as spec-conformant system packages:
molecules in, packed and parameterized periodic boxes out. It never runs MD. Repository:
[ucmd-builder](https://github.com/mines-of-morja/ucmd-builder). Language: Python (RDKit,
Packmol, PySide6 for the GUI).

## Design

- **Headless first** (design decision D9). A library, a CLI and a declarative recipe come first;
  the GUI edits recipes and calls the library. An agent can test it, and it works on clusters
  without a display.
- **Deterministic.** The same recipe and seed give the same package, byte for byte apart from the
  timestamp. The provenance stores the recipe, versions, seeds and parameter sources.
- **Validated output.** Every package is checked with the spec's reference validator before it is
  written.

## Recipes (`build.toml`)

A recipe describes the system: components, where their force-field parameters come from,
composition or counts, box, packing and seed. Example (1 M LiPF₆ in EC:EMC 3:7 w:w, as in Lehnert
2025):

```toml
format = "ucmd-build"
version = "0.1"
name = "lipf6-ec-emc-1M"
seed = 20261112

[forcefield]
source = "library"
set = "opls-aa-carbonates"

[composition]
salt = ["Li", "PF6"]
solvent = { EC = 0.3, EMC = 0.7 }
basis = "mass"                       # or "volume", with solvent densities
molarity_mol_L = 1.0                 # or molality_mol_kg
solvent_molecules = 500              # or ion_pairs
density_g_cm3 = { value = 1.2, source = "…" }

[[component]]
name = "Li"
molecule = { smiles = "[Li+]" }
charge_scale = 0.75

# … PF6, EC (molecule = { library = "EC" }), EMC (SMILES) …

[packing]
method = "packmol"
tolerance_nm = 0.2
```

Molecules come from SMILES, the library, or files (XYZ, MOL, SDF, PDB via RDKit). Angles and
dihedrals are generated from the bond graph; the canonical atom order is the template order.

## Composition calculator

`ucmd-build compose RECIPE` turns a concentration, a solvent ratio, a size and a density into
molecule counts and a box. Solvent mole fractions follow from mass fractions $`w_s`$ and molar
masses $`M_s`$ (or volume fractions $`\phi_s`$ with densities $`\rho_s`$):

```math
x_s=\frac{w_s/M_s}{\sum_{s'}w_{s'}/M_{s'}}\qquad\text{or}\qquad x_s=\frac{\phi_s\rho_s/M_s}{\sum_{s'}\phi_{s'}\rho_{s'}/M_{s'}} .
```

Given the number of solvent molecules (split by largest remainder), their total mass
$`m_\mathrm{solv}`$, the salt mass $`m_\mathrm{salt}=M_++M_-`$, the target molarity $`c`$ and the density
ρ, the number of ion pairs follows from $`c=n/V`$ and $`V=(m_\mathrm{solv}+n\,m_\mathrm{salt})/\rho`$:

```math
n_\mathrm{pairs}=\frac{c\,m_\mathrm{solv}}{\rho-c\,m_\mathrm{salt}} ,
```

or $`n_\mathrm{pairs}=b\,m_\mathrm{solv}`$ for a molality $`b`$. The counts are rounded, and the result
reports the concentration, molality and solvent fractions actually achieved, and the cubic box
edge $`L=(m_\mathrm{total}/\rho)^{1/3}`$. For the recipe above: 47 ion pairs, 168 EC, 332 EMC, 7036
atoms, matching Lehnert's Table S1.

## Packing

- **Packmol** (from its official PyPI wheel), called with a seed and a tolerance in its periodic
  mode (`pbc`), so that the tolerance also holds for pairs across a periodic boundary.
- A built-in **random-insertion packer** for tests.
- A **minimum-distance check under periodic boundaries** after packing. Molecules are exported
  whole (unwrapped).
- The packed box has overlaps of order 10⁴ kJ mol⁻¹ nm⁻¹ in force, so it is minimized by the engine
  (`ucmd minimize`) before dynamics.

## Force-field sources

| Source | What |
|---|---|
| `library` | curated data sets with a citation for every value, stored as printed in the source and converted once: `opls-aa-carbonates` (ADR 0009), `water-spcfw`, `argon-rahman1964`, `nacl-jc-spce` |
| `gromacs-top` | imports GROMACS `.top`/`.itp` (LigParGen, ATB, ACPYPE/GAFF, OpenFF Interchange, CHARMM-GUI); the recipe must cite the file's source |
| `opls-pol` | the polarizable OPLS&Pol model as published (Wang & Wu 2026) for EC, EMC, DMC, Li⁺, PF₆⁻; writes Drude sites (spec 0.2.0). Molecules the paper does not cover are refused, and so are species pairs without a printed $`K_\mathrm{LJ}`$ unless the recipe gives one with a reason |
| `qm-pol` | the QM-recalibrated polarizable parameters (stage R1, in progress) |

Every source passes a test kit (`ucmd_builder.forcefield.testkit.check_source`): the canonical
order is preserved and every atom has a type and a charge; every interaction is parameterized; the
net charge equals the formal charge (the ζ scaling of ions is a separate step afterwards, recorded
in the provenance); sanity ranges catch unit mix-ups; every result has a citation; two calls give
identical results. A separate test checks that the same parameters reach the same package through
`library` and through `gromacs-top`.

## Commands

```
ucmd-build build RECIPE -o PACKAGE [--force]   recipe → validated system package
ucmd-build compose RECIPE                      composition calculator: counts, box, achieved values
ucmd-build sources                             installed force-field sources (plug-ins)
ucmd-build library [--set NAME]                data sets and templates of the `library` source
ucmd-build xyz PACKAGE -o FILE.xyz             extended XYZ (Å) for OVITO, VMD, Jmol, ase gui
ucmd-build constrain PACKAGE -o OUT            copy with every X–H bond constrained at r0 (a model change)
ucmd-build positions PACKAGE --from SOURCE -o OUT --note WHY [--match names|graph]
                                               copy with the positions and cell of SOURCE
ucmd-build check PACKAGE                       validate a package (ucmd-spec)
ucmd-build gui [PATH ...]                      the GUI (needs the `gui` extra; see below)
```

`positions` makes start states that a recipe cannot. No engine minimizes a package with Drude
particles, so a polarizable package takes the positions of its minimized fixed-charge twin
(`--match names`), or of another model's equilibrated box (`--match graph`: atoms matched per
molecule type by element and bond graph). The model stays the package's own; every bond must lie
within 0.02 nm of its $`r_0`$ afterwards, and the provenance records the source's hash, the matching
and the note.

## The GUI

```sh
./start-gui.sh                          # from any directory
./start-gui.sh examples/lp57-1M.toml    # a recipe, a package (*.ucsys) or a finished run
```

- **Left panel:** components and counts. **Centre:** 3D view (PySide6 + pyvistaqt): element colours
  and radii, bonds, cell and periodic images; 10k–50k atoms stay interactive. **Right panel:**
  properties of the selection. **Bottom:** validation messages and log.
- The recipe model is the single source of truth; every edit is a recipe change through an undo
  stack.
- **Run…** starts a short local run of the exported package: the GUI calls the `ucmd` binary as an
  external program (its path from the machine profile), shows temperature and energies live from
  the thermo table, and plays the H5MD trajectory afterwards. **Open run…** shows any finished run.
- A queue page reads the job queue's state over HTTP, read-only (ADR 0016), and result tables of
  studies are shown in the GUI.
- The GUI talks to the engine only through its CLI and the spec'd files, so architecture invariant
  2 holds.

## Planned (B1b, B2b)

Crystals (CIF import, supercells, reduction to the spec cell form, site-based types and charges),
Wigner sampling of harmonic normal modes for initial conditions (reimplemented from the
predecessor code's equations, $`\langle Q^2\rangle=1/(2\omega\tanh(\omega/2k_BT))`$,
$`\langle P^2\rangle=\omega/(2\tanh(\omega/2k_BT))`$ in mass-weighted atomic units), LAMMPS data
export, and the complete GUI (file and SMILES input, crystal workflow, validator highlighting).
