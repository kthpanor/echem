# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this repository is

The source of the **eChem book**, an online textbook on quantum chemistry and molecular spectroscopy, published at https://kthpanor.github.io/echem/. It is built with Jupyter Book 2 (MyST). Nearly all content lives in Jupyter notebooks (`.ipynb`) that mix theory text (Markdown + LaTeX) with runnable Python examples, mostly using VeloxChem.

## Commands

- Environment: `conda env create -f echem.yml` (or `echem_windows.yml`), then `conda activate echem`. This installs jupyter-book, veloxchem, multipsi, adcc, gator/respondo, xtb, dftd4, openmm, rdkit, py3Dmol and others.
- Live local preview: `jupyter-book start`, then open http://localhost:3000/. It reloads as pages are edited.
- Static build (what CI runs): `jupyter-book build --html`. Output goes to `_build/html`, which is gitignored.

There are no tests and no linter. Pushing to `master` triggers `.github/workflows/` to build and deploy to GitHub Pages. CI does **not** execute notebooks, so the cell outputs saved in each `.ipynb` are exactly what gets published. After you change a code cell, re-run the notebook (for example with `jupyter nbconvert --to notebook --execute --inplace <nb>`) so its stored outputs stay correct, unless the cell is tagged `skip-execution`.

## Structure

- `myst.yml` defines the table of contents and site config. A new page shows up only once you add it to the `toc` here. The book has these parts: `docs/elec_struct` (ground states), `docs/mol_struct` (structure and dynamics), `docs/spec_prop` (spectroscopy and properties), `docs/env` (environment models), and `docs/tutorials`.
- Chapters follow a parent/child pattern. A parent notebook (for example `wave_function_theory.ipynb` or `xray.ipynb`) is an overview page, and its children are the sections.
- Page URLs come from the file name alone (the folder is dropped and `_` becomes `-`), so file names must be unique across the whole book. Use brief, descriptive lowercase names with underscores that reflect the page content.
- `img/` holds static figures in a flat folder (no subdirectories). Notebooks reference them with relative paths such as `../../img/foo.svg`.
- `data/<page>/` holds input and precomputed result files, in a folder named after the notebook that uses them (for example `data/born_oppenheimer/`). Note that `.gitignore` excludes `*.h5`, `*.xyz`, `*.pdb`, `*.log`, `*.top`, `*.gro`, `*.itp` and `*.pot`, so new data files of those types must be force-added.
- `docs/references.bib` is the single BibTeX file for the book.
- `README.md` contains the style directives (cell tags, images, links, citations). Further conventions are listed below.

## Authoring conventions

New book-wide conventions agreed during editing go into this section as terse lines, committed with the work that prompted them, so they reach all authors and machines.

- Cell tags control rendering: `remove-input`, `remove-output`, `remove-cell`, `hide-cell`/`hide-input`/`hide-output`, `skip-execution`, `raises-exception`.
- Expensive calculations appear as static text or as a `skip-execution` cell, with precomputed results loaded from `data/`. A smaller hidden check (`remove-cell`) can verify that the code works.
- Molecule visualizations normally go in a `remove-input` cell using py3Dmol at 400x300, with `viewer.setViewStyle({"style": "outline", "width": 0.05})` and `viewer.setStyle({"stick":{},"sphere": {"scale":0.25}})`.
- Import aliases: `veloxchem as vlx`, `numpy as np`, `matplotlib.pyplot as plt`, `multipsi as mtp`, `py3Dmol as p3d`, `adcc`, `gator`.
- Variable names: `molecule = vlx.Molecule.read_xyz_string(...)`, `basis = vlx.MolecularBasis.read(...)`, `scf_results = scf_drv.compute(...)`.
- In new or edited code, write matrix products and tensor contractions with `np.einsum` rather than `@`, with index labels that match the equations. Use `optimize=True` for three or more operands. Do not convert existing `@` code that is otherwise untouched.
- MyST syntax: put a link target `(sec:name)=` above a heading and link to it with `[text](#sec:name)`. Cite with ``{cite}`Key1, Key2` ``. Images and figures use `:::{image}` or `:::{figure}` with `:width:` and `:align:`.
- BibTeX entries must include a `url` (DOI link) and match the format of the existing entries.

### Scope
- eChem is a theory textbook: code illustrates theory and methods. Program how-tos (plotting, viewers, driver options) belong in the VeloxChem documentation at https://veloxchem.org and should be linked, not duplicated.

### Notation
- $N$ electrons, $M$ atoms (indexed $A$, with masses $M_A$ and positions $\mathbf{R}_A$; keep $M$ even next to $M_A$), $K$ spin orbitals. See `docs/conventions.ipynb`.
- $\phi$ for MOs, $\chi$ for AOs, $\psi$ for spin orbitals. AO indices are $\alpha, \beta, \gamma, \delta$ in equations and `a, b, c, d` in einsum strings (virtual MOs $a, b$ then become `v, w` in einsum strings). Avoid AO $\delta$ next to Kronecker deltas.
- Wave functions and spin orbitals are spinors: write $\Psi^\dagger$ and $\psi^\dagger$ (the dagger implies the spin summation), not $\Psi^*$. Complex conjugation $^*$ is for spatial functions ($\phi$, $\chi$) and coefficients.
- Density matrices carry a superscript for the basis where it matters ($\mathbf{D}^\mathrm{SO}$, $\mathbf{D}^\mathrm{MO}$, $\mathbf{D}^\mathrm{AO}$); without a superscript, the AO density matrix is meant.
- Orbital energies $\varepsilon_p$ (`\varepsilon`). Two-electron integrals $\langle pq|rs\rangle$ (physicist's) and $(pq|rs)$ (chemist's). Indexed two-electron integrals ($g_{pqrs}$, $\omega_{pqrs}$) are in chemist's notation; physicist's notation appears only in bracket form, $\langle pq|rs\rangle$ and $\langle pq||rs\rangle$.
- $n(\mathbf{r})$ is the particle density and $\rho(\mathbf{r})$ the charge density. Volume elements are $\mathrm{d}^3\mathbf{r}$; $\mathrm{d}\mathbf{r}$ is a line segment.
- A superscript $x$ is a geometric derivative at fixed MO coefficients or density ($h^x_{\alpha\beta}$, $S^x_{pq}$); total derivatives are $\mathrm{d}/\mathrm{d}x$.

### Equations
- Keep physical constants ($e$, $4\pi\varepsilon_0$, ...) in equations so dimensions check out; code works in atomic units.
- Separate summation indices with commas (`\sum_{i,j}`, `\sum_{p,q,r,s}`), but not compound indices (`t_{ijab}`, `A_{ia,jb}`).
- Write multi-line equations as `$$ \begin{aligned} ... \end{aligned} $$`, not as a bare `align` environment, which renders with a horizontal scrollbar.
- Number all equations by putting a label `(eq:name)=` above the display math, and link with descriptive text. Numbers do not render on pages marked `hidden: true` in `myst.yml`; this is accepted.

### Wording
- "nonzero", "ionization energy" (not "potential"), "wave function" (two words), American spelling. Use upright text in math, as in `$E_{\mathrm{HF}}$`. Avoid commas and colons before equations. Introduce new terms in **bold** or *italics*.
- Unit names are lowercase (bohr, hartree, ångström, debye); symbols keep their case ($a_0$, $E_\mathrm{h}$, Å, D). Hartree–Fock and Debye–Hückel keep the capital.

### Code
- Configure VeloxChem drivers through attributes (`scf_drv.xcfun = "b3lyp"`), not `update_settings`. Response solvers do not inherit `xcfun` from the SCF; set it on each solver.
- Use the results dicts returned by `compute` (`scf_results["C_alpha"]`) rather than driver internals.
- Never use `ostream=None` or `ostream.mute()`; tag cells that print VeloxChem output `remove-output` instead. Pure import cells get `remove-input` and `remove-output`, and import only modules that are used.
- Do not use cube files, neither stored in `data/` nor written by notebooks.

### Figures
- Prefer explaining a figure in the surrounding text over giving it a caption. Save figures as 300 dpi PNG or as SVG, and make matplotlib plots 6x4 by default.
- SVG figures must be readable in dark mode: give them a white background `rect` (with `rx="6"`).
- Curves through computed points (scans, profiles) are cubic splines with small markers (markersize about 3) at the data points.
- For several molecules side by side, use independent `p3d.view(width=180, height=180)` viewers in a flex-wrap `div` rather than a wide `viewergrid`, which overflows the text column on tablets (see `docs/mol_struct/vibrations.ipynb`).
- Chapter landing pages use a card grid (`::::{grid} 1 1 2 2` with one `:::{card}` per page, `:link:` to the notebook file, and a one-sentence description), grouped in `myst.yml` order.
