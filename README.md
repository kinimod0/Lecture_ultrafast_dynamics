# __Lecture: Ultrafast dynamics__
Python scripts for the lecture using numerical concepts for propagation of physical systems in time and calculation of eigenenergies and other expectation values.

## Overview
The scripts are written for master's students in theoretical physics who have attended Quantum Mechanics 1 and Computational Physics 1. We recommend this order:

| Script | You will learn | Runtime |
|---|---|---|
| 1. [Tight-binding models](TightBindingModels.py) | Band structures in real and in reciprocal space, band gaps and the Dirac points of graphene | a few seconds |
| 2. [Two-level system](two_level_system.py) | Floquet theory, quasienergies and resonances in a periodic field | a few seconds |
| 3. [High harmonic generation](high_harmonic_generation.py) | Time propagation on a grid, the three-step model and the spectrum of a one-dimensional atom | about 20 s |
| 4. [Hydrogen atom](hydrogen_atom.py) | Expansion in spherical harmonics, an iterative propagation method and ionization by a single photon | about 20 s |

The hydrogen atom builds on the one-dimensional atom, and the two-level system uses the analogy to Bloch's theorem. Each script explains the physics and the numerical method and ends with exercises. The solutions are not included.

## Installation
The scripts are tested with Python 3.13. All required packages and their versions are listed in [requirements.txt](requirements.txt).

```bash
git clone https://github.com/kinimod0/Lecture_ultrafast_dynamics.git
cd Lecture_ultrafast_dynamics
python -m venv .venv
source .venv/bin/activate    # on Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## Usage
Each topic is a Python script that is divided into text and code cells with `# %%`. It can be run directly, for example with `python hydrogen_atom.py`, or cell by cell in editors such as VS Code.

To work with a Jupyter notebook instead, convert the script with [jupytext](https://jupytext.readthedocs.io/):

```bash
jupytext --to ipynb --set-kernel python3 hydrogen_atom.py
jupyter lab hydrogen_atom.ipynb
```

JupyterLab can also open the scripts as notebooks without converting them: right-click on the file and select *Open With* → *Notebook*.

## Tests
On every pull request, GitHub runs all scripts, compares their results with exact solutions, checks the types and looks for common mistakes and unformatted code with ruff. The same checks can be run locally in about a minute:

```bash
pip install -r requirements-dev.txt
python -m pytest
ty check
ruff check          # add --fix to correct most findings automatically
ruff format         # formats the code
```

To run ruff automatically before every commit, install the pre-commit hook once:

```bash
pre-commit install
```

If the hook corrects a file, the commit is stopped. Check the changes, add them with `git add` and commit again.

# Hydrogen atom
Propagation of atomic wavefunctions using the [*Multiphoton-Matrix-Iterative-Method*](https://journals.aps.org/pra/pdf/10.1103/PhysRevA.60.3125) on non-uniform grids. We use atomic units. The Hamiltonian reads

<p align = "center">
<img src='figures/eq_hydrogen.png' width = 405 alt = "Hamiltonian of the hydrogen atom in spherical coordinates: radial kinetic energy, centrifugal term and Coulomb potential">
</p>

<p align = "center">
<img src='figures/Hydrogen_Pulse.png' width = 400>
<img src='figures/Hydrogen_HHG.png' width = 400>
</p>

# High harmonic generation (HHG)
Artificial one-dimensional atom of the form 

<p align = "center">
<img src='figures/eq_hhg.png' width = 290 alt = "H = p²/2 + V(x) + E₀ x f(t) cos(ωt)">
</p>

where *f*(*t*) is the envelope function of a sin² laser pulse. We choose Dirichlet boundary conditions, i.e. *ψ* = 0 at both ends of the grid.

<p align = "center">
<img src='figures/HHG.png' width = 400>
</p>


# Two-level system
Generic two-level system subjected to an external classical field is described via the Hamiltonian

<p align = "center">
<img src='figures/eq_two_level.png' width = 338 alt = "H = ω₀/2 σz + B₀/2 (σx cos(ωt) + σy sin(ωt))">
</p>

<p align = "center">
<img src='figures/two_level.png' width = 400>
</p>

The magnetization and the susceptibility are derivatives of the quasienergy *ε*:

<p align = "center">
<img src='figures/eq_susceptibility.png' width = 158 alt = "Magnetization M = -∂ε/∂ω₀ and susceptibility χ = -∂²ε/∂ω₀²">
</p>

# Tight-Binding models
Two 1D tight-binding models with different number of orbitals and a model for the description of graphene as discussed in the lecture.
Calculation of the band structure for the corresponding Hamiltonians and plotting of the lattices in real and reciprocal space.

<p align = "center">
<img src='figures/graphene_lattice.png' width = 500 alt = "Lattice of graphene in real and in reciprocal space">
<img src='figures/graphene_bands.png' width = 300 alt = "Band structure of graphene along the path M' K' Γ K M">
</p>
