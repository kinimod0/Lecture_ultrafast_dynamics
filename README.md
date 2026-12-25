# __Lecture: Ultrafast dynamics__
Jupyter notebooks for the lecture using numerical concepts for propagation of physical systems in time and calculation of eigenenergies and other expectation values.

## Installation
The notebooks are tested with Python 3.13. All required packages and their versions are listed in [requirements.txt](requirements.txt).

```bash
git clone https://github.com/kinimod0/Lecture_ultrafast_dynamics.git
cd Lecture_ultrafast_dynamics
python -m venv .venv
source .venv/bin/activate    # on Windows: .venv\Scripts\activate
pip install -r requirements.txt
jupyter lab
```

## Tests
On every pull request, GitHub runs all notebooks, compares their results with exact solutions, checks the types and looks for common mistakes and unformatted code with ruff. The same checks can be run locally in about a minute:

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

Calculations of various expectation values like magnetization and susceptibility

<p align = "center">
<img src='figures/eq_susceptibility.png' width = 149 alt = "Magnetization M ~ ∂E/∂ω₀ and susceptibility χ ~ ∂²E/∂ω₀²">
</p>

# Tight-Binding models
Two 1D tight-binding models with different number of orbitals and a model for the description of graphene as discussed in the lecture.
Calculation of the band structure for the corresponding Hamiltonians and plotting of the lattices in real and reciprocal space.

<p align = "center">
<img src='figures/graphene_lattice.png' width = 500 alt = "Lattice of graphene in real and in reciprocal space">
<img src='figures/graphene_bands.png' width = 300 alt = "Band structure of graphene along the path M' K' Γ K M">
</p>
