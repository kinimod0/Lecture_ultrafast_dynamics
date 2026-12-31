# Ultrafast dynamics in Python
What happens to atoms and solids in a strong laser field, within femtoseconds or even attoseconds? This repository contains tutorials that answer this question with small simulations. Each of them derives the physics, explains the numerical method and shows the results in plots.

The tutorials are written for master's students in theoretical physics and can be used for self-study. You should know quantum mechanics and the basics of Python with NumPy. The scripts introduce all other concepts.

## Overview
We recommend this order:

| Script | You will learn | Runtime |
|---|---|---|
| 1. [Tight-binding models](scripts/tight_binding.py) | Band structures in real and in reciprocal space, band gaps and the Dirac points of graphene | a few seconds |
| 2. [Two-level system](scripts/two_level_system.py) | Floquet theory, quasienergies and resonances in a periodic field | a few seconds |
| 3. [Hubbard dimer](scripts/hubbard_dimer.py) | Schrieffer-Wolff transformation, exchange interaction and its control with a laser | a few seconds |
| 4. [Pump-probe spectroscopy](scripts/pump_probe.py) | Density matrix and Lindblad equation, relaxation and dephasing and how to measure them | a few seconds |
| 5. [Graphene in circularly polarized light](scripts/floquet_graphene.py) | Floquet bands, Berry curvature and Chern number, edge states of a topological insulator | a few seconds |
| 6. [High harmonic generation](scripts/high_harmonic_generation.py) | Time propagation on a grid, the three-step model and the spectrum of a one-dimensional atom | about 20 s |
| 7. [Attosecond pulses](scripts/attosecond_pulses.py) | Split-operator method, time-frequency analysis, pulse trains and single attosecond pulses | a few seconds |
| 8. [Attosecond streaking](scripts/attosecond_streaking.py) | Measuring the length and the chirp of an attosecond pulse with a laser field as a clock | a few seconds |
| 9. [Hydrogen atom](scripts/hydrogen_atom.py) | Expansion in spherical harmonics, an iterative propagation method and ionization by a single photon | about 20 s |

The attosecond pulses and the hydrogen atom build on the one-dimensional atom, attosecond streaking shows how to measure the attosecond pulses, the two-level system uses the analogy to Bloch's theorem, and the Hubbard dimer uses the Floquet theory from the two-level system. The pump-probe script adds the influence of the environment to the two-level system. Graphene in circularly polarized light combines the tight-binding models with the Floquet theory. Each script ends with exercises. The solutions are not included, but you can compare your results with the [expected results](docs/expected_results.md).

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
Each topic is a Python script in the directory [scripts](scripts) that is divided into text and code cells with `# %%`. It can be run directly, for example with `python scripts/hydrogen_atom.py`, or cell by cell in editors such as VS Code. The file [helpers.py](scripts/helpers.py) contains functions that several scripts share.

To work with a Jupyter notebook instead, convert the script with [jupytext](https://jupytext.readthedocs.io/):

```bash
jupytext --to ipynb --set-kernel python3 scripts/hydrogen_atom.py
jupyter lab scripts/hydrogen_atom.ipynb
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

# Tight-binding models
Two one-dimensional tight-binding models with one and two orbitals per unit cell, and a model of graphene.
The script calculates their band structures and plots the lattice of graphene in real and reciprocal space.

<p align = "center">
<img src='figures/graphene_lattice.png' width = 500 alt = "Lattice of graphene in real and in reciprocal space">
<img src='figures/graphene_bands.png' width = 300 alt = "Band structure of graphene along the path M' K' Γ K M">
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

# Hubbard dimer
Two electrons on two sites with the Coulomb repulsion *U*, in units of the hopping amplitude:

<p align = "center">
<img src='figures/eq_hubbard.png' width = 346 alt = "H = -Σσ (c†1σ c2σ + c†2σ c1σ) + U Σi ni↑ ni↓">
</p>

The Schrieffer-Wolff transformation gives the exchange interaction *J* between the spins. A laser with the amplitude *A* and the frequency *ω* changes it and can even reverse its sign.

<p align = "center">
<img src='figures/hubbard_dimer.png' width = 400 alt = "Exchange interaction as a function of the laser amplitude, exact and with the Schrieffer-Wolff transformation">
</p>

# Pump-probe spectroscopy
A two-level system in contact with its environment is described with a density matrix and the Lindblad equation:

<p align = "center">
<img src='figures/eq_lindblad.png' width = 346 alt = "dρ/dt = -i[H, ρ] + Σj (Lj ρ Lj† - ½ {Lj† Lj, ρ})">
</p>

Two laser pulses with a variable delay *τ* measure the relaxation time *T*₁ and the dephasing time *T*₂.

<p align = "center">
<img src='figures/pump_probe.png' width = 400 alt = "Pump-probe signal as a function of the delay, it decays like the occupation of the excited state">
</p>

# Graphene in circularly polarized light
The vector potential ***A***(*t*) of the light changes the phases of the three hoppings between neighboring atoms:

<p align = "center">
<img src='figures/eq_floquet_graphene.png' width = 210 alt = "g(k, t) = Σj exp(i (k + A(t)) · dj)">
</p>

This opens a gap at the Dirac points. In contrast to an ordinary gap, it has a nonzero Chern number, and a ribbon of graphene has conducting states at its edges.

<p align = "center">
<img src='figures/floquet_graphene.png' width = 700 alt = "Bands of a graphene ribbon without light and with light, where the edge states cross the gap">
</p>

# High harmonic generation (HHG)
Artificial one-dimensional atom of the form 

<p align = "center">
<img src='figures/eq_hhg.png' width = 290 alt = "H = p²/2 + V(x) + E₀ x f(t) cos(ωt)">
</p>

where *f*(*t*) is the envelope function of a sin² laser pulse. We choose Dirichlet boundary conditions, i.e. *ψ* = 0 at both ends of the grid.

<p align = "center">
<img src='figures/high_harmonic_generation.png' width = 400>
</p>

# Attosecond pulses
The high harmonics of the one-dimensional atom in a realistic laser field (800 nm) form light pulses that are shorter than a femtosecond.
A time-frequency analysis shows when each photon energy is emitted, in agreement with the classical electrons of the three-step model:

<p align = "center">
<img src='figures/attosecond_emission.png' width = 700 alt = "Emitted frequency as a function of time for all electrons and only for short paths, compared with classical electrons">
</p>

A filter turns the harmonics into a train of attosecond pulses, two in each optical cycle. With a laser pulse of only a few cycles, a single pulse is possible.

<p align = "center">
<img src='figures/attosecond_pulses.png' width = 700 alt = "Train of attosecond pulses in the laser field, and the strongest pulse compared with the shortest possible one">
</p>

# Attosecond streaking
How can we measure pulses that are shorter than the response of any detector?
Two attosecond pulses with the same spectrum, but different lengths, ionize an atom in a laser field.
The momentum of the electrons depends on the time of the ionization:

<p align = "center">
<img src='figures/attosecond_streaking.png' width = 700 alt = "Streaking traces of a pulse with 120 as and a pulse with 191 as, which follow the vector potential of the laser">
</p>

The width of the trace tells us the length and the chirp of both pulses.

# Hydrogen atom
Propagation of atomic wavefunctions using the [*Matrix Iterative Method*](https://doi.org/10.1103/PhysRevA.60.3125) on non-uniform grids. We use atomic units. The Hamiltonian reads

<p align = "center">
<img src='figures/eq_hydrogen.png' width = 405 alt = "Hamiltonian of the hydrogen atom in spherical coordinates: radial kinetic energy, centrifugal term and Coulomb potential">
</p>

<p align = "center">
<img src='figures/hydrogen_pulse.png' width = 400>
<img src='figures/hydrogen_spectrum.png' width = 400>
</p>

# References
Publications and textbooks for each topic are listed in [docs/references.md](docs/references.md).
