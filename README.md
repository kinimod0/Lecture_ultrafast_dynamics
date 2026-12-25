# __Lecture: Ultrafast dynamics__
Jupyter notebooks for the lecture using numerical concepts for propagtion of physical systems in time and calculation of eigenenergiesm and other expectation values.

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

# Hydrogen atom
Propagation of atomic wavefunctions using the [*Multiphoton-Matrix-Iterative-Method*](https://journals.aps.org/pra/pdf/10.1103/PhysRevA.60.3125) on non-uniform grids. We use atomic units. The Hamiltonian reads

$$ \hat{H}_0\Psi_{\ell}(r, t)Y_{\ell,m}(\theta,\varphi) = \left(-\frac{1}{2 r^2}\frac{\partial}{\partial r}\left(r^2 \frac{\partial}{\partial r} \Psi_{\ell}(r, t) \right) + \frac{\ell(\ell+1)}{2r^2}\Psi_{\ell}(r, t) - \frac{1}{r}\Psi_{\ell}(r, t)\right) Y_{\ell,m}(\theta,\varphi).$$

<p align = "center">
<img src='figures/Hydrogen_Pulse.png' width = 400>
<img src='figures/Hydrogen_HHG.png' width = 400>
</p>

# High harmonic generation (HHG)
Artificial one-dimensional atom of the form 
$$\hat{H} = \frac{1}{2}\hat{p}^2 + \hat{V}(\hat{x}) + E_0 \hat{x} f(t) \cos(\omega t),$$
where $f(t)$ is the envelope function of a $\sin^2-\!$ laser pulse. We choose Dirichlet boundary conditions, $\psi(x_{\text{min}})=0$ and $\psi(x_{\text{max}})=0$.
<p align = "center">
<img src='figures/HHG.png' width = 400>
</p>


# Two-level system
Generic two-level system subjected to an external classical field is described via the Hamiltonian

$$\hat{H}=\frac{\omega_0}{2} \hat{\sigma}_z + \frac{B_0}{2} ( \hat{\sigma}_x \cos(\omega t) + \hat{\sigma}_y \sin(\omega t)).$$

<p align = "center">
<img src='figures/two_level.png' width = 400>
</p>

Calculations of various expectation values like magnetization and susceptibility
$$M^{(z)} \sim \partial E / \partial \omega_0,$$
$$\chi_{\mathrm{m}}^{(zz)} \sim \partial^2 E / \partial \omega_0^2.$$

# Tight-Binding models
Two 1D tight-binding models with different number of orbitals and a model for the description of graphene as discussed in the lecture.
Calculation of the band structure for the corresponding Hamiltonians and plotting of the lattices in real and reciprocal space.
