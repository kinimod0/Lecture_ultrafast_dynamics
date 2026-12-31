# %% [markdown]
# # Graphene in circularly polarized light
# In *tight_binding.py*, we saw that the two bands of graphene touch at the Dirac points.
# Here, we irradiate graphene with circularly polarized light and open a gap there.
# The gap is special: the light turns graphene into a topological insulator, which does not conduct in the bulk but has conducting states at its edges.
# Changing the properties of a material with periodic light in this way is called Floquet engineering.
#
# In this script, you will
# - calculate the Floquet bands of a crystal in a laser field,
# - find out with the Berry curvature and the Chern number why a gap opened by light differs from an ordinary one,
# - see the edge states that follow from it.
#
# ### Graphene in a laser field
# We use the same lattice and the same units as in *tight_binding.py*: the hopping amplitude, the lattice constant $a$ and $\hbar$ are 1.
# The Hamiltonian is a $2 \times 2$ matrix for each $\vec{k} = k_1\vec{b}_1 + k_2\vec{b}_2$.
#
# The electric field of the light is included with the Peierls substitution, as for the Hubbard dimer.
# Each of the three hoppings from A to its neighbors B gets the phase $\vec{A}(t)\cdot\vec{d}_j$, where $\vec{d}_j$ is the vector from A to the neighbor,
# $$g(\vec{k}, t) = \mathrm{e}^{\mathrm{i}\vec{A}(t)\cdot\vec{d}_1} + \mathrm{e}^{-2\pi\mathrm{i}k_2}\,\mathrm{e}^{\mathrm{i}\vec{A}(t)\cdot\vec{d}_2} + \mathrm{e}^{-2\pi\mathrm{i}(k_1+k_2)}\,\mathrm{e}^{\mathrm{i}\vec{A}(t)\cdot\vec{d}_3}.$$
# For circularly polarized light, the vector potential rotates,
# $$\vec{A}(t) = A_0 \begin{pmatrix} \cos\omega t \\ \sin\omega t \end{pmatrix}.$$
# We also allow different on-site energies $+\Delta$ for A and $-\Delta$ for B, which we need for a comparison later,
# $$H(\vec{k}, t) = \begin{pmatrix} \Delta & g(\vec{k}, t) \\ g^*(\vec{k}, t) & -\Delta \end{pmatrix}.$$

# %%
from collections.abc import Callable

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import j1

plt.rcParams["axes.axisbelow"] = True  # draw the grid behind the data

# lattice vectors, reciprocal lattice vectors and vectors from A to its three neighbors
a1 = np.array([1.0, 0.0])
a2 = np.array([-0.5, 0.5 * np.sqrt(3.0)])
b1, b2 = 2 * np.pi * np.linalg.inv(np.array([a1, a2])).T
d1 = np.array([0.0, 1.0 / np.sqrt(3.0)])
bonds = np.array([d1, d1 - a2, d1 - a1 - a2])


def peierls_phases(t: float, A0: float, omega: float) -> np.ndarray:
    """Calculate the phase factors of the three hoppings in circularly polarized light.

    Args:
        t: Time.
        A0: Amplitude of the vector potential.
        omega: Angular frequency of the light.

    Returns:
        Phase factors for the hoppings to the three neighbors.
    """
    A = A0 * np.array([np.cos(omega * t), np.sin(omega * t)])
    return np.exp(1j * bonds @ A)


def graphene_hamiltonian(kpts: np.ndarray, hoppings: np.ndarray, Delta: float = 0.0) -> np.ndarray:
    """Build the Hamiltonian of graphene.

    Args:
        kpts: k points of shape (..., 2) in units of the reciprocal lattice vectors.
        hoppings: Hopping amplitudes to the three neighbors.
        Delta: On-site energy of A, the one of B is -Delta.

    Returns:
        Hamiltonians of shape (..., 2, 2).
    """
    k1, k2 = kpts[..., 0], kpts[..., 1]
    gk = hoppings[0] + np.exp(-2j * np.pi * k2) * hoppings[1] + np.exp(-2j * np.pi * (k1 + k2)) * hoppings[2]
    H = np.zeros((*gk.shape, 2, 2), dtype=np.complex128)
    H[..., 0, 0] = Delta
    H[..., 1, 1] = -Delta
    H[..., 0, 1] = gk
    H[..., 1, 0] = gk.conj()
    return H


# %% [markdown]
# ### Floquet bands
# The vector potential does not depend on the position, so $\vec{k}$ is still conserved.
# For each $\vec{k}$, we therefore have a two-level system in a periodic field and can use Floquet theory as before: we calculate the time evolution over one period and get the quasienergies from its eigenvalues.
# As a function of $\vec{k}$, they are the Floquet bands.
#
# The function *floquet* does this for Hamiltonians of any size and for many $\vec{k}$ at once.
# The quasienergies are only defined up to multiples of $\omega$, and we choose them between $-\omega/2$ and $\omega/2$.
# We use $\omega = 8$, which is larger than the energy difference of the bands (at most 6).
# A single photon can then not excite an electron from the lower to the upper band.


# %%
def floquet(hamiltonian: Callable[[float], np.ndarray], omega: float, nt: int = 50) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the quasienergies and the Floquet states at t = 0.

    Args:
        hamiltonian: Function that returns the Hamiltonians of shape (..., n, n) at a given time.
        omega: Angular frequency of the light.
        nt: Number of time steps per period.

    Returns:
        Quasienergies in ascending order of shape (..., n) and the states as columns of matrices of shape (..., n, n).
    """
    dt = 2 * np.pi / omega / nt
    Umat = np.eye(hamiltonian(0.0).shape[-1])
    for i_t in range(nt):
        evals, evecs = np.linalg.eigh(hamiltonian((i_t + 0.5) * dt))
        step = (evecs * np.exp(-1j * evals * dt)[..., None, :]) @ evecs.conj().swapaxes(-1, -2)
        Umat = step @ Umat
    multipliers, states = np.linalg.eig(Umat)
    quasi = -np.angle(multipliers) * omega / (2 * np.pi)
    order = np.argsort(quasi, axis=-1)
    return np.take_along_axis(quasi, order, axis=-1), np.take_along_axis(states, order[..., None, :], axis=-1)


omega = 8.0  # frequency of the light
A0 = 2.0  # amplitude of the vector potential

xk = np.linspace(-0.5, 0.5, 241)
kpts = np.stack((xk, xk), axis=1)  # line through K', Gamma and K

eps_dark = np.linalg.eigvalsh(graphene_hamiltonian(kpts, np.ones(3)))
eps_light, _ = floquet(lambda t: graphene_hamiltonian(kpts, peierls_phases(t, A0, omega)), omega)

fig, ax = plt.subplots(figsize=(8, 6))
ax.plot(xk, eps_dark, "k--", lw=1, label=["without light", None])
ax.plot(xk, eps_light, c="C1", label=["with light", None])
ax.set_xlim(-0.5, 0.5)
ax.set_xticks([-0.5, -1.0 / 3.0, 0.0, 1.0 / 3.0, 0.5])
ax.set_xticklabels(["M'", "K'", r"$\Gamma$", "K", "M"])
ax.set_ylabel("quasienergy")
ax.set_title("Floquet bands of graphene")
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# The light has two effects:
# - The bands become narrower.
#   The average of the phase factors reduces the hopping by the Bessel function $\mathcal{J}_0(A_0/\sqrt{3})$, where $1/\sqrt{3}$ is the distance of the neighbors.
# - A gap opens at $K$ and $K'$.
#
# ### Size of the gap
# Close to a Dirac point and for small $A_0$, we can use the linear approximation of the bands with the slope $v = \sqrt{3}/2$.
# Exactly at the Dirac point, only the vector potential remains, and the Hamiltonian is
# $$\hat{H}(t) = v A_0 \left(\hat{\sigma}_x\cos\omega t \pm \hat{\sigma}_y\sin\omega t\right)$$
# up to a rotation of the axes.
# This is the two-level system from *two_level_system.py* with $\omega_0 = 0$ and $B_0 = 2vA_0$, for which we know the exact solution.
# The gap is
# $$E_{\text{gap}} = \sqrt{\omega^2 + 4v^2A_0^2} - \omega \approx \frac{2v^2A_0^2}{\omega}.$$
#
# On the lattice, the linear approximation fails for strong light.
# For high frequencies, we can instead use second-order perturbation theory as for the Hubbard dimer: the electron absorbs a photon when it hops and emits it when it hops again, or the other way round.
# At $K$, this gives
# $$E_{\text{gap}} \approx \frac{18\,\mathcal{J}_1(A_0/\sqrt{3})^2}{\omega}.$$

# %%
K = np.array([1.0, 1.0]) / 3  # Dirac point
As = np.linspace(0, 3, 31)

gaps = np.empty(len(As))
for i, A in enumerate(As):
    quasi_K, _ = floquet(lambda t, A=A: graphene_hamiltonian(K, peierls_phases(t, A, omega)), omega)
    gaps[i] = quasi_K[1] - quasi_K[0]

fig, ax = plt.subplots()
ax.plot(As, gaps, label="exact")
ax.plot(As, np.sqrt(omega**2 + 3 * As**2) - omega, "k:", label="linear approximation of the bands")
ax.plot(As, 18 * j1(As / np.sqrt(3)) ** 2 / omega, "k--", label="high-frequency approximation")
ax.set_xlabel(r"$A_0$")
ax.set_ylabel("gap at K")
ax.set_ylim(0, 1)
ax.set_title("Gap opened by the light")
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# ### Berry curvature and Chern number
# There is a simpler way to open a gap: different on-site energies $\pm\Delta$, as in hexagonal boron nitride.
# What is special about the light?
# The energies do not show the difference, but the states do.
#
# If we move a state $|u(\vec{k})\rangle$ around a small closed loop in reciprocal space, it gets a phase that depends only on the loop, the Berry phase.
# Divided by the area of the loop, it is the Berry curvature
# $$\Omega(\vec{k}) = \mathrm{i}\left(\langle\partial_{k_x}u|\partial_{k_y}u\rangle - \langle\partial_{k_y}u|\partial_{k_x}u\rangle\right).$$
# It acts like a magnetic field in reciprocal space.
# Its integral over the Brillouin zone is always an integer multiple of $2\pi$,
# $$C = \frac{1}{2\pi}\int\Omega(\vec{k})\,\mathrm{d}^2k.$$
# This Chern number $C$ cannot change as long as the gap does not close.
#
# Numerically, we divide the Brillouin zone into small cells (Fukui, Hatsugai and Suzuki, J. Phys. Soc. Jpn. 74, 1674, 2005).
# The Berry phase of a cell with the corners 1, 2, 3 and 4 is
# $$\phi = -\arg\left(\langle u_1|u_2\rangle\langle u_2|u_3\rangle\langle u_3|u_4\rangle\langle u_4|u_1\rangle\right).$$
# Each state appears once as a bra and once as a ket, so the arbitrary phases from the diagonalization cancel.


# %%
def berry_phases(states: np.ndarray) -> np.ndarray:
    """Calculate the Berry phases of all cells of a grid that covers the Brillouin zone.

    Args:
        states: Normalized states of one band of shape (nk, nk, n).

    Returns:
        Berry phases of shape (nk, nk).
    """

    def overlap(u: np.ndarray, v: np.ndarray) -> np.ndarray:
        """Calculate the scalar product of the states at each k point."""
        return np.sum(u.conj() * v, axis=-1)

    # corners of the cells, the grid is periodic
    u1 = states
    u2 = np.roll(states, -1, axis=0)
    u3 = np.roll(u2, -1, axis=1)
    u4 = np.roll(states, -1, axis=1)
    return -np.angle(overlap(u1, u2) * overlap(u2, u3) * overlap(u3, u4) * overlap(u4, u1))


nk = 60
grid = np.arange(nk) / nk
k_grid = np.stack(np.meshgrid(grid, grid, indexing="ij"), axis=-1)

# different on-site energies without light and equal on-site energies with light
_, states_BN = np.linalg.eigh(graphene_hamiltonian(k_grid, np.ones(3), Delta=0.3))
_, states_light = floquet(lambda t: graphene_hamiltonian(k_grid, peierls_phases(t, A0, omega)), omega)
berry_BN = berry_phases(states_BN[..., 0])
berry_light = berry_phases(states_light[..., 0])
chern_BN = berry_BN.sum() / (2 * np.pi)
chern_light = berry_light.sum() / (2 * np.pi)

# borders of the cells for the plot
edges = np.arange(nk + 1) / nk
e1, e2 = np.meshgrid(edges, edges, indexing="ij")
kx = e1 * b1[0] + e2 * b2[0]
ky = e1 * b1[1] + e2 * b2[1]
cell_area = (b1[0] * b2[1] - b1[1] * b2[0]) / nk**2

fig, ax = plt.subplots(1, 2, figsize=(11, 5), layout="constrained")
for a, berry, chern, title in (
    (ax[0], berry_BN, chern_BN, "Different on-site energies"),
    (ax[1], berry_light, chern_light, "Circularly polarized light"),
):
    curvature = berry / cell_area
    limit = np.abs(curvature).max()
    mesh = a.pcolormesh(kx, ky, curvature, cmap="coolwarm", vmin=-limit, vmax=limit)
    fig.colorbar(mesh, ax=a, label="Berry curvature")
    a.plot(*(b1 + b2) / 3, "ko", label="K")
    a.plot(*(b1 + b2) * 2 / 3, "k^", label="K'")
    a.set_aspect("equal")
    a.set_xlabel(r"$k_x \, [1/a]$")
    a.set_ylabel(r"$k_y \, [1/a]$")
    a.set_title(f"{title}, C = {round(chern)}")
    a.grid()
    a.legend()
plt.show()

# %% [markdown]
# The plots show the Berry curvature of the lower band in one unit cell of the reciprocal lattice.
# In both cases, it is concentrated around the Dirac points, and each of them contributes about $\pm\frac{1}{2}$ to the Chern number.
# - With different on-site energies, the contributions of $K$ and $K'$ have opposite signs and cancel, as required by time-reversal symmetry.
#   This is an ordinary insulator with $C = 0$.
# - The rotating field breaks the time-reversal symmetry.
#   Now both contributions have the same sign, and the Chern number is $\pm 1$.
#   It changes its sign with the direction of the rotation.
#
# For high frequencies, the light has the same effect as an imaginary hopping between second neighbors.
# This is the model of Haldane (Phys. Rev. Lett. 61, 2015, 1988), who showed that a quantum Hall effect does not need a magnetic field.
# Oka and Aoki predicted the effect of the light in graphene (Phys. Rev. B 79, 081406, 2009).
#
# ### Edge states
# What happens at the edge of the crystal?
# Outside, the Chern number is 0, and it can only change where the gap closes.
# There must be states at the edge whose energies cross the gap.
#
# To see them, we cut a ribbon out of the crystal.
# It is infinite in the direction of $\vec{a}_1$, so $k_1$ is still conserved, and has a finite number of cells in the direction of $\vec{a}_2$.
# The Hamiltonian is a larger matrix now, but *floquet* still works.
# The first A and the last B would have only one neighbor, so we remove them and get the zigzag edges that are typical for graphene.


# %%
def ribbon_hamiltonian(k1: np.ndarray, hoppings: np.ndarray, n_cells: int) -> np.ndarray:
    """Build the Hamiltonian of a graphene ribbon with zigzag edges.

    Args:
        k1: k points along the ribbon in units of b1.
        hoppings: Hopping amplitudes from A to the three neighbors.
        n_cells: Number of unit cells across the ribbon.

    Returns:
        Hamiltonians of shape (len(k1), 2 * n_cells - 2, 2 * n_cells - 2), the sites are ordered as A, B, A, B, ...
    """
    H = np.zeros((len(k1), 2 * n_cells, 2 * n_cells), dtype=np.complex128)
    i_A = 2 * np.arange(n_cells)
    H[:, i_A, i_A + 1] = hoppings[0]  # B in the same cell
    H[:, i_A[1:], i_A[1:] - 1] = (hoppings[1] + np.exp(-2j * np.pi * k1) * hoppings[2])[:, None]  # B in the cell below
    H += H.conj().swapaxes(1, 2)
    return H[:, 1:-1, 1:-1]


n_cells = 20
k1_ribbon = np.linspace(0, 1, 121)

eps_ribbon = np.linalg.eigvalsh(ribbon_hamiltonian(k1_ribbon, np.ones(3), n_cells))
quasi_ribbon, states_ribbon = floquet(
    lambda t: ribbon_hamiltonian(k1_ribbon, peierls_phases(t, A0, omega), n_cells), omega
)

# average position across the ribbon, -1 is the lower and 1 the upper edge
site_position = np.linspace(-1, 1, 2 * n_cells - 2)
position = np.sum(np.abs(states_ribbon) ** 2 * site_position[:, None], axis=1)

fig, ax = plt.subplots(1, 2, figsize=(11, 5), sharey=True, layout="constrained")
ax[0].plot(k1_ribbon, eps_ribbon, c="gray", lw=1)
points = ax[1].scatter(
    np.repeat(k1_ribbon, 2 * n_cells - 2), quasi_ribbon, c=position, s=6, cmap="coolwarm", vmin=-1, vmax=1
)
fig.colorbar(points, ax=ax[1], label="average position")
ax[0].set_ylim(-1.5, 1.5)
ax[0].set_ylabel("quasienergy")
ax[0].set_title("Ribbon without light")
ax[1].set_title("Ribbon with light")
for a in ax:
    a.set_xlabel(r"$k_1$")
    a.grid()
plt.show()

# %% [markdown]
# Without light, the ribbon already has states at the zigzag edges, but their energy is 0 for all $k_1$ between the Dirac points, so they do not move.
# With light, their energies cross the gap.
# The slope is the velocity, so the electrons at the upper edge (red) move in one direction and those at the lower edge (blue) in the other.
# An electron at one edge has no state to be scattered back into, so impurities cannot stop it.
# The number of these channels per edge is $|C| = 1$.
#
# ### Comparison with experiments
# In SI units, the amplitude is $A_0 = e a E_0/(\hbar\omega)$.
# With the hopping of about 2.7 eV, $\omega = 8$ corresponds to a photon energy of more than 20 eV, which is not realistic because other bands would be excited.
# Experiments use infrared light instead.
# The gap at the Dirac points still opens, but the photons can now also excite electrons from the lower to the upper band.
# A Hall effect caused by circularly polarized light was measured by McIver et al. (Nature Physics 16, 38, 2020).
# In such experiments, the excited electrons also contribute to the signal, because they do not simply fill the lower Floquet band.

# %% [markdown]
# **Exercises**
# 1. **Gap at the Dirac point:** derive $\hat{H}(t)$ at the Dirac point from $g(\vec{k}, t)$ for small $A_0$.
#    Use the rotating frame from *two_level_system.py* to calculate the gap.
#    For which $\hbar\omega$ and $E_0$ is the gap 0.1 eV?
# 2. **Linear polarization:** replace the light by $\vec{A}(t) = (A_0\cos\omega t, 0)$.
#    Is there still a gap?
#    Find the points where the bands touch and explain the result with the symmetry of the light.
# 3. **Competition of both gaps:** use the light and different on-site energies together.
#    How do the gaps at $K$ and $K'$ change with $\Delta$, and at which $\Delta$ does the Chern number change?
# 4. **High-frequency approximation:** expand $\hat{H}(t) = \sum_n \hat{H}_n\,\mathrm{e}^{\mathrm{i}n\omega t}$ and use $\hat{H}_{\text{eff}} = \hat{H}_0 + \sum_{n>0}\frac{1}{n\omega}[\hat{H}_n, \hat{H}_{-n}]$.
#    Compare its energies with the Floquet bands.
#    Which hopping does the commutator describe?
# 5. **Lower frequency:** use $\omega = 4$ and $A_0 = 1$.
#    Where do additional gaps open?
#    Calculate the Chern number again and count the edge states in all gaps.
#    Why is the Chern number not enough to predict the edge states in this case?
# 6. **Motion at the edge:** build a finite piece of graphene and place a wave packet at its edge.
#    Follow its motion in the light.
#    What happens when it reaches a corner or a missing atom?

# %% [markdown]
# **Expected results and further reading**
#
# To check your results of the exercises, compare them with [docs/expected_results.md](../docs/expected_results.md#graphene-in-circularly-polarized-light).
#
# Publications and textbooks on this topic are listed in [docs/references.md](../docs/references.md#graphene-in-circularly-polarized-light).
