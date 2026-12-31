# %% [markdown]
# # Tight-binding models
# In a crystal, the valence electrons are often localized close to the atoms and only occasionally tunnel to a neighbor.
# The tight-binding model keeps a few orbitals per atom and describes the tunneling by a hopping amplitude.
# The Hamiltonian is then a matrix in the basis of these orbitals, and the band structure follows from its eigenvalues.
#
# In this script, you will
# - diagonalize the same Hamiltonian in real and in reciprocal space and see why the second is so much cheaper,
# - see how a second orbital in the unit cell opens a band gap,
# - find the points where the bands of graphene touch.
#
# All energies are given in units of the hopping amplitude and all lengths in units of the lattice constant $a$.
# We neglect the overlap between orbitals at different sites and the interaction between the electrons.
# The spin only matters for how many electrons fit into a band.

# %%
import matplotlib.pyplot as plt
import numpy as np
import scipy.linalg as la

plt.rcParams["axes.axisbelow"] = True  # draw the grid behind the data

# %% [markdown]
# # Example 1: One-band model (D=1)
# The simplest crystal is a ring of $L$ sites with a single orbital $|R\rangle$ each and hopping between nearest neighbors,
# $$\hat{H} = \sum_{R=0}^{L-1} \Big( |R\rangle\langle R+1| + |R+1\rangle\langle R| \Big), \quad |L\rangle = |0\rangle.$$
# The function *one_band_real_space* builds this $L \times L$ matrix and diagonalizes it.
# This works for any arrangement of sites, but the numerical effort grows as $L^3$.
#
# The effort can be reduced with the translational symmetry.
# $\hat{H}$ commutes with the translation by one site, so both have common eigenstates.
# These are the Bloch states
# $$|k\rangle = \frac{1}{\sqrt{L}} \sum_R \mathrm{e}^{\mathrm{i}kR} |R\rangle, \quad k = \frac{2\pi n}{L},$$
# where the periodic boundary condition $\mathrm{e}^{\mathrm{i}kL} = 1$ allows only $L$ different values of $k$ in the first Brillouin zone $[-\pi, \pi)$.
# Inserting them gives the energies directly,
# $$\hat{H} |k\rangle = \left(\mathrm{e}^{\mathrm{i}k} + \mathrm{e}^{-\mathrm{i}k}\right) |k\rangle \quad\Rightarrow\quad \varepsilon(k) = 2 \cos k.$$
# The function *one_band_reciprocal_space* evaluates this formula, no diagonalization is needed.
#
# Note the sign: textbooks often write the hopping as $-t$ with $t > 0$, which puts the minimum of the band at $k=0$.
# Here, the hopping is $+1$ and the minimum is at $k=\pm\pi$.


# %%
def one_band_real_space(L: int) -> np.ndarray:
    """Calculate the energies of the one-band model from the real-space Hamiltonian.

    The chain has periodic boundary conditions and a hopping of 1.

    Args:
        L: Number of sites.

    Returns:
        Eigenvalues in ascending order.
    """
    H = np.zeros([L, L])
    indx = np.arange(0, L, step=1)
    H[indx[0 : L - 1], indx[0 : L - 1] + 1] = 1.0
    H[0, L - 1] = 1.0
    H = H + H.T
    eps = la.eigh(H, eigvals_only=True)
    return eps


def one_band_reciprocal_space(L: int) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the energies of the one-band model in reciprocal space.

    Args:
        L: Number of sites.

    Returns:
        k points in the first Brillouin zone and their energies.
    """
    ks = np.pi * (-1 + 2 * np.arange(0, L, step=1) / L)
    epsk = 2 * np.cos(ks)
    return ks, epsk


# %% [markdown]
# ### Comparison of real and reciprocal space
# Both functions have to give the same energies.
# To compare them, the energies from reciprocal space are sorted as well.
# Most energies appear twice.
# Which symmetry is responsible for this, and which two energies are the exceptions?

# %%
L = 16

eps_r = one_band_real_space(L)
ks, eps_k = one_band_reciprocal_space(L)

indx_eig = np.argsort(eps_k)

fig, ax = plt.subplots(figsize=(8, 6))

indx = np.arange(0, L, step=1)
ax.scatter(indx, eps_r, marker="o", facecolor="none", edgecolor="blue", s=80, label="Real space")
ax.scatter(indx, eps_k[indx_eig], marker="s", facecolor="none", edgecolor="red", s=80, label="Reciprocal space")
ax.grid()
ax.set_xlabel("# eigenvalue")
ax.set_ylabel("energy")
ax.legend(loc="best", frameon=False, fontsize=16)

plt.show()

# %% [markdown]
# ### Band structure
# Now the energies are plotted over $k$.
# A longer chain does not change the band, it only samples the same curve $2\cos k$ with more points.
# The bandwidth is 4, twice the number of neighbors times the hopping.

# %%
ks_8, epsk_8 = one_band_reciprocal_space(8)
ks_16, epsk_16 = one_band_reciprocal_space(16)
ks_32, epsk_32 = one_band_reciprocal_space(32)

fig, ax = plt.subplots(1, 3, sharey=True, figsize=(16, 6))

ax[0].scatter(ks_8 / np.pi, epsk_8, c="blue")
ax[1].scatter(ks_16 / np.pi, epsk_16, c="red")
ax[2].scatter(ks_32 / np.pi, epsk_32, c="purple")

ax[0].set_xlim(-1, 1)
ax[1].set_xlim(-1, 1)
ax[2].set_xlim(-1, 1)
for a in ax:
    a.grid()
ax[0].set_xlabel(r"$k / \pi$")
ax[1].set_xlabel(r"$k / \pi$")
ax[2].set_xlabel(r"$k / \pi$")
ax[0].set_ylabel("energy")
ax[0].set_title(r"$N = 8$")
ax[1].set_title(r"$N = 16$")
ax[2].set_title(r"$N = 32$")
plt.show()


# %% [markdown]
# **Exercises**
# 1. Cut the ring open by removing the matrix element between the first and the last site.
#    Show that the energies become $2\cos\left(\frac{n\pi}{L+1}\right)$ with $n=1,\dots,L$.
#    Why is $k$ no longer a good quantum number, and what do the eigenstates look like?
# 2. Add a hopping $t_2$ between second neighbors.
#    Derive $\varepsilon(k)$ and check it against the real-space Hamiltonian.
# 3. Plot a histogram of the energies for a very long chain.
#    Explain its shape with the group velocity $\partial\varepsilon/\partial k$.

# %% [markdown]
# # Example 2: Two-band model (D=1)
# Now each unit cell contains two orbitals A and B with the on-site energies $\varepsilon_0 + \Delta$ and $\varepsilon_0 - \Delta$.
# Each A has two neighbors with hopping 1, the B in the same cell and the B in the cell to its left.
# The Bloch ansatz is made for each of the two orbitals, so for every $k$ a $2 \times 2$ matrix remains,
# $$H(k) = \begin{pmatrix} \varepsilon_0 + \Delta & 1 + \mathrm{e}^{-\mathrm{i}k} \\ 1 + \mathrm{e}^{\mathrm{i}k} & \varepsilon_0 - \Delta \end{pmatrix}.$$
# This is a two-level system for every $k$, with the energies
# $$\varepsilon_\pm(k) = \varepsilon_0 \pm \sqrt{\Delta^2 + 4\cos^2(k/2)}.$$


# %%
def two_band_reciprocal_space(eps0: float, dlt: float, L: int) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the energies of the two-band model in reciprocal space.

    Args:
        eps0: Mean on-site energy of the two orbitals.
        dlt: Shift of the on-site energies, eps0 + dlt and eps0 - dlt.
        L: Number of unit cells.

    Returns:
        k points in the first Brillouin zone and their energies
        of shape (L, 2).
    """
    ks = np.pi * (-1 + 2 * np.arange(0, L, step=1) / L)
    epsk = np.zeros([L, 2])
    for i, k in enumerate(ks):
        Hk = np.array([[eps0 + dlt, 1.0 + np.exp(-1j * k)], [1.0 + np.exp(1j * k), eps0 - dlt]], dtype=np.complex128)
        epsk[i, :] = la.eigh(Hk, eigvals_only=True)

    return ks, epsk


# %% [markdown]
# ### Band structure
# The two bands are separated by a gap of $2|\Delta|$ at the edge of the Brillouin zone $k=\pm\pi$, where the coupling between A and B vanishes.
# Each state can be occupied by two electrons with opposite spin.
# With one electron per orbital, the lower band is therefore completely filled, and the system is an insulator.
#
# For $\Delta=0$, the gap closes.
# A and B are then equivalent, and we get back the one-band model, only described with a unit cell that is twice as large.

# %%
eps0, dlt = 0.0, 0.5

ks_16, epsk_16 = two_band_reciprocal_space(eps0, dlt, 16)
ks_32, epsk_32 = two_band_reciprocal_space(eps0, dlt, 32)
ks_64, epsk_64 = two_band_reciprocal_space(eps0, dlt, 64)

fig, ax = plt.subplots(1, 3, sharey=True, figsize=(16, 6))

ax[0].scatter(ks_16 / np.pi, epsk_16[:, 0], c="blue")
ax[0].scatter(ks_16 / np.pi, epsk_16[:, 1], c="blue")
ax[1].scatter(ks_32 / np.pi, epsk_32[:, 0], c="red")
ax[1].scatter(ks_32 / np.pi, epsk_32[:, 1], c="red")
ax[2].scatter(ks_64 / np.pi, epsk_64[:, 0], c="purple")
ax[2].scatter(ks_64 / np.pi, epsk_64[:, 1], c="purple")

ax[0].set_xlim(-1, 1)
ax[1].set_xlim(-1, 1)
ax[2].set_xlim(-1, 1)
for a in ax:
    a.grid()
ax[0].set_xlabel(r"$k / \pi$")
ax[1].set_xlabel(r"$k / \pi$")
ax[2].set_xlabel(r"$k / \pi$")
ax[0].set_ylabel("energy")
ax[0].set_title(r"$N = 16$")
ax[1].set_title(r"$N = 32$")
ax[2].set_title(r"$N = 64$")
plt.show()


# %% [markdown]
# **Exercises**
# 1. Set $\Delta = 0$ and show that the two bands contain the same energies as the one-band model with $2L$ sites.
#    Which $k$ of the long chain end up at the same $k$ here?
# 2. Set $\Delta = 0$ and use two different hoppings instead, $v$ within a cell and $w$ between the cells (Su-Schrieffer-Heeger model).
#    Show that the gap is $2|v-w|$.
# 3. Build the Hamiltonian of this model in real space for an open chain with an even number of sites, starting with an A and ending with a B.
#    Compare the energies for $v > w$ and $v < w$.
#    In one of the cases, two states lie in the middle of the gap.
#    Where are they localized?

# %% [markdown]
# # Example 3: Graphene (D=2)
# Graphene is a honeycomb lattice of carbon atoms.
# Its $p_z$ orbitals form the bands close to the Fermi energy and are described well by a single orbital per atom.
# The honeycomb is not a Bravais lattice, so the unit cell contains two atoms A and B, and we get two bands as in example 2.

# %% [markdown]
# ### Lattice, unit cell and reciprocal lattice
# The lattice vectors are $\vec{a}_1 = (1, 0)$ and $\vec{a}_2 = (-\frac{1}{2}, \frac{\sqrt{3}}{2})$.
# The reciprocal lattice vectors are defined by $\vec{a}_i \cdot \vec{b}_j = 2\pi\delta_{ij}$, which *reciprocal_lattice_vectors* solves as a system of linear equations.
#
# In the plot of the real-space lattice, A is purple, B is green and the red lines are the borders of the unit cells.
# In the reciprocal lattice, the blue points are $K = \frac{1}{3}(\vec{b}_1 + \vec{b}_2)$ and the orange points $K' = -K$, each up to a reciprocal lattice vector.
# They cannot be connected by a reciprocal lattice vector, so they are two different points.


# %%
def reciprocal_lattice_vectors(a1: np.ndarray, a2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the reciprocal lattice vectors of a 2D lattice.

    Args:
        a1: First lattice vector.
        a2: Second lattice vector.

    Returns:
        Reciprocal lattice vectors b1 and b2.
    """
    M = np.array([a1, a2])
    b1 = 2 * np.pi * la.solve(M, np.array([1.0, 0.0]))
    b2 = 2 * np.pi * la.solve(M, np.array([0.0, 1.0]))
    return b1, b2


def plot_lattice(ax: plt.Axes, a1: np.ndarray, a2: np.ndarray, nmax: int = 3) -> None:
    """Plot the graphene lattice with its bonds and unit cells in real space.

    Args:
        ax: Axes to plot on.
        a1: First lattice vector.
        a2: Second lattice vector.
        nmax: Largest index of the plotted unit cells in each direction.
    """
    rvec_1 = np.array([0.0, 1.0 / np.sqrt(3.0)])
    rvec_2 = -a2 + rvec_1
    rvec_3 = -a1 - a2 + rvec_1

    nn = np.arange(-nmax, nmax + 1, step=1)
    nn_x, nn_y = np.meshgrid(nn, nn)
    nn_x = np.reshape(nn_x, [(2 * nmax + 1) ** 2])
    nn_y = np.reshape(nn_y, [(2 * nmax + 1) ** 2])

    lat_A = nn_x[None, :] * a1[:, None] + nn_y[None, :] * a2[:, None]
    lat_B = lat_A + rvec_1[:, None]

    ax.scatter(lat_A[0, :], lat_A[1, :], facecolor="purple", edgecolor="k", s=80, zorder=8)
    ax.scatter(lat_B[0, :], lat_B[1, :], facecolor="green", edgecolor="k", s=80, zorder=8)

    for i in range(lat_A.shape[1]):
        ax.plot([lat_A[0, i], lat_A[0, i] + rvec_1[0]], [lat_A[1, i], lat_A[1, i] + rvec_1[1]], c="k")
        ax.plot([lat_A[0, i], lat_A[0, i] + rvec_2[0]], [lat_A[1, i], lat_A[1, i] + rvec_2[1]], c="k")
        ax.plot([lat_A[0, i], lat_A[0, i] + rvec_3[0]], [lat_A[1, i], lat_A[1, i] + rvec_3[1]], c="k")

    for i1 in range(-nmax, nmax + 1):
        for i2 in range(-nmax, nmax + 1):
            p1 = i1 * a1 + i2 * a2
            p2 = (i1 + 1) * a1 + i2 * a2
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], c="red", ls="--", zorder=9)
            p2 = i1 * a1 + (i2 + 1) * a2
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], c="red", ls="--", zorder=9)


def plot_reciprocal_lattice(ax: plt.Axes, b1: np.ndarray, b2: np.ndarray, nmax: int = 1) -> None:
    """Plot the reciprocal lattice with the K and K' points.

    Args:
        ax: Axes to plot on.
        b1: First reciprocal lattice vector.
        b2: Second reciprocal lattice vector.
        nmax: Largest index of the plotted unit cells in each direction.
    """
    for i1 in range(-nmax, nmax + 1):
        for i2 in range(-nmax, nmax + 1):
            p1 = i1 * b1 + i2 * b2
            p2 = (i1 + 1) * b1 + i2 * b2
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], c="purple", ls="--", zorder=9)
            p2 = i1 * b1 + (i2 + 1) * b2
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], c="purple", ls="--", zorder=9)

            K1 = i1 * b1 + i2 * b2 + 1.0 / 3.0 * b1 + 1.0 / 3.0 * b2
            K2 = i1 * b1 + i2 * b2 - 1.0 / 3.0 * b1 - 1.0 / 3.0 * b2

            ax.scatter([K1[0]], [K1[1]], c="blue", s=80)
            ax.scatter([K2[0]], [K2[1]], c="orange", s=80)


# %%
a1 = np.array([1.0, 0.0])
a2 = np.array([-0.5, 0.5 * np.sqrt(3.0)])

b1, b2 = reciprocal_lattice_vectors(a1, a2)

fig, ax = plt.subplots(1, 2, figsize=(16, 8))

plot_lattice(ax[0], a1, a2)
ax[0].set_xlim(-2, 2)
ax[0].set_ylim(-2, 2)
ax[0].set_xlabel(r"$x / a$")
ax[0].set_ylabel(r"$y / a$")

plot_reciprocal_lattice(ax[1], b1, b2, nmax=2)
ax[1].set_xlim(-12, 12)
ax[1].set_ylim(-12, 12)
ax[1].set_xlabel(r"$k_x \, [1/a]$")
ax[1].set_ylabel(r"$k_y \, [1/a]$")

ax[0].set_title("Real-space lattice")
ax[1].set_title("Reciprocal lattice")
plt.show()


# %% [markdown]
# ### Band structure
# Each A has three neighbors B, which are in the cells $0$, $-\vec{a}_2$ and $-\vec{a}_1-\vec{a}_2$.
# Both atoms are carbon and have the same on-site energy, which we set to 0.
# With $\vec{k} = k_1 \vec{b}_1 + k_2 \vec{b}_2$, the Hamiltonian is
# $$H(\vec{k}) = \begin{pmatrix} 0 & g(\vec{k}) \\ g^*(\vec{k}) & 0 \end{pmatrix}, \quad g(\vec{k}) = 1 + \mathrm{e}^{-2\pi\mathrm{i}k_2} + \mathrm{e}^{-2\pi\mathrm{i}(k_1+k_2)},$$
# and its energies are $\varepsilon_\pm = \pm|g(\vec{k})|$.
# The first plot shows the bands along the line $k_1 = k_2$ through $\Gamma$, $K$ and $M$.


# %%
def graphene_bands(kpts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the energies of the two graphene bands.

    Args:
        kpts: k points of shape (nk, 2) in units of the reciprocal lattice vectors.

    Returns:
        Energies of the lower and of the upper band.
    """
    gk = 1.0 + np.exp(-2j * np.pi * kpts[:, 1]) + np.exp(-2j * np.pi * (kpts[:, 0] + kpts[:, 1]))
    eps_l = -np.abs(gk)
    eps_u = np.abs(gk)
    return eps_l, eps_u


# %%
nk = 121
xk = np.linspace(-0.5, 0.5, nk)
kpts = np.zeros([nk, 2])
kpts[:, 0] = xk
kpts[:, 1] = xk

eps_l, eps_u = graphene_bands(kpts)

fig, ax = plt.subplots(figsize=(8, 6))

ax.plot(xk, eps_l)
ax.plot(xk, eps_u)
ax.grid()
ax.axvline(x=-1.0 / 3.0, c="k", lw=1, ls="--")
ax.axvline(x=0.0, c="k", lw=1, ls="--")
ax.axvline(x=1.0 / 3.0, c="k", lw=1, ls="--")
ax.set_xlim(-0.5, 0.5)
ax.set_xticks([-0.5, -1.0 / 3.0, 0.0, 1.0 / 3.0, 0.5])
ax.set_xticklabels(["M'", "K'", r"$\Gamma$", "K", "M"])
ax.set_ylabel("energy")
plt.show()

# %% [markdown]
# At $K$ and $K'$, the three terms of $g$ have the phases 0, $\mp 2\pi/3$ and $\mp 4\pi/3$ and add up to zero, so the bands touch.
# There is one electron per orbital, so the lower band is exactly filled, as in example 2.
# The Fermi energy therefore lies at the touching points, and graphene is a semimetal.
#
# Close to these Dirac points, the energy is not quadratic but linear in the distance $\vec{q}$ from $K$,
# $$\varepsilon_\pm \approx \pm \frac{\sqrt{3}}{2} |\vec{q}|,$$
# as for massless relativistic particles.
# With the hopping of about 2.7 eV and the lattice constant of 2.46 Å, this gives a velocity of about $9\cdot 10^5$ m/s, roughly 1/300 of the speed of light.
#
# The next plots show the upper band in a larger part of reciprocal space and compare the bands close to $K$ with the linear approximation.

# %%
grid = np.linspace(-2, 2, 401)
k1, k2 = np.meshgrid(grid, grid)
eps_2d = graphene_bands(np.stack((k1.ravel(), k2.ravel()), axis=1))[1].reshape(k1.shape)
kx = k1 * b1[0] + k2 * b2[0]
ky = k1 * b1[1] + k2 * b2[1]
K = (b1 + b2) / 3  # Dirac point

fig, ax = plt.subplots(1, 2, figsize=(14, 6))

mesh = ax[0].pcolormesh(kx, ky, eps_2d, shading="gouraud")
fig.colorbar(mesh, ax=ax[0], label="energy")
ax[0].plot(*K, "wo", label="K")
ax[0].plot(*-K, "w^", label="K'")
ax[0].set_xlim(-7, 7)
ax[0].set_ylim(-7, 7)
ax[0].set_aspect("equal")
ax[0].set_xlabel(r"$k_x \, [1/a]$")
ax[0].set_ylabel(r"$k_y \, [1/a]$")
ax[0].set_title("Upper band")
ax[0].legend(facecolor="gray")

# straight line through K in the direction of the x axis
q = np.linspace(-1.5, 1.5, 301)
k_line = K + q[:, None] * np.array([1.0, 0.0])
kpts_line = k_line.dot(np.array([a1, a2]).T) / (2 * np.pi)  # coefficients k1 and k2 from k * a_i = 2 pi k_i
eps_l, eps_u = graphene_bands(kpts_line)

ax[1].plot(q, eps_l, c="C0")
ax[1].plot(q, eps_u, c="C1")
ax[1].plot(q, np.sqrt(3) / 2 * np.abs(q), "k--", label="linear approximation")
ax[1].plot(q, -np.sqrt(3) / 2 * np.abs(q), "k--")
ax[1].set_xlabel(r"$q_x \, [1/a]$")
ax[1].set_ylabel("energy")
ax[1].set_title("Bands close to K")
ax[1].grid()
ax[1].legend()
plt.show()

# %% [markdown]
# **Exercises**
# 1. Expand $g(\vec{k})$ to first order around $K$ and derive the slope $\sqrt{3}/2$.
# 2. Use different on-site energies $\pm\Delta$ for A and B, as in hexagonal boron nitride.
#    How large is the gap, and where is it?
#    What do the bands look like close to $K$ now?
# 3. Follow the phase of $g$ on a small circle around $K$ and around $K'$.
#    By how much does it change in total?
#    What does this imply for the points where the bands touch if one of the three hoppings is changed slightly?

# %% [markdown]
# **Expected results and further reading**
#
# To check your results of the exercises, compare them with [docs/expected_results.md](../docs/expected_results.md#tight-binding-models).
#
# Publications and textbooks on this topic are listed in [docs/references.md](../docs/references.md#tight-binding-models).
