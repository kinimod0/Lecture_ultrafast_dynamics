# %%
import matplotlib.pyplot as plt
import numpy as np
import scipy.linalg as la

# %% [markdown]
# # Example 1: One-band model (D=1)


# %%
def OneBand_RealSpace(L: int) -> np.ndarray:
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


def OneBand_RecipSpace(L: int) -> tuple[np.ndarray, np.ndarray]:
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
# ### Here we check the eigenvalues of the real-space Hamiltonian $H_{R R^\prime}$ and $H(k)$

# %%
L = 16

eps_r = OneBand_RealSpace(L)
ks, eps_k = OneBand_RecipSpace(L)

indx_eig = np.argsort(eps_k)

fig, ax = plt.subplots(figsize=(8, 6))

indx = np.arange(0, L, step=1)
ax.scatter(indx, eps_r, marker="o", facecolor="none", edgecolor="blue", s=80, label="Real space")
ax.scatter(indx, eps_k[indx_eig], marker="s", facecolor="none", edgecolor="red", s=80, label="Reciprocal space")
ax.set_xlabel("# eigenvalue")
ax.set_ylabel("energy")
ax.legend(loc="best", frameon=False, fontsize=16)

plt.show()

# %% [markdown]
# ### Band structure

# %%
ks_8, epsk_8 = OneBand_RecipSpace(8)
ks_16, epsk_16 = OneBand_RecipSpace(16)
ks_32, epsk_32 = OneBand_RecipSpace(32)

fig, ax = plt.subplots(1, 3, sharey=True, figsize=(16, 6))

ax[0].scatter(ks_8 / np.pi, epsk_8, c="blue")
ax[1].scatter(ks_16 / np.pi, epsk_16, c="red")
ax[2].scatter(ks_32 / np.pi, epsk_32, c="purple")

ax[0].set_xlim(-1, 1)
ax[1].set_xlim(-1, 1)
ax[2].set_xlim(-1, 1)
ax[0].set_xlabel(r"$k / \pi$")
ax[1].set_xlabel(r"$k / \pi$")
ax[2].set_xlabel(r"$k / \pi$")
ax[0].set_ylabel("energy")
ax[0].set_title(r"$N = 8$")
ax[1].set_title(r"$N = 16$")
ax[2].set_title(r"$N = 32$")
plt.show()


# %% [markdown]
# # Example 2: Two-band model (D=1)


# %%
def TwoBand_RecipSpace(eps0: float, dlt: float, L: int) -> tuple[np.ndarray, np.ndarray]:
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


# %%
eps0, dlt = 0.0, 0.5

ks_16, epsk_16 = TwoBand_RecipSpace(eps0, dlt, 16)
ks_32, epsk_32 = TwoBand_RecipSpace(eps0, dlt, 32)
ks_64, epsk_64 = TwoBand_RecipSpace(eps0, dlt, 64)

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
ax[0].set_xlabel(r"$k / \pi$")
ax[1].set_xlabel(r"$k / \pi$")
ax[2].set_xlabel(r"$k / \pi$")
ax[0].set_ylabel("energy")
ax[0].set_title(r"$N = 16$")
ax[1].set_title(r"$N = 32$")
ax[2].set_title(r"$N = 64$")
plt.show()


# %% [markdown]
# # Example 3: Graphene (D=2)

# %% [markdown]
# ### Lattice, unit cell and reciprocal lattice


# %%
def GetRecip2d(a1: np.ndarray, a2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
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


def PlotLattice(ax: plt.Axes, a1: np.ndarray, a2: np.ndarray, nmax: int = 3) -> None:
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


def PlotRecipLattice(ax: plt.Axes, b1: np.ndarray, b2: np.ndarray, nmax: int = 1) -> None:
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

b1, b2 = GetRecip2d(a1, a2)

fig, ax = plt.subplots(1, 2, figsize=(16, 8))

PlotLattice(ax[0], a1, a2)
ax[0].set_xlim(-2, 2)
ax[0].set_ylim(-2, 2)
ax[0].set_xlabel(r"$x / a$")
ax[0].set_ylabel(r"$y / a$")

PlotRecipLattice(ax[1], b1, b2, nmax=2)
ax[1].set_xlim(-12, 12)
ax[1].set_ylim(-12, 12)
ax[1].set_xlabel(r"$k_x \, [1/a]$")
ax[1].set_ylabel(r"$k_y \, [1/a]$")

ax[0].set_title("Real-space lattice")
ax[1].set_title("Reciprocal lattice")
plt.show()


# %% [markdown]
# ### Band structure


# %%
def GetGraBands(kpts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the energies of the two graphene bands.

    Args:
        kpts: k points of shape (nk, 2) in units of the reciprocal lattice vectors.

    Returns:
        Energies of the lower and of the upper band.
    """
    gk = 1.0 + np.exp(-2j * np.pi * kpts[:, 0]) + np.exp(-2j * np.pi * (kpts[:, 0] + kpts[:, 1]))
    eps_l = -np.abs(gk)
    eps_u = np.abs(gk)
    return eps_l, eps_u


# %%
nk = 121
xk = np.linspace(-0.5, 0.5, nk)
kpts = np.zeros([nk, 2])
kpts[:, 0] = xk
kpts[:, 1] = xk

eps_l, eps_u = GetGraBands(kpts)

fig, ax = plt.subplots(figsize=(8, 6))

ax.plot(xk, eps_l)
ax.plot(xk, eps_u)
ax.axvline(x=-1.0 / 3.0, c="k", lw=1, ls="--")
ax.axvline(x=0.0, c="k", lw=1, ls="--")
ax.axvline(x=1.0 / 3.0, c="k", lw=1, ls="--")
ax.set_xlim(-0.5, 0.5)
ax.set_xticks([-0.5, -1.0 / 3.0, 0.0, 1.0 / 3.0, 0.5])
ax.set_xticklabels(["M'", "K'", r"$\Gamma$", "K", "M"])
ax.set_ylabel("energy")
plt.show()
