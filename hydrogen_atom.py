# %% [markdown]
# ### High harmonic generation: hydrogen atom
# In this notebook, we look at high harmonic generation for a hydrogen atom.
# The method for the time propagation is the *Multiphoton-Matrix-Iterative-Method* from the lecture (following https://journals.aps.org/pra/pdf/10.1103/PhysRevA.60.3125).
# In atomic units, the stationary Hamiltonian is
# $$\hat{H}_0 \Psi(\vec{r}, t) = \left(\frac{1}{2}\hat{p}^2 + \hat{V}(\vec{r})\right)\Psi(\vec{r}, t) \quad\Rightarrow\quad \hat{H}_0\Psi_{\ell}(r, t)Y_{\ell,m}(\theta,\varphi) = \left\{-\frac{1}{2 r^2}\frac{\partial}{\partial r}\left(r^2 \frac{\partial}{\partial r} \Psi_{\ell}(r, t) \right) + \frac{\ell(\ell+1)}{2r^2}\Psi_{\ell}(r, t) - \frac{1}{r}\Psi_{\ell}(r, t)\right\}Y_{\ell,m}(\theta,\varphi).$$
# The second step uses the fact that the spherical harmonics form an eigenbasis for the angular components.
# At least for the static Schrödinger equation, this effectively leaves a one-dimensional problem, which can be solved for the ground state.
# To reduce the matrix norm, the part with the first derivative can be eliminated here using the Lamé coefficients.
# For this, we substitute $\Psi_{\ell}(r,t)=R_{\ell}(r,t)/r$.
# The resulting boundary conditions at $r=0$ and $r=r_{\text{max}}$ are of Dirichlet type.
#
# The resulting 1D equation is
# $$\text{i}\frac{\partial}{\partial t} R_{\ell}(r, t) = \left\{-\frac{1}{2}\frac{\partial^2}{\partial r^2} R_{\ell}(r, t) + \frac{\ell(\ell+1)}{2r^2}R_{\ell}(r, t) - \frac{1}{r}R_{\ell}(r, t)\right\}.$$
#
# To treat the problem numerically, we use the packages Numpy, Scipy, Matplotlib and our own functions defined in *classes_and_functions*.

# %%
# %matplotlib widget
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as ssp
import scipy.sparse.linalg as ssla
from scipy.linalg import get_lapack_funcs

from classes_and_functions import build_derivative_matrices

# %% [markdown]
# Now the static system is solved.
# We use a non-equidistant 1D grid whose spacing increases smoothly with the distance,
# $$r_i = \Delta r\,i + c\,i^2,\quad i=1,2,\dots$$
# It is very fine close to the nucleus, where the wave function has a kink and the Coulomb potential diverges, and therefore needs fewer grid points in total.
# This is important for the weak high harmonics.
# The finite difference method is of first order, since we want to obtain a tridiagonal matrix.
# For the first derivative, we use the central difference $(R_{i+1}-R_{i-1})/(r_{i+1}-r_{i-1})$.
# Its matrix is antisymmetric with respect to the integration weights in *jac*, so the momentum operator is Hermitian and the norm is conserved.
# In addition, most of the wave function will move far away from the nucleus, which is why a large maximum distance is necessary (here 455 atomic units, i.e. 24 nm).

# %%
nr = 1250  # number of grid points for the radial part
dr = 0.02  # step size of the radial grid close to the nucleus
r_max = 455.0  # maximal distance from the nucleus
i_r = np.arange(1, nr + 1)
rs = dr * i_r + (r_max - dr * nr) * (i_r / nr) ** 2  # radial grid with smoothly increasing spacing

l = 0  # l for the ground state

# calculation of the first and second derivative matrices including the boundary conditions
from classes_and_functions import calculate_FDM_coefficients_DBC

# r = 0 is included for the correct distance to the first grid point and removed again afterwards
_, second, drs = calculate_FDM_coefficients_DBC(np.concatenate(([0.0], rs)), order=1, return_dx=True)
second, drs = second[1:], drs[1:]
second_deriv = build_derivative_matrices(second, nr, 1, neumann=False)

from classes_and_functions import build_jacobi_det_grid

jac = build_jacobi_det_grid(drs, nr, order=1)

# central difference (R[i + 1] - R[i - 1]) / (r[i + 1] - r[i - 1]), where the denominator is 2 * jac[i]
first_deriv = ssp.diags([-0.5 / jac[1:], 0.5 / jac[:-1]], offsets=[-1, 1]).tocsr()

# plot grid points and jacobian to get some idea about the grid
# print(rs[-1])
# plt.figure()
# plt.plot(rs)
# plt.show()

# plt.figure()
# plt.plot(jac)
# plt.show()

pot = -ssp.diags(1 / rs)  # Coulomb potential
kin_r = -0.5 * second_deriv  # kinetic energy


def kin_ang(l: int) -> ssp.dia_matrix:
    """Build the angular part of the kinetic energy.

    Args:
        l: Azimuthal quantum number.

    Returns:
        Diagonal matrix of the centrifugal term.
    """
    return 0.5 * ssp.diags(l * (l + 1) / rs**2)


H0 = kin_r + kin_ang(l) + pot  # total static Hamiltonian

# shift-invert around -0.5 (exact ground state energy) converges a lot faster than searching for the smallest real part
evals, evecs = ssla.eigs(H0.tocsc(), k=10, sigma=-0.5)
# sorting eigenvalues and eigenvectors starting from the smallest
evals = evals.real
ids_sort = np.argsort(evals)
evals = evals[ids_sort]
evecs = evecs[:, ids_sort]
evecs = evecs / np.sqrt(jac.dot(np.abs(evecs) ** 2))  # normalization on the non-uniform grid

print("The first 10 eigenvalues are:\n", evals[:10])
print(
    "Calculating the first 10 quantum numbers under the exact solution we arrive at (should be around the integers 1 to 10):\n",
    1 / np.sqrt(-2 * evals[:10]),
)
print(f"Maximal distance from the center of the atom {rs[-1]} atomic units.")
# Plot the ground state of the channel l=0
plt.figure()
plt.plot(rs, np.abs(evecs[:, 0] / rs) ** 2)
plt.xlabel(r"r [a.$\,$u.]")
plt.ylabel(r"probability density [arb.$\,$u.]")
plt.title("Ground state")
plt.xlim(0, 10)
plt.show()

# %% [markdown]
# For the coupling to an external field that is linearly polarized in the z direction, the matrix elements of the dynamic Hamiltonian have to be determined in this basis.
# This requires the so-called cosine integrals, which are collected in the function Cll.
# The radial part stays in sparse matrix form.
# Since the excitation cannot change the magnetic quantum number, it is fixed to 0.
# A maximum lmax of the azimuthal quantum number is set and checked for convergence.
# For the iterative method, a maximum number of iterations is set.
# In addition, the following parameters are set:
# - central pulse frequency omega
# - number of optical cycles Nopt
# - amplitude of the electric field E_0
# - number of time steps nt

# %%
lmax = 6  # max azimuthal quantum number
N_iter_max = 50  # max number of iterations
nt = 10001  # number of time steps
omega = 1.0  # central pulse frequency
Nopt = 15  # number of optical cycles
E_0 = np.sqrt(2 * 3.5e20 / (8.854e-12 * 3e8)) / 5.142207e11  # electric field strength

t_end = Nopt * 2 * np.pi / omega  # pulse end time
ts = np.linspace(0, t_end, nt)  # times of evaluation and propagation
dt = ts[1] - ts[0]  # time step
print(dt)


# cosine matrix elements
def Cll(l1: int, l2: int) -> float:
    """Calculate the matrix element of cos(theta) between two spherical harmonics with m = 0.

    Args:
        l1: Azimuthal quantum number of the first spherical harmonic.
        l2: Azimuthal quantum number of the second spherical harmonic.

    Returns:
        Cosine matrix element, which is 0 unless l1 and l2 differ by 1.
    """
    if l2 == l1 + 1:
        return (l1 + 1) / np.sqrt((2 * l1 + 3) * (2 * l1 + 1))
    elif l2 == l1 - 1:
        return l1 / np.sqrt((2 * l1 + 1) * (2 * l1 - 1))
    else:
        return 0


# %% [markdown]
# The pulse shape is known for the electric field, since it is defined by the envelope.
# In the velocity gauge, however, we need the magnetic vector potential, which in the Weyl gauge corresponds to the negative time integral of the electric field.
# This integral is calculated below using a quadrature.

# %%
from classes_and_functions import venvelope


def Et(t: float | np.ndarray) -> np.ndarray:
    """Calculate the electric field of the pulse.

    Args:
        t: Time.

    Returns:
        Electric field at time t.
    """
    return E_0 * venvelope(t, t_end) * np.cos(omega * t)


# Gauss-Legendre quadrature with 5 points for all time intervals at once
nodes, weights = np.polynomial.legendre.leggauss(5)
E_nodes = Et(ts[:-1, None] + 0.5 * dt * (nodes + 1))
As = np.concatenate(([0.0], -np.cumsum(0.5 * dt * E_nodes.dot(weights))))
As_mid = 0.5 * (As[:-1] + As[1:])  # vector potential in the middle of the time steps

plt.figure()
plt.plot(ts, As, label="$A(t)$")
plt.plot(ts, Et(ts), label="$E(t)$")
plt.xlabel(r"time [a.$\,$u.]")
plt.ylabel(r"vector potential/electric field [a.$\,$u.]")
plt.title("Magnetic vector potential and electric field over time")
plt.legend()
plt.show()

# %% [markdown]
# Due to the finite difference method with 3 points, the matrix representations of the diagonal (OD) and off-diagonal (OND) operators are tridiagonal.
# Since OD does not couple the angular momentum channels, all channels can be combined into a single large tridiagonal matrix.
# This matrix does not depend on time, so its LU decomposition is needed only once (LAPACK routine *gttrf*).
# The system of linear equations is then solved in each iteration with *gttrs* for all channels at the same time.
# For clarity, the off-diagonal operators are stored in a Python *dictionary* and also assembled into the block matrix OND_mat.
#
# The matrix elements of the momentum operator follow from $\hat{p}_z=\text{i}[\hat{H}_0,\hat{z}]$
# $$\langle \ell|\hat{p}_z|\ell'\rangle = -\text{i}\,c_{\ell\ell'}\left(\frac{\partial}{\partial r} - \frac{\ell(\ell+1)-\ell'(\ell'+1)}{2r}\right),$$
# where $c_{\ell\ell'}$ are the cosine integrals.

# %%
OND = {}
OD = []
# The sign of the 1/r term follows from p_z = i[H_0, z].
for l1 in range(lmax):
    OD.append(ssp.eye(nr) + dt * 0.5j * (kin_r + kin_ang(l1) + pot))

    for l2 in range(lmax):
        if abs(l1 - l2) == 1:  # all other cosine matrix elements vanish
            Hkk = -1j * Cll(l1, l2) * (first_deriv - ssp.diags((l1 * (l1 + 1) - l2 * (l2 + 1)) / (2 * rs)))
            OND[(l1, l2)] = (0.5j * Hkk * dt).tocsr()

# all channels in a single matrix
OD_mat = ssp.block_diag(OD).tocsr()
OD_conj = OD_mat.conj()  # 1 - 0.5j * dt * H_0 for the right hand side
OND_mat = ssp.bmat([[OND.get((l1, l2)) for l2 in range(lmax)] for l1 in range(lmax)]).tocsr()

# LU decomposition of the tridiagonal matrix OD_mat, which is needed only once
gttrf, gttrs = get_lapack_funcs(("gttrf", "gttrs"), dtype=np.complex128)
dl, d, du, du2, ipiv, info = gttrf(OD_mat.diagonal(-1), OD_mat.diagonal(0), OD_mat.diagonal(1))
assert info == 0


def solve_OD(b: np.ndarray) -> np.ndarray:
    """Solve OD x = b for all channels at once.

    Args:
        b: Right hand side of shape (lmax, nr).

    Returns:
        Solution x of shape (lmax, nr).
    """
    return gttrs(dl, d, du, du2, ipiv, b.ravel())[0].reshape(b.shape)


# %% [markdown]
# Now the algorithm is implemented and the observables are calculated over time.
# In each time step,
# $$\left(1+\frac{\text{i}\Delta t}{2}\hat{H}\right)b_{k+1} = \left(1-\frac{\text{i}\Delta t}{2}\hat{H}\right)b_k = \varphi_k$$
# is solved, with the vector potential evaluated in the middle of the time step.
# This conserves the norm up to rounding errors.
# Everything is kept functional, and *typing* is used for clarity.
# The cell took about 25 s to run on my computer.

# %%
invrs2 = 1 / rs**2
clls = np.array([Cll(l, l + 1) for l in range(lmax - 1)])  # cosine integrals between neighboring channels


def calculate_acceleration_dipole_moment(bk: np.ndarray) -> float:
    """Calculate the acceleration of the dipole moment in z-direction as in the referenced paper.

    Args:
        bk: Basis coefficients of shape (lmax, nr).

    Returns:
        Acceleration of the dipole moment.
    """
    # only neighboring channels are coupled, (l, l + 1) and (l + 1, l) are complex conjugates of each other
    return 2 * clls.dot((bk[:-1].conj() * bk[1:]).real.dot(jac * invrs2))


def calculate_dipole_moment(bk: np.ndarray) -> float:
    """Calculate the dipole moment in z-direction.

    This is the integral of r * cos(theta), which contains the cosine integrals.

    Args:
        bk: Basis coefficients of shape (lmax, nr).

    Returns:
        Dipole moment.
    """
    return 2 * clls.dot((bk[:-1].conj() * bk[1:]).real.dot(jac * rs))


def calculate_prob_density(bk: np.ndarray) -> np.ndarray:
    """Calculate the radial probability density |R_l(r, t)|^2 summed over all l for the animation.

    Args:
        bk: Basis coefficients of shape (lmax, nr).

    Returns:
        Radial probability density of shape (nr,).
    """
    return np.sum(np.abs(bk) ** 2, axis=0)


def iteration(i_t: int, betakm1: np.ndarray) -> np.ndarray:
    """Perform a single iteration step for the next beta (all channels at once).

    Args:
        i_t: Index of the time step.
        betakm1: Previous beta of shape (lmax, nr).

    Returns:
        Next beta of shape (lmax, nr).
    """
    return solve_OD(-As_mid[i_t - 1] * OND_mat.dot(betakm1.ravel()).reshape(betakm1.shape))


def create_phik(i_t: int, bk: np.ndarray) -> np.ndarray:
    """Calculate the right hand side phi_k = (1 - 0.5j * dt * H) b_k including the static Hamiltonian.

    Args:
        i_t: Index of the time step.
        bk: Basis coefficients of shape (lmax, nr).

    Returns:
        Right hand side of shape (lmax, nr).
    """
    b = bk.ravel()
    return (OD_conj.dot(b) - As_mid[i_t - 1] * OND_mat.dot(b)).reshape(bk.shape)


def time_step(i_t: int, bk: np.ndarray) -> np.ndarray:
    """Perform a single time step of the algorithm from ts[i_t - 1] to ts[i_t].

    Args:
        i_t: Index of the time step.
        bk: Basis coefficients of shape (lmax, nr).

    Returns:
        Basis coefficients of the next time step of shape (lmax, nr).
    """
    tol = 1e-16  # tolerance relative to the norm of the state, smaller corrections are below double precision
    beta = solve_OD(create_phik(i_t, bk))  # zeroth element of the iterative method
    bknew = beta.copy()  # basis coefficents of the next time step
    max_error = tol * np.linalg.norm(beta)
    for _ in range(N_iter_max):
        beta = iteration(i_t, beta)
        bknew += beta  # add next iteration to bknew
        if np.linalg.norm(beta) < max_error:
            break
    return bknew


def run_sim(bk: np.ndarray, Rr_t: np.ndarray, dip: np.ndarray, acc_dip: np.ndarray) -> None:
    """Run the simulation and override the observables.

    Args:
        bk: Basis coefficients of shape (lmax, nr), get initialized with the ground state.
        Rr_t: Radial probability density over time of shape (nt, nr), gets overwritten.
        dip: Dipole moment over time of shape (nt,), gets overwritten.
        acc_dip: Acceleration of the dipole moment over time of shape (nt,), gets overwritten.
    """
    bk[:] = 0.0
    bk[0] = evecs[:, 0]  # start in the ground state

    # calculate the observables at time t=0
    acc_dip[0] = calculate_acceleration_dipole_moment(bk)
    dip[0] = calculate_dipole_moment(bk)
    Rr_t[0] = calculate_prob_density(bk)
    # start the propagation
    for i_t in range(1, nt):
        bk = time_step(i_t, bk)
        # calculate the observables at time t
        acc_dip[i_t] = calculate_acceleration_dipole_moment(bk)
        dip[i_t] = calculate_dipole_moment(bk)
        Rr_t[i_t] = calculate_prob_density(bk)


bk = np.empty((lmax, nr), dtype=np.complex128)
acc_dip = np.empty((nt,), dtype=np.complex128)
dip = np.empty((nt,), dtype=np.complex128)
Rr_t = np.empty((nt, nr), dtype=np.float64)
run_sim(bk, Rr_t, dip, acc_dip)
print("Norm at the end of the pulse (should be 1):", jac.dot(Rr_t[-1]))

# %% [markdown]
# Below, the radial probability density is shown in an animation and the observables are plotted.

# %%
from matplotlib import animation

fig, ax = plt.subplots()

(line,) = ax.plot(rs, Rr_t[0])
plt.xlim(rs[0], 30)
plt.xlabel(r"r$\,$[a.$\,$u.]")
plt.ylabel(r"radial probability density$\,$[arb.$\,$u.]")
plt.grid()


def init() -> tuple[plt.Line2D]:
    """Clear the line for the start of the animation.

    Returns:
        Line that is redrawn.
    """
    line.set_ydata([np.nan] * nr)
    return (line,)


def animate(i: int) -> tuple[plt.Line2D]:
    """Update the line for one frame of the animation.

    Args:
        i: Index of the frame.

    Returns:
        Line that is redrawn.
    """
    line.set_ydata(Rr_t[i])  # update the data.
    return (line,)


ani = animation.FuncAnimation(fig, animate, frames=nt, init_func=init, interval=2, blit=True)

plt.show()

# %%
plt.figure()
plt.plot(ts, dip.real)
plt.xlabel(r"time$\,$[a.$\,$u.]")
plt.ylabel(r"dipole moment$\,$[a.$\,$u.]")
plt.show()

plt.figure()
plt.plot(ts, acc_dip.real)
plt.xlabel(r"time$\,$[a.$\,$u.]")
plt.ylabel(r"dipole moment acceleration$\,$[a.$\,$u.]")
plt.show()

# %% [markdown]
# Once the acceleration of the dipole moment is known, the spectrum of the emitted radiation can be calculated with a Fourier transform.
# Since the acceleration does not vanish exactly at the end of the pulse, it is first multiplied by a Hann window.
# Otherwise, the high harmonics would be hidden by spectral leakage.
#
# Caution: With the grid chosen here, the harmonics up to the 11th order are converged.
# The higher orders are too weak to be resolved reliably.

# %%
fft_acc_dip = np.abs(np.fft.fft(acc_dip * np.hanning(nt))) ** 2  # Hann window against spectral leakage
freq = np.fft.fftfreq(nt, d=dt)
sort_freq = np.argsort(freq)
omegas = 2 * np.pi * freq[sort_freq]
fft_acc_dip = fft_acc_dip[sort_freq]

# plot of the high harmonic spectrum
fig, ax = plt.subplots()
plt.title("High harmonic spectrum")
plt.plot(np.real(omegas / omega), fft_acc_dip)
ax.set_yscale("log")
ax.set_xlabel(r"freq$\,$[$\omega$]")
ax.set_ylabel(r"intensity$\,$[arb.$\,$u.]")
plt.xlim(0, 12)
minor_ticks = np.arange(1, 12, 2)
ax.set_xticks(minor_ticks, minor=True)
plt.grid(which="minor", linewidth=1.5, axis="x")
plt.show()

# %% [markdown]
# The calculations are neither in the regime dominated by multiphoton processes nor in that of tunnel ionization.
# This can be seen from the Keldysh parameter, which is neither much smaller nor much larger than 1.
# See the following code cell.

# %%
Up = E_0**2 / (4 * omega**2)  # ponderomotive energy
Ip = -evals[0]  # ionisation energy
keldysh = np.sqrt(Ip / (2 * Up))
print("Keldysh parameter:", keldysh)
print("Cutoff:", (3.17 * Up + Ip) / omega)
