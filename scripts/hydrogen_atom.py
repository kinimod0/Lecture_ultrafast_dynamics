# %% [markdown]
# # High harmonic generation: hydrogen atom
# We now replace the artificial atom from *high_harmonic_generation.py* by a real one, the hydrogen atom in three dimensions.
# A grid in three dimensions would need far too many points.
# Instead, we use the spherical symmetry of the atom, which reduces the problem to a few coupled one-dimensional equations.
#
# In this script, you will
# - expand the wave function in spherical harmonics and derive the equations for its radial parts,
# - solve them with the *Matrix Iterative Method* of Nurhuda and Faisal (https://doi.org/10.1103/PhysRevA.60.3125),
# - see what happens to the electron if a single photon is enough to ionize the atom.
#
# We use atomic units, $\hbar = m_{\text{e}} = e = 4\pi\varepsilon_0 = 1$, so the ground state has the energy $-1/2$.
# The laser is linearly polarized in the $z$ direction, and we use the dipole approximation.
#
# ### Radial equation
# Without the laser, the Hamiltonian is $\hat{H}_0 = \hat{p}^2/2 - 1/r$.
# We expand the wave function in spherical harmonics and split off a factor $1/r$,
# $$\Psi(\vec{r}, t) = \sum_{\ell} \frac{R_{\ell}(r, t)}{r}\, Y_{\ell,0}(\theta,\varphi).$$
# The spherical harmonics are eigenfunctions of the angular part of the kinetic energy.
# The factor $1/r$ removes the first derivative from the radial part, and each $R_{\ell}$ obeys a one-dimensional Schrödinger equation,
# $$\text{i}\frac{\partial}{\partial t} R_{\ell}(r, t) = \left\{-\frac{1}{2}\frac{\partial^2}{\partial r^2} + \frac{\ell(\ell+1)}{2r^2} - \frac{1}{r}\right\}R_{\ell}(r, t).$$
# The boundary conditions are $R_{\ell} = 0$ at $r=0$ and at the end of the grid.
#
# Only $m = 0$ is needed: the ground state has $m = 0$, and a field in the $z$ direction does not change $m$, since the system stays symmetric under rotations around the $z$ axis.

# %%
# %matplotlib widget
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as ssp
import scipy.sparse.linalg as ssla
from scipy.linalg import get_lapack_funcs

from helpers import build_derivative_matrices

# %% [markdown]
# ### Grid and ground state
# The spacing of the grid increases smoothly with the distance,
# $$r_i = \Delta r\,i + c\,i^2,\quad i=1,2,\dots$$
# It is very fine close to the nucleus, where the wave function has a kink and the Coulomb potential diverges.
# This is important for the weak high harmonics.
# The maximum distance has to be large, because the electron can move far away from the nucleus (here 300 atomic units, i.e. 16 nm).
#
# The derivatives are calculated with 3 points, so that their matrices are tridiagonal.
# Systems of linear equations with tridiagonal matrices can be solved very fast, which we will use for the time propagation.
# For the first derivative, we use the central difference $(R_{i+1}-R_{i-1})/(r_{i+1}-r_{i-1})$.
# Its matrix is antisymmetric with respect to the integration weights in *jac*, so the momentum operator is Hermitian and the norm is conserved.
#
# The next cell calculates the first 10 states with $\ell = 0$ and compares them with the exact solution.

# %%
nr = 1250  # number of grid points for the radial part
dr = 0.02  # step size of the radial grid close to the nucleus
r_max = 300.0  # maximal distance from the nucleus
i_r = np.arange(1, nr + 1)
rs = dr * i_r + (r_max - dr * nr) * (i_r / nr) ** 2  # radial grid with smoothly increasing spacing

l = 0  # l for the ground state

# calculation of the first and second derivative matrices including the boundary conditions
from helpers import finite_difference_coefficients

# r = 0 is included for the correct distance to the first grid point and removed again afterwards
_, second, drs = finite_difference_coefficients(np.concatenate(([0.0], rs)), order=1, return_dx=True)
second, drs = second[1:], drs[1:]
second_deriv = build_derivative_matrices(second, nr, 1, neumann=False)

from helpers import build_jacobi_det_grid

jac = build_jacobi_det_grid(drs, nr, order=1)

# central difference (R[i + 1] - R[i - 1]) / (r[i + 1] - r[i - 1]), where the denominator is 2 * jac[i]
first_deriv = ssp.diags([-0.5 / jac[1:], 0.5 / jac[:-1]], offsets=[-1, 1]).tocsr()

# plot grid points and jacobian to get some idea about the grid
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
plt.plot(rs, np.abs(evecs[:, 0] / rs) ** 2, label="numerical")
plt.plot(rs, 4 * np.exp(-2 * rs), "k--", label="exact")
plt.xlabel(r"r [a.$\,$u.]")
plt.ylabel(r"$|\Psi_0(r)|^2$ [a.$\,$u.]")
plt.title("Ground state")
plt.xlim(0, 10)
plt.grid()
plt.legend()
plt.show()

# %% [markdown]
# ### Coupling to the laser
# In the velocity gauge, the laser enters through the vector potential $A(t)$ with $E(t) = -\dot{A}(t)$,
# $$\hat{H}(t) = \frac{1}{2}\left(\hat{\vec{p}} + A(t)\,\vec{e}_z\right)^2 - \frac{1}{r} = \hat{H}_0 + A(t)\,\hat{p}_z + \frac{A(t)^2}{2}.$$
# The last term depends only on time.
# It changes only the global phase of the wave function, so we can drop it.
#
# The spectrum does not depend on the gauge, but the numerical effort does.
# In the length gauge, which we used for the 1D atom, the wave function of a free electron contains the additional phase factor $\mathrm{e}^{\mathrm{i}A(t)z}$.
# Far away from the nucleus, this factor changes quickly with the angle, and many more values of $\ell$ would be needed.
#
# The operator $\hat{p}_z$ couples different $\ell$.
# We obtain its matrix elements from the commutator $\hat{p}_z=\text{i}[\hat{H}_0,\hat{z}]$ with $z = r\cos\theta$,
# $$\langle \ell|\hat{p}_z|\ell'\rangle = -\text{i}\,c_{\ell\ell'}\left(\frac{\partial}{\partial r} - \frac{\ell(\ell+1)-\ell'(\ell'+1)}{2r}\right).$$
# Here, $c_{\ell\ell'} = \langle Y_{\ell,0}|\cos\theta|Y_{\ell',0}\rangle$ are the cosine integrals, which are calculated by the function *cos_matrix_element*.
# They vanish unless $\ell' = \ell \pm 1$: a photon changes the angular momentum by one, the selection rule for dipole transitions.
#
# The next cell sets the parameters.
# The frequency $\omega = 1$ (27.2 eV) corresponds to a wavelength of 46 nm.
# The field strength is about 1, which is as strong as the field of the proton at the Bohr radius.
# Only the channels $\ell = 0, \dots, \text{lmax}-1$ are included.

# %%
lmax = 8  # max azimuthal quantum number
N_iter_max = 50  # max number of iterations
nt = 5001  # number of time steps
omega = 1.0  # central pulse frequency
Nopt = 15  # number of optical cycles
E_0 = np.sqrt(2 * 3.5e20 / (8.854e-12 * 3e8)) / 5.142207e11  # electric field strength for an intensity of 3.5e20 W/m^2

t_end = Nopt * 2 * np.pi / omega  # pulse end time
ts = np.linspace(0, t_end, nt)  # times of evaluation and propagation
dt = ts[1] - ts[0]  # time step
print("Time step:", dt)
print("Electric field strength:", E_0)


# cosine matrix elements
def cos_matrix_element(l1: int, l2: int) -> float:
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
# ### Pulse
# The electric field is defined by its envelope, $E(t) = E_0 \sin^2(\pi t/T_{\text{end}}) \cos(\omega t)$.
# The vector potential is its negative integral, $A(t) = -\int_0^t E(t')\,\mathrm{d}t'$, which we calculate with a Gauss-Legendre quadrature.

# %%
from helpers import venvelope


def electric_field(t: float | np.ndarray) -> np.ndarray:
    """Calculate the electric field of the pulse.

    Args:
        t: Time.

    Returns:
        Electric field at time t.
    """
    return E_0 * venvelope(t, t_end) * np.cos(omega * t)


# Gauss-Legendre quadrature with 5 points for all time intervals at once
nodes, weights = np.polynomial.legendre.leggauss(5)
E_nodes = electric_field(ts[:-1, None] + 0.5 * dt * (nodes + 1))
As = np.concatenate(([0.0], -np.cumsum(0.5 * dt * E_nodes.dot(weights))))
As_mid = 0.5 * (As[:-1] + As[1:])  # vector potential in the middle of the time steps

plt.figure()
plt.plot(ts, As, label="$A(t)$")
plt.plot(ts, electric_field(ts), label="$E(t)$")
plt.xlabel(r"time [a.$\,$u.]")
plt.ylabel(r"vector potential/electric field [a.$\,$u.]")
plt.title("Magnetic vector potential and electric field over time")
plt.legend()
plt.grid()
plt.show()

# %% [markdown]
# ### Time propagation
# As for the 1D atom, we use the Crank-Nicolson method.
# In each time step, we have to solve
# $$\left(1+\frac{\text{i}\Delta t}{2}\hat{H}\right)b_{k+1} = \left(1-\frac{\text{i}\Delta t}{2}\hat{H}\right)b_k = \varphi_k,$$
# where the vector $b_k$ contains the values of all $R_{\ell}$ on the grid, and $\hat{H}$ is evaluated in the middle of the time step.
# The laser couples the channels, so this matrix is no longer tridiagonal, and it changes with time.
#
# The idea of the method is to split the matrix into two parts,
# $$1+\frac{\text{i}\Delta t}{2}\hat{H} = \underbrace{1+\frac{\text{i}\Delta t}{2}\hat{H}_0}_{\text{OD}} + A(t)\,\underbrace{\frac{\text{i}\Delta t}{2}\hat{p}_z}_{\text{OND}}.$$
# OD does not couple the channels and does not depend on time, so its LU decomposition is needed only once.
# We move the other part to the right side of the equation and solve it iteratively,
# $$\text{OD}\,\beta_0 = \varphi_k,\qquad \text{OD}\,\beta_{n} = -A(t)\,\text{OND}\,\beta_{n-1},\qquad b_{k+1} = \sum_n \beta_n.$$
# This is a geometric series of matrices.
# It converges fast if the time step is short, because each term contains one more factor of $\Delta t$.
# Each iteration also contains one more factor $A(t)\,\hat{p}_z$, which stands for the absorption or emission of one more photon.
# This gives the method its name.
#
# The next cell builds the matrices.
# All channels are combined into one large tridiagonal matrix OD_mat, which is decomposed with the LAPACK routine *gttrf* and used in *gttrs*.

# %%
OND = {}
OD = []
# The sign of the 1/r term follows from p_z = i[H_0, z].
for l1 in range(lmax):
    OD.append(ssp.eye(nr) + dt * 0.5j * (kin_r + kin_ang(l1) + pot))

    for l2 in range(lmax):
        if abs(l1 - l2) == 1:  # all other cosine matrix elements vanish
            derivative = first_deriv - ssp.diags((l1 * (l1 + 1) - l2 * (l2 + 1)) / (2 * rs))
            Hkk = -1j * cos_matrix_element(l1, l2) * derivative
            OND[(l1, l2)] = (0.5j * Hkk * dt).tocsr()

# all channels in a single matrix
OD_mat = ssp.block_diag(OD).tocsr()
OD_conj = OD_mat.conj()  # 1 - 0.5j * dt * H_0 for the right hand side
OND_mat = ssp.bmat([[OND.get((l1, l2)) for l2 in range(lmax)] for l1 in range(lmax)]).tocsr()

# LU decomposition of the tridiagonal matrix OD_mat, which is needed only once
gttrf, gttrs = get_lapack_funcs(("gttrf", "gttrs"), dtype=np.complex128)
dl, d, du, du2, ipiv, info = gttrf(OD_mat.diagonal(-1), OD_mat.diagonal(0), OD_mat.diagonal(1))
assert info == 0


def solve_off_diagonal(b: np.ndarray) -> np.ndarray:
    """Solve OD x = b for all channels at once.

    Args:
        b: Right hand side of shape (lmax, nr).

    Returns:
        Solution x of shape (lmax, nr).
    """
    return gttrs(dl, d, du, du2, ipiv, b.ravel())[0].reshape(b.shape)


# %% [markdown]
# The next cell contains the iteration and calculates the observables at each time step.
# We need the acceleration of the electron for the spectrum.
# According to Ehrenfest's theorem, it is given by the force of the nucleus and the force of the laser,
# $$\frac{\mathrm{d}^2}{\mathrm{d}t^2}\langle z\rangle = -\left\langle\frac{\cos\theta}{r^2}\right\rangle - E(t).$$
# The second term contains only frequencies close to $\omega$ and does not contribute to the higher harmonics.
# We therefore calculate only $\langle\cos\theta/r^2\rangle$.
#
# The cell needs about 15 s.
# At the end, it prints the occupation of the ground state and of the channels.

# %%
invrs2 = 1 / rs**2
# cosine integrals between neighboring channels
clls = np.array([cos_matrix_element(l, l + 1) for l in range(lmax - 1)])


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
    return solve_off_diagonal(-As_mid[i_t - 1] * OND_mat.dot(betakm1.ravel()).reshape(betakm1.shape))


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
    beta = solve_off_diagonal(create_phik(i_t, bk))  # zeroth element of the iterative method
    bknew = beta.copy()  # basis coefficents of the next time step
    max_error = tol * np.linalg.norm(beta)
    for _ in range(N_iter_max):
        beta = iteration(i_t, beta)
        bknew += beta  # add next iteration to bknew
        if np.linalg.norm(beta) < max_error:
            break
    return bknew


def run_sim(bk: np.ndarray, Rr_t: np.ndarray, dip: np.ndarray, acc_dip: np.ndarray) -> np.ndarray:
    """Run the simulation and override the observables.

    Args:
        bk: Basis coefficients of shape (lmax, nr), get initialized with the ground state.
        Rr_t: Radial probability density over time of shape (nt, nr), gets overwritten.
        dip: Dipole moment over time of shape (nt,), gets overwritten.
        acc_dip: Acceleration of the dipole moment over time of shape (nt,), gets overwritten.

    Returns:
        Basis coefficients at the end of the pulse of shape (lmax, nr).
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
    return bk


bk = np.empty((lmax, nr), dtype=np.complex128)
acc_dip = np.empty((nt,), dtype=np.complex128)
dip = np.empty((nt,), dtype=np.complex128)
Rr_t = np.empty((nt, nr), dtype=np.float64)
bk = run_sim(bk, Rr_t, dip, acc_dip)
print("Norm at the end of the pulse (should be 1):", jac.dot(Rr_t[-1]))
print("Occupation of the ground state:", np.abs((jac * evecs[:, 0].conj()).dot(bk[0])) ** 2)
print("Occupation of the channels l = 0, 1, ...:", (np.abs(bk) ** 2).dot(jac))

# %% [markdown]
# ### Ionization
# The occupations show that the pulse ionizes the atom almost completely: less than 1 % is left in the ground state.
# About 91 % of the electron is in the channel $\ell = 1$, so it has absorbed one photon.
#
# This is the photoelectric effect.
# The photon energy $\omega = 1$ is larger than the ionization energy $I_{\text{p}} = 1/2$, so a single photon is enough.
# The electron leaves the atom with the kinetic energy $\omega - I_{\text{p}} = 1/2$, which corresponds to a velocity of 1.
#
# The animation shows the radial probability density $\sum_{\ell}|R_{\ell}(r, t)|^2$ close to the nucleus.
# The second plot shows it at the end of the pulse up to larger distances, where you can see the electron moving away.

# %%
from matplotlib import animation

fig, ax = plt.subplots()

(line,) = ax.plot(rs, Rr_t[0])
plt.xlim(rs[0], 30)
plt.xlabel(r"r$\,$[a.$\,$u.]")
plt.ylabel(r"radial probability density$\,$[a.$\,$u.]")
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

# plot of the radial probability density at the end of the pulse
plt.figure()
plt.plot(rs, Rr_t[-1])
plt.title("End of the pulse")
plt.xlabel(r"r$\,$[a.$\,$u.]")
plt.ylabel(r"radial probability density$\,$[a.$\,$u.]")
plt.xlim(0, 200)
plt.grid()
plt.show()

# %% [markdown]
# ### Dipole moment and acceleration
# The dipole moment is plotted as the mean position $\langle z\rangle$ of the electron, without the sign of its charge.
# The second plot shows $\langle\cos\theta/r^2\rangle$.
# It becomes small in the second half of the pulse, although the field is still strong: the electron is far away and hardly feels the nucleus any more.

# %%
plt.figure()
plt.plot(ts, dip.real)
plt.xlabel(r"time$\,$[a.$\,$u.]")
plt.ylabel(r"dipole moment$\,$[a.$\,$u.]")
plt.grid()
plt.show()

plt.figure()
plt.plot(ts, acc_dip.real)
plt.xlabel(r"time$\,$[a.$\,$u.]")
plt.ylabel(r"dipole moment acceleration$\,$[a.$\,$u.]")
plt.grid()
plt.show()

# %% [markdown]
# ### Spectrum
# Before we look at the spectrum, we calculate the Keldysh parameter and the cutoff $I_{\text{p}} + 3.17\,U_{\text{p}}$ of the three-step model, as for the 1D atom.

# %%
Up = E_0**2 / (4 * omega**2)  # ponderomotive energy
Ip = -evals[0]  # ionization energy
cutoff = (3.17 * Up + Ip) / omega  # in units of the laser frequency
print("Keldysh parameter:", np.sqrt(Ip / (2 * Up)))
print("Cutoff:", cutoff)

# %% [markdown]
# The spectrum is the squared Fourier transform of the acceleration.
# As for the 1D atom, we first multiply it by a Hann window, since it does not vanish exactly at the end of the pulse.

# %%
fft_acc_dip = np.abs(np.fft.fft(acc_dip * np.hanning(nt))) ** 2  # Hann window against spectral leakage
freq = np.fft.fftfreq(nt, d=dt)
sort_freq = np.argsort(freq)
omegas = 2 * np.pi * freq[sort_freq]
fft_acc_dip = fft_acc_dip[sort_freq]

# plot of the high harmonic spectrum up to a bit more than the cutoff
orders = omegas / omega
order_max = max(12, 1.5 * cutoff)
shown = (orders > 0) & (orders < order_max)

fig, ax = plt.subplots()
ax.set_title("High harmonic spectrum")
ax.semilogy(orders[shown], fft_acc_dip[shown])
ax.axvline(cutoff, c="k", ls="--", label="cutoff")
ax.set_xlabel(r"freq$\,$[$\omega$]")
ax.set_ylabel(r"intensity$\,$[arb. u.]")
ax.set_xlim(0, order_max)
ax.set_xticks(np.arange(1, order_max, 2))
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# Again, only odd harmonics appear.
# Each photon changes $\ell$ by one and therefore the parity of the state.
# Emitting one photon and returning to the same state is only possible after absorbing an odd number of photons.
#
# There is no plateau.
# The intensity drops by at least three orders of magnitude from one harmonic to the next, and the cutoff is even below the 3rd order.
# The Keldysh parameter is 1, but it does not help here: it distinguishes between tunneling and the absorption of many photons, which only makes sense for $\omega \ll I_{\text{p}}$.
# For the plateau, we need a smaller frequency, see exercise 3.
#
# Caution: With the parameters chosen here, the intensities of the harmonics up to the 11th order have an error of about 0.2 % or less.
# The higher orders are too weak to be resolved reliably.

# %% [markdown]
# **Exercises**
# 1. **Fermi's golden rule:** for a weak field with $\omega = 1$, the exact ionization rate of hydrogen is $\Gamma = 0.181\,E_0^2$.
#    Show that the ionization probability after the pulse is $P = 1 - \exp\left(-\frac{3}{8}\Gamma T_{\text{end}}\right)$, where the factor 3/8 comes from the envelope.
#    Compare it with the simulation for E_0 = 0.05 and E_0 = 0.1.
#    How far off is it for the pulse above?
# 2. **Two photons:** use omega = 0.3 with E_0 = 0.02 and E_0 = 0.04.
#    Which channel does the electron end up in, and how does the ionization probability depend on E_0?
# 3. **Plateau:** use omega = 0.08, E_0 = 0.07, Nopt = 4 and lmax = 12.
#    Calculate the cutoff before you run the script.
#    Compare the spectrum and the occupation of the channels with the results above.
# 4. **Convergence:** repeat exercise 3 with lmax = 4, 6 and 8.
#    How can you see from the occupation of the channels whether lmax is large enough?
# 5. **Richardson extrapolation:** the error is proportional to $\Delta t^2$ and to the square of the grid spacing.
#    Run exercise 3 a second time with half as many points in time and space (nt = 2501, nr = 625, dr = 0.04), and save *acc_dip* of both runs.
#    How can you combine both results at the same times, so that the leading errors cancel?
#    How much does the spectrum change, and what would the same precision cost with a finer grid?
# 6. **Iterations:** count the iterations in *time_step*.
#    How does their number depend on the time step and on the field strength?
#    Explain this with the geometric series.
# 7. **Matrix elements:** derive the matrix elements of $\hat{p}_z$ from the commutator.

# %% [markdown]
# **Expected results and further reading**
#
# To check your results of the exercises, compare them with [docs/expected_results.md](../docs/expected_results.md#hydrogen-atom).
#
# Publications and textbooks on this topic are listed in [docs/references.md](../docs/references.md#hydrogen-atom).
