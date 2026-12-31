# %% [markdown]
# # High harmonic generation
# An atom in a strong laser field emits light at multiples of the laser frequency, the high harmonics.
# They are the basis of attosecond physics, because many harmonics together form light pulses that are shorter than a femtosecond.
# Here, we simulate this process for an artificial one-dimensional atom with a single electron.
#
# In this script, you will
# - solve the time-dependent Schrödinger equation on a grid, without perturbation theory,
# - calculate the emitted spectrum from the motion of the electron,
# - compare it with the three-step model, which explains the process with a classical electron.
#
# The Hamiltonian in the dipole approximation and the length gauge is
# $$\hat{H}(t) = \frac{1}{2}\hat{p}^2 + V(\hat{x}) + E_0 \hat{x} f(t) \cos(\omega t),$$
# with the envelope of the pulse $f(t) = \sin^2(\pi t / T_{\text{end}})$ for $0 \le t \le T_{\text{end}}$.
# The atom is described by the soft-core potential
# $$V(x) = -\frac{\alpha V_0}{\sqrt{(\beta x)^2 + \alpha^2}},$$
# which behaves like a Coulomb potential for large $|x|$, but stays finite at $x=0$.
#
# **Atomic units:** we set $\hbar = m_{\text{e}} = e = 4\pi\varepsilon_0 = 1$.
# The units are then given by the hydrogen atom:
#
# | Quantity | 1 a.u. |
# |---|---|
# | Length | 0.0529 nm (Bohr radius) |
# | Energy | 27.2 eV (twice the ionization energy of hydrogen) |
# | Time | 24.2 as |
# | Electric field | $5.14 \cdot 10^{11}$ V/m |

# %%
# # %matplotlib notebook
# %matplotlib widget
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as ssp
import scipy.sparse.linalg as ssla

from helpers import Hamiltonian, venvelope, vpotential

# %% [markdown]
# ### Grid and eigenstates
# The wave function is calculated at nx points between xmin and xmax, and it vanishes outside of this region (Dirichlet boundary conditions).
# The region has to be large, because the electron can move far away from the atom during the pulse.
# Most of the points are needed close to the atom, where the potential is steep.
# We therefore use a non-uniform grid, $x = \text{sgn}(y)\, y^2$ with equally spaced $y$.
# You can also try the other grids in the comments.
#
# On a non-uniform grid, every point represents an interval of different length.
# Integrals become weighted sums, $\int |\psi|^2 \,\mathrm{d}x \approx \sum_i J_i |\psi_i|^2$, with the weights $J_i$ stored in *ham.jac*.
# This has a consequence: the matrix of the Hamiltonian is not Hermitian in the usual sense, but only with respect to this weighted scalar product.
# The eigenvectors from Scipy therefore have to be normalized again, and their overlap has to be calculated with the weights as well.
#
# The following cell calculates the lowest neigs eigenstates.
# It also plots the shape of a pulse envelope, the potential and the probability density of the first 4 states.

# %%
neigs = 8  # number of eigenstates
xmin = -160  # left end of the x interval
xmax = 160  # right end of the x interval
nx = 801  # number of x points

# different grid definitions for xmin to xmax
# random grid:
# xs = np.cumsum(np.random.rand(nx))
# xs = (xs - xs[0]) / (xs[-1] - xs[0]) * (xmax - xmin) + xmin
# linear grid:
# xs = np.linspace(xmin, xmax, nx)
# square grid:
ymax = np.sqrt(xmax)
ymin = -np.sqrt(abs(xmin))
ys = np.linspace(ymin, ymax, nx)
xs = np.sign(ys) * ys**2

# plot of the pulse envelope
ts = np.linspace(-5, 10, 101)
plt.figure()
plt.plot(ts, venvelope(ts, 5))
plt.title("Envelope function")
plt.xlabel(r"$t \,$[a.u.]")
plt.ylabel(r"$f(t)\,[1]$")
plt.grid()
plt.show()


# Building the Hamiltonian
ham = Hamiltonian(xs, order=4)
# Solving the eigensystem
evals, evecs = ssla.eigs(ham.H_0, neigs, which="SR", maxiter=1000000)
evals = evals.real
print("First few eigenvalues of the system:", evals.real)

# plot of the potential over position
plt.figure()
plt.plot(xs, vpotential(xs))
plt.title("Potential function")
plt.xlim(-5, 5)
plt.xlabel(r"$x \,$[a.u.]")
plt.ylabel(r"$V(x) \,$[a.u.]")
plt.grid()
plt.show()

# calculation of the overlap of the eigenstates in the new inner product
overlap = np.empty((neigs, neigs), dtype=np.float64)
for i in range(neigs):
    for j in range(neigs):
        overlap[i, j] = evecs[:, i].conj().dot(ham.jac * evecs[:, j]).real
    evecs[:, i] = evecs[:, i] / np.sqrt(overlap[i, i])

# plot of the probability density over position
plt.figure()
for i in range(4):
    plt.plot(xs, np.abs(evecs[:, i]) ** 2)
plt.title("Probability density")
plt.xlim(-40, 40)
plt.xlabel(r"$x \,$[a.u.]")
plt.ylabel(r"$|\psi|^2 \,$[a.u.]")
plt.grid()
plt.show()

# %% [markdown]
# ### Laser pulse
# The ground state has the energy -0.99, so the ionization energy is $I_{\text{p}} = 0.99$ (26.9 eV).
# The pulse has 10 optical cycles with the angular frequency 0.4 and the field strength 0.2.
# This corresponds to a wavelength of 114 nm and a peak intensity of $1.4 \cdot 10^{15}$ W/cm².
# A single photon does not have enough energy to ionize the atom, at least three are needed.

# %%
Nopt = 10  # number of optical cycles
omega = 0.4  # central angular frequency of the pulse
Tend = Nopt * 2 * np.pi / omega  # end time of the pulse
E_0 = 0.2  # electric field strength

ham.set_pulse_length(Tend)  # set the pulse length
ham.minimal_coupling_phi(E_0, omega)  # coupling the field to the Hamiltonian

# %% [markdown]
# ### Time propagation
# For a short time step $\Delta t$, the Hamiltonian changes only little, and we can use its value in the middle of the step,
# $$\psi(t + \Delta t) \approx \mathrm{e}^{-\mathrm{i}\hat{H}(t + \Delta t/2)\Delta t}\, \psi(t).$$
# Four methods are implemented:
# - *exp_midpt* applies this matrix exponential directly (exponential midpoint rule).
# - *crank_nicolson* approximates it by a fraction, which requires solving a system of linear equations in each step,
# $$\left(1 + \frac{\mathrm{i}\Delta t}{2}\hat{H}\right)\psi(t + \Delta t) = \left(1 - \frac{\mathrm{i}\Delta t}{2}\hat{H}\right)\psi(t).$$
# - *magnus_4* uses the Hamiltonian at two times in each step (commutator-free Magnus method).
# - *magnus_4_pade* is the same method, but approximates the matrix exponentials by a more accurate fraction than Crank-Nicolson (Padé approximation),
# $$\mathrm{e}^{-\mathrm{i}\hat{A}} \approx \frac{1 - \mathrm{i}\hat{A}/2 - \hat{A}^2/12}{1 + \mathrm{i}\hat{A}/2 - \hat{A}^2/12}.$$
#
# The error at the end of the pulse is proportional to $\Delta t^2$ for the first two and to $\Delta t^4$ for the last two.
# All four conserve the norm.
#
# For this pulse, Crank-Nicolson is accurate enough.
# *magnus_4_pade* needs more time per step, but it is much more accurate, and we will need it in exercise 1.
# Caution: with this grid, *exp_midpt* and *magnus_4* take about 1000 times longer than Crank-Nicolson, which means hours.
# The effort for a matrix exponential grows with the norm of the matrix, which is very large here, since the grid is very fine close to the atom.
# To try them out, use a uniform grid with fewer points, for example nx = 201 between -40 and 40.
#
# The time interval [0, Tend] is divided into nt points.
# Only nt_save of them are saved in psi_t, and (nt - 1) / (nt_save - 1) has to be an integer.
# The overlap with the ground state $|\langle\psi_0|\psi(t)\rangle|$ is stored in fidelity.

# %%
psi0 = evecs[:, 0]  # ground state
sqr36 = np.sqrt(3.0) / 6.0  # parameter for magnus_4


def magnus_4(t: float, dt: float, psi: np.ndarray) -> np.ndarray:
    """Propagate the state with the commutator-free Magnus method of 4th order.

    Args:
        t: Time.
        dt: Time step.
        psi: State at time t.

    Returns:
        State at time t + dt.
    """
    c1t = t + (0.5 - sqr36) * dt
    c2t = t + (0.5 + sqr36) * dt
    alpha1 = 0.25 - sqr36
    alpha2 = 0.25 + sqr36
    H1 = ham.build_at_time(c1t)
    H2 = ham.build_at_time(c2t)
    exp1 = -1j * (alpha1 * H1 + alpha2 * H2) * dt
    exp2 = -1j * (alpha2 * H1 + alpha1 * H2) * dt
    return ssla.expm_multiply(exp1, ssla.expm_multiply(exp2, psi))


def exp_midpt(t: float, dt: float, psi: np.ndarray) -> np.ndarray:
    """Propagate the state with the exponential midpoint rule.

    Args:
        t: Time.
        dt: Time step.
        psi: State at time t.

    Returns:
        State at time t + dt.
    """
    c1t = t + 0.5 * dt
    H1 = ham.build_at_time(c1t)
    exp = -1j * H1 * dt
    return ssla.expm_multiply(exp, psi)


unit = ssp.eye(nx)  # unit matrix for the Crank Nicholson method


def crank_nicolson(t: float, dt: float, psi: np.ndarray) -> np.ndarray:
    """Propagate the state with the Crank-Nicolson algorithm.

    Args:
        t: Time.
        dt: Time step.
        psi: State at time t.

    Returns:
        State at time t + dt.
    """
    c1t = t + 0.5 * dt
    H1 = ham.build_at_time(c1t)
    rhs = psi - 0.5j * dt * H1.dot(psi)
    lhs = unit + 0.5j * dt * H1
    return ssla.spsolve(lhs, rhs)


def exp_pade(A: ssp.csr_matrix, psi: np.ndarray) -> np.ndarray:
    """Apply the matrix exponential exp(-i A) to a state with the Padé approximation of 4th order.

    The numerator and the denominator of the fraction are both split into two linear factors.
    Each pair of factors then has the same form as a Crank-Nicolson step.

    Args:
        A: Hamiltonian multiplied by the time step.
        psi: State.

    Returns:
        State after applying the matrix exponential.
    """
    for c in ((3 + 1j * np.sqrt(3)) / 12, (3 - 1j * np.sqrt(3)) / 12):
        psi = ssla.spsolve(unit + 1j * c * A, psi - 1j * c.conjugate() * A.dot(psi))
    return psi


def magnus_4_pade(t: float, dt: float, psi: np.ndarray) -> np.ndarray:
    """Propagate the state with the commutator-free Magnus method and the Padé approximation.

    Args:
        t: Time.
        dt: Time step.
        psi: State at time t.

    Returns:
        State at time t + dt.
    """
    H1 = ham.build_at_time(t + (0.5 - sqr36) * dt)
    H2 = ham.build_at_time(t + (0.5 + sqr36) * dt)
    alpha1 = 0.25 - sqr36
    alpha2 = 0.25 + sqr36
    return exp_pade((alpha1 * H1 + alpha2 * H2) * dt, exp_pade((alpha2 * H1 + alpha1 * H2) * dt, psi))


nt = 6401  # number of time steps
nt_save = 3201  # number of time steps where the observables get evaluated
ndt_save = int((nt - 1) / (nt_save - 1))
ts = np.linspace(0, Tend, nt)
ts_plot = np.linspace(0, ts[-1], nt_save)
dt = ts[1] - ts[0]  # time step of the equidistant time space
psi = psi0.copy()

psi_t = np.empty((nt_save, nx), dtype=np.complex128)
fidelity = np.empty((nt_save,), dtype=np.float64)

fidelity[0] = np.abs(psi.conj().dot(ham.jac * psi0))
psi_t[0] = psi.copy()
i_t_ctr = 0
for i_t, t in enumerate(ts[:-1].tolist()):
    psi = crank_nicolson(t, dt, psi)
    # psi = magnus_4_pade(t, dt, psi)
    # psi = magnus_4(t, dt, psi)
    # psi = exp_midpt(t, dt, psi)
    if (i_t + 1) % ndt_save == 0:  # psi is the state at time ts[i_t + 1]
        i_t_ctr += 1
        fidelity[i_t_ctr] = np.abs(psi.conj().dot(ham.jac * psi0))
        psi_t[i_t_ctr] = psi.copy()

# %% [markdown]
# The fidelity shows how much of the ground state is left, and the animation shows the motion of the electron close to the atom.
# Look at what happens outside of the central peak: parts of the wave function leave the atom and come back when the field changes its direction.

# %%
plt.figure(figsize=(4, 2))
plt.plot(ts_plot, fidelity)
plt.title("Fidelity")
plt.xlabel(r"time$\,$[a.u.]")
plt.ylabel(r"fidelity$\,$[1]")
plt.grid()
plt.show()

from matplotlib import animation

fig, ax = plt.subplots()

(line,) = ax.plot(xs, np.abs(psi_t[0]) ** 2)
plt.xlim(-30, 30)
plt.xlabel(r"x$\,$[a.u.]")
plt.ylabel(r"probability density$\,$[a.u.]")
plt.grid()


def init() -> tuple[plt.Line2D]:
    """Clear the line for the start of the animation.

    Returns:
        Line that is redrawn.
    """
    line.set_ydata([np.nan] * len(xs))
    return (line,)


def animate(i: int) -> tuple[plt.Line2D]:
    """Update the line for one frame of the animation.

    Args:
        i: Index of the frame.

    Returns:
        Line that is redrawn.
    """
    line.set_ydata(np.abs(psi_t[i]) ** 2)  # update the data.
    return (line,)


ani = animation.FuncAnimation(fig, animate, frames=nt_save, init_func=init, interval=2, blit=True)

plt.show()

# %% [markdown]
# ### Occupation of the eigenstates
# The occupations $|\langle\psi_n|\psi(t)\rangle|^2$ show which bound states take part in the process.
# At the end of the pulse, only about 70 % of the electron is still in the ground state.
# First-order perturbation theory would not be valid here.

# %%
n_i = np.empty((nt_save, neigs))
for i in range(neigs):
    n_i[:, i] = np.abs(psi_t.dot(ham.jac * evecs[:, i])) ** 2

plt.figure()
plt.plot(ts_plot, n_i)
plt.xlabel(r"time$\,$[a.u.]")
plt.ylabel(r"occupation$\,$[1]")
plt.grid()
plt.show()

# %% [markdown]
# ### Dipole moment
# The electron is accelerated by the field and by the atom, and an accelerated charge emits radiation.
# We therefore need the dipole moment, which is up to the sign the mean position of the electron,
# $$d(t) = \langle\psi(t)|\hat{x}|\psi(t)\rangle.$$

# %%
# calculation of the dipole moment
dip_x = np.empty((nt_save,), dtype=np.float64)
for i_t in range(nt_save):
    dip_x[i_t] = psi_t[i_t].conj().dot(ham.jac * xs * psi_t[i_t]).real

# plot of the dipole moment over time
plt.figure()
plt.title("Dipole moment over time")
plt.plot(ts_plot, dip_x)
plt.xlabel(r"time$\,$[a.u.]")
plt.ylabel(r"dipole moment$\,$[a.u.]")
plt.grid()
plt.show()

# %% [markdown]
# ### Three-step model
# The high harmonics can be understood with a simple model:
# 1. **Ionization:** close to the maximum of the field, a part of the wave function tunnels out of the atom.
# 2. **Acceleration:** the free electron is accelerated by the field, first away from the atom and then back.
# 3. **Recombination:** when it returns, it can fall back into the ground state.
#    Its kinetic energy and the ionization energy $I_{\text{p}}$ are emitted as a single photon.
#
# For a classical electron, the kinetic energy at the return is at most $3.17\,U_{\text{p}}$, with the ponderomotive energy $U_{\text{p}} = E_0^2 / (4\omega^2)$.
# This is the mean kinetic energy of the oscillation of a free electron in the field.
# The model therefore predicts that the spectrum ends at the cutoff
# $$\omega_{\text{max}} = I_{\text{p}} + 3.17\,U_{\text{p}}.$$
#
# It assumes that the electron tunnels, which is the case if the Keldysh parameter $\gamma = \sqrt{I_{\text{p}} / (2 U_{\text{p}})}$ is small compared to 1.
# For $\gamma \gg 1$, the electron absorbs several photons instead (multiphoton regime).

# %%
Up = E_0**2 / (4 * omega**2)  # ponderomotive energy
Ip = -evals[0]  # ionization energy
cutoff = (3.17 * Up + Ip) / omega  # in units of the laser frequency
print("Keldysh parameter:", np.sqrt(Ip / (2 * Up)))
print("Cutoff:", cutoff)

# %% [markdown]
# ### Spectrum
# The intensity of the emitted light is proportional to the squared Fourier transform of the acceleration $\ddot{d}(t)$.
# Before the Fourier transform, we multiply the acceleration by a Hann window.
# Otherwise, the high harmonics would be hidden by spectral leakage, since the acceleration does not vanish exactly at the end of the pulse.

# %%
# acceleration of the dipole moment and Fourier transform
acc_dip_x = np.diff(dip_x, 2)
fft_acc_dip_x = np.abs(np.fft.fft(acc_dip_x * np.hanning(nt_save - 2))) ** 2  # Hann window against spectral leakage
freq = np.fft.fftfreq(nt_save - 2, d=dt * ndt_save)
sort_freq = np.argsort(freq)
omegas = 2 * np.pi * freq[sort_freq]
fft_acc_dip_x = fft_acc_dip_x[sort_freq]

# plot of the high harmonic spectrum up to a bit more than the cutoff
orders = omegas / omega
order_max = max(12, 1.5 * cutoff)
shown = (orders > 0) & (orders < order_max)

fig, ax = plt.subplots()
ax.set_title("High harmonic spectrum")
ax.semilogy(orders[shown], fft_acc_dip_x[shown])
ax.axvline(cutoff, c="k", ls="--", label="cutoff")
ax.set_xlabel(r"freq$\,$[$\omega$]")
ax.set_ylabel(r"intensity$\,$[arb. u.]")
ax.set_xlim(0, order_max)
ax.set_xticks(np.arange(1, order_max, 2))
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# **Only odd harmonics appear.**
# The potential is symmetric, and after half a cycle the field points in the opposite direction.
# The electron then repeats its motion mirrored, $d(t + T/2) = -d(t)$ with the period $T = 2\pi/\omega$.
# The Fourier series of such a function contains only odd multiples of $\omega$.
# This is exact only for a field that is periodic, so it holds well for a long pulse.
#
# **There is no plateau.**
# From the 3rd order on, the intensity drops by several orders of magnitude from one harmonic to the next.
# The Keldysh parameter is 2.8 and the cutoff is at the 3rd order, so we are in the multiphoton regime, and the three-step model does not apply.
# High harmonic generation is known for the opposite case: many harmonics with a similar intensity, the plateau, which ends at the cutoff.
# You will find it in exercise 1.
#
# Caution: The weak high harmonics are sensitive to the grid.
# With the grid chosen here, the harmonics up to the 11th order are converged.
# With only half as many grid points, the 11th order would already be about 1000 times too strong.

# %% [markdown]
# **Exercises**
# 1. **Plateau and cutoff:** change the pulse to omega = 0.1, E_0 = 0.12 and Nopt = 6, and use the propagator *magnus_4_pade* with nt = 3201.
#    Calculate the Keldysh parameter and the cutoff before you run the script.
#    Compare the spectrum with the one above.
#    What would move the cutoff to an even higher order, halving omega or doubling E_0?
#    What speaks against simply increasing E_0 further?
# 2. **Perturbation theory:** the intensity of the harmonic of order $n$ should be proportional to $E_0^{2n}$ for weak fields.
#    Check this with E_0 = 0.05 and E_0 = 0.1.
#    Does it still hold between 0.1 and 0.2?
#    For the weak fields, there is also a small peak just below the 2nd order.
#    Compare its position with the differences between the eigenenergies.
# 3. **Classical electron:** solve Newton's equation for a free electron in the field $E_0 \cos(\omega t)$, which starts at rest at $x = 0$ at different times.
#    Calculate its kinetic energy when it returns to $x = 0$ for the first time.
#    Show that the maximum is $3.17\,U_{\text{p}}$, and find the phase of the field at which this electron starts.
# 4. **Even harmonics:** break the symmetry of the potential with
#    `ham = Hamiltonian(xs, pot_func=lambda x: vpotential(x) + 0.5 * x * np.exp(-(x**2) / 4), order=4)`.
#    What changes in the spectrum, and why?
# 5. **Convergence:** repeat exercise 1 with Crank-Nicolson and compare the spectra for nt = 3201, 6401 and 12801.
#    Estimate how small the time step would have to be to get the accuracy of *magnus_4_pade*.
#    Then use *magnus_4_pade* and extend the region to xmin = -240, xmax = 240 and nx = 981, and plot the spectrum up to the 50th order (order_max = 50).
#    What changes above the 30th order, and why?

# %% [markdown]
# **Expected results and further reading**
#
# To check your results of the exercises, compare them with [docs/expected_results.md](../docs/expected_results.md#high-harmonic-generation).
#
# Publications and textbooks on this topic are listed in [docs/references.md](../docs/references.md#high-harmonic-generation).
