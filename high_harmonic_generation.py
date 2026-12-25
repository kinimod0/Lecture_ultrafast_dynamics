# %% [markdown]
# ### High harmonic generation
# In this notebook, I show you an implementation of an artificial one-dimensional atom in an electric field, including the calculation of high harmonics.
# The Hamiltonian to be simulated has the form
# $$\hat{H} = \frac{1}{2}\hat{p}^2 + \hat{V}(\hat{x}) + E_0 \hat{x} f(t) \cos(\omega t).$$
# Here, f(t) is the pulse envelope, which is usually chosen to have a $\sin^2$ shape.
# We start by importing all the modules we will need.
# Since we also want to calculate matrix exponentials here, we will need the "sparse" modules of Scipy and, of course, work with arrays and vectorized functions in Numpy.
# For plotting, we use standard Matplotlib functions.
# The start of the propagation is set to $t=0$.
#
# The boundary conditions are $\psi(x_{\text{min}})=0$ and $\psi(x_{\text{max}})=0$ (Dirichlet).
# The outer points are continued outside the region.
# The matrix exponential is applied to a vector using a sparse matrix.
# However, it is also possible to define a linear operator directly in Scipy and use that instead.

# %%
# # %matplotlib notebook
# %matplotlib widget
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as ssp
import scipy.sparse.linalg as ssla

from classes_and_functions import Hamiltonian, venvelope, vpotential

# %% [markdown]
# Next, we define how large our system is by setting $x_{\text{min}}$ and $x_{\text{max}}$.
# The number of states to be calculated is then fixed with neigs.
# The simulation region can be divided in different ways.
# We can either use a uniform grid with linspace or specify a non-uniform one, for example with a function.
# To confirm the initial conditions, the envelope function in time, the potential function and the first 4 eigenstates are plotted.
# The eigenenergies are printed as well.
# Note that the inner product carries the Jacobian determinant of the grid.
# The Hamiltonian is not Hermitian in its matrix representation and therefore does not produce orthonormal eigenvectors (under the standard inner product).
# They therefore have to be normalized again (see overlap).
# The resulting matrix is then diagonal.

# %%
neigs = 8  # number of eigenstates
xmin = -160  # left end of the x intervall
xmax = 160  # right end of the x intervall
nx = 801  # number of x points

# different grid definitons for xmin to xmax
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
plt.xlabel(r"$t \,$[arb.u.]")
plt.ylabel(r"$f(t)\,[1]$")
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
plt.xlabel(r"$x \,$[arb.u.]")
plt.ylabel(r"$V(x) \,$[arb.u.]")
plt.show()

# plot of the probability density over position
plt.figure()
for i in range(4):
    plt.plot(xs, np.abs(evecs[:, i]) ** 2)
plt.title("Probability density")
plt.xlim(-40, 40)
plt.xlabel(r"$x \,$[arb.u.]")
plt.ylabel(r"$|\psi|^2 \,$[arb.u.]")
plt.show()

# calculation of the overlap of the eigenstates in the new inner product
overlap = np.empty((neigs, neigs), dtype=np.float64)
for i in range(neigs):
    for j in range(neigs):
        overlap[i, j] = evecs[:, i].conj().dot(ham.jac * evecs[:, j]).real
    evecs[:, i] = evecs[:, i] / np.sqrt(overlap[i, i])

# %% [markdown]
# Now we still have to set the parameters of the pulse and pass them to the Hamiltonian.
# We want 10 optical cycles, a coupling strength of 0.2 and an angular frequency of 0.4.
# The end of the pulse is then uniquely determined by these parameters.

# %%
Nopt = 10  # number of optical cycles
omega = 0.4  # central angular frequency of the pulse
Tend = Nopt * 2 * np.pi / omega  # end time of the pulse
E_0 = 0.2  # electric field strength

ham.set_pulse_length(Tend)  # set the pulse length
ham.minimal_coupling_phi(E_0, omega)  # coupling the field to the Hamiltonian

# %% [markdown]
# Now we come to the time propagation.
# Three methods are given here in the functions CFM4 (commutator-free Magnus, 4th order), CN (Crank-Nicolson) and exp_midpt (exponential midpoint).
# The initial vector is the ground state, and the time interval [0, Tend] is divided into nt parts.
# No step size adaptation is used here.
# The overlap with the ground state is stored in fidelity and the state at each saved time step in psi_t.
# It is not always necessary to save every time step taken by the propagator, so there is the option to reduce the number of saved times.
# For this, (nt - 1) / (nt_save - 1) should be an integer.
# You can try out the different propagators.
# Be careful with the matrix exponential methods if the norm of the matrix becomes large (e.g. for non-uniform grids).

# %%
psi0 = evecs[:, 0]  # ground state
sqr36 = np.sqrt(3.0) / 6.0  # parameter for CFM4


def CFM4(t: float, dt: float, psi: np.ndarray) -> np.ndarray:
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


def CN(t: float, dt: float, psi: np.ndarray) -> np.ndarray:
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
    psi = CN(t, dt, psi)
    # psi = CFM4(t, dt, psi)
    # psi = exp_midpt(t, dt, psi)
    if (i_t + 1) % ndt_save == 0:  # psi is the state at time ts[i_t + 1]
        i_t_ctr += 1
        fidelity[i_t_ctr] = np.abs(psi.conj().dot(ham.jac * psi0))
        psi_t[i_t_ctr] = psi.copy()

# %% [markdown]
# Now the results can be plotted.
# The fidelity is shown over time and the state as an animation in position space.
# Only a section of the simulation region is shown, since this makes the effect easier to see.

# %%
plt.figure(figsize=(4, 2))
plt.plot(ts_plot, fidelity)
plt.title("Fidelity")
plt.xlabel(r"time$\,$[arb.u.]")
plt.ylabel(r"fidelity$\,$[1]")
plt.grid()
plt.show()

from matplotlib import animation

fig, ax = plt.subplots()

(line,) = ax.plot(xs, np.abs(psi_t[0]) ** 2)
plt.xlim(-30, 30)
plt.xlabel(r"x$\,$[arb.u.]")
plt.ylabel(r"probability density$\,$[1]")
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
# It is always a good idea to look at the occupations of the eigenstates over time, since they provide information about the nonlinear processes.

# %%
n_i = np.empty((nt_save, neigs))
for i in range(neigs):
    n_i[:, i] = np.abs(psi_t.dot(ham.jac * evecs[:, i])) ** 2

plt.figure()
plt.plot(ts_plot, n_i)
plt.xlabel(r"time$\,$[arb.$\,$u.]")
plt.ylabel(r"occupation$\,$[1]")
plt.grid()
plt.show()

# %% [markdown]
# To calculate the high harmonics, we still need the dipole moment and its second derivative in time.
# We then have to calculate its Fourier transform and plot it.
# Before that, we multiply it by a Hann window.
# Otherwise, the high harmonics would be hidden by spectral leakage, since the acceleration does not vanish exactly at the end of the pulse.
#
# Caution: The weak high harmonics are sensitive to the grid.
# With the grid chosen here, the harmonics up to the 11th order are converged.
# With only half as many grid points, the 11th order would already be about 1000 times too strong.

# %%
# calculation of the dipole moment
dip_x = np.empty((nt_save,), dtype=np.float64)
for i_t in range(nt_save):
    dip_x[i_t] = psi_t[i_t].conj().dot(ham.jac * xs * psi_t[i_t]).real

# plot of the dipole moment over time
plt.figure()
plt.title("Dipole moment over time")
plt.plot(ts_plot, dip_x)
plt.xlabel(r"time$\,$[arb.$\,$u.]")
plt.ylabel(r"dipole moment$\,$[arb.$\,$u.]")
plt.grid()
plt.show()

# acceleration of the dipole moment and Fourier transform
acc_dip_x = np.diff(dip_x, 2)
fft_acc_dip_x = np.abs(np.fft.fft(acc_dip_x * np.hanning(nt_save - 2))) ** 2  # Hann window against spectral leakage
freq = np.fft.fftfreq(nt_save - 2, d=dt * ndt_save)
sort_freq = np.argsort(freq)
omegas = 2 * np.pi * freq[sort_freq]
fft_acc_dip_x = fft_acc_dip_x[sort_freq]

# plot of the high harmonic spectrum
fig, ax = plt.subplots()
plt.title("High harmonic spectrum")
plt.plot(np.real(omegas / omega), np.log(fft_acc_dip_x))
ax.set_xlabel(r"freq$\,$[$\omega$]")
ax.set_ylabel(r"intensity$\,$[arb.$\,$u.]")
plt.xlim(0, 12)
# plt.ylim(-11, -3)
minor_ticks = np.arange(1, 12, 2)
ax.set_xticks(minor_ticks, minor=True)
plt.grid(which="minor", linewidth=1.5, axis="x")
plt.show()

# %% [markdown]
# We can also calculate the classical cutoff, above which the HHG intensity should decrease.
# It is given by $I_{\text{p}} + 3.17 U_{\text{p}}$.
# Here, $I_{\text{p}}$ is the ionization energy (in this case the difference between the ground state and zero energy) and $U_{\text{p}}$ is the ponderomotive energy of the electric field.

# %%
Up = E_0**2 / (4 * omega**2)
Ip = -evals[0]
(3.17 * Up + Ip) / omega

# %% [markdown]
# So if we had such a setup, we could illuminate a cloud of atoms with a linearly polarized laser and measure the high harmonics of the laser frequency with a photodetector.
