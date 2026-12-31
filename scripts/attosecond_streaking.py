# %% [markdown]
# # Attosecond streaking
# In *attosecond_pulses.py*, we generated light pulses of about 200 as.
# But how can we know their length in an experiment?
# Every electronic detector is far too slow, and there is no shorter pulse that could be used as a probe.
# The solution is to use the oscillation of a laser field as a clock.
#
# In this script, you will
# - see why the spectrum of a pulse does not tell us its length,
# - simulate a streaking experiment, in which an attosecond pulse ionizes an atom in a laser field,
# - determine the length and the chirp of the pulse from the result.
#
# We use atomic units and the same one-dimensional atom as in *high_harmonic_generation.py*.

# %%
import matplotlib.pyplot as plt
import numpy as np

from helpers import vpotential

plt.rcParams["axes.axisbelow"] = True  # draw the grid behind the data

AS = 24.18884  # atomic unit of time in as
FS = AS / 1000  # atomic unit of time in fs
FWHM = np.sqrt(8 * np.log(2))  # full width at half maximum of a Gaussian divided by its standard deviation

# %% [markdown]
# ### Two pulses with the same spectrum
# We compare two attosecond pulses with the same Gaussian spectrum around the frequency $\Omega_0$.
# In the first one, all frequencies have the same phase.
# In the second one, higher frequencies arrive later, as in the pulses from *attosecond_pulses.py*.
# A spectral phase does this,
# $$F(t) \propto \text{Re}\int \mathrm{e}^{-(\Omega-\Omega_0)^2/(4\sigma_{\Omega}^2)}\,\mathrm{e}^{\mathrm{i}\beta(\Omega-\Omega_0)^2/2}\,\mathrm{e}^{-\mathrm{i}\Omega t}\,\mathrm{d}\Omega.$$
# The frequency $\Omega$ arrives at the time $\beta(\Omega-\Omega_0)$, which is the derivative of the phase.
# The integral gives a Gaussian pulse with a complex width,
# $$F(t) = \text{Re}\left(F_0\sqrt{\frac{2\sigma_0^2}{q}}\,\mathrm{e}^{-t^2/(2q)}\,\mathrm{e}^{-\mathrm{i}\Omega_0 t}\right) \quad\text{with}\quad q = 2\sigma_0^2 - \mathrm{i}\beta,\quad \sigma_0 = \frac{1}{2\sigma_{\Omega}}.$$
# The standard deviation of its intensity is $\sigma_t = \sqrt{\sigma_0^2 + \beta^2\sigma_{\Omega}^2}$, so the pulse is shortest for $\beta = 0$.
#
# For $\Omega_0$, we use 95 eV, which is close to the cutoff in *attosecond_pulses.py*.
# %%
Omega_0 = 3.5  # central frequency of the attosecond pulses
F_0 = 0.005  # field strength of the attosecond pulse without chirp
sigma_0 = 120 / AS / FWHM  # length of the pulse without chirp (standard deviation of the intensity)
sigma_Omega = 1 / (2 * sigma_0)  # width of the spectrum
betas = (0.0, 11.0)  # chirp of the two pulses
names = ("without chirp", "with chirp")


def attosecond_pulse(t: float | np.ndarray, beta: float) -> np.ndarray:
    """Calculate the complex electric field of an attosecond pulse with its maximum at t = 0.

    Args:
        t: Time.
        beta: Chirp, the derivative of the arrival time with respect to the frequency.

    Returns:
        Complex field, its real part is the electric field and its absolute value the envelope.
    """
    q = 2 * sigma_0**2 - 1j * beta
    return F_0 * np.sqrt(2 * sigma_0**2 / q) * np.exp(-(np.asarray(t) ** 2) / (2 * q) - 1j * Omega_0 * t)


lengths = [FWHM * np.sqrt(sigma_0**2 + (beta * sigma_Omega) ** 2) * AS for beta in betas]

ts_pulse = np.arange(-100, 100, 0.1)
freqs = 2 * np.pi * np.fft.fftfreq(len(ts_pulse), ts_pulse[1] - ts_pulse[0])
fig, ax = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
for i, beta in enumerate(betas):
    field = attosecond_pulse(ts_pulse, beta)
    spectrum = np.abs(np.fft.ifft(field)) ** 2  # ifft, because the field oscillates with exp(-i Omega t)
    shown = (freqs > 2) & (freqs < 5)
    ax[0].plot(ts_pulse * AS, np.abs(field) ** 2 / F_0**2, c=f"C{i}", label=f"{names[i]} ({lengths[i]:.0f} as)")
    ax[1].plot(freqs[shown], spectrum[shown] / spectrum.max(), c=f"C{i}", ls=("-", "--")[i], label=names[i])
ax[0].set_xlim(-400, 400)
ax[0].set_xlabel("time [as]")
ax[0].set_ylabel("intensity [arb. u.]")
ax[0].set_title("Attosecond pulses")
ax[1].set_xlabel("frequency [a.u.]")
ax[1].set_title("Spectrum")
for a in ax:
    a.grid()
    a.legend()
plt.show()

# %% [markdown]
# The second pulse is 60 % longer, but the spectra are identical.
# A spectrometer cannot distinguish them.
#
# ### The idea of streaking
# The attosecond pulse ionizes an atom, and the electron absorbs one photon.
# If its frequency is much larger than the ionization energy $I_{\text{p}}$, the electron leaves the atom at once with the momentum
# $$p_0 = \sqrt{2(\Omega - I_{\text{p}})}.$$
#
# Now we add a laser that is too weak to ionize the atom.
# As soon as the electron is free, the laser accelerates it, $\dot{p} = -E(t)$.
# With the vector potential $A(t)$, where $E(t) = -\dot{A}(t)$ and $A = 0$ after the laser pulse, an electron that is released at the time $t$ reaches the detector with the momentum
# $$p = p_0 - A(t).$$
# The time of the ionization has become a momentum, which can be measured.
# The experiment is repeated for different delays $\tau$ between both pulses, and the momentum distributions are plotted next to each other.
# This plot is the streaking trace.
#
# We use a laser with a wavelength of 800 nm, three optical cycles and a peak intensity of $1.4 \cdot 10^{13}$ W/cm².
# %%
omega = 0.057  # angular frequency of the laser
E_0 = 0.02  # electric field strength of the laser
period = 2 * np.pi / omega  # length of one optical cycle
laser_length = 3 * period  # total length of the laser pulse


def laser_field(t: np.ndarray) -> np.ndarray:
    """Calculate the electric field of the laser pulse with its maximum at t = 0.

    Args:
        t: Time.

    Returns:
        Electric field at time t.
    """
    envelope = np.where(np.abs(t) < laser_length / 2, np.cos(np.pi * t / laser_length) ** 2, 0)
    return E_0 * envelope * np.cos(omega * t)


ts_laser = np.linspace(-laser_length / 2, laser_length / 2, 20001)
dt_laser = ts_laser[1] - ts_laser[0]
A_laser = np.concatenate(([0.0], -np.cumsum(laser_field(ts_laser[:-1] + dt_laser / 2)) * dt_laser))


def vector_potential(t: np.ndarray) -> np.ndarray:
    """Calculate the vector potential of the laser pulse, which is 0 before and after the pulse.

    Args:
        t: Time.

    Returns:
        Vector potential at time t.
    """
    return np.interp(t, ts_laser, A_laser)


# %% [markdown]
# ### Simulation
# We solve the time-dependent Schrödinger equation with the split-operator method from *attosecond_pulses.py*.
# All delays are calculated at once, so the wave functions are the rows of a matrix.
# The time $t = 0$ is the maximum of the attosecond pulse, and the laser is shifted instead.
#
# Two tricks make the simulation short and precise:
# - **Early end:** the laser pulse is much longer than the attosecond pulse, and until its end the electron would move very far away.
#   But as soon as the electron has left the atom, we know what the laser does.
#   We stop at the time $t_{\text{end}}$ after the ionization and subtract $A(\tau + t_{\text{end}})$ from the momentum.
# - **Subtraction:** we run the simulation also without the attosecond pulse and subtract this wave function.
#   Only the electrons that were released by the attosecond pulse are left.
#
# The atom sends electrons in both directions, and we only detect those that move to the right.
# %%
x_max = 160.0  # the grid extends from -x_max to x_max
nx = 800  # number of grid points
xs = np.linspace(-x_max, x_max, nx, endpoint=False)
dx = xs[1] - xs[0]
ks = 2 * np.pi * np.fft.fftfreq(nx, dx)

# the grid is small enough to calculate the ground state from the full matrix of the Hamiltonian
kinetic_energy = np.fft.ifft(ks[:, None] ** 2 / 2 * np.fft.fft(np.eye(nx), axis=0), axis=0).real
evals, evecs = np.linalg.eigh(kinetic_energy + np.diag(vpotential(xs)))
Ip = -evals[0]  # ionization energy
p_0 = np.sqrt(2 * (Omega_0 - Ip))
print(f"Ionization energy: {Ip:.3f}")
print(f"Momentum without a laser: {p_0:.3f}")


def released_electrons(
    delays: np.ndarray, beta: float, t_start: float = -25.0, t_end: float = 45.0, dt: float = 0.1
) -> np.ndarray:
    """Calculate the wave functions of the electrons that are released by the attosecond pulse.

    Args:
        delays: Times of the attosecond pulse relative to the maximum of the laser.
        beta: Chirp of the attosecond pulse.
        t_start: Start of the simulation relative to the attosecond pulse.
        t_end: End of the simulation relative to the attosecond pulse.
        dt: Time step.

    Returns:
        Wave functions at t_end of shape (len(delays), nx).
    """
    half_atom = np.exp(-0.5j * vpotential(xs) * dt)
    kinetic = np.exp(-0.5j * ks**2 * dt)
    # the first half of the rows is with and the second half without the attosecond pulse
    psi = np.tile(evecs[:, 0].astype(np.complex128), (2 * len(delays), 1))
    for t in np.arange(t_start, t_end - dt / 2, dt) + dt / 2:
        laser = laser_field(delays + t)
        fields = np.concatenate((laser + attosecond_pulse(t, beta).real, laser))
        half_potential = half_atom * np.exp(-0.5j * dt * fields[:, None] * xs)
        psi = half_potential * np.fft.ifft(kinetic * np.fft.fft(half_potential * psi, axis=1), axis=1)
    return psi[: len(delays)] - psi[len(delays) :]


def streaking_trace(delays: np.ndarray, beta: float, momenta: np.ndarray, t_end: float = 45.0) -> np.ndarray:
    """Calculate the momentum distributions at the detector for all delays.

    Args:
        delays: Times of the attosecond pulse relative to the maximum of the laser.
        beta: Chirp of the attosecond pulse.
        momenta: Equidistant momenta at the detector.
        t_end: End of the simulation relative to the attosecond pulse.

    Returns:
        Normalized momentum distributions of shape (len(delays), len(momenta)).
    """
    psi = released_electrons(delays, beta, t_end=t_end)
    psi = psi / (1 + np.exp(-(xs - 25) / 2))  # only electrons that have left the atom to the right
    # Fourier transform at the momentum that the laser changes to the momentum at the detector
    p_end = momenta + vector_potential(delays + t_end)[:, None]
    distribution = np.abs(np.einsum("ij,ikj->ik", psi, np.exp(-1j * p_end[:, :, None] * xs))) ** 2
    return distribution / (distribution.sum(axis=1, keepdims=True) * (momenta[1] - momenta[0]))


delays = np.linspace(-1, 1, 41) * period
momenta = np.linspace(1.2, 3.4, 111)
traces = [streaking_trace(delays, beta, momenta) for beta in betas]

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True, layout="constrained")
for i, a in enumerate(ax):
    mesh = a.pcolormesh(delays * FS, momenta, traces[i].T, vmin=0, vmax=np.max(traces), shading="gouraud")
    a.plot(delays * FS, p_0 - vector_potential(delays), "r--", lw=1, label=r"$p_0 - A(\tau)$")
    a.set_xlabel(r"delay $\tau$ [fs]")
    a.set_title(f"Pulse {names[i]}")
    a.grid(alpha=0.4)
    a.legend(loc="upper left")
ax[0].set_ylabel("momentum [a.u.]")
fig.colorbar(mesh, ax=ax, label="probability density")
plt.show()

# %% [markdown]
# The electrons follow the vector potential of the laser, as the simple model predicts.
# The mean momentum is slightly smaller than $p_0 - A(\tau)$, because slower electrons are more likely to be released.
#
# The two traces look different, although the spectra of the pulses are the same.
# Without chirp, the width of the trace is almost constant.
# With chirp, the trace is narrow where the momentum decreases with the delay, and wide where it increases.
#
# ### Length of the pulse
# To understand the width, we expand the momentum of an electron that is released at the time $\tau + t$ by a photon with the frequency $\Omega$,
# $$p \approx p_0 + \frac{\Omega - \Omega_0}{p_0} - A(\tau) + E(\tau)\,t.$$
# The spectrum of the pulse makes the trace wider, and so does its length, because the electrons are released at different times.
# With a chirp, the two effects are not independent, because the frequency depends on the time.
# The variance of the momentum is
# $$\sigma_p^2(\tau) = \frac{\sigma_{\Omega}^2}{p_0^2} + \frac{2\beta\sigma_{\Omega}^2}{p_0}\,E(\tau) + \sigma_t^2\,E(\tau)^2.$$
# This is a parabola as a function of the field strength $E(\tau)$.
# Its curvature gives the length of the pulse, and its slope at $E = 0$ gives the chirp.
#
# The trace also contains the field strength, because the mean momentum $p_0 - A(\tau)$ has the derivative $E(\tau)$.
# So we do not need to know the laser or the attosecond pulse to analyze the trace.
# %%


def analyze_trace(trace: np.ndarray, delays: np.ndarray, momenta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the field of the laser and the variance of the momentum from a streaking trace.

    Args:
        trace: Momentum distributions of shape (len(delays), len(momenta)).
        delays: Equidistant times of the attosecond pulse relative to the maximum of the laser.
        momenta: Momenta at the detector.

    Returns:
        Electric field of the laser and variance of the momentum, without the first and the last delay.
    """
    weights = trace / trace.sum(axis=1, keepdims=True)
    mean = weights.dot(momenta)
    variance = weights.dot(momenta**2) - mean**2
    return np.gradient(mean, delays)[1:-1], variance[1:-1]


fig, ax = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
ts = np.linspace(delays[0], delays[-1], 500)
ax[0].plot(ts * FS, laser_field(ts), "k", lw=1, label="laser in the simulation")
measured_lengths, measured_betas = [], []
for i, trace in enumerate(traces):
    fields, variances = analyze_trace(trace, delays, momenta)
    curvature, slope, offset = np.polyfit(fields, variances, 2)
    measured_lengths.append(FWHM * np.sqrt(curvature) * AS)
    measured_betas.append(slope / (2 * offset * p_0))  # the offset is sigma_Omega^2 / p_0^2
    print(f"Pulse {names[i]}: {measured_lengths[i]:.0f} as (exact: {lengths[i]:.0f} as), ", end="")
    print(f"beta = {measured_betas[i]:.1f} (exact: {betas[i]:.1f})")

    ax[0].plot(delays[1:-1] * FS, fields, "ox"[i], c=f"C{i}", ms=5, label=f"from the trace {names[i]}")
    ax[1].plot(fields, variances, "ox"[i], c=f"C{i}", ms=5, label=names[i])
    Es = np.linspace(fields.min(), fields.max(), 100)
    ax[1].plot(Es, np.polyval([curvature, slope, offset], Es), c=f"C{i}")
ax[0].set_xlabel(r"delay $\tau$ [fs]")
ax[0].set_ylabel("electric field [a.u.]")
ax[0].set_title("Laser field")
ax[1].set_xlabel("electric field [a.u.]")
ax[1].set_ylabel(r"variance $\sigma_p^2$ [a.u.]")
ax[1].set_title("Width of the trace and fitted parabolas")
for a in ax:
    a.grid()
ax[0].set_ylim(top=0.032)  # space for the legend
ax[0].legend(loc="upper right")
ax[1].legend()
plt.show()

# %% [markdown]
# The fit gives the length and the chirp of both pulses with an error of a few percent.
# At the same time, the trace shows the oscillation of the laser field itself, which is much too fast for any electronic device.
#
# The parabola is only exact for Gaussian pulses with a constant chirp.
# In experiments, the whole trace is used to reconstruct pulses of any shape, see the publications at the end.

# %% [markdown]
# **Exercises**
# 1. **Variance:** derive the formula for $\sigma_p^2(\tau)$.
#    Use that the mean frequency of the chirped pulse increases linearly with the time.
# 2. **Sign of the chirp:** how does the trace change for $\beta = -11$?
#    Can the length of the pulse be determined from a single delay?
# 3. **Field strength:** a weaker laser disturbs the atom less, but the electrons also gain less momentum.
#    Repeat the simulation of the pulse without chirp for $E_0$ between 0.0025 and 0.02.
#    How much wider is the momentum distribution at the maximum of the laser field than at $E = 0$?
#    Use the formula to estimate the shortest pulse that can be measured if an increase of the width by less than 5 % cannot be detected.
# 4. **Semiclassical model:** if the atomic potential is neglected after the ionization, the amplitude for the momentum $p$ is
#    $$a(p, \tau) \propto \int F(t)\,\exp\left(\mathrm{i}I_{\text{p}}t - \mathrm{i}\int_t^{\infty}\frac{(p + A(\tau + t'))^2}{2}\,\mathrm{d}t'\right)\mathrm{d}t.$$
#    Calculate the trace from this integral, with the complex field for $F(t)$, and compare it with the simulation.
#    You can use this model for the next two exercises.
# 5. **Long pulses:** replace the attosecond pulse by a pulse without chirp that is as long as one optical cycle of the laser.
#    Use a longer and weaker laser pulse with 10 cycles and $E_0 = 0.002$.
#    Why are there separate lines now, and what is the distance between them in energy?
# 6. **Two pulses:** add a second attosecond pulse half an optical cycle later, with half of the field strength.
#    How can you see it in the trace, and where does the fine structure come from?
# 7. **Time delay:** fit $c_1 - c_2 A(\tau + \delta)$ to the mean momentum of the pulse without chirp.
#    The time shift $\delta$ looks like a delay between the attosecond pulse and the release of the electron.
#    How does it depend on $\Omega_0$ between 2.5 and 4?
#    Compare it with the semiclassical model.
#    Where does the difference come from?

# %% [markdown]
# **Expected results and further reading**
#
# To check your results of the exercises, compare them with [docs/expected_results.md](../docs/expected_results.md#attosecond-streaking).
#
# Publications and textbooks on this topic are listed in [docs/references.md](../docs/references.md#attosecond-streaking).
