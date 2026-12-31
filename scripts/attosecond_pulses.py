# %% [markdown]
# # Attosecond pulses
# Electrons in atoms move within attoseconds (1 as = $10^{-18}$ s).
# To observe them, we need light pulses that are as short as this motion, but one oscillation of visible light already takes about 2 fs.
# Shorter pulses therefore need higher frequencies, and high harmonics are a source of them.
# The Nobel Prize in Physics 2023 was awarded for experiments that generate such pulses.
#
# In this script, you will
# - turn the spectrum of the high harmonics into light pulses in time,
# - see when each photon energy is emitted, and compare it with the three-step model,
# - find out what limits the length of the pulses, and how to generate a single one.
#
# We use the same one-dimensional atom as in *high_harmonic_generation.py*, but a more realistic laser with a wavelength of 800 nm.
# Its peak intensity is $3.5 \cdot 10^{14}$ W/cm².
# We use atomic units again, and convert the time to fs or as for the plots.

# %%
import matplotlib.pyplot as plt
import numpy as np

from helpers import vpotential

plt.rcParams["axes.axisbelow"] = True  # draw the grid behind the data

AS = 24.18884  # atomic unit of time in as
FS = AS / 1000  # atomic unit of time in fs

omega = 0.057  # angular frequency of the laser
E_0 = 0.1  # electric field strength
period = 2 * np.pi / omega  # length of one optical cycle


def laser_field(t: np.ndarray, n_cycles: float, phase: float = 0.0) -> np.ndarray:
    """Calculate the electric field of a laser pulse with its maximum at t = 0.

    Args:
        t: Time.
        n_cycles: Total length of the pulse in optical cycles.
        phase: Phase between the oscillation and the maximum of the envelope.

    Returns:
        Electric field at time t.
    """
    length = n_cycles * period
    envelope = np.where(np.abs(t) < length / 2, np.cos(np.pi * t / length) ** 2, 0)
    return E_0 * envelope * np.cos(omega * t + phase)


# %% [markdown]
# ### Split-operator method
# This laser drives the electron much further away from the atom, about 60 a.u. before it returns, and the pulse is longer.
# We therefore use a faster method for the time propagation.
# The kinetic energy is diagonal in momentum space, and the potential and the laser are diagonal in position space.
# We split the time evolution into these parts,
# $$\mathrm{e}^{-\mathrm{i}\hat{H}\Delta t} \approx \mathrm{e}^{-\mathrm{i}\hat{V}\Delta t/2}\,\mathrm{e}^{-\mathrm{i}\hat{p}^2\Delta t/2}\,\mathrm{e}^{-\mathrm{i}\hat{V}\Delta t/2},$$
# where $\hat{V}$ includes the laser, and use the fast Fourier transform to change between both spaces.
# Each step is then only a multiplication, but the grid has to be uniform.
# The error is proportional to $\Delta t^2$, as for Crank-Nicolson.
#
# Two more things are different:
# - **Ground state:** we replace $t$ by $-\mathrm{i}t$.
#   The excited states then decay faster than the ground state, and only the ground state is left (imaginary time propagation).
# - **Edge of the grid:** an electron that reaches the edge would appear again at the other side.
#   We remove it with an absorber, which reduces the wave function for $|x|$ larger than *x_absorb*.
#
# The acceleration of the electron follows from the Ehrenfest theorem,
# $$\ddot{d}(t) = -\langle\psi(t)|V'(\hat{x})|\psi(t)\rangle.$$
# We leave out the direct force of the laser, which does not contribute to the high harmonics.


# %%
def split_step(psi: np.ndarray, half_potential: np.ndarray, kinetic: np.ndarray) -> np.ndarray:
    """Propagate the state by one time step with the split-operator method.

    Args:
        psi: State.
        half_potential: Time evolution of the potential for half a time step in position space.
        kinetic: Time evolution of the kinetic energy for a time step in momentum space.

    Returns:
        State after the time step.
    """
    return half_potential * np.fft.ifft(kinetic * np.fft.fft(half_potential * psi))


def ground_state(xs: np.ndarray, ks: np.ndarray, d_tau: float = 0.05, n_steps: int = 2000) -> np.ndarray:
    """Calculate the ground state with imaginary time propagation.

    Args:
        xs: Uniform grid in position space.
        ks: Corresponding grid in momentum space.
        d_tau: Step of the imaginary time.
        n_steps: Number of steps.

    Returns:
        Normalized ground state.
    """
    half_potential = np.exp(-vpotential(xs) * d_tau / 2)
    kinetic = np.exp(-(ks**2) / 2 * d_tau)
    psi = np.exp(-(xs**2) / 2).astype(np.complex128)
    for _ in range(n_steps):
        psi = split_step(psi, half_potential, kinetic)
        psi /= np.sqrt(np.sum(np.abs(psi) ** 2) * (xs[1] - xs[0]))
    return psi


def simulate(
    n_cycles: float, phase: float = 0.0, x_max: float = 60.0, x_absorb: float = 30.0, dt: float = 0.05
) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the acceleration of the electron in a laser pulse.

    Args:
        n_cycles: Total length of the pulse in optical cycles.
        phase: Phase between the oscillation and the maximum of the envelope.
        x_max: The grid extends from -x_max to x_max.
        x_absorb: Distance from the atom at which the absorber starts.
        dt: Time step.

    Returns:
        Times and acceleration.
    """
    nx = 2 * round(x_max / 0.12)
    xs = np.linspace(-x_max, x_max, nx, endpoint=False)
    dx = xs[1] - xs[0]
    ks = 2 * np.pi * np.fft.fftfreq(nx, dx)
    ts = np.arange(-n_cycles * period / 2, n_cycles * period / 2, dt)

    potential = vpotential(xs)
    force = -np.gradient(potential, dx)
    absorber = (np.clip(np.abs(xs) - x_absorb, 0, None) / (x_max - x_absorb)) ** 2
    half_atom = np.exp((-1j * potential - absorber) * dt / 2)
    kinetic = np.exp(-0.5j * ks**2 * dt)
    fields = laser_field(ts + dt / 2, n_cycles, phase)

    psi = ground_state(xs, ks)
    acceleration = np.empty(len(ts))
    for i_t in range(len(ts)):
        acceleration[i_t] = np.sum(np.abs(psi) ** 2 * force) * dx
        psi = split_step(psi, half_atom * np.exp(-0.5j * fields[i_t] * xs * dt), kinetic)
    return ts, acceleration


# ionization energy
xs_atom = np.linspace(-60, 60, 1000, endpoint=False)
ks_atom = 2 * np.pi * np.fft.fftfreq(1000, xs_atom[1] - xs_atom[0])
psi0 = ground_state(xs_atom, ks_atom)
H_psi0 = np.fft.ifft(ks_atom**2 / 2 * np.fft.fft(psi0)) + vpotential(xs_atom) * psi0
Ip = -np.sum(psi0.conj() * H_psi0).real * (xs_atom[1] - xs_atom[0])
Up = E_0**2 / (4 * omega**2)  # ponderomotive energy
cutoff = (Ip + 3.17 * Up) / omega  # in units of the laser frequency
print(f"Ionization energy: {Ip:.3f}")
print(f"Keldysh parameter: {np.sqrt(Ip / (2 * Up)):.2f}")
print(f"Cutoff: {cutoff:.1f}")

n_cycles = 8
ts, acc_all = simulate(n_cycles, x_max=150.0, x_absorb=120.0)  # large grid for all electrons

# %% [markdown]
# ### Spectrum
# The Keldysh parameter is smaller than 1, so the electron tunnels out of the atom and the three-step model applies.
# The spectrum now has a plateau with many harmonics of similar intensity.
#
# It ends a few orders above the classical cutoff.
# The reason is that the electron does not start at the atom, but where it leaves the tunnel.
# On the way back, it gains some additional energy.


# %%
def spectrum(ts: np.ndarray, signal: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the Fourier transform of a signal with a Hann window.

    Args:
        ts: Equidistant times.
        signal: Signal at these times.

    Returns:
        Positive frequencies in units of the laser frequency and the amplitudes.
    """
    dt = ts[1] - ts[0]
    amplitudes = np.fft.rfft(signal * np.hanning(len(ts))) * dt
    return 2 * np.pi * np.fft.rfftfreq(len(ts), dt) / omega, amplitudes


orders, amplitudes = spectrum(ts, acc_all)

fig, ax = plt.subplots(figsize=(8, 5))
shown = orders < 100
ax.semilogy(orders[shown], np.abs(amplitudes[shown]) ** 2, lw=1)
ax.axvline(cutoff, c="k", ls="--", label="classical cutoff")
ax.set_xlabel(r"frequency [$\omega$]")
ax.set_ylabel("intensity [arb. u.]")
ax.set_title("High harmonic spectrum")
ax.set_xlim(0, 100)
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# ### When is the light emitted?
# The spectrum tells us which photon energies are emitted, but not when.
# For this, we multiply the acceleration by a short window around the time $t_0$ before the Fourier transform (Gabor transform),
# $$G(t_0, \Omega) = \int \ddot{d}(t)\,\mathrm{e}^{-(t-t_0)^2/(2\sigma^2)}\,\mathrm{e}^{-\mathrm{i}\Omega t}\,\mathrm{d}t.$$
# The product of the resolutions in time and in frequency is limited by the uncertainty relation.
# We use $\sigma = 6$ (145 as), which can distinguish the half cycles of the laser.
#
# We compare the result with the three-step model.
# The function *classical_returns* solves Newton's equation for electrons that start at rest at $x = 0$ at different times, and calculates when they return for the first time and with which energy.


# %%
def gabor_transform(
    ts: np.ndarray, signal: np.ndarray, centers: np.ndarray, orders: np.ndarray, sigma: float = 6.0
) -> np.ndarray:
    """Calculate the Gabor transform of a signal.

    Args:
        ts: Equidistant times.
        signal: Signal at these times.
        centers: Centers of the window.
        orders: Frequencies in units of the laser frequency.
        sigma: Width of the window.

    Returns:
        Intensities of shape (len(orders), len(centers)).
    """
    windows = np.exp(-((ts[:, None] - centers) ** 2) / (2 * sigma**2))
    return np.abs(np.exp(-1j * np.outer(orders * omega, ts)) @ (signal[:, None] * windows)) ** 2


def classical_returns(ts: np.ndarray, field: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Calculate when classical electrons return to the atom and which photon they emit.

    Args:
        ts: Equidistant times.
        field: Electric field at these times.

    Returns:
        Return times and photon energies in units of the laser frequency.
    """
    dt = ts[1] - ts[0]
    velocity = -np.cumsum(field) * dt
    position = np.cumsum(velocity) * dt
    returns = []
    for i in range(0, len(ts) - 2, 20):
        x = position[i:] - position[i] - velocity[i] * (ts[i:] - ts[i])
        other_side = np.nonzero(np.sign(x[2:]) != np.sign(x[2]))[0]
        if len(other_side) > 0:
            i_return = i + 2 + other_side[0]
            kinetic_energy = (velocity[i_return] - velocity[i]) ** 2 / 2
            returns.append((ts[i_return], (Ip + kinetic_energy) / omega))
    return_times, photon_orders = np.array(returns).T
    return return_times, photon_orders


_, acc = simulate(n_cycles)  # small grid, only electrons on short paths return

centers = np.linspace(-1.5, 1.7, 241) * period
orders_gabor = np.arange(15.0, 86.0)
gabor_all, gabor_short = (gabor_transform(ts[::4], a[::4], centers, orders_gabor) for a in (acc_all, acc))
return_times, return_orders = classical_returns(ts, laser_field(ts, n_cycles))

fig, ax = plt.subplots(1, 2, figsize=(11, 5), sharey=True, layout="constrained")
for a, gabor, title in ((ax[0], gabor_all, "All electrons"), (ax[1], gabor_short, "Only short paths")):
    log_gabor = np.log10(gabor / gabor.max())
    mesh = a.pcolormesh(centers * FS, orders_gabor, log_gabor, vmin=-3, vmax=0, shading="gouraud")
    a.plot(return_times * FS, return_orders, "r.", ms=3, label="classical electrons")
    a.set_xlim(centers[0] * FS, centers[-1] * FS)
    a.set_ylim(orders_gabor[0], orders_gabor[-1])
    a.set_xlabel("time [fs]")
    a.set_title(title)
    a.grid(alpha=0.4)
    a.legend(loc="upper left")
ax[0].set_ylabel(r"frequency [$\omega$]")
fig.colorbar(mesh, ax=ax, label="log$_{10}$ of the intensity")
plt.show()

# %% [markdown]
# The left plot shows the emission with the large grid.
# In each half cycle, it follows an arc, as predicted by the classical electrons (red).
# For each photon energy below the cutoff, there are two return times:
# - **Short path:** the electron starts late and returns early.
#   The photon energy increases with time, this is the left side of the arc.
# - **Long path:** the electron starts early and returns late.
#   The photon energy decreases with time, this is the right side of the arc.
#
# Later in the pulse, there is also light from electrons that miss the atom and only recombine at a later return.
# Together, all these contributions give a complicated signal.
#
# In an experiment, the light of many atoms adds up, and with the right setup only the short paths interfere constructively (phase matching).
# We get a similar effect with a trick: electrons on long paths move further away from the atom, so we remove them with an absorber that already starts at $|x| = 30$.
# The right plot shows the result.
#
# ### A train of attosecond pulses
# Now we use a filter that lets only a part of the plateau pass, a Gaussian around the 35th order (54 eV).
# In an experiment, this can be done with thin metal foils or special mirrors.
# The inverse Fourier transform of the filtered spectrum gives the electric field of the pulses.
#
# We also calculate how short the pulses could be.
# For a given spectrum, the pulse is shortest if all frequencies have the same phase.


# %%
def filter_harmonics(
    ts: np.ndarray, signal: np.ndarray, center: float, width: float = 6.0, same_phase: bool = False
) -> np.ndarray:
    """Calculate the intensity of the light after a Gaussian filter.

    Args:
        ts: Equidistant times.
        signal: Acceleration of the electron.
        center: Center of the filter in units of the laser frequency.
        width: Width of the filter in units of the laser frequency.
        same_phase: Set the phases of all frequencies to 0, which gives the shortest possible pulse at t = 0.

    Returns:
        Intensity without the fast oscillation of the light.
    """
    dt = ts[1] - ts[0]
    n_fft = 2 ** int(np.ceil(np.log2(2 * len(ts))))
    orders = 2 * np.pi * np.fft.fftfreq(n_fft, dt) / omega
    # only positive frequencies, the absolute value is then the envelope
    filtered = 2 * np.fft.fft(signal, n_fft) * np.exp(-((orders - center) ** 2) / (2 * width**2)) * (orders > 0)
    if same_phase:
        field = np.roll(np.fft.ifft(np.abs(filtered)), np.argmin(np.abs(ts)))
    else:
        field = np.fft.ifft(filtered)
    return np.abs(field[: len(ts)]) ** 2


def pulse_length(ts: np.ndarray, intensity: np.ndarray) -> float:
    """Calculate the full width at half maximum of the strongest pulse.

    Args:
        ts: Equidistant times.
        intensity: Intensity at these times.

    Returns:
        Length of the pulse.
    """
    i_max = np.argmax(intensity)
    below = np.nonzero(intensity < intensity[i_max] / 2)[0]
    i_left = below[below < i_max][-1]
    i_right = below[below > i_max][0]
    half = intensity[i_max] / 2
    left = np.interp(half, intensity[i_left : i_left + 2], ts[i_left : i_left + 2])
    right = np.interp(-half, -intensity[i_right - 1 : i_right + 1], ts[i_right - 1 : i_right + 1])
    return right - left


train = filter_harmonics(ts, acc, center=35)
train_shortest = filter_harmonics(ts, acc, center=35, same_phase=True)
length_train = pulse_length(ts, train) * AS
length_shortest = pulse_length(ts, train_shortest) * AS
print(f"Length of the strongest pulse: {length_train:.0f} as")
print(f"Shortest possible pulse: {length_shortest:.0f} as")

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
ax[0].plot(ts * FS, laser_field(ts, n_cycles) / E_0, c="C3", lw=1, label="laser field")
ax[0].plot(ts * FS, train / train.max(), c="C0", label="filtered harmonics")
ax[0].set_xlim(-6, 6)
ax[0].set_xlabel("time [fs]")
ax[0].set_ylabel("intensity or field [arb. u.]")
ax[0].set_title("Train of attosecond pulses")

t_peak = ts[np.argmax(train)]
ax[1].plot((ts - t_peak) * AS, train / train.max(), label=f"pulse ({length_train:.0f} as)")
ax[1].plot(ts * AS, train_shortest / train_shortest.max(), "k--", label=f"same phase ({length_shortest:.0f} as)")
ax[1].set_xlim(-500, 500)
ax[1].set_xlabel("time [as]")
ax[1].set_title("Strongest pulse")
for a in ax:
    a.grid()
    a.legend(loc="upper left")
plt.show()

# %% [markdown]
# The harmonics form a train of pulses, two in each optical cycle.
# This is the same symmetry that allows only odd harmonics: the distance of the lines in the spectrum is $2\omega$, so the signal in time repeats after half a cycle.
# Both hold exactly only for a long laser pulse, here the pulses differ because the envelope changes.
#
# The pulses are much shorter than the cycle of the laser, but not as short as possible.
# The time-frequency plot shows the reason: on the short path, lower frequencies are emitted earlier than higher ones.
# This is the attochirp.
# A wider filter does not simply make the pulses shorter, because it also includes light that is emitted at other times.
#
# ### A single attosecond pulse
# For most experiments, a single pulse is more useful than a train.
# One way is to use a laser pulse with only a few cycles.
# The highest photon energies are then only generated in one or two half cycles.
# We filter the spectrum around the 62nd order (96 eV), close to the cutoff.
#
# For such a short pulse, it matters where the oscillation is relative to the envelope.
# This carrier-envelope phase $\varphi$ is the *phase* in *laser_field*.

# %%
n_cycles_short = 4
phases = (0.0, np.pi / 2)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True, layout="constrained")
single = []
for a, phase, name in zip(ax, phases, ("0", r"\pi/2"), strict=True):
    ts_short, acc_short = simulate(n_cycles_short, phase)
    single.append(filter_harmonics(ts_short, acc_short, center=62))
    length = pulse_length(ts_short, single[-1]) * AS
    a.plot(ts_short * FS, laser_field(ts_short, n_cycles_short, phase) / E_0, c="C3", lw=1, label="laser field")
    a.plot(ts_short * FS, single[-1] / single[-1].max(), c="C0", label="filtered harmonics")
    a.set_xlabel("time [fs]")
    a.set_title(rf"$\varphi = {name}$, strongest pulse: {length:.0f} as")
    a.grid()
    a.legend(loc="upper left")
ax[0].set_ylabel("intensity or field [arb. u.]")
plt.show()

# %% [markdown]
# For $\varphi = 0$, electrons from two half cycles reach the selected energy, and there are two pulses.
# For $\varphi = \pi/2$, there is only one.
# The carrier-envelope phase of the laser therefore has to be controlled to generate single attosecond pulses in this way.

# %% [markdown]
# **Exercises**
# 1. **Filter:** vary the center and the width of the filter for the pulse train.
#    Which width between 2 and 8 gives the shortest pulse at the 35th order?
#    Explain why there is an optimal width.
# 2. **Attochirp:** use *classical_returns* to calculate how fast the photon energy increases with the return time at the 35th order.
#    Compare it with the time-frequency plot.
# 3. **Compression:** multiply the filtered spectrum by $\mathrm{e}^{\mathrm{i}\beta(\Omega-\Omega_0)^2/2}$, where $\Omega_0$ is the center of the filter.
#    In an experiment, a thin metal foil can have this effect.
#    Which $\beta$ gives the shortest pulse, and how is it related to exercise 2?
# 4. **Carrier-envelope phase:** plot the pulses for the four-cycle laser pulse as a function of $\varphi$ between 0 and $\pi$.
#    What changes if the center of the filter is moved from the cutoff to the plateau?
# 5. **Two colors:** add a weak second laser with the frequency $2\omega$ and 10 % of the field strength to the pulse with 8 cycles.
#    How many pulses are there in each cycle now, and which harmonics appear in the spectrum?
#    What is the role of the relative phase of both lasers?
# 6. **Longer wavelength:** use $\omega = 0.04$ and adapt *x_max* and *x_absorb* to the longer paths of the electron.
#    How does the cutoff change?
#    Use the classical electrons to predict how the attochirp in the middle of the plateau depends on $\omega$, and check it.
# 7. **Attosecond streaking:** how can such a short pulse be measured?
#    Simulate an experiment in which the attosecond pulse ionizes the atom in the presence of a weak laser field.
#    Plot the momentum distribution of the free electron as a function of the delay between both.

# %% [markdown]
# **Expected results and further reading**
#
# To check your results of the exercises, compare them with [docs/expected_results.md](../docs/expected_results.md#attosecond-pulses).
#
# Publications and textbooks on this topic are listed in [docs/references.md](../docs/references.md#attosecond-pulses).
