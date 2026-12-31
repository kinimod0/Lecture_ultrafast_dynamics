# %% [markdown]
# # Pump-probe spectroscopy with a damped two-level system
# How can we measure processes that only take femtoseconds, although every detector is much slower?
# Pump-probe spectroscopy uses two short laser pulses: the pump excites the system, and the probe tests it after a delay $\tau$.
# The time resolution is given by the length of the pulses and the delay, not by the detector.
#
# The scripts so far described isolated systems, which never return to equilibrium.
# Here, we add the influence of the environment.
#
# In this script, you will
# - describe an open quantum system with a density matrix and the Lindblad equation,
# - see how relaxation and dephasing damp the Rabi oscillations,
# - simulate two experiments that measure the relaxation time $T_1$ and the dephasing time $T_2$.
#
# ### Density matrix and Lindblad equation
# We use a system with a ground state $|g\rangle$ and an excited state $|e\rangle$, for example an exciton in a semiconductor.
# Its interaction with the environment makes the phase of the wave function random, so a single wave function is not enough any more.
# We need the density matrix
# $$\hat{\rho} = \begin{pmatrix} \rho_{gg} & \rho_{ge} \\ \rho_{eg} & \rho_{ee} \end{pmatrix}.$$
# The diagonal elements are the occupations of the states.
# The off-diagonal elements are the coherences, which are only nonzero for a superposition with a well-defined phase.
#
# If the environment forgets its interaction with the system quickly, the time evolution is given by the Lindblad equation,
# $$\frac{\mathrm{d}\hat{\rho}}{\mathrm{d}t} = -\mathrm{i}[\hat{H},\hat{\rho}] + \sum_j \left(\hat{L}_j\hat{\rho}\hat{L}_j^{\dagger} - \frac{1}{2}\left\{\hat{L}_j^{\dagger}\hat{L}_j, \hat{\rho}\right\}\right).$$
# The first term is the Schrödinger equation for a density matrix, and each operator $\hat{L}_j$ describes one process caused by the environment.
# We use two of them:
# - **Relaxation:** $\hat{L}_1 = \frac{1}{\sqrt{T_1}}\,|g\rangle\langle e|$. The excited state decays into the ground state with the relaxation time $T_1$.
# - **Pure dephasing:** $\hat{L}_2 = \sqrt{\gamma/2}\,\hat{\sigma}_z$. The environment disturbs the phase, but does not change the occupations.
#
# Without a laser, the excited state decays with $\mathrm{e}^{-t/T_1}$ and the coherences with $\mathrm{e}^{-t/T_2}$, where
# $$\frac{1}{T_2} = \frac{1}{2T_1} + \gamma.$$
#
# ### Laser
# The laser has the frequency $\omega$, and the distance of the levels is $\omega_0$.
# As for the exact solution in *two_level_system.py*, we use a frame that rotates with the laser.
# For linear polarization, this is only an approximation, the rotating wave approximation, which is very good for a weak field close to the resonance.
# With $\hbar = 1$, the Hamiltonian is
# $$\hat{H} = -\delta\,|e\rangle\langle e| + \frac{1}{2}\left(\Omega(t)\,|e\rangle\langle g| + \Omega^*(t)\,|g\rangle\langle e|\right),$$
# with the detuning $\delta = \omega - \omega_0$ and the Rabi frequency $\Omega(t)$, which is proportional to the electric field.
# The fast oscillation with $\omega$ has disappeared, so we can use long time steps.
# All times are given in fs.

# %%
from collections.abc import Callable

import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from scipy.linalg import expm

plt.rcParams["axes.axisbelow"] = True  # draw the grid behind the data

T1 = 1000.0  # relaxation time in fs
T2 = 200.0  # dephasing time in fs
delta = 0.0  # detuning of the laser in 1/fs

# operators in the basis g, e
lower = np.array([[0, 1], [0, 0]])  # |g><e|
excited = np.array([[0, 0], [0, 1]])  # |e><e|
sigma_z = np.array([[1, 0], [0, -1]])

# %% [markdown]
# ### Liouvillian
# The Lindblad equation is linear in $\hat{\rho}$.
# If we write the four elements of $\hat{\rho}$ into one vector $(\rho_{gg}, \rho_{ge}, \rho_{eg}, \rho_{ee})$, it becomes
# $$\frac{\mathrm{d}\vec{\rho}}{\mathrm{d}t} = \mathcal{L}\,\vec{\rho}$$
# with a $4 \times 4$ matrix, the Liouvillian.
# It has the same form as the Schrödinger equation, but $\mathcal{L}$ is not anti-Hermitian, because the environment damps the system.
#
# The matrix follows from the rule that $\hat{A}\hat{\rho}\hat{B}$ becomes $(\hat{A}\otimes\hat{B}^{\mathsf{T}})\,\vec{\rho}$ with the Kronecker product.
# The function *liouvillian* works for any Hamiltonian and any operators $\hat{L}_j$.


# %%
def liouvillian(H: np.ndarray, jumps: list[np.ndarray]) -> NDArray[np.complex128]:
    """Build the matrix of the Lindblad equation for the vector of the density matrix.

    Args:
        H: Hamiltonian of shape (n, n).
        jumps: Operators that describe the influence of the environment.

    Returns:
        Liouvillian of shape (n^2, n^2).
    """
    unit = np.eye(len(H))
    result = -1j * (np.kron(H, unit) - np.kron(unit, H.T))
    for L in jumps:
        LL = L.conj().T @ L
        result += np.kron(L, L.conj()) - 0.5 * (np.kron(LL, unit) + np.kron(unit, LL.T))
    return result


gamma = 1 / T2 - 1 / (2 * T1)  # rate of the pure dephasing
jumps = [np.sqrt(1 / T1) * lower, np.sqrt(gamma / 2) * sigma_z]

# L(t) = L_0 + Re(Omega) * L_re + Im(Omega) * L_im
L_0 = liouvillian(-delta * excited, jumps)
L_re = liouvillian(0.5 * (lower.T + lower), [])
L_im = liouvillian(0.5j * (lower.T - lower), [])

rho_ground = np.array([1, 0, 0, 0], dtype=np.complex128)  # the system starts in the ground state

# %% [markdown]
# ### Damped Rabi oscillations
# We first look at a laser that is switched on at $t = 0$ and then stays constant.
# The Liouvillian does not depend on time, so the solution is $\vec{\rho}(t) = \mathrm{e}^{\mathcal{L}t}\vec{\rho}(0)$.
#
# For a long time, the system approaches a steady state.
# On resonance, its occupation is
# $$\rho_{ee}(\infty) = \frac{1}{2}\,\frac{\Omega^2 T_1 T_2}{1 + \Omega^2 T_1 T_2}.$$

# %%
rabis = (0.002, 0.01, 0.05)  # Rabi frequencies in 1/fs
dt_rabi = 2.0  # time step in fs
ts_rabi = np.arange(0, 1501, dt_rabi)

rho_ee_rabi = np.empty((len(rabis), len(ts_rabi)))
for i, rabi in enumerate(rabis):
    step = expm(dt_rabi * (L_0 + rabi * L_re))
    rho = rho_ground
    for i_t in range(len(ts_rabi)):
        rho_ee_rabi[i, i_t] = rho[3].real
        rho = step @ rho

fig, ax = plt.subplots()
for i, rabi in enumerate(rabis):
    saturation = rabi**2 * T1 * T2
    ax.plot(ts_rabi, rho_ee_rabi[i], c=f"C{i}", label=rf"$\Omega$ = {rabi} / fs")
    ax.axhline(0.5 * saturation / (1 + saturation), c=f"C{i}", ls="--", lw=1)
ax.set_xlabel("time [fs]")
ax.set_ylabel(r"$\rho_{ee}$")
ax.set_title("Damped Rabi oscillations")
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# The dashed lines show the steady states.
# For a strong laser, the occupation first oscillates with the Rabi frequency, as in an isolated system.
# Then the environment destroys the coherence, and the oscillation disappears.
# For the weakest laser, there is no oscillation at all.
#
# The occupation of the steady state never exceeds 1/2, no matter how strong the laser is.
# This is why a laser medium needs at least three levels.
# With a short pulse, however, more than half of the system can be excited, because the environment has no time to act.
#
# ### Pulses
# Now we need a Rabi frequency that depends on time.
# We use pulses with a Gaussian shape,
# $$\Omega(t) = \frac{\theta}{\sqrt{2\pi}\,\sigma}\,\mathrm{e}^{-t^2/(2\sigma^2)}.$$
# The pulse area $\theta = \int\Omega(t)\,\mathrm{d}t$ determines the effect of a short pulse on resonance: it excites $\rho_{ee} = \sin^2(\theta/2)$.
# A pulse with $\theta = \pi$ excites the system completely, and one with $\theta = \pi/2$ creates a superposition with the largest coherence.
#
# The equation is solved with the Runge-Kutta method of 4th order.
# To save time, we solve it for many different delays and phases of the pulses at once.

# %%
sigma = 15.0  # length of the pulses in fs
dt = 2.0  # time step in fs


def pulse(t: float | np.ndarray, area: float) -> np.ndarray:
    """Calculate the Rabi frequency of a Gaussian pulse with its maximum at t = 0.

    Args:
        t: Time.
        area: Pulse area.

    Returns:
        Rabi frequency at time t.
    """
    return area / (np.sqrt(2 * np.pi) * sigma) * np.exp(-(np.asarray(t) ** 2) / (2 * sigma**2))


def propagate(field: Callable[[float], np.ndarray], ts: np.ndarray) -> np.ndarray:
    """Solve the Lindblad equation for several fields at once, starting in the ground state.

    Args:
        field: Function for the complex Rabi frequencies of all fields at a given time, shape (n_fields,).
        ts: Equidistant times.

    Returns:
        Vectors of the density matrices of shape (len(ts), n_fields, 4).
    """

    def rhs(t: float, rho: np.ndarray) -> np.ndarray:
        """Calculate the time derivative of the density matrices."""
        rabi = field(t)[:, None]
        return rho @ L_0.T + rabi.real * (rho @ L_re.T) + rabi.imag * (rho @ L_im.T)

    h = ts[1] - ts[0]
    rhos = np.empty((len(ts), len(field(ts[0])), 4), dtype=np.complex128)
    rhos[0] = rho_ground
    for i_t, t in enumerate(ts[:-1].tolist()):
        rho = rhos[i_t]
        k1 = rhs(t, rho)
        k2 = rhs(t + h / 2, rho + h / 2 * k1)
        k3 = rhs(t + h / 2, rho + h / 2 * k2)
        k4 = rhs(t + h, rho + h * k3)
        rhos[i_t + 1] = rho + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return rhos


# %% [markdown]
# ### Pump-probe experiment
# The pump arrives at $t = 0$ and the probe at $t = \tau$.
# The probe is so weak that it does not change the system much, and we measure how much of it is absorbed.
#
# From the Lindblad equation, the laser changes the occupation with the rate $\text{Im}(\Omega\,\rho_{ge})$, and each excitation costs one photon.
# The number of photons absorbed from the probe is therefore
# $$N(\tau) = \int \text{Im}\left(\Omega_{\text{probe}}(t)\,\rho_{ge}(t)\right)\mathrm{d}t.$$
# In an experiment, pump and probe come from different directions, and the contributions that depend on their relative phase go to other directions.
# We remove them by averaging over four phases of the probe.
#
# The signal is the relative change of the absorption caused by the pump,
# $$S(\tau) = \frac{N_{\text{without pump}} - N(\tau)}{N_{\text{without pump}}}.$$

# %%
area_pump = np.pi / 3
area_probe = 0.01
phases = np.exp(0.5j * np.pi * np.arange(4))  # phase factors of the probe

delays = np.concatenate((np.arange(-100, 100, 5), np.arange(100, 3001, 50))).astype(np.float64)
ts = np.arange(-200, delays[-1] + 100, dt)

# all combinations of delays and phases
tau_all = np.repeat(delays, len(phases))
phase_all = np.tile(phases, len(delays))


def absorbed_photons(area_pump: float) -> np.ndarray:
    """Calculate the number of photons absorbed from the probe, averaged over its phase.

    Args:
        area_pump: Pulse area of the pump.

    Returns:
        Number of absorbed photons for all delays.
    """
    rhos = propagate(lambda t: pulse(t, area_pump) + phase_all * pulse(t - tau_all, area_probe), ts)
    probe = phase_all * pulse(ts[:, None] - tau_all, area_probe)
    photons = np.sum((probe * rhos[:, :, 1]).imag, axis=0) * dt
    return photons.reshape(len(delays), len(phases)).mean(axis=1)


photons_off = absorbed_photons(0.0)
signal = (photons_off - absorbed_photons(area_pump)) / photons_off

# occupation of the excited state after the pump without a probe
rho_ee = propagate(lambda t: np.array([pulse(t, area_pump)]), ts)[:, 0, 3].real

# fit of an exponential decay after the pump
after = delays >= 100
T1_fit = -1 / np.polyfit(delays[after], np.log(signal[after]), 1)[0]
print(f"Relaxation time from the fit: {T1_fit:.1f} fs")

fig, ax = plt.subplots()
ax.plot(delays, signal, "o", ms=4, label=r"signal $S(\tau)$")
ax.plot(ts, 2 * rho_ee, "k--", lw=1, label=r"$2\rho_{ee}$ without probe")
ax.set_xlabel(r"delay $\tau$ [fs]")
ax.set_ylabel("relative change of the absorption")
ax.set_title("Pump-probe signal")
ax.set_xlim(-150, 3000)
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# The signal follows twice the occupation of the excited state, and a fit gives the relaxation time $T_1$.
# The factor of 2 has two reasons, each of which contributes $\rho_{ee}$:
# - **Bleaching:** the excited part of the system is missing in the ground state and cannot absorb the probe any more.
# - **Stimulated emission:** the probe can bring the excited part back to the ground state, which gives an additional photon.
#
# Around $\tau = 0$, the signal does not rise suddenly, but within the length of the pulses.
# This limits the time resolution of the experiment.
#
# ### Measuring the dephasing
# The pump-probe signal shows only the occupations, so it does not tell us how long the coherence lives.
# For this, we need two pulses with a fixed relative phase.
# This is the idea of Ramsey interferometry:
# 1. The first pulse with $\theta = \pi/2$ creates a superposition of both states.
# 2. During the delay $\tau$, the coherence decays with $T_2$.
# 3. The second pulse with $\theta = \pi/2$ converts the remaining coherence into an occupation, which can be measured.
#
# If nothing has been lost, two pulses with the same phase act like one pulse with $\theta = \pi$ and excite the system completely.
# With the opposite phase, the second pulse reverses the first one, and the system returns to the ground state.
# The difference of both occupations therefore measures the coherence that is left after the delay.

# %%
delays_T2 = np.arange(80, 801, 20).astype(np.float64)
ts_T2 = np.arange(-100, delays_T2[-1] + 101, dt)

# second pulse with the same and with the opposite phase
tau_all_T2 = np.tile(delays_T2, 2)
sign_all_T2 = np.repeat((1, -1), len(delays_T2))
rhos_T2 = propagate(lambda t: pulse(t, np.pi / 2) + sign_all_T2 * pulse(t - tau_all_T2, np.pi / 2), ts_T2)

# occupation directly after the second pulse
i_after = np.searchsorted(ts_T2, tau_all_T2 + 80)
rho_ee_T2 = rhos_T2[i_after, np.arange(len(tau_all_T2)), 3].real.reshape(2, -1)
contrast = rho_ee_T2[0] - rho_ee_T2[1]

T2_fit = -1 / np.polyfit(delays_T2, np.log(contrast), 1)[0]
print(f"Dephasing time from the fit: {T2_fit:.1f} fs")

fig, ax = plt.subplots()
ax.plot(delays_T2, rho_ee_T2[0], "o", ms=4, label="same phase")
ax.plot(delays_T2, rho_ee_T2[1], "o", ms=4, label="opposite phase")
ax.set_xlabel(r"delay $\tau$ [fs]")
ax.set_ylabel(r"$\rho_{ee}$ after the second pulse")
ax.set_title("Two pulses with a fixed phase")
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# Both curves approach the same value, because without coherence the phase of the second pulse does not matter any more.
# Their difference decays with $T_2$, which is much shorter than $T_1$ here.
#
# **Exercises**
# 1. **Relaxation and dephasing:** derive the decay of $\rho_{ee}$ and $\rho_{ge}$ without a laser from the Lindblad equation.
#    Why can $T_2$ never be larger than $2T_1$?
# 2. **Rabi oscillations:** calculate the eigenvalues of the Liouvillian on resonance.
#    Above which Rabi frequency does the occupation oscillate?
# 3. **Line width:** calculate the steady state as a function of the detuning and plot it for several Rabi frequencies.
#    How does the width of the line depend on $T_2$ for a weak laser, and what changes for a strong one?
# 4. **Time resolution:** set $T_1 = T_2 = 50$ fs and compare pulses with $\sigma$ = 15 fs, 30 fs and 60 fs.
#    Adapt the delays and the range of the fit.
#    Which part of the signal can still be used to determine $T_1$?
# 5. **Ramsey fringes:** repeat the measurement of $T_2$ with a detuning of 0.02 / fs.
#    Explain the oscillation of the signal.
#    How can it be used to measure the energy of the excited state precisely?
# 6. **Photon echo:** in many materials, the energy of the excited state differs from place to place.
#    Average the coherence $\rho_{ge}(t)$ after a $\pi/2$ pulse over many detunings with a Gaussian distribution of width 0.02 / fs.
#    Then add a second pulse with $\theta = \pi$ at the time $\tau$.
#    What happens at $t = 2\tau$, and what does its dependence on $\tau$ tell you?

# %% [markdown]
# **Expected results and further reading**
#
# To check your results of the exercises, compare them with [docs/expected_results.md](../docs/expected_results.md#pump-probe-spectroscopy).
#
# Publications and textbooks on this topic are listed in [docs/references.md](../docs/references.md#pump-probe-spectroscopy).
