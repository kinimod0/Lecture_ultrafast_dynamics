# %% [markdown]
# # Two-level system in an external field
# A two-level system in a periodic field is one of the simplest systems in which a strong field changes the energy levels.
# Examples are the spin of an electron in a static and a rotating magnetic field, or two states of an atom in the electric field of a laser.
#
# In this script, you will
# - learn how Floquet theory describes systems with a periodic Hamiltonian,
# - calculate the quasienergies numerically and compare them with the exact solution,
# - find the resonance in the quasienergies and in the susceptibility.
#
# The Hamiltonian for a circularly polarized field is
# $$\hat{H}(t)=\frac{\omega_0}{2} \hat{\sigma}_z + \frac{B_0}{2} \left\{ \hat{\sigma}_x \cos(\omega t) + \hat{\sigma}_y \sin(\omega t)\right\}.$$
# The distance between the two levels is $\omega_0$, and $B_0$ is the coupling strength to the field with the frequency $\omega$.
# For the spin of an electron, $\omega_0$ is proportional to the static magnetic field, with $\omega_0/2\pi = 28$ GHz at 1 T.
# We set $\hbar = 1$ and measure all energies in units of $\omega$.
#
# ### Floquet theory
# The Hamiltonian is periodic in time, $\hat{H}(t+T) = \hat{H}(t)$ with $T = 2\pi/\omega$.
# You already know the same situation in space: in a periodic potential, Bloch's theorem gives wave functions that are a plane wave times a periodic function.
# Floquet's theorem is the counterpart in time.
# There are solutions of the form
# $$\psi_j(t) = \mathrm{e}^{-\mathrm{i}\varepsilon_j t}\, u_j(t) \quad\text{with}\quad u_j(t+T) = u_j(t).$$
# The quasienergy $\varepsilon_j$ takes the role of the energy.
# Like the crystal momentum, it is not unique: $\varepsilon_j + \omega$ describes the same state, since $\mathrm{e}^{\mathrm{i}\omega t}$ is periodic and can be moved into $u_j(t)$.
# We choose the values between 0 and $\omega$, like a Brillouin zone.
#
# After one period, a Floquet state only gets a phase factor, $\psi_j(T) = \mathrm{e}^{-\mathrm{i}\varepsilon_j T}\psi_j(0)$.
# It is therefore an eigenvector of the time evolution operator $\hat{U}(T)$, and the quasienergies follow from the eigenvalues $\lambda_j$,
# $$\varepsilon_j = \frac{\mathrm{i}}{T} \ln \lambda_j \text{ mod }\omega.$$
#
# This gives a simple method for any periodic Hamiltonian:
# 1. Propagate the identity matrix over one period, which gives $\hat{U}(T)$.
# 2. Diagonalize $\hat{U}(T)$.
# 3. Calculate the quasienergies from its eigenvalues.
#
# Note that $\hat{U}(T)$ is unitary, but in general not Hermitian.
# Its eigenvalues are complex, and we cannot use the routines for Hermitian matrices.

# %%
import numpy as np
from scipy.integrate import complex_ode
from scipy.linalg import eigvals

# %% [markdown]
# ### Parameters
# We keep the field fixed and change the distance $\omega_0$ between the levels from omega_0_start to omega_0_end in nomega_0 steps.

# %%
t_0 = 0  # start time
B_0 = 0.1  # coupling strength to the external field
omega = 1.0  # frequency of the external field

# definition of the Pauli matrices
sigma_x = np.array([[0, 1], [1, 0]])
sigma_y = np.array([[0, -1j], [1j, 0]])
sigma_z = np.array([[1, 0], [0, -1]])

# table of the parameter omega_0 for the sweep
omega_0_start = 0.05
omega_0_end = 1.95
nomega_0 = 501

omega_0s = np.linspace(omega_0_start, omega_0_end, nomega_0)
domega_0s = omega_0s[1] - omega_0s[0]  # difference of two consecutive omega_0s

# %% [markdown]
# ### Quasienergies
# For each $\omega_0$, we propagate the two states $\psi_1 = (1,0)$ and $\psi_2 = (0, 1)$ over one period.
# Together, they form the identity matrix, so the results are the columns of the time evolution matrix *Umat*.

# %%
quasienergies = np.empty((nomega_0, 2), dtype=np.float64)

for i_o, omega_0 in enumerate(omega_0s):  # iteration over all omega_0s
    psi_01 = np.array([1, 0])  # state 1
    psi_02 = np.array([0, 1])  # state 2
    t_end = 2 * np.pi / omega  # time of a single period

    def hamiltonian(t: float) -> np.ndarray:
        """Calculate the Hamiltonian for a pseudo spin in an external circularly polarized field.

        Args:
            t: Time.

        Returns:
            Hamiltonian at time t of shape (2, 2).
        """
        # this function is used only within the same iteration, so omega_0 has the correct value
        return omega_0 / 2 * sigma_z + B_0 / 2 * (sigma_x * np.cos(omega * t) + sigma_y * np.sin(omega * t))  # noqa: B023

    def schroedinger_rhs(t: float, psi: np.ndarray) -> np.ndarray:
        """Calculate the right hand side of the Schrödinger equation.

        The equation is psi'(t) = -i H(t).psi(t).

        Args:
            t: Time.
            psi: State at time t.

        Returns:
            Time derivative of the state.
        """
        return -1j * hamiltonian(t).dot(psi)

    def jac(t: float, psi: np.ndarray) -> np.ndarray:
        """Calculate the Jacobian of the right hand side of the Schrödinger equation.

        The equation is psi'(t) = -i H(t).psi(t).

        Args:
            t: Time.
            psi: State at time t.

        Returns:
            Jacobian of shape (2, 2).
        """
        return -1j * hamiltonian(t)

    # tight tolerances, since the susceptibility is a second derivative and amplifies errors
    ode1 = complex_ode(schroedinger_rhs, jac)
    ode1.set_integrator("dop853", rtol=1e-10, atol=1e-12)
    ode1.set_initial_value(psi_01, t_0)
    ode1.integrate(t_end)

    ode2 = complex_ode(schroedinger_rhs, jac)
    ode2.set_integrator("dop853", rtol=1e-10, atol=1e-12)
    ode2.set_initial_value(psi_02, t_0)
    ode2.integrate(t_end)

    Umat = np.column_stack((ode1.y, ode2.y))  # time evolution matrix for a single period
    floquet_multipliers = eigvals(Umat)  # Floquet multipliers of the time evolution matrix
    quasienergies[i_o] = sorted(
        np.remainder(np.real(1j * np.log(floquet_multipliers)) * omega / (2 * np.pi), omega)
    )  # quasienergies from the Floquet multipliers

# %% [markdown]
# ### Comparison with the exact solution
# For circular polarization, the problem can also be solved exactly.
# In a frame that rotates with the field, $\psi(t) = \mathrm{e}^{-\mathrm{i}\omega t\hat{\sigma}_z/2}\varphi(t)$, the Hamiltonian does not depend on time any more,
# $$\hat{H}_{\text{rot}} = \frac{\omega_0-\omega}{2}\hat{\sigma}_z + \frac{B_0}{2}\hat{\sigma}_x.$$
# Its eigenvalues are $\pm\Omega/2$ with the Rabi frequency $\Omega = \sqrt{(\omega_0-\omega)^2+B_0^2}$.
# Back in the original frame, the quasienergies are
# $$\varepsilon_{\pm} = \frac{\omega \pm \Omega}{2} \text{ mod }\omega.$$
#
# The dotted lines in the plot show the quasienergies without coupling, $\pm\omega_0/2$ mod $\omega$.

# %%
import matplotlib.pyplot as plt

rabi = np.sqrt((omega_0s - omega) ** 2 + B_0**2)  # Rabi frequency
exact = np.remainder(np.column_stack((omega - rabi, omega + rabi)) / 2, omega)
uncoupled = np.remainder(np.column_stack((omega_0s, -omega_0s)) / 2, omega)

# Plot of the quasienergies over the iterated parameter
plt.figure()
plt.plot(omega_0s, quasienergies[:, 0], c="C0", label="numerical, lower")
plt.plot(omega_0s, quasienergies[:, 1], c="C1", label="numerical, upper")
plt.plot(omega_0s, exact[:, 0], "k--", label="exact")
plt.plot(omega_0s, exact[:, 1], "k--")
plt.plot(omega_0s, uncoupled[:, 0], c="gray", ls=":", label="without coupling")
plt.plot(omega_0s, uncoupled[:, 1], c="gray", ls=":")
plt.title("Quasienergies")
plt.xlabel(r"$\omega_0\,$[$\omega$]")
plt.ylabel(r"$\varepsilon_j\,$[$\omega$]")
plt.grid()
plt.legend()
plt.show()

# %% [markdown]
# Without coupling, the two lines cross at the resonance $\omega_0 = \omega$, where the energy of one photon is equal to the distance of the levels.
# The coupling turns this into an avoided crossing, and the gap at the resonance is $B_0$.
#
# Follow the lower line from left to right: far below the resonance, it belongs to the state with spin up, and far above to the state with spin down.
# If $\omega_0$ is changed slowly enough, the system stays on this line, and the spin is flipped.
# This is used in magnetic resonance and is called adiabatic passage.
#
# ### Magnetization and susceptibility
# For the spin of an electron, the magnetic moment points in the opposite direction of the spin.
# Up to constant factors, the magnetization in the $z$ direction is therefore $-\langle\hat{\sigma}_z\rangle/2$, averaged over one period.
# We do not need the states to calculate it, because the average is the derivative of the quasienergy with respect to $\omega_0$ (Hellmann-Feynman theorem),
# $$M^{(z)} = -\frac{\partial \varepsilon}{\partial \omega_0}.$$
# The susceptibility tells us how the magnetization reacts to a change of the static field,
# $$\chi_{\mathrm{m}}^{(zz)} = \frac{\partial M^{(z)}}{\partial \omega_0} = -\frac{\partial^2 \varepsilon}{\partial \omega_0^2}.$$
#
# We calculate both for the lower quasienergy with finite differences.

# %%
mag_z = -(quasienergies[2:, 0] - quasienergies[:-2, 0]) / (2 * domega_0s)
chi_zz = -np.diff(quasienergies[:, 0], 2) / domega_0s**2

# Plot of the magnetization in z-direction and of the susceptibility over the iterated parameter
fig, axs = plt.subplots(2, 1, sharex=True, layout="constrained")
axs[0].plot(omega_0s[1:-1], mag_z)
axs[0].set_title("Magnetization in z-direction")
axs[0].set_ylabel(r"$M^{(z)}\,$[1]")
axs[0].grid()
axs[1].plot(omega_0s[1:-1], chi_zz)
axs[1].set_title("Susceptibility")
axs[1].set_xlabel(r"$\omega_0\,$[$\omega$]")
axs[1].set_ylabel(r"$\chi_{\mathrm{m}}^{(zz)}\,$[$1/\omega$]")
axs[1].grid()
plt.show()

# %% [markdown]
# The magnetization changes its sign at the resonance, since the spin is flipped, and the susceptibility has a peak there.
#
# The numerical method only needs the time evolution over one period.
# It also works if there is no exact solution, as long as the Hilbert space is not too large.
# It can then be used, for example, to predict resonances for an experiment, or to determine the parameters of a model from measured resonances.

# %% [markdown]
# **Exercises**
# 1. **Rotating frame:** derive $\hat{H}_{\text{rot}}$ and the exact quasienergies.
#    Why does $\omega/2$ appear in them, although the eigenvalues of $\hat{H}_{\text{rot}}$ are $\pm\Omega/2$?
# 2. **Width of the resonance:** derive the height and the width of the peak in the susceptibility from the exact solution.
#    Check your results with B_0 = 0.05 and B_0 = 0.2.
# 3. **Rabi oscillations:** start with spin down and propagate the state over many periods.
#    Plot the probability of finding spin up for $\omega_0 = \omega$ and for $\omega_0 = 0.95\,\omega$.
#    How is the frequency of the oscillation related to the quasienergies?
# 4. **Linear polarization:** replace the field by $B_0\,\hat{\sigma}_x\cos(\omega t)$.
#    Show that this is the sum of two circular fields that rotate in opposite directions.
#    Use B_0 = 0.3 and values of $\omega_0$ between 0.5 and 1.5, and compare the position of the resonance with the Bloch-Siegert shift, $\omega_0 \approx \omega - B_0^2/(4\omega)$.
#    With the original range of $\omega_0$, the susceptibility has a spike close to $\omega_0 = 1.94$.
#    Why is it not a resonance?
# 5. **High-frequency approximation:** for linear polarization and $\omega_0 \ll \omega$, the quasienergies are approximately $\pm\frac{\omega_0}{2} J_0(2B_0/\omega)$ mod $\omega$ with the Bessel function $J_0$.
#    Check this for $\omega_0 = 0.1$ and B_0 between 0 and 3.
#    What happens to the spin when the Bessel function vanishes?
# 6. **Hellmann-Feynman theorem:** calculate the Floquet states from the eigenvectors of *Umat* and propagate them over one period.
#    Compare the average of $-\langle\hat{\sigma}_z\rangle/2$ with the magnetization above.
# 7. **Two spins:** extend the script to two coupled spins, for example with the coupling $J\,\hat{\sigma}_z^{(1)}\hat{\sigma}_z^{(2)}/4$.
#    How many resonances do you find, and where are they?

# %% [markdown]
# **Expected results and further reading**
#
# To check your results of the exercises, compare them with [docs/expected_results.md](../docs/expected_results.md#two-level-system).
#
# Publications and textbooks on this topic are listed in [docs/references.md](../docs/references.md#two-level-system).
