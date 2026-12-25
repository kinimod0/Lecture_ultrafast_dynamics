# %% [markdown]
# ### Two-level system in an external field
# In this Jupyter notebook, we study a two-level system under the influence of a circularly polarized classical field.
# Such systems can be realized with the electron spin, in which case the classical field is a magnetic field.
# Two atomic states can also form a two-level system, whose occupation can be influenced by an electric field.
# In general, the Hamiltonian reads
#
# $$\hat{H}=\frac{\omega_0}{2} \hat{\sigma}_z + \frac{B_0}{2} \left\{ \hat{\sigma}_x \cos(\omega t) + \hat{\sigma}_y \sin(\omega t)\right\}.$$
#
# In Floquet theory, the identity matrix is propagated over one period and the resulting matrix is then diagonalized.
# The eigenvalues are converted to the quasienergies via
# $$\varepsilon_j = \frac{\mathrm{i}}{T} \ln \lambda_j \text{ mod }\omega$$
# Here, $T$ is the duration of the period and $\lambda$ are the eigenvalues.
#
# We start by importing the required modules.
# We need "numpy" for the tensors, "scipy.integrate" for the propagation and "scipy.linalg" for calculating the eigenvalues.
# Note that we cannot use the Hermitian version of the diagonalization, since the time evolution matrix over one period is unitary but in general not Hermitian, and has complex eigenvalues.

# %%
import numpy as np
from scipy.integrate import complex_ode
from scipy.linalg import eigvals

# %% [markdown]
# Next, the following parameters are set:
# - start time $t_0$,
# - coupling strength to the external field $B_0$,
# - excitation frequency $\omega$.
#
# We also need the Pauli matrices $\sigma_{\alpha}$.
# To put the result into context, we can cover a parameter range $\omega_0 \in [ \omega_0^\text{start}, \omega_0^\text{end} ]$, as done below, by dividing this range into $\omega_0^n$ intervals and iterating over the individual components.

# %%
t_0 = 0  # start time
B_0 = 0.1  # coupling strength to the external field
omega = 1.0  # central frequency of the external field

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
# What remains is the propagation and the calculation of the quasienergies.
# For this, we use the states $\psi_1 = \{1,0\}$ and $\psi_2 = \{0, 1\}$, which together form the identity matrix.
# The ordinary differential equations are integrated in the objects _ODE1_ and _ODE2_.
# _Umat_ is equivalent to $\mathrm{e}^{-\mathrm{i} \hat{H}_{\mathrm{F}} T}$.

# %%
quasienergies = np.empty((nomega_0, 2), dtype=np.float64)

for i_o, omega_0 in enumerate(omega_0s):  # iteration over all omega_0s
    psi_01 = np.array([1, 0])  # state 1
    psi_02 = np.array([0, 1])  # state 2
    t_end = 2 * np.pi / omega  # time of a single period

    def Hmat(t: float) -> np.ndarray:
        """Calculate the Hamiltonian for a pseudo spin in an external circularly polarized field.

        Args:
            t: Time.

        Returns:
            Hamiltonian at time t of shape (2, 2).
        """
        # Hmat is used only within the same iteration, so omega_0 has the correct value
        return omega_0 / 2 * sigma_z + B_0 / 2 * (sigma_x * np.cos(omega * t) + sigma_y * np.sin(omega * t))  # noqa: B023

    def SE(t: float, psi: np.ndarray) -> np.ndarray:
        """Calculate the right hand side of the Schrödinger equation.

        The equation is psi'(t) = -i H(t).psi(t).

        Args:
            t: Time.
            psi: State at time t.

        Returns:
            Time derivative of the state.
        """
        return -1j * Hmat(t).dot(psi)

    def jac(t: float, psi: np.ndarray) -> np.ndarray:
        """Calculate the Jacobian of the right hand side of the Schrödinger equation.

        The equation is psi'(t) = -i H(t).psi(t).

        Args:
            t: Time.
            psi: State at time t.

        Returns:
            Jacobian of shape (2, 2).
        """
        return -1j * Hmat(t)

    # tight tolerances, since the susceptibility is a second derivative and amplifies errors
    ode1 = complex_ode(SE, jac)
    ode1.set_integrator("dop853", rtol=1e-10, atol=1e-12)
    ode1.set_initial_value(psi_01, t_0)
    ode1.integrate(t_end)

    ode2 = complex_ode(SE, jac)
    ode2.set_integrator("dop853", rtol=1e-10, atol=1e-12)
    ode2.set_initial_value(psi_02, t_0)
    ode2.integrate(t_end)

    Umat = np.array([ode1.y, ode2.y], dtype=np.complex128)  # time evolution matrix for a single period
    floquet_multipliers = eigvals(Umat)  # Floquet multipliers of the time evolution matrix
    quasienergies[i_o] = sorted(
        np.remainder(np.real(1j * np.log(floquet_multipliers)) * omega / (2 * np.pi), omega)
    )  # quasienergies from the Floquet multipliers

# %% [markdown]
# Now we can plot the results.
# We use a line plot of the quasienergies over the energy difference between the excited state and the ground state.
#
# Below that, we can plot the negative second derivative with respect to the parameter, which gives us the susceptibility.
#
# If we now consider the example of a spin in a static and a circular field, the susceptibility can be identified as the magnetic susceptibility for the $z$ component:
# $$M^{(z)} \sim \partial E / \partial \omega_0$$
# and therefore
# $$\chi_{\mathrm{m}}^{(zz)} \sim \partial^2 E / \partial \omega_0^2.$$
#

# %%
import matplotlib.pyplot as plt

# Plot of the quasienergies over the iterated parameter
plt.plot(omega_0s, quasienergies)
plt.title(r"Quasienergies in dependence of $\omega_0$")
plt.xlabel(r"$\omega_0\,$[arb.$\,$u.]")
plt.ylabel(r"$\varepsilon_j\,$[$\omega_0$]")
plt.show()

# %%
mag_z1 = (np.roll(quasienergies[:, 1], 1)[1:-1] - np.roll(quasienergies[:, 1], -1)[1:-1]) / (2 * domega_0s)
# Plot of the magnetization in z-direction over the iterated parameter
plt.plot(omega_0s[1:-1], mag_z1)
plt.title("Magnetization in z-direction")
plt.xlabel(r"$\omega_0\,$[arb.$\,$u.]")
plt.ylabel(r"$M^{(z)}\,$[arb.$\,$u.]")
plt.show()

# Plot of the susceptibility over the iterated parameter
plt.plot(omega_0s[1:-1], -np.diff(quasienergies[:, 0], 2) / domega_0s**2)
plt.title("Susceptibility")
plt.xlabel(r"$\omega_0\,$[arb.$\,$u.]")
plt.ylabel(r"$\chi_{\mathrm{m}}^{(zz)}\,$[arb.$\,$u.]")
plt.show()

# %% [markdown]
# As one might have expected, a kind of resonance behavior can be seen at $\omega_0=\omega$.
# For a problem that is more complex or can no longer be solved analytically, and whose Hilbert space is not too large, this method can be used, for example, to find resonances that can then be made accessible in experiments.
# This allows the parameters of a system to be determined for models.
# Feel free to change this code and experiment with it.
# For example, you could compare the results of the high-frequency approximation for linear polarization from the lecture with the exact solution.
# Or you could try to look at a system of two coupled spins.
