# %% [markdown]
# # Hubbard dimer: controlling magnetism with light
# In many materials, magnetism is not caused by the magnetic forces between the spins, which are far too weak.
# It comes from the Coulomb repulsion and the hopping of the electrons, which together give an exchange interaction between the spins.
# Since a laser changes the hopping, it also changes this interaction, and it can even reverse its sign.
#
# In this script, you will
# - derive the exchange interaction with a Schrieffer-Wolff transformation and compare it with the exact solution,
# - combine it with the Floquet theory from *two_level_system.py* to describe a system in a laser field,
# - see how the laser changes the motion of the spins.
#
# ### Model
# We use the smallest possible system, two sites with two electrons.
# The Hamiltonian of the Hubbard model is
# $$\hat{H} = -\sum_{\sigma}\left(\hat{c}^{\dagger}_{1\sigma}\hat{c}_{2\sigma} + \hat{c}^{\dagger}_{2\sigma}\hat{c}_{1\sigma}\right) + U\sum_{i}\hat{n}_{i\uparrow}\hat{n}_{i\downarrow}.$$
# The first term is the hopping between the sites, as in *tight_binding.py*.
# The second term is the Coulomb repulsion, which costs the energy $U$ if both electrons are on the same site.
# All energies are given in units of the hopping amplitude, and we set $\hbar = 1$.
#
# If both spins point in the same direction, the electrons cannot hop at all because of the Pauli principle, and the energy is 0.
# We therefore only need the states with one spin up and one spin down,
# $$|{\uparrow\downarrow}, 0\rangle,\quad |0, {\uparrow\downarrow}\rangle,\quad |{\uparrow},{\downarrow}\rangle,\quad |{\downarrow},{\uparrow}\rangle.$$
# The first two are doubly occupied and have the energy $U$, the last two have the energy 0.
# In this basis, the Hamiltonian is a $4 \times 4$ matrix.
# Some of its elements have the opposite sign, because the operators of the electrons anticommute.

# %%
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm
from scipy.special import jv

plt.rcParams["axes.axisbelow"] = True  # draw the grid behind the data

# hopping from site 2 to site 1 in the basis (updown, 0), (0, updown), (up, down), (down, up)
hop = np.array([[0, 0, 1, -1], [0, 0, 0, 0], [0, 1, 0, 0], [0, -1, 0, 0]])
double_occ = np.diag([1, 1, 0, 0])  # number of doubly occupied sites
S1z = np.diag([0, 0, 0.5, -0.5])  # z component of the spin on site 1
singlet = np.array([0, 0, 1, -1]) / np.sqrt(2)


def hamiltonian(U: float, phase: float | np.ndarray = 0.0) -> np.ndarray:
    """Build the Hamiltonian of the Hubbard dimer.

    Args:
        U: Coulomb repulsion.
        phase: Phase of the hopping from site 2 to site 1, needed for the laser. It can also be an array.

    Returns:
        Hamiltonian of shape (..., 4, 4), where the first dimensions are those of the phase.
    """
    factor = np.exp(1j * np.asarray(phase))[..., None, None]
    return -(factor * hop + factor.conj() * hop.T) + U * double_occ


# %% [markdown]
# ### Exact solution
# The two states without double occupation can be combined to a singlet and a triplet,
# $$|s\rangle = \frac{1}{\sqrt{2}}\left(|{\uparrow},{\downarrow}\rangle - |{\downarrow},{\uparrow}\rangle\right),\quad |t\rangle = \frac{1}{\sqrt{2}}\left(|{\uparrow},{\downarrow}\rangle + |{\downarrow},{\uparrow}\rangle\right).$$
# Only the singlet is coupled to the doubly occupied states.
# The triplet belongs to the same spin multiplet as the states with parallel spins, so its energy is also exactly 0.
# The next cell plots the four energies as a function of $U$.

# %%
Us = np.linspace(0, 20, 101)
energies = np.array([np.linalg.eigvalsh(hamiltonian(U)) for U in Us])

fig, ax = plt.subplots()
ax.plot(Us, energies, label=["singlet", "triplet", "doubly occupied", "doubly occupied"])
ax.set_xlabel("U")
ax.set_ylabel("energy")
ax.set_title("Energies of the Hubbard dimer")
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# For large $U$, there are two groups of states: the doubly occupied ones at an energy of about $U$, and the two spin states close to 0.
# Within the lower group, the singlet is slightly below the triplet.
# This difference is the exchange interaction $J = E_t - E_s$.
# Antiparallel spins are preferred, because only they allow the electrons to hop and to gain energy.
# A positive $J$ is called antiferromagnetic, a negative one ferromagnetic.
#
# ### Schrieffer-Wolff transformation
# At low energies, the electrons are almost never in the doubly occupied states.
# We want a Hamiltonian that acts only on the spins but still contains the effect of the hopping.
# For this, we split the Hamiltonian into the repulsion $\hat{H}_0$ and the hopping $\hat{V}$, which couples both groups, and look for a unitary transformation that removes this coupling,
# $$\hat{H}' = \mathrm{e}^{\hat{S}}\hat{H}\,\mathrm{e}^{-\hat{S}} = \hat{H}_0 + \hat{V} + [\hat{S},\hat{H}_0] + [\hat{S},\hat{V}] + \frac{1}{2}[\hat{S},[\hat{S},\hat{H}_0]] + \dots$$
# The coupling vanishes in first order if we choose $\hat{S}$ such that $[\hat{S},\hat{H}_0] = -\hat{V}$.
# In the eigenbasis of $\hat{H}_0$ with the energies $E_m$, this means
# $$S_{mn} = \frac{V_{mn}}{E_m - E_n}.$$
# Inserting it above gives the effective Hamiltonian in second order,
# $$\hat{H}_{\text{eff}} = \hat{H}_0 + \frac{1}{2}[\hat{S},\hat{V}].$$
# The method works for any system with two groups of states whose distance is large compared to the coupling.


# %%
def schrieffer_wolff(H0: np.ndarray, V: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Perform a Schrieffer-Wolff transformation in second order.

    Args:
        H0: Diagonal Hamiltonian without coupling.
        V: Coupling, which is only allowed between states with different energies in H0.

    Returns:
        Generator S of the transformation and the effective Hamiltonian.
    """
    E = np.diag(H0)
    distance = E[:, None] - E[None, :]
    S = np.divide(V, distance, out=np.zeros_like(V), where=distance != 0)
    return S, H0 + 0.5 * (S @ V - V @ S)


U = 10.0  # Coulomb repulsion
H = hamiltonian(U).real
H0 = U * double_occ
S, H_eff = schrieffer_wolff(H0, H - H0)

print("Hamiltonian:\n", H)
print("After the transformation:\n", np.round(expm(S) @ H @ expm(-S), 3))
print("Effective Hamiltonian in second order:\n", np.round(H_eff, 3))

# %% [markdown]
# The original Hamiltonian couples both groups with elements of size 1.
# After the transformation, only elements of about 0.05 are left, which are of third order in the hopping.
#
# The lower right block of the effective Hamiltonian acts on the spins.
# It lowers the energy of the singlet and does not change the triplet, so we can write it with the spin operators,
# $$\hat{H}_{\text{spin}} = J\left(\hat{\vec{S}}_1\cdot\hat{\vec{S}}_2 - \frac{1}{4}\right) \quad\text{with}\quad J = \frac{4}{U}.$$
# This is the Heisenberg model.
# In units with the hopping amplitude $t_{\text{h}}$, the result is $J = 4t_{\text{h}}^2/U$.
# This is a virtual process: one electron hops to the other site, which costs the energy $U$, and then one of the two hops back.
#
# The next cell compares it with the exact solution $J = \frac{1}{2}\left(\sqrt{U^2+16}-U\right)$.

# %%
J_exact = -energies[:, 0]  # the energy of the triplet is 0
J_sw = 4 / Us[1:]

fig, ax = plt.subplots()
ax.plot(Us, J_exact, label="exact")
ax.plot(Us[1:], J_sw, "k--", label="Schrieffer-Wolff")
ax.set_xlabel("U")
ax.set_ylabel("J")
ax.set_ylim(0, 2.5)
ax.set_title("Exchange interaction")
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# The approximation is good if $U$ is much larger than the hopping.
# For $U = 10$, the error is 4 %.
#
# ### Exchange interaction in a laser field
# The electric field of the laser adds a phase to the hopping (Peierls substitution),
# $$-1 \to -\mathrm{e}^{\mathrm{i}A\sin(\omega t)},$$
# where $A\sin(\omega t)$ is the vector potential multiplied by the distance of the sites.
# In SI units, the dimensionless amplitude is $A = e a E_0/(\hbar\omega)$ with the distance $a$ of the sites and the field strength $E_0$.
# For $a = 4$ Å and $\hbar\omega = 1.5$ eV, $A = 1$ corresponds to a very strong field of about $4\cdot 10^9$ V/m.
#
# The phase contains all multiples of $\omega$,
# $$\mathrm{e}^{\mathrm{i}A\sin(\omega t)} = \sum_{n=-\infty}^{\infty} \mathcal{J}_n(A)\,\mathrm{e}^{\mathrm{i}n\omega t},$$
# where $\mathcal{J}_n$ are the Bessel functions (not to be confused with the exchange interaction $J$).
# An electron can now absorb or emit $n$ photons when it hops, with the amplitude $\mathcal{J}_n(A)$.
# The energy of the intermediate state is then $U + n\omega$ instead of $U$, and the Schrieffer-Wolff transformation gives
# $$J(A) = \sum_{n=-\infty}^{\infty} \frac{4\, \mathcal{J}_n(A)^2}{U + n\omega}.$$
#
# For the exact result, we use Floquet theory.
# As for the two-level system, we propagate the identity matrix over one period and calculate the quasienergies.
# The Hamiltonian is evaluated in the middle of each time step, and the matrix exponential is calculated from its eigenvectors.
# The triplet is not affected by the laser, so $J$ is minus the quasienergy of the Floquet state that is most similar to the singlet.


# %%
def step_operators(U: float, A: float, omega: float, nt: int = 200) -> np.ndarray:
    """Calculate the time evolution operators for all time steps of one laser period.

    Args:
        U: Coulomb repulsion.
        A: Dimensionless amplitude of the vector potential.
        omega: Angular frequency of the laser.
        nt: Number of time steps per period.

    Returns:
        Time evolution operators of shape (nt, 4, 4).
    """
    dt = 2 * np.pi / omega / nt
    ts_mid = (np.arange(nt) + 0.5) * dt
    evals, evecs = np.linalg.eigh(hamiltonian(U, A * np.sin(omega * ts_mid)))
    return (evecs * np.exp(-1j * evals * dt)[:, None, :]) @ evecs.conj().transpose(0, 2, 1)


def exchange_floquet(U: float, A: float, omega: float) -> float:
    """Calculate the exchange interaction in a laser field from the quasienergies.

    Args:
        U: Coulomb repulsion.
        A: Dimensionless amplitude of the vector potential.
        omega: Angular frequency of the laser.

    Returns:
        Exchange interaction.
    """
    Umat = np.eye(4)  # time evolution matrix for a single period
    for step in step_operators(U, A, omega):
        Umat = step @ Umat
    multipliers, states = np.linalg.eig(Umat)
    i_singlet = np.argmax(np.abs(singlet @ states))
    # quasienergy between -omega / 2 and omega / 2 with the opposite sign
    return np.angle(multipliers[i_singlet]) * omega / (2 * np.pi)


def exchange_schrieffer_wolff(U: float, A: float | np.ndarray, omega: float, n_max: int = 30) -> np.ndarray:
    """Calculate the exchange interaction in a laser field with the Schrieffer-Wolff transformation.

    Args:
        U: Coulomb repulsion.
        A: Dimensionless amplitude of the vector potential.
        omega: Angular frequency of the laser.
        n_max: Maximum number of absorbed or emitted photons.

    Returns:
        Exchange interaction.
    """
    ns = np.arange(-n_max, n_max + 1)
    return np.sum(4 * jv(ns, np.asarray(A)[..., None]) ** 2 / (U + ns * omega), axis=-1)


As = np.linspace(0, 3, 61)
omegas = (16.0, 6.0)  # laser frequencies above and below U
J_driven = np.array([[exchange_floquet(U, A, omega) for A in As] for omega in omegas])
J_driven_sw = np.array([exchange_schrieffer_wolff(U, As, omega) for omega in omegas])

fig, ax = plt.subplots()
for i, omega in enumerate(omegas):
    ax.plot(As, J_driven[i], c=f"C{i}", label=rf"exact, $\omega = {omega:.0f}$")
    ax.plot(As, J_driven_sw[i], c=f"C{i}", ls="--", label=rf"Schrieffer-Wolff, $\omega = {omega:.0f}$")
ax.axhline(0, c="k", lw=0.8)
ax.set_xlabel("A")
ax.set_ylabel("J")
ax.set_title("Exchange interaction in a laser field")
ax.grid()
ax.legend()
plt.show()

# %% [markdown]
# The laser can change the exchange interaction strongly:
# - For $\omega = 16$, which is larger than $U$, $J$ decreases and changes its sign at $A \approx 1.3$.
#   The laser turns an antiferromagnetic interaction into a ferromagnetic one.
# - For $\omega = 6$, which is smaller than $U$, $J$ first increases by about 7 % before it decreases.
#
# The reason is the term with one absorbed photon, $n = -1$.
# Its denominator $U - \omega$ is the energy that is still missing for the hopping.
# For $\omega < U$, it is smaller than $U$, so the hopping becomes easier and $J$ increases.
# For $\omega > U$, it is negative: the intermediate state is now below the spin states and pushes the singlet up instead of down.
#
# The formula fails close to a resonance $n\omega = U$.
# There, the electrons really absorb photons and doubly occupied states are created.
# In a real material, this heats the electrons, which limits how long such an effect can be used.
# The effect was predicted for extended systems by Mentink, Balzer and Eckstein (Nature Communications 6, 6708, 2015).
#
# ### Motion of the spins
# What does this mean for the spins?
# We start with spin up on site 1 and spin down on site 2.
# This is a superposition of singlet and triplet, so the spins exchange their directions with the frequency $J$,
# $$\langle \hat{S}_1^z\rangle(t) = \frac{1}{2}\cos(Jt).$$
# The next cell propagates this state without a laser, with a laser that weakens $J$, and with one for which $J$ almost vanishes.

# %%
omega = 16.0  # laser frequency
amplitudes = (0.0, 1.0, 1.325)
t_end = 50.0
nt = 200  # number of time steps per period
dt = 2 * np.pi / omega / nt
ts = np.arange(0, t_end, dt)

spins = np.empty((len(amplitudes), len(ts)))
for i, A in enumerate(amplitudes):
    steps = step_operators(U, A, omega, nt)
    psi = np.array([0, 0, 1, 0], dtype=np.complex128)  # spin up on site 1 and spin down on site 2
    for i_t in range(len(ts)):
        spins[i, i_t] = (psi.conj() @ S1z @ psi).real
        psi = steps[i_t % nt] @ psi

fig, ax = plt.subplots()
for i, A in enumerate(amplitudes):
    ax.plot(ts, spins[i], c=f"C{i}", lw=1, label=f"A = {A}")
    ax.plot(ts, 0.5 * np.cos(exchange_floquet(U, A, omega) * ts), "k--", lw=1)
ax.set_xlabel("time")
ax.set_ylabel(r"$\langle S_1^z\rangle$")
ax.set_title("Spin on site 1")
ax.set_ylim(-0.7, 0.55)
ax.grid()
ax.legend(loc="lower center", ncols=3)
plt.show()

# %% [markdown]
# The dashed lines show $\frac{1}{2}\cos(Jt)$ with $J$ from the quasienergies.
# They describe the slow motion very well.
# The laser slows the spins down, and for $A = 1.325$ it stops them almost completely.
# The fast oscillations on top come from the small part of the wave function in the doubly occupied states.

# %% [markdown]
# **Exercises**
# 1. **Exact solution:** write the Hamiltonian in the basis of the singlet, the triplet and the states $\left(|{\uparrow\downarrow},0\rangle \pm |0,{\uparrow\downarrow}\rangle\right)/\sqrt{2}$.
#    Derive the four energies and the exact $J$.
# 2. **Next order:** expand the exact $J$ for large $U$.
#    Compare the next term with the error of the Schrieffer-Wolff transformation in a plot with logarithmic axes.
# 3. **Resonance:** plot $J$ as a function of $\omega$ between 6 and 20 for A = 0.5.
#    How well does the formula work close to $\omega = U$?
#    Compare the plot with the avoided crossing of the two-level system.
# 4. **Two different sites:** add an energy difference, $+\Delta$ for a doubly occupied site 1 and $-\Delta$ for a doubly occupied site 2.
#    Use *schrieffer_wolff* to derive $J = 4U/(U^2-\Delta^2)$ and compare it with the exact energies.
# 5. **Laser pulse:** replace the constant amplitude by a pulse, $A(t) = A_0\sin^2(\pi t/T_{\text{p}})$ with $A_0 = 1.5$ and a duration $T_{\text{p}}$ of 50 laser periods.
#    How large is the double occupation during and after the pulse?
#    Show that the spins are rotated by the angle $\int J(A(t))\,\mathrm{d}t$.
# 6. **Three sites:** extend the script to a ring of three sites with three electrons.
#    In circularly polarized light, a new interaction of the three spins appears in fourth order of the hopping.
#    Which symmetry has to be broken for it?

# %% [markdown]
# **Expected results and further reading**
#
# To check your results of the exercises, compare them with [docs/expected_results.md](../docs/expected_results.md#hubbard-dimer).
#
# Publications and textbooks on this topic are listed in [docs/references.md](../docs/references.md#hubbard-dimer).
