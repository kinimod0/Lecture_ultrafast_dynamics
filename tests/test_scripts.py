"""Run all scripts and compare their results with exact solutions and conservation laws."""

import runpy
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import matplotlib
import numpy as np
import pytest
from scipy.signal import find_peaks

SCRIPTS = Path(__file__).parents[1] / "scripts"


def run_script(name: str) -> dict[str, Any]:
    """Run a script, an error in it is raised.

    Args:
        name: Name of the script without the file extension.

    Returns:
        All variables of the script after it has finished.
    """
    return runpy.run_path(str(SCRIPTS / f"{name}.py"))


@pytest.fixture(scope="module", autouse=True)
def script_environment() -> Iterator[None]:
    """Let the scripts find helpers.py and plot without opening windows."""
    matplotlib.use("agg")
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(SCRIPTS)
        yield


@pytest.fixture(scope="module")
def tight_binding() -> dict[str, Any]:
    """Run the tight-binding script once for all of its tests."""
    return run_script("tight_binding")


@pytest.fixture(scope="module")
def two_level() -> dict[str, Any]:
    """Run the two-level script once for all of its tests."""
    return run_script("two_level_system")


@pytest.fixture(scope="module")
def hubbard() -> dict[str, Any]:
    """Run the Hubbard dimer script once for all of its tests."""
    return run_script("hubbard_dimer")


@pytest.fixture(scope="module")
def pump_probe() -> dict[str, Any]:
    """Run the pump-probe script once for all of its tests."""
    return run_script("pump_probe")


@pytest.fixture(scope="module")
def floquet_graphene() -> dict[str, Any]:
    """Run the script about graphene in circularly polarized light once for all of its tests."""
    return run_script("floquet_graphene")


@pytest.fixture(scope="module")
def hhg() -> dict[str, Any]:
    """Run the script of the 1D atom once for all of its tests."""
    return run_script("high_harmonic_generation")


@pytest.fixture(scope="module")
def attosecond() -> dict[str, Any]:
    """Run the script about attosecond pulses once for all of its tests."""
    return run_script("attosecond_pulses")


@pytest.fixture(scope="module")
def streaking() -> dict[str, Any]:
    """Run the script about attosecond streaking once for all of its tests."""
    return run_script("attosecond_streaking")


@pytest.fixture(scope="module")
def hydrogen() -> dict[str, Any]:
    """Run the hydrogen script once for all of its tests."""
    return run_script("hydrogen_atom")


def test_one_band_model(tight_binding: dict[str, Any]) -> None:
    """The Hamiltonians in real and in reciprocal space have the same eigenvalues."""
    np.testing.assert_allclose(tight_binding["eps_r"], np.sort(tight_binding["eps_k"]), atol=1e-12)


def test_two_band_model(tight_binding: dict[str, Any]) -> None:
    """The energies are eps0 -+ sqrt(dlt^2 + |1 + exp(ik)|^2)."""
    root = np.sqrt(tight_binding["dlt"] ** 2 + 4 * np.cos(tight_binding["ks_64"] / 2) ** 2)
    exact = tight_binding["eps0"] + np.stack((-root, root), axis=1)
    np.testing.assert_allclose(tight_binding["epsk_64"], exact, atol=1e-12)


def test_graphene_dirac_points(tight_binding: dict[str, Any]) -> None:
    """The bands touch at K and K' and have the energies -3 and 3 at Gamma."""
    kpts = np.array([[1 / 3, 1 / 3], [-1 / 3, -1 / 3], [0.0, 0.0]])
    lower, upper = tight_binding["graphene_bands"](kpts)
    np.testing.assert_allclose(lower, [0, 0, -3], atol=1e-12)
    np.testing.assert_allclose(upper, [0, 0, 3], atol=1e-12)


def test_two_level_exact_solution(two_level: dict[str, Any]) -> None:
    """The quasienergies and the susceptibility match the exact solution in the rotating frame."""
    omega, B_0, omega_0s = two_level["omega"], two_level["B_0"], two_level["omega_0s"]
    rabi = np.sqrt((omega_0s - omega) ** 2 + B_0**2)
    exact = np.sort(np.remainder(np.stack((omega + rabi, omega - rabi), axis=1) / 2, omega), axis=1)
    np.testing.assert_allclose(two_level["quasienergies"], exact, atol=1e-9)

    # the susceptibility is the negative second derivative of the lower quasienergy
    derivatives = [
        np.diff(energies[:, 0], 2) / two_level["domega_0s"] ** 2 for energies in (two_level["quasienergies"], exact)
    ]
    np.testing.assert_allclose(*derivatives, atol=1e-5)


def test_two_level_magnetization(two_level: dict[str, Any]) -> None:
    """The magnetization is (omega_0 - omega) / (2 Omega), and the susceptibility is its derivative."""
    detuning = two_level["omega_0s"][1:-1] - two_level["omega"]
    rabi = np.sqrt(detuning**2 + two_level["B_0"] ** 2)
    np.testing.assert_allclose(two_level["mag_z"], detuning / (2 * rabi), atol=1e-3)
    np.testing.assert_allclose(two_level["chi_zz"], two_level["B_0"] ** 2 / (2 * rabi**3), atol=1e-2)


def test_hubbard_exact_energies(hubbard: dict[str, Any]) -> None:
    """The energies are 0 for the triplet, U for one doubly occupied state and (U -+ sqrt(U^2 + 16)) / 2."""
    U = hubbard["Us"]
    root = np.sqrt(U**2 + 16)
    exact = np.sort(np.stack(((U - root) / 2, 0 * U, U, (U + root) / 2), axis=1), axis=1)
    np.testing.assert_allclose(hubbard["energies"], exact, atol=1e-12)


def test_hubbard_schrieffer_wolff(hubbard: dict[str, Any]) -> None:
    """The effective Hamiltonian is the Heisenberg model with J = 4 / U."""
    J = 4 / hubbard["U"]
    np.testing.assert_allclose(hubbard["H_eff"][2:, 2:], J / 2 * np.array([[-1, 1], [1, -1]]), atol=1e-12)
    np.testing.assert_allclose(hubbard["H_eff"][:2, 2:], 0, atol=1e-12)


def test_hubbard_laser(hubbard: dict[str, Any]) -> None:
    """Without a laser, J is exact, and a laser with a frequency above U reverses its sign."""
    U = hubbard["U"]
    np.testing.assert_allclose(hubbard["J_driven"][:, 0], (np.sqrt(U**2 + 16) - U) / 2, atol=1e-10)
    np.testing.assert_allclose(hubbard["J_driven"][0], hubbard["J_driven_sw"][0], atol=0.02)
    assert hubbard["J_driven"][0].min() < -0.15


def test_pump_probe_trace(pump_probe: dict[str, Any]) -> None:
    """The occupations of the density matrix always add up to 1 and are never negative."""
    occupations = pump_probe["rhos_T2"][:, :, [0, 3]]
    np.testing.assert_allclose(occupations.sum(axis=-1), 1, atol=1e-12)
    assert occupations.real.min() > -1e-12


def test_pump_probe_steady_state(pump_probe: dict[str, Any]) -> None:
    """The Liouvillian does not change the exact steady state on resonance."""
    T1, T2 = pump_probe["T1"], pump_probe["T2"]
    for rabi in pump_probe["rabis"]:
        rho_ee = 0.5 * rabi**2 * T1 * T2 / (1 + rabi**2 * T1 * T2)
        rho_ge = -1j * rho_ee / (rabi * T1)  # the absorption balances the relaxation
        steady = np.array([1 - rho_ee, -rho_ge, rho_ge, rho_ee])
        liouvillian = pump_probe["L_0"] + rabi * pump_probe["L_re"]
        np.testing.assert_allclose(liouvillian @ steady, 0, atol=1e-15)


def test_pump_probe_times(pump_probe: dict[str, Any]) -> None:
    """The simulated experiments measure the relaxation and dephasing times of the model."""
    np.testing.assert_allclose(pump_probe["T1_fit"], pump_probe["T1"], rtol=1e-4)
    np.testing.assert_allclose(pump_probe["T2_fit"], pump_probe["T2"], rtol=1e-4)


def test_floquet_graphene_gap(floquet_graphene: dict[str, Any]) -> None:
    """The gap at K agrees with the exact solution of the two-level system for weak light."""
    As, omega = floquet_graphene["As"], floquet_graphene["omega"]
    weak = (As > 0) & (As < 0.35)
    exact = np.sqrt(omega**2 + 3 * As[weak] ** 2) - omega
    assert weak.sum() == 3
    np.testing.assert_allclose(floquet_graphene["gaps"][weak], exact, rtol=0.015)
    np.testing.assert_allclose(floquet_graphene["gaps"][0], 0, atol=1e-12)


def test_floquet_graphene_chern_numbers(floquet_graphene: dict[str, Any]) -> None:
    """Only the gap opened by the light is topological, and the sign follows the direction of the rotation."""
    np.testing.assert_allclose(floquet_graphene["chern_BN"], 0, atol=1e-10)
    np.testing.assert_allclose(floquet_graphene["chern_light"], -1, atol=1e-10)

    def reversed_light(t: float) -> np.ndarray:
        """Calculate the Hamiltonian for the opposite direction of the rotation."""
        hoppings = floquet_graphene["peierls_phases"](-t, floquet_graphene["A0"], floquet_graphene["omega"])
        return floquet_graphene["graphene_hamiltonian"](floquet_graphene["k_grid"], hoppings)

    _, states = floquet_graphene["floquet"](reversed_light, floquet_graphene["omega"])
    chern = floquet_graphene["berry_phases"](states[..., 0]).sum() / (2 * np.pi)
    np.testing.assert_allclose(chern, 1, atol=1e-10)


def test_floquet_graphene_edge_states(floquet_graphene: dict[str, Any]) -> None:
    """The ribbon has states in the gap of the bulk, and they are located at the edges."""
    in_gap = np.abs(floquet_graphene["quasi_ribbon"]) < 0.15
    assert in_gap.any()
    away_from_crossing = np.abs(floquet_graphene["quasi_ribbon"]) > 0.01
    assert np.abs(floquet_graphene["position"][in_gap & away_from_crossing]).min() > 0.8


def test_hhg_norm(hhg: dict[str, Any]) -> None:
    """The norm of the 1D atom is conserved up to the error of the grid."""
    norm = (np.abs(hhg["psi_t"]) ** 2).dot(hhg["ham"].jac)
    np.testing.assert_allclose(norm, 1, atol=1e-6)


def test_hhg_times(hhg: dict[str, Any]) -> None:
    """The first saved states belong to the times in ts_plot."""
    psi = hhg["psi0"]
    for i_t in range(2 * hhg["ndt_save"]):
        psi = hhg["crank_nicolson"](float(hhg["ts"][i_t]), hhg["dt"], psi)
    np.testing.assert_allclose(hhg["ts_plot"][2], hhg["ts"][2 * hhg["ndt_save"]])
    np.testing.assert_allclose(hhg["psi_t"][2], psi, atol=1e-12)


def test_hhg_pade_order(hhg: dict[str, Any]) -> None:
    """The error of magnus_4_pade decreases with the 4th power of the time step."""
    length = 40.0  # from the start of the pulse, since a sudden switch-on of the field would reduce the order

    def propagate(steps: int) -> np.ndarray:
        """Propagate the ground state from the start of the pulse."""
        psi = hhg["psi0"]
        for i_t in range(steps):
            psi = hhg["magnus_4_pade"](i_t * length / steps, length / steps, psi)
        return psi

    reference = propagate(800)
    errors = [np.sqrt((np.abs(propagate(n) - reference) ** 2).dot(hhg["ham"].jac)) for n in (200, 400)]
    np.testing.assert_allclose(np.log2(errors[0] / errors[1]), 4, atol=0.3)


def test_attosecond_ground_state(attosecond: dict[str, Any]) -> None:
    """The imaginary time propagation gives the lowest eigenvalue of the Hamiltonian."""
    xs, ks = attosecond["xs_atom"], attosecond["ks_atom"]
    kinetic = np.fft.ifft(ks[:, None] ** 2 / 2 * np.fft.fft(np.eye(len(xs)), axis=0), axis=0).real
    exact = np.linalg.eigvalsh(kinetic + np.diag(attosecond["vpotential"](xs)))[0]
    np.testing.assert_allclose(-attosecond["Ip"], exact, atol=2e-4)


def test_attosecond_split_step(attosecond: dict[str, Any]) -> None:
    """A free wave packet spreads like the exact solution."""
    xs, ks, t = attosecond["xs_atom"], attosecond["ks_atom"], 5.0
    psi = np.exp(-(xs**2) / 2).astype(np.complex128)
    for _ in range(10):
        psi = attosecond["split_step"](psi, np.ones(len(xs)), np.exp(-0.5j * ks**2 * t / 10))
    exact = np.exp(-(xs**2) / (2 * (1 + 1j * t))) / np.sqrt(1 + 1j * t)
    np.testing.assert_allclose(psi, exact, atol=1e-10)


def test_attosecond_train(attosecond: dict[str, Any]) -> None:
    """The pulses follow each other after half a cycle and are longer than the limit given by the spectrum."""
    train = attosecond["train"]
    peaks, _ = find_peaks(train, height=0.5 * train.max())
    assert len(peaks) == 3
    # the envelope of the laser shifts the pulses slightly
    np.testing.assert_allclose(np.diff(attosecond["ts"][peaks]), attosecond["period"] / 2, rtol=0.1)
    assert 1.3 < attosecond["length_train"] / attosecond["length_shortest"] < 1.8


def test_attosecond_single_pulse(attosecond: dict[str, Any]) -> None:
    """The carrier-envelope phase decides whether there are one or two pulses."""
    n_pulses = [len(find_peaks(pulse, height=0.1 * pulse.max())[0]) for pulse in attosecond["single"]]
    assert n_pulses == [2, 1]


def test_streaking_pulses(streaking: dict[str, Any]) -> None:
    """The pulses have the lengths given by the formula."""
    ts = np.linspace(-20, 20, 40001)
    for beta, length in zip(streaking["betas"], streaking["lengths"], strict=True):
        intensity = np.abs(streaking["attosecond_pulse"](ts, beta)) ** 2
        inside = ts[intensity > intensity.max() / 2]
        np.testing.assert_allclose(np.ptp(inside) * streaking["AS"], length, atol=0.1)


def test_streaking_momentum(streaking: dict[str, Any]) -> None:
    """The mean momentum follows the vector potential of the laser."""
    expected = streaking["p_0"] - streaking["vector_potential"](streaking["delays"])
    for trace in streaking["traces"]:
        mean = trace.dot(streaking["momenta"]) / trace.sum(axis=1)
        np.testing.assert_allclose(mean, expected, atol=0.1)
        assert np.corrcoef(mean, expected)[0, 1] > 0.99


def test_streaking_reconstruction(streaking: dict[str, Any]) -> None:
    """The analysis of the traces gives the length and the chirp of the pulses."""
    np.testing.assert_allclose(streaking["measured_lengths"], streaking["lengths"], rtol=0.03)
    np.testing.assert_allclose(streaking["measured_betas"], streaking["betas"], atol=0.3)


def test_hydrogen_energies(hydrogen: dict[str, Any]) -> None:
    """The energies of the s states are -1 / (2 n^2)."""
    exact = -0.5 / np.arange(1, 11) ** 2
    np.testing.assert_allclose(hydrogen["evals"], exact, rtol=5e-4)


def test_hydrogen_norm(hydrogen: dict[str, Any]) -> None:
    """The norm of the hydrogen atom is conserved during the pulse."""
    np.testing.assert_allclose(hydrogen["Rr_t"].dot(hydrogen["jac"]), 1, atol=1e-10)


def test_hydrogen_ehrenfest(hydrogen: dict[str, Any]) -> None:
    """The dipole moment d follows the Ehrenfest theorem d'' = -<cos(theta) / r^2> - E."""
    field = hydrogen["electric_field"](hydrogen["ts"])[1:-1]
    acceleration = np.diff(hydrogen["dip"].real, 2) / hydrogen["dt"] ** 2
    expected = -hydrogen["acc_dip"].real[1:-1] - field
    np.testing.assert_allclose(acceleration, expected, atol=0.02 * np.abs(field).max())
