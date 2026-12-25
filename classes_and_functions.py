"""Shared functions and classes for the numerical simulations in the notebooks."""
from collections.abc import Callable

import numpy as np
import scipy.sparse as ssp
from scipy.special import factorial

def envelope(t: float, Tend: float) -> float:
    """Calculate the sin^2 envelope function of the pulse.

    Can be done with np.piecewise as well.

    Args:
        t: Time.
        Tend: Time at which the pulse ends, has to be positive.

    Returns:
        Value of the envelope function f(t), which is 0 outside of the pulse.
    """
    assert(Tend > 0)
    if 0 <= t <= Tend: return np.sin(np.pi * t / Tend)**2
    else: return 0.0
venvelope = np.vectorize(envelope) # vectorize this function so it accepts numpy arrays

def potential(x: float, V_0: float = 1.82, alpha: float = 0.44, beta: float = 1.0) -> float:
    """Calculate a soft-core potential.

    The Coulomb potential 1 / x doesn't work in 1D. Therefore, one has to adapt.

    Args:
        x: Position.
        V_0: Depth of the potential at x = 0.
        alpha: Softening parameter.
        beta: Scaling factor of the position.

    Returns:
        Value of the potential at x.
    """
    return -alpha * V_0 / np.sqrt((beta * x)**2 + alpha**2)
vpotential = np.vectorize(potential) # vectorize this function so it accepts numpy arrays

def coefficients_equi(derivative: int, order: int = 2) -> np.ndarray:
    """Calculate the finite difference coefficients for a uniform grid with spacing 1.

    Args:
        derivative: Order of the derivative.
        order: Order of the finite difference method, 2 * order + 1 is the number of points used.

    Returns:
        Coefficients of the 2 * order + 1 points.
    """
    mat = np.full((2 * order + 1, 2 * order + 1), 1, dtype = np.float64)
    vec = np.zeros((2 * order + 1,), dtype = np.float64)
    dummy_list = np.arange(-order, order + 1, 1)
    for i in range(1, 2 * order + 1):
        mat[i] = dummy_list**i
    vec[derivative] = factorial(derivative)
    return np.linalg.solve(mat, vec)

def coeffs_from_difference_map(dxs: np.ndarray, size: int, order: int) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the coefficients for the first and second derivative from a difference array.

    Args:
        dxs: Differences between neighboring grid points including the points
            outside of the boundaries, has the length size - 1 + 2 * order.
        size: Number of grid points.
        order: Order of the finite difference method, 2 * order + 1 is the number of points used.

    Returns:
        Coefficients of the first and of the second derivative,
        each of shape (size, 2 * order + 1).
    """
    first_deriv_coefficients = np.empty((size, 2 * order + 1), dtype = np.float64)
    second_deriv_coefficients = np.empty((size, 2 * order + 1), dtype = np.float64)

    workspace = np.empty((2 * order + 1, 2 * order + 1), dtype = np.float64)
    workspace[0] = 1.0

    rhs_first_deriv     = np.zeros((2 * order + 1,), dtype = np.float64)
    rhs_first_deriv[1]  = 1.0
    rhs_second_deriv    = np.zeros((2 * order + 1,), dtype = np.float64)
    rhs_second_deriv[2] = 1.0
    for i_x in range(size):
        dx_pts = np.concatenate((-np.flip(np.cumsum(np.flip(dxs[i_x: i_x + order]))), [0], np.cumsum(dxs[i_x + order: i_x + 2 * order])))
        for i in range(1, 2 * order + 1): workspace[i] = np.power(dx_pts, i) / factorial(i)
        first_deriv_coefficients[i_x] = np.linalg.solve(workspace, rhs_first_deriv)
        second_deriv_coefficients[i_x] = np.linalg.solve(workspace, rhs_second_deriv)
    return first_deriv_coefficients, second_deriv_coefficients

def calculate_FDM_coefficients_DBC(xs: np.ndarray, order: int = 2, return_dx: bool = False) -> tuple[np.ndarray, ...]:
    """Calculate the finite difference coefficients on a nonuniform grid for Dirichlet boundary conditions.

    Args:
        xs: Sorted grid points.
        order: Order of the finite difference method, 2 * order + 1 is the number of points used.
        return_dx: Whether to return the grid differences as well.

    Returns:
        Coefficients of the first and of the second derivative, each of
        shape (size, 2 * order + 1). If return_dx is True, they are followed by the differences
        between the grid points including the points outside of the boundaries.
    """
    assert(hasattr(xs, '__len__'))
    assert(isinstance(return_dx, bool))
    size = len(xs)
    dxs  = np.diff(xs)
    dx_outer_left  = np.flip(dxs[:order])
    dx_outer_right = np.flip(dxs[-order:])
    total_dxs = np.concatenate((dx_outer_left, dxs, dx_outer_right))

    first_deriv_coefficients, second_deriv_coefficients = coeffs_from_difference_map(total_dxs, size, order)
    
    if return_dx:
        return first_deriv_coefficients, second_deriv_coefficients, total_dxs
    return first_deriv_coefficients, second_deriv_coefficients

def calculate_FDM_coefficients_radial(rs: np.ndarray, return_dx: bool = False) -> tuple[np.ndarray, ...]:
    """Calculate the finite difference coefficients on a nonuniform radial grid.

    The method is of first order, which results in tridiagonal matrices.

    Args:
        rs: Sorted radial grid points.
        return_dx: Whether to return the grid differences as well.

    Returns:
        Coefficients of the first and of the second derivative, each of
        shape (size, 3). If return_dx is True, they are followed by the differences between the
        grid points including the points outside of the boundaries.
    """
    assert(hasattr(rs, '__len__'))
    assert(isinstance(return_dx, bool))
    size = len(rs)
    order = 1
    drs = np.diff(rs)
    total_drs = np.concatenate(([2 * rs[0]], drs, [drs[-1]]))
    
    first_deriv_coefficients, second_deriv_coefficients = coeffs_from_difference_map(total_drs, size, order)
    
    if return_dx:
        return first_deriv_coefficients, second_deriv_coefficients, total_drs
    return first_deriv_coefficients, second_deriv_coefficients

def build_jacobi_det_grid(dxs: np.ndarray, size: int, order: int = 2) -> np.ndarray:
    """Calculate the Jacobi determinant of the grid for the integration.

    Args:
        dxs: Differences between neighboring grid points including the points
            outside of the boundaries, has the length size - 1 + 2 * order.
        size: Number of grid points.
        order: Order of the finite difference method, 2 * order + 1 is the number of points used.

    Returns:
        Jacobi determinant at each grid point.
    """
    xs_shifted = np.cumsum(np.concatenate(([0], dxs)))
    offsets = range(2 * order + 1)
    jac = ssp.diags(coefficients_equi(1, order = order), offsets = offsets, shape = (size, size + 2 * order), dtype = np.float64).dot(xs_shifted)
    return jac

def vector_to_sparse_mat(vec: np.ndarray) -> ssp.dia_matrix:
    """Build a sparse diagonal matrix from a vector.

    Args:
        vec: Diagonal elements.

    Returns:
        Diagonal matrix.
    """
    return ssp.diags(vec)

def build_derivative_matrices(coeffs_table: np.ndarray, size: int, order: int, neumann: bool = False) -> ssp.csr_matrix:
    """Build the sparse matrix of a derivative from its finite difference coefficients.

    Args:
        coeffs_table: Coefficients of shape (size, 2 * order + 1). The first row is
            changed in place if neumann is True.
        size: Number of grid points.
        order: Order of the finite difference method, 2 * order + 1 is the number of points used.
        neumann: Whether to use a Neumann instead of a Dirichlet boundary condition at the
            first grid point, only possible for order = 1.

    Returns:
        Matrix of the derivative of shape (size, size).
    """
    offsets = range(-order, order + 1)
    if neumann:
        assert(order == 1)
        coeffs_table[0, 1] += coeffs_table[0, 0]
    return ssp.diags([coeffs_table[max(order - i, 0):, i] for i in range(2 * order + 1)], offsets = offsets, shape = (size, size), dtype = np.float64).tocsr()


class Hamiltonian:
    """Hamiltonian of a particle in a 1D potential, which can be coupled to a laser pulse.

    Attributes:
        xs: Grid points.
        size: Number of grid points.
        pot_func: Function for the potential energy.
        jac: Jacobi determinant of the grid for the integration.
        momentum: Momentum operator.
        kin_energy: Kinetic energy.
        H_0: Static Hamiltonian.
        Tend: Time at which the pulse ends.
        omega: Angular frequency of the pulse, None without a pulse.
    """
    Tend: float = 1.0
    omega: float | None = None
    def __init__(self, xs: np.ndarray, pot_func: Callable = vpotential, order: int = 2) -> None:
        """Build the static Hamiltonian on a grid.

        Args:
            xs: Sorted grid points.
            pot_func: Function for the potential energy, which accepts an array of positions.
            order: Order of the finite difference method, 2 * order + 1 is the number of points used.
        """
        # check if xs has the len attribute and can thus be transformed to an array (doesn't work with dictionaries)
        assert(hasattr(xs, '__len__'))
        self.xs = np.array(xs)
        # Check if xs is 1D
        assert(self.xs.ndim == 1)
        # Check if xs is sorted
        assert(np.all(self.xs[:-1] <= self.xs[1:]))
        self.size = len(self.xs)

        self.pot_func = pot_func
        coefficients1, coefficients2, dxs = calculate_FDM_coefficients_DBC(self.xs, order = order, return_dx = True)
        self.jac = build_jacobi_det_grid(dxs, self.size, order = order)

        self._build_static_parts([coefficients1, coefficients2], order = order)

    def _build_static_parts(self, FDM_coefficients: list[np.ndarray], order: int = 2) -> None:
        """Build the momentum operator, the kinetic energy and the static Hamiltonian.

        Args:
            FDM_coefficients: Coefficients of the first and of the second derivative.
            order: Order of the finite difference method, 2 * order + 1 is the number of points used.
        """
        first_deriv = FDM_coefficients[0]
        second_deriv = FDM_coefficients[1]
        offsets = range(-order, order + 1)
        self.momentum = -1.j * ssp.diags([first_deriv[max(order - i, 0):, i] for i in range(2 * order + 1)], offsets = offsets, shape = (self.size, self.size), dtype = np.complex128).tocsr()
        self.kin_energy = -0.5 * ssp.diags([second_deriv[max(order - i, 0):, i] for i in range(2 * order + 1)], offsets = offsets, shape = (self.size, self.size), dtype = np.float64).tocsr()
        pot_energy = ssp.diags(self.pot_func(self.xs), dtype = np.float64)
        self.H_0 = (self.kin_energy + pot_energy).tocsr()
        return

    def set_pulse_length(self, Tend: float) -> None:
        """Set the pulse length of the system.

        Args:
            Tend: Time at which the pulse ends.
        """
        self.Tend = Tend
        return

    def minimal_coupling_phi(self, E_0: float, omega: float, envelope_func: Callable = venvelope) -> None:
        """Couple an external electric field with a time envelope function to the static Hamiltonian.

        Args:
            E_0: Amplitude of the electric field.
            omega: Angular frequency of the pulse.
            envelope_func: Function for the envelope of the pulse, which accepts the time and
                the end of the pulse.
        """
        self.minimal_coup_phi = ssp.diags(self.xs * E_0, dtype = np.float64).tocsr()
        self.omega = omega
        self.envelope_func = envelope_func
        return
    
    def build_at_time(self, t: float) -> ssp.csr_matrix:
        """Build the Hamiltonian at a certain time.

        Args:
            t: Time.

        Returns:
            Hamiltonian at time t.
        """
        if self.omega is not None:
            H = self.H_0 + self.minimal_coup_phi * np.cos(self.omega * t) * self.envelope_func(t, self.Tend)
        else:
            H = self.H_0
        return H

