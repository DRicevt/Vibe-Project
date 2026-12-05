"""Assumed-modes beam energy integrals and modal solution."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from scipy.optimize import brentq


def cantilever_roots(order):
    if order not in (1, 2, 3):
        raise ValueError("Use one to three assumed modes.")
    # Notes, p. 93: refine the first three listed root neighborhoods.
    return np.array([
        brentq(lambda z: 1 + np.cos(z) * np.cosh(z), left, right)
        for left, right in ((1, 2), (4, 5), (7, 8))[:order]
    ])


def basis(x_over_l, roots, derivative=0):
    """Evaluate trial functions or their derivatives with respect to x/L."""
    argument = np.asarray(x_over_l)[..., None] * roots
    ratio = (np.cosh(roots) + np.cos(roots)) / (np.sinh(roots) + np.sin(roots))
    c, s = np.cos(argument), np.sin(argument)
    ch, sh = np.cosh(argument), np.sinh(argument)
    return (
        ch - c - ratio * (sh - s),
        roots * (sh + s - ratio * (ch - c)),
        roots**2 * (ch + c - ratio * (sh + s)),
        roots**3 * (sh - s - ratio * (ch + c)),
    )[derivative]


def integrate_matrices(roots, specimen, points):
    nodes, weights = leggauss(points)
    xi = (nodes + 1) / 2
    phi = basis(xi, roots)
    curvature = basis(xi, roots, 2) / specimen.length_m**2
    dx_weights = weights * specimen.length_m / 2
    mass = phi.T @ ((dx_weights * specimen.mass_per_length)[:, None] * phi)
    stiffness = curvature.T @ ((dx_weights * specimen.bending_rigidity)[:, None] * curvature)
    return mass, stiffness


def solve_modes(specimen, order):
    roots = cantilever_roots(order)
    boundary = np.stack([basis(0, roots), basis(0, roots, 1),
                         basis(1, roots, 2), basis(1, roots, 3)])
    np.testing.assert_allclose(boundary / roots**np.arange(4)[:, None], 0, atol=1e-10)
    mass, stiffness = integrate_matrices(roots, specimen, 32)
    for matrix, refined in zip((mass, stiffness), integrate_matrices(roots, specimen, 64)):
        if matrix.shape != (order, order) or not np.isfinite(matrix).all():
            raise ArithmeticError("Invalid energy matrix.")
        scale = np.max(np.abs(matrix))
        if scale == 0:
            raise ArithmeticError("Energy matrix underflowed to zero.")
        np.testing.assert_allclose(matrix / scale, matrix.T / scale, atol=1e-12)
        np.testing.assert_allclose(matrix / scale, refined / scale, atol=1e-11)
    eigenvalues, vectors = eigh(stiffness, mass)
    if not np.all(np.isfinite(eigenvalues) & (eigenvalues > 0)):
        raise ArithmeticError("Expected positive, finite squared natural frequencies.")
    exact = roots**4 * specimen.bending_rigidity / (specimen.mass_per_length * specimen.length_m**4)
    np.testing.assert_allclose(eigenvalues / exact, 1, atol=1e-9, rtol=0)
    np.testing.assert_allclose(vectors.T @ mass @ vectors, np.eye(order), atol=1e-10)
    modal_stiffness = vectors.T @ stiffness @ vectors
    np.testing.assert_allclose(modal_stiffness / eigenvalues, np.eye(order), atol=1e-9)
    # Pick the arbitrary sign so each plotted mode is positive at the tip.
    vectors *= np.sign(basis(1, roots) @ vectors)
    return roots, mass, stiffness, np.sqrt(eigenvalues), vectors


def harmonic_receptance(frequencies_hz, force_shape, sensor_shapes, omega_n, vectors):
    """Signed displacement per force for the undamped harmonic particular solution."""
    omega = 2 * np.pi * frequencies_hz
    denominator = omega_n**2 - omega[:, None]**2
    poles = np.isclose(omega[:, None], omega_n, rtol=1e-12, atol=0)
    denominator[poles] = np.nan
    modal_force_per_newton = vectors.T @ force_shape
    return (modal_force_per_newton / denominator) @ (sensor_shapes @ vectors).T
