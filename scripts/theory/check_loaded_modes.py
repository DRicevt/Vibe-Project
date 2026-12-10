"""Check the Case B frequencies from the exact beam boundary equations."""

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from .sweep_mode_shapes import ORDER, TEST_POINTS, solve


def propagate(member, distance, omega):
    """Map [deflection, slope, EI w'', EI w'''] along a uniform beam."""
    return expm(distance * np.array([
        [0., 1., 0., 0.],
        [0., 0., 1. / member.bending_rigidity, 0.],
        [0., 0., 0., 1.],
        [member.mass_per_length * omega**2, 0., 0., 0.],
    ]))


def tip_residual(arm, state, omega):
    deflection, slope, moment, shear = state
    centroid = deflection + arm.tip_offset * slope
    inertia_force = omega**2 * arm.tip_mass * centroid
    return np.stack((
        moment - arm.tip_offset * inertia_force - omega**2 * arm.tip_inertia * slope,
        shear + inertia_force,
    ))


def characteristic(assembly, frequency, parity):
    """Boundary determinant for opposite or equal local motion of identical arms."""
    if assembly.arms[0] != assembly.arms[1]:
        raise ValueError("The symmetry reduction requires identical arms.")
    arm = assembly.arms[0]
    omega = 2 * np.pi * frequency
    arm_map = propagate(arm.member, arm.member.length, omega)
    reactions = np.eye(4)[:, 2:]
    if parity == "opposite":
        # The beam is still because the arms cancel each other's hub moment.
        return np.linalg.det(tip_residual(arm, arm_map @ reactions, omega))
    if parity != "equal":
        raise ValueError("Expected equal or opposite local arm motion.")

    # Columns are the independent root moments and shears of the beam and
    # one arm. The two equal local arm motions exert the same hub moment.
    unknowns = np.eye(4)
    beam_root = reactions @ unknowns[:2]
    arm_root = reactions @ unknowns[2:]
    hub = propagate(assembly.beam, assembly.hub_station, omega) @ beam_root
    arm_root[1] = hub[1]
    arm_tip = arm_map @ arm_root

    carried_mass = assembly.hub_mass + 2 * (
        arm.tip_mass + arm.member.mass_per_length * arm.member.length
    )
    after_hub = hub.copy()
    after_hub[2] -= 2 * arm_root[2] + omega**2 * assembly.hub_inertia * hub[1]
    after_hub[3] += omega**2 * carried_mass * hub[0]
    beam_tip = propagate(assembly.beam, assembly.beam.length - assembly.hub_station, omega) @ after_hub
    return np.linalg.det(np.vstack((beam_tip[2:], tip_residual(arm, arm_tip, omega))))


def case_b_exact_frequencies(assembly):
    brackets = [
        ("equal", 3., 5.),
        ("opposite", 3., 5.),
        ("equal", 39., 40.),
        ("opposite", 77., 80.),
        ("equal", 77., 80.),
    ]
    return np.asarray([
        brentq(lambda frequency: characteristic(assembly, frequency, parity), lo, hi)
        for parity, lo, hi in brackets
    ])


if __name__ == "__main__":
    assembly, _, ritz, _, drive = solve(*TEST_POINTS["B"], ORDER)
    exact = case_b_exact_frequencies(assembly)
    print("Mode   Exact (Hz)   Ritz (Hz)   Difference (Hz)   Relative shaft projection")
    for mode, (reference, computed, projection) in enumerate(zip(exact, ritz, drive), 1):
        print(f"{mode:>4} {reference:>12.6f} {computed:>11.6f} "
              f"{computed - reference:>17.6f} {projection:>26.6g}")
