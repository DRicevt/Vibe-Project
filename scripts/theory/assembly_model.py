"""Coupled motor-driven beam and flange model. Run this file for a synthetic demo."""
from dataclasses import dataclass

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh, solve_triangular
from scipy.optimize import brentq


@dataclass(frozen=True)
class Member:
    length: float           # m
    mass_per_length: float  # kg/m
    bending_rigidity: float # N m^2
    modes: int = 2


@dataclass(frozen=True)
class Arm:
    member: Member
    tip_mass: float          # kg
    tip_inertia: float = 0.0 # kg m^2
    tip_offset: float = 0.0  # m from flexible end to centroid along the arm


@dataclass(frozen=True)
class Assembly:
    beam: Member
    hub_station: float       # m from shaft
    hub_mass: float          # kg
    hub_inertia: float       # kg m^2
    arms: tuple[Arm, Arm]    # +Y arm, then -Y arm


def trial_functions(member, roots, station):
    """Return cantilever basis values, slopes and curvatures in SI units."""
    beta = roots / member.length
    arg = np.asarray(station)[..., None] * beta
    denominator = np.sinh(roots) + np.sin(roots)
    # Evaluate the hyperbolic terms without subtracting large exponentials.
    growing = (np.sin(roots) - np.cos(roots) - np.exp(-roots)) / denominator
    decaying = 2 - growing
    h_even = (growing * np.exp(arg) + decaying * np.exp(-arg)) / 2
    h_odd = (growing * np.exp(arg) - decaying * np.exp(-arg)) / 2
    ratio = 1 - growing
    c, s = np.cos(arg), np.sin(arg)
    return (h_even - c + ratio * s,
            beta * (h_odd + s + ratio * c),
            beta**2 * (h_even + c - ratio * s))


def _enriched_functions(member, roots, station, start):
    values, slopes, curvatures = trial_functions(member, roots, station)
    station = np.asarray(station)
    t = np.maximum(station - start, 0) / member.length
    active = station >= start
    return (
        np.concatenate((values, np.stack((t**2, t**3), axis=-1)), axis=-1),
        np.concatenate((slopes, np.stack((2*t, 3*t**2), axis=-1) / member.length), axis=-1),
        np.concatenate((curvatures, np.stack((2 * active, 6*t), axis=-1)
                       / member.length**2), axis=-1),
    )



def assemble(assembly):
    """Return M, K, g and member basis data for M q'' + K q = -g theta''."""
    members = (assembly.beam, *(arm.member for arm in assembly.arms))
    for member in members:
        properties = (member.length, member.mass_per_length, member.bending_rigidity)
        if not np.all(np.isfinite(properties)) or min(properties) <= 0:
            raise ValueError("Member length, mass per length and rigidity must be positive and finite.")
        if type(member.modes) is not int or not 1 <= member.modes <= 12:
            raise ValueError("Use one to twelve assumed modes per member.")
    if not 0 < assembly.hub_station < assembly.beam.length:
        raise ValueError("Hub station must be inside the main beam span.")
    attachments = (assembly.hub_mass, assembly.hub_inertia,
                   *(value for arm in assembly.arms
                     for value in (arm.tip_mass, arm.tip_inertia, arm.tip_offset)))
    if not np.all(np.isfinite(attachments)) or min(attachments) < 0:
        raise ValueError("Attachment masses, inertias and offsets must be nonnegative and finite.")

    # Unloaded cantilever functions all have zero curvature and shear at
    # their tip. Retain two simple clamped-root polynomials for an arm whose
    # attached mass applies a tip moment, so Ritz convergence is not limited
    # by the unloaded endpoint conditions. The interior hub similarly
    # introduces force and moment jumps that a smooth beam basis lacks.
    enriched = (assembly.beam.modes >= 4,
                *(arm.member.modes >= 4 and (arm.tip_inertia > 0 or arm.tip_offset > 0)
                  for arm in assembly.arms))
    starts = (assembly.hub_station, 0., 0.)
    bounds = np.cumsum([0, *(member.modes for member in members)])
    blocks = [slice(start, stop) for start, stop in zip(bounds[:-1], bounds[1:])]
    count = bounds[-1]
    roots = np.array([brentq(lambda z: np.cos(z) + 1 / np.cosh(z), center - .5, center + .5)
                      for center in (np.arange(max(member.modes for member in members)) + .5) * np.pi])

    nodes, weights = leggauss(max(32, 4 * len(roots)))
    quadratures = []
    transforms = {}
    for index, member in enumerate(members):
        breaks = (0, starts[index], member.length) if index == 0 and enriched[index] else (0, member.length)
        station = np.concatenate([start + (nodes + 1) * (stop - start) / 2
                                  for start, stop in zip(breaks, breaks[1:])])
        dx = np.concatenate([weights * (stop - start) / 2
                             for start, stop in zip(breaks, breaks[1:])])
        quadratures.append((station, dx))
        if enriched[index]:
            values, _, _ = _enriched_functions(member, roots[:member.modes - 2], station, starts[index])
            # Remove near dependence between the polynomials and the
            # unloaded modes before assembling the generalized eigenproblem.
            weighted = np.sqrt(dx[:, None] / member.length) * values
            _, upper = np.linalg.qr(weighted, mode="reduced")
            transforms[index] = solve_triangular(upper, np.eye(member.modes))

    def basis(member_index, station):
        member = members[member_index]
        rows = np.zeros((3, *np.shape(station), count))
        if enriched[member_index]:
            values = _enriched_functions(member, roots[:member.modes - 2], station, starts[member_index])
            rows[..., blocks[member_index]] = np.asarray(values) @ transforms[member_index]
        else:
            rows[..., blocks[member_index]] = trial_functions(member, roots[:member.modes], station)
        return rows

    hub, hub_slope, _ = basis(0, assembly.hub_station)
    hub_translation = np.r_[hub, assembly.hub_station]
    hub_rotation = np.r_[hub_slope, 1]
    carried_mass = assembly.hub_mass + sum(
        arm.tip_mass + arm.member.mass_per_length * arm.member.length for arm in assembly.arms
    )
    full_mass = (carried_mass * np.outer(hub_translation, hub_translation)
                 + assembly.hub_inertia * np.outer(hub_rotation, hub_rotation))
    stiffness = np.zeros((count, count))

    for index, (member, (station, dx)) in enumerate(zip(members, quadratures)):
        shape, _, curvature = basis(index, station)
        # Arm transverse motion includes the inherited hub rotation.
        if index:
            shape += station[:, None] * hub_slope
        velocity = np.column_stack((shape, station))
        full_mass += member.mass_per_length * (velocity.T @ (dx[:, None] * velocity))
        stiffness += member.bending_rigidity * (curvature.T @ (dx[:, None] * curvature))

    for index, arm in enumerate(assembly.arms, 1):
        length = arm.member.length
        tip, tip_slope, _ = basis(index, length)
        rotation = np.r_[tip_slope + hub_slope, 1]
        translation = np.r_[tip + length * hub_slope, length] + arm.tip_offset * rotation
        full_mass += arm.tip_mass * np.outer(translation, translation)
        full_mass += arm.tip_inertia * np.outer(rotation, rotation)

    return full_mass[:-1, :-1], stiffness, full_mass[:-1, -1], basis


def natural_modes(mass, stiffness):
    """Return angular frequencies and M-normalized generalized eigenvectors."""
    squared, vectors = eigh(stiffness, mass)
    if not np.all(np.isfinite(squared) & (squared > 0)):
        raise ValueError("Expected positive, finite squared natural frequencies.")
    return np.sqrt(squared), vectors


def harmonic_motion(frequencies_hz, omega_n, vectors, coupling):
    """Return signed elastic coordinate amplitudes per radian of shaft angle."""
    omega = 2 * np.pi * np.asarray(frequencies_hz)
    denominator = omega_n**2 - omega[..., None]**2
    near_pole = np.isclose(omega[..., None], omega_n, rtol=1e-12, atol=0)
    participation = vectors.T @ coupling
    tolerance = 64 * np.finfo(float).eps * np.max(np.abs(participation))
    excited = np.abs(participation) > tolerance
    denominator = np.where(near_pole & excited, np.nan, denominator)
    denominator = np.where(excited, denominator, 1.0)
    modal = omega[..., None]**2 * np.where(excited, participation, 0.0) / denominator
    return modal @ vectors.T


def member_displacement(assembly, basis, coordinate, index, station, shaft_angle=0):
    """Return global X and Y displacement for one member and one coordinate vector."""
    station = np.asarray(station)
    shape, _, _ = basis(index, station)
    if index == 0:
        y = shape @ coordinate + station * shaft_angle
        return np.zeros_like(y), y
    hub, hub_slope, _ = basis(0, assembly.hub_station)
    direction = -1 if index == 1 else 1
    y = hub @ coordinate + assembly.hub_station * shaft_angle
    x = direction * (shape @ coordinate + station * (hub_slope @ coordinate + shaft_angle))
    return x, np.broadcast_to(y, np.shape(x))


def demo():
    """Generate plots using synthetic properties solely to exercise the model."""
    import argparse
    from pathlib import Path

    import matplotlib.pyplot as plt

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("assembly-demo.png"))
    parser.add_argument("--show", action="store_true", help="Also open the figure in a window.")
    args = parser.parse_args()

    # Synthetic inputs. The actual beam is 304 stainless steel, and the arms
    # and mounts are 3D-printed ASA. Enter effective properties for the real sweep.
    assembly = Assembly(
        beam=Member(length=0.60, mass_per_length=0.50, bending_rigidity=18.0),
        hub_station=0.32, hub_mass=0.060, hub_inertia=0.00003,
        arms=(Arm(Member(0.22, 0.22, 2.0), 0.032),
              Arm(Member(0.22, 0.22, 2.0), 0.032)),
    )
    mass, stiffness, coupling, basis = assemble(assembly)
    omega_n, vectors = natural_modes(mass, stiffness)
    natural_hz = omega_n / (2 * np.pi)
    np.testing.assert_allclose(vectors.T @ mass @ vectors, np.eye(len(omega_n)), atol=1e-10)
    np.testing.assert_allclose((vectors.T @ stiffness @ vectors) / omega_n**2,
                               np.eye(len(omega_n)), atol=1e-10)
    check_hz = 0.6 * natural_hz[0]
    check_omega = 2 * np.pi * check_hz
    direct = np.linalg.solve(stiffness - check_omega**2 * mass, check_omega**2 * coupling)
    np.testing.assert_allclose(harmonic_motion(check_hz, omega_n, vectors, coupling), direct,
                               rtol=1e-10, atol=1e-12)
    print("Synthetic demonstration. Frequencies are not hardware predictions.")
    print("Mode       Frequency (Hz)     Drive projection (signed)")
    for index, (frequency, drive) in enumerate(zip(natural_hz, vectors.T @ coupling), 1):
        print(f"{index:>4} {frequency:>20.4f} {drive:>28.5e}")
    print("Modal identities and direct harmonic solve agree.")

    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    spans = (assembly.beam.length, *(arm.member.length for arm in assembly.arms))
    stations = [np.linspace(0, span, 150) for span in spans]
    reference_x = [stations[0], *(np.full_like(s, assembly.hub_station) for s in stations[1:])]
    reference_y = [np.zeros_like(stations[0]), stations[1], -stations[2]]
    for mode, ax in enumerate(axes.flat[:3]):
        coordinate = vectors[:, mode]
        displacements = [member_displacement(assembly, basis, coordinate, i, s)
                         for i, s in enumerate(stations)]
        max_motion = max(np.max(np.hypot(dx, dy)) for dx, dy in displacements)
        scale = 0.12 * assembly.beam.length / max_motion
        for i, (dx, dy) in enumerate(displacements):
            x, y = reference_x[i], reference_y[i]
            ax.plot(x, y, "--", color="0.65")
            ax.plot(x + scale * dx, y + scale * dy, color=f"C{i}",
                    label=("Main beam", "Arm +Y", "Arm -Y")[i])
        ax.set(title=f"Mode {mode + 1} | {natural_hz[mode]:.2f} Hz",
               xlabel="X (m)", ylabel="Y (m)", aspect="equal")
    axes[0, 0].legend(fontsize="small")

    upper_hz = 1.15 * natural_hz[2]
    poles = natural_hz[natural_hz <= upper_hz]
    frequencies = np.unique(np.r_[np.linspace(0, upper_hz, 1800), poles])
    response = harmonic_motion(frequencies, omega_n, vectors, coupling)
    ax = axes[1, 1]
    for i, span in enumerate(spans):
        motion = np.array([member_displacement(assembly, basis, q, i, span, shaft_angle=1)
                           for q in response])
        label = ("Main tip, Y", "+Y arm tip, X", "-Y arm tip, X")[i]
        ax.plot(frequencies, np.abs(motion[:, 1 if i == 0 else 0]), label=label)
    for pole in poles:
        ax.axvline(pole, color="0.75", linestyle="--", linewidth=0.8)
    ax.set(title="Undamped tip displacement response", xlabel="Excitation frequency (Hz)",
           ylabel="Displacement / shaft angle (m/rad)", yscale="log")
    ax.legend(fontsize="small")
    fig.suptitle("Synthetic assembly demonstration | Mode displacements exaggerated")
    for ax in axes.flat:
        ax.grid(alpha=0.2)
    fig.savefig(args.output, dpi=150)
    if args.show:
        plt.show()
    plt.close(fig)


if __name__ == "__main__":
    demo()
