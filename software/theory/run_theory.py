"""Export predicted natural frequencies, mode shapes and optional harmonic response."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .parameters import read_specimen
from .theoretical_model import basis, cantilever_roots, harmonic_receptance, solve_modes


def save_plot(fig, ax, path):
    ax.grid(alpha=0.25)
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)


def write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def plot_modes(path, x, shapes, xlabel, title):
    fig, ax = plt.subplots()
    for mode, shape in enumerate(shapes.T, 1):
        ax.plot(x, shape / np.max(np.abs(shape)), label=f"Mode {mode}")
    ax.set(title=title, xlabel=xlabel, ylabel="Relative displacement (dimensionless)")
    ax.legend()
    save_plot(fig, ax, path)


def export_reference(output, order):
    roots = cantilever_roots(order)
    x_over_l = np.linspace(0, 1, 401)
    shapes = basis(x_over_l, roots)
    shapes *= np.sign(shapes[-1])
    plot_modes(output / "reference_mode_shapes.png", x_over_l, shapes, "Station x/L",
               "Uniform cantilever reference mode shapes")


def export_response(output, specimen, roots, omega_n, vectors):
    response = specimen.response
    frequencies = np.linspace(response.start_hz, response.stop_hz, response.points)
    natural_hz = omega_n / (2 * np.pi)
    poles = natural_hz[(natural_hz >= frequencies[0]) & (natural_hz <= frequencies[-1])]
    frequencies = np.unique(np.r_[frequencies, poles])
    transfer = harmonic_receptance(
        frequencies, basis(response.force_x_m / specimen.length_m, roots),
        basis(np.array(response.sensor_x_m) / specimen.length_m, roots), omega_n, vectors,
    )
    fig, ax = plt.subplots()
    rows = []
    for station, signed in zip(response.sensor_x_m, transfer.T):
        amplitude = np.abs(signed)
        phase = np.where(np.isnan(signed) | (signed == 0), np.nan,
                         np.where(signed < 0, 180.0, 0.0))
        displacement = amplitude * response.force_amplitude_n if response.force_amplitude_n else None
        ax.plot(frequencies, amplitude if displacement is None else displacement,
                label=f"x = {station:g} m")
        for i, frequency in enumerate(frequencies):
            rows.append((frequency, station, signed[i], amplitude[i], phase[i],
                         "" if displacement is None else displacement[i]))
    write_csv(output / "frequency_response.csv",
              ["frequency_hz", "sensor_x_m", "signed_m_per_n", "amplitude_m_per_n",
               "phase_lag_deg", "displacement_amplitude_m"], rows)
    ax.set(title=f"Predicted harmonic response, force at x = {response.force_x_m:g} m",
           xlabel="Excitation frequency (Hz)",
           ylabel="Receptance magnitude (m/N)" if response.force_amplitude_n is None
           else "Displacement amplitude (m)")
    ax.legend()
    save_plot(fig, ax, output / "frequency_response.png")


def export_model(output, specimen, order):
    comparison = []
    for retained in range(1, order + 1):
        roots, mass, stiffness, omega_n, vectors = solve_modes(specimen, retained)
        comparison.extend((retained, i, omega, omega / (2 * np.pi))
                          for i, omega in enumerate(omega_n, 1))
    write_csv(output / "natural_frequencies.csv",
              ["retained_modes", "mode", "omega_rad_s", "frequency_hz"], comparison)
    np.savetxt(output / "mass_kg.csv", mass, delimiter=",")
    np.savetxt(output / "stiffness_n_per_m.csv", stiffness, delimiter=",")
    x = np.linspace(0, specimen.length_m, 401)
    shapes = basis(x / specimen.length_m, roots) @ vectors
    write_csv(output / "mode_shapes.csv",
              ["x_m", *(f"mode_{i}_per_sqrt_kg" for i in range(1, order + 1))],
              np.column_stack((x, shapes)))
    plot_modes(output / "mode_shapes.png", x, shapes, "Station x (m)", "Predicted bending modes")
    fig, ax = plt.subplots()
    indices = np.arange(1, order + 1)
    ax.bar(indices, omega_n / (2 * np.pi))
    ax.set(xticks=indices, title="Predicted natural frequencies",
           xlabel="Mode number", ylabel="Natural frequency (Hz)")
    save_plot(fig, ax, output / "natural_frequencies.png")
    if specimen.response is not None:
        export_response(output, specimen, roots, omega_n, vectors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--config", type=Path)
    source.add_argument("--reference", action="store_true", help="Plot geometry-independent shapes.")
    parser.add_argument("--order", type=int, choices=range(1, 4), default=3)
    parser.add_argument("--output", type=Path, default=Path("theory-output"))
    args = parser.parse_args()
    try:
        specimen = None if args.reference else read_specimen(args.config)
        # A new directory keeps outputs from different configurations from mixing.
        args.output.mkdir(parents=True, exist_ok=False)
        if args.reference:
            export_reference(args.output, args.order)
        else:
            export_model(args.output, specimen, args.order)
    except (OSError, ValueError, ArithmeticError, AssertionError) as error:
        parser.exit(1, f"Theory run failed: {error}\n")


if __name__ == "__main__":
    main()
