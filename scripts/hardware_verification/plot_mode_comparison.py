"""Compare the five predicted assembly modes against one phase-stepped run."""

import argparse
import csv
import json
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import numpy as np

from . import plot_mode_shape
from .verify import run_geometry, write_csv
from ..theory.sweep_mode_shapes import (
    DRAW_AMPLITUDE_MM, ORDER, geometry, shape_display_scale, solve,
)

SWEEP_CAPTION = f"Display scale: theory and measured response each normalized to {DRAW_AMPLITUDE_MM:g} mm peak"


def select_visit(rows, band):
    eligible = [
        row for row in rows
        if band[0] <= float(row["hz"]) <= band[1]
        and int(row["stations"]) >= 120
        and float(row["shaft_fit_rms_deg"]) < .5 * float(row["shaft_deg_peak"])
        and np.isfinite(float(row["mac"]))
    ]
    if not eligible:
        return None
    return max(eligible, key=lambda row: float(row["mac"]))


def draw(ax, mode, predicted, shape, selected, rows, sweep_view):
    projected = []
    measured = []
    measured_peaks = []
    for member, (x, y, dx, dy) in enumerate(shape):
        subset = [row for row in rows if int(row["member"]) == member]
        station = np.array([float(row["station_mm"]) for row in subset])
        motion = np.array([float(row["measured_normal_mm"]) for row in subset])
        expected = np.array([float(row["scaled_theory_normal_mm"]) for row in subset])
        model = np.interp(station, x if member == 0 else abs(y), dy if member == 0 else dx)
        good = np.isfinite(motion) & np.isfinite(expected)
        projected.append(np.column_stack((model[good], expected[good])))
        measured.append((station, motion))
        quadrature = np.array([float(row["measured_quadrature_mm"]) for row in subset])
        measured_peaks.extend(np.hypot(motion, quadrature)[good])
    measured_scale = 1
    scale = 0
    if sweep_view:
        scale = shape_display_scale(shape)
        peak = max(measured_peaks, default=0)
        if peak > 0:
            measured_scale = np.sign(scale) * DRAW_AMPLITUDE_MM / peak
    elif selected:
        points = np.concatenate(projected)
        scale = np.vdot(points[:, 0], points[:, 1]) / np.vdot(points[:, 0], points[:, 0])

    def view(x, y):
        return (-y, x) if sweep_view else (x, y)

    for member, ((x, y, dx, dy), (station, motion)) in enumerate(zip(shape, measured)):
        ax.plot(*view(x, y), color="#a3adb6", lw=1, ls="--", label="Rest" if member == 0 else None)
        if selected or sweep_view:
            ax.plot(*view(x + scale * dx, y + scale * dy), color="#106c87", lw=1.7,
                    label="Theory" if member == 0 else None)
        if selected:
            motion = measured_scale * motion
            mx = station if member == 0 else x[0] + motion
            my = motion if member == 0 else (1 if member == 1 else -1) * station
            ax.scatter(*view(mx[::3], my[::3]), color="#bd5528", s=12, zorder=3,
                       label="Measured motion" if member == 0 else None)
    title = f"Mode {mode} · Model {predicted:.3f} Hz"
    if selected:
        match = float(selected["mac"])
        title += f"\nDrive {float(selected['hz']):.3f} Hz · MAC {match:.3f}"
        if match < .5:
            title += "\nWeak match"
        elif match < .8:
            title += "\nPartial match"
    else:
        title += "\nNo usable visit"
    ax.set(title=title, aspect="equal")
    if sweep_view:
        ax.set(xlim=(-130, 130), ylim=(-12, 314), xticks=[], yticks=[])
        ax.plot(0, 0, "s", color="#384855", ms=4)
    else:
        ax.set(xlabel="X from shaft (mm)", xlim=(-10, 308), ylim=(-115, 115))
        ax.grid(alpha=.16)


def draw_displacement(axes, mode, predicted, selected, rows):
    for member, (ax, title) in enumerate(zip(axes, ("Main beam", "+Y flange", "−Y flange"))):
        subset = [row for row in rows if int(row["member"]) == member]
        ax.axhline(0, color="#9ca3af", lw=.75, ls="--")
        if subset:
            keys = ("station_mm", "measured_normal_mm", "measured_quadrature_mm", "scaled_theory_normal_mm")
            station, measured, quadrature, theory = np.array([
                [float(row[key]) for key in keys] for row in subset
            ]).T
            segments = np.split(np.arange(len(station)), np.flatnonzero(np.diff(station) > 12) + 1)
            for indices in segments:
                ax.plot(station[indices], theory[indices], lw=1.75, color="#106c87",
                        label="Theory, fitted amplitude" if indices[0] == 0 else None, zorder=3)
            ax.scatter(station, measured, s=11, color="#bd5528", label="Measured, phase-aligned", zorder=4)
            ax.scatter(station, quadrature, s=12, marker="x", color="#75818d", alpha=.64,
                       label="Measured, 90° out of phase", zorder=2)
        ax.grid(alpha=.17)
        if mode == 1 and member != 1:
            ax.set_title(title, fontsize=11, weight="bold")
        if member == 0:
            ax.set_ylabel(f"Mode {mode}\nDisplacement (mm)", fontsize=9)
        if member == 1:
            drive = (f"Drive {float(selected['hz']):.3f} Hz · Model {predicted:.3f} Hz"
                     f" · MAC {float(selected['mac']):.3f}") if selected else "No usable visit"
            ax.set_title(f"{title}\n{drive}" if mode == 1 else drive, fontsize=9)
        if mode == 5:
            origin = "shaft" if member == 0 else "hub"
            ax.set_xlabel(f"Distance from {origin} (mm)")



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--shaft-center", type=float, nargs=2, required=True)
    parser.add_argument("--stripe-radius-mm", type=float, required=True)
    parser.add_argument("--hub", type=float, nargs=2, required=True)
    parser.add_argument("--beam-end", type=float, nargs=2, required=True)
    parser.add_argument("--search-px", type=int, default=24)
    views = parser.add_mutually_exclusive_group()
    views.add_argument("--sweep-view", action="store_true",
                       help="Use the theory sweep orientation and normalize both shapes for display")
    views.add_argument("--displacement", action="store_true",
                       help="Save one plot of measured and fitted transverse displacement in millimeters")
    parser.add_argument("--robust-tracking", action="store_true",
                        help="Exclude isolated tracking jumps and fit usable phases")
    parser.add_argument("--band", type=float, nargs=3, action="append", default=[],
                        metavar=("MODE", "LOW_HZ", "HIGH_HZ"))
    args = parser.parse_args()
    bands = {}
    for mode, lower, upper in args.band:
        if mode not in range(1, 6) or not 0 < lower < upper:
            parser.error("Supply a mode from 1 through 5 and an increasing positive frequency band.")
        bands[int(mode)] = (lower, upper)
    if args.stripe_radius_mm <= 0 or args.search_px < 1:
        parser.error("Stripe radius and tracking range must be positive.")

    metadata = json.loads((args.run / "configuration.json").read_text())
    case = metadata["case"]
    assembly, basis, frequencies, vectors, _ = solve(*run_geometry(case, metadata), ORDER)
    plot_folder = args.run / "plots"
    plot_folder.mkdir(exist_ok=True)
    figure = Figure(figsize=(11, 10) if args.displacement else (17, 4.15), layout="constrained")
    FigureCanvasAgg(figure)
    axes = (figure.subplots(5, 3, sharex="col", sharey="row") if args.displacement
            else figure.subplots(1, 5, sharex=True, sharey=True))
    title = (f"Case {case} | Measured bending vs. theoretical mode shapes" if args.displacement
             else f"Case {case} | Measured and theoretical mode shapes")
    if args.sweep_view:
        title += f"\n{SWEEP_CAPTION}"
    figure.suptitle(title, fontsize=14, weight="bold")
    summary = []

    for index, (ax, predicted) in enumerate(zip(axes, frequencies)):
        mode = index + 1
        band = bands.get(mode, (.85 * predicted, 1.15 * predicted))
        output = args.run / "analysis" / f"mode-{mode}"
        try:
            plot_mode_shape.run(argparse.Namespace(
                run=args.run, output=output, raw=False, mode=mode,
                band=band, shaft_center=args.shaft_center, hub=args.hub, beam_end=args.beam_end,
                stripe_radius_mm=args.stripe_radius_mm, shaft_tracker="spokes",
                search_px=args.search_px, response_only=True, robust_tracking=args.robust_tracking,
            ))
        except ValueError as error:
            print(f"Mode {mode}: {error}")
            selected = None
            rows = []
        else:
            with (output / "modal-response.csv").open(newline="") as stream:
                selected = select_visit(list(csv.DictReader(stream)), band)
            with (output / "mode-shape-stations.csv").open(newline="") as stream:
                rows = [row for row in csv.DictReader(stream)
                        if selected and row["visit"] == selected["visit"]]
        if args.displacement:
            draw_displacement(ax, mode, predicted, selected, rows)
        else:
            shape = geometry(assembly, basis, vectors[:, index])
            draw(ax, mode, predicted, shape, selected, rows, args.sweep_view)
            individual = Figure(figsize=(6, 4.9), layout="constrained")
            FigureCanvasAgg(individual)
            own_axis = individual.subplots()
            draw(own_axis, mode, predicted, shape, selected, rows, args.sweep_view)
            if args.sweep_view:
                individual.suptitle(SWEEP_CAPTION, fontsize=9)
            else:
                own_axis.set_ylabel("Y from shaft (mm)")
            handles, labels = own_axis.get_legend_handles_labels()
            individual.legend(handles, labels, loc="outside lower center", ncols=3,
                              fontsize=8, frameon=False)
            individual.savefig(plot_folder / f"mode-{mode}.png", dpi=180)
        summary.append((mode, predicted, selected["hz"] if selected else "",
                        selected["mac"] if selected else "", selected["visit"] if selected else "",
                        selected["stations"] if selected else ""))

    if not args.displacement and not args.sweep_view:
        axes[0].set_ylabel("Y from shaft (mm)")
    panels = axes.ravel()
    handles, labels = next((panel.get_legend_handles_labels() for panel in panels
                            if len(panel.get_legend_handles_labels()[0]) > 1),
                           panels[0].get_legend_handles_labels())
    figure.legend(handles, labels, loc="outside lower center", ncols=3, frameon=False)
    filename = "modes-1-5-displacement-comparison.png" if args.displacement else "modes-1-5.png"
    figure.savefig(plot_folder / filename, dpi=190)
    write_csv(args.run / "mode-comparison.csv",
              ("mode", "predicted_hz", "selected_drive_hz", "mac", "visit", "stations"), summary)


if __name__ == "__main__":
    main()
