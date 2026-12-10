"""Plot the first five planar modes over the two independent geometry sweeps."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .assembly_model import Arm, Assembly, Member, assemble, member_displacement, natural_modes


# Devon Vib Project.step: shaft center to rod tip, rod diameter, uniform arm web,
# and volume/inertia of the rigid printed hub about the plane normal.
BEAM_LENGTH = 0.2959
ROD_DIAMETER = 0.005
ARM_THICKNESS = 0.0008  # in-plane cross-section dimension
ARM_DEPTH = 0.0094
HUB_VOLUME = 602.463e-9
HUB_VOLUME_INERTIA = 12270.549e-15
# Outokumpu Core 304/4301. See the theory appendix for material references.
STEEL_DENSITY = 7900
STEEL_MODULUS = 200e9
# Polymaker PolyLite ASA technical data sheet V5.4, X-Y bending modulus.
ASA_DENSITY = 1130
ASA_FLEXURAL_MODULUS = 3.206e9
TIP_MASS = 0.0053
TIP_RADIUS = 0.005
MODE_COUNT = 5
ORDER = 12
DRAW_AMPLITUDE_MM = 14
CASES = {"A": (75, 250), "B": (75, 100), "C": (150, 100)}
TEST_POINTS = {"A": (100, 250), "B": (100, 100), "C": (150, 100)}


def solve(flange_mm, hub_mm, order):
    rod_area = np.pi * ROD_DIAMETER**2 / 4
    rod_inertia = np.pi * ROD_DIAMETER**4 / 64
    arm_area = ARM_DEPTH * ARM_THICKNESS
    arm_inertia = ARM_DEPTH * ARM_THICKNESS**3 / 12
    arm = Arm(
        Member(flange_mm / 1000, ASA_DENSITY * arm_area, ASA_FLEXURAL_MODULUS * arm_inertia, order),
        TIP_MASS, TIP_MASS * TIP_RADIUS**2 / 2, TIP_RADIUS,
    )
    assembly = Assembly(
        Member(BEAM_LENGTH, STEEL_DENSITY * rod_area, STEEL_MODULUS * rod_inertia, order),
        hub_mm / 1000, ASA_DENSITY * HUB_VOLUME, ASA_DENSITY * HUB_VOLUME_INERTIA,
        (arm, arm),
    )
    mass, stiffness, coupling, basis = assemble(assembly)
    # For identical arms, use equal and opposite local arm motion subspaces.
    # This preserves their distinct shapes even when frequencies coincide.
    identity = np.eye(order)
    zeros = np.zeros_like(identity)
    common = np.block([[identity, zeros], [zeros, identity], [zeros, identity]])
    opposite = np.vstack((zeros, identity, -identity))
    mode_sets = []
    for subspace in (common, opposite):
        omega, coordinates = natural_modes(subspace.T @ mass @ subspace,
                                           subspace.T @ stiffness @ subspace)
        mode_sets.append((omega, subspace @ coordinates))
    omega = np.concatenate([values for values, _ in mode_sets])
    vectors = np.column_stack([vectors for _, vectors in mode_sets])
    indices = np.argsort(omega, kind="stable")[:MODE_COUNT]
    drive = np.abs(vectors[:, indices].T @ coupling) / np.linalg.norm(vectors.T @ coupling)
    return assembly, basis, omega[indices] / (2 * np.pi), vectors[:, indices], drive


def geometry(assembly, basis, vector):
    """Return undeformed and modal centerlines, including the rigid tip offsets."""
    lines = []
    for index in range(3):
        member = assembly.beam if index == 0 else assembly.arms[index - 1].member
        station = np.linspace(0, member.length, 121)
        dx, dy = member_displacement(assembly, basis, vector, index, station)
        if index == 0:
            x, y = station, np.zeros_like(station)
        else:
            arm = assembly.arms[index - 1]
            side = 1 if index == 1 else -1
            x, y = np.full_like(station, assembly.hub_station), side * station
            _, hub_slope, _ = basis(0, assembly.hub_station)
            _, tip_slope, _ = basis(index, member.length)
            slope = (hub_slope + tip_slope) @ vector
            x = np.r_[x, x[-1]]
            y = np.r_[y, side * (member.length + arm.tip_offset)]
            dx = np.r_[dx, dx[-1] - side * arm.tip_offset * slope]
            dy = np.r_[dy, dy[-1]]
        lines.append((x * 1000, y * 1000, dx, dy))
    return lines


def shape_display_scale(lines, common_scale=None):
    magnitude = max(np.max(np.hypot(dx, dy)) for _, _, dx, dy in lines)
    # Choose the phase by the largest component for a consistent sign convention.
    components = np.concatenate([component for _, _, dx, dy in lines for component in (dx, dy)])
    display_scale = DRAW_AMPLITUDE_MM / magnitude if common_scale is None else common_scale
    return np.sign(components[np.argmax(np.abs(components))]) * display_scale


def scaled_lines(result, mode, common_scale=None):
    assembly, basis, frequency, vectors, drive = result
    lines = geometry(assembly, basis, vectors[:, mode])
    scale = shape_display_scale(lines, common_scale)
    return [(np.column_stack((-y, x)), np.column_stack((-y - scale * dy, x + scale * dx)))
            for x, y, dx, dy in lines]


def draw_shape(ax, result, mode, case, common_scale=None, show_drive=True):
    _, _, frequency, _, drive = result
    for index, (rest, deformed) in enumerate(scaled_lines(result, mode, common_scale)):
        ax.plot(*rest.T, "--", color="#a3adb6", lw=1)
        ax.plot(*deformed.T, color="#106c87", lw=1.65)
        if index:
            ax.plot(*deformed[-1], "o", color="#c66a2a", ms=4)
    ax.plot(0, 0, "s", color="#384855", ms=4)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-12, 314)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_color("#cbd5df" if not case else "#106c87")
    drive_label = "  |  no shaft drive" if show_drive and drive[mode] < 1e-9 else ""
    case_label = f"Test {case}  |  " if case else ""
    ax.set_title(f"{case_label}{frequency[mode]:.3f} Hz{drive_label}", fontsize=9, pad=4)


def open_sweep_window(flanges, hubs):
    """Explore all sweep configurations in a Tkinter window."""
    import tkinter as tk
    from functools import lru_cache
    from tkinter import ttk

    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.figure import Figure

    root = tk.Tk()
    root.title("Mode shape sweep")
    root.geometry("1250x580")
    root.minsize(950, 425)
    panel = ttk.Frame(root, padding=16)
    panel.pack(fill="both", expand=True)

    sliders = ttk.Frame(panel)
    sliders.pack(fill="x")
    flange_index = tk.IntVar()
    hub_index = tk.IntVar()
    flange_value = tk.StringVar()
    hub_value = tk.StringVar()

    def add_slider(column, title, values, index, value):
        frame = ttk.Frame(sliders, padding=(8, 0))
        frame.grid(row=0, column=column, sticky="ew")
        sliders.columnconfigure(column, weight=1)
        ttk.Label(frame, text=title).pack(side="top", anchor="w")
        tk.Scale(frame, from_=0, to=len(values) - 1, orient="horizontal", resolution=1,
                 showvalue=False, variable=index).pack(fill="x")
        ttk.Label(frame, text=f"{values[0]:g} mm").pack(side="left")
        ttk.Label(frame, text=f"{values[-1]:g} mm").pack(side="right")
        ttk.Label(frame, textvariable=value).pack()

    add_slider(0, "Flange connection to mass edge", flanges, flange_index, flange_value)
    add_slider(1, "Motor shaft to locked hub", hubs, hub_index, hub_value)

    figure = Figure(figsize=(12, 4), layout="constrained")
    axes = figure.subplots(1, MODE_COUNT)
    canvas = FigureCanvasTkAgg(figure, master=panel)
    canvas.get_tk_widget().pack(fill="both", expand=True, pady=(10, 0))
    legend = "Blue: mode shape   |   Dashed gray: undeformed   |   Orange: mass center"
    ttk.Label(panel, text=legend).pack(pady=(5, 0))

    cached_solve = lru_cache(maxsize=64)(solve)

    def refresh(*_):
        flange = flanges[flange_index.get()]
        hub = hubs[hub_index.get()]
        flange_value.set(f"{flange:g} mm")
        hub_value.set(f"{hub:g} mm")
        result = cached_solve(flange, hub, ORDER)
        for mode, ax in enumerate(axes):
            ax.clear()
            draw_shape(ax, result, mode, case=None)
            title = ax.get_title().replace("  |  no shaft drive", "\nNo shaft drive")
            ax.set_title(f"Mode {mode + 1}\n{title}", fontsize=10)
        canvas.draw_idle()

    flange_index.trace_add("write", refresh)
    hub_index.trace_add("write", refresh)
    refresh()
    root.mainloop()


def save_test_point_figures(output):
    """Draw the first five modes for each selected measurement configuration."""
    output.mkdir(parents=True, exist_ok=True)
    for label, (flange, hub) in TEST_POINTS.items():
        result = solve(flange, hub, ORDER)
        fig, axes = plt.subplots(1, MODE_COUNT, figsize=(10.4, 2.55), layout="constrained")
        for mode, ax in enumerate(axes):
            draw_shape(ax, result, mode, case=None, common_scale=1.0, show_drive=False)
            ax.set_title(f"Mode {mode + 1}\n{ax.get_title()}", fontsize=13)
        fig.savefig(output / f"test_point_{label.lower()}.pdf")
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--interactive", action="store_true",
                        help="Open the Tkinter viewer for all 961 configurations.")
    action.add_argument("--test-points", action="store_true",
                        help="Generate the three appendix figures in docs/latex.")
    args = parser.parse_args()
    if args.test_points:
        save_test_point_figures(args.output or Path("docs/latex"))
        return
    if args.output is None:
        args.output = Path("figures/mode_sweep")

    # 2.5 mm flange increments and 5 mm hub increments. The 3Ã—3 views include
    # the endpoints and midpoint of both axes, with the full grid in the maps.
    flanges = np.linspace(75, 150, 31)
    hubs = np.linspace(250, 100, 31)
    if args.interactive:
        open_sweep_window(flanges[::-1], hubs)
        return
    args.output.mkdir(parents=True, exist_ok=True)
    sample = (0, 15, 30)
    reference_cases = {dimensions: name for name, dimensions in CASES.items()}
    frequencies = np.empty((len(hubs), len(flanges), MODE_COUNT))
    no_shaft_drive = np.empty_like(frequencies, dtype=bool)
    snapshots = {}
    max_change = np.zeros(MODE_COUNT)
    min_gap = np.full(MODE_COUNT - 1, np.inf)
    for i, hub in enumerate(hubs):
        for j, flange in enumerate(flanges):
            result = solve(flange, hub, ORDER)
            frequencies[i, j] = result[2]
            no_shaft_drive[i, j] = result[4] < 1e-9
            lower = solve(flange, hub, ORDER - 2)[2]
            max_change = np.maximum(max_change, np.abs(lower - result[2]) / result[2])
            min_gap = np.minimum(min_gap, np.diff(result[2]))
            if i in sample and j in sample:
                snapshots[i, j] = result

    for mode in range(MODE_COUNT):
        fig, axes = plt.subplots(3, 3, figsize=(9.4, 9))
        fig.subplots_adjust(left=.12, right=.97, top=.82, bottom=.11, hspace=.22, wspace=.10)
        fig.suptitle(f"Mode {mode + 1} across flange length and hub position",
                     x=.12, y=.97, ha="left", fontsize=19, fontweight="bold")
        fig.text(.12, .925, "By frequency at each configuration  |  CAD geometry and nominal material properties",
                 fontsize=10, color="#475569")
        for row, i in enumerate(sample):
            for col, j in enumerate(sample):
                case = reference_cases.get((flanges[j], hubs[i]))
                draw_shape(axes[row, col], snapshots[i, j], mode, case)
                if row == 0:
                    box = axes[row, col].get_position()
                    fig.text((box.x0 + box.x1) / 2, .868, f"{flanges[j]:g} mm flange",
                             ha="center", fontweight="bold", fontsize=11)
            box = axes[row, 0].get_position()
            fig.text(.108, (box.y0 + box.y1) / 2, f"{hubs[i]:g} mm\nshaft to hub",
                     ha="right", va="center", fontsize=9)
        fig.text(.12, .064, "Dashed gray = undeformed   |   Blue = modal shape   |   Orange = mass center",
                 fontsize=10)
        fig.text(.12, .04, "Each shape is scaled to 14 mm peak displacement. Drive assumes identical arms.",
                 fontsize=9, color="#475569")
        fig.savefig(args.output / f"mode_{mode + 1}.png", dpi=185)
        plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(13, 8), layout="constrained")
    fig.suptitle("Natural frequencies across 961 configurations", fontsize=19, fontweight="bold")
    for mode, ax in enumerate(axes.flat[:MODE_COUNT]):
        grid = frequencies[:, :, mode]
        mesh = ax.pcolormesh(flanges, hubs, grid, cmap="viridis", shading="nearest", rasterized=True)
        fig.colorbar(mesh, ax=ax, label="Hz")
        dark = no_shaft_drive[:, :, mode]
        if np.any(dark):
            xx, yy = np.meshgrid(flanges, hubs)
            ax.scatter(xx[dark], yy[dark], color="white", alpha=.52, s=2, linewidths=0)
        for name, (flange, hub) in CASES.items():
            ax.plot(flange, hub, "o", mec="#fff", mfc="#da682c", ms=7, clip_on=False)
            ax.annotate(name, (flange, hub), xytext=(7 if flange == 75 else -13, 5 if hub == 250 else -12),
                        textcoords="offset points", color="white", weight="bold")
        ax.set(xlim=(72, 153), ylim=(257, 93), xlabel="Flange to mass edge (mm)",
               ylabel="Shaft to hub (mm)", title=f"Mode {mode + 1} by frequency")
    ax = axes.flat[-1]
    ax.axis("off")
    ax.text(.02, .89, "Candidate measurements", fontsize=14, fontweight="bold")
    ax.text(.02, .73, "A   75 mm flange / 250 mm hub\nB   75 mm flange / 100 mm hub\n"
                     "C   150 mm flange / 100 mm hub", va="top", linespacing=1.6)
    ax.text(.02, .31, "White stippling marks zero modeled shaft drive.\n"
                     "Mode order can change across the sweep.\n"
                     "Frequencies use nominal material properties.", va="top", linespacing=1.5)
    fig.savefig(args.output / "frequency_maps.png", dpi=185)
    plt.close(fig)

    print("Max 10-to-12 basis frequency change (%):", np.round(100 * max_change, 3))
    print("Minimum adjacent frequency gaps (Hz):", np.round(min_gap, 4))
    print("Case   flange   hub       Modes 1-5 (Hz)                No shaft drive")
    for name, (flange, hub) in CASES.items():
        _, _, hz, _, drive = solve(flange, hub, ORDER)
        undriven = ", ".join(str(i + 1) for i in np.flatnonzero(drive < 1e-9))
        print(f"{name:4} {flange:7g} {hub:7g}   " + " ".join(f"{f:7.3f}" for f in hz) + f"   {undriven}")


if __name__ == "__main__":
    main()

