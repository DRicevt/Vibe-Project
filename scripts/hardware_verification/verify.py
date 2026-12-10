"""Plan, capture, and analyze the three motor-driven verification configurations."""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from scripts.theory.sweep_mode_shapes import ORDER, TEST_POINTS, TIP_RADIUS, solve


def run_geometry(case, metadata):
    flange, hub = TEST_POINTS[case]
    return metadata.get("flange_mm", flange), metadata.get("hub_mm", hub)


def test_setup(case, metadata=None):
    flange, hub = run_geometry(case, metadata or {})
    _, _, frequencies, _, drive = solve(flange, hub, ORDER)
    # Record both strictly driven modes and relatively strong drive targets.
    # Very weak flange modes are available through an explicit frequency list.
    return flange, hub, frequencies, drive


def acquisition_plan(case, pilot, metadata=None):
    _, _, frequencies, drive = test_setup(case, metadata)
    if pilot:
        return [0.5, 1.0]
    targets = frequencies[drive >= .05]
    return sorted({round(float(value), 3) for center in targets
                   for value in np.linspace(.85 * center, 1.15 * center, 9)})


def capture_run(args):
    from .stroboscope.collect_strobe import run

    geometry = {} if args.flange_mm is None else {"flange_mm": args.flange_mm}
    flange, hub = run_geometry(args.case, geometry)
    if not np.isfinite(flange) or flange <= 0:
        raise ValueError("Flange span must be finite and positive.")
    args.frequencies = args.frequencies or acquisition_plan(args.case, args.pilot, geometry)
    if not all(.05 <= f <= 160 for f in args.frequencies):
        raise ValueError("Capture frequencies must be between 0.05 and 160 Hz.")
    if args.visit_amplitudes is not None and len(args.visit_amplitudes) != len(args.frequencies):
        raise ValueError("Supply one visit amplitude per requested frequency.")
    if not all(.1125 <= amplitude <= 2.4 for amplitude in (args.visit_amplitudes or [args.amplitude])):
        raise ValueError("Peak shaft command must be between 0.1125 and 2.4 degrees.")
    if not .05 <= args.width <= 1 or min(args.resolution) < 1:
        raise ValueError("Supply a pulse width of 0.05–1 ms and a positive camera resolution.")
    if args.phases < 4 or args.phase_dwell <= 0 or args.phase_retry < 0 or args.settle < 0:
        raise ValueError("Use at least four phases and valid nonnegative timing.")
    if args.output.exists():
        raise FileExistsError(f"Choose a fresh run directory: {args.output}")

    if args.blue_tip_radius < 1:
        raise ValueError("Blue tip search radius must be positive.")
    if args.shaft_window is not None:
        x, y, radius = args.shaft_window
        if not (0 <= x < args.resolution[0] and 0 <= y < args.resolution[1] and radius >= 3):
            raise ValueError("Shaft stripe window needs a center inside the frame and radius of at least 3 pixels.")
    if args.fixed_tips is not None:
        args.fixed_tips = [args.fixed_tips[:2], args.fixed_tips[2:]]
        if not all(0 <= x < args.resolution[0] and 0 <= y < args.resolution[1]
                   for x, y in args.fixed_tips):
            raise ValueError("Fixed tip coordinates must fall inside the frame.")
        if args.fixed_tips[0] == args.fixed_tips[1] or args.shaft_window is None:
            raise ValueError("Supply two distinct tip centers and a shaft window.")
    args.preview = None
    args.blue_marker = True
    if args.blue_tips is not None:
        args.blue_tips = [args.blue_tips[:2], args.blue_tips[2:]]
    try:
        run(args)
    finally:
        if args.output.is_dir():
            with (args.output / "configuration.json").open("x", encoding="utf8") as stream:
                json.dump({"case": args.case, "flange_mm": flange, "hub_mm": hub,
                           "requested_hz": args.frequencies, "command_deg": args.amplitude,
                           "requested_visit_amplitudes_deg": args.visit_amplitudes,
                           "camera": args.camera, "port": args.port, "blue_tips": args.blue_tips,
                           "blue_tip_radius": args.blue_tip_radius, "shaft_window": args.shaft_window,
                           "fixed_tips": args.fixed_tips}, stream, indent=2)


def read_frame(path):
    import cv2

    frame = cv2.imread(str(path))
    if frame is None:
        raise ValueError(f"Unreadable frame: {path}")
    return frame


def tip_centers(frame, reference=None):
    """Locate orange tips, using their reference neighborhoods after calibration."""
    import cv2

    from .stroboscope.collect_strobe import orange_mask

    mask = orange_mask(frame)
    _, _, stats, centers = cv2.connectedComponentsWithStats(mask)
    height, width = mask.shape
    # The upstream tracker uses one orange component per half of the reference image.
    areas = stats[:, cv2.CC_STAT_AREA]
    valid = (areas >= 30) & (areas <= .02 * height * width)
    valid[0] = False
    found = []
    for side in range(2):
        if reference is None:
            region = (centers[:, 0] < width / 2) if side == 0 else (centers[:, 0] >= width / 2)
            candidates = np.flatnonzero(valid & region)
            if not candidates.size:
                raise ValueError("Both orange tip markers must be visible, one in each image half.")
            index = candidates[np.argmax(areas[candidates])]
        else:
            radii = np.linalg.norm(centers - reference[side], axis=1)
            limit = .16 * np.linalg.norm(reference[0] - reference[1])
            candidates = np.flatnonzero(valid & (radii <= limit))
            if not candidates.size:
                raise ValueError("An orange tip marker is outside its reference neighborhood.")
            index = candidates[np.argmin(radii[candidates])]
        found.append(centers[index])
    return np.array(found)


def fit_harmonic(phases, data):
    """Fit DC plus the cosine and sine terms, as in the upstream diagnostics."""
    phase = np.deg2rad(phases)
    design = np.column_stack((np.ones(len(phase)), np.cos(phase), np.sin(phase)))
    if len(phase) < 4 or np.linalg.cond(design) > 4:
        raise ValueError("Fewer than four well-spaced phases were captured.")
    coefficients = np.linalg.lstsq(design, data, rcond=None)[0]
    residual = np.sqrt(np.mean((design @ coefficients - data)**2, axis=0))
    return coefficients[1] - 1j * coefficients[2], residual


def track_run(args, flange_mm):
    from .stroboscope.ring_marker import shaft_tracker

    from .stroboscope.collect_strobe import blue_tip_centers

    reference = read_frame(args.run / "reference.png")
    config_path = args.run / "configuration.json"
    config = json.loads(config_path.read_text(encoding="utf8")) if config_path.exists() else {}
    if config.get("fixed_tips") is not None:
        raise ValueError("Use plot_mode_shape for fixed tip landmarks.")
    blue_tips = config.get("blue_tips")
    if blue_tips is not None:
        from functools import partial

        locate_tips = partial(blue_tip_centers, radius=config.get("blue_tip_radius", 36))
        tips = locate_tips(reference, blue_tips)
    else:
        locate_tips = tip_centers
        tips = locate_tips(reference)
    center = np.asarray(args.shaft_center)
    tip_radius_mm = flange_mm + TIP_RADIUS * 1000
    scale = 2 * tip_radius_mm / np.linalg.norm(tips[0] - tips[1])
    x_axis = tips.mean(axis=0) - center
    if np.linalg.norm(x_axis) < 1:
        raise ValueError("The shaft center and flange midpoint must be distinct.")
    x_axis /= np.linalg.norm(x_axis)
    y_axis = np.array((x_axis[1], -x_axis[0]))
    axes = np.column_stack((x_axis, y_axis))
    order = np.argsort(-((tips - center) @ y_axis))
    marker = shaft_tracker(reference, tips, center, args.stripe_radius_mm / scale, args.shaft_tracker)
    stations = ((tips - center) @ axes * scale)[order]
    groups = defaultdict(list)
    rejected = []

    with (args.run / "frames.csv").open(newline="", encoding="utf8") as source:
        frames = list(csv.DictReader(source))
    for record in frames:
        name = record["frame"]
        visit = Path(name).stem.rsplit("_p", 1)[0]
        try:
            frame = read_frame(args.run / name)
            angle = -marker.angle(frame)
            motion = ((locate_tips(frame, tips) - tips) @ axes * scale)[order]
            groups[(visit, float(record["hz"]), float(record["command_deg"]))].append(
                (float(record["phase_deg"]), angle, *motion.ravel())
            )
        except ValueError as error:
            rejected.append((visit, name, str(error)))
    return groups, stations, rejected


def analyze_run(args):
    if not np.isfinite(args.stripe_radius_mm) or args.stripe_radius_mm <= 0:
        raise ValueError("Measure the positive radius from the shaft center to the blue stripe.")
    if not np.all(np.isfinite(args.shaft_center)):
        raise ValueError("Supply finite pixel coordinates for the shaft center.")
    config = args.run / "configuration.json"
    metadata = json.loads(config.read_text(encoding="utf8")) if config.exists() else {}
    saved_case = metadata.get("case")
    if args.case and saved_case and args.case != saved_case:
        raise ValueError(f"Capture is for test {saved_case}, not {args.case}.")
    case = args.case or saved_case
    if case not in TEST_POINTS:
        raise ValueError("Specify --case for a run without configuration metadata.")
    flange, _, predictions, drive = test_setup(case, metadata)
    groups, stations, rejected = track_run(args, flange)
    output = args.output
    output.mkdir(parents=True, exist_ok=False)
    results = []
    rigid_gain = np.column_stack((-stations[:, 1], stations[:, 0])).ravel()
    for (visit, hz, command_deg), samples in sorted(groups.items()):
        values = np.asarray(samples)
        try:
            harmonics, rms = fit_harmonic(values[:, 0], values[:, 1:])
            shaft = harmonics[0]
            if abs(shaft) < np.deg2rad(.01) or rms[0] >= abs(shaft):
                raise ValueError("Measured shaft motion is weak or has a large fit residual.")
        except ValueError as error:
            rejected.append((visit, "", str(error)))
            continue
        # Ratios use the observed shaft phasor. Rigid motion at each optical
        # station is (-Y, X) times shaft angle in radians.
        gain = harmonics[1:] / shaft - rigid_gain
        results.append((visit, hz, command_deg, len(samples), np.rad2deg(abs(shaft)),
                        np.rad2deg(rms[0]), *rms[1:], gain))
    write_csv(output / "tracking_issues.csv", ("visit", "frame", "reason"), rejected)
    channels = ("plus_y_tip_x", "plus_y_tip_y", "minus_y_tip_x", "minus_y_tip_y")
    header = ("visit", "frequency_hz", "command_deg", "phase_count", "shaft_amplitude_deg",
              "shaft_fit_rms_deg", *(f"{channel}_rms_mm" for channel in channels),
              *(f"{channel}_{metric}" for channel in channels
                for metric in ("gain_mm_per_rad", "phase_deg")))
    write_csv(output / "response.csv", header,
              ((*row[:-1], *(value for gain in row[-1] for value in (abs(gain), np.angle(gain, deg=True))))
               for row in results))
    write_csv(output / "predicted_modes.csv", ("mode", "frequency_hz", "drive_projection_fraction"),
              ((index, hz, fraction) for index, (hz, fraction) in enumerate(zip(predictions, drive), 1)))
    if not results:
        raise ValueError(f"No usable visits. Review {output / 'tracking_issues.csv'}.")
    plot_response(output, case, results, predictions, drive)


def write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def plot_response(output, case, results, predictions, drive):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(8, 8), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(4, 1, sharex=True)
    hz = np.array([row[1] for row in results])
    gain = np.stack([row[-1] for row in results])
    for index, label in ((0, "+Y tip"), (2, "−Y tip")):
        axes[0].scatter(hz, abs(gain[:, index]), label=label, s=18)
        axes[1].scatter(hz, abs(gain[:, index + 1]), s=18)
        axes[2].scatter(hz, np.angle(gain[:, index], deg=True), s=18)
    axes[0].set(title=f"Test {case} | Elastic tip response relative to measured shaft angle",
                ylabel="X gain (mm/rad)")
    axes[0].legend()
    axes[1].set(ylabel="Y gain (mm/rad)")
    axes[2].set(ylabel="X phase (degrees)")
    axes[3].scatter(hz, [row[4] for row in results], s=18)
    axes[3].set(ylabel="Shaft angle (degrees peak)", xlabel="Drive frequency (Hz)")
    for ax in axes:
        ax.grid(alpha=.2)
        for index, (frequency, projection) in enumerate(zip(predictions, drive), 1):
            if hz.min() <= frequency <= hz.max() and projection >= .05:
                ax.axvline(frequency, color="#637680", linewidth=.9, linestyle="--")
                if ax is axes[0]:
                    ax.text(frequency, .98, f" M{index}", transform=ax.get_xaxis_transform(),
                            va="top", color="#354d5a")
    figure.savefig(output / "response.png", dpi=175)


def main(fixed_case=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    plan = commands.add_parser("plan", help="Print dimensions, predicted modes, and capture frequencies.")
    plan.add_argument("--pilot", action="store_true")
    capture = commands.add_parser("capture", help="Capture one locked-hub test with the strobe rig.")
    for command in (plan, capture):
        if fixed_case is None:
            command.add_argument("case", choices=TEST_POINTS)
        else:
            command.set_defaults(case=fixed_case)
    capture.add_argument("output", type=Path)
    capture.add_argument("--port", required=True)
    capture.add_argument("--camera", type=int, default=0)
    frequencies = capture.add_mutually_exclusive_group(required=True)
    frequencies.add_argument("--pilot", action="store_true")
    frequencies.add_argument("--sweep", action="store_true")
    frequencies.add_argument("--frequencies", type=float, nargs="+")
    capture.add_argument("--flange-mm", type=float, help="Measured flange span in millimeters")
    capture.add_argument("--amplitude", type=float, default=.225)
    capture.add_argument("--visit-amplitudes", type=float, nargs="+", metavar="DEG",
                         help="Override the command amplitude for each frequency visit")
    capture.add_argument("--resolution", type=int, nargs=2, default=(1920, 1080))
    capture.add_argument("--width", type=float, default=.5)
    capture.add_argument("--settle", type=float, default=0)
    capture.add_argument("--phase-dwell", type=float, default=.7)
    capture.add_argument("--phase-retry", type=float, default=4)
    capture.add_argument("--phases", type=int, default=8)
    tips = capture.add_mutually_exclusive_group()
    tips.add_argument("--fixed-tips", type=int, nargs=4, metavar=("X1", "Y1", "X2", "Y2"),
                      help="Stationary tip centers for centerline analysis without colored tip targets")
    tips.add_argument("--blue-tips", type=int, nargs=4, metavar=("X1", "Y1", "X2", "Y2"),
                         help="Approximate pixel centers of two blue tip targets in the capture frame")
    capture.add_argument("--blue-tip-radius", type=int, default=36, help="Blue tip search radius in pixels")
    capture.add_argument("--shaft-window", type=int, nargs=3, metavar=("X", "Y", "RADIUS"),
                         help="Score blue shaft stripe pixels within this reference image window")
    capture.add_argument("--no-preview", action="store_true")
    analyze = commands.add_parser("analyze", help="Track frames and compare with the assembly model.")
    analyze.add_argument("run", type=Path)
    analyze.add_argument("output", type=Path)
    if fixed_case is None:
        analyze.add_argument("--case", choices=TEST_POINTS)
    else:
        analyze.set_defaults(case=fixed_case)
    analyze.add_argument("--shaft-center", type=float, nargs=2, metavar=("X_PX", "Y_PX"), required=True)
    analyze.add_argument("--shaft-tracker", choices=("marker", "spokes"), default="marker")
    analyze.add_argument("--stripe-radius-mm", type=float, required=True)
    args = parser.parse_args()
    try:
        if args.action == "plan":
            flange, hub, predictions, drive = test_setup(args.case)
            print(f"Test {args.case}: both flanges {flange} mm; motor shaft to locked hub {hub} mm")
            for index, (hz, fraction) in enumerate(zip(predictions, drive), 1):
                print(f"Mode {index}: {hz:.3f} Hz; drive projection fraction {fraction:.3f}")
            print("Capture frequencies (Hz):", " ".join(f"{hz:g}" for hz in acquisition_plan(args.case, args.pilot)))
        elif args.action == "capture":
            capture_run(args)
        else:
            analyze_run(args)
    except (ValueError, OSError, RuntimeError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
