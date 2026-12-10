"""Overlay a Case A/B/C assembly mode on phase-stepped optical centerlines."""
import argparse
import csv
import json
from pathlib import Path

import cv2
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from .stroboscope.collect_strobe import blue_tip_centers
from .stroboscope.ring_marker import shaft_tracker
from .verify import fit_harmonic, read_frame, run_geometry, tip_centers, write_csv
from ..theory.sweep_mode_shapes import BEAM_LENGTH, ORDER, TIP_RADIUS, geometry, solve


def reference_blue_tips(frame, seeds, radius):
    """Locate saturated blue targets in the illuminated reference."""
    positions = []
    for x, y in np.rint(seeds).astype(int):
        left, top = max(0, x - radius), max(0, y - radius)
        patch = frame[top:y + radius + 1, left:x + radius + 1].astype(np.int16)
        if not patch.size:
            return blue_tip_centers(frame, seeds, radius)
        blue, green, red = cv2.split(patch)
        chroma = blue - np.maximum(green, red)
        mask = (chroma > max(10, .42 * np.percentile(chroma, 99))).astype(np.uint8)
        count, _, stats, centers = cv2.connectedComponentsWithStats(mask)
        if count < 2 or stats[1:, cv2.CC_STAT_AREA].max() < 15:
            return blue_tip_centers(frame, seeds, radius)
        largest = 1 + stats[1:, cv2.CC_STAT_AREA].argmax()
        positions.append(centers[largest] + (left, top))
    return np.array(positions)



def profiles(frame, centers, normal, offsets):
    tangent = np.array((normal[1], -normal[0]))
    points = (centers[:, None, None, :] + offsets[None, :, None, None] * normal
              + np.arange(-2, 3)[None, None, :, None] * tangent)
    height, width = points.shape[:2]
    gray = cv2.cvtColor(frame, cv2.COLOR_BGR2GRAY).astype(np.float32)
    coordinates = points.reshape(height, width * 5, 2).astype(np.float32)
    patch = cv2.remap(gray, coordinates[:, :, 0], coordinates[:, :, 1], cv2.INTER_LINEAR)
    return patch.reshape(height, width, 5).mean(axis=2)


def make_profile(reference, anchors, lengths, normal, window):
    stations = np.linspace(lengths[0], lengths[-1], max(2, round((lengths[-1] - lengths[0]) / 2) + 1))
    centers = np.column_stack([np.interp(stations, lengths, axis) for axis in anchors.T])
    offsets = np.arange(-window, window + 1)
    strip = profiles(reference, centers, normal, offsets)
    # The optical registration lines need only pass near the member center.
    # Center the template on the bright ridge in the stationary image.
    smoothed = cv2.GaussianBlur(strip, (5, 1), 0)
    near = np.abs(offsets) <= window // 2
    centers += offsets[near][np.argmax(smoothed[:, near], axis=1), None] * normal
    return stations, centers, profiles(reference, centers, normal, offsets), offsets


def track_profile(frame, centers, reference, normal, offsets, search):
    observed = profiles(frame, centers, normal, np.arange(offsets[0] - search, offsets[-1] + search + 1))
    windows = np.lib.stride_tricks.sliding_window_view(observed, len(offsets), axis=1).copy()
    windows -= windows.mean(axis=2, keepdims=True)
    template = reference - reference.mean(axis=1, keepdims=True)
    norm = np.linalg.norm(template, axis=1)
    denominator = np.linalg.norm(windows, axis=2) * norm[:, None]
    score = np.divide(np.einsum("ijk,ik->ij", windows, template), denominator,
                      out=np.zeros_like(denominator), where=denominator > 0)
    rows = np.arange(len(centers))
    peak = np.argmax(score, axis=1)
    interior = (peak > 0) & (peak < 2 * search)
    middle = np.clip(peak, 1, 2 * search - 1)
    left, top, right = (score[rows, middle + step] for step in (-1, 0, 1))
    curvature = left - 2 * top + right
    delta = np.divide(.5 * (left - right), curvature, out=np.zeros_like(top), where=curvature < 0)
    valid = interior & (score[rows, peak] >= .70) & (norm >= 8)
    return np.where(valid, peak - search + delta, np.nan)


def reject_spatial_outliers(displacement):
    """Reject isolated false matches against adjacent stations on the same member."""
    windows = np.lib.stride_tricks.sliding_window_view(
        np.pad(displacement, 2, constant_values=np.nan), 5
    )
    neighbors = np.ma.masked_invalid(windows[:, [0, 1, 3, 4]])
    middle = np.ma.median(neighbors, axis=1).filled(np.nan)
    spread = (neighbors.max(axis=1) - neighbors.min(axis=1)).filled(np.nan)
    outlier = (neighbors.count(axis=1) >= 3) & (
        np.abs(displacement - middle) > np.maximum(2, .6 * spread)
    )
    return np.where(outlier, np.nan, displacement)


def fit_station_series(phases, measurements):
    """Fit stations with sufficient usable phases without filling missing samples."""
    valid = np.isfinite(measurements)
    masks, station_groups = np.unique(valid.T, axis=0, return_inverse=True)
    amplitude = np.full(measurements.shape[1], np.nan + 1j * np.nan)
    residual = np.full(measurements.shape[1], np.nan)
    minimum = max(4, (2 * len(phases) + 2) // 3)
    for group, mask in enumerate(masks):
        if mask.sum() < minimum:
            continue
        indexes = station_groups == group
        try:
            amplitude[indexes], residual[indexes] = fit_harmonic(
                np.asarray(phases)[mask], measurements[np.ix_(mask, indexes)]
            )
        except ValueError:
            # A finite subset can still cluster in one part of the cycle.
            continue
    return amplitude, residual



def run(args):
    robust_tracking = getattr(args, "robust_tracking", False)
    metadata = json.loads((args.run / "configuration.json").read_text())
    case = metadata["case"]
    flange, hub = run_geometry(case, metadata)
    reference = read_frame(args.run / "reference.png")
    tip_seeds = metadata.get("blue_tips")
    if metadata.get("fixed_tips") is not None:
        tips = np.asarray(metadata["fixed_tips"], dtype=float)
    elif tip_seeds:
        tips = reference_blue_tips(reference, tip_seeds, metadata.get("blue_tip_radius", 36))
    else:
        tips = tip_centers(reference)
    center, hub_pixel, beam_end = map(np.asarray, (args.shaft_center, args.hub, args.beam_end))
    x_axis = (hub_pixel - center) / np.linalg.norm(hub_pixel - center)
    y_axis = np.array((x_axis[1], -x_axis[0]))
    tips = tips[np.argsort(-(tips - hub_pixel) @ y_axis)]
    scale = 2 * (flange + 1000 * TIP_RADIUS) / np.linalg.norm(tips[0] - tips[1])
    extent = 1000 * BEAM_LENGTH
    # Exclude hardware that occludes the members. Register the main beam in
    # two segments through the hub landmark and the arms from hub to mass.
    layouts = [
        (0, np.array([.68 * (hub_pixel - center) + center, .92 * (hub_pixel - center) + center]),
         [.68 * hub, .92 * hub], y_axis, 14),
        (0, np.array([hub_pixel + .06 * (beam_end - hub_pixel), hub_pixel + .97 * (beam_end - hub_pixel)]),
         [hub + .06 * (extent - hub), hub + .97 * (extent - hub)], y_axis, 14),
    ]
    for index, tip in enumerate(tips, 1):
        fractions = np.array([.10, .89])
        length = flange + 1000 * TIP_RADIUS
        layouts.append((index, hub_pixel + fractions[:, None] * (tip - hub_pixel),
                        fractions * length, x_axis, 8))
    sections = []
    for member, anchors, lengths, normal, window in layouts:
        stations, centers, template, offsets = make_profile(reference, anchors, lengths, normal, window)
        sections.append((member, stations, centers, template, normal, offsets))

    ring = None if args.raw else shaft_tracker(
        reference, tips, center, args.stripe_radius_mm / scale, args.shaft_tracker
    )
    groups = {}
    angles = {}
    with (args.run / "frames.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            hz = float(row["hz"])
            if args.band and not args.band[0] <= hz <= args.band[1]:
                continue
            name = row["frame"]
            visit = name.split("_", 1)[0]
            frame = read_frame(args.run / name)
            try:
                angle = 0 if ring is None else -ring.angle(frame)
            except ValueError as error:
                print(f"{name}: {error}")
                continue
            profiles_mm = []
            for member, _, centers, template, normal, offsets in sections:
                pixels = track_profile(frame, centers, template, normal, offsets, search=args.search_px)
                if robust_tracking:
                    pixels = reject_spatial_outliers(pixels)
                displacement = pixels * scale
                radial = centers - center
                rigid = (radial @ x_axis if member == 0
                         else -(radial @ y_axis)) * scale * angle
                profiles_mm.append(displacement - rigid)
            phase_key = "phase_start_deg" if args.raw else "phase_deg"
            key = (visit, hz)
            groups.setdefault(key, []).append((float(row[phase_key]), np.concatenate(profiles_mm)))
            if ring is not None:
                angles.setdefault(key, []).append(angle)
    if args.raw:
        label = f"Case {case}"
        if not metadata.get("requested_visit_amplitudes_deg"):
            label += f" · {metadata['command_deg']:g}° peak command"
        plot_raw(args.output, groups, sections, center, hub_pixel,
                 np.column_stack((x_axis, y_axis)), scale, label)
    else:
        assembly, basis, frequencies, vectors, _ = solve(flange, hub, ORDER)
        mode = args.mode - 1
        model = geometry(assembly, basis, vectors[:, mode])
        plot(args.output, groups, angles, sections, model, frequencies[mode], case, args.mode,
             args.response_only, robust_tracking)


def plot_raw(output, groups, sections, center, hub_pixel, axes, scale, label):
    """Plot each observed phase at the calibrated image scale."""
    from matplotlib import colormaps
    from matplotlib.lines import Line2D

    if not groups:
        raise ValueError("No captured frames in the selected band")
    output.mkdir(parents=True, exist_ok=True)
    phase_colors = colormaps["twilight_shifted"]
    lengths = np.cumsum([0, *(len(section[1]) for section in sections)])
    rows = []
    grid_rows = (len(groups) + 2) // 3
    geometry_figure = Figure(figsize=(12, 3.3 * grid_rows + .4), layout="constrained")
    FigureCanvasAgg(geometry_figure)
    geometry_axes = geometry_figure.subplots(grid_rows, 3, squeeze=False, sharex=True, sharey=True).ravel()
    profile_figure = Figure(figsize=(11, 2.25 * len(groups) + .6), layout="constrained")
    FigureCanvasAgg(profile_figure)
    profile_axes = profile_figure.subplots(len(groups), 3, squeeze=False, sharex="col")
    for graph in geometry_axes[len(groups):]:
        graph.set_visible(False)
    for index, ((visit, hz), samples) in enumerate(groups.items()):
        geometry_ax = geometry_axes[index]
        geometry_ax.set(title=f"{hz:.3f} Hz · {len(samples)} phases", aspect="equal")
        geometry_ax.grid(alpha=.18)
        for section, start, end in zip(sections, lengths, lengths[1:]):
            member, _, centers, _, normal, _ = section
            coordinates = (centers - center) @ axes * scale
            station = coordinates[:, 0] if member == 0 else abs((centers - hub_pixel) @ axes[:, 1]) * scale
            direction = normal @ axes
            geometry_ax.plot(*coordinates.T, color="#30343b", lw=1.1, ls="--")
            profile_ax = profile_axes[index, member]
            profile_ax.axhline(0, color="#9ca3af", lw=.8, ls="--")
            profile_ax.grid(alpha=.18)
            for phase, values in samples:
                displacement = values[start:end]
                observed = coordinates + displacement[:, None] * direction
                color = phase_colors(phase % 360 / 360)
                geometry_ax.plot(*observed.T, color=color, lw=.65, alpha=.76)
                profile_ax.plot(station, displacement, color=color, lw=.75)
                rows.extend((visit, hz, phase, member, distance, base_x, base_y, x, y, shift)
                            for distance, (base_x, base_y), (x, y), shift
                            in zip(station, coordinates, observed, displacement))
        profile_axes[index, 0].set_ylabel(f"{hz:.3f} Hz\nDisplacement (mm)")
    for member, member_label in enumerate(("Main beam", "+Y flange", "−Y flange")):
        profile_axes[0, member].set_title(member_label)
        profile_axes[-1, member].set_xlabel(
            "Distance from shaft (mm)" if member == 0 else "Distance from hub (mm)"
        )
    observed_phases = sorted({phase for samples in groups.values() for phase, _ in samples})
    legend_phases = observed_phases if len(observed_phases) <= 12 else range(0, 360, 45)
    legend = [Line2D([0], [0], color=phase_colors(phase / 360), label=f"{phase:g}°")
              for phase in legend_phases]
    for figure in (geometry_figure, profile_figure):
        figure.legend(handles=legend, loc="outside lower center", ncols=8, frameon=False)
    geometry_figure.suptitle(f"{label} | Measured centerlines at true scale")
    for graph in geometry_axes[-3:]:
        graph.set_xlabel("X from shaft (mm)")
    geometry_figure.supylabel("Y from shaft (mm)")
    profile_figure.suptitle(f"{label} | Measured transverse motion by strobe phase")
    geometry_figure.savefig(output / "raw-centerlines.png", dpi=180)
    profile_figure.savefig(output / "raw-transverse-profiles.png", dpi=180)
    write_csv(output / "raw-centerlines.csv",
              ("visit", "hz", "strobe_phase_deg", "member", "station_mm", "reference_x_mm",
               "reference_y_mm", "measured_x_mm", "measured_y_mm", "normal_displacement_mm"),
              rows)



def plot(output, groups, angles, sections, model, natural_hz, case, mode, response_only, robust_tracking):
    lengths = np.cumsum([0, *(len(section[1]) for section in sections)])
    theoretical = []
    for member, station, *_ in sections:
        x, y, dx, dy = model[member]
        coordinate = x if member == 0 else abs(y)
        theoretical.append(np.interp(station, coordinate, dy if member == 0 else dx))
    shape = np.concatenate(theoretical)
    results = []
    records = []
    projections = []
    for (visit, hz), samples in groups.items():
        measurements = np.stack([sample[1] for sample in samples])
        if len(samples) < 4:
            continue
        phases = [sample[0] for sample in samples]
        try:
            if robust_tracking:
                shaft, shaft_residual = fit_harmonic(phases, angles[visit, hz])
                fitted, errors = fit_station_series(phases, measurements)
                good = np.isfinite(fitted)
                measured, residual = fitted[good], errors[good]
            else:
                good = np.all(np.isfinite(measurements), axis=0)
                amplitudes, fit_rms = fit_harmonic(
                    phases, np.column_stack((angles[visit, hz], measurements[:, good]))
                )
                shaft, measured = amplitudes[0], amplitudes[1:]
                shaft_residual, residual = fit_rms[0], fit_rms[1:]
        except ValueError as error:
            print(f"{visit} at {hz:.3f} Hz: {error}")
            continue
        if np.count_nonzero(good) < 4:
            continue
        coefficient = np.vdot(shape[good], measured) / np.vdot(shape[good], shape[good])
        mac = abs(np.vdot(shape[good], measured))**2 / (
            np.vdot(shape[good], shape[good]).real * np.vdot(measured, measured).real
        )
        aligned = np.full(len(shape), np.nan)
        aligned[good] = (measured * np.exp(-1j * np.angle(coefficient))).real
        quadrature = np.full(len(shape), np.nan)
        quadrature[good] = (measured * np.exp(-1j * np.angle(coefficient))).imag
        fit_error = np.full(len(shape), np.nan)
        fit_error[good] = residual
        results.append((hz, abs(coefficient), mac, aligned, quadrature, fit_error))
        unit_rms = np.sqrt(np.mean(shape[good]**2))
        projected = coefficient * unit_rms
        gain = projected / shaft if abs(shaft) >= np.deg2rad(.01) else complex(np.nan, np.nan)
        projections.append((visit, hz, len(samples), mac, len(measured), abs(projected),
                            np.rad2deg(abs(shaft)), np.rad2deg(shaft_residual),
                            gain.real, gain.imag))
        for (member, stations, *_), start, end in zip(sections, lengths, lengths[1:]):
            records.extend((visit, hz, member, station, value, cross, expected * abs(coefficient), error)
                           for station, value, cross, expected, error in
                           zip(stations, aligned[start:end], quadrature[start:end],
                               shape[start:end], fit_error[start:end]))

    if not results:
        raise ValueError("No visits had enough resolved centerline profiles")
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "mode-shape-stations.csv",
              ("visit", "hz", "member", "station_mm", "measured_normal_mm",
               "measured_quadrature_mm", "scaled_theory_normal_mm", "phase_fit_rms_mm"), records)
    write_csv(output / "modal-response.csv",
              ("visit", "hz", "phases", "mac", "stations", "projection_rms_mm",
               "shaft_deg_peak", "shaft_fit_rms_deg", "gain_real_mm_per_rad", "gain_imag_mm_per_rad"),
              projections)
    write_csv(output / "mode-shape-summary.csv",
              ("hz", "mac", "valid_stations", "median_fit_rms_mm",
               "measured_rms_mm", "mode_projection_rms_mm"),
              ((hz, mac, np.count_nonzero(np.isfinite(aligned)), np.nanmedian(error),
                np.sqrt(np.nanmean(aligned**2 + quadrature**2)),
                amplitude * np.sqrt(np.mean(shape[np.isfinite(aligned)]**2)))
               for hz, amplitude, mac, aligned, quadrature, error in results))
    if response_only:
        return
    columns = 3 if len(results) >= 6 else 1
    rows = (len(results) + columns - 1) // columns
    figure = Figure(figsize=(13 if columns == 3 else 8.9, 3.1 * rows), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(rows, columns, squeeze=False).ravel()
    for axis in axes[len(results):]:
        axis.set_visible(False)
    for ax, (hz, amplitude, mac, aligned, _, _) in zip(axes, results):
        for member, (x, y, dx, dy) in enumerate(model):
            ax.plot(x, y, color="#c6cdd3", lw=1.1, ls="--", label="Rest geometry" if member == 0 else None)
            ax.plot(x + amplitude * dx, y + amplitude * dy,
                    color="#244267", lw=2, label="Theory, scaled once per visit" if member == 0 else None)
        for section, start, end in zip(sections, lengths, lengths[1:]):
            member, station, *_ = section
            displacement = aligned[start:end]
            if member == 0:
                x, y = station, displacement
            else:
                x = np.full(len(station), model[member][0][0]) + displacement
                y = station * (1 if member == 1 else -1)
            ax.scatter(x[::2], y[::2], color="#c35a25", s=10, zorder=3,
                       label="Measured transverse motion" if start == 0 else None)
        ax.set(title=f"{hz:.3f} Hz drive  |  MAC {mac:.2f}  |  {np.isfinite(aligned).sum()} stations",
               ylabel="Y (mm)", aspect="equal", xlim=(-12, 310), ylim=(-115, 118))
        ax.grid(alpha=.13)
    axes[0].legend(loc="upper right", frameon=False, fontsize=8)
    figure.supxlabel("X from shaft (mm)")
    figure.suptitle(f"Case {case} · Mode {mode} at {natural_hz:.3f} Hz · True-scale displacement")
    figure.savefig(output / "mode-shape-overlay.png", dpi=190)

    profiles_figure = Figure(figsize=(11, 2.6 * len(results)), layout="constrained")
    FigureCanvasAgg(profiles_figure)
    axes = profiles_figure.subplots(len(results), 3, squeeze=False, sharex="col")
    for row, (hz, amplitude, _, aligned, quadrature, _) in enumerate(results):
        for member, (x, y, dx, dy) in enumerate(model):
            ax = axes[row, member]
            ax.plot(x if member == 0 else abs(y), amplitude * (dy if member == 0 else dx),
                    color="#244267", label="Scaled theory")
            for section, start, end in zip(sections, lengths, lengths[1:]):
                if section[0] == member:
                    station = section[1]
                    ax.scatter(station, aligned[start:end], color="#c35a25", s=9, label="Measured in phase")
                    ax.scatter(station, quadrature[start:end], color="#728091", s=8,
                               marker="x", label="Measured in quadrature")
            ax.axhline(0, color="#c6cdd3", lw=.8)
            ax.grid(alpha=.13)
            if member == 0:
                ax.set_ylabel(f"{hz:.3f} Hz\nDisplacement (mm)")
            if row == 0:
                ax.set_title(("Main beam", "+Y flange", "−Y flange")[member])
            if row == len(results) - 1:
                ax.set_xlabel("Distance from shaft (mm)" if member == 0 else "Distance from hub (mm)")
    handles, labels = axes[0, 1].get_legend_handles_labels()
    profiles_figure.legend(handles, labels, loc="outside upper center", ncols=3, frameon=False)
    profiles_figure.savefig(output / "mode-shape-profiles.png", dpi=190)



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--shaft-center", type=float, nargs=2, required=True)
    parser.add_argument("--stripe-radius-mm", type=float)
    views = parser.add_mutually_exclusive_group()
    views.add_argument("--raw", action="store_true", help="Plot individual phases without modeled corrections")
    views.add_argument("--response-only", action="store_true", help="Save the modal response and station CSVs")
    parser.add_argument("--hub", type=float, nargs=2, required=True, help="Locked flange hub pixel position")
    parser.add_argument("--beam-end", type=float, nargs=2, required=True, help="Free beam end pixel position")
    parser.add_argument("--shaft-tracker", choices=("marker", "spokes"), default="marker")
    parser.add_argument("--band", type=float, nargs=2, metavar=("LOW_HZ", "HIGH_HZ"))
    parser.add_argument("--robust-tracking", action="store_true",
                        help="Reject isolated centerline jumps and fit well-spaced usable phases")
    parser.add_argument("--search-px", type=int, default=24, help="Maximum transverse tracking distance in pixels")
    parser.add_argument("--mode", type=int, choices=range(1, 6), default=1)
    args = parser.parse_args()
    if args.search_px < 1:
        parser.error("--search-px must be positive")
    if not args.raw and (args.stripe_radius_mm is None or args.stripe_radius_mm <= 0):
        parser.error("--stripe-radius-mm is required and must be positive for the mode overlay")
    run(args)


if __name__ == "__main__":
    main()
