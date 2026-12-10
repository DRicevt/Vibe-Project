"""Collect phase-stepped strobe images using the controller's USB protocol."""
import argparse
import csv
import json
import sys
import time
from pathlib import Path

import cv2
import numpy as np
import serial

from .capture_preview import open_preview

WINDOW = "Stroboscope - Esc to stop"


def command(port, line):
    port.write((line + "\n").encode("ascii"))
    for _ in range(8):
        response = port.readline().decode("ascii").strip()
        if response.startswith("STATE "):
            return json.loads(response[6:])
        if response.startswith("ERR"):
            raise RuntimeError(f"{line}: {response}")
    raise TimeoutError(f"No controller response to {line}")


def orange_mask(frame):
    hsv = cv2.cvtColor(frame, cv2.COLOR_BGR2HSV)
    return cv2.inRange(hsv, (0, 65, 95), (38, 255, 255))


def blue_tip_centers(frame, positions, radius=36):
    """Track blue tip targets within windows centered on their reference positions."""
    centers = []
    for x, y in np.rint(positions).astype(int):
        left, top = max(0, x - radius), max(0, y - radius)
        if not (0 <= x < frame.shape[1] and 0 <= y < frame.shape[0]):
            raise ValueError("Blue tip target is outside the frame")
        patch = frame[top:y + radius + 1, left:x + radius + 1]
        hsv = cv2.cvtColor(patch, cv2.COLOR_BGR2HSV)
        mask = cv2.inRange(hsv, (86, 65, 30), (135, 255, 255))
        moments = cv2.moments(mask, binaryImage=True)
        if moments["m00"] < 15:
            raise ValueError("Blue tip target is unresolved")
        centers.append((left + moments["m10"] / moments["m00"],
                        top + moments["m01"] / moments["m00"]))
    return np.array(centers)


def capture(camera, port, duration, label, preview, require_image=True, retry=0., blue_marker=False,
            blue_tips=None, blue_tip_radius=36, shaft_window=None, fixed_tips=False):
    deadline = time.monotonic() + duration
    retry_deadline = deadline + retry
    next_ping = 0
    best = None
    best_score = -1
    best_rank = (-1, -1)
    while time.monotonic() < deadline or (best is None and time.monotonic() < retry_deadline):
        now = time.monotonic()
        if now >= next_ping:
            command(port, "PING")
            next_ping = now + .65
        ok, frame = camera.read()
        if not ok:
            raise RuntimeError("Capture card stopped returning frames")
        sample = frame[::3, ::3]
        mask = orange_mask(sample)
        orange_pixels = cv2.countNonZero(mask)
        score = orange_pixels * 5
        score += int(np.count_nonzero(sample.max(axis=2) > 55))
        color_bars = (np.median(frame[::16, ::16].astype(float).std(axis=0)) < 2
                      and np.mean(sample.max(axis=2) > 180) > .4)
        mid = mask.shape[1] // 2
        lit_tips = fixed_tips or min(cv2.countNonZero(mask[:, :mid]),
                       cv2.countNonZero(mask[:, mid:])) >= 12
        if blue_tips is not None:
            try:
                blue_tip_centers(frame, blue_tips, radius=blue_tip_radius)
                lit_tips = True
            except ValueError:
                lit_tips = False
        marker_pixels = 0
        if blue_marker:
            blue, _, red = cv2.split(sample.astype(np.int16))
            hsv = cv2.cvtColor(sample, cv2.COLOR_BGR2HSV)
            blue_mask = cv2.inRange(hsv, (78, 32, 50), (135, 255, 255))
            shaft_pixels = (blue_mask != 0) & (blue - red >= 24)
            if blue_tips is not None:
                radius = (blue_tip_radius + 2) // 3
                for x, y in np.asarray(blue_tips) // 3:
                    shaft_pixels[max(0, y - radius):y + radius + 1,
                                 max(0, x - radius):x + radius + 1] = False
            if shaft_window is not None:
                x, y, radius = np.asarray(shaft_window) // 3
                shaft_pixels = shaft_pixels[max(0, y - radius):y + radius + 1,
                                            max(0, x - radius):x + radius + 1]
            marker_pixels = int(np.count_nonzero(shaft_pixels))
        rank = (marker_pixels, score)
        if not color_bars and lit_tips and (not blue_marker or marker_pixels >= 9) and rank > best_rank:
            best_rank = rank
            best, best_score = frame, score
        if preview:
            display = (frame if best is None else best).copy()
            cv2.putText(display, label, (18, 45), cv2.FONT_HERSHEY_SIMPLEX,
                        1, (100, 255, 255), 2, cv2.LINE_AA)
            cv2.imshow(WINDOW, display)
            if cv2.waitKey(1) & 255 == 27:
                raise KeyboardInterrupt
    if require_image and best is None:
        raise RuntimeError("No valid camera image arrived; check HDMI feed")
    return best, best_score


def save(path, frame):
    if not cv2.imwrite(str(path), frame):
        raise OSError(f"Could not save {path}")


def run(args):
    args.output.mkdir(parents=True, exist_ok=False)
    backend = {"win32": cv2.CAP_DSHOW, "darwin": cv2.CAP_AVFOUNDATION}
    camera = cv2.VideoCapture(args.camera, backend.get(sys.platform, cv2.CAP_ANY))
    if not camera.isOpened():
        raise RuntimeError("Could not open the capture card")
    if sys.platform == "win32":
        camera.set(cv2.CAP_PROP_FOURCC, cv2.VideoWriter_fourcc(*"MJPG"))
    camera.set(cv2.CAP_PROP_FRAME_WIDTH, args.resolution[0])
    camera.set(cv2.CAP_PROP_FRAME_HEIGHT, args.resolution[1])
    camera.set(cv2.CAP_PROP_FPS, 30)
    preview = not args.no_preview
    blue_tips = getattr(args, "blue_tips", None)
    blue_tip_radius = getattr(args, "blue_tip_radius", 36)
    shaft_window = getattr(args, "shaft_window", None)
    fixed_tips = getattr(args, "fixed_tips", None) is not None
    amplitudes = getattr(args, "visit_amplitudes", None) or [args.amplitude] * len(args.frequencies)
    try:
        if preview:
            bounds = open_preview(WINDOW, np.zeros((620, 1100, 3), dtype=np.uint8), args.preview)
            if bounds:
                print(f"Full-screen preview monitor bounds: {bounds}", flush=True)
        with serial.Serial(args.port, 115200, timeout=.35) as port:
            try:
                command(port, "STOP")
                command(port, "LIGHT 1")
                frame, _ = capture(camera, port, 10, "Stationary reference | waiting for HDMI",
                                   preview, blue_marker=args.blue_marker, blue_tips=blue_tips,
                                   blue_tip_radius=blue_tip_radius, shaft_window=shaft_window, fixed_tips=fixed_tips)
                save(args.output / "reference.png", frame)
                print(f"Captured video: {frame.shape[1]} x {frame.shape[0]}", flush=True)
                command(port, "LIGHT 0")
                with (args.output / "frames.csv").open("w", newline="") as metadata:
                    writer = csv.writer(metadata)
                    writer.writerow(["hz", "command_deg", "phase_start_deg", "phase_deg",
                                     "width_ms", "frame", "score"])
                    for index, (frequency, amplitude) in enumerate(zip(args.frequencies, amplitudes)):
                        width = min(args.width, 45 / frequency)
                        for step in range(args.phases):
                            phase = step * 360 / args.phases
                            state = command(port, f"SET {amplitude} {frequency} {phase} 0 {width:.3f} 1")
                            label = f"{frequency:g} Hz | {phase:g} deg | {amplitude:g} deg shaft command"
                            if step == 0:
                                if not state["running"]:
                                    command(port, "START")
                                capture(camera, port, max(1.6, 8/frequency, args.settle),
                                        label + " | settling", preview, require_image=False)
                            capture(camera, port, max(.13, 1.1/frequency),
                                    label, preview, require_image=False)
                            frame, score = capture(camera, port, max(args.phase_dwell, 3/frequency),
                                                   label, preview,
                                                   require_image=False, retry=args.phase_retry,
                                                   blue_marker=args.blue_marker, blue_tips=blue_tips,
                                                   blue_tip_radius=blue_tip_radius, shaft_window=shaft_window, fixed_tips=fixed_tips)
                            if frame is None:
                                print(f"No illuminated frame at {frequency:g} Hz, {phase:g} deg", flush=True)
                                continue
                            name = f"f{index:03d}_p{step:02d}.png"
                            save(args.output / name, frame)
                            mid = (state["phase"] + .18 * state["width"] * state["frequency"]) % 360
                            writer.writerow([state["frequency"], state["amplitude"],
                                             state["phase"], mid, state["width"], name, score])
                            metadata.flush()
                        print(f"Captured {frequency:g} Hz", flush=True)
            finally:
                print("Controller stopped:", not command(port, "STOP")["running"], flush=True)
    finally:
        camera.release()
        cv2.destroyAllWindows()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("frequencies", type=float, nargs="+")
    parser.add_argument("--port", default="COM10")
    parser.add_argument("--camera", type=int, default=0)
    parser.add_argument("--amplitude", type=float, default=.9)
    parser.add_argument("--resolution", type=int, nargs=2, default=(1920, 1080),
                        metavar=("WIDTH", "HEIGHT"))
    parser.add_argument("--width", type=float, default=1.)
    parser.add_argument("--settle", type=float, default=0.)
    parser.add_argument("--phase-dwell", type=float, default=.7)
    parser.add_argument("--phase-retry", type=float, default=4.)
    parser.add_argument("--phases", type=int, default=8)
    parser.add_argument("--blue-marker", action="store_true",
                        help="Prefer frames that illuminate the blue shaft marker")
    parser.add_argument("--preview", type=int, nargs="*", metavar="PIXEL",
                        help="Use X Y to override automatic placement with a windowed preview")
    parser.add_argument("--no-preview", action="store_true", help="Run without a preview window")
    args = parser.parse_args()
    if not all(0.05 <= f <= 160 for f in args.frequencies):
        parser.error("Frequencies must be within the tested range of 0.05 to 160 Hz")
    if not .1125 <= args.amplitude <= 1.125 or not .05 <= args.width <= 1:
        parser.error("Use at most 1.125 degrees and a 0.05 to 1 ms pulse")
    if args.preview and len(args.preview) != 2:
        parser.error("--preview accepts either no coordinates or X Y")
    if args.phase_dwell <= 0 or args.phase_retry < 0:
        parser.error("Phase dwell must be positive and retry time nonnegative")
    if args.phases < 4:
        parser.error("At least four phases are required")
    run(args)


if __name__ == "__main__":
    main()
