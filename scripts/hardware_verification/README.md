# Hardware verification

Run these commands from the project root with Python 3.10 or newer. Install the dependencies with `python -m pip install -r requirements.txt`.

| Case | Each flange, connection to mass edge | Shaft to locked hub |
|---|---:|---:|
| A | 100 mm | 250 mm |
| B | 100 mm | 100 mm |
| C | 150 mm | 100 mm |

Use the 5.3 g, 10 mm diameter end masses on both sides. Set the geometry before each run and keep the hub locked during acquisition.

## Pilot and acquisition

Use the SKR Pico with the stroboscope firmware and a fixed overhead camera on Windows or macOS. On macOS, grant camera access to the application launching Python when prompted and use the Pico’s `/dev/cu.usbmodem…` port. Disconnect the browser controller and close its camera preview before running capture. Use `python -m serial.tools.list_ports` to find the controller. Frame the whole assembly, with one orange tip target in each half of the image and a blue stripe on the rigid shaft ring. Center each orange target on its end mass. Keep the camera square to the plane of motion so the tip spacing can calibrate pixels to millimeters. Check clearance and actual shaft motion with the low-frequency pilot before using the predicted bands.

```powershell
python -m scripts.hardware_verification.verify plan A
python -m scripts.hardware_verification.verify capture A hardware-data/A-pilot --pilot --port COM10 --camera 0
python -m scripts.hardware_verification.verify capture A hardware-data/A-sweep --sweep --port COM10 --camera 0
```

Replace `COM10` and the camera index with your devices. Select `--frequencies` followed by values in Hz for specific visits. You can repeat a frequency in that list to check repeatability. The default shaft command is 0.225 degrees peak, and capture uses eight strobe phases. For a run with different amplitudes by visit, supply one value per frequency with `--visit-amplitudes`. This verification wrapper accepts commands through 2.4 degrees peak. The firmware reports the command rounded to its microstep increment. Use a fresh run folder each time. Capture saves the stationary reference, illuminated frames, timing metadata, and configuration. The automatic sweep covers nine frequencies around each mode with a relative shaft-drive projection of at least 0.05. The plan also lists the other predicted modes so you can choose additional bands manually.

For a rig with blue tip targets, pass `--blue-tips X1 Y1 X2 Y2` to capture using the approximate target centers in the capture resolution. The positions are saved with the run and used during analysis. Keep the blue shaft stripe separate from both tip windows. For a specimen without colored tip targets, use `--fixed-tips X1 Y1 X2 Y2` with `--shaft-window X Y RADIUS`. The saved tip centers provide stationary landmarks for centerline analysis. Use `--flange-mm` when the actual flange span differs from the nominal case. The capture records the measured span and the mode-shape analysis uses it. For larger motions, use `--blue-tip-radius` during capture and `--search-px` during centerline tracking to widen the tracking windows. Use `--shaft-window X Y RADIUS` to score strobe illumination near the shaft stripe. `--robust-tracking` rejects isolated centerline jumps and permits a fit from the remaining phases when they still cover the cycle.

## Analyze a run

Measure the shaft center in pixels in the run's `reference.png` and measure the radial distance from that center to the blue stripe in millimeters. The numbers below are examples.

```powershell
python -m scripts.hardware_verification.verify analyze hardware-data/A-sweep hardware-data/A-results --shaft-center 960 810 --stripe-radius-mm 37.5
```

`response.csv` reports tip gain and phase relative to the **measured** shaft angle after subtracting the rigid motion from each tip. It also reports the phase count and harmonic-fit residuals for each visit. `response.png` shows the X and Y response gains of both flange tips, X response phase, and the measured shaft amplitude, with dashed lines at the predicted drive targets. `predicted_modes.csv` includes all five natural frequencies and their relative shaft-drive projections. Check `tracking_issues.csv` for rejected frames and visits before interpreting the sweep.

The optical comparison measures the two tip responses. A peak can be weak at those locations even when a mode is driven. Use repeat visits and shaft amplitude to check a candidate peak before matching it to the model. For a mode shape, keep the main beam and both flange centerlines visible throughout the phase-stepped run. The mode-shape analysis tracks transverse motion at stations along those centerlines and removes the measured rigid shaft rotation. Supply the shaft, locked hub, and free beam end pixel coordinates from the same reference frame. For example:

```sh
python -m scripts.hardware_verification.plot_mode_shape hardware-data/B-sweep hardware-data/B-sweep-results --shaft-center 479 544 --stripe-radius-mm 31 --hub 846 543 --beam-end 1625 543 --mode 1
```

Use `--shaft-tracker spokes` for either analysis command when the rigid shaft ring has visible spokes. This estimates shaft rotation from the spoke pattern and leaves the blue marker as the default. Use `--band LOW_HZ HIGH_HZ` with mode-shape analysis to select visits in one drive band.

The overlay plots measured stations over the theoretical assembly shape. Areas obscured by the shaft ring, hub, or tip masses have gaps in the measured series. The profile plot separates in-phase and quadrature motion. The modal assurance criterion (MAC) compares the complex measured response with the theoretical transverse shape at resolved stations. A match in shape alone does not establish the resonant frequency. The same command writes `modal-response.csv` with the complex shape projection divided by the measured shaft angle. Compare repeat visits and use closely spaced frequencies bracketing a peak when fitting a resonance to that response.

To plot the measured centerline of each captured phase at its actual scale, add `--raw` to the mode-shape command. Raw plots use the stationary reference to locate stations and retain rigid rotation. They do not fit a mode or multiply displacement. The separate profiles show transverse displacement in millimeters. A shaft stripe radius is only needed for the modeled overlay.

To create the five individual overlays and a single-row comparison from one run, use `python -m scripts.hardware_verification.plot_mode_comparison RUN` with the same optical landmarks and stripe radius. Use `--band MODE LOW_HZ HIGH_HZ` to define a measured search band for a mode. The command selects the strongest shape match in each band and writes the six PNGs into the run’s `plots` folder. The selected drive frequency may differ from the resonance frequency. Add `--sweep-view` for the orientation and 14 mm visual normalization of the interactive theory sweep. The measured response is normalized independently for display. Use `--displacement --robust-tracking` to generate the station-by-station comparison in millimeters with no display normalization.

## Reused rig code

The acquisition, preview, and shaft-ring tracking code under `stroboscope/` comes from John Felt's [vibrations-project](https://github.com/Drafnic/vibrations-project), revision `12f5c28fd984f4bac233a1e7c3247b6e7c0f63d5`. The controller commands, phase-stepped capture, and firmware are the same. This project's tracking and analysis use separate motor-shaft and flange-hub locations and process both tip coordinates. Firmware and wiring documentation stay in the provided rig repository.
