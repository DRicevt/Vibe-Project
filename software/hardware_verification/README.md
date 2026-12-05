# Hardware verification

Run these commands from the project root with Python 3.10 or newer. Install the dependencies with `python -m pip install -r requirements.txt`.

| Case | Each flange, connection to mass edge | Shaft to locked hub |
|---|---:|---:|
| A | 100 mm | 250 mm |
| B | 100 mm | 100 mm |
| C | 150 mm | 100 mm |

Use the 5.3 g, 10 mm diameter end masses on both sides. Set the geometry before each run and keep the hub locked during acquisition.

## Pilot and acquisition

Use the SKR Pico with the stroboscope firmware and a fixed overhead camera on Windows. Disconnect the browser controller and close its camera preview before running capture. Use `python -m serial.tools.list_ports` to find the controller. Frame the whole assembly, with one orange tip target in each half of the image and a blue stripe on the rigid shaft ring. Center each orange target on its end mass. Keep the camera square to the plane of motion so the tip spacing can calibrate pixels to millimeters. Check clearance and actual shaft motion with the low-frequency pilot before using the predicted bands.

```powershell
python -m software.hardware_verification.verify plan A
python -m software.hardware_verification.verify capture A hardware-data/A-pilot --pilot --port COM10 --camera 0
python -m software.hardware_verification.verify capture A hardware-data/A-sweep --sweep --port COM10 --camera 0
```

Replace `COM10` and the camera index with your devices. Select `--frequencies` followed by values in Hz for specific visits. You can repeat a frequency in that list to check repeatability. The default shaft command is 0.225 degrees peak, and capture uses eight strobe phases. Use a fresh run folder each time. Capture saves the stationary reference, illuminated frames, timing metadata, and configuration. The automatic sweep covers nine frequencies around each mode with a relative shaft-drive projection of at least 0.05. The plan also lists the other predicted modes so you can choose additional bands manually.

## Analyze a run

Measure the shaft center in pixels in the run's `reference.png` and measure the radial distance from that center to the blue stripe in millimeters. The numbers below are examples.

```powershell
python -m software.hardware_verification.verify analyze hardware-data/A-sweep hardware-data/A-results --shaft-center 960 810 --stripe-radius-mm 37.5
```

`response.csv` reports tip gain and phase relative to the **measured** shaft angle after subtracting the rigid motion from each tip. It also reports the phase count and harmonic-fit residuals for each visit. `response.png` shows the X and Y response gains of both flange tips, X response phase, and the measured shaft amplitude, with dashed lines at the predicted drive targets. `predicted_modes.csv` includes all five natural frequencies and their relative shaft-drive projections. Check `tracking_issues.csv` for rejected frames and visits before interpreting the sweep.

The optical comparison measures the two tip responses. A peak can be weak at those locations even when a mode is driven. Use repeat visits and shaft amplitude to check a candidate peak before matching it to the model. Full-field experimental mode shapes require additional measurement stations.

## Reused rig code

The acquisition, preview, and shaft-ring tracking code under `stroboscope/` comes from John Felt's [vibrations-project](https://github.com/Drafnic/vibrations-project), revision `12f5c28fd984f4bac233a1e7c3247b6e7c0f63d5`. The controller commands, phase-stepped capture, and firmware are the same. This project's tracking and analysis use separate motor-shaft and flange-hub locations and process both tip coordinates. Firmware and wiring documentation stay in the provided rig repository.
