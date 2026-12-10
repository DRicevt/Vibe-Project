# Stroboscopic Verification of a Motor-Driven Beam with Opposed Flange Arms

[Download the AOE 5034 final report](docs/AOE5034_Devon_Rice_Project.pdf).

The experiment compares stroboscopically measured bending shapes with an assumed-modes model for three beam and flange configurations. The controller firmware and wiring are documented in [Felt’s vibrations-project repository](https://github.com/Drafnic/vibrations-project).

## Repository layout

| Folder | Contents |
| --- | --- |
| [Case A](Case%20A/) | Main sweep, initial upper-band sweep, short Mode 4 and Mode 5 runs, and report figures |
| [Case B](Case%20B/) | Reported sweep, stationary reference image, and report figures |
| [Case C](Case%20C/) | Reported repeat sweep, initial sweep used for the capture comparison, and report figures |
| [docs](docs/) | Final report PDF, LaTeX sources in `docs/latex/`, and supporting theory notes |
| [scripts](scripts/) | Case-specific test entry points in `case_a/`, `case_b/`, and `case_c/`, plus shared hardware and theory code |
| [figures](figures/) | Supporting theory plots |
| [tests](tests/) | Numerical model checks |

Each case’s `data/` folder holds the recorded frames, configuration, and available analysis outputs. Its `images/` folder holds the figures used in the paper. Other captures from the original workspace are preserved locally under the Git-ignored `hardware-data/archive/`.

## Build the final report

With LaTeX and `latexmk` installed, run from the repository root:

```sh
cd docs/latex
latexmk -pdf -outdir=../build AOE5034_Devon_Rice_Project.tex
```

The rebuilt PDF is written to `docs/build/`. The project report uses the figures in the three case folders directly. See the [assembly theory report](docs/latex/theory.pdf) and [course source index](docs/source_index.md) for supporting derivations and course references.

## Run the coupled assembly demonstration

Install the dependencies with python -m pip install -r requirements.txt, then run

~~~powershell
python -m scripts.theory.assembly_model --output assembly-demo.png
~~~

Add --show to open the figure in a window. The script prints modal frequencies and drive participation, checks the harmonic calculation against a direct solution, and saves the first three assembly mode shapes and tip responses. The physical assembly uses a 304 stainless steel main beam and 3D-printed ASA arms and mounts. The example inputs in demo() are synthetic and independent of those material assignments. All calculations for this demonstration are in assembly_model.py.

Check the Case B eigenfrequencies directly from the uniform beam equation and the loaded-tip and hub boundary conditions with `python -m scripts.theory.check_loaded_modes`.

## Isolated cantilever verification model

The existing Python CLI runs the [isolated cantilever reference](docs/cantilever_reference.md). Its configuration template applies to that reference. The coupled assembly's derivation and inputs for the future parameter sweep are specified in the assembly report.


### Run the isolated cantilever model

From the repository root with Python 3.10 or newer:

~~~powershell
python -m pip install -r requirements.txt
Copy-Item specimen.template.json specimen.json
~~~

Confirm the specimen is a uniform rectangular beam with an effectively clamped root and free tip. Fill in the free-span length, width, thickness in the transverse bending direction, mass density and Young's modulus. All parameter names give the required SI units. Leave response set to null for modal analysis alone.

For harmonic displacement response, replace null with an object containing force_x_m, sensor_x_m (a list), start_hz, stop_hz, points (an integer of at least two), and force_amplitude_n. The latter may be null for receptance in metres per newton. Force and sensor stations are measured from the clamp and refer to the same transverse direction. Use a calibrated force amplitude for absolute displacement. Each station appears separately in the response CSV.

~~~powershell
python -m scripts.theory.run_theory --config specimen.json --order 3 --output theory-output
~~~

Choose a new output directory for each run. The CLI compares orders from one through the selected order and exports the matrices and shapes for the highest order. The response CSV includes signed receptance, magnitude, phase lag, and displacement amplitude when force amplitude is supplied. Natural-frequency rows in the response sweep carry NaN values and break the curves.

The [dimensionless reference figure](figures/reference_mode_shapes.png) can be reproduced without a physical configuration.

~~~powershell
python -m scripts.theory.run_theory --reference --output theory-output/reference
~~~

## Geometry sweep and hardware verification

```powershell
python -m scripts.theory.sweep_mode_shapes --interactive
python -m scripts.theory.sweep_mode_shapes --test-points
python -m scripts.case_a.run plan
python -m scripts.case_b.run plan
python -m scripts.case_c.run plan
```

The [hardware verification guide](scripts/hardware_verification/README.md) covers the camera and controller setup, pilot capture, frequency sweeps, and comparison with the predicted modes.

