# Structural dynamics theory model

The [assembly theory report](docs/latex/theory.pdf) covers the motor-driven main beam, locked flange hub, opposed arms and end masses. The [course source index](docs/source_index.md) records the relevant notes pages.

## Run the coupled assembly demonstration

Install the dependencies with python -m pip install -r requirements.txt, then run

~~~powershell
python -m software.theory.assembly_model --output assembly-demo.png
~~~

Add --show to open the figure in a window. The script prints modal frequencies and drive participation, checks the harmonic calculation against a direct solution, and saves the first three assembly mode shapes and tip responses. The physical assembly uses a 304 stainless steel main beam and 3D-printed ASA arms and mounts. The example inputs in demo() are synthetic and independent of those material assignments. All calculations for this demonstration are in assembly_model.py.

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
python -m software.theory.run_theory --config specimen.json --order 3 --output theory-output
~~~

Choose a new output directory for each run. The CLI compares orders from one through the selected order and exports the matrices and shapes for the highest order. The response CSV includes signed receptance, magnitude, phase lag, and displacement amplitude when force amplitude is supplied. Natural-frequency rows in the response sweep carry NaN values and break the curves.

The [dimensionless reference figure](figures/reference_mode_shapes.png) can be reproduced without a physical configuration.

~~~powershell
python -m software.theory.run_theory --reference --output theory-output/reference
~~~

## Geometry sweep and hardware verification

```powershell
python -m software.theory.sweep_mode_shapes --interactive
python -m software.theory.sweep_mode_shapes --test-points
python -m software.hardware_verification.verify plan A
```

The [hardware verification guide](software/hardware_verification/README.md) covers the camera and controller setup, pilot capture, frequency sweeps, and comparison with the predicted modes.

