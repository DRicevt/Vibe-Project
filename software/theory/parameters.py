"""Read confirmed specimen and optional response inputs in SI units."""
from dataclasses import dataclass
import json
import math


def number(value, name, minimum=0.0, *, inclusive=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"Supply {name} as a number in the stated SI units.")
    if not math.isfinite(value) or value < minimum or (value == minimum and not inclusive):
        rule = "at least" if inclusive else "greater than"
        raise ValueError(f"{name} must be finite and {rule} {minimum}.")
    return float(value)


@dataclass(frozen=True)
class Response:
    force_x_m: float
    sensor_x_m: tuple[float, ...]
    start_hz: float
    stop_hz: float
    points: int
    force_amplitude_n: float | None


@dataclass(frozen=True)
class Specimen:
    length_m: float
    width_m: float
    thickness_m: float
    density_kg_m3: float
    youngs_modulus_pa: float
    response: Response | None = None

    @property
    def mass_per_length(self):
        return self.density_kg_m3 * self.width_m * self.thickness_m

    @property
    def bending_rigidity(self):
        return self.youngs_modulus_pa * self.width_m * self.thickness_m**3 / 12


def read_specimen(path):
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(data, dict) or data.get("specimen") != "uniform_rectangular_cantilever":
        raise ValueError("This model requires a confirmed uniform rectangular cantilever.")
    fields = ("length_m", "width_m", "thickness_m", "density_kg_m3", "youngs_modulus_pa")
    values = {name: number(data.get(name), name) for name in fields}
    response = data.get("response")
    if response is None:
        return Specimen(**values)
    if not isinstance(response, dict):
        raise ValueError("response must be an object or null.")
    sensors = response.get("sensor_x_m")
    if not isinstance(sensors, list) or not sensors:
        raise ValueError("sensor_x_m must be a nonempty list.")
    force_x = number(response.get("force_x_m"), "force_x_m", inclusive=True)
    sensor_x = tuple(number(x, "sensor_x_m", inclusive=True) for x in sensors)
    if max(force_x, *sensor_x) > values["length_m"]:
        raise ValueError("Force and sensor stations must lie within the beam span.")
    start = number(response.get("start_hz"), "start_hz", inclusive=True)
    stop = number(response.get("stop_hz"), "stop_hz")
    points = response.get("points")
    if stop <= start or type(points) is not int or points < 2:
        raise ValueError("Require stop_hz > start_hz and at least two sweep points.")
    amplitude = response.get("force_amplitude_n")
    if amplitude is not None:
        amplitude = number(amplitude, "force_amplitude_n")
    return Specimen(**values, response=Response(force_x, sensor_x, start, stop, points, amplitude))
