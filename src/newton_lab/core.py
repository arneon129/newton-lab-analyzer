"""Core calculations for the inclined-track Newton's second law lab.

Model (up the incline is positive, hanging mass ``m``, cart mass ``M``):

* cart moving up:   ``(M + m) a = m g - M g sin(theta) - Ff``
* cart moving down: ``(M + m) a = m g - M g sin(theta) + Ff``

Rearranging gives an exact linear model in the unknowns ``M``,
``C = M g sin(theta)`` and ``Ff``::

    m (g - a) = M a + C - Ff   (moving down)
    m (g - a) = M a + C + Ff   (moving up)

so all three quantities come from one least-squares fit, with no
``m << M`` approximation.  (On the a-m graph this corresponds to the
slope giving ``M`` and the two branch intercepts giving ``theta`` and
``Ff``.)
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path
from statistics import mean

G = 9.81


@dataclass(frozen=True)
class FitResult:
    slope: float
    intercept: float
    r_squared: float

    @property
    def x_intercept(self) -> float:
        """x value where the fitted line crosses y = 0."""
        if self.slope == 0:
            raise ValueError("slope is zero; no x-intercept")
        return -self.intercept / self.slope


def fit_line(xs: list[float], ys: list[float]) -> FitResult:
    """Ordinary least-squares fit of ``y = slope * x + intercept``."""
    if len(xs) != len(ys):
        raise ValueError("xs and ys must have the same length")
    if len(xs) < 2:
        raise ValueError("need at least two points to fit a line")
    x_mean, y_mean = mean(xs), mean(ys)
    sxx = sum((x - x_mean) ** 2 for x in xs)
    if sxx == 0:
        raise ValueError("all x values are identical; cannot fit")
    slope = sum((x - x_mean) * (y - y_mean) for x, y in zip(xs, ys)) / sxx
    intercept = y_mean - slope * x_mean
    ss_tot = sum((y - y_mean) ** 2 for y in ys)
    ss_res = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    r_squared = 1.0 - ss_res / ss_tot if ss_tot else 1.0
    return FitResult(slope=slope, intercept=intercept, r_squared=r_squared)


def load_csv(path: str | Path) -> list[tuple[float, float, str]]:
    """Load ``mass_kg,acceleration_m_s2,direction`` rows from a CSV file.

    ``direction`` is ``up`` or ``down`` (the direction the cart was moving).
    """
    rows: list[tuple[float, float, str]] = []
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        required = {"mass_kg", "acceleration_m_s2", "direction"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"CSV must have columns: {sorted(required)}")
        for line_no, row in enumerate(reader, start=2):
            direction = row["direction"].strip().lower()
            if direction not in {"up", "down"}:
                raise ValueError(f"line {line_no}: direction must be 'up' or 'down'")
            rows.append(
                (float(row["mass_kg"]), float(row["acceleration_m_s2"]), direction)
            )
    if not rows:
        raise ValueError("CSV contains no data rows")
    return rows


@dataclass(frozen=True)
class Analysis:
    cart_mass_kg: float
    incline_degrees: float
    friction_n: float
    up_fit: FitResult
    down_fit: FitResult


def _solve_3x3(matrix: list[list[float]], vector: list[float]) -> list[float]:
    """Solve a 3x3 linear system by Gaussian elimination."""
    rows = [row[:] + [vector[i]] for i, row in enumerate(matrix)]
    for col in range(3):
        pivot = max(range(col, 3), key=lambda r: abs(rows[r][col]))
        if abs(rows[pivot][col]) < 1e-12:
            raise ValueError("data does not determine all three unknowns")
        rows[col], rows[pivot] = rows[pivot], rows[col]
        for r in range(3):
            if r != col:
                factor = rows[r][col] / rows[col][col]
                rows[r] = [v - factor * w for v, w in zip(rows[r], rows[col])]
    return [rows[i][3] / rows[i][i] for i in range(3)]


def analyze(rows: list[tuple[float, float, str]], g: float = G) -> Analysis:
    """Estimate cart mass, incline angle, and friction from lab data."""
    up = [(m, a) for m, a, d in rows if d == "up"]
    down = [(m, a) for m, a, d in rows if d == "down"]
    if len(up) < 2 or len(down) < 2:
        raise ValueError("need at least two 'up' and two 'down' measurements")
    up_fit = fit_line([m for m, _ in up], [a for _, a in up])
    down_fit = fit_line([m for m, _ in down], [a for _, a in down])

    # Exact linear model: m (g - a) = M a + C + s Ff, s = +1 up, -1 down.
    features = []
    targets = []
    for m, a, d in rows:
        features.append([a, 1.0, 1.0 if d == "up" else -1.0])
        targets.append(m * (g - a))
    normal = [
        [sum(f[i] * f[j] for f in features) for j in range(3)] for i in range(3)
    ]
    rhs = [sum(f[i] * t for f, t in zip(features, targets)) for i in range(3)]
    cart_mass, gravity_component, friction = _solve_3x3(normal, rhs)
    if cart_mass <= 0:
        raise ValueError("fitted cart mass must be positive")
    sin_theta = gravity_component / (cart_mass * g)
    if not -1.0 <= sin_theta <= 1.0:
        raise ValueError("data implies |sin(theta)| > 1; check the measurements")
    return Analysis(
        cart_mass_kg=cart_mass,
        incline_degrees=math.degrees(math.asin(sin_theta)),
        friction_n=friction,
        up_fit=up_fit,
        down_fit=down_fit,
    )
