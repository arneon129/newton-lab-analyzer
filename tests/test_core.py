import math

import pytest

from newton_lab.core import analyze, fit_line, load_csv

G = 9.81
TRUE_M = 0.62
TRUE_THETA = math.radians(2.2)
TRUE_FF = 0.034


def synthetic_rows():
    rows = []
    for m in (0.010, 0.015, 0.020, 0.025, 0.030, 0.040, 0.050):
        a_down = (m * G - TRUE_M * G * math.sin(TRUE_THETA) + TRUE_FF) / (TRUE_M + m)
        a_up = (m * G - TRUE_M * G * math.sin(TRUE_THETA) - TRUE_FF) / (TRUE_M + m)
        rows.append((m, a_down, "down"))
        rows.append((m, a_up, "up"))
    return rows


def test_fit_line_recovers_slope_and_intercept():
    fit = fit_line([0.0, 1.0, 2.0, 3.0], [1.0, 3.0, 5.0, 7.0])
    assert fit.slope == pytest.approx(2.0)
    assert fit.intercept == pytest.approx(1.0)
    assert fit.r_squared == pytest.approx(1.0)
    assert fit.x_intercept == pytest.approx(-0.5)


def test_fit_line_rejects_bad_input():
    with pytest.raises(ValueError):
        fit_line([1.0], [2.0])
    with pytest.raises(ValueError):
        fit_line([1.0, 1.0], [2.0, 3.0])


def test_analyze_recovers_physical_quantities():
    result = analyze(synthetic_rows())
    assert result.cart_mass_kg == pytest.approx(TRUE_M, rel=0.05)
    assert result.incline_degrees == pytest.approx(2.2, abs=0.3)
    assert result.friction_n == pytest.approx(TRUE_FF, abs=0.01)


def test_analyze_requires_both_directions():
    with pytest.raises(ValueError):
        analyze([(0.01, 0.1, "up"), (0.02, 0.2, "up")])


def test_load_csv(tmp_path):
    path = tmp_path / "data.csv"
    path.write_text(
        "mass_kg,acceleration_m_s2,direction\n0.02,0.10,down\n0.03,-0.05,up\n",
        encoding="utf-8",
    )
    assert load_csv(path) == [(0.02, 0.10, "down"), (0.03, -0.05, "up")]


def test_load_csv_rejects_bad_direction(tmp_path):
    path = tmp_path / "data.csv"
    path.write_text(
        "mass_kg,acceleration_m_s2,direction\n0.02,0.10,sideways\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError):
        load_csv(path)
