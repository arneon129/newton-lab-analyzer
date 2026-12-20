"""Command-line interface: ``newton-lab data.csv``."""

from __future__ import annotations

import argparse
import sys

from .core import analyze, load_csv


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="newton-lab",
        description=(
            "Analyze an inclined-track Newton's second law experiment: "
            "estimate cart mass, incline angle, and friction from "
            "acceleration vs. hanging-mass data."
        ),
    )
    parser.add_argument(
        "csv",
        help="CSV with columns mass_kg,acceleration_m_s2,direction (up/down)",
    )
    parser.add_argument("--g", type=float, default=9.81, help="gravity (default 9.81)")
    args = parser.parse_args(argv)
    try:
        result = analyze(load_csv(args.csv), g=args.g)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    print(f"Cart mass M      : {result.cart_mass_kg:.3f} kg")
    print(f"Incline angle    : {result.incline_degrees:.2f} degrees")
    print(f"Friction Ff      : {result.friction_n:.4f} N")
    print(
        f"Fit R^2 (up/down): {result.up_fit.r_squared:.4f} / "
        f"{result.down_fit.r_squared:.4f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
