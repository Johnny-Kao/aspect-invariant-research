"""Run full ASPECT Tian reaction cases across composition and state boundaries.

The script reuses the registered tian_water_mass_conservation test with generated
parameter variants. It runs the patched ASPECT executable through CTest, asks the
test harness to write candidate references only in the disposable CI checkout,
and independently checks total water mass using each case's densities.
"""
from __future__ import annotations

import csv
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

ROOT = Path.cwd()
ASPECT = ROOT / "aspect"
TEST = ASPECT / "tests" / "tian_water_mass_conservation.prm"
BUILD = ASPECT / "build"
OUTPUT = BUILD / "tests" / "output-tian_water_mass_conservation"
EVIDENCE = BUILD / "as08-matrix"
EVIDENCE.mkdir(parents=True, exist_ok=True)

# Each tuple: name, initial solid-bound water, initial volume porosity,
# solid/fluid density, pressure in GPa, temperature in K, rock fractions
CASES = [
    ("peridotite_below_cutoff", .11, 0.00, 3000, 1000, 9.9, 500, (1, 0, 0, 0)),
    ("peridotite_above_cutoff", .11, 0.03, 3500, 1500, 10.1, 1000, (1, 0, 0, 0)),
    ("gabbro_below_cutoff", .08, 0.00, 3000, 1000, 25.9, 500, (0, 1, 0, 0)),
    ("gabbro_above_cutoff", .08, 0.07, 3200, 1200, 26.1, 1000, (0, 1, 0, 0)),
    ("morb_below_cutoff", .09, 0.02, 3000, 1000, 15.9, 800, (0, 0, 1, 0)),
    ("morb_above_cutoff", .09, 0.15, 2800, 900, 16.1, 1500, (0, 0, 1, 0)),
    ("sediment_below_cutoff", .06, 0.00, 3000, 1000, 49.9, 500, (0, 0, 0, 1)),
    ("sediment_above_cutoff", .06, 0.10, 3400, 1400, 50.1, 1200, (0, 0, 0, 1)),
    ("peridotite_morb_mix", .11, 0.05, 3000, 1000, 5.0, 1000, (.5, 0, .5, 0)),
    ("gabbro_sediment_mix", .08, 0.20, 3500, 1500, 30.0, 1300, (0, .5, 0, .5)),
    ("four_lithology_mix", .10, 0.12, 3200, 1200, 55.0, 1500, (.25, .25, .25, .25)),
    ("near_zero_pressure_low_temperature", .04, 0.01, 2500, 800, 0.0, 350, (.4, .3, .2, .1)),
    ("near_zero_pressure_high_temperature", .04, 0.25, 2500, 800, 0.0, 1800, (.4, .3, .2, .1)),
    ("mixed_lithology_nonzero_porosity", .12, 0.30, 3600, 1600, 12.0, 700, (.2, .3, .3, .2)),
]


def total_water(bound: float, phi: float, rho_s: float, rho_f: float) -> float:
    bulk_density = (1.0 - phi) * rho_s + phi * rho_f
    return (bound * (1.0 - phi) * rho_s + phi * rho_f) / bulk_density


def numeric_rows(path: Path) -> list[list[float]]:
    rows = []
    for line in path.read_text().splitlines():
        fields = line.split()
        if not fields or line.lstrip().startswith("#"):
            continue
        try:
            rows.append([float(value) for value in fields])
        except ValueError:
            continue
    return rows


original = TEST.read_text()
results_path = EVIDENCE / "matrix-results.csv"
try:
    with results_path.open("w", newline="") as result_file:
        writer = csv.writer(result_file)
        writer.writerow([
            "case", "pressure_gpa", "temperature_K", "initial_porosity",
            "initial_bound", "final_porosity", "final_bound",
            "initial_total_water", "final_total_water", "absolute_error",
        ])

        for name, bound, phi, rho_s, rho_f, pressure, temperature, rocks in CASES:
            p, gabbro, morb, sediment = rocks
            expression = "; ".join(
                [f"{phi:.17g}", f"{bound:.17g}",
                 f"{p:.17g}", f"{gabbro:.17g}", f"{morb:.17g}", f"{sediment:.17g}"]
            )
            overrides = f"""

# Generated AS-08 matrix case: {name}
set End time = 10
set Maximum time step = 10
set Surface pressure = {pressure:.17g}e9

subsection Initial composition model
  subsection Function
    set Function constants = initial_porosity={phi:.17g}, initial_bound_water={bound:.17g}
    set Function expression = {expression}
  end
end

subsection Initial temperature model
  subsection Function
    set Function expression = {temperature:.17g}
  end
end
subsection Boundary temperature model
  subsection Initial temperature
    set Maximal temperature = {temperature:.17g}
    set Minimal temperature = {temperature:.17g}
  end
end

subsection Material model
  subsection Reactive Fluid Transport Model
    set Reference fluid density = {rho_f:.17g}
    set Fluid reaction time scale for operator splitting = 10
  end
  subsection Simpler model
    set Reference density = {rho_s:.17g}
  end
end
"""
            TEST.write_text(original + overrides)
            env = os.environ.copy()
            env["ASPECT_GENERATE_REFERENCE_OUTPUT"] = "1"
            env["ASPECT_SOURCE_DIR"] = str(ASPECT)
            subprocess.run(
                ["ctest", "--test-dir", str(BUILD),
                 "-R", "^tian_water_mass_conservation$", "--output-on-failure"],
                cwd=ASPECT, env=env, check=True,
            )

            rows = numeric_rows(OUTPUT / "statistics")
            if not rows:
                raise SystemExit(f"{name}: no numeric statistics rows produced")
            final = rows[-1]
            final_phi, final_bound = final[18], final[21]
            initial_total = total_water(bound, phi, rho_s, rho_f)
            final_total = total_water(final_bound, final_phi, rho_s, rho_f)
            error = abs(final_total - initial_total)
            print(
                f"{name}: P={pressure:g} GPa T={temperature:g} K "
                f"phi {phi:.8g}->{final_phi:.8g}, "
                f"bound {bound:.8g}->{final_bound:.8g}, "
                f"water error={error:.3e}"
            )
            if not all(math.isfinite(x) for x in (final_phi, final_bound, final_total)):
                raise SystemExit(f"{name}: non-finite state")
            if not 0.0 <= final_phi < 1.0:
                raise SystemExit(f"{name}: invalid final porosity {final_phi}")
            if not 0.0 <= final_bound <= 1.0:
                raise SystemExit(f"{name}: invalid final bound-water fraction {final_bound}")
            if error > 2e-8:
                raise SystemExit(f"{name}: water mass not conserved; error={error}")

            writer.writerow([
                name, pressure, temperature, phi, bound, final_phi, final_bound,
                initial_total, final_total, error,
            ])
            shutil.copy2(
                OUTPUT / "statistics",
                EVIDENCE / f"{name}.statistics",
            )

finally:
    TEST.write_text(original)

print(f"AS-08 native matrix PASS: {len(CASES)} cases; evidence: {results_path}")
