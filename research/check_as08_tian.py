"""Check the Tian 2019 free-fluid equilibrium mass basis.

This compiles the production baseline arithmetic and a candidate correction
against the local water mass invariant. It is a formula-level harness, not an
ASPECT/deal.II integration test or validation of the Tian polynomials.
"""
from pathlib import Path
import subprocess
import tempfile
import urllib.request

SHA = "540a201c460759e160968bfc03323db8e7b76367"
ROOT = f"https://raw.githubusercontent.com/geodynamics/aspect/{SHA}/"


def read(path):
    with urllib.request.urlopen(ROOT + path, timeout=40) as response:
        return response.read().decode()


source = read("source/material_model/reaction_model/tian2019_solubility.cc")
baseline_expression = (
    "melt_fractions = std::max(in.composition[q][bound_fluid_idx] "
    "+ mass_frac_porosity - average_eq_bound_water_content, 0.0);"
)
assert baseline_expression in source, "Pinned upstream Tian expression changed"

cpp = r"""
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>

double baseline(double bound, double free, double equilibrium_bound)
{
  return std::max(bound + free - equilibrium_bound, 0.0);
}

double corrected(double bound, double free, double equilibrium_bound)
{
  const double total_water = bound * (1.0 - free) + free;
  return std::max((total_water - equilibrium_bound) /
                  (1.0 - equilibrium_bound), 0.0);
}

double total_water(double bound, double free)
{
  return bound * (1.0 - free) + free;
}

double bound_after_reaction(double conserved_water, double free)
{
  return (conserved_water - free) / (1.0 - free);
}

bool close(double a, double b, double tolerance = 1e-12)
{
  return std::abs(a - b) <= tolerance * std::max({1.0, std::abs(a), std::abs(b)});
}

void check_case(const char *name, double bound, double free,
                double equilibrium_bound)
{
  const double water = total_water(bound, free);
  const double old_target = baseline(bound, free, equilibrium_bound);
  const double new_target = corrected(bound, free, equilibrium_bound);
  const double old_residual =
    total_water(equilibrium_bound, old_target) - water;
  const double new_residual =
    total_water(equilibrium_bound, new_target) - water;

  std::cout << name
            << ": total=" << water
            << ", baseline_target=" << old_target
            << ", corrected_target=" << new_target
            << ", baseline_equilibrium_residual=" << old_residual
            << ", corrected_equilibrium_residual=" << new_residual << '\n';

  if (water >= equilibrium_bound)
    assert(std::abs(new_residual) < 1e-12);
  else
    assert(close(new_target, 0.0));
  if (bound == equilibrium_bound)
    assert(close(new_target, free));
}

int main()
{
  std::cout << std::setprecision(12);

  // Same values as the existing tian_water_mass_conservation regression:
  // 11 wt% bound water, no initial free fluid, and 10 wt% equilibrium bound water.
  const double bound = 0.11;
  const double free = 0.0;
  const double equilibrium_bound = 0.10;
  const double water = total_water(bound, free);
  const double old_target = baseline(bound, free, equilibrium_bound);
  const double new_target = corrected(bound, free, equilibrium_bound);

  check_case("dry dehydration", bound, free, equilibrium_bound);
  check_case("mixed-phase dehydration", 0.11, 0.02, 0.10);
  check_case("already at equilibrium", 0.10, 0.03, 0.10);
  check_case("hydration", 0.02, 0.05, 0.04);
  check_case("insufficient water for saturation", 0.02, 0.0, 0.04);

  assert(close(old_target, 0.01));
  assert(close(new_target, 1.0 / 90.0));

  // A full reaction update should put the solid at its equilibrium bound
  // content immediately when the equilibrium target is mass-consistent.
  const double old_bound_after =
    bound_after_reaction(water, old_target);
  const double new_bound_after =
    bound_after_reaction(water, new_target);
  std::cout << "one full update: baseline_bound=" << old_bound_after
            << ", corrected_bound=" << new_bound_after << '\n';
  assert(!close(old_bound_after, equilibrium_bound, 1e-6));
  assert(close(new_bound_after, equilibrium_bound));

  // Both updates conserve total water because the reaction implementation
  // recomputes bound water from the conserved total. The baseline target is
  // nevertheless inconsistent with the requested equilibrium composition.
  assert(close(total_water(old_bound_after, old_target), water));
  assert(close(total_water(new_bound_after, new_target), water));

  // With repeated full substeps, the baseline approaches the same endpoint.
  // This explains why the existing multi-substep endpoint test alone does not
  // expose the one-step equilibrium-target discrepancy.
  double repeated_bound = bound;
  double repeated_free = free;
  for (unsigned int step = 0; step < 10; ++step)
    {
      const double target =
        baseline(repeated_bound, repeated_free, equilibrium_bound);
      repeated_free = target;
      repeated_bound = bound_after_reaction(water, repeated_free);
    }
  std::cout << "10 baseline substeps: bound=" << repeated_bound
            << ", free=" << repeated_free << '\n';
  assert(close(repeated_bound, equilibrium_bound, 1e-8));
  assert(close(repeated_free, new_target, 1e-8));

  // With a partial reaction fraction, the equilibrium target changes the
  // relaxation trajectory while total water remains conserved.
  const double fraction = 0.5;
  const double old_half_free =
    free + fraction * (old_target - free);
  const double new_half_free =
    free + fraction * (new_target - free);
  std::cout << "half update: baseline_free=" << old_half_free
            << ", corrected_free=" << new_half_free << '\n';
  assert(close(old_half_free, 0.005));
  assert(close(new_half_free, 1.0 / 180.0));

  // At full equilibrium, the corrected mass fraction converts to the
  // reference porosity reported by tian_water_mass_conservation.prm.
  const double solid_density = 3000.0;
  const double fluid_density = 1000.0;
  const double equilibrium_porosity =
    solid_density * new_target /
    (fluid_density + (solid_density - fluid_density) * new_target);
  std::cout << "equilibrium porosity=" << equilibrium_porosity << '\n';
  assert(close(equilibrium_porosity, 0.0326086956521739, 1e-10));

  std::cout << "AS-08 PASS: 5 states, one-step and partial-step checks, "
               "mass-balance controls\n";
}
"""

with tempfile.TemporaryDirectory() as directory:
    root = Path(directory)
    test_source = root / "as08_tian.cc"
    executable = root / "as08_tian"
    test_source.write_text(cpp)
    subprocess.run(
        ["c++", "-std=c++17", "-O2", "-Wall", str(test_source), "-o", str(executable)],
        check=True,
    )
    subprocess.run([str(executable)], check=True)
