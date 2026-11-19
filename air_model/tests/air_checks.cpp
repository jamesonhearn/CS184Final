#include "air_chamber.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

void check(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

void near(double actual, double expected, double tolerance, const char* message) {
  check(std::isfinite(actual) && std::abs(actual - expected) <= tolerance, message);
}

void rejects(const std::function<void()>& operation) {
  try {
    operation();
  } catch (const std::invalid_argument&) {
    return;
  }
  throw std::runtime_error("invalid input was not rejected");
}

void solverValidation() {
  AirParams params;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (double bad : {0.0, -1.0, nan, std::numeric_limits<double>::infinity()}) {
    rejects([&] { AirChamber air(params, bad); });
  }
  const std::vector<std::function<void(AirParams&)>> invalid_params = {
      [](AirParams& p) { p.T = 0.0; },
      [](AirParams& p) { p.R = -1.0; },
      [](AirParams& p) { p.p_atm = 0.0; },
      [](AirParams& p) { p.A_out = -1.0; },
      [](AirParams& p) { p.Cd = 1.1; },
      [](AirParams& p) { p.p_fan_max = 0.0; },
      [](AirParams& p) { p.Q_fan_max = -1.0; },
      [](AirParams& p) { p.substeps = 0; },
      [nan](AirParams& p) { p.T = nan; }};
  for (const auto& invalidate : invalid_params) {
    AirParams p;
    invalidate(p);
    rejects([&] { AirChamber air(p, 0.1); });
  }
  AirChamber air(params, 0.1);
  const double mass = air.mass();
  rejects([&] { air.step(0.0, 0.01); });
  rejects([&] { air.step(0.1, -0.01); });
  rejects([&] { air.step(0.1, nan); });
  rejects([&] { air.setOutletArea(-1.0); });
  near(air.mass(), mass, 0.0, "invalid input changed mass");
  near(air.params().A_out, params.A_out, 0.0, "invalid area was committed");
}

void stiffPositiveIntegration() {
  AirParams params;
  params.substeps = 1;
  for (double volume : {1e-8, 0.003, 0.35}) {
    AirChamber air(params, volume);
    for (int i = 0; i < 20; ++i) {
      const AirOutput out = air.step(volume, 0.01);
      check(air.mass() > 0.0 && std::isfinite(air.mass()), "mass is not positive");
      check(out.p_gauge > 0.0 && out.p_gauge < params.p_fan_max,
            "fixed-volume pressure overshot its equilibrium range");
    }
    near(air.massBalanceError(), 0.0, 1e-11, "implicit mass balance failed");
  }
}

void outputConsistency() {
  AirParams p;
  AirChamber air(p, 0.1);
  const double before = air.mass();
  const AirOutput out = air.step(0.1, 0.002);
  const double expected_in = p.rhoAtm() * p.Q_fan_max *
                            std::sqrt(1.0 - out.p_gauge / p.p_fan_max);
  const double expected_out = p.Cd * p.A_out *
                             std::sqrt(2.0 * (air.mass() / 0.1) * out.p_gauge);
  near(out.mdot_in, expected_in, 1e-12, "fan flow is not at returned pressure");
  near(out.mdot_out, expected_out, 1e-12, "outlet flow is not at returned pressure");
  near(air.mass() - before, out.mass_in - out.mass_out, 1e-13,
       "step transfers do not match mass change");
  const AirOutput query = air.step(0.1, 0.0);
  near(query.p_gauge, out.p_gauge, 0.0, "zero-time query changed pressure");
  near(query.mass_in, 0.0, 0.0, "zero-time query transferred mass");
}

void integrationFailureAtomic() {
  AirParams p;
  AirChamber air(p, 0.1);
  const double mass = air.mass();
  bool failed = false;
  try {
    air.step(0.1, std::numeric_limits<double>::max());
  } catch (const std::runtime_error&) {
    failed = true;
  }
  check(failed, "unrepresentable integration did not report failure");
  near(air.mass(), mass, 0.0, "failed integration changed mass");
  near(air.totalMassIn(), 0.0, 0.0, "failed integration changed inlet total");
  near(air.totalMassOut(), 0.0, 0.0, "failed integration changed outlet total");
}

void reverseOpening() {
  AirParams p;
  p.Q_fan_max = 0.0;
  p.substeps = 1;
  AirChamber air(p, 0.1);
  const double initial_mass = air.mass();
  const double V = 0.102;
  const AirOutput before = air.step(V, 0.0);
  check(before.p_gauge < 0.0 && before.mdot_out < 0.0, "outlet does not admit air");
  const double expected = -p.Cd * p.A_out *
                          std::sqrt(2.0 * p.rhoAtm() * (-before.p_gauge));
  near(before.mdot_out, expected, 1e-12, "reverse flow did not use ambient density");
  const AirOutput after = air.step(V, 0.001);
  check(air.mass() > initial_mass && after.p_gauge > before.p_gauge,
        "ambient inflow did not refill chamber");
  check(after.mass_out < 0.0 && air.totalMassOut() < 0.0, "reverse transfer lost sign");
  near(air.mass() - initial_mass, -after.mass_out, 1e-13, "reverse transfer balance failed");
}

void fanCurveAndShutoff() {
  AirParams p;
  const double open_area = p.A_out;
  p.A_out = 0.0;
  p.fan_curve = {{0.0, 0.4}, {200.0, 0.3}, {800.0, 0.0}};
  AirChamber air(p, 0.1);
  const auto atPressure = [&](double pressure) {
    return air.step(0.1 * p.p_atm / (p.p_atm + pressure), 0.0);
  };
  near(atPressure(100.0).mdot_in, p.rhoAtm() * 0.35, 1e-12,
       "fan table interpolation failed");
  near(atPressure(200.0).mdot_in, p.rhoAtm() * 0.3, 1e-12,
       "fan table knot failed");
  near(atPressure(500.0).mdot_in, p.rhoAtm() * 0.15, 1e-12,
       "fan table second segment failed");
  near(atPressure(-100.0).mdot_in, p.rhoAtm() * 0.4, 1e-12,
       "negative-pressure fan cap failed");
  near(atPressure(1000.0).mdot_in, 0.0, 0.0, "fan reverse flow was not blocked");
  const AirOutput compressed = air.step(0.099, 0.01);
  check(compressed.p_gauge > 800.0, "compression was clamped to fan shutoff pressure");
  near(compressed.mass_in, 0.0, 0.0, "fan supplied air above shutoff");

  AirParams fallback;
  fallback.A_out = 0.0;
  AirChamber analytic(fallback, 0.1);
  const AirOutput high = analytic.step(0.099, 0.01);
  check(high.p_gauge > fallback.p_fan_max && high.mdot_in == 0.0,
        "analytic fan does not respect check-valve extension");

  p.A_out = open_area;
  AirChamber flowing(p, 0.1);
  AirOutput steady;
  for (int i = 0; i < 100; ++i) steady = flowing.step(0.1, 0.001);
  check(steady.p_gauge > 0.0 && steady.p_gauge < 200.0,
        "tabulated fan reached wrong operating segment");
  near(steady.mdot_in, p.rhoAtm() * (0.4 - 0.0005 * steady.p_gauge), 1e-12,
       "integrated tabulated fan used wrong curve");
  near(steady.mdot_in, steady.mdot_out, 1e-8, "tabulated fan did not reach equilibrium");
  near(flowing.massBalanceError(), 0.0, 1e-11, "tabulated fan integration lost mass");
}

void boundaryValidationAndRollback() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<std::vector<FanPoint>> bad_curves = {
      {{0.0, 0.4}}, {{10.0, 0.4}, {800.0, 0.0}},
      {{0.0, 0.4}, {800.0, 0.1}}, {{0.0, 0.4}, {0.0, 0.0}},
      {{0.0, 0.4}, {200.0, 0.5}, {800.0, 0.0}},
      {{0.0, 0.4}, {nan, 0.0}}, {{0.0, 0.4}, {800.0, -0.1}}};
  for (const auto& curve : bad_curves) {
    AirParams p;
    p.fan_curve = curve;
    rejects([&] { AirChamber air(p, 0.1); });
  }
  AirParams p;
  AirChamber air(p, 0.1);
  air.step(0.1, 0.001);
  const double mass = air.mass();
  const double in = air.totalMassIn();
  const double out = air.totalMassOut();
  bool rejected = false;
  try {
    air.step(0.05, 0.001);
  } catch (const std::domain_error&) {
    rejected = true;
  }
  check(rejected, "out-of-regime opening flow was accepted");
  near(air.mass(), mass, 0.0, "failed boundary step changed mass");
  near(air.totalMassIn(), in, 0.0, "failed boundary step changed inlet total");
  near(air.totalMassOut(), out, 0.0, "failed boundary step changed outlet total");
}

double equilibriumPressure(const AirParams& p) {
  // Squaring the two steady boundary laws gives a p^2 + b p - c = 0.
  // This independent algebraic solution does not call the time integrator.
  const double rho = p.rhoAtm();
  const double factor = 2.0 * p.Cd * p.Cd * p.A_out * p.A_out * rho;
  const double c = rho * rho * p.Q_fan_max * p.Q_fan_max;
  const double a = factor / p.p_atm;
  const double b = factor + c / p.p_fan_max;
  return 2.0 * c / (b + std::sqrt(b * b + 4.0 * a * c));
}

void independentEquilibrium() {
  for (double area_scale : {1.0, 0.1}) {
    AirParams p;
    p.A_out *= area_scale;
    p.substeps = 1;
    AirChamber air(p, 0.35);
    AirOutput out;
    for (int i = 0; i < 100; ++i) out = air.step(0.35, 0.001);
    const double expected = equilibriumPressure(p);
    near(out.p_gauge, expected, 1e-6, "steady pressure disagrees with quadratic");
    near(out.mdot_in, out.mdot_out, 1e-8, "steady fluxes are not balanced");
    near(air.massBalanceError(), 0.0, 1e-11, "steady integration lost mass");
    std::printf("  area scale %.1f: %.9f Pa (analytic %.9f)\n",
                area_scale, out.p_gauge, expected);
  }
}

void sealedCompressionAndExpansion() {
  AirParams p;
  p.A_out = 0.0;
  p.Q_fan_max = 0.0;
  AirChamber air(p, 0.1);
  const double mass = air.mass();
  for (double volume : {0.05, 0.2, 0.1}) {
    const AirOutput out = air.step(volume, 0.5);
    near(out.p_gauge + p.p_atm, p.p_atm * 0.1 / volume, 1e-8,
         "sealed isothermal pV invariant failed");
    near(air.mass(), mass, 0.0, "sealed system changed air mass");
    near(out.mass_in, 0.0, 0.0, "sealed system had fan transfer");
    near(out.mass_out, 0.0, 0.0, "sealed system had outlet transfer");
  }
}

void blockageReopeningAndVenting() {
  AirParams p;
  p.substeps = 1;
  AirChamber air(p, 0.35);
  for (int i = 0; i < 100; ++i) air.step(0.35, 0.001);
  const double open_pressure = air.step(0.35, 0.0).p_gauge;
  air.setOutletArea(0.0);
  double previous = open_pressure;
  for (int i = 0; i < 100; ++i) {
    const AirOutput out = air.step(0.35, 0.001);
    check(out.p_gauge + 1e-8 >= previous, "blocked pressure decreased");
    near(out.mdot_out, 0.0, 0.0, "blocked outlet leaked");
    previous = out.p_gauge;
  }
  near(previous, p.p_fan_max, 1e-6, "blocked chamber did not reach fan shutoff");
  air.setOutletArea(p.A_out);
  for (int i = 0; i < 100; ++i) air.step(0.35, 0.001);
  near(air.step(0.35, 0.0).p_gauge, open_pressure, 1e-6,
       "reopened chamber did not recover operating point");
  near(air.massBalanceError(), 0.0, 1e-10, "blockage/reopening lost mass");

  AirParams vent_params;
  vent_params.A_out = 0.0;
  vent_params.Q_fan_max = 0.0;
  AirChamber vent(vent_params, 0.1);
  const double compressed = vent.step(0.098, 0.0).p_gauge;
  vent.setOutletArea(p.A_out);
  const AirOutput discharged = vent.step(0.098, 0.001);
  check(discharged.p_gauge >= -1e-8 && discharged.p_gauge < compressed,
        "venting did not reduce positive gauge pressure");
  check(discharged.mass_out > 0.0, "venting did not discharge air");
}

double transientPressure(int steps, bool changing_volume) {
  AirParams p;
  p.substeps = 1;
  const double initial_volume = 0.35;
  const double duration = changing_volume ? 0.02 : 0.002;
  const double dt = duration / steps;
  AirChamber air(p, initial_volume);
  AirOutput out;
  for (int i = 1; i <= steps; ++i) {
    const double t = i * dt;
    const double volume = changing_volume
        ? initial_volume * (1.0 + 0.02 * std::sin(40.0 * std::acos(-1.0) * t))
        : initial_volume;
    out = air.step(volume, dt);
  }
  near(air.massBalanceError(), 0.0, 1e-10, "transient mass balance failed");
  return out.p_gauge;
}

void timestepConvergence() {
  for (bool moving : {false, true}) {
    const int base_steps = moving ? 100 : 2;
    const double reference = transientPressure(base_steps * 1024, moving);
    double previous_error = 0.0;
    for (int refinement : {1, 2, 4}) {
      const double pressure = transientPressure(base_steps * refinement, moving);
      const double error = std::abs(pressure - reference);
      std::printf("  %s volume, %d steps: error %.9f Pa\n",
                  moving ? "changing" : "fixed", base_steps * refinement, error);
      if (refinement > 1) {
        check(error < 0.75 * previous_error, "halving timestep did not reduce pressure error");
      }
      previous_error = error;
    }
    check(previous_error < (moving ? 1.0 : 20.0), "refined transient pressure error too large");
  }
}

void substepTransfers() {
  AirParams one;
  one.substeps = 1;
  AirParams many = one;
  many.substeps = 8;
  AirChamber batched(many, 0.35);
  AirChamber repeated(one, 0.35);
  const AirOutput batch = batched.step(0.35, 0.008);
  double in = 0.0;
  double out = 0.0;
  for (int i = 0; i < 8; ++i) {
    const AirOutput step = repeated.step(0.35, 0.001);
    in += step.mass_in;
    out += step.mass_out;
  }
  near(batched.mass(), repeated.mass(), 1e-14, "substep batching changed mass trajectory");
  near(batch.mass_in, in, 1e-14, "batched inlet transfer disagrees with substeps");
  near(batch.mass_out, out, 1e-14, "batched outlet transfer disagrees with substeps");
  check(std::abs(batch.mass_in - batch.mdot_in * 0.008) > 1e-6,
        "integrated transfer was replaced by end flow times outer timestep");
}

}  // namespace

int main(int argc, char** argv) {
  const std::string group = argc == 2 ? argv[1] : "";
  std::vector<std::pair<const char*, std::function<void()>>> tests;
  if (group == "solver") {
    tests = {{"input validation", solverValidation},
             {"stiff positive integration", stiffPositiveIntegration},
             {"consistent output and transfers", outputConsistency},
             {"integration failure rollback", integrationFailureAtomic}};
  } else if (group == "boundaries") {
    tests = {{"reverse opening flow", reverseOpening},
             {"tabulated fan and shutoff extension", fanCurveAndShutoff},
             {"boundary validation and rollback", boundaryValidationAndRollback}};
  } else if (group == "acceptance") {
    tests = {{"independent equilibrium", independentEquilibrium},
             {"sealed compression and expansion", sealedCompressionAndExpansion},
             {"blockage reopening and venting", blockageReopeningAndVenting},
             {"fixed and changing volume timestep convergence", timestepConvergence},
             {"substep transfer quadrature", substepTransfers}};
  } else {
    std::fprintf(stderr, "expected test group: solver, boundaries, or acceptance\n");
    return 2;
  }
  int failed = 0;
  for (const auto& test : tests) {
    try {
      test.second();
      std::printf("PASS: %s\n", test.first);
    } catch (const std::exception& error) {
      ++failed;
      std::fprintf(stderr, "FAIL: %s: %s\n", test.first, error.what());
    }
  }
  std::printf("%zu passed, %d failed\n", tests.size() - failed, failed);
  return failed == 0 ? 0 : 1;
}
