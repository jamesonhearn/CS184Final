// Single-chamber air model of the tube.
#include "air_chamber.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

void requirePositive(double value, const char* name) {
  if (!std::isfinite(value) || value <= 0.0) {
    throw std::invalid_argument(std::string(name) + " must be finite and positive");
  }
}

void requireNonnegative(double value, const char* name) {
  if (!std::isfinite(value) || value < 0.0) {
    throw std::invalid_argument(std::string(name) + " must be finite and nonnegative");
  }
}

}  // namespace

// Tube starts at atmospheric pressure: m0 = p_atm V0 / (R T).
AirChamber::AirChamber(const AirParams& params, double V0) : P(params) {
  requirePositive(V0, "initial volume");
  requirePositive(P.p_atm, "atmospheric pressure");
  requirePositive(P.R, "gas constant");
  requirePositive(P.T, "temperature");
  requirePositive(P.R * P.T, "R*T");
  requirePositive(P.rhoAtm(), "ambient density");
  if (P.fan_curve.empty()) {
    requirePositive(P.p_fan_max, "fan shutoff pressure");
    requireNonnegative(P.Q_fan_max, "fan free-flow rate");
  } else {
    if (P.fan_curve.size() < 2 || P.fan_curve.front().p_gauge != 0.0 ||
        P.fan_curve.back().Q_ambient != 0.0) {
      throw std::invalid_argument("fan curve must run from zero pressure to zero flow");
    }
    requirePositive(P.fan_curve.front().Q_ambient, "fan curve free-flow rate");
    for (std::size_t i = 0; i < P.fan_curve.size(); ++i) {
      const FanPoint& point = P.fan_curve[i];
      requireNonnegative(point.p_gauge, "fan curve pressure");
      requireNonnegative(point.Q_ambient, "fan curve flow");
      if (i > 0 && (point.p_gauge <= P.fan_curve[i - 1].p_gauge ||
                    point.Q_ambient > P.fan_curve[i - 1].Q_ambient)) {
        throw std::invalid_argument("fan curve must increase pressure and not increase flow");
      }
    }
  }
  requireNonnegative(P.A_out, "outlet area");
  requireNonnegative(P.Cd, "outlet discharge coefficient");
  if (P.Cd > 1.0 || P.substeps < 1) {
    throw std::invalid_argument("Cd must be <= 1 and substeps must be >= 1");
  }
  m = P.rhoAtm() * V0;
  requirePositive(m, "initial air mass");
  m0 = m;
  outputAt(m, V0);
}

void AirChamber::setOutletArea(double A) {
  requireNonnegative(A, "outlet area");
  P.A_out = A;
}

// Isothermal ideal gas p = m R T / V; returns p - p_atm.
double AirChamber::gaugePressure(double air_mass, double V) const {
  const double p = (air_mass / V) * (P.R * P.T);
  if (!std::isfinite(p)) {
    throw std::runtime_error("air pressure overflow");
  }
  return p - P.p_atm;
}

// Ideal check-valved fan port: no reverse flow, with capped forward flow below
// ambient pressure. These extensions are assumptions, not measured fan behavior.
double AirChamber::fanMassFlow(double p_gauge) const {
  if (!P.fan_curve.empty()) {
    if (p_gauge <= 0.0) return P.rhoAtm() * P.fan_curve.front().Q_ambient;
    if (p_gauge >= P.fan_curve.back().p_gauge) return 0.0;
    const auto upper = std::lower_bound(
        P.fan_curve.begin(), P.fan_curve.end(), p_gauge,
        [](const FanPoint& point, double pressure) { return point.p_gauge < pressure; });
    const FanPoint& lower = *(upper - 1);
    const double fraction = (p_gauge - lower.p_gauge) / (upper->p_gauge - lower.p_gauge);
    return P.rhoAtm() * (lower.Q_ambient +
                        fraction * (upper->Q_ambient - lower.Q_ambient));
  }
  double Q_in;
  if (p_gauge > P.p_fan_max) {
    Q_in = 0.0;
  } else if (p_gauge < 0.0) {
    Q_in = P.Q_fan_max;
  } else {
    Q_in = P.Q_fan_max * std::sqrt(1.0 - p_gauge / P.p_fan_max);
  }
  return P.rhoAtm() * Q_in;
}

// Low-pressure opening law, using the upstream density in either direction.
double AirChamber::outletMassFlow(double p_gauge, double air_mass, double V) const {
  if (P.A_out == 0.0 || P.Cd == 0.0 || p_gauge == 0.0) return 0.0;
  if (p_gauge < 0.0) {
    return -P.Cd * P.A_out * std::sqrt(2.0 * P.rhoAtm() * (-p_gauge));
  }
  const double rho = air_mass / V;
  return P.Cd * P.A_out * std::sqrt(2.0 * rho * p_gauge);
}

AirOutput AirChamber::outputAt(double air_mass, double V, bool check_regime) const {
  AirOutput out;
  out.p_gauge = gaugePressure(air_mass, V);
  if (check_regime && P.A_out > 0.0 && P.Cd > 0.0 &&
      std::abs(out.p_gauge) > 0.1 * P.p_atm) {
    throw std::domain_error(
        "opening pressure difference exceeds 10% of ambient; compressible flow law required");
  }
  out.mdot_in = fanMassFlow(out.p_gauge);
  out.mdot_out = outletMassFlow(out.p_gauge, air_mass, V);
  if (!std::isfinite(out.mdot_in) || !std::isfinite(out.mdot_out)) {
    throw std::runtime_error("air boundary mass flow overflow");
  }
  return out;
}

double AirChamber::advanceMass(double old_mass, double V, double h) const {
  // Net flow is nonincreasing in mass, so the backward-Euler residual is
  // strictly increasing. Bracketing avoids Newton overshoot into negative mass.
  const auto residual = [&](double candidate) {
    const AirOutput flow = outputAt(candidate, V, false);
    const double r = (candidate - old_mass) - h * (flow.mdot_in - flow.mdot_out);
    if (!std::isfinite(r)) {
      throw std::runtime_error("air integration residual overflow");
    }
    return r;
  };
  if (residual(old_mass) == 0.0) return old_mass;
  double lower = 0.0;
  const double max_inflow = fanMassFlow(-P.p_atm) -
                            outletMassFlow(-P.p_atm, 0.0, V);
  double upper = old_mass + h * max_inflow;
  if (!std::isfinite(upper) || upper <= 0.0) {
    throw std::runtime_error("air integration bracket overflow");
  }
  if (residual(lower) > 0.0 || residual(upper) < 0.0) {
    throw std::runtime_error("air integration could not bracket positive mass");
  }
  for (int iteration = 0; iteration < 200; ++iteration) {
    const double mid = lower + 0.5 * (upper - lower);
    const double r = residual(mid);
    const double tolerance = 16.0 * std::numeric_limits<double>::epsilon() * upper;
    if (r == 0.0 || upper - lower <= tolerance) {
      // Use the nonnegative-residual bracket endpoint at roundoff convergence.
      // This also avoids repeatedly sampling just below a square-root shutoff.
      const double result = r == 0.0 ? mid : upper;
      if (result <= 0.0) {
        throw std::runtime_error("air integration reached nonpositive mass");
      }
      return result;
    }
    if (r < 0.0) lower = mid;
    else upper = mid;
  }
  throw std::runtime_error("air integration failed to converge");
}

AirOutput AirChamber::step(double V, double dt) {
  requirePositive(V, "volume");
  requireNonnegative(dt, "timestep");
  const AirOutput initial = outputAt(m, V);
  if (dt == 0.0) return initial;

  const double h = dt / P.substeps;
  if (h == 0.0) throw std::runtime_error("air substep underflow");
  double next_mass = m;
  double transferred_in = 0.0;
  double transferred_out = 0.0;
  for (int i = 0; i < P.substeps; ++i) {
    next_mass = advanceMass(next_mass, V, h);
    const AirOutput flow = outputAt(next_mass, V);
    transferred_in += h * flow.mdot_in;
    transferred_out += h * flow.mdot_out;
  }
  AirOutput out = outputAt(next_mass, V);
  out.mass_in = transferred_in;
  out.mass_out = transferred_out;
  const double next_in = mass_in_total + transferred_in;
  const double next_out = mass_out_total + transferred_out;
  if (!std::isfinite(next_in) || !std::isfinite(next_out)) {
    throw std::runtime_error("air cumulative mass transfer overflow");
  }
  m = next_mass;
  mass_in_total = next_in;
  mass_out_total = next_out;
  return out;
}
