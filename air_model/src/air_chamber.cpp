// Single-chamber air model of the tube.
#include "air_chamber.h"

#include <algorithm>
#include <cassert>
#include <cmath>

// Tube starts at atmospheric pressure: m0 = p_atm V0 / (R T).
AirChamber::AirChamber(const AirParams& params, double V0) : P(params) {
  m = P.p_atm * V0 / (P.R * P.T);
  m0 = m;
}

// Isothermal ideal gas p = m R T / V; returns p - p_atm.
double AirChamber::gaugePressure(double V) const {
  const double p = m * P.R * P.T / V;
  return p - P.p_atm;
}

// Inverted fan curve, ambient air density. Capped at Q_fan_max when p_gauge < 0.
double AirChamber::fanMassFlow(double p_gauge) const {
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

// Orifice law with inside density m / V. No backflow: 0 if p_gauge <= 0.
double AirChamber::outletMassFlow(double p_gauge, double V) const {
  if (p_gauge <= 0.0) return 0.0;
  const double rho = m / V;
  return P.Cd * P.A_out * std::sqrt(2.0 * rho * p_gauge);
}

// dm/dt = mdot_in - mdot_out, integrated with explicit Euler sub-steps (stiff system).
AirOutput AirChamber::step(double V, double dt) {
  assert(V > 0.0);
  AirOutput out;
  const int n = std::max(1, P.substeps);
  const double h = dt / n;

  for (int i = 0; i < n; ++i) {
    const double p_gauge  = gaugePressure(V);
    const double mdot_in  = fanMassFlow(p_gauge);
    const double mdot_out = outletMassFlow(p_gauge, V);

    m += h * (mdot_in - mdot_out);
    mass_in_total  += h * mdot_in;   // for massBalanceError()
    mass_out_total += h * mdot_out;

    out = {p_gauge, mdot_in, mdot_out};
  }

  out.p_gauge = gaugePressure(V);  // pressure after the update
  return out;
}
