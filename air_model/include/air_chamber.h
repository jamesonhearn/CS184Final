#pragma once

#include <vector>

// Single-chamber air model of the tube. SI units everywhere.

struct FanPoint {
  double p_gauge;    // chamber-side static gauge pressure (Pa)
  double Q_ambient;  // forward volume flow referenced to ambient inlet density (m^3/s)
};

struct AirParams {
  double p_atm = 101325.0;   // Pa
  double T     = 293.0;      // K
  double R     = 287.0;      // J/(kg K)

  double A_out = 0.0707;     // outlet area (m^2), placeholder
  double Cd    = 0.6;        // outlet discharge coefficient

  double p_fan_max = 800.0;  // fan pressure at zero flow (Pa), placeholder
  double Q_fan_max = 1.5;    // fan flow at zero pressure (m^3/s), placeholder

  // Optional measured operating curve, increasing pressure and nonincreasing flow.
  // Must start at zero gauge pressure and end at zero flow; overrides fan maxima.
  std::vector<FanPoint> fan_curve;

  int substeps = 10;         // backward-Euler substeps per step(); refine for accuracy

  double rhoAtm() const { return p_atm / (R * T); }
};

struct AirOutput {
  double p_gauge  = 0.0;  // p - p_atm (Pa)
  double mdot_in  = 0.0;  // end-state kg/s, positive from fan into chamber
  double mdot_out = 0.0;  // end-state kg/s, negative for ambient inflow at outlet
  double mass_in = 0.0;   // integrated fan-port transfer during this step (kg)
  double mass_out = 0.0;  // integrated outlet transfer during this step (kg)
};

class AirChamber {
public:
  AirChamber(const AirParams& params, double V0);

  // Hold V fixed over dt. dt == 0 queries end-state pressure/flows.
  // Throws on invalid input or failed integration; state is unchanged on failure.
  AirOutput step(double V, double dt);

  void setOutletArea(double A);

  double mass() const { return m; }
  double initialMass() const { return m0; }
  double totalMassIn() const { return mass_in_total; }
  double totalMassOut() const { return mass_out_total; }  // signed outlet transfer
  double massBalanceError() const { return m - (m0 + mass_in_total - mass_out_total); }

  const AirParams& params() const { return P; }

private:
  double gaugePressure(double air_mass, double V) const;
  double fanMassFlow(double p_gauge) const;
  double outletMassFlow(double p_gauge, double air_mass, double V) const;
  AirOutput outputAt(double air_mass, double V, bool check_regime = true) const;
  double advanceMass(double old_mass, double V, double h) const;

  AirParams P;
  double m;  // air mass in the tube (kg), state variable
  double m0;
  double mass_in_total  = 0.0;
  double mass_out_total = 0.0;
};
