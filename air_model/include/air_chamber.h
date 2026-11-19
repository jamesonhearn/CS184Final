#pragma once

// Single-chamber air model of the tube. SI units everywhere.

struct AirParams {
  double p_atm = 101325.0;   // Pa
  double T     = 293.0;      // K
  double R     = 287.0;      // J/(kg K)

  double A_out = 0.0707;     // outlet area (m^2), placeholder
  double Cd    = 0.6;        // outlet discharge coefficient

  double p_fan_max = 800.0;  // fan pressure at zero flow (Pa), placeholder
  double Q_fan_max = 1.5;    // fan flow at zero pressure (m^3/s), placeholder

  int substeps = 10;         // Euler sub-steps per step()

  double rhoAtm() const { return p_atm / (R * T); }
};

struct AirOutput {
  double p_gauge  = 0.0;  // p - p_atm (Pa)
  double mdot_in  = 0.0;  // kg/s
  double mdot_out = 0.0;  // kg/s
};

class AirChamber {
public:
  AirChamber(const AirParams& params, double V0);

  // Advance by dt with the current tube volume V.
  AirOutput step(double V, double dt);

  void setOutletArea(double A) { P.A_out = A; }

  double mass() const { return m; }
  double initialMass() const { return m0; }
  double totalMassIn() const { return mass_in_total; }
  double totalMassOut() const { return mass_out_total; }
  double massBalanceError() const { return m - (m0 + mass_in_total - mass_out_total); }

  const AirParams& params() const { return P; }

private:
  double gaugePressure(double V) const;
  double fanMassFlow(double p_gauge) const;
  double outletMassFlow(double p_gauge, double V) const;

  AirParams P;
  double m;  // air mass in the tube (kg), state variable
  double m0;
  double mass_in_total  = 0.0;
  double mass_out_total = 0.0;
};
