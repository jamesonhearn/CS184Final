// Tests for the single-chamber air model, without cloth.
// The tube volume is prescribed and each scenario writes output/<name>.csv.
#include "air_chamber.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <stdexcept>
#include <string>

namespace {

const double PI = std::acos(-1.0);

// Placeholder tube (30 cm diameter, 5 m high), real values from Task 1
const double TUBE_RADIUS = 0.15;
const double TUBE_HEIGHT = 5.0;
const double V0 = PI * TUBE_RADIUS * TUBE_RADIUS * TUBE_HEIGHT;

const double DT       = 1e-3;  // cloth time step (s)
const double DURATION = 3.0;   // simulated time (s)

struct Scenario {
  std::string name;
  std::function<double(double)> volume;      // V(t)
  std::function<double(double)> outletArea;  // A_out(t)
};

void run(const Scenario& sc, const AirParams& params) {
  AirChamber air(params, sc.volume(0.0));

  const std::string path = "output/" + sc.name + ".csv";
  std::ofstream csv;
  csv.exceptions(std::ios::failbit | std::ios::badbit);
  csv.open(path);
  csv << std::setprecision(17);
  csv << "t,V,A_out,p_gauge,mdot_in,mdot_out,mass,mass_error,step_mass_in,step_mass_out\n";

  double max_error = 0.0;
  AirOutput o;
  auto writeRow = [&](double t, double V) {
    if (!std::isfinite(o.p_gauge) || !std::isfinite(air.mass()) || air.mass() <= 0.0 ||
        std::abs(air.massBalanceError()) > 1e-9) {
      throw std::runtime_error(sc.name + ": invalid air state or mass balance");
    }
    csv << t << ',' << V << ',' << air.params().A_out << ',' << o.p_gauge << ','
        << o.mdot_in << ',' << o.mdot_out << ',' << air.mass() << ','
        << air.massBalanceError() << ',' << o.mass_in << ',' << o.mass_out << '\n';
    max_error = std::max(max_error, std::abs(air.massBalanceError()));
  };

  // initial state: a step with dt = 0 only computes the flows
  air.setOutletArea(sc.outletArea(0.0));
  o = air.step(sc.volume(0.0), 0.0);
  writeRow(0.0, sc.volume(0.0));

  const int steps = static_cast<int>(DURATION / DT);
  for (int k = 0; k < steps; ++k) {
    const double t = (k + 1) * DT;
    const double V = sc.volume(t);
    air.setOutletArea(sc.outletArea(t));
    o = air.step(V, DT);
    writeRow(t, V);
  }
  csv.close();

  std::printf("%-18s final p_gauge = %8.2f Pa | in = %.4f kg/s | out = %.4f kg/s"
              " | max |mass error| = %.2e kg  -> %s\n",
              sc.name.c_str(), o.p_gauge, o.mdot_in, o.mdot_out, max_error,
              path.c_str());
}

}  // namespace

int runScenarios() {
  std::filesystem::create_directories("output");

  AirParams params;  // defaults from air_chamber.h
  const double A0 = params.A_out;

  const Scenario scenarios[] = {
      // rigid tube: pressure settles when mdot_in = mdot_out
      {"constant_volume",
       [](double) { return V0; },
       [A0](double) { return A0; }},

      // volume +-5% at 2 Hz
      {"oscillating_volume",
       [](double t) { return V0 * (1.0 + 0.05 * std::sin(2.0 * PI * 2.0 * t)); },
       [A0](double) { return A0; }},

      // outlet reduced to 10% at t = 1.5 s (kink near the top),
      // At fixed volume the new equilibrium approaches fan shutoff pressure.
      {"blocked_outlet",
       [](double) { return V0; },
       [A0](double t) { return t < 1.5 ? A0 : 0.1 * A0; }},
  };

  std::printf("Tube volume V0 = %.4f m^3, rho_atm = %.4f kg/m^3\n\n", V0, params.rhoAtm());
  for (const auto& sc : scenarios) run(sc, params);
  return 0;
}

int main() {
  try {
    return runScenarios();
  } catch (const std::exception& error) {
    std::fprintf(stderr, "air scenarios failed: %s\n", error.what());
    return 1;
  }
}
