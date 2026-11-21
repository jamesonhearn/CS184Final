#include "air_chamber.h"
#include "tube_geometry.h"
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
namespace py=pybind11;
using Points=std::vector<std::array<double,3>>;
std::vector<CGL::Vector3D> vectors(const Points& points) {
  std::vector<CGL::Vector3D> result;
  for(const auto& p:points) result.emplace_back(p[0],p[1],p[2]);
  return result;
}
PYBIND11_MODULE(cipc_air,m) {
  py::class_<FanPoint>(m,"FanPoint").def(py::init<>())
	.def_readwrite("p_gauge",&FanPoint::p_gauge).def_readwrite("Q_ambient",&FanPoint::Q_ambient);
  py::class_<AirParams>(m,"AirParams").def(py::init<>())
	.def_readwrite("p_atm",&AirParams::p_atm).def_readwrite("T",&AirParams::T)
	.def_readwrite("R",&AirParams::R).def_readwrite("A_out",&AirParams::A_out)
	.def_readwrite("Cd",&AirParams::Cd).def_readwrite("p_fan_max",&AirParams::p_fan_max)
	.def_readwrite("Q_fan_max",&AirParams::Q_fan_max).def_readwrite("substeps",&AirParams::substeps)
	.def_readwrite("fan_curve",&AirParams::fan_curve);
  py::class_<AirOutput>(m,"AirOutput")
	.def_readonly("p_gauge",&AirOutput::p_gauge).def_readonly("mdot_in",&AirOutput::mdot_in)
	.def_readonly("mdot_out",&AirOutput::mdot_out).def_readonly("mass_in",&AirOutput::mass_in)
	.def_readonly("mass_out",&AirOutput::mass_out);
  py::class_<AirChamber>(m,"AirChamber").def(py::init<const AirParams&,double>())
	.def("step",&AirChamber::step).def("setOutletArea",&AirChamber::setOutletArea)
	.def("mass",&AirChamber::mass).def("massBalanceError",&AirChamber::massBalanceError);
  m.def("tube_volume",[](const Points& x,const std::vector<Tri>& f,const std::vector<int>& b,const std::vector<int>& t){return tubeVolume(vectors(x),f,b,t);});
  m.def("opening_area",[](const Points& x,const std::vector<int>& r){return openingArea(vectors(x),r);});
  m.def("pressure_forces",[](const Points& x,const std::vector<Tri>& f,double p){
	auto points=vectors(x); std::vector<CGL::Vector3D> force(points.size());
	addPressureForces(points,f,p,force); Points result;
	for(const auto& v:force) result.push_back({v.x,v.y,v.z});
	return result;
  });
}
