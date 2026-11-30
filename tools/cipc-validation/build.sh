#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
work="${CIPC_WORK_DIR:-$root/out/cipc}"
mkdir -p "$work"
if [ ! -d "$work/upstream/.git" ]; then
  git clone https://github.com/ipc-sim/Codim-IPC.git "$work/upstream"
fi
git -C "$work/upstream" checkout 9c6cbe3a5bef09a967ca8d420056adfafdf1fc9a
if [ ! -d "$work/venv" ]; then python3 -m venv "$work/venv"; fi
"$work/venv/bin/pip" install pybind11==2.13.6 numpy meshio taichi
if [ ! -d "$work/pybind11" ]; then
  git clone --depth 1 --branch v2.13.6 https://github.com/pybind/pybind11.git "$work/pybind11"
fi
# Adapt only build dependencies for Python 3.12; upstream mechanics are unchanged.
python3 - "$work/upstream/CMakeLists.txt" "$work/pybind11" <<'PY'
from pathlib import Path
import sys
p = Path(sys.argv[1])
s = p.read_text()
s = s.replace('add_subdirectory(Externals/pybind11-master)',
			  f'add_subdirectory("{sys.argv[2]}" "${{CMAKE_BINARY_DIR}}/pybind11")')
p.write_text(s)
binding = p.parent / 'Library/Math/AMGCL_SOLVER.h'
s = binding.read_text()
marker = '// Python 3.12 binding compatibility: avoid recursive property-tree traits.'
if marker not in s:
	s = s.replace('#include <boost/property_tree/json_parser.hpp>', '''#include <boost/property_tree/json_parser.hpp>
// Python 3.12 binding compatibility: avoid recursive property-tree traits.
namespace pybind11 { namespace detail {
template <> struct is_move_constructible<boost::property_tree::ptree> : std::false_type {};
template <> struct is_copy_constructible<boost::property_tree::ptree> : std::true_type {};
}}''')
s = s.replace('return params;});', 'return py::cast(new boost::property_tree::ptree(params), py::return_value_policy::take_ownership);});')
binding.write_text(s)
meta = p.parent / 'Externals/meta/include/meta/meta.hpp'
s = meta.read_text()
s = s.replace('using type = if_<invoke<Fn, A>, pair<list<Yes..., A>, list<No...>>,',
			  'using type = if_<meta::invoke<Fn, A>, pair<list<Yes..., A>, list<No...>>,')
meta.write_text(s)
exporter = p.parent / 'Library/EXPORTER.cpp'
s = exporter.read_text()
marker = '// Project coupling snapshot API'
if marker not in s:
	s = s.replace('    Export_Vector(m);', '''    // Project coupling snapshot API
	m.def("surface_positions", [](MESH_NODE<double, 3>& X) {
		std::vector<VECTOR<double, 3>> result(X.size);
		X.Each([&](int id, auto data) { result[id] = std::get<0>(data); });
		return result;
	});
	Export_Vector(m);''')
exporter.write_text(s)
PY
# Project physics added to C-IPC (idempotent): implicit gas bands, network gas coupling,
# wall suction, step control, normal air terms, fabric mechanics (FABRIC.h).
"$work/venv/bin/python" "$root/tools/cipc-validation/patch_cipc_gas.py" "$work/upstream"
# Linear solver: EIGEN (default, no extra dependency) or CHOLMOD (2.4-3x faster solve;
# needs SuiteSparse, e.g. apt install libsuitesparse-dev): CIPC_LINEAR_SOLVER=CHOLMOD ./build.sh
solver="${CIPC_LINEAR_SOLVER:-EIGEN}"
build="$work/build"
if [ "$solver" = CHOLMOD ]; then build="$work/build-cholmod"; fi
cmake -S "$work/upstream" -B "$build" -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DLINEAR_SOLVER="$solver" \
  -DPYTHON_EXECUTABLE="$work/venv/bin/python" -DCMAKE_POLICY_VERSION_MINIMUM=3.5
cmake --build "$build" --target JGSL --parallel "${CIPC_BUILD_JOBS:-2}"
cmake -S "$root/air_model" -B "$work/air-build" -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DBUILD_CIPC_PYTHON=ON \
  -Dpybind11_DIR="$("$work/venv/bin/python" -m pybind11 --cmakedir)" \
  -DPYTHON_EXECUTABLE="$work/venv/bin/python"
cmake --build "$work/air-build" --parallel 2
