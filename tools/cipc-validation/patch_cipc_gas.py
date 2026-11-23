"""Add implicit gas bands to an upstream C-IPC (Codim-IPC) checkout.

Idempotent; run after build.sh has patched/cloned upstream, then rebuild JGSL:
    python3 tools/cipc-validation/patch_cipc_gas.py out/cipc/upstream
    cmake --build out/cipc/build --target JGSL --parallel 2

Changes (all additive; with no bands registered C-IPC behaves exactly as before):
  * Library/FEM/Shell/GAS_BANDS.h  (new; copied from cipc_gas_bands/)
  * Library/FEM/Shell/INC_POTENTIAL.h: include + one call each in energy,
    gradient and Hessian, weighted like the other forces (h^2, or 1 if static)
  * Library/EXPORTER.cpp: Python bindings Clear_Gas_Bands, Add_Gas_Band,
    Gas_Band_Count, Gas_Energy_At, Gas_Gradient_At
"""
from pathlib import Path
import shutil
import sys

MARK = '// Project implicit gas bands'


def replace_once(text, old, new, path):
	if text.count(old) != 1:
		raise SystemExit(f'{path}: expected exactly one anchor:\n{old}')
	return text.replace(old, new)


def main():
	if len(sys.argv) != 2:
		raise SystemExit(__doc__)
	upstream = Path(sys.argv[1]).resolve()
	shell = upstream/'Library'/'FEM'/'Shell'
	potential = shell/'INC_POTENTIAL.h'
	exporter = upstream/'Library'/'EXPORTER.cpp'
	for path in (potential, exporter):
		if not path.exists():
			raise SystemExit(f'Not a C-IPC checkout: missing {path}')
	shutil.copyfile(Path(__file__).resolve().parent/'cipc_gas_bands'/'GAS_BANDS.h', shell/'GAS_BANDS.h')

	s = potential.read_text()
	if MARK not in s:
		s = replace_once(s, '#include <FEM/Shell/STITCH.h>\n',
			'#include <FEM/Shell/STITCH.h>\n#include <FEM/Shell/GAS_BANDS.h> ' + MARK + '\n', potential)
		s = replace_once(s,
			'        Compute_Stitch_Energy(X, stitchInfo, stitchRatio, DBCb, k_stitch, h, value);\n',
			'        Compute_Stitch_Energy(X, stitchInfo, stitchRatio, DBCb, k_stitch, h, value);\n'
			'        if (!Compute_Gas_Energy(X, staticSolve ? T(1) : h * h, value)) { return false; } ' + MARK + '\n',
			potential)
		s = replace_once(s,
			'        Compute_Stitch_Gradient(X, stitchInfo, stitchRatio, DBCb, k_stitch, h, nodeAttr);\n',
			'        Compute_Stitch_Gradient(X, stitchInfo, stitchRatio, DBCb, k_stitch, h, nodeAttr);\n'
			'        Compute_Gas_Gradient(X, DBCb, staticSolve ? T(1) : h * h, nodeAttr); ' + MARK + '\n',
			potential)
		s = replace_once(s,
			'        Compute_Stitch_Hessian(X, stitchInfo, stitchRatio, DBCb, k_stitch, h, projectSPD, triplets);\n',
			'        Compute_Stitch_Hessian(X, stitchInfo, stitchRatio, DBCb, k_stitch, h, projectSPD, triplets);\n'
			'        Compute_Gas_Hessian(X, DBCb, staticSolve ? T(1) : h * h, triplets); ' + MARK + '\n',
			potential)
		potential.write_text(s)

	s = exporter.read_text()
	if MARK not in s:
		anchor = '    Export_Vector(m);'
		if s.count(anchor) != 1:
			anchor = '\tExport_Vector(m);'
		s = replace_once(s, anchor, '''    ''' + MARK + '''
	m.def("Clear_Gas_Bands", &Clear_Gas_Bands);
	m.def("Add_Gas_Band", &Add_Gas_Band);
	m.def("Gas_Band_Count", &Gas_Band_Count);
	m.def("Gas_Energy_At", &Gas_Energy_At);
	m.def("Gas_Gradient_At", &Gas_Gradient_At);
''' + anchor, exporter)
		exporter.write_text(s)
	print(f'Patched {upstream} for implicit gas bands; rebuild the JGSL target.')


if __name__ == '__main__':
	main()
