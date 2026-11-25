"""Add implicit gas bands to an upstream C-IPC (Codim-IPC) checkout.

Idempotent; run after build.sh has patched/cloned upstream, then rebuild JGSL:
    python3 tools/cipc-validation/patch_cipc_gas.py out/cipc/upstream
    cmake --build out/cipc/build --target JGSL --parallel 2

Changes (all additive; with nothing registered C-IPC behaves exactly as before):
  * Library/FEM/Shell/GAS_BANDS.h  (new; copied from cipc_gas_bands/)
  * Library/FEM/Shell/INC_POTENTIAL.h: include + one call each in energy,
    gradient and Hessian for the gas bands, weighted like the other forces
    (h^2, or 1 if static), and for the normal air terms (added mass, drag),
    weighted like the inertia term (1, or 0 if static)
  * Library/EXPORTER.cpp: Python bindings Clear_Gas_Bands, Add_Gas_Band,
    Gas_Band_Count, Gas_Energy_At, Gas_Gradient_At, Clear_Normal_Air,
    Set_Normal_Air, Normal_Air_Count, Normal_Air_Energy_At

  * Library/FEM/Shell/IMPLICIT_EULER.h: the two Newton linear solves call
    Solve_Direct_Gas, which applies the gas bands' rank-one Hessian terms by
    the Woodbury identity instead of as dense blocks (Set_Gas_Low_Rank(False)
    restores the dense blocks; same direction up to round-off)
  * EXPORTER.cpp also gets Set_Gas_Low_Rank, Gas_Low_Rank_Enabled

A checkout patched by an earlier version is upgraded in place: the header is
refreshed and only the missing lines are added.
"""
from pathlib import Path
import shutil
import sys

MARK = '// Project implicit gas bands'
MARK_AIR = '// Project normal air terms'
MARK_SOLVE = '// Project low-rank gas solve'
SOLVE_BINDINGS = '''	m.def("Set_Gas_Low_Rank", &Set_Gas_Low_Rank);
	m.def("Gas_Low_Rank_Enabled", &Gas_Low_Rank_Enabled);
'''
SOLVE_SITES = (
	('                bool solverSucceed = Solve_Direct(sysMtr, rhs, sol);\n',
	 '                bool solverSucceed = Solve_Direct_Gas(sysMtr, rhs, sol); ' + MARK_SOLVE + '\n'),
	('                            if(!Solve_Direct(sysMtr, rhs, sol)) {\n',
	 '                            if(!Solve_Direct_Gas(sysMtr, rhs, sol)) { ' + MARK_SOLVE + '\n'))
AIR_BINDINGS = '''	m.def("Clear_Normal_Air", &Clear_Normal_Air);
	m.def("Set_Normal_Air", &Set_Normal_Air);
	m.def("Normal_Air_Count", &Normal_Air_Count);
	m.def("Normal_Air_Energy_At", &Normal_Air_Energy_At);
'''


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

	s = potential.read_text()
	if MARK_AIR not in s:
		calls = (
			('        if (!Compute_Gas_Energy(X, staticSolve ? T(1) : h * h, value)) { return false; } ',
			 '        Compute_Normal_Air_Energy(X, staticSolve ? T(0) : T(1), value); '),
			('        Compute_Gas_Gradient(X, DBCb, staticSolve ? T(1) : h * h, nodeAttr); ',
			 '        Compute_Normal_Air_Gradient(X, DBCb, staticSolve ? T(0) : T(1), nodeAttr); '),
			('        Compute_Gas_Hessian(X, DBCb, staticSolve ? T(1) : h * h, triplets); ',
			 '        Compute_Normal_Air_Hessian<T, dim>(DBCb, staticSolve ? T(0) : T(1), triplets); '))
		for gas, air in calls:
			s = replace_once(s, gas + MARK + '\n', gas + MARK + '\n' + air + MARK_AIR + '\n', potential)
		potential.write_text(s)

	s = exporter.read_text()
	if MARK_AIR not in s:
		anchor = '	m.def("Gas_Gradient_At", &Gas_Gradient_At);\n'
		s = replace_once(s, anchor, anchor + '    ' + MARK_AIR + '\n' + AIR_BINDINGS, exporter)
		exporter.write_text(s)
	euler = shell/'IMPLICIT_EULER.h'
	s = euler.read_text()
	if MARK_SOLVE not in s:
		for plain, gas in SOLVE_SITES:
			s = replace_once(s, plain, gas, euler)
		euler.write_text(s)

	s = exporter.read_text()
	if MARK_SOLVE not in s:
		anchor = '	m.def("Normal_Air_Energy_At", &Normal_Air_Energy_At);\n'
		s = replace_once(s, anchor, anchor + '    ' + MARK_SOLVE + '\n' + SOLVE_BINDINGS, exporter)
		exporter.write_text(s)
	print(f'Patched {upstream} for implicit gas bands, normal air terms and the low-rank gas solve; rebuild the JGSL target.')


if __name__ == '__main__':
	main()
