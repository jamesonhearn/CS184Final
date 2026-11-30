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
  * and Set_Gas_Network, Gas_Network_Active (network gas coupling, see
    GAS_BANDS.h: bands share the air network's pressure response in the step)

  * and Set_Gas_Band_Surface, Gas_Band_Volumes_At (exact closed-surface band
    volumes in the gas energy, see GAS_BANDS.h)
  * and Add_Gas_Suction_Ring, Gas_Suction_Count, Gas_Suction_Pressures_At
    (Bernoulli wall suction at narrowings, see GAS_BANDS.h)
  * and Save_Mechanics_State, Restore_Mechanics_State (step control in tube.py)

  * Library/FEM/Shell/FABRIC.h (new): tension-field (wrinkling) membrane that
    replaces the Neo-Hookean membrane when Set_Fabric_Tension_Field(True), and
    fabric hysteresis / viscous damping (Set_Fabric_Hysteresis, Set_Fabric_Damping,
    Set_Fabric_Step_Start called before each native step); inactive by default

A checkout patched by an earlier version is upgraded in place: the header is
refreshed and only the missing lines are added.
"""
from pathlib import Path
import shutil
import sys

MARK = '// Project implicit gas bands'
MARK_AIR = '// Project normal air terms'
MARK_SOLVE = '// Project low-rank gas solve'
MARK_NET = '// Project gas network coupling'
MARK_EXACT = '// Project exact gas band volumes'
MARK_SUCTION = '// Project gas wall suction'
SUCTION_BINDINGS = '''	m.def("Add_Gas_Suction_Ring", &Add_Gas_Suction_Ring);
	m.def("Gas_Suction_Count", &Gas_Suction_Count);
	m.def("Gas_Suction_Pressures_At", &Gas_Suction_Pressures_At);
'''
MARK_STEP = '// Project gas step control'
MARK_FABRIC = '// Project fabric mechanics'
FABRIC_BINDINGS = '''	m.def("Set_Fabric_Tension_Field", &Set_Fabric_Tension_Field);
	m.def("Fabric_Tension_Field_Enabled", &Fabric_Tension_Field_Enabled);
	m.def("Set_Fabric_Tension_Field_Smoothing", &Set_Fabric_Tension_Field_Smoothing);
	m.def("Set_Fabric_Damping", &Set_Fabric_Damping);
	m.def("Fabric_Damping", &Fabric_Damping);
	m.def("Set_Fabric_Hysteresis", &Set_Fabric_Hysteresis);
	m.def("Set_Fabric_Hysteresis_Form", &Set_Fabric_Hysteresis_Form);
	m.def("Fabric_Hysteresis", &Fabric_Hysteresis);
	m.def("Set_Fabric_Step_Start", &Set_Fabric_Step_Start);
'''
FABRIC_SITES = (
	('            Compute_Membrane_Energy(Elem, staticSolve ? 1.0 : h, DBCb, X, nodeAttr, elemAttr, elasticityAttr, value);\n',
	 '            if (Fabric_Tension_Field_Enabled()) Compute_Fabric_Membrane_Energy(Elem, staticSolve ? 1.0 : h, DBCb, X, elemAttr, elasticityAttr, value); ' + MARK_FABRIC + '\n'
	 '            else Compute_Membrane_Energy(Elem, staticSolve ? 1.0 : h, DBCb, X, nodeAttr, elemAttr, elasticityAttr, value);\n'
	 '            if (!staticSolve) Compute_Fabric_Damping_Energy(Elem, h, DBCb, X, elemAttr, elasticityAttr, s, sHat, kappa_s, value); ' + MARK_FABRIC + '\n'),
	('            Compute_Membrane_Gradient(Elem, staticSolve ? 1.0 : h, DBCb, X, nodeAttr, elemAttr, elasticityAttr);\n',
	 '            if (Fabric_Tension_Field_Enabled()) Compute_Fabric_Membrane_Gradient(Elem, staticSolve ? 1.0 : h, DBCb, X, nodeAttr, elemAttr, elasticityAttr); ' + MARK_FABRIC + '\n'
	 '            else Compute_Membrane_Gradient(Elem, staticSolve ? 1.0 : h, DBCb, X, nodeAttr, elemAttr, elasticityAttr);\n'
	 '            if (!staticSolve) Compute_Fabric_Damping_Gradient(Elem, h, DBCb, X, nodeAttr, elemAttr, elasticityAttr, s, sHat, kappa_s); ' + MARK_FABRIC + '\n'),
	('            Compute_Membrane_Hessian(Elem, staticSolve ? 1.0 : h, projectSPD, DBCb, X, nodeAttr, elemAttr, elasticityAttr, triplets);\n',
	 '            if (Fabric_Tension_Field_Enabled()) Compute_Fabric_Membrane_Hessian(Elem, staticSolve ? 1.0 : h, projectSPD, DBCb, X, elemAttr, elasticityAttr, triplets); ' + MARK_FABRIC + '\n'
	 '            else Compute_Membrane_Hessian(Elem, staticSolve ? 1.0 : h, projectSPD, DBCb, X, nodeAttr, elemAttr, elasticityAttr, triplets);\n'
	 '            if (!staticSolve) Compute_Fabric_Damping_Hessian(Elem, h, projectSPD, DBCb, X, elemAttr, elasticityAttr, s, sHat, kappa_s, triplets); ' + MARK_FABRIC + '\n'))
STEP_BINDINGS = '''	m.def("Save_Mechanics_State", &Save_Mechanics_State);
	m.def("Restore_Mechanics_State", &Restore_Mechanics_State);
'''
EXACT_BINDINGS = '''	m.def("Set_Gas_Band_Surface", &Set_Gas_Band_Surface);
	m.def("Gas_Band_Volumes_At", &Gas_Band_Volumes_At);
'''
NET_BINDINGS = '''	m.def("Set_Gas_Network", &Set_Gas_Network);
	m.def("Gas_Network_Active", &Gas_Network_Active);
	m.def("Gas_Solve_Timing_Values", &Gas_Solve_Timing_Values);
	m.def("Reset_Gas_Solve_Timing", &Reset_Gas_Solve_Timing);
	m.def("Set_Gas_Network_Trapped", &Set_Gas_Network_Trapped);
'''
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
	shutil.copyfile(Path(__file__).resolve().parent/'cipc_gas_bands'/'FABRIC.h', shell/'FABRIC.h')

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
	s = exporter.read_text()
	if MARK_NET in s and 'Gas_Solve_Timing_Values' not in s:
		anchor = '	m.def("Gas_Network_Active", &Gas_Network_Active);\n'
		s = replace_once(s, anchor, anchor + '	m.def("Gas_Solve_Timing_Values", &Gas_Solve_Timing_Values);\n'
			'	m.def("Reset_Gas_Solve_Timing", &Reset_Gas_Solve_Timing);\n', exporter)
		exporter.write_text(s)
	if MARK_NET in s and 'Set_Gas_Network_Trapped' not in s:
		anchor = '	m.def("Gas_Network_Active", &Gas_Network_Active);\n'
		s = replace_once(s, anchor, anchor + '	m.def("Set_Gas_Network_Trapped", &Set_Gas_Network_Trapped);\n', exporter)
		exporter.write_text(s)
	if MARK_NET not in s:
		anchor = '	m.def("Gas_Low_Rank_Enabled", &Gas_Low_Rank_Enabled);\n'
		s = replace_once(s, anchor, anchor + '    ' + MARK_NET + '\n' + NET_BINDINGS, exporter)
		exporter.write_text(s)
	s = exporter.read_text()
	if MARK_EXACT not in s:
		anchor = '	m.def("Gas_Network_Active", &Gas_Network_Active);\n'
		s = replace_once(s, anchor, anchor + '    ' + MARK_EXACT + '\n' + EXACT_BINDINGS, exporter)
		exporter.write_text(s)
	s = exporter.read_text()
	if MARK_SUCTION not in s:
		anchor = '	m.def("Gas_Network_Active", &Gas_Network_Active);\n'
		s = replace_once(s, anchor, anchor + '    ' + MARK_SUCTION + '\n' + SUCTION_BINDINGS, exporter)
		exporter.write_text(s)
	s = exporter.read_text()
	if MARK_STEP not in s:
		anchor = '	m.def("Gas_Network_Active", &Gas_Network_Active);\n'
		s = replace_once(s, anchor, anchor + '    ' + MARK_STEP + '\n' + STEP_BINDINGS, exporter)
		exporter.write_text(s)
	s = potential.read_text()
	if MARK_FABRIC not in s:
		s = replace_once(s, '#include <FEM/Shell/GAS_BANDS.h> ' + MARK + '\n',
			'#include <FEM/Shell/GAS_BANDS.h> ' + MARK + '\n#include <FEM/Shell/FABRIC.h> ' + MARK_FABRIC + '\n', potential)
		for plain, fabric in FABRIC_SITES:
			s = replace_once(s, plain, fabric, potential)
		potential.write_text(s)
	s = exporter.read_text()
	if MARK_FABRIC in s and 'Set_Fabric_Tension_Field_Smoothing' not in s:
		anchor = '	m.def("Fabric_Tension_Field_Enabled", &Fabric_Tension_Field_Enabled);\n'
		s = replace_once(s, anchor, anchor + '	m.def("Set_Fabric_Tension_Field_Smoothing", &Set_Fabric_Tension_Field_Smoothing);\n', exporter)
		exporter.write_text(s)
	if MARK_FABRIC in s and 'Set_Fabric_Hysteresis_Form' not in s:
		anchor = '	m.def("Set_Fabric_Hysteresis", &Set_Fabric_Hysteresis);\n'
		s = replace_once(s, anchor, anchor + '	m.def("Set_Fabric_Hysteresis_Form", &Set_Fabric_Hysteresis_Form);\n', exporter)
		exporter.write_text(s)
	if MARK_FABRIC not in s:
		anchor = '	m.def("Gas_Network_Active", &Gas_Network_Active);\n'
		s = replace_once(s, anchor, anchor + '    ' + MARK_FABRIC + '\n' + FABRIC_BINDINGS, exporter)
		exporter.write_text(s)
	print(f'Patched {upstream} for implicit gas bands, normal air terms and the low-rank gas solve; rebuild the JGSL target.')


if __name__ == '__main__':
	main()
