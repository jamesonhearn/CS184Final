"""Adapter accounting checks with fake mechanics and the real air/geometry module."""
import argparse
import math
from pathlib import Path
import sys
import types

parser=argparse.ArgumentParser()
parser.add_argument('--module-dir',type=Path,required=True)
args=parser.parse_args()
sys.path.insert(0,str(args.module_dir.resolve()))
import cipc_air
class Vec(list):
	pass
fake=types.ModuleType('JGSL')
fake.surface_positions=lambda x:[Vec(p) for p in x]
sys.modules['JGSL']=fake
from pressure_adapter import PressureAdapter
import tempfile
with tempfile.TemporaryDirectory() as directory:
	mesh=Path(directory)/'tube.obj'
	columns,rows=8,3
	x=[]; faces=[]
	for row in range(rows):
		for k in range(columns):
			theta=2*math.pi*k/columns
			x.append([.15*math.cos(theta),row*.5,.15*math.sin(theta)])
	for row in range(rows-1):
		for k in range(columns):
			a=row*columns+k;b=row*columns+(k+1)%columns;c=a+columns;d=b+columns
			faces.extend([[a,c,b],[b,c,d]])
	mesh.write_text('\n'.join('f '+' '.join(str(i+1) for i in f) for f in faces))
	sim=types.SimpleNamespace(X=x+[[10,0,0]],bodyForce=[0,-.1,0]*25)
	adapter=PressureAdapter(sim,mesh,columns,rows,module_dir=args.module_dir,prescribed_pressure=100)
	initial=list(sim.bodyForce)
	observed=[]
	def step(dt):
		observed.append(list(sim.bodyForce))
		assert sim.bodyForce[-3:]==[0,0,0]
		assert abs(sum(sim.bodyForce[3*i+1] for i in range(24))+2.4)<1e-12
	adapter.advance(.01,step); adapter.advance(.01,step)
	assert observed[0]==observed[1], 'pressure accumulated between steps'
	assert list(sim.bodyForce)==adapter.base
	assert len(adapter.records)==2
	adapter.reset(); assert not adapter.records
	params=cipc_air.AirParams(); params.substeps=10
	chamber=PressureAdapter(sim,mesh,columns,rows,module_dir=args.module_dir,air_params=params)
	chamber.advance(.01,step)
	assert abs(chamber.records[-1]['mass_balance_error_kg'])<1e-12
	try:
		chamber.advance(.01,lambda dt: (_ for _ in ()).throw(RuntimeError('mechanics failed')))
	except RuntimeError: pass
	else: raise AssertionError('failure was swallowed')
	assert chamber.failed and list(sim.bodyForce)==chamber.base
	print('PASS: pressure replacement, gravity, obstacle exclusion, reset, chamber mass and failed-step isolation')
