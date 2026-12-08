"""Write the air-chain configs for the paper-data runs into paper_data/configs/.

Run from the repo root: python3 paper_data/make_configs.py
Bases: cros_isolation/hold14-shear.json (2.9 cm Cros tube, held blower, pre-flow, wall shear)
and tools/cipc-validation/air-chain-12in-lookourway-arms-2100cfm-210pa-shear.json (10 ft)."""
import copy, json, math, os

root = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(root, 'configs')
os.makedirs(out, exist_ok=True)
P = os.path.join(root, '..', 'tools', 'cipc-validation')
cros = json.load(open(os.path.join(root, '..', 'cros_isolation', 'hold14-shear.json')))
tenft = json.load(open(os.path.join(P, 'air-chain-12in-lookourway-arms-2100cfm-210pa-shear.json')))


def write(name, cfg, note):
	cfg = copy.deepcopy(cfg)
	cfg['comment'] = note
	json.dump(cfg, open(os.path.join(out, name), 'w'), indent=1)


def coupling(cfg, mode):
	"""full: 64-band network, implicit volume response (the model). sealed: same bands, each band's
	air sealed during the cloth step (network replayed after). lumped: one torso band (+1 per arm),
	network, momentum loads on. uniform: one torso band (+1 per arm), momentum loads off: the
	uniform-pressure inflatable baseline with the same fan, outlets, fabric and outside air."""
	c = copy.deepcopy(cfg)
	if mode == 'sealed':
		c['gas_coupling'] = 'sealed'
		c.pop('step_control', None)
	elif mode in ('lumped', 'uniform'):
		c['bands'] = 1
		if 'arm_bands' in c:
			c['arm_bands'] = 1
		if mode == 'uniform':
			c.pop('momentum_flux', None)
	return c


# A/B. Uniform-pressure control ladder.
for v, n in ((14, 0.35), (18, 0.45)):
	base = dict(cros, fan_speed_start=n)
	for mode in ('sealed', 'lumped', 'uniform'):
		write(f'cros029-hold{v}-{mode}.json', coupling(base, mode),
			f'Cros 2.9 cm, blower held ~{v} m/s, pre-flow, wall shear; coupling ladder: {mode}.')
for mode in ('sealed', 'lumped', 'uniform'):
	write(f'10ft-210pa-shear-{mode}.json', coupling(tenft, mode),
		f'10 ft head60 armed dancer, 210 Pa, wall shear, pre-flow; coupling ladder: {mode}.')

# C. Energy-consistency before/after (10 ft, the corrections of F-20, F-21, F-22 switched off).
ec = copy.deepcopy(tenft)
variants = {
	'corrected': {},
	'jetspeed': {'momentum_flux': {'face_speed': 'jet'}},                  # F-20 off
	'nofeedback': {'momentum_flux': {'energy_feedback': False}},           # F-21 off
	'velocitycarry': {'outside_air': {'added_mass_carry': 'velocity'}},    # F-22 off
	'allold': {'momentum_flux': {'face_speed': 'jet', 'energy_feedback': False},
		'outside_air': {'added_mass_carry': 'velocity'}},
}
for tag, change in variants.items():
	c = copy.deepcopy(ec)
	for key, sub in change.items():
		c[key] = dict(c.get(key, {}), **sub)
	write(f'energy-{tag}.json', c, f'10 ft energy ledger case, 210 Pa, wall shear, pre-flow: {tag}.')

# D. Cros diameters (film profile default), held at 0.6/0.8/1.0 x the measured onset.
rho, f, L, pmax = 1.204, 0.02, 0.95, 2500.0
for tag, d, onset in (('015', 0.015, 20.9), ('022', 0.022, 27.7)):
	A = math.pi*d*d/4
	vtop = 1.2*onset
	p = 0.5*rho*vtop**2*(1+f*L/d)
	qmax = A*vtop/math.sqrt(1-p/pmax)
	weight_pa = 4*0.083*L*9.81/d
	for frac in (0.6, 0.8, 1.0):
		c = copy.deepcopy(cros)
		c['Q_fan_max'] = round(qmax, 6)
		c['fan_speed_start'] = round(frac/1.2, 4)
		write(f'cros{tag}-hold{int(frac*100):03d}.json', c,
			f'Cros {d*100:.1f} cm x 0.95 m, blower held at ~{frac:.1f} x the measured onset {onset} m/s '
			f'(~{frac*onset:.1f} m/s; fan speed {frac/1.2:.3f} of the curve sized for {vtop:.1f} m/s, 2500 Pa '
			f'shutoff, assumed), pre-flow, wall shear. Weight pressure {weight_pa:.0f} Pa.')

# E. Stand-up threshold, 2.9 cm (weight pressure ~107 Pa): held ~9, 10, 11 m/s (v ~ 40 n).
for v in (9, 10, 11):
	write(f'cros029-standup{v:02d}.json', dict(cros, fan_speed_start=round(v/40, 4)),
		f'Cros 2.9 cm, blower held ~{v} m/s (relative speed {v/40:.3f}), pre-flow, wall shear: '
		'does the tube stand? Cros et al. report the lower threshold at the weight pressure.')

# F. Performance: Cros 2.9 cm, 14 m/s, band counts.
for b in (32, 96):
	write(f'perf-bands{b}.json', dict(cros, bands=b), f'Cros 2.9 cm, 14 m/s held, {b} bands (timing).')
print('configs written to', out, ':', len(os.listdir(out)))
