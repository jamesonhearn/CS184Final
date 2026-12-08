"""Configs for the extra data runs (paper_data/run_extra.sh). Run from the repo root:
    python3 paper_data/make_extra_configs.py
Writes paper_data/configs/extra-*.json. Nothing here changes the model; only seeds and blower speeds differ.
"""
import json, math, os

P = 'tools/cipc-validation'
C = 'paper_data/configs'
os.makedirs(C, exist_ok=True)


def load(path):
	return json.load(open(path))


def write(name, cfg, note):
	cfg = dict(cfg)
	cfg['comment'] = note + ' | base: ' + cfg.get('comment', '')[:200]
	json.dump(cfg, open(os.path.join(C, name), 'w'), indent=1)
	print('wrote', os.path.join(C, name))


# A. 10 ft cycle runs: second noise realisation of the 0.13 kg/m2 jet-wander-5 run.
base = load(f'{P}/air-chain-12in-lookourway-arms-2100cfm-210pa-shear-fan3-jw5-cf050.json')
seedb = json.loads(json.dumps(base))
seedb['momentum_flux']['jet_wander_seed'] = 11
seedb['fan_noise_seed'] = 2
write('extra-10ft-jw5-cf050-seedB.json', seedb,
      'Same as ...-fan3-jw5-cf050 but jet wander seed 11 and blower noise seed 2 (second random realisation)')

# C. Matched-speed coupling ladder. The one-band rungs reached higher exit speed at the same blower setting
# (lumped/uniform 16.2 / 20.8 m/s vs full 14.0 / 18.0 m/s), so their blower speed is scaled by the measured ratio.
for v, n, ratio in ((14, 0.35, 14.0 / 16.2), (18, 0.45, 18.0 / 20.8)):
	for mode in ('lumped', 'uniform'):
		c = load(f'{C}/cros029-hold{v}-{mode}.json')
		c['fan_speed_start'] = round(n * ratio, 4)
		write(f'extra-cros029-hold{v}-{mode}-matched.json', c,
		      f'Coupling ladder {mode}, blower x{ratio:.3f} so exit speed matches the full network (~{v} m/s)')

# D. Low-rank (Woodbury) vs dense gas solve on the same sealed-band step (dense blocks need sealed coupling).
for mode in ('low_rank', 'dense'):
	c = load(f'{C}/cros029-hold18-sealed.json')
	c['gas_hessian'] = mode
	write(f'extra-cros029-hold18-sealed-{mode}.json', c,
	      f'Solver agreement test: sealed bands, gas_hessian {mode}; compare vertex paths with the other mode')

# E. 5.5 ft dancer (LookOurWay Air Dancers Original, 5.5 in / 45 W blower; the clip demo.mp4).
# Geometry: the clip gives torso width / height 0.102 and arms at 0.70-0.80 H, i.e. the 10 ft model's proportions
# (0.100, 0.75), so the 10 ft profile is scaled by 5.5/10 = 0.55. Blower: no published curve. Froude similarity with
# the 10 ft 2100 CFM / 210 Pa curve gives shutoff 210 x 0.55 = 115.5 Pa and free flow 0.9911 x 0.55^2.5 = 0.2219 m3/s
# (470 CFM); its peak air power 0.385 p Q = 9.9 W is ~22 % of the listed 45 W, the same efficiency as the 10 ft
# blower (80 W of 373 W). 85 and 160 Pa bracket it at the same blower shape (affinity laws: Q x sqrt(p ratio)).
prof = load(f'{P}/profiles/air-dancer-10ft-coated-nylon-arms-head60-mu010.json')
p55 = json.loads(json.dumps(prof))
p55['name'] = 'air-dancer-5p5ft-coated-nylon-arms-head60-mu010'
p55['height_m'] = round(5.5*0.3048, 4)
p55['diameter_m'] = round(0.55*0.3048, 5)
p55['provenance']['geometry'] = ('LookOurWay Air Dancers Original 5.5 ft (attachment height 5.5 ft, 6 ft on the 5.5 in blower). '
	'Diameter from demo.mp4: torso width 0.102 of height (10 ft model 0.100), arms at 0.70-0.80 H; the 10 ft profile '
	'scaled by 0.55 (diameter 6.6 in; the blower outlet is 5.5 in). Arms by tube.py --arms default proportions.')
p55['provenance']['mounting'] = 'Inlet loop at tube.py\'s fixed 0.45 m elevation (real unit ~0.15 m); matters only if the head reaches the floor'
json.dump(p55, open(f'{P}/profiles/air-dancer-5p5ft-coated-nylon-arms-head60-mu010.json', 'w'), indent=2)
print('wrote', f'{P}/profiles/air-dancer-5p5ft-coated-nylon-arms-head60-mu010.json')
base55 = load(f'{P}/air-chain-12in-lookourway-arms-2100cfm-210pa-shear-fan3.json')
for pa in (85, 115.5, 160):
	c = json.loads(json.dumps(base55))
	c['p_fan_max'] = pa
	c['Q_fan_max'] = round(0.2219*math.sqrt(pa/115.5), 4)
	write(f'extra-5p5ft-{int(pa)}pa-shear-fan3.json', c,
	      f'5.5 ft dancer, 5.5 in blower ESTIMATED by Froude scaling of the 10 ft curve: shutoff {pa} Pa, free flow {c["Q_fan_max"]} m3/s; '
	      'quadratic curve, wall shear, pre-flow, 3 % blower noise')

# B. Cros 2.9 cm stand-up below the earlier 9-11 m/s points (weight pressure ~107 Pa). v ~ 40 n m/s.
stand = load(f'{C}/cros029-standup09.json')
for v in (3, 5, 6, 7, 8):
	write(f'extra-cros029-standup{v:02d}.json', dict(stand, fan_speed_start=round(v / 40, 4)),
	      f'Cros 2.9 cm, blower held ~{v} m/s (relative speed {v/40:.4f}), pre-flow, wall shear: lowest flow at which the film tube still stands')
