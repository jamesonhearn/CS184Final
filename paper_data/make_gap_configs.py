"""Configs for the gap runs (paper_data/run_gaps.sh), 2026-12-03. Run from the repo root:
    python3 paper_data/make_gap_configs.py
Only the blower-noise seed differs from the existing 5.5 ft configs (extra-5p5ft-*-shear-fan3.json, seed 1).
"""
import json, os

C = 'paper_data/configs'
for pa in ('115', '85'):
	base = json.load(open(f'{C}/extra-5p5ft-{pa}pa-shear-fan3.json'))
	for seed in (2, 3):
		cfg = json.loads(json.dumps(base))
		cfg['fan_noise_seed'] = seed
		cfg['comment'] = (f'Same as extra-5p5ft-{pa}pa-shear-fan3.json but blower noise seed {seed} '
						  f'(another random realisation) | base: ' + base.get('comment', '')[:200])
		path = f'{C}/gap-5p5ft-{pa}pa-shear-fan3-seed{seed}.json'
		json.dump(cfg, open(path, 'w'), indent=1)
		print('wrote', path)
