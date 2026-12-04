"""Configs for the single-factor coupling ablation (paper_data/run_ablation.sh). Run from the repo root:
    python3 paper_data/make_ablation_configs.py
Writes paper_data/configs/abl-*.json.

Why: the coupling ladder's sealed 10 ft config differed from the full run in three ways at once (gas_coupling,
no blower noise, no step control), and ran at the default time step. Here each arm changes one thing from the
dt/2 runs already done (out/airchain/5p5ft-85pa-sd052-dthalf-12s, ...-head63-fan6-dthalf-12s = arm A, full):
  B  nostep : full network, step control off           (A vs B = effect of step control)
  C  sealed : bands sealed during the step, noise kept (B vs C = effect of the in-step cross-band response;
              step control is off in both, since the adapter only enables it for gas_coupling "network")
"""
import json, os

P = 'tools/cipc-validation'
C = 'paper_data/configs'
BASES = {
	'5p5ft-85pa': f'{C}/extra-5p5ft-85pa-shear-fan3.json',
	'10ft-head63': f'{P}/air-chain-12in-lookourway-arms-2100cfm-210pa-shear-fan6.json',
}
for tag, path in BASES.items():
	base = json.load(open(path))
	assert base.get('gas_coupling', 'network') == 'network', path
	assert not (base.get('wall_flow_loads') or {}).get('static_pressure', False), 'static wall pressure needs network coupling'
	nostep = json.loads(json.dumps(base))
	nostep['step_control'] = {'enabled': False, 'comment': 'ablation B: step control off'}
	sealed = json.loads(json.dumps(base))
	sealed['gas_coupling'] = 'sealed'
	sealed.pop('step_control', None)   # inactive for sealed coupling anyway
	for arm, cfg in (('nostep', nostep), ('sealed', sealed)):
		cfg['comment'] = f'Ablation {arm} of {os.path.basename(path)} (only this changed) | base: ' + base.get('comment', '')[:200]
		out = f'{C}/abl-{tag}-{arm}.json'
		json.dump(cfg, open(out, 'w'), indent=1)
		print('wrote', out)
