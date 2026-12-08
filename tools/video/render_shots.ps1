# Render every shot of the final video (storyboard: Claude project "AirDancer", claude/video-storyboard-2026-12-04.md).
# Run from the repo root in PowerShell:
#   .\tools\video\render_shots.ps1 -Blender "C:\Program Files\Blender Foundation\Blender 5.0\blender.exe"
#   .\tools\video\render_shots.ps1 -Blender ... -Only 01,03        # just some shots
#   .\tools\video\render_shots.ps1 -Blender ... -Draft             # 960x540, 16 samples, no motion blur (fast check)
# Caches (out\video\*.npz) are made by tools/video/bake_run.py; the ones used here already exist.
# If ffmpeg is on PATH, each shot is also turned into out\video\shots\<name>.mp4.
param(
	[Parameter(Mandatory = $true)][string]$Blender,
	[string[]]$Only = @(),
	[switch]$Draft
)
$ErrorActionPreference = 'Stop'
$V = 'out\video'
$R = 'tools\video\render_dancer.py'
$common = if ($Draft) { @('--res', '960x540', '--samples', '16') } else { @('--samples', '64', '--motion-blur') }
$noBlur = @('17_progression')   # shots rendered without motion blur (camera moves past text)
$A = "$V\air_5p5ft-85pa-dthalf.npz"   # 85 Pa run baked with the air extras (flows, forces, throats) for 18-20
$P = "$V\prog"   # caches of the progression runs (bake_run.py)
$p55 = @('--pmin', '0', '--pmax', '75')   # one color scale for all 5.5 ft pressure shots (legend_0-75Pa.png)
$lot = @("$V\5p5ft-115pa-sd052-seed2-15s.npz", "$V\12in-lw-210pa-nocol-shear-head63-fan6-dthalf-12s.npz",
	"$V\5p5ft-85pa-sd052-dthalf-12s.npz", "$V\12in-lw-210pa-nocol-shear-fan3-heavy-12s.npz", "$V\5p5ft-115pa-sd052-seed3-15s.npz",
	'--offset', '2.0', '--offset', '-0.5', '--offset', '-0.3', '--offset', '0.5', '--offset', '0.8')

$shots = [ordered]@{
	# 0:00 hook. Mirrored, demo colors, demo framing. Model 4.6-10.3 s lines up with demo.mp4 13.9-19.6 s:
	# model lowest points 5.53 / 7.57 / 9.60 s vs demo 14.91 / 16.82 / 18.92 s (offset 9.3 s, within ~0.1 s).
	'01_match'        = @("$V\5p5ft-85pa-sd052-dthalf-12s.npz", '--style', 'match', '--mirror', '--start', '4.6', '--end', '10.3',
	                      '--fabric-color', '#153799', '--bg-color', '#e4be45') + $(if ($Draft) { @('--res', '540x540') } else { @() })
	# Technical 1 (7 s): starts close on the full-network dancer (left), pulls back to reveal its sealed twin
	# (right), which never folds while the full one folds three times
	'02_sealed_vs_full' = @("$V\5p5ft-85pa-sd052-dthalf-12s.npz", "$V\5p5ft-85pa-sd052-dthalf-sealed-12s.npz", '--style', 'pressure',
	                      '--camera', 'reveal', '--focus', '0', '--move', '0.45', '--start', '3.5', '--end', '10.5') + $p55
	# Technical 2 (5 s): the deepest fold and the re-inflation at 10x slow motion while the camera swings 60 deg
	'03_bullet_time'  = @("$V\5p5ft-85pa-sd052-dthalf-12s.npz", '--style', 'pressure', '--camera', 'orbit', '--orbit-deg', '60',
	                      '--start', '5.45', '--end', '5.95', '--speed', '0.1', '--zoom', '1.1') + $p55
	# Technical 3 (7.2 s): two fold-and-recover cycles at half speed, slow 90 deg orbit; data panel overlaid
	'04_hero_slowmo'  = @("$V\5p5ft-85pa-sd052-dthalf-12s.npz", '--style', 'pressure', '--camera', 'orbit', '--orbit-deg', '90',
	                      '--start', '4.6', '--end', '8.2', '--speed', '0.5') + $p55
	# 1:12 energy bug: all three corrections undone (left) vs corrected (right); 10 ft, head 85 %, 210 Pa
	'05_energy_bug'   = @("$V\energy-head85-allold-3s.npz", "$V\energy-head85-corrected-3s.npz", '--style', 'studio',
	                      '--start', '0', '--end', '3', '--speed', '0.75', '--zoom', '0.9')
	# montage / end card: 10 ft dancer, three folds, slow orbit
	'06_10ft_beauty'  = @("$V\12in-lw-210pa-nocol-shear-head63-fan6-dthalf-12s.npz", '--style', 'studio', '--camera', 'orbit',
	                      '--orbit-deg', '60', '--start', '4.0', '--end', '10.0')
	# montage: three seeds of the 5.5 ft dancer side by side (default step; visual only, no numbers on screen)
	'07_chorus_line'  = @("$V\5p5ft-115pa-sd052-seed1-15s.npz", "$V\5p5ft-115pa-sd052-seed2-15s.npz", "$V\5p5ft-115pa-sd052-seed3-15s.npz",
	                      '--style', 'studio', '--start', '2.0', '--end', '7.0')
	# optional: head vent 25 % (stands) / 60 % (bursts, then stands) / 64 % (keeps swaying); 10 ft, default step only
	'08_head_vent_row' = @("$V\12in-lw-210pa-nocol-shear-fan3-patent-12s.npz", "$V\12in-lw-210pa-nocol-shear-fan3-12s.npz",
	                      "$V\12in-lw-210pa-nocol-shear-fan3-head64-12s.npz", '--style', 'studio', '--start', '1.0', '--end', '9.0')

	# ---- car lot (revised 12-04 late). Lot order: 5.5ft seed2, 10ft head63, 5.5ft 85Pa (focus, centre front), 10ft heavy,
	# 5.5ft seed3; 5.5 ft dancers in front. Visual only: several of these runs use the default time step.
	'09_lot_pandown'  = $lot + @('--style', 'carlot', '--camera', 'pandown', '--start', '1.0', '--end', '11.0')
	# push-in on the 85 Pa dancer. 11 is the same camera with only that dancer, pressure-colored on the light stage;
	# the script crossfades 10 -> 11 (2.2-3.6 s) into 10_11_lot_to_stage.mp4 (7.2 s): the lot dissolves around the dancer,
	# then the solo dancer keeps folding on the stage
	'10_lot_pushin'   = $lot + @('--style', 'carlot', '--camera', 'pushin', '--focus', '2', '--move', '0.4', '--start', '3.8', '--end', '11.0')
	'11_lot_pushin_solo' = $lot + @('--style', 'pressure', '--layout', 'lot', '--solo', '2', '--camera', 'pushin', '--focus', '2',
	                      '--move', '0.4', '--start', '3.8', '--end', '11.0') + $p55
	# closing: from the 85 Pa dancer out to a high wide view (fade out in the editor)
	'12_lot_pullout'  = $lot + @('--style', 'carlot', '--camera', 'pullout', '--focus', '2', '--start', '1.0', '--end', '11.0')
	# ---- bloopers (13 is a separate Blender scene, see below)
	# 10 ft open tube, single-ring throats sealed the folds (F-05): it collapses into a heap and never gets back up
	'14_blooper_collapse' = @("$V\blooper\open-br430-2s.npz", '--style', 'studio', '--start', '0', '--end', '2', '--zoom', '1.4')
	# Cros film tube with the woven-fabric (tension-field) model creases like paper (F-43, F-44); 10x slow motion
	'15_blooper_crease'   = @("$V\blooper\c029-hold18-shear-bend10.npz", '--style', 'studio', '--no-ground', '--no-blower',
	                      '--start', '0', '--end', '0.23', '--speed', '0.1')
	# Cros tube collapses at 22 m/s; after a collapse one frame took minutes (F-38): freeze the last frame in the editor
	'16_blooper_stall'    = @("$V\blooper\c029-hold22-film.npz", '--style', 'studio', '--no-ground', '--no-blower',
	                      '--start', '0', '--end', '0.83', '--speed', '0.5')
	# ---- progression lineup (added 12-05): camera glides along runs in date order; each starts playing as the camera
	# arrives (--clip-start = run time it starts from), with a date placard; ends with a 4 s hold that moves in on the
	# final dancer. ~32 s; shorten with --track-dt (s per dancer). Rendered without motion blur so placards stay readable.
	'17_progression'  = @(
		"$P\textile-tube.npz", '--clip-start', '0', '--label', 'Nov 14\nfirst textile tube',
		"$P\baseline-smooth.npz", '--clip-start', '0', '--label', 'Nov 15\nsmoothed baseline',
		"$P\strain-limited-smooth.npz", '--clip-start', '0', '--label', 'Nov 15\nstrain limiting',
		"$P\flat-cap-drop-2s.npz", '--clip-start', '0', '--label', 'Nov 15\nflat cap, drop test',
		"$P\gravity-fabric10-2s-20261120.npz", '--clip-start', '0', '--label', 'Nov 20\ngravity test',
		"$P\woven-gravity-source01-8x25.npz", '--clip-start', '0', '--label', 'Nov 21\nwoven fabric',
		"$P\woven-gravity-source-contact-8x25.npz", '--clip-start', '0', '--label', 'Nov 21\nwoven + contact',
		"$P\implicit-3s.npz", '--clip-start', '0', '--label', 'Nov 23\nfirst air chain',
		"$P\open-br430-2s.npz", '--clip-start', '0', '--label', 'Nov 23\nsealed throats',
		"$P\12in-p220-4s.npz", '--clip-start', '0', '--label', 'Nov 25\n10 ft tube + blower',
		"$P\12in-p220-arms-c20-network-4s.npz", '--clip-start', '0', '--label', 'Nov 26\narms + gas network',
		"$P\12in-lw-head86-collapse-4s.npz", '--clip-start', '0.5', '--label', 'Nov 28\nfire-hose flutter',
		"$P\12in-lw-210pa-head85-b40-bl-6s.npz", '--clip-start', '0.5', '--label', 'Nov 29\nbend losses',
		"$P\12in-lw-210pa-head60-b40-k20000-8s.npz", '--clip-start', '2.0', '--label', 'Dec 1\nperpetual sway',
		"$P\12in-lw-210pa-nocol-shear-fan3-12s.npz", '--clip-start', '1.0', '--label', 'Dec 2\nbursts, then settles',
		"$P\12in-lw-210pa-nocol-shear-fan3-jw5-cf050-lam08-12s.npz", '--clip-start', '8.5', '--label', 'Dec 3\nfabric weight: fold + snap',
		"$V\5p5ft-85pa-sd052-dthalf-12s.npz", '--clip-start', '4.0', '--label', 'Dec 4\n5.5 ft, like the real one',
		'--style', 'gallery', '--camera', 'track', '--track-dt', '2.1', '--track-hold', '4',
		'--labels', 'screen')   # steady glide; caption fixed on screen, fading from one dancer to the next
	# ---- air / cloth interaction (added 12-05), same fold and timing as 04 (4.6-8.2 s at half speed)
	# 18: fabric colored by air speed, glowing rings at every 3rd throat (white = open, red = pinched), exhaust jets
	'18_air_flow'     = @($A, '--style', 'pressure', '--color-by', 'speed', '--rings', '3', '--jets', '--camera', 'orbit',
	                      '--orbit-deg', '90', '--zoom', '1.3', '--start', '4.6', '--end', '8.2', '--speed', '0.5')
	# 19: force arrows on every 2nd torso slice: turning force of the flow (orange) and Coriolis force (cyan)
	'19_air_forces'   = @($A, '--style', 'pressure', '--forces', '--camera', 'orbit', '--orbit-deg', '70', '--zoom', '1.2',
	                      '--start', '4.6', '--end', '8.2', '--speed', '0.5') + $p55
	# 20: cut-away (camera-facing fabric hidden) with a cross-section disc for every 2nd slice, pressure colored
	'20_cutaway_slices' = @($A, '--style', 'pressure', '--cutaway', '--discs', '--camera', 'orbit', '--orbit-deg', '60',
	                      '--cam-height', '0.95', '--zoom', '1.25', '--start', '4.6', '--end', '8.2', '--speed', '0.5') + $p55
}
# shot 13: packet solver's gas mesh inverting at the fold (F-04)
$packet = @("$V\blooper\elastic-geometry-comparison-1s-v1.npz", "$V\blooper\packet_failed_geometry.npz")

$ffmpeg = Get-Command ffmpeg -ErrorAction SilentlyContinue
foreach ($name in $shots.Keys) {
	if ($Only.Count -gt 0 -and -not ($Only | Where-Object { $name.StartsWith($_) })) { continue }
	$dir = "$V\shots\$name"
	New-Item -ItemType Directory -Force -Path $dir | Out-Null
	Write-Host "=== $name" -ForegroundColor Cyan
	$shotCommon = if ($noBlur -contains $name) { $common | Where-Object { $_ -ne '--motion-blur' } } else { $common }
	$shotArgs = $shots[$name] + $shotCommon + @('--out', "$dir\frame_")
	& $Blender -b --python $R -- @shotArgs
	if ($LASTEXITCODE -ne 0) { throw "Blender failed on $name" }
	if ($ffmpeg) {
		& ffmpeg -loglevel error -y -framerate 30 -i "$dir\frame_%04d.png" -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p "$V\shots\$name.mp4"
		Write-Host "  -> $V\shots\$name.mp4"
	}
}
if ($Only.Count -eq 0 -or ($Only | Where-Object { '13_blooper_packet'.StartsWith($_) })) {
	$dir = "$V\shots\13_blooper_packet"; New-Item -ItemType Directory -Force -Path $dir | Out-Null
	Write-Host "=== 13_blooper_packet" -ForegroundColor Cyan
	$pk = $packet + $(if ($Draft) { @('--res', '960x540', '--samples', '16') } else { @('--samples', '64', '--motion-blur') }) + @('--out', "$dir\frame_")
	& $Blender -b --python tools\video\render_packet_failure.py -- @pk
	if ($ffmpeg) { & ffmpeg -loglevel error -y -framerate 30 -i "$dir\frame_%04d.png" -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p "$V\shots\13_blooper_packet.mp4" }
}

# Real-vs-sim split screen from shot 01 (demo.mp4 13.9-19.6 s next to the render)
if ($ffmpeg -and (Test-Path "$V\shots\01_match.mp4") -and (Test-Path 'demo.mp4')) {
	& ffmpeg -loglevel error -y -ss 13.9 -i demo.mp4 -i "$V\shots\01_match.mp4" -filter_complex "[0:v]fps=30,scale=1080:1080,setsar=1[a];[1:v]scale=1080:1080,setsar=1[b];[a][b]hstack" -t 5.7 -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p "$V\shots\01_split_real_vs_sim.mp4"
	Write-Host "  -> $V\shots\01_split_real_vs_sim.mp4"
}
# Data panels (frames made by tools/video/pressure_panel.py, see README) overlaid on 03 and 04 -> <shot>_data.mp4
foreach ($pn in @('03_bullet_time', '04_hero_slowmo')) {
	if ($ffmpeg -and (Test-Path "$V\shots\$pn.mp4") -and (Test-Path "$V\shots\$($pn)_panel\frame_0001.png")) {
		& ffmpeg -loglevel error -y -i "$V\shots\$pn.mp4" -framerate 30 -i "$V\shots\$($pn)_panel\frame_%04d.png" -filter_complex "[0:v][1:v]overlay=40:(H-h)/2" -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p "$V\shots\$($pn)_data.mp4"
		Write-Host "  -> $V\shots\$($pn)_data.mp4"
	}
}
# Lot -> stage transition: crossfade shot 10 into shot 11 (same camera; the demo dancer stays put)
if ($ffmpeg -and (Test-Path "$V\shots\10_lot_pushin.mp4") -and (Test-Path "$V\shots\11_lot_pushin_solo.mp4")) {
	& ffmpeg -loglevel error -y -i "$V\shots\10_lot_pushin.mp4" -i "$V\shots\11_lot_pushin_solo.mp4" -filter_complex "[0:v][1:v]blend=all_expr='A*(1-clip((T-2.2)/1.4\,0\,1))+B*clip((T-2.2)/1.4\,0\,1)'" -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p "$V\shots\10_11_lot_to_stage.mp4"
	Write-Host "  -> $V\shots\10_11_lot_to_stage.mp4"
}
if (-not $ffmpeg) { Write-Host 'ffmpeg not on PATH: frames are in out\video\shots\<name>\ (see tools/video/README.md to make clips)' }
