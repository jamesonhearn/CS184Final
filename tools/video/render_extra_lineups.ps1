# Static lineup shots for the slides (separate from render_shots.ps1; does not change any other shot):
#   23_coupling_ladder  Cros 2.9 cm tube at 18 m/s, 1 s, four air models (full / sealed / one chamber / uniform)
#   24_seed_lineup      5.5 ft dancer at 115 Pa, three random seeds, 0-7 s
#   25_cros_speed       Cros 2.9 cm tube (full model) with the air held at 12 / 14 / 18 m/s, 1 s
# The Cros tubes move only millimetres in 1 s, so 23 and 25 multiply the sideways motion by 5 (--exaggerate 5);
# the shot says so in its top-left note. The charts that go with them are in out\video\charts\.
# Run from the repo root in PowerShell:
#   .\tools\video\render_extra_lineups.ps1 -Blender "C:\Program Files\Blender Foundation\Blender 5.0\blender.exe"
#   .\tools\video\render_extra_lineups.ps1 -Blender ... -Only 24        # one shot
#   .\tools\video\render_extra_lineups.ps1 -Blender ... -Draft          # 960x540, 16 samples, no motion blur
# Outputs: out\video\shots\<shot>\frame_####.png, out\video\shots\<shot>.mp4, out\video\gifs\<shot>.gif (mp4 and gif
# need ffmpeg on PATH).
# Placard numbers: growth rates of the tip swing from paper_data RESULTS.md section 2 (lumped run matched to the full
# network's exit speed).
param(
	[Parameter(Mandatory = $true)][string]$Blender,
	[string[]]$Only = @(),
	[switch]$Draft
)
$ErrorActionPreference = 'Stop'
$V = 'out\video'
$C = "$V\cros"
$quality = if ($Draft) { @('--res', '960x540', '--samples', '16') } else { @('--samples', '64', '--motion-blur') }
$cros = @('--style', 'gallery', '--camera', 'front', '--front-height', '1.2', '--spacing', '1.1', '--zoom', '0.85',
	'--start', '0', '--end', '1', '--speed', '0.25', '--exaggerate', '5', '--placard-scale', '0.6', '--placard-gap', '0.3')
$shots = [ordered]@{
	'23_coupling_ladder' = @("$C\c029-hold18-film.npz", "$C\cros029-hold18-sealed.npz", "$C\cros029-hold18-lumped-matched.npz",
		"$C\cros029-hold18-uniform.npz") + $cros + @(
		'--colors', '#ff7a1a,#f2b36b,#8fa3b8,#7d8796',
		'--note', 'Cros 2.9 cm tube, air at 18 m/s\nsideways motion x5',
		'--label', 'Full network\ngrowth 5.5 /s', '--label', 'Sealed slices\ngrowth 5.3 /s',
		'--label', 'One chamber\ngrowth 1.3 /s', '--label', 'Uniform pressure\nno swing')
	'24_seed_lineup' = @("$V\5p5ft-115pa-sd052-seed1-15s.npz", "$V\5p5ft-115pa-sd052-seed2-15s.npz", "$V\5p5ft-115pa-sd052-seed3-15s.npz",
		'--style', 'gallery', '--camera', 'front', '--front-height', '1.0', '--spacing', '1.6', '--zoom', '0.95',
		'--start', '0', '--end', '7', '--speed', '1', '--no-orient',
		'--colors', '#3b7dd8,#d98b1e,#3aa874', '--placard-scale', '0.9', '--placard-gap', '0.7',
		'--label', 'Seed 1', '--label', 'Seed 2', '--label', 'Seed 3',
		'--note', '5.5 ft dancer, 115 Pa, identical settings\nonly the random seed of the blower noise differs')
	'25_cros_speed' = @("$C\c029-hold12-film.npz", "$C\c029-hold14-film.npz", "$C\c029-hold18-film.npz") + $cros + @(
		'--colors', '#fdae6b,#f16913,#d94801',
		'--note', 'Cros 2.9 cm tube, full air model\nsideways motion x5. Real tube: still until 33 m/s',
		'--label', 'Air 12 m/s', '--label', 'Air 14 m/s', '--label', 'Air 18 m/s')
}
$ffmpeg = Get-Command ffmpeg -ErrorAction SilentlyContinue
New-Item -ItemType Directory -Force -Path "$V\gifs" | Out-Null
foreach ($name in $shots.Keys) {
	if ($Only.Count -gt 0 -and -not ($Only | Where-Object { $name.StartsWith($_) })) { continue }
	$dir = "$V\shots\$name"
	New-Item -ItemType Directory -Force -Path $dir | Out-Null
	Write-Host "=== $name" -ForegroundColor Cyan
	$shotArgs = $shots[$name] + $quality + @('--out', "$dir\frame_")
	& $Blender -b --python tools\video\render_dancer.py -- @shotArgs
	if ($LASTEXITCODE -ne 0) { throw "Blender failed on $name" }
	if ($ffmpeg) {
		& ffmpeg -loglevel error -y -framerate 30 -i "$dir\frame_%04d.png" -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p "$V\shots\$name.mp4"
		& ffmpeg -loglevel error -y -i "$V\shots\$name.mp4" -vf "fps=15,scale=960:-1:flags=lanczos,split[a][b];[a]palettegen=stats_mode=diff[p];[b][p]paletteuse=dither=sierra2_4a" -loop 0 "$V\gifs\$name.gif"
		Write-Host "  -> $V\shots\$name.mp4, $V\gifs\$name.gif"
	} else {
		Write-Host "  ffmpeg not on PATH: make the mp4/gif from WSL (see render_energy_lineup.ps1 for the commands)"
	}
}
