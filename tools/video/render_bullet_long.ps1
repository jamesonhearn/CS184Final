# Shot 21_bullet_time_long: a longer bullet-time take of one fold with the pressure data panel, ~10 s, to talk over.
# Separate from render_shots.ps1 (does not change any other shot). Run from the repo root in PowerShell:
#   .\tools\video\render_bullet_long.ps1 -Blender "C:\Program Files\Blender Foundation\Blender 5.0\blender.exe"
#   .\tools\video\render_bullet_long.ps1 -Blender ... -Draft      # 960x540, 16 samples, no motion blur (fast check)
#
# What it shows: the 85 Pa 5.5 ft run (same dancer as 03/04), simulated 5.2-6.2 s at 0.1x speed = 10 s, 301 frames.
#   ~5.2 s       tube bent far over at a kink just above the base
#   ~5.2-5.8 s   the kink climbs the tube (5.5 s: mid height, 5.7 s: just below the head); air below it is high
#                pressure (dark), above it low (pale) - the diagonal band on the panel's pressure map
#   ~5.8-6.2 s   the kink leaves through the head and the tube stands back up (upright by ~6.1 s)
# (read from low-res test frames at 5.2 / 5.5 / 5.7 / 5.9 / 6.0 / 6.1 s and the panel; check against the render)
# Camera: slow 90 deg orbit over the 10 s (03 turns 60 deg in 5 s, so this turns about 25 % slower).
#
# Outputs (out\video\shots\):
#   21_bullet_time_long\frame_####.png, 21_bullet_time_long.mp4          the render
#   21_bullet_time_long_panel\frame_####.png                              data panel (already made; re-make below)
#   21_bullet_time_long_data.mp4                                          render with the panel overlaid (needs ffmpeg)
# Re-make the panel (only if the window or speed changes; WSL or any Python with numpy + matplotlib):
#   python3 tools/video/pressure_panel.py out/video/5p5ft-85pa-sd052-dthalf-12s.npz --start 5.2 --end 6.2 --speed 0.1 --out out/video/shots/21_bullet_time_long_panel/frame_
param(
	[Parameter(Mandatory = $true)][string]$Blender,
	[switch]$Draft
)
$ErrorActionPreference = 'Stop'
$V = 'out\video'
$name = '21_bullet_time_long'
$start = '5.2'; $end = '6.2'; $speed = '0.1'   # keep in step with the panel (see above)
$quality = if ($Draft) { @('--res', '960x540', '--samples', '16') } else { @('--samples', '64', '--motion-blur') }
$shotArgs = @("$V\5p5ft-85pa-sd052-dthalf-12s.npz", '--style', 'pressure', '--camera', 'orbit', '--orbit-deg', '90',
	'--start', $start, '--end', $end, '--speed', $speed, '--zoom', '1.1', '--pmin', '0', '--pmax', '75') + $quality

$dir = "$V\shots\$name"
New-Item -ItemType Directory -Force -Path $dir | Out-Null
Write-Host "=== $name" -ForegroundColor Cyan
& $Blender -b --python tools\video\render_dancer.py -- @shotArgs --out "$dir\frame_"
if ($LASTEXITCODE -ne 0) { throw "Blender failed on $name" }

$ffmpeg = Get-Command ffmpeg -ErrorAction SilentlyContinue
if (-not $ffmpeg) {
	Write-Host 'ffmpeg not on PATH. From WSL in out/video/shots (one line each):'
	Write-Host "  ffmpeg -y -framerate 30 -i $name/frame_%04d.png -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p $name.mp4"
	Write-Host "  ffmpeg -y -i $name.mp4 -framerate 30 -i $($name)_panel/frame_%04d.png -filter_complex `"[0:v][1:v]overlay=40:(H-h)/2`" -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p $($name)_data.mp4"
	exit 0
}
& ffmpeg -loglevel error -y -framerate 30 -i "$dir\frame_%04d.png" -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p "$V\shots\$name.mp4"
Write-Host "  -> $V\shots\$name.mp4"
if (Test-Path "$V\shots\$($name)_panel\frame_0001.png") {
	# a -Draft render is 960x540: scale the 620x1000 panel to the frame height so it still fits
	$ov = if ($Draft) { "[1:v]scale=-1:500[p];[0:v][p]overlay=20:(H-h)/2" } else { "[0:v][1:v]overlay=40:(H-h)/2" }
	& ffmpeg -loglevel error -y -i "$V\shots\$name.mp4" -framerate 30 -i "$V\shots\$($name)_panel\frame_%04d.png" -filter_complex $ov -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p "$V\shots\$($name)_data.mp4"
	Write-Host "  -> $V\shots\$($name)_data.mp4"
} else {
	Write-Host "  panel frames missing: make them with pressure_panel.py (command at the top of this script)"
}
