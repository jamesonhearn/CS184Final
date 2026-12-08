# Shot 22_energy_lineup: the three energy bookkeeping bugs side by side in one static shot (F-20, F-21, F-22, F-66).
# Separate from render_shots.ps1 (does not change any other shot). Run from the repo root in PowerShell:
#   .\tools\video\render_energy_lineup.ps1 -Blender "C:\Program Files\Blender Foundation\Blender 5.0\blender.exe"
#   .\tools\video\render_energy_lineup.ps1 -Blender ... -Draft      # 960x540, 16 samples, no motion blur (fast check)
#
# Five copies of the same case (paper_data energy set: head 85 %, 210 Pa, 3 s, released from a 40 deg lean), left to
# right in order of peak fabric kinetic energy. Placard: peak fabric KE, max lean (F-66).
#   energy-head85-corrected-3s      all three fixes                       1.69 J  28.6 deg
#   energy-head85-nofeedback-3s     F-21 undone: fabric work not charged to the blower    1.85 J  31.2 deg
#   energy-head85-jetspeed-3s       F-20 undone: turning force from throat jet speed      2.26 J  35.4 deg
#   energy-head85-velocitycarry-3s  F-22 undone: outside-air mass restarted each step     2.65 J  37.1 deg
#   energy-head85-allold-3s         all three bugs                        3.61 J  47.7 deg
# Simulated 0-3 s at half speed = 6 s, 181 frames. Static camera, slightly above the dancers.
# Output: out\video\shots\22_energy_lineup\frame_####.png, 22_energy_lineup.mp4, and out\video\gifs\22_energy_lineup.gif
# (needs ffmpeg on PATH for the mp4 and gif).
param(
	[Parameter(Mandatory = $true)][string]$Blender,
	[switch]$Draft
)
$ErrorActionPreference = 'Stop'
$V = 'out\video'
$name = '22_energy_lineup'
$quality = if ($Draft) { @('--res', '960x540', '--samples', '16') } else { @('--samples', '64', '--motion-blur') }
$shotArgs = @(
	"$V\energy-head85-corrected-3s.npz", "$V\energy-head85-nofeedback-3s.npz", "$V\energy-head85-jetspeed-3s.npz",
	"$V\energy-head85-velocitycarry-3s.npz", "$V\energy-head85-allold-3s.npz",
	'--style', 'gallery', '--camera', 'front', '--front-height', '0.9', '--spacing', '2.3',
	'--start', '0', '--end', '3', '--speed', '0.5',
	'--colors', '#3fb68b,#f2c36b,#f0954b,#e5643a,#c8323c', '--placard-scale', '1.8',
	'--label', 'All bugs fixed\n1.69 J, 29 deg', '--label', 'Blower not charged\n1.85 J, 31 deg',
	'--label', 'Jet-speed turning\n2.26 J, 35 deg', '--label', 'Air mass reset\n2.65 J, 37 deg',
	'--label', 'All three bugs\n3.61 J, 48 deg') + $quality

$dir = "$V\shots\$name"
New-Item -ItemType Directory -Force -Path $dir | Out-Null
Write-Host "=== $name" -ForegroundColor Cyan
& $Blender -b --python tools\video\render_dancer.py -- @shotArgs --out "$dir\frame_"
if ($LASTEXITCODE -ne 0) { throw "Blender failed on $name" }

$ffmpeg = Get-Command ffmpeg -ErrorAction SilentlyContinue
if (-not $ffmpeg) {
	Write-Host 'ffmpeg not on PATH. From WSL in out/video (one line each):'
	Write-Host "  ffmpeg -y -framerate 30 -i shots/$name/frame_%04d.png -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p shots/$name.mp4"
	Write-Host "  ffmpeg -y -i shots/$name.mp4 -vf `"fps=15,scale=960:-1:flags=lanczos,split[a][b];[a]palettegen=stats_mode=diff[p];[b][p]paletteuse=dither=sierra2_4a`" -loop 0 gifs/$name.gif"
	exit 0
}
& ffmpeg -loglevel error -y -framerate 30 -i "$dir\frame_%04d.png" -c:v libx264 -crf 16 -preset veryfast -pix_fmt yuv420p "$V\shots\$name.mp4"
Write-Host "  -> $V\shots\$name.mp4"
New-Item -ItemType Directory -Force -Path "$V\gifs" | Out-Null
& ffmpeg -loglevel error -y -i "$V\shots\$name.mp4" -vf "fps=15,scale=960:-1:flags=lanczos,split[a][b];[a]palettegen=stats_mode=diff[p];[b][p]paletteuse=dither=sierra2_4a" -loop 0 "$V\gifs\$name.gif"
Write-Host "  -> $V\gifs\$name.gif"
