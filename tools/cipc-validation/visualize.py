"""Export C-IPC shell OBJ frames into a standalone, offline HTML mesh playback."""
import argparse
import json
from pathlib import Path
import re

parser = argparse.ArgumentParser()
parser.add_argument("output", type=Path)
args = parser.parse_args()
files = sorted(args.output.glob("shell*.obj"), key=lambda p: int(re.search(r"shell(\d+)", p.name)[1]))
if not files:
	parser.error("No C-IPC shell frames found; run the simulation first")
frames = []
faces = None
for path in files:
	vertices = []
	current_faces = []
	for line in path.read_text().splitlines():
		parts = line.split()
		if parts and parts[0] == "v":
			vertices.append([float(v) for v in parts[1:4]])
		elif parts and parts[0] == "f":
			ids = [int(v.split('/')[0]) - 1 for v in parts[1:]]
			for j in range(1, len(ids)-1):
				current_faces.append([ids[0], ids[j], ids[j+1]])
	if faces is None:
		faces = current_faces
	if current_faces != faces or (frames and len(vertices) != len(frames[0])):
		parser.error("Frame topology changed")
	frames.append(vertices)
metadata = json.loads((args.output / "metadata.json").read_text())
html = '''<!doctype html><meta charset="utf-8"><title>C-IPC tube validation</title>
<style>body{background:#18212a;color:white;font:16px sans-serif}canvas{width:90vw;height:80vh}input{width:50vw}</style>
<h2>C-IPC unpressurized tube — uncalibrated prototype</h2>
<button id="play">Play / pause</button> <input id="slider" type="range" min="0" value="0"><span id="info"></span>
<p>Drag to orbit. Playback uses simulated frame time, not solver wall time. Ground mesh included when configured; no air model.</p><canvas id="view"></canvas>
<script>
const frames=FRAMES, faces=FACES, dt=DT, height=HEIGHT;
const canvas=document.getElementById('view'), ctx=canvas.getContext('2d'), slider=document.getElementById('slider');
slider.max=frames.length-1; let frame=0,playing=false,angle=0.4,drag=null,last=0,elapsed=0;
canvas.onpointerdown=e=>{drag=e.clientX;canvas.setPointerCapture(e.pointerId)};
canvas.onpointermove=e=>{if(drag!==null){angle+=(e.clientX-drag)*0.01;drag=e.clientX}};
canvas.onpointerup=()=>drag=null;
slider.oninput=()=>{frame=Number(slider.value);playing=false};
document.getElementById('play').onclick=()=>playing=!playing;
function draw(time){
 if(last&&playing){elapsed+=(time-last)/1000;if(elapsed>=dt){frame=(frame+Math.floor(elapsed/dt))%frames.length;elapsed%=dt;}}last=time;
 canvas.width=canvas.clientWidth*devicePixelRatio;canvas.height=canvas.clientHeight*devicePixelRatio;
 ctx.fillStyle='#18212a';ctx.fillRect(0,0,canvas.width,canvas.height);
  const scale=Math.min(canvas.width,canvas.height)*0.70/height;
 const points=frames[frame].map(([x,y,z])=>[canvas.width/2+scale*(x*Math.cos(angle)+z*Math.sin(angle)),canvas.height*0.88-scale*y,-x*Math.sin(angle)+z*Math.cos(angle)]);
 const sorted=faces.slice().sort((a,b)=>a.reduce((s,i)=>s+points[i][2],0)-b.reduce((s,i)=>s+points[i][2],0));
 for(const f of sorted){ctx.beginPath();f.forEach((i,j)=>j?ctx.lineTo(points[i][0],points[i][1]):ctx.moveTo(points[i][0],points[i][1]));ctx.closePath();ctx.fillStyle='rgba(105,178,211,0.65)';ctx.fill();ctx.strokeStyle='#d4eef7';ctx.lineWidth=0.5;ctx.stroke();}
 slider.value=frame;document.getElementById('info').textContent=` Frame ${frame}/${frames.length-1}, simulation ${(frame*dt).toFixed(3)} s`;
 requestAnimationFrame(draw);
}requestAnimationFrame(draw);
</script>'''
html = html.replace('FRAMES', json.dumps(frames)).replace('FACES', json.dumps(faces)).replace('DT', str(metadata['frame_dt_s']))
html = html.replace('HEIGHT', str(metadata.get('height_m', 2.0)))
if metadata.get('geometry_only'):
	html = html.replace('C-IPC unpressurized tube — uncalibrated prototype', 'Product-scale geometry preview — no simulation')
target = args.output / 'playback.html'
target.write_text(html)
print(target)
