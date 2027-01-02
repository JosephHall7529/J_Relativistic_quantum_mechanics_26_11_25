const $=id=>document.getElementById(id)
const field=$('field'),clock=$('clock'),past=[],future=[]
let cells=landscape('Pair'),model,heat,topDensity,zoom=false,erase=false
let drag=null,animation=null,appliedCells=cells.slice()
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x))
function canvas(el){
  const W=el.clientWidth,H=el.clientHeight,d=devicePixelRatio
  el.width=W*d;el.height=H*d
  const g=el.getContext('2d')
  g.scale(d,d);g.font='12px monospace'
  return {W,H,g}
}
function line(g,color,x,y,u,v){
  g.strokeStyle=color;g.beginPath();g.moveTo(x,y);g.lineTo(u,v);g.stroke()
}
function axis(g,W,H,lo,hi){
  g.fillStyle='#b4c7d7'
  for(let i=0;i<=4;i++){
    const x=34+(W-48)*i/4
    line(g,'#30485b',x,10,x,H-22)
    g.textAlign='center';g.fillText(lo+(hi-lo)*i/4,x,H-6)
  }
  g.textAlign='left'
}
function drawField(){
  const {W,H,g}=canvas(field),Y=v=>10+(3-v)*(H-32)/6
  axis(g,W,H,-8,12)
  for(const v of [-3,0,3]){
    line(g,v?'#30485b':'#adc0d3',34,Y(v),W-14,Y(v))
    g.fillStyle='#b4c7d7';g.fillText(v,8,Y(v)+4)
  }
  const dx=(W-48)/320
  cells.forEach((v,j)=>{
    g.fillStyle=v>0?'#ffc079':'#ad92ff'
    g.fillRect(34+j*dx,Y(0),dx+.4,Y(v)-Y(0))
  })
  g.setLineDash([5,4])
  const energy=Y((+$('p').value)**2/2)
  line(g,'#ffc079',34,energy,W-14,energy)
  $('undo').disabled=!past.length;$('redo').disabled=!future.length
  $('pv').value=$('p').value;$('sv').value=$('s').value
  $('bv').value=((2*$('brush').value+1)/16).toFixed(2)
}
function mapImage(){
  const img=document.createElement('canvas')
  img.width=640;img.height=241
  const g=img.getContext('2d'),pixels=g.createImageData(640,241)
  model.frames.forEach(({rho},i)=>{
    for(let j=0;j<640;j++){
      const v=Math.sqrt(rho[448+j]/topDensity),k=4*(640*i+j)
      pixels.data[k]=10+220*v*v;pixels.data[k+1]=22+230*v
      pixels.data[k+2]=36+185*v;pixels.data[k+3]=255
    }
  })
  g.putImageData(pixels,0,0)
  return img
}
function shadePotential(g,X,y,h){
  appliedCells.forEach((v,j)=>{
    if(Math.abs(v)<1e-8)return
    g.fillStyle=v>0?'#ffc07935':'#ad92ff35'
    g.fillRect(X(j/16-8),y,X((j+1)/16-8)-X(j/16-8)+.25,h)
  })
}
function drawApplied(lo,hi){
  const {W,H,g}=canvas($('applied')),X=x=>34+(x-lo)*(W-48)/(hi-lo),Y=v=>10+(3-v)*(H-32)/6
  axis(g,W,H,lo,hi)
  for(const v of [-3,0,3]){line(g,'#30485b',34,Y(v),W-14,Y(v));g.fillStyle='#b4c7d7';g.fillText(v,8,Y(v)+4)}
  appliedCells.forEach((v,j)=>{if(Math.abs(v)<1e-8)return;g.fillStyle=v>0?'#ffc079':'#ad92ff';g.fillRect(X(j/16-8),Y(0),X((j+1)/16-8)-X(j/16-8)+.25,Y(v)-Y(0))})
  g.setLineDash([5,4]);line(g,'#edf4fa',34,Y((+$('p').value)**2/2),W-14,Y((+$('p').value)**2/2));g.setLineDash([])
}
function drawEnergy(i,lo,hi){
 const f=model.frames[i],initial=model.frames[0].totalEnergy
 $('energyValues').textContent='T = '+f.kinetic.toFixed(5)+' · V = '+f.potentialEnergy.toFixed(5)+' · H = '+f.totalEnergy.toFixed(5)+' · ΔH = '+(f.totalEnergy-initial).toExponential(2)
 const {W,H,g}=canvas($('energyTrace')),keys=['kinetic','potentialEnergy','totalEnergy'],colors=['#61e5cb','#baa5ff','#edf4fa']
 const vals=model.frames.flatMap(f=>keys.map(k=>f[k])),low=Math.min(0,...vals),high=Math.max(.1,...vals),pad=.08*(high-low),X=n=>42+(W-56)*n/240,Y=v=>H-24-(H-40)*(v-low+pad)/(high-low+2*pad)
 for(const v of [low,0,high]){line(g,'#30485b',42,Y(v),W-14,Y(v));g.fillStyle='#b4c7d7';g.fillText(v.toFixed(2),2,Y(v)+4)}
 for(const t of [0,12,24,36]){g.fillStyle='#b4c7d7';g.fillText(t,X(t/ .15)-6,H-5)}
 keys.forEach((k,c)=>{g.beginPath();model.frames.forEach((f,n)=>{if(n===0)g.moveTo(X(n),Y(f[k]));else g.lineTo(X(n),Y(f[k]))});g.strokeStyle=colors[c];g.lineWidth=2;g.stroke()})
 line(g,'#ffc079',X(i),10,X(i),H-24)
 const el=$('phasePlot');el.hidden=!$('showPhase').checked;if(el.hidden)return
 const q=canvas(el),px=x=>34+(x-lo)*(q.W-48)/(hi-lo),amp=Math.sqrt(topDensity)*1.5,py=v=>q.H/2-v*(q.H-36)/(2*amp)
 axis(q.g,q.W,q.H,lo,hi);shadePotential(q.g,px,10,q.H-32);line(q.g,'#69839c',34,py(0),q.W-14,py(0));q.g.beginPath()
 for(let n=0;n<f.real.length;n++){const x=(n+.5-1536)/16;if(x<lo||x>hi)continue;q.g.lineTo(px(x),py(f.real[n]))}
 q.g.strokeStyle='#61e5cb';q.g.lineWidth=1.5;q.g.stroke()
}
function draw(){
  const i=+clock.value,{rho,mass}=model.frames[i]
  $('time').value='t '+(i*.15).toFixed(2)
  const bars=document.querySelectorAll('#parts i')
  ;['left','middle','right'].forEach((id,j)=>{
    $(id).textContent=['Left','Region','Right'][j]+' '+(100*mass[j]).toFixed(2)+'%'
    bars[j].style.width=100*mass[j]+'%'
  })
  const {W,H,g}=canvas($('density')),lo=zoom?-8:-40,hi=zoom?12:40
  const X=x=>34+(x-lo)*(W-48)/(hi-lo),Y=y=>H-22-(H-34)*y/topDensity
  axis(g,W,H,lo,hi)
  shadePotential(g,X,10,H-32)
  drawApplied(lo,hi)
  drawEnergy(i,lo,hi)
  g.fillStyle='#b4c7d7';g.fillText('|ψ|²',1,12);g.fillText(topDensity.toFixed(2),1,28)
  const start=768+lo*8,count=(hi-lo)*8
  g.beginPath()
  for(let j=start;j<start+count;j++)g.lineTo(X(model.x(j)),Y(rho[j]))
  g.strokeStyle='#61e5cb';g.lineWidth=2;g.stroke()
  g.lineTo(X(hi),Y(0));g.lineTo(X(lo),Y(0));g.fillStyle='#61e5cb30';g.fill()
  const m=canvas($('map'))
  m.g.drawImage(heat,start-448,0,count,241,34,0,m.W-48,m.H)
  m.g.fillStyle='#b4c7d7';m.g.fillText('0',4,12);m.g.fillText('36',4,m.H-2)
  m.g.fillStyle='white';m.g.fillRect(34,i*(m.H-2)/240,m.W-48,2)
}
function pause(){
  cancelAnimationFrame(animation);animation=null;$('play').textContent='Play'
}
function solve(){
  pause();drawField()
  appliedCells=cells.slice();clock.value=0
  model=evolve(+$('p').value,+$('s').value,x=>atCell(appliedCells,x),-8,12)
  topDensity=Math.ceil(20*Math.max(...model.frames.map(f=>Math.max(...f.rho))))/20
  heat=mapImage();draw()
  if(!oscillatorMode)computeLevels()
  $('status').textContent='Applied potential · press Play · Right at t = 36: '+(100*model.frames[240].mass[2]).toFixed(2)+'%'
}
function point(e){
  const box=field.getBoundingClientRect()
  return {j:clamp(Math.floor(320*(e.clientX-box.left-34)/(box.width-48)),0,319),
          v:clamp(3-6*(e.clientY-box.top-10)/(box.height-32),-3,3)}
}
function edit(e){
  const pos=point(e)
  $('pointer').value='x '+((pos.j+.5)/16-8).toFixed(2)+' · V '+(erase?0:pos.v).toFixed(2)
  if(!drag||drag.id!==e.pointerId)return
  strokeCells(cells,drag.last,pos,+$('brush').value,erase)
  drag.last=pos;drawField()
}
function remember(previous){
  past.push(previous);if(past.length>60)past.shift()
  future.length=0
}
field.onpointerdown=e=>{
  if(drag||e.button!==0)return
  pause();field.setPointerCapture(e.pointerId)
  drag={id:e.pointerId,last:point(e),original:cells.slice()}
  $('status').textContent='Preview · release to update the simulation'
  edit(e)
}
field.onpointermove=edit
field.onpointerup=e=>{
  if(drag?.id!==e.pointerId)return
  edit(e);remember(drag.original);drag=null;oscillatorMode=false;solve()
}
field.onpointercancel=field.onlostpointercapture=e=>{
  if(drag?.id!==e.pointerId)return
  cells=drag.original;drag=null;solve()
}
function tool(remove){
  erase=remove;$('pen').setAttribute('aria-pressed',!erase);$('eraser').setAttribute('aria-pressed',erase)
}
$('pen').onclick=()=>tool(false);$('eraser').onclick=()=>tool(true)
for(const b of document.querySelectorAll('#presets button'))b.onclick=()=>{
  remember(cells);cells=landscape(b.textContent);tool(false);oscillatorMode=false;solve()
}
function restore(from,to){
  if(!from.length)return
  to.push(cells);cells=from.pop();oscillatorMode=false;solve()
}
$('undo').onclick=()=>restore(past,future)
$('redo').onclick=()=>restore(future,past)
for(const id of ['p','s']){
  $(id).oninput=()=>{pause();drawField()}
  $(id).onchange=solve
}
$('brush').oninput=drawField
$('zoom').onclick=()=>{zoom=!zoom;$('zoom').setAttribute('aria-pressed',zoom);draw()}
$('play').onclick=()=>{
  if(animation!==null)return pause()
  const initial=+clock.value===240?0:+clock.value,start=performance.now()
  function tick(now){
    clock.value=Math.min(240,initial+Math.floor((now-start)/50));draw()
    if(+clock.value===240)pause();else animation=requestAnimationFrame(tick)
  }
  animation=requestAnimationFrame(tick)
}
$('showPhase').onchange=draw
clock.oninput=()=>{pause();draw()}
$('reset').onclick=()=>{clock.value=0;clock.oninput()}
const map=$('map')
function seek(e){
  const b=map.getBoundingClientRect()
  clock.value=clamp(Math.round(240*(e.clientY-b.top)/b.height),0,240);clock.oninput()
}
map.onpointerdown=e=>{map.setPointerCapture(e.pointerId);seek(e)}
map.onpointermove=e=>{if(map.hasPointerCapture(e.pointerId))seek(e)}
$('save').onclick=()=>{
  const link=document.createElement('a')
  link.href=URL.createObjectURL(new Blob([csvProfile(cells,+$('p').value,+$('s').value)],{type:'text/csv'}))
  link.download='potential.csv';link.click();setTimeout(()=>URL.revokeObjectURL(link.href),1000)
}

// Adapted from the Pluto slider_plot exercise: selected wave and energy ladder.
let oscillatorMode=true,showDensity=false,states
function computeLevels(){
  const w=+$('omega').value
  states=solveStates(x=>oscillatorMode ? 0.5*w*w*x*x:atCell(cells,x))
  $('osc').setAttribute('aria-pressed',oscillatorMode)
  $('drawing').setAttribute('aria-pressed',!oscillatorMode)
  $('omegaRow').hidden=!oscillatorMode
  $('omegaValue').value=w.toFixed(2)
  const bound=states.energies.filter(E=>E<0).length
  $('classification').textContent=oscillatorMode?'V(x) = ½ω²x² · Compare the numerical states with the analytic solution.':
    bound+' of the first 12 levels lie below zero. '+(bound?'Select one to inspect a bound state.':'Try the square well to see bound states.')
  drawLevels()
}
function drawLevels(){
  const n=+$('state').value,w=+$('omega').value
  const {x,dx,energies,array}=states,E=energies[n],v=array[n]
  const ref=oscillatorMode?x.map(z=>oscillatorState(n,z,w)):null
  const overlap=ref?dx*v.reduce((sum,y,i)=>sum+y*ref[i],0):1
  $('stateValue').value=n
  $('levelEnergy').textContent='E'+n+' = '+E.toFixed(6)
  $('observable').textContent=showDensity?'Show wavefunction':'Show density'
  $('comparison').textContent=ref?
    'Dashed curve · Hermite solution. Exact E = '+((n+.5)*w).toFixed(4)+'. Overlap² = '+(overlap**2).toFixed(6)+'.':
    (E<0?'Negative energy · bound-state approximation.':'Nonnegative energy · finite-box state.')+' Shading marks the applied nonzero potential.'
  const {g,W,H}=canvas($('levels')),end=W-76
  const lo=ref?-8:-22,hi=ref?8:26
  const X=z=>34+(z-lo)*(end-34)/(hi-lo)
  const amplitude=Math.max(...v.map(Math.abs))
  const peak=Math.ceil(10*(showDensity?amplitude**2:amplitude))/10
  const Y=y=>H-24-(H-50)*(showDensity?y/peak:(1+y/peak)/2)
  if(!ref)shadePotential(g,X,24,H-48)
  axis(g,end+14,H,lo,hi)
  line(g,'#69839c',34,Y(0),end,Y(0))
  g.fillStyle='#b4c7d7';g.fillText(showDensity?'|ψ|²':'ψ',2,12)
  g.fillText(peak.toFixed(1),2,30)
  if(!showDensity)g.fillText((-peak).toFixed(1),1,H-24)
  function curve(values,sign,color){
    g.beginPath()
    values.forEach((y,i)=>{
      if(x[i]>=lo && x[i]<=hi)g.lineTo(X(x[i]),Y(showDensity?y*y:sign*y))
    })
    g.strokeStyle=color;g.stroke()
  }
  g.lineWidth=2.8;curve(v,Math.sign(overlap),'#61e5cb')
  g.lineWidth=1
  if(ref){g.setLineDash([5,4]);curve(ref,1,'#ffc079');g.setLineDash([])}
  const level=e=>H-25-(e-energies[0])*(H-55)/(energies[11]-energies[0])
  g.fillStyle='#b4c7d7';g.fillText('Energy',end+14,12)
  for(const e of energies)line(g,'#8ba4ba',end+14,level(e),W-5,level(e))
  g.lineWidth=3;line(g,'#ffc079',end+10,level(E),W-1,level(E))
}
$('osc').onclick=()=>{oscillatorMode=true;computeLevels()}
$('drawing').onclick=()=>{oscillatorMode=false;computeLevels()}
$('square').onclick=()=>{
  remember(cells);cells=landscape('Well');oscillatorMode=false;$('state').value=0;solve()
}
$('state').oninput=drawLevels
$('omega').oninput=computeLevels
$('observable').onclick=()=>{showDensity=!showDensity;drawLevels()}
window.onresize=()=>{drawField();draw();drawLevels()}
solve();computeLevels()
