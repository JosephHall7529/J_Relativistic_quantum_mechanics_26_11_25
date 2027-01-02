// Configuration-space wavefunctions for orthonormal box orbitals.
function pairState(x,y,a,b,L,kind){
 if(kind==='fermion' && a===b)return null;
 const phi=(n,z)=>z>=0&&z<=L?Math.sqrt(2/L)*Math.sin(Math.PI*n*z/L):0;
 const A=phi(a,x)*phi(b,y),B=phi(b,x)*phi(a,y);
 return kind==='distinguishable'?A:(A+(kind==='boson'?B:-B))/Math.sqrt(2*(1+Number(a===b)));
}
if(typeof module!=='undefined')module.exports={pairState};
if(typeof document!=='undefined'){
 const $=id=>document.getElementById(id);
 function draw(){
  const a=+$('a').value,b=+$('b').value,L=+$('L').value,N=180, kinds=['distinguishable','boson','fermion'];
  $('values').textContent='a = '+a+', b = '+b+', L = '+L;
  const amplitude=$('quantity').value==='amplitude';
  const data=kinds.map(k=>Array.from({length:N*N},(_,i)=>pairState(L*(i%N+.5)/N,L*(N-Math.floor(i/N)-.5)/N,a,b,L,k)));
  let max=0;for(const d of data)for(const v of d)if(v!==null)max=Math.max(max,amplitude?Math.abs(v):v*v);
  kinds.forEach((k,j)=>{
   const c=$(k),ctx=c.getContext('2d');c.width=c.height=N;const im=ctx.createImageData(N,N);
   data[j].forEach((v,i)=>{const t=v===null?0:(amplitude?Math.abs(v):v*v)/max;const color=amplitude&&v<0?[255,155,90]:[75,235,205];im.data.set([9+t*color[0]*.9,22+t*color[1]*.9,34+t*color[2]*.8,255],4*i)});
   ctx.putImageData(im,0,0);
   ctx.strokeStyle='#ffffff88';ctx.setLineDash([3,4]);ctx.beginPath();ctx.moveTo(0,N);ctx.lineTo(N,0);ctx.stroke();
   $(k+'status').textContent=data[j][0]===null?'Forbidden: identical spin and orbital': 'Integral of |Ψ|² ≈ '+(data[j].reduce((s,v)=>s+v*v,0)*L*L/N/N).toFixed(5);
  });
  $('scale').textContent='Shared scale: '+(amplitude?'±':'0 to ')+max.toFixed(4)+(amplitude?' (amplitude)':' (density)');
 }
 for(const id of ['a','b','L','quantity'])$(id).oninput=draw;draw();
}
