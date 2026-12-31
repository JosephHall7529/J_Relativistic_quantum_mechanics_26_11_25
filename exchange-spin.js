// Reuse pairState from exchange.js; analytic marginal for orthonormal box modes.
if(typeof module!=='undefined')var {pairState}=require('./exchange.js');
function conditionalCurve(xs,x0,a,b,L,kind){
 if(kind==='fermion'&&a===b)return null;
 const phi=n=>x0>=0&&x0<=L?Math.sqrt(2/L)*Math.sin(Math.PI*n*x0/L):0;
 const m=kind==='distinguishable'?phi(a)**2:(phi(a)**2+phi(b)**2)/2;
 return m>Number.EPSILON/L?xs.map(y=>pairState(x0,y,a,b,L,kind)**2/m):null;
}
function spinVector(S,M){
 if(S===0&&M===0)return [0,Math.SQRT1_2,-Math.SQRT1_2,0];
 if(S===1&&M===0)return [0,Math.SQRT1_2,Math.SQRT1_2,0];
 if(S===1&&M===1)return [1,0,0,0];
 if(S===1&&M===-1)return [0,0,0,1];
 throw Error('Invalid spin');
}
if(typeof module!=='undefined')module.exports={conditionalCurve,spinVector};
if(typeof document!=='undefined'){
 const el=id=>document.getElementById(id);
 function render(){
 const a=+el('a').value,b=+el('b').value,L=+el('L').value,x0=L*+el('observed').value;
 const xs=Array.from({length:401},(_,i)=>L*i/400);
 const kinds=['distinguishable','boson','fermion'], colors=['#94a3b8','#61e5cb','#ffc079'];
 const curves=kinds.map(k=>conditionalCurve(xs,x0,a,b,L,k));
 const c=el('conditionalPlot'),ctx=c.getContext('2d');c.width=900;c.height=300;
 const max=Math.max(2/L,...curves.flatMap(v=>v||[]))*1.1;
 const X=x=>50+820*x/L,Y=y=>260-230*y/max;
 ctx.font='14px monospace';ctx.fillStyle='#b4c7d7';ctx.strokeStyle='#496176';
 for(let i=0;i<=4;i++){const y=max*i/4;ctx.beginPath();ctx.moveTo(X(0),Y(y));ctx.lineTo(X(L),Y(y));ctx.stroke();ctx.fillText(y.toFixed(2),2,Y(y)+4);ctx.fillText((L*i/4).toFixed(2),X(L*i/4),280);}
 ctx.fillText('x₂',450,298);ctx.setLineDash([5,5]);ctx.beginPath();ctx.moveTo(X(x0),30);ctx.lineTo(X(x0),260);ctx.stroke();ctx.setLineDash([]);
 curves.forEach((v,j)=>{if(!v)return;ctx.strokeStyle=colors[j];ctx.lineWidth=2.5;ctx.beginPath();v.forEach((y,i)=>i?ctx.lineTo(X(xs[i]),Y(y)):ctx.moveTo(X(xs[i]),Y(y)));ctx.stroke();});
 el('observedValue').textContent='x₀ = '+x0.toFixed(3);
 el('conditionalStatus').textContent=curves.map((v,i)=>kinds[i]+': '+(v?'integral ≈ '+(v.reduce((s,y)=>s+y,0)*L/400).toFixed(5):'undefined or forbidden')).join(' · ');
 const [S,M]=el('spinChoice').value.split(',').map(Number);
 el('spinVector').textContent='χ = ['+spinVector(S,M).map(v=>v.toFixed(3)).join(', ')+']';
 el('spinInfo').textContent=S===0?'Antisymmetric spin × symmetric spatial state (boson panel).':a===b?'Forbidden: triplet with identical spatial orbitals.':'Symmetric spin × antisymmetric spatial state (fermion panel).';
 }
 for(const id of ['a','b','L','observed','spinChoice'])el(id).addEventListener('input',render);render();
}
