// Interleaved finite differences, inverse iteration with banded Cholesky.
function solveTensor(Vc,Vt,R=1.5,Rt=1.5,N=240,rmax=25){
 const h=rmax/(N+1),C=197.3269804**2/(2*469.459),t=C/h**2,n=2*N,d=[],a=[],b=[];
 for(let i=0;i<N;i++){const r=(i+1)*h,vc=-Vc*Math.exp(-((r/R)**2)),vt=Vt*(r/Rt)**2*Math.exp(-((r/Rt)**2));d.push(2*t+vc,2*t+vc+6*C/r**2-2*vt);a.push(Math.sqrt(8)*vt,0);b.push(-t,-t);}
 // Shift below the spectrum by a lower bound on the local potential matrix.
 const shift=-Math.abs(Vc)-4*Math.abs(Vt)-10;
 const l0=[],l1=[],l2=[];
 for(let i=0;i<n;i++){l2[i]=i>=2?b[i-2]/l0[i-2]:0;l1[i]=i>=1?(a[i-1]-l2[i]*l1[i-1])/l0[i-1]:0;l0[i]=Math.sqrt(d[i]-shift-l1[i]**2-l2[i]**2);}
 let x=Array.from({length:n},(_,i)=>i%2?0:Math.sin(Math.PI*(Math.floor(i/2)+1)/(N+1))),E=0,res=Infinity;
 for(let it=0;it<3000;it++){let y=[];for(let i=0;i<n;i++)y[i]=(x[i]-(i?l1[i]*y[i-1]:0)-(i>=2?l2[i]*y[i-2]:0))/l0[i];for(let i=n-1;i>=0;i--)y[i]=(y[i]-(i+1<n?l1[i+1]*y[i+1]:0)-(i+2<n?l2[i+2]*y[i+2]:0))/l0[i];let norm=Math.hypot(...y);x=y.map(v=>v/norm);let Hx=x.map((v,i)=>d[i]*v+(i?a[i-1]*x[i-1]:0)+(i+1<n?a[i]*x[i+1]:0)+(i>=2?b[i-2]*x[i-2]:0)+(i+2<n?b[i]*x[i+2]:0));E=x.reduce((s,v,i)=>s+v*Hx[i],0);res=Math.hypot(...Hx.map((v,i)=>v-E*x[i]));if(res<1e-7)break;}
 let r=[0],u=[0],w=[0],pd=0,q=0,r2=0;for(let i=0;i<N;i++){let z=(i+1)*h,U=x[2*i]/Math.sqrt(h),W=x[2*i+1]/Math.sqrt(h);r.push(z);u.push(U);w.push(W);pd+=W*W*h;q+=z*z*W*(U-W/Math.sqrt(8))*h/Math.sqrt(50);r2+=z*z*(U*U+W*W)*h;}r.push(rmax);u.push(0);w.push(0);return {r,u,w,E,res,pd,q,rms:Math.sqrt(r2)/2,magnetic:.8798045-1.5*(.8798045-.5)*pd};
}
if(typeof module!=='undefined')module.exports={solveTensor};
if(typeof document!=='undefined' && document.getElementById('vc')){const $=id=>document.getElementById(id);function draw(){const vc=+$('vc').value,vt=+$('vt').value,s=solveTensor(vc,vt),c=$('waves'),ctx=c.getContext('2d');ctx.clearRect(0,0,c.width,c.height);const max=Math.max(...s.u.map(Math.abs),...s.w.map(Math.abs),.001),X=r=>45+r/25*700,Y=v=>180-v/max*140;ctx.strokeStyle='#789';ctx.beginPath();ctx.moveTo(45,180);ctx.lineTo(745,180);ctx.stroke();for(const [v,col] of [[s.u,'#61e5cb'],[s.w,'#ffc079']]){ctx.strokeStyle=col;ctx.lineWidth=2;ctx.beginPath();v.forEach((y,i)=>i?ctx.lineTo(X(s.r[i]),Y(y)):ctx.moveTo(X(s.r[i]),Y(y)));ctx.stroke();}ctx.fillStyle='#b4c7d7';for(let r=0;r<=25;r+=5)ctx.fillText(r+' fm',X(r),340);$('result').textContent='Vc='+vc+' MeV · Vt='+vt+' MeV · E='+s.E.toFixed(5)+' MeV · residual='+s.res.toExponential(2)+' MeV'+(s.res>1e-5?' · NOT CONVERGED':s.E>=0?' · no bound state on this grid':' · PD='+ (100*s.pd).toFixed(3)+'% · Q='+s.q.toFixed(5)+' fm² · μ='+s.magnetic.toFixed(5)+' μN · matter rms='+s.rms.toFixed(4)+' fm');}for(const id of ['vc','vt'])$(id).addEventListener('change',draw);draw();}
