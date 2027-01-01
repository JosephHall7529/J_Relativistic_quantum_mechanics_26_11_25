/* Display only. The physical solver and all convergence measurements live in Julia. */
(()=>{'use strict';
const d=globalThis.PAULI_JULIA_DATA,$=id=>document.getElementById(id);
if(!d){$('metrics').textContent='Julia dataset missing. Run the linked Julia generator; no browser solver fallback.';return;}
const colors={lie:'#ffc079',strang:'#61e5cb',yoshida:'#c3a6ff'};
const hbar=1.054571817e-34, mass=107.8682*1.66053906660e-27, mu=9.2740100783e-24, sigma=1e-7;
const t0=mass*sigma*sigma/hbar,b0=hbar*hbar/(mass*sigma*sigma*mu),g0=b0/sigma;
const axes={g:{name:'Gradient',values:Array.from({length:9},(_,i)=>i/2),unit:'T/m',factor:g0,reference:'One unit ≈ 6.7 T/m; our earlier illustrative Stern–Gerlach apparatus used 1000 T/m.'},bias:{name:'Bias',values:Array.from({length:9},(_,i)=>i/2),unit:'μT',factor:b0*1e6,reference:'One unit ≈ 0.67 μT; a terrestrial magnetic field is typically tens of μT.'},t:{name:'Magnet duration',values:Array.from({length:9},(_,i)=>i/8),unit:'μs',factor:t0*1e6,reference:'One unit ≈ 17 μs; substantial free Gaussian spreading occurs over 2 units (≈ 34 μs).'},drift:{name:'Free-flight duration',values:Array.from({length:9},(_,i)=>i/8),unit:'μs',factor:t0*1e6,reference:'One unit ≈ 17 μs; compare with the Gaussian spreading time 2mσ²/ℏ ≈ 34 μs.'}};
const defaults={g:1,bias:1,t:.5,drift:.5};
const fixed=(x,n=4)=>x==null?'—':x.toFixed(n), exp=x=>x==null?'—':x.toExponential(3);
const maxDensity=Math.max(...d.cases.flatMap(c=>c.up.map((v,i)=>v+c.down[i])))*1.05;
function redraw(){const key=$('axis').value,scale=axes[key],value=scale.values[+$('value').value],p={...defaults,[key]:value},transverse=$('mode').value==='true';
 $('sliderLabel').textContent=scale.name+' (dimensionless)'; $('scaleMarks').innerHTML=`<span>0</span><span>${scale.values.at(-1)}</span>`;
 $('scaleValue').textContent=`${value} = ${(value*scale.factor).toPrecision(3)} ${scale.unit}`;$('scaleReference').textContent=scale.reference;
 const c=d.cases.find(a=>a.transverse===transverse&&Object.keys(p).every(k=>a[k]===p[k]));
 if(!c){$('metrics').textContent='No Julia result for this selection.';return;}
 $('parameters').textContent=`g=${p.g} (${fixed(p.g*g0,2)} T/m) · b=${p.bias} (${fixed(p.bias*b0*1e6,2)} μT) · τ=${fixed(p.t*t0*1e6,2)} μs · T=${fixed(p.drift*t0*1e6,2)} μs · ${d.n}² grid · ${d.steps} magnet steps`;
 const n=d.mapN,m=n*n,raw=atob(c.map),ctx=$('map').getContext('2d'),im=ctx.createImageData(n,n);
 for(let j=0;j<n;j++)for(let i=0;i<n;i++){const k=j*n+i,idx=4*((n-1-j)*n+i),u=raw.charCodeAt(k)/255,v=raw.charCodeAt(k+m)/255;im.data[idx]=70*u+255*v;im.data[idx+1]=230*u+170*v;im.data[idx+2]=200*u+80*v;im.data[idx+3]=255;}
 ctx.putImageData(im,0,0);
 const x=i=>48+480*i/d.n,y=v=>235-200*v/maxDensity,total=c.up.map((v,i)=>v+c.down[i]);
 let plot='<path d="M48 22V235H528" stroke="#7692a6" fill="none"/>';
 for(let z=-8;z<=8;z+=4)plot+=`<text x="${48+480*(z+8)/16}" y="254" fill="#adc2d4" font-size="12" text-anchor="middle">${z}</text>`;
 for(let i=0;i<=4;i++){const v=maxDensity*i/4;plot+=`<path d="M48 ${y(v)}H528" stroke="#385064"/><text x="42" y="${y(v)+4}" fill="#adc2d4" font-size="11" text-anchor="end">${v.toFixed(2)}</text>`;}
 for(const [a,color] of [[total,'#fff'],[c.up,'#61e5cb'],[c.down,'#ffc079']])plot+=`<path d="${a.map((v,i)=>`${i?'L':'M'}${x(i)},${y(v)}`).join(' ')}" fill="none" stroke="${color}" stroke-width="2.3"/>`;
 $('marginal').innerHTML=plot+'<text x="290" y="274" text-anchor="middle" fill="#adc2d4" font-size="12">z/σ</text>';
 const metrics=[['Spin purity',fixed(c.purity,6)],['+z population',fixed(c.P,6)],['Coherence |ρ₊₋|',fixed(c.coherence,6)],['Centroids ±z / σ',`${fixed(c.zu,3)} / ${fixed(c.zd,3)}`],['Norm error',exp(Math.abs(c.norm-1))],['Outer-strip mass',exp(c.edge)]];
 $('metrics').innerHTML=metrics.map(([label,value])=>`<div class="metric"><span class="small">${label}</span><b>${value}</b></div>`).join('');
 $('edgeWarning').textContent=c.edge>1e-4?'Caution: probability near periodic boundaries; increase L in Julia and test convergence.':'';
}
$('axis').addEventListener('change',()=>{$('value').value=axes[$('axis').value].values.indexOf(defaults[$('axis').value]);redraw()});$('value').addEventListener('input',redraw);$('mode').addEventListener('change',redraw);
function table(id,heads,rows){$(id).innerHTML='<thead><tr>'+heads.map(h=>`<th scope="col">${h}</th>`).join('')+'</tr></thead><tbody>'+rows.map(r=>'<tr>'+r.map((v,i)=>i===0?`<th scope="row">${v}</th>`:`<td>${v}</td>`).join('')+'</tr>').join('')+'</tbody>';}
const study=d.convergence;
table('timeTable',['Method','Steps','Δt','Spinor error','Order','Norm error','Energy error','ms'],study.time.map(r=>[r.method,r.steps,r.dt,exp(r.error),fixed(r.order,3),exp(r.norm_error),exp(r.energy_error),fixed(r.milliseconds,2)]));
table('denseTable',['Method','Steps','Error against dense exponential'],study.dense.map(r=>[r.method,r.steps,exp(r.error)]));
table('spaceTable',['N per axis','Δx/σ','Spinor error','Purity difference','Edge mass'],study.space.map(r=>[r.n,r.dx,exp(r.error),exp(r.purity_error),exp(r.edge)]));
table('domainTable',['L/σ','N per axis','Edge mass','Purity difference','Centroid difference / σ'],study.domain.map(r=>[r.L,r.n,exp(r.edge),exp(r.purity_error),exp(r.centroid_error)]));
function drawChart(){const key=$('diagnostic').value,rows=study.time,positive=rows.map(r=>r[key]).filter(v=>v>0),low=Math.floor(Math.log10(Math.min(...positive))),high=Math.max(low+1,Math.ceil(Math.log10(Math.max(...positive))));
 const x=r=>86+586*((Math.log2(r.dt)-Math.log2(1/256))/5),y=v=>286-246*(Math.log10(Math.max(v,10**low))-low)/(high-low);
 let svg='';for(let i=low;i<=high;i++){const yy=y(10**i);svg+=`<path d="M86 ${yy}H672" stroke="#385064"/><text x="78" y="${yy+4}" font-size="12" text-anchor="end" fill="#adc2d4">10^${i}</text>`;}
 for(const r of rows.filter(r=>r.method==='lie'))svg+=`<path d="M${x(r)} 40V286" stroke="#385064"/><text x="${x(r)}" y="305" text-anchor="middle" font-size="11" fill="#adc2d4">${r.dt.toPrecision(3)}</text>`;
 for(const method of Object.keys(colors)){const a=rows.filter(r=>r.method===method),color=colors[method];svg+=`<path d="${a.map((r,i)=>`${i?'L':'M'}${x(r)},${y(r[key])}`).join(' ')}" stroke="${color}" stroke-width="2.5" fill="none"/>`;for(const r of a)svg+=`<circle cx="${x(r)}" cy="${y(r[key])}" r="4" fill="${color}"><title>${method}, ${r.steps} steps: ${exp(r[key])}</title></circle>`;}
 const label={error:'Relative L² error',energy_error:'Absolute energy error (E₀)',milliseconds:'Wall time (ms)',norm_error:'Absolute norm error'}[key];
 $('convergence').innerHTML=svg+`<text x="380" y="331" text-anchor="middle" font-size="12" fill="#adc2d4">Dimensionless timestep Δt (log₂)</text><text x="16" y="165" transform="rotate(-90 16 165)" text-anchor="middle" font-size="12" fill="#adc2d4">${label} (log₁₀)</text>`;
 $('chartNote').textContent=key==='norm_error'?'Zeros, if present, are drawn at the lower plotting limit. Near-machine-precision norm error does not imply a small state error.':key==='milliseconds'?'Times measured on this single machine; shorter timestep means more updates.':'Both axes logarithmic; read the slope to estimate the observed convergence order.';
}
const last=Object.keys(colors).map(m=>study.time.filter(r=>r.method===m).at(-1));
$('summary').textContent=`At 128 steps: Lie error ${exp(last[0].error)}, Strang ${exp(last[1].error)}, Yoshida ${exp(last[2].error)}. Observed last-refinement orders: ${last.map(r=>fixed(r.order,3)).join(', ')}. Compare the norm errors in the same rows.`;
$('provenance').textContent=`Computed using Julia ${d.julia}, FFTW.jl ${d.fftw}; ${study.threads} FFT thread(s), CPU ${study.cpu}. ${d.cases.length} exact precomputed cases.`;
$('diagnostic').addEventListener('change',drawChart);redraw();drawChart();
})();
